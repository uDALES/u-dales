"""How the udprep stages write the NetCDF solver inputs (issue #437).

Every stage writes only its groups through ``udbase.write_input_groups``.  The signature comes from
the values the run holds in ``sim`` (the tutorial workflow overrides parameters in Python and
writes namoptions afterwards; the solver checks the files against namoptions).  This module adds
what the stages share: the full-run flag (``UDPrep.run_all`` deletes stale NetCDF files at its
start, a single stage refuses instead), cache invalidation on the UDBase instance, and the rule
that new vegetation voxels or leaf area invalidate ``veg_forcing.nc.inp``.
"""
from __future__ import annotations

import contextlib
import logging
import os
import warnings
from pathlib import Path

import numpy as np

from udbase_inputs import writer
from udbase_inputs.convert import COMPONENT
from udbase_inputs.ncio import read_input_file
from udbase_inputs.schema import FILES, file_name

logger = logging.getLogger(__name__)

FULL_RUN = "_udprep_full_run"   # attribute of the UDBase instance, set by UDPrep.run_all


def in_full_run(sim) -> bool:
    return bool(getattr(sim, FULL_RUN, False))


def _invalidate(sim, kind) -> None:
    cache = getattr(getattr(sim, "_inputs", None), "_cache", None)
    if cache is not None:
        cache.pop(kind, None)


def _path(sim, kind) -> Path:
    return Path(sim.path) / file_name(kind, sim.expnr)


def existing(sim, kind):
    """``(groups, None)`` if the ``kind`` file matches the run's signature, else ``(None, why)``."""
    return writer.current_groups(sim.path, kind, writer.config_from_sim(sim))


def begin_full_run(sim) -> list[Path]:
    """Start of ``UDPrep.run_all``: delete (and log) the stale NetCDF inputs; set the flag."""
    removed = writer.purge_stale(sim.path, writer.config_from_sim(sim))
    for kind in FILES:
        _invalidate(sim, kind)
    setattr(sim, FULL_RUN, True)
    return removed


def end_full_run(sim) -> None:
    setattr(sim, FULL_RUN, False)


def write(sim, kind, groups) -> Path:
    """``udbase.write_input_groups`` for ``sim``'s case; then drop the instance's cached read.

    Warns when the forcing file of a component drives another component signature.
    """
    import udbase
    for gpath, group in groups.items():
        for name, value in group.items():
            a = np.asarray(value)
            if a.dtype.kind == "f" and not np.isfinite(a).all():
                bad = a.reshape(-1)[~np.isfinite(a.reshape(-1))][0]
                raise ValueError(f"cannot write non-finite value {float(bad)!r} to "
                                 f"{gpath.rstrip('/')}/{name} of {kind}.nc.inp.{sim.expnr}")
    path = udbase.write_input_groups(sim.path, kind, groups, expnr=sim.expnr,
                                     cfg=writer.config_from_sim(sim))
    _invalidate(sim, kind)
    for forcing, comp in COMPONENT.items():
        fpath = _path(sim, forcing)
        if comp == kind and fpath.is_file():
            have = read_input_file(fpath)[2].get("component_signature_id")
            want = read_input_file(path)[2]["signature_id"]
            if have != want:
                warnings.warn(f"{fpath.name} drives a different {comp} file (component_signature_id "
                              f"{have}, now {want}); delete it or rerun the preprocessing",
                              stacklevel=3)
    return path


def veg_forcing_current(sim) -> bool:
    """True when ``veg_forcing.nc.inp`` /sw exists and drives the current ``veg.nc.inp``."""
    fpath, vpath = _path(sim, "veg_forcing"), _path(sim, "veg")
    if not (fpath.is_file() and vpath.is_file()):
        return False
    try:
        _, fdata, fattrs = read_input_file(fpath)
        _, vdata, vattrs = read_input_file(vpath)
    except ValueError:
        return False
    return ("/sw" in fdata and fattrs.get("component_signature_id") == vattrs["signature_id"]
            and fdata["/sw"]["sw"].shape[1] == len(vdata["/"]["i"]))


def write_veg(sim, groups) -> Path:
    """Write ``veg.nc.inp``; new voxels (``i``, ``j``, ``k``), leaf area or levels (``zt``) invalidate ``veg_forcing.nc.inp``.

    The absorbed shortwave in veg_forcing depends on both.  A full run deletes (and logs) the
    stale veg_forcing file after the write; a single stage raises ``ValueError`` before writing.
    """
    veg_path, forcing = _path(sim, "veg"), _path(sim, "veg_forcing")
    changed = False
    if forcing.is_file():
        try:
            old = read_input_file(veg_path)[1].get("/", {}) if veg_path.is_file() else {}
        except ValueError:
            old = {}
        new = groups["/"]
        # i, j, k are exact.  lad is compared to 0.5e-6, half a unit of the %12.6f text a converted
        # case holds, (plus rtol 1e-9 for float noise): udprep's full-precision lad of the same
        # leaf area must not count as a change.
        same = lambda k: k in old and old[k].shape == new[k].shape  # noqa: E731
        changed = not (all(same(k) and np.array_equal(old[k], new[k]) for k in ("i", "j", "k"))
                       and same("lad")
                       and np.allclose(old["lad"], new["lad"], rtol=1e-9, atol=0.5e-6 + 1e-12)
                       # the voxel k index refers to these heights: a new vertical grid
                       # (zsize, stretching) moves the voxels and changes the absorbed shortwave
                       and "zt" in old and same_levels(old["zt"], new["zt"]))
    if changed and not in_full_run(sim):
        raise ValueError(f"{veg_path.name}: the vegetation voxels (i, j, k), leaf area (lad) or "
                         f"vertical grid (zt) change, but {forcing.name} was computed for the old ones; delete "
                         f"{forcing} or rerun the preprocessing (UDPrep.run_all) to rebuild it")
    path = write(sim, "veg", groups)
    if changed:
        logger.warning("deleting stale %s: the vegetation voxels, leaf area or vertical grid changed; the "
                       "radiation stage rebuilds it", forcing)
        forcing.unlink()
        _invalidate(sim, "veg_forcing")
    return path


def same_levels(a, b) -> bool:
    """Whether two full-level height arrays are the same grid (relative 1e-9, as the solver checks)."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    return a.shape == b.shape and bool(np.allclose(a, b, rtol=1e-9, atol=0.0))


def init_zt(sim) -> np.ndarray:
    """The ``/init/zt`` the stages write for ``sim``: ``sim.zt`` at full precision."""
    return np.asarray(sim.zt, dtype=np.float64).copy()


@contextlib.contextmanager
def forcing_rollback(sim):
    """Restore udales_forcing.nc.inp if the block raises (``drop_nudge`` is then undone).

    ``drop_nudge`` rewrites or deletes the forcing file before the ``/init`` write that
    justifies it; when that write fails, the old file is put back, byte for byte.
    """
    path = _path(sim, "udales_forcing")
    backup = path.read_bytes() if path.is_file() else None
    mode = os.stat(path).st_mode & 0o7777 if backup is not None else None
    try:
        yield
    except BaseException:
        if backup is not None:
            tmp = path.with_name(path.name + ".rollback")
            try:
                tmp.write_bytes(backup)
                os.chmod(tmp, mode)
                os.replace(tmp, path)
            finally:
                if tmp.exists():
                    tmp.unlink()
            _invalidate(sim, "udales_forcing")
        raise


def drop_nudge(sim, why: str) -> bool:
    """Remove ``/nudge`` from udales_forcing.nc.inp (it sits on levels that no longer exist).

    Returns whether a group was removed; the file's other groups and attributes stay.
    """
    path = _path(sim, "udales_forcing")
    if not path.is_file():
        return False
    kind, data, attrs = read_input_file(path)
    if "/nudge" not in data:
        return False
    logger.warning("removing /nudge from %s: %s; set_nudging supplies it again", path.name, why)
    rest = {g: v for g, v in data.items() if g != "/nudge" and (g != "/" or v)}
    if not [g for g in rest if g != "/"]:        # no group left (a file needs one): the next forcing write recreates it
        path.unlink()
        _invalidate(sim, "udales_forcing")
        return True
    from udbase_inputs.ncio import commit_input_file, write_input_file
    import os
    attrs = {k: v for k, v in attrs.items() if k != "signature_id"}
    tmp = write_input_file(path, kind, rest, attrs, partial=True, commit=False,
                           allow_missing_sv=True)
    try:
        os.chmod(tmp, os.stat(path).st_mode & 0o7777)
        commit_input_file(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    _invalidate(sim, "udales_forcing")
    return True


def keep_init(sim, old_init, what: str, zt=None):
    """``old_init`` if it still sits on the case's vertical grid, else ``None`` (or a refusal).

    The vertical grid (``zsize``, stretching) is not part of the file signature, so the kept
    ``/init`` is also checked: its ``zt`` must equal the ``zt`` the stage would write (``zt``, default ``init_zt(sim)``).  When it
    does not, a full run treats ``/init`` as stale (returns ``None``, logs that the profiles,
    custom ones included, were replaced, and removes a ``/nudge`` on the old levels); a single
    stage raises ``ValueError``.
    """
    if old_init is None:
        return None
    zt = init_zt(sim) if zt is None else zt
    old = np.asarray(old_init["zt"])
    if same_levels(old, zt):
        return old_init
    msg = (f"/init/zt of udales.nc.inp.{sim.expnr} differs from the case's vertical grid "
           f"(sim.zt: zsize or stretching changed)")
    if not in_full_run(sim):
        raise ValueError(f"{what}: {msg}; the profiles in the file belong to the old levels. "
                         f"Rerun the preprocessing (UDPrep.run_all), or supply new profiles with "
                         f"prep.forcing.set_profiles, or delete the file")
    logger.warning("%s; replacing /init (custom profiles from set_profiles or a converted "
                   "prof.inp included) because the vertical grid changed", msg)
    drop_nudge(sim, "the vertical grid changed")
    return None
