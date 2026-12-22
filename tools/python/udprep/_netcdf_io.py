"""How the udprep stages write the NetCDF solver inputs (issues #437, #438).

Every stage writes only its groups through ``udbase.write_input_groups``.  The signature comes from
the values the run holds in ``sim`` (the tutorial workflow overrides parameters in Python and
writes namoptions afterwards; the solver checks the files against namoptions).  This module adds
what the stages share: the full-run flag (``UDPrep.run_all`` deletes stale NetCDF files at its
start, a single stage refuses instead), cache invalidation on the UDBase instance, group-level
variable merging (``merge_group_vars``), and the invalidation rules when vegetation voxels/leaf
area or facet geometry change.
"""
from __future__ import annotations

import contextlib
import inspect
import logging
import os
import warnings
from pathlib import Path

import numpy as np

from udbase_inputs import writer
from udbase_inputs.ncio import read_input_file
from udbase_inputs.schema import COMPONENT, FILES, file_name, group_path, var_name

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


def write(sim, kind, groups, *, source_files=None) -> Path:
    """``udbase.write_input_groups`` for ``sim``'s case; then drop the instance's cached read.

    Warns when the forcing file of a component drives another component signature.
    """
    import udbase
    fname = file_name(kind, sim.expnr)
    for gpath, group in groups.items():
        for name, value in group.items():
            a = np.asarray(value)
            if a.dtype.kind == "f" and not np.isfinite(a).all():
                bad = a.reshape(-1)[~np.isfinite(a.reshape(-1))][0]
                raise ValueError(f"cannot write non-finite value {float(bad)!r} to "
                                 f"{gpath.rstrip('/')}/{name} of {fname}")
    kwargs = {"expnr": sim.expnr, "cfg": writer.config_from_sim(sim)}
    if source_files is not None and "source_files" in inspect.signature(
        udbase.write_input_groups
    ).parameters:
        kwargs["source_files"] = source_files
    path = udbase.write_input_groups(sim.path, kind, groups, **kwargs)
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


def _has_group(sim, kind: str, gpath: str) -> bool:
    """True if ``kind`` exists on disk, is readable, and contains ``gpath``."""
    path = _path(sim, kind)
    if not path.is_file():
        return False
    try:
        _, data, _ = read_input_file(path)
    except ValueError:
        return False
    return gpath in data


def drop_group(sim, kind: str, gpath: str, why: str) -> bool:
    """Remove ``gpath`` from ``kind``'s NetCDF file (deleting the file if no group remains).

    Returns whether a group was removed; the file's other groups and attributes stay.
    """
    path = _path(sim, kind)
    if not path.is_file():
        return False
    ekind, data, attrs, gattrs = read_input_file(path, return_group_attrs=True)
    if gpath not in data:
        return False
    logger.warning("removing %s from %s: %s", gpath, path.name, why)
    rest = {g: v for g, v in data.items() if g != gpath and (g != "/" or v)}
    if not rest:
        path.unlink()
        _invalidate(sim, kind)
        return True
    from udbase_inputs.ncio import commit_input_file, write_input_file
    attrs = {k: v for k, v in attrs.items() if k != "signature_id"}
    rest_gattrs = {g: v for g, v in gattrs.items() if g in rest}
    tmp = write_input_file(path, ekind, rest, attrs, partial=True, commit=False,
                           allow_missing_sv=True, group_attrs=rest_gattrs)
    try:
        os.chmod(tmp, os.stat(path).st_mode & 0o7777)
        commit_input_file(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    _invalidate(sim, kind)
    return True


def _geometry_facets_changed(old_facets: dict, new_vars: dict) -> tuple[bool, bool]:
    """Return ``(geom_changed, types_changed)`` for an update to ``geometry`` ``/facets``.

    Only compares variables already present in ``old_facets`` and supplied in ``new_vars``
    (plus any facet-count change), using tolerances that accept full-precision ``udprep``
    values matching converted legacy text.
    """
    v_facets = var_name("geometry", "facets", "facets")
    v_facnorm = var_name("geometry", "facets", "facnorm")
    v_faca = var_name("geometry", "facets", "faca")

    geom_changed = False
    types_changed = False

    if v_facets in old_facets:
        old_n = len(old_facets[v_facets])
        for key in (v_facets, v_facnorm, v_faca):
            if key in new_vars and len(np.asarray(new_vars[key])) != old_n:
                geom_changed = True
                if key == v_facets:
                    types_changed = True

    if v_facnorm in old_facets and v_facnorm in new_vars:
        old_a = np.asarray(old_facets[v_facnorm], dtype=np.float64)
        new_a = np.asarray(new_vars[v_facnorm], dtype=np.float64)
        if old_a.shape != new_a.shape or not np.allclose(
            old_a, new_a, rtol=1e-9, atol=0.5e-4 + 1e-12
        ):
            geom_changed = True

    if v_faca in old_facets and v_faca in new_vars:
        old_a = np.asarray(old_facets[v_faca], dtype=np.float64)
        new_a = np.asarray(new_vars[v_faca], dtype=np.float64)
        if old_a.shape != new_a.shape or not np.allclose(
            old_a, new_a, rtol=1e-9, atol=0.5e-6 + 1e-12
        ):
            geom_changed = True

    if v_facets in old_facets and v_facets in new_vars:
        old_a = np.asarray(old_facets[v_facets])
        new_a = np.asarray(new_vars[v_facets])
        if old_a.shape != new_a.shape or not np.array_equal(old_a, new_a):
            types_changed = True

    return geom_changed, types_changed


def merge_group_vars(sim, kind: str, gpath: str, new_vars: dict, *, source_files=None) -> Path:
    """Merge ``new_vars`` into an existing group ``gpath`` of ``kind`` and write via :func:`write`.

    Keeps the other variables of ``gpath`` when ``kind`` exists and matches ``sim``'s signature
    (e.g. keeping ``facets``/``facnorm``/``faca`` when adding ``svf`` into ``/facets``, or
    keeping ``svf`` when updating ``faca``).  If the existing file is stale, refuses with
    ``ValueError``.

    When updating ``geometry`` ``/facets`` with changed geometry or facet types, invalidates
    stale ``/viewfactors`` (and ``svf``) and/or ``seb_forcing`` ``/sw`` cleanly (deleting them
    during a full run, or refusing on a single stage).
    """
    path = _path(sim, kind)
    old_data = None
    if path.is_file():
        old_data, why = existing(sim, kind)
        if old_data is None:
            raise ValueError(
                f"{path.name}: {why}; delete {path.name} or rerun the preprocessing "
                "(UDPrep.run_all) to rebuild it"
            )

    merged = dict(old_data.get(gpath, {})) if old_data is not None else {}
    merged.update(new_vars)

    drop_vf = False
    drop_seb_sw = False
    g_geom_facets = group_path("geometry", "facets")
    if kind == "geometry" and gpath == g_geom_facets and old_data is not None:
        old_facets = old_data.get(g_geom_facets, {})
        geom_changed, types_changed = _geometry_facets_changed(old_facets, new_vars)
        g_vf = group_path("geometry", "viewfactors")
        v_svf = var_name("geometry", "facets", "svf")
        g_seb_sw = group_path("seb_forcing", "sw")
        sf_path = _path(sim, "seb_forcing")

        has_vf = g_vf in old_data or v_svf in old_facets
        has_seb_sw = _has_group(sim, "seb_forcing", g_seb_sw)

        if geom_changed and (has_vf or has_seb_sw):
            stale_items = []
            if has_vf:
                stale_items.append(f"{g_vf} in {path.name}")
            if has_seb_sw:
                stale_items.append(f"{g_seb_sw} in {sf_path.name}")
            if not in_full_run(sim):
                raise ValueError(
                    f"{path.name}: facet geometry changed, invalidating {', '.join(stale_items)}; "
                    f"delete the stale file(s) or rerun the preprocessing (UDPrep.run_all) to rebuild"
                )
            drop_vf = g_vf in old_data
            if v_svf not in new_vars:
                merged.pop(v_svf, None)
            drop_seb_sw = has_seb_sw
        elif types_changed and has_seb_sw:
            if not in_full_run(sim):
                raise ValueError(
                    f"{path.name}: facet material types changed, invalidating {g_seb_sw} in "
                    f"{sf_path.name}; delete {sf_path.name} or rerun the preprocessing "
                    "(UDPrep.run_all) to rebuild it"
                )
            drop_seb_sw = True

    if drop_vf:
        drop_group(sim, "geometry", group_path("geometry", "viewfactors"),
                   "facet geometry changed; the radiation stage rebuilds it")
    out_path = write(sim, kind, {gpath: merged}, source_files=source_files)
    if drop_seb_sw:
        drop_group(sim, "seb_forcing", group_path("seb_forcing", "sw"),
                   "facet geometry or material types changed; the radiation stage rebuilds it")
    return out_path


def veg_forcing_current(sim) -> bool:
    """True when ``veg_forcing.nc.inp`` ``/sw`` exists and drives the current ``veg.nc.inp``."""
    fpath, vpath = _path(sim, "veg_forcing"), _path(sim, "veg")
    if not (fpath.is_file() and vpath.is_file()):
        return False
    try:
        _, fdata, fattrs = read_input_file(fpath)
        _, vdata, vattrs = read_input_file(vpath)
    except ValueError:
        return False
    g_sw = group_path("veg_forcing", "sw")
    v_sw = var_name("veg_forcing", "sw", "sw")
    g_veg = group_path("veg", "root")
    v_i = var_name("veg", "root", "i")
    return (g_sw in fdata and fattrs.get("component_signature_id") == vattrs["signature_id"]
            and fdata[g_sw][v_sw].shape[1] == len(vdata[g_veg][v_i]))


def seb_forcing_sw_current(sim) -> bool:
    """True when ``seb_forcing.nc.inp`` ``/sw`` exists and drives the current ``seb.nc.inp``."""
    fpath, spath = _path(sim, "seb_forcing"), _path(sim, "seb")
    if not (fpath.is_file() and spath.is_file()):
        return False
    fdata, _ = existing(sim, "seb_forcing")
    sdata, _ = existing(sim, "seb")
    if fdata is None or sdata is None:
        return False
    try:
        _, _, fattrs = read_input_file(fpath)
        _, _, sattrs = read_input_file(spath)
    except ValueError:
        return False
    g_sw = group_path("seb_forcing", "sw")
    return g_sw in fdata and fattrs.get("component_signature_id") == sattrs["signature_id"]


def write_veg(sim, groups) -> Path:
    """Write ``veg.nc.inp``; new voxels (``i``, ``j``, ``k``), leaf area or levels (``zt``) invalidate ``veg_forcing.nc.inp``.

    The absorbed shortwave in veg_forcing depends on both.  A full run deletes (and logs) the
    stale veg_forcing file after the write; a single stage raises ``ValueError`` before writing.
    """
    veg_path, forcing = _path(sim, "veg"), _path(sim, "veg_forcing")
    g_veg = group_path("veg", "root")
    v_ijk = tuple(var_name("veg", "root", c) for c in ("i", "j", "k"))
    v_lad = var_name("veg", "root", "lad")
    v_zt = var_name("veg", "root", "zt")
    changed = False
    if forcing.is_file():
        try:
            old = read_input_file(veg_path)[1].get(g_veg, {}) if veg_path.is_file() else {}
        except ValueError:
            old = {}
        new = groups[g_veg]
        # i, j, k are exact.  lad is compared to 0.5e-6, half a unit of the %12.6f text a converted
        # case holds, (plus rtol 1e-9 for float noise): udprep's full-precision lad of the same
        # leaf area must not count as a change.
        same = lambda k: k in old and old[k].shape == new[k].shape  # noqa: E731
        changed = not (all(same(k) and np.array_equal(old[k], new[k]) for k in v_ijk)
                       and same(v_lad)
                       and np.allclose(old[v_lad], new[v_lad], rtol=1e-9, atol=0.5e-6 + 1e-12)
                       # the voxel k index refers to these heights: a new vertical grid
                       # (zsize, stretching) moves the voxels and changes the absorbed shortwave
                       and v_zt in old and same_levels(old[v_zt], new[v_zt]))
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
    return drop_group(
        sim,
        "udales_forcing",
        group_path("udales_forcing", "nudge"),
        f"{why}; set_nudging supplies it again",
    )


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
    g_init = group_path("udales", "init")
    v_zt = var_name("udales", "init", "zt")
    old = np.asarray(old_init[v_zt])
    if same_levels(old, zt):
        return old_init
    ufname = file_name("udales", sim.expnr)
    msg = (f"{g_init}/{v_zt} of {ufname} differs from the case's vertical grid "
           f"(sim.zt: zsize or stretching changed)")
    if not in_full_run(sim):
        raise ValueError(f"{what}: {msg}; the profiles in the file belong to the old levels. "
                         f"Rerun the preprocessing (UDPrep.run_all), or supply new profiles with "
                         f"prep.forcing.set_profiles, or delete the file")
    logger.warning("%s; replacing %s (custom profiles from set_profiles or a converted "
                   "prof.inp included) because the vertical grid changed", msg, g_init)
    drop_nudge(sim, "the vertical grid changed")
    return None
