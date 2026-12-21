"""How the udprep stages write the NetCDF solver inputs (issue #437).

Every stage writes only its groups through ``udbase.write_input_groups``.  The signature comes from
the values the run holds in ``sim`` (the tutorial workflow overrides parameters in Python and
writes namoptions afterwards; the solver checks the files against namoptions).  This module adds
what the stages share: the full-run flag (``UDPrep.run_all`` deletes stale NetCDF files at its
start, a single stage refuses instead), cache invalidation on the UDBase instance, and the rule
that new vegetation voxels or leaf area invalidate ``veg_forcing.nc.inp``.
"""
from __future__ import annotations

import logging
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
    """Write ``veg.nc.inp``; new voxels (``i``, ``j``, ``k``) or leaf area invalidate ``veg_forcing.nc.inp``.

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
        changed = not all(k in old and old[k].shape == new[k].shape and np.array_equal(old[k], new[k])
                          for k in ("i", "j", "k", "lad"))
    if changed and not in_full_run(sim):
        raise ValueError(f"{veg_path.name}: the vegetation voxels (i, j, k) or leaf area (lad) "
                         f"change, but {forcing.name} was computed for the old ones; delete "
                         f"{forcing} or rerun the preprocessing (UDPrep.run_all) to rebuild it")
    path = write(sim, "veg", groups)
    if changed:
        logger.warning("deleting stale %s: the vegetation voxels or leaf area changed; the "
                       "radiation stage rebuilds it", forcing)
        forcing.unlink()
        _invalidate(sim, "veg_forcing")
    return path
