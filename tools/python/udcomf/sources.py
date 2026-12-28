"""Names of the case files the comfort pipeline can read, and one loader for them.

Standard uDALES outputs (``stats_t``, ``stats_tkslice``, ``facEB``) are read
through the UDBase loaders. The warm-start merges of :mod:`udcomf_io` write
their own files beside them, ``merged_stats_tkslice.<expnr>.nc`` and
``merged_facEB.<expnr>.nc``, which hold only what the comfort indices need;
those are read directly here.
"""

from __future__ import annotations

from pathlib import Path

from netCDF4 import Dataset
import numpy as np

from udnetcdf import load_ncdata

MERGED_STATISTICS = "merged_stats_tkslice"
MERGED_FACETS = "merged_facEB"
STATISTICS_SOURCES = ("stats_t", "stats_tkslice", MERGED_STATISTICS)
FACET_SOURCES = ("facEB", MERGED_FACETS)

# Global attribute uDALES stamps on facEB files whose LWout is the outgoing
# (emitted + reflected) longwave for every record (uDALES #445).
RADIATION_CONVENTION = "Kdown_Kup_Ldown_Lup"


def source_path(sim, prefix: str) -> Path:
    return Path(sim.path) / f"{prefix}.{sim.expnr}.nc"


def load_statistics(sim, source: str, var: str, **kwargs) -> np.ndarray:
    """Read ``var`` from the chosen statistics file of the case."""
    if source not in STATISTICS_SOURCES:
        raise ValueError(f"source must be one of {list(STATISTICS_SOURCES)}")
    if source == "stats_t":
        return sim.load_stat_t(var, **kwargs)
    if source == "stats_tkslice":
        return sim.load_stat_tkslice(var, **kwargs)
    return load_ncdata(source_path(sim, source), var, **kwargs)


def facet_longwave_includes_reflection(path: Path) -> bool:
    """True when every LWout record in ``path`` includes reflected longwave."""
    with Dataset(path) as ds:
        return getattr(ds, "radiation_convention", None) == RADIATION_CONVENTION


def require_current_longwave(sim, source: str) -> None:
    """Reject facet output whose LWout lacks reflected longwave (pre-#445).

    Such files hold, in some or all records, only facet emission, and their
    surface energy balance omitted longwave reflections: the case must be rerun.
    """
    if source not in FACET_SOURCES:
        raise ValueError(f"source must be one of {list(FACET_SOURCES)}")
    if getattr(sim, "path", None) is None:
        return  # not backed by case files
    path = source_path(sim, source)
    try:
        current = facet_longwave_includes_reflection(path)
    except OSError:
        return  # missing or unreadable: the loader itself reports that
    if not current:
        if source == MERGED_FACETS:
            raise ValueError(
                f"{path.name} has no radiation_convention={RADIATION_CONVENTION} "
                "attribute: it was merged by an older udcomf, or from facEB files "
                "written before uDALES #445. Merge again (merge_facet_outputs); that "
                "rejects any source case that must be rerun."
            )
        raise ValueError(
            f"{path.name} has no radiation_convention={RADIATION_CONVENTION} "
            "attribute: some or all of its records were written before uDALES #445, "
            "which omitted longwave reflections between facets. Rerun the case."
        )


def load_facets(sim, source: str, var: str, **kwargs) -> np.ndarray:
    """Read ``var`` from the chosen facet energy-balance file of the case."""
    if source not in FACET_SOURCES:
        raise ValueError(f"source must be one of {list(FACET_SOURCES)}")
    if source == "facEB":
        return sim.load_fac_eb(var, **kwargs)
    return load_ncdata(source_path(sim, source), var, **kwargs)
