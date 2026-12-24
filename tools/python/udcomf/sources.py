"""Names of the case files the comfort pipeline can read, and one loader for them.

Standard uDALES outputs (``stats_t``, ``stats_tkslice``, ``facEB``) are read
through the UDBase loaders. The warm-start merges of :mod:`udcomf_io` write
their own files beside them, ``merged_stats_tkslice.<expnr>.nc`` and
``merged_facEB.<expnr>.nc``, which hold only what the comfort indices need;
those are read directly here.
"""

from __future__ import annotations

from pathlib import Path
import warnings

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


def warn_if_legacy_longwave(sim, source: str) -> None:
    """Warn when facet LWout lacks reflected longwave (pre-#445 records).

    Such records hold only facet emission, so receptor longwave and the mean
    radiant temperature built from it are biased low where facets see facets.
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
        warnings.warn(
            f"{path.name}: LWout has no radiation_convention={RADIATION_CONVENTION} "
            "attribute, so some or all records predate uDALES #445 and hold facet "
            "emission only, without reflected longwave. Receptor longwave and MRT "
            "from those records are biased low; rerun the case to correct them.",
            stacklevel=2,
        )


def load_facets(sim, source: str, var: str, **kwargs) -> np.ndarray:
    """Read ``var`` from the chosen facet energy-balance file of the case."""
    if source not in FACET_SOURCES:
        raise ValueError(f"source must be one of {list(FACET_SOURCES)}")
    if source == "facEB":
        return sim.load_fac_eb(var, **kwargs)
    return load_ncdata(source_path(sim, source), var, **kwargs)
