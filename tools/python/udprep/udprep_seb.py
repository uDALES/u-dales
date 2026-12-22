"""Facet surface-temperature preprocessing for uDALES.

Writes initial facet node temperatures into ``/init`` of ``seb.nc.inp``
(``facnode_offset`` and ``facT``), used by the energy balance and
fixed-temperature/stability wall routines at startup.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List
import warnings

import numpy as np

from exceptions import DependencyError
from udbase_inputs.schema import file_name, group_path, var_name

from . import _netcdf_io as _nc
from ._section import Section, SectionSpec

DEFAULTS: Dict[str, Any] = Section.load_defaults_json().get("seb", {})
FIELDS: List[str] = list(DEFAULTS.keys())


class SEBSection(Section):
    def _needs_facet_temperature_file(self) -> bool:
        """Return whether the solver will read ``seb.nc.inp /init`` for this setup."""
        sim = self.sim
        if sim is None:
            raise ValueError("UDBase instance must be provided")

        if sim.iwallmom == 2 and ((not sim.ltempeq) or sim.iwalltemp == 1):
            warnings.warn(
                "Changing to neutral wall function: iwallmom=2 requires an "
                "evolved air temperature and a facet wall temperature, but current "
                f"namoptions has ltempeq={sim.ltempeq} and iwalltemp={sim.iwalltemp}. "
                "Setting iwallmom=3 for preprocessing.",
                stacklevel=2,
            )
            sim.iwallmom = 3

        return sim.lEB or sim.iwallmom == 2 or sim.iwalltemp == 2 or sim.iwallmoist == 2

    def run_all(self) -> None:
        """Write facet-temperature initialization data into ``seb.nc.inp /init`` when needed."""
        sim = self.sim
        if sim is None:
            raise ValueError("UDBase instance must be provided")

        if not self._needs_facet_temperature_file():
            return

        if self.lfacTlyrs:
            steps = [("write_Tfacinit_layers", self.write_Tfacinit_layers)]
        else:
            steps = [("write_Tfacinit", self.write_Tfacinit)]
        self.run_steps("seb", steps)

    def _refuse_stale_seb(self) -> Dict[str, Dict[str, np.ndarray]] | None:
        """Return existing ``seb.nc.inp`` groups if current, None if absent, or raise if stale."""
        sim = self.sim
        seb_path = Path(sim.path) / file_name("seb", sim.expnr)
        if not seb_path.is_file():
            return None
        data, why = _nc.existing(sim, "seb")
        if data is None:
            raise ValueError(
                f"{seb_path.name}: {why}; delete {seb_path.name} or rerun the "
                "preprocessing (UDPrep.run_all) to rebuild it"
            )
        return data

    def _load_facets(self) -> np.ndarray:
        """Load per-facet wall/material type IDs from ``sim.facet_types`` or ``geometry.nc.inp``."""
        sim = self.sim
        if getattr(sim, "facet_types", None) is not None:
            facets = np.asarray(sim.facet_types, dtype=int).reshape(-1)
            if facets.size > 0:
                return facets

        geom_data, why = _nc.existing(sim, "geometry")
        g_facets = group_path("geometry", "facets")
        v_facets = var_name("geometry", "facets", "facets")
        if geom_data is not None and g_facets in geom_data and v_facets in geom_data[g_facets]:
            return np.asarray(geom_data[g_facets][v_facets], dtype=int).reshape(-1)

        facs = getattr(sim, "facs", None)
        if isinstance(facs, dict) and "typeid" in facs:
            facets = np.asarray(facs["typeid"], dtype=int).reshape(-1)
            if facets.size > 0:
                return facets

        if getattr(sim, "nfcts", None) is not None and int(sim.nfcts) <= 0:
            return np.empty(0, dtype=int)

        raise ValueError(
            f"Cannot determine facet types to build {group_path('seb', 'init')} of "
            f"{file_name('seb', sim.expnr)}: {why}; run prep.ibm.write_facets() first"
        )

    def _load_nfaclyrs(self, seb_data: Dict[str, Dict[str, np.ndarray]] | None) -> int:
        """Load thermal layer count from ``seb.nc.inp /materials/nlayers`` (fallback ``sim.nfaclyrs``)."""
        sim = self.sim
        g_mat = group_path("seb", "materials")
        v_nlayers = var_name("seb", "materials", "nlayers")
        if seb_data is not None and g_mat in seb_data and v_nlayers in seb_data[g_mat]:
            nlayers = np.asarray(seb_data[g_mat][v_nlayers], dtype=int).reshape(-1)
            if nlayers.size == 0:
                raise ValueError(f"{file_name('seb', sim.expnr)} {g_mat}/{v_nlayers} is empty")
            if np.unique(nlayers).size != 1:
                raise ValueError(
                    f"{file_name('seb', sim.expnr)} {g_mat}/{v_nlayers} has non-uniform layer "
                    "counts across materials, which is not yet supported"
                )
            k = int(nlayers[0])
        else:
            k = int(getattr(sim, "nfaclyrs", 3))
        if k <= 0:
            raise ValueError(f"nfaclyrs must be positive, got {k}")
        return k

    def _boundary_temperatures(self) -> tuple[float, float, float]:
        """Return ``(bldT, flrT, waterT_effective)`` matching ``initfac.f90``."""
        sim = self.sim
        bldT = float(getattr(sim, "bldT", 0.0))
        flrT = float(getattr(sim, "flrT", 0.0))
        waterT = float(getattr(sim, "waterT", -1.0))
        if waterT < 0.0:
            waterT = flrT
        return bldT, flrT, waterT

    def _write_init_group(self, facT_2d: np.ndarray) -> Path:
        """Flatten ``(nfcts, nfaclyrs+1)`` node temperatures to CSR and write ``seb.nc.inp /init``."""
        sim = self.sim
        nfcts, nnodes = facT_2d.shape
        facnode_offset = np.arange(nfcts + 1, dtype=np.int32) * np.int32(nnodes)
        facT_flat = np.ascontiguousarray(facT_2d.reshape(-1), dtype=np.float64)
        g_init = group_path("seb", "init")
        return _nc.write(
            sim,
            "seb",
            {
                g_init: {
                    var_name("seb", "init", "facnode_offset"): facnode_offset,
                    var_name("seb", "init", "facT"): facT_flat,
                }
            },
        )

    def write_Tfacinit(self) -> None:
        """Build initial facet node temperatures and write ``seb.nc.inp /init`` at full precision."""
        sim = self.sim
        if sim is None:
            raise ValueError("UDBase instance must be provided")

        seb_data = self._refuse_stale_seb()
        facets = self._load_facets()
        nfcts = facets.size
        if nfcts <= 0:
            raise ValueError("nfcts must be positive to write initial facet temperatures")
        nfaclyrs = self._load_nfaclyrs(seb_data)
        bldT, flrT, waterT = self._boundary_temperatures()

        T0 = float(self.facT)
        inner = np.where(facets > 0, bldT, flrT)
        facT_2d = np.empty((nfcts, nfaclyrs + 1), dtype=np.float64)
        facT_2d[:, 0] = T0
        facT_2d[:, nfaclyrs] = inner
        # Match initfac.f90: facT(n, j) = Tfacinit(n) - (Tfacinit(n) - inner) / nfaclyrs * (j - 1)
        for j in range(1, nfaclyrs):
            facT_2d[:, j] = T0 - (T0 - inner) / nfaclyrs * j

        is_water = (facets <= -20) & (facets > -30)
        if np.any(is_water):
            facT_2d[is_water, :] = waterT

        self._write_init_group(facT_2d)

    def write_Tfacinit_layers(self) -> None:
        """Build initial facet node temperatures from ``facT_file`` and write ``seb.nc.inp /init``."""
        sim = self.sim
        if sim is None:
            raise ValueError("UDBase instance must be provided")

        seb_data = self._refuse_stale_seb()

        facT_file = self.facT_file
        if not facT_file:
            raise ValueError("facT_file is required for layered facet temperatures")

        facT_path = Path(facT_file)
        if not facT_path.is_absolute():
            facT_path = Path(sim.path) / facT_path
        if not facT_path.exists():
            raise FileNotFoundError(f"facT_file not found: {facT_path}")

        try:
            from netCDF4 import Dataset
        except ImportError as exc:
            raise DependencyError("netCDF4 is required to read facT_file") from exc

        with Dataset(facT_path, "r") as ds:
            if "T" not in ds.variables:
                raise ValueError("facT_file missing variable 'T'")
            Tfac = ds.variables["T"][:]

        # Tfacinit_layers takes the last slice via Tfac[:, :, -1]. Require
        # exactly 3D so that a differently-shaped array is rejected rather than
        # silently mis-sliced (P27).
        if Tfac.ndim != 3:
            raise ValueError(
                "facT_file variable 'T' must be 3D with axis order "
                f"(nfcts, ntimes, nlayers); got {Tfac.ndim}D shape {tuple(Tfac.shape)}"
            )

        Tfacinit_layers = np.asarray(Tfac[:, :, -1], dtype=np.float64)
        facets = self._load_facets()
        nfcts = facets.size
        nfaclyrs = self._load_nfaclyrs(seb_data)
        if Tfacinit_layers.shape != (nfcts, nfaclyrs):
            raise ValueError(
                f"facT_file slice shape {Tfacinit_layers.shape} does not match "
                f"(nfcts={nfcts}, nfaclyrs={nfaclyrs})"
            )

        bldT, flrT, waterT = self._boundary_temperatures()
        facT_2d = np.empty((nfcts, nfaclyrs + 1), dtype=np.float64)
        facT_2d[:, :nfaclyrs] = Tfacinit_layers
        facT_2d[:, nfaclyrs] = np.where(facets > 0, bldT, flrT)

        is_water = (facets <= -20) & (facets > -30)
        if np.any(is_water):
            facT_2d[is_water, :] = waterT

        self._write_init_group(facT_2d)


SPEC = SectionSpec(name="seb", fields=FIELDS, defaults=DEFAULTS, section_cls=SEBSection)
