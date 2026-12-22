from __future__ import annotations

import os
import time
import warnings
from datetime import datetime, timedelta
from typing import TYPE_CHECKING, Any, Dict, List, Tuple

from pathlib import Path

import numpy as np
from scipy import sparse

from exceptions import DependencyError
from udbase_inputs.schema import file_name, group_path, var_name
from . import _netcdf_io as _nc
from . import _radiation_compute
from ._section import Section, SectionSpec

if TYPE_CHECKING:
    # Only for annotations; the real import is lazy (numba JIT kernels) so this
    # module can be imported without triggering compilation.
    from .directshortwave import DirectShortwaveSolver
from .solar import (
    nsun_from_angles, solar_position, solar_position_backend, solar_state,
    solar_strength_ashrae,
)
from .shortwave_forcing import write_shortwave_forcing
from udgeom.view3d import (
    ViewFactorRepairLimits,
    ViewFactorRepairReport,
    compute_svf,
    read_view3d_output,
    repair_view_factors,
    resolve_view3d_exe,
    run_view3d,
    stl_to_view3d,
    validate_view_factors,
    write_view_factor_repair_report,
)

DEFAULTS: Dict[str, Any] = Section.load_defaults_json().get("radiation", {})
FIELDS: List[str] = list(DEFAULTS.keys())

# P11: the direct-shortwave solver (DirectShortwaveSolver.compute) raises when
# the sun's vertical component |cos(zenith)| falls below this floor (rays become
# near-horizontal). The timedep loops must therefore treat such steps as night
# (skip them) rather than let one sunrise/sunset step abort the whole run. Kept
# in sync with the ``abs(direction[2]) < 1e-2`` guard in directshortwave.py.
_MIN_SUN_VERTICAL = 1.0e-2


# ---------------------------------------------------------------------------
# Output-staleness signatures (P5)
#
# Shortwave outputs (Sdir.txt, netsw.inp) are cached on disk and reused when
# force=False. Without a signature, a sun-position sweep or a namelist change
# would silently return the FIRST run's results because the file simply exists.
# We store a tiny sidecar (`<file>.sig`) describing the inputs that produced the
# file, and only reuse the file when the signature still matches.
# ---------------------------------------------------------------------------


def _shortwave_signature(**inputs: Any) -> str:
    import json

    def _norm(v: Any) -> Any:
        if isinstance(v, (list, tuple, np.ndarray)):
            return [round(float(x), 8) for x in np.asarray(v, dtype=float).ravel()]
        if isinstance(v, float):
            return round(v, 8)
        return v

    return json.dumps({k: _norm(v) for k, v in inputs.items()}, sort_keys=True, default=str)


def _sig_path(data_path: Path) -> Path:
    p = Path(data_path)
    return p.with_name(p.name + ".sig")


def _read_sig(data_path: Path) -> str | None:
    try:
        return _sig_path(data_path).read_text(encoding="ascii")
    except OSError:
        return None


def _write_sig(data_path: Path, sig: str) -> None:
    _sig_path(data_path).write_text(sig, encoding="ascii")


class RadiationSection(Section):
    def __init__(
        self,
        name: str,
        values: Dict[str, Any],
        sim: Any | None = None,
        defaults: Dict[str, Any] | None = None,
    ) -> None:
        super().__init__(name, values, sim=sim, defaults=defaults)
        self._direct_sw_solver: DirectShortwaveSolver | None = None
        self._direct_sw_solver_cfg: Dict[str, Any] | None = None
        self._vf_cache: Any | None = None
        self._svf_cache: np.ndarray | None = None
        self._vf_cache_key: tuple | None = None
        self.view_factor_policy = os.environ.get(
            "UDALES_VIEW_FACTOR_POLICY", "repair"
        ).strip().lower()
        if self.view_factor_policy not in {"repair", "strict"}:
            raise ValueError(
                "UDALES_VIEW_FACTOR_POLICY must be 'repair' or 'strict'; got "
                f"{self.view_factor_policy!r}"
            )
        self.view_factor_repair_limits = ViewFactorRepairLimits()
        # (veg_data object, content token). The strong reference to the last
        # veg_data keeps its address alive so it cannot be recycled into a stale
        # solver key (P20: id() reuse after GC could silently reuse the solver).
        self._veg_key_cache: Tuple[Any, str] | None = None

    def run_all(self, force: bool = False) -> None:
        """Run radiation preprocessing steps."""
        if self.ltimedepsw:
            steps = [("run_short_wave_timedep", self.run_short_wave_timedep)]
        else:
            steps = [("run_short_wave", self.run_short_wave)]
        self.run_steps("radiation", steps, force=force)

    def save(self, force: bool = False) -> None:
        """
        Run radiation preprocessing and write updated parameters.
        """
        self.run_short_wave(force=force)
        self.run_short_wave_timedep(force=force)
        self.write_changed_params()

    def calc_direct_sw(
        self,
        nsun: np.ndarray,
        irradiance: float,
        method: str | None = None,
        **kwargs: Any,
    ) -> Tuple[np.ndarray, np.ndarray, Dict[str, float]]:
        """
        Compute direct shortwave using the requested method.

        Parameters
        ----------
        nsun : array-like, shape (3,)
            Vector pointing toward the sun.
        irradiance : float
            Direct normal irradiance [W/m^2].
        method : {"moller", "facsec", "scanline_f2py", "scanline_legacy"}, optional
            Dispatches to the corresponding implementation. Defaults to the
            backend selected by radiation.ishortwave.
            - ishortwave == 0 : "scanline_legacy" - compiles/runs the old standalone Fortran executable (no vegetation).
            - ishortwave == 1 : "scanline_f2py" - f2py scanline rasterization (no vegetation, fastest)
            - ishortwave == 2 : MATLAB-only scanline debug implementation; raises in Python.
            - ishortwave == 3 : "facsec" - ray casting with solid mask + facet-section reconstruction (accurate, cheaper)
            - ishortwave == 4 : "moller" - ray casting with Moller-Trumbore triangle hits (most accurate, most expensive)
        kwargs : dict
            Optional arguments that define the solver configuration:
            - ray_density (float): ray grid density (default radiation.ray_density)
            - periodic_xy (bool): periodic boundaries in x/y (default radiation.periodic_xy)
            - ray_jitter (float): jitter factor for ray positions (default radiation.ray_jitter)
            - veg_data (dict): vegetation data (default: loaded from sim)
            - resolution (float): scanline resolution override (scanline backends only)
            The solver is cached; changing any of these options recreates it.
        """
        default_resolution = None
        if method is None:
            method, default_resolution = self._shortwave_method()
        method_key = method.strip().lower()
        allowed_methods = {"moller", "facsec", "scanline_f2py", "scanline_legacy"}
        if method_key not in allowed_methods:
            hint = " Use scanline_f2py for the f2py scanline backend." if method_key == "scanline" else ""
            raise ValueError(
                f"Unknown direct shortwave method: {method}.{hint} "
                "Expected one of: facsec, moller, scanline_f2py, scanline_legacy."
            )

        veg_data = kwargs.pop("veg_data", self._get_veg_data())
        ray_density = kwargs.pop("ray_density", self.ray_density)
        periodic_xy = kwargs.pop("periodic_xy", self.periodic_xy)
        ray_jitter = kwargs.pop("ray_jitter", self.ray_jitter)
        resolution = kwargs.pop("resolution", default_resolution)
        if resolution is None and method_key in ("scanline_f2py", "scanline_legacy"):
            resolution = self.psc_res
        if kwargs:
            raise ValueError(f"Unknown direct shortwave options: {', '.join(sorted(kwargs.keys()))}")

        cfg = {
            "method": method_key,
            "ray_density": float(ray_density),
            "ray_jitter": float(ray_jitter),
            "veg_key": self._veg_data_key(veg_data),
        }
        if self._direct_sw_solver is None or self._direct_sw_solver_cfg != cfg:
            sim = self._require_sim()
            # Imported lazily: DirectShortwaveSolver pulls in the numba JIT
            # kernels, which must not be triggered merely by importing this
            # module (e.g. to reach the pure helpers or RadiationSection config).
            from .directshortwave import DirectShortwaveSolver
            self._direct_sw_solver = DirectShortwaveSolver(
                sim,
                method_key,
                ray_density=ray_density,
                ray_jitter=ray_jitter,
                veg_data=veg_data,
            )
            self._direct_sw_solver_cfg = cfg

        return self._direct_sw_solver.compute(
            nsun,
            irradiance,
            periodic_xy=periodic_xy,
            resolution=resolution,
        )

    def calc_direct_sw_moller(
        self,
        nsun: np.ndarray,
        irradiance: float,
        **kwargs: Any,
    ) -> Tuple[np.ndarray, np.ndarray, Dict[str, float]]:
        """Most accurate and most expensive: ray casting with Moller-Trumbore hits."""
        return self.calc_direct_sw(nsun, irradiance, method="moller", **kwargs)

    def calc_direct_sw_facsec(
        self,
        nsun: np.ndarray,
        irradiance: float,
        **kwargs: Any,
    ) -> Tuple[np.ndarray, np.ndarray, Dict[str, float]]:
        """Accurate and cheaper: ray casting on cell solids + facsec reconstruction."""
        return self.calc_direct_sw(nsun, irradiance, method="facsec", **kwargs)

    def calc_direct_sw_scanline(
        self,
        nsun: np.ndarray,
        irradiance: float,
        ray_density: float = 4.0,
        resolution: float | None = None,
    ) -> Tuple[np.ndarray, np.ndarray, Dict[str, float]]:
        """
        Scanline polygon rasterization via f2py-wrapped Fortran (no vegetation).
        """
        return self.calc_direct_sw(
            nsun,
            irradiance,
            method="scanline_f2py",
            ray_density=ray_density,
            resolution=resolution,
        )

    def solar_position(
        self,
        time_of_day: datetime | None = None,
    ) -> Dict[str, Any]:
        """
        Solar zenith and azimuth (degrees) with the backend selected by ``isolarpos``.

        Parameters
        ----------
        time_of_day : datetime, optional
            Timestamp to evaluate. Defaults to the date/time fields in the section.
        """
        if time_of_day is None:
            time_of_day = datetime(
                self.year,
                self.month,
                self.day,
                self.hour,
                self.minute,
                self.second,
            )
        return solar_position(
            time_of_day,
            self.longitude,
            self.latitude,
            self.timezone,
            self.elevation,
            backend=self.solar_backend,
        )

    @property
    def solar_backend(self) -> str:
        """Solar-position backend name from the namelist option ``isolarpos``."""
        return solar_position_backend(getattr(self, "isolarpos", 1))

    def calc_solar_state(
        self,
        *,
        backend: str | None = None,
        time_of_day: datetime | None = None,
    ) -> Tuple[np.ndarray, float, float, float, float]:
        """
        Compute solar state (nsun, zenith, azimuth, I, Dsky) based on isolar.

        ``backend`` defaults to the namelist option ``isolarpos``.

        Returns
        -------
        nsun : np.ndarray
            Unit vector pointing toward the sun in local coordinates.
        zenith : float
            Solar zenith angle [deg].
        azimuth_local : float
            Solar azimuth angle [deg] in local coordinates (solarazimuth - xazimuth).
        I : float
            Direct normal irradiance [W/m^2].
        Dsky : float
            Diffuse sky irradiance [W/m^2].
        """
        if self.isolar == 1:
            zenith = self.solarzenith
            azimuth_local = self.solarazimuth - self.xazimuth
            nsun = nsun_from_angles(zenith, azimuth_local)
            return nsun, zenith, azimuth_local, self.I, self.Dsky

        if self.isolar == 2:
            if time_of_day is None:
                time_of_day = datetime(
                    self.year,
                    self.month,
                    self.day,
                    self.hour,
                    self.minute,
                    self.second,
                )
            return solar_state(
                time_of_day,
                self.longitude,
                self.latitude,
                self.timezone,
                self.elevation,
                xazimuth=self.xazimuth,
                backend=self.solar_backend if backend is None else backend,
            )

        if self.isolar == 3:
            if time_of_day is None:
                time_of_day = datetime(
                    self.year,
                    self.month,
                    self.day,
                    self.hour,
                    self.minute,
                    self.second,
                )
            return self._solar_state_time(time_of_day)

        raise ValueError(f"Unsupported isolar value: {self.isolar}")

    def _condition_view_factors(
        self,
        vf,
        svf: np.ndarray | None = None,
    ) -> tuple[Any, np.ndarray, ViewFactorRepairReport | None]:
        """Validate or conservatively repair one View3D result."""
        sim = self._require_sim()
        areas = np.asarray(sim.geom.stl.area_faces, dtype=float)
        if self.view_factor_policy == "strict":
            sky = compute_svf(vf) if svf is None else np.asarray(svf, dtype=float)
            validate_view_factors(
                vf,
                sky,
                areas=areas,
                reciprocity_tolerance=(
                    self.view_factor_repair_limits.max_reciprocity_l1_relative
                ),
            )
            return vf, sky, None

        repaired, sky, report = repair_view_factors(
            vf,
            areas,
            limits=self.view_factor_repair_limits,
        )
        return repaired, sky, report

    def _view_factor_cache_key(
        self,
        stl_path: Path,
        stl_mtime: float | None,
        maxD: float,
        nfacets: int,
    ) -> tuple:
        return (
            str(stl_path),
            stl_mtime,
            self.view3d_out,
            float(maxD),
            nfacets,
            self.view_factor_policy,
            self.view_factor_repair_limits,
        )

    def _write_view_factors_nc(self, vf, svf: np.ndarray):
        """Write ``svf`` into ``geometry.nc.inp /facets`` and sparse COO into ``/viewfactors``."""
        sim = self._require_sim()
        vf_csr = vf.tocsr()
        vf_csr.sum_duplicates()
        vf_csr.eliminate_zeros()
        coo = vf_csr.tocoo()
        if coo.nnz:
            rows = coo.row.astype(np.int32) + np.int32(1)
            cols = coo.col.astype(np.int32) + np.int32(1)
            vals = coo.data.astype(np.float64)
            order = np.lexsort((cols, rows))
            rows = np.ascontiguousarray(rows[order], dtype=np.int32)
            cols = np.ascontiguousarray(cols[order], dtype=np.int32)
            vals = np.ascontiguousarray(vals[order], dtype=np.float64)
        else:
            rows = np.zeros(0, dtype=np.int32)
            cols = np.zeros(0, dtype=np.int32)
            vals = np.zeros(0, dtype=np.float64)

        svf_arr = np.ascontiguousarray(svf, dtype=np.float64).reshape(-1)
        _nc.merge_group_vars(
            sim,
            "geometry",
            group_path("geometry", "facets"),
            {var_name("geometry", "facets", "svf"): svf_arr},
        )
        _nc.write(
            sim,
            "geometry",
            {
                group_path("geometry", "viewfactors"): {
                    var_name("geometry", "viewfactors", "vf_row"): rows,
                    var_name("geometry", "viewfactors", "vf_col"): cols,
                    var_name("geometry", "viewfactors", "vf"): vals,
                }
            },
        )
        return vf_csr

    @staticmethod
    def _repair_warning(report: ViewFactorRepairReport, report_path: Path) -> str:
        return (
            "View3D open-domain closure repaired: "
            f"{report.overfull_rows} overfull rows, maximum row sum "
            f"{report.max_row_sum_before:.6g} -> "
            f"{report.max_row_sum_after:.6g}, materially overfull facet area "
            f"{report.materially_overfull_area_fraction:.3%}, removed exchange area "
            f"{report.exchange_area_reduction_fraction:.3%}. "
            f"Diagnostics: {report_path}"
        )

    def calc_view_factors(self, maxD: float | None = None, force: bool = False):
        """
        Export geometry, run View3D, and store sparse view factors + sky view factors in
        ``geometry.nc.inp`` (``/viewfactors`` and ``/facets/svf``).

        Parameters
        ----------
        maxD : float, optional
            Max ray distance passed to View3D. Defaults to None, meaning use
            radiation.maxD (the section default).
        force : bool
            If True, recompute and overwrite existing outputs.

        Returns
        -------
        vf : scipy.sparse.spmatrix
            View factor matrix.
        svf : np.ndarray
            Sky view factor per facet.
        paths : dict
            Paths for the generated files (vs3, geometry, repair_report).
        """
        sim = self._require_sim()
        if sim.geom is None or sim.geom.stl is None:
            raise RuntimeError("UDBase geometry not loaded; cannot run View3D")

        out_dir = Path(sim.path)

        if maxD is None:
            maxD = self.maxD
        maxD = float(maxD)

        vs3_path = out_dir / f"facets.{sim.expnr}.vs3"
        if self.view3d_out == 0:
            vf_tmp_path = out_dir / "vf.txt"
        elif self.view3d_out == 1:
            vf_tmp_path = out_dir / "vf.bin"
        elif self.view3d_out == 2:
            vf_tmp_path = out_dir / f"vfsparse.inp.{sim.expnr}"
        else:
            raise ValueError(f"Unsupported view3d_out: {self.view3d_out}")

        geom_path = out_dir / file_name("geometry", sim.expnr)
        repair_report_path = out_dir / f"view3d_repair.{sim.expnr}.json"

        paths = {
            "vs3": vs3_path,
            "geometry": geom_path,
            "repair_report": repair_report_path,
        }

        stl_path = Path(sim.path) / sim.stl_file
        stl_mtime = stl_path.stat().st_mtime if stl_path.exists() else None
        nfacets = sim.geom.stl.faces.shape[0]
        # Shared with calc_short_wave (same self._vf_cache storage): both cache
        # the identical (vf, svf) View3D result, so keep the key format identical
        # to let the two methods share entries. maxD is the validated per-call value.
        cache_key = self._view_factor_cache_key(
            stl_path, stl_mtime, maxD, nfacets
        )
        if self._vf_cache is not None and self._svf_cache is not None and self._vf_cache_key == cache_key:
            return self._vf_cache, self._svf_cache, paths

        g_facets = group_path("geometry", "facets")
        v_svf = var_name("geometry", "facets", "svf")
        g_vf = group_path("geometry", "viewfactors")
        v_vf_row = var_name("geometry", "viewfactors", "vf_row")
        v_vf_col = var_name("geometry", "viewfactors", "vf_col")
        v_vf = var_name("geometry", "viewfactors", "vf")

        if not force:
            geom_data, _ = _nc.existing(sim, "geometry")
            if (
                geom_data is not None
                and g_vf in geom_data
                and v_svf in geom_data.get(g_facets, {})
                and len(geom_data[g_facets][v_svf]) == nfacets
            ):
                print("[view3d] using existing output; external solver not run", flush=True)
                print(f"[view3d] facets: {nfacets}", flush=True)
                vf_grp = geom_data[g_vf]
                rows0 = np.asarray(vf_grp[v_vf_row], dtype=int) - 1
                cols0 = np.asarray(vf_grp[v_vf_col], dtype=int) - 1
                vals = np.asarray(vf_grp[v_vf], dtype=np.float64)
                vf = sparse.csr_matrix((vals, (rows0, cols0)), shape=(nfacets, nfacets))
                stored_svf = np.asarray(geom_data[g_facets][v_svf], dtype=np.float64).reshape(-1)
                vf, svf, repair_report = self._condition_view_factors(vf, stored_svf)
                sky_changed = not np.allclose(stored_svf, svf, rtol=0.0, atol=5.0e-8)
                if repair_report is not None and repair_report.repaired:
                    write_view_factor_repair_report(repair_report_path, repair_report)
                    warnings.warn(self._repair_warning(repair_report, repair_report_path))
                if sky_changed or (repair_report is not None and repair_report.repaired):
                    vf = self._write_view_factors_nc(vf, svf)
                print("[view3d] physical validation passed", flush=True)
                if not hasattr(vf, "nnz"):
                    raise TypeError("Expected sparse view-factor matrix with 'nnz' attribute")
                nnz = int(vf.nnz)
                sim.nnz = nnz
                print(f"[view3d] sparse entries: {nnz}", flush=True)
                self._vf_cache = vf
                self._svf_cache = svf
                self._vf_cache_key = cache_key
                return vf, svf, paths

        stl_to_view3d(stl_path, vs3_path, self.view3d_out, maxD=maxD, row=0, col=0)

        legacy_vs3_path = out_dir / "facets.vs3"
        if legacy_vs3_path != vs3_path and legacy_vs3_path.exists():
            legacy_vs3_path.unlink()

        view3d_exe = resolve_view3d_exe()
        if not view3d_exe.exists():
            raise FileNotFoundError(
                f"View3D executable not found at {view3d_exe}. "
                "Set VIEW3D_EXE or build tools/View3D to enable."
            )

        try:
            run_view3d(view3d_exe, vs3_path, vf_tmp_path, check=True, nfacets=nfacets)
            vf = read_view3d_output(vf_tmp_path, nfacets=nfacets, outformat=self.view3d_out)
        finally:
            if vf_tmp_path.exists():
                vf_tmp_path.unlink()

        vf, svf, repair_report = self._condition_view_factors(vf)
        if repair_report is not None and repair_report.repaired:
            write_view_factor_repair_report(repair_report_path, repair_report)
            warnings.warn(self._repair_warning(repair_report, repair_report_path))
        else:
            repair_report_path.unlink(missing_ok=True)
        print("[view3d] physical validation passed", flush=True)

        vf = self._write_view_factors_nc(vf, svf)
        if not hasattr(vf, "nnz"):
            raise TypeError("Expected sparse view-factor matrix with 'nnz' attribute")
        nnz = int(vf.nnz)
        sim.nnz = nnz
        print(f"[view3d] sparse entries: {nnz}", flush=True)
        self._vf_cache = vf
        self._svf_cache = svf
        self._vf_cache_key = cache_key

        return vf, svf, paths

    def calc_reflections_sw(
        self,
        sdir: np.ndarray,
        dsky: float,
        vf,
        svf: np.ndarray,
        albedo: np.ndarray,
        tol: float = 0.01,
        max_iter: int = 1000,
    ) -> np.ndarray:
        """Net shortwave incl. reflections (wrapper over
        :func:`_radiation_compute.net_shortwave_reflections`)."""
        return _radiation_compute.net_shortwave_reflections(
            sdir, dsky, vf, svf, albedo, tol=tol, max_iter=max_iter
        )
    def calc_short_wave(
        self,
        nsun: np.ndarray,
        irradiance: float,
        *,
        method: str | None = None,
        maxD: float | None = None,
        dsky: float | None = None,
        force: bool = False,
        return_vf: bool = False,
        **kwargs: Any,
    ):
        """
        Compute direct shortwave, view factors, and reflections.

        Parameters
        ----------
        nsun : array-like, shape (3,)
            Vector pointing toward the sun.
        irradiance : float
            Direct normal irradiance [W/m^2].
        method : {"moller", "facsec", "scanline_f2py", "scanline_legacy"}, optional
            Direct shortwave method to use. Defaults to the backend selected
            by radiation.ishortwave.
        maxD : float, optional
            Max distance for View3D view factors. Defaults to radiation.maxD.
        dsky : float, optional
            Diffuse sky irradiance [W/m^2]. Defaults to radiation.Dsky.
        force : bool
            If True, recompute and overwrite existing outputs.
        return_vf : bool
            If True, return (vf, svf) after S_dir, K_star, S_veg.
        kwargs : dict
            Forwarded to calc_direct_sw (e.g., ray_density, periodic_xy, ray_jitter).
            View factors are cached in memory between calls when geometry/maxD match.

        Returns
        -------
        sdir : np.ndarray
            Direct shortwave on facets [W/m^2].
        K_star : np.ndarray
            Net shortwave on facets including reflections [W/m^2].
        S_veg : np.ndarray or None
            Physical vegetation absorption power density per vegetation cell
            [W/m^3] (empty array for no-vegetation / scanline runs, or None on
            the cached-Sdir path where the solver is not re-run).
        vf : array-like or sparse matrix, optional
            View factor matrix between facets (only when return_vf=True).
        svf : np.ndarray, optional
            Sky view factor per facet (only when return_vf=True).
        """
        sim = self._require_sim()
        out_dir = Path(sim.path)

        sdir_path = out_dir / "Sdir.txt"
        seb_forcing_path = out_dir / file_name("seb_forcing", sim.expnr)

        if maxD is None:
            maxD = self.maxD
        dsky_sig = dsky if dsky is not None else self.Dsky
        stl_path = Path(sim.path) / sim.stl_file
        stl_mtime = stl_path.stat().st_mtime if stl_path.exists() else None
        # Signature of the inputs that determine Sdir/netsw; the cached files are
        # reused only while it matches (P5: a sun-position sweep must not keep
        # returning the first run's Sdir/netsw just because the files exist).
        sw_sig = _shortwave_signature(
            nsun=nsun, irradiance=irradiance, method=method,
            dsky=dsky_sig, maxD=maxD, stl_mtime=stl_mtime,
        )

        sdir = None
        s_veg = None
        if not force and sdir_path.exists() and _read_sig(sdir_path) == sw_sig:
            sdir = np.loadtxt(sdir_path)
        if sdir is None:
            sdir, s_veg, _ = self.calc_direct_sw(nsun, irradiance, method=method, **kwargs)
            np.savetxt(sdir_path, sdir, fmt="%8.2f")
            _write_sig(sdir_path, sw_sig)

        vf = None
        svf = None
        nfacets = sim.geom.stl.faces.shape[0]
        # Keep this key format identical to calc_view_factors: both share
        # self._vf_cache and cache the same (vf, svf), so a match must be comparable.
        cache_key = self._view_factor_cache_key(
            stl_path, stl_mtime, float(maxD), nfacets
        )
        if not force and self._vf_cache is not None and self._svf_cache is not None and self._vf_cache_key == cache_key:
            vf = self._vf_cache
            svf = self._svf_cache
        if vf is None or svf is None:
            vf, svf, _ = self.calc_view_factors(maxD=maxD, force=force)
            self._vf_cache = vf
            self._svf_cache = svf
            self._vf_cache_key = cache_key

        if dsky is None:
            dsky = self.Dsky
        albedo = sim.assign_prop_to_fac("al")

        g_sw = group_path("seb_forcing", "sw")
        v_netsw = var_name("seb_forcing", "sw", "netsw")
        k_star = None
        if not force and _read_sig(seb_forcing_path) == sw_sig:
            sf_data, _ = _nc.existing(sim, "seb_forcing")
            if (
                sf_data is not None
                and g_sw in sf_data
                and sf_data[g_sw][v_netsw].shape == (1, nfacets)
            ):
                k_star = np.asarray(sf_data[g_sw][v_netsw][0], dtype=np.float64).copy()
        if k_star is None:
            k_star = self.calc_reflections_sw(sdir, dsky, vf, svf, albedo)
            self.write_netsw(k_star)
            _write_sig(seb_forcing_path, sw_sig)

        if return_vf:
            return sdir, k_star, s_veg, vf, svf
        return sdir, k_star, s_veg

    def _seb_forcing_sw_ok(self, *, timedep: bool) -> bool:
        """True when ``seb_forcing.nc.inp /sw`` exists, drives ``seb.nc.inp``, and matches mode."""
        sim = self._require_sim()
        if not _nc.seb_forcing_sw_current(sim):
            return False
        sf_data, _ = _nc.existing(sim, "seb_forcing")
        g_sw = group_path("seb_forcing", "sw")
        v_time = var_name("seb_forcing", "sw", "time_sw")
        if sf_data is None or g_sw not in sf_data:
            return False
        n_times = int(sf_data[g_sw][v_time].size)
        if timedep:
            expected_nt = int(np.arange(0.0, self.runtime + 0.5 * self.dtSP, self.dtSP, dtype=float).size)
            return n_times == expected_nt
        return n_times == 1

    def run_short_wave(self, force: bool = False) -> None:
        """
        Compute and write single-step shortwave (Sdir + ``seb_forcing.nc.inp /sw``).
        """
        sim = self._require_sim()
        out_dir = Path(sim.path)

        sdir_path = out_dir / "Sdir.txt"
        forcing_path = out_dir / f"shortwave_forcing.{sim.expnr}.nc"
        # P5 remainder: validate that existing outputs still match the current
        # inputs before skipping. The signature is computed defensively so a
        # minimal sim never crashes here; a MISSING sidecar counts as valid
        # (backward compatible), only a genuine MISMATCH forces a recompute.
        sw_sig = self._shortwave_output_signature(timedep=False)
        stored_sig = _read_sig(sdir_path)
        if (
            not force
            and sdir_path.exists()
            and self._seb_forcing_sw_ok(timedep=False)
            and (stored_sig is None or stored_sig == sw_sig)
            and self._veg_forcing_ok()
        ):
            if not forcing_path.exists():
                start = datetime(self.year, self.month, self.day, self.hour, self.minute, self.second)
                _, zenith, azimuth, irradiance, dsky = self._solar_state_time(start)
                write_shortwave_forcing(
                    forcing_path,
                    np.array([0.0]), np.array([irradiance]), np.array([dsky]),
                    np.array([zenith]), np.array([azimuth]),
                    source=f"uDALES isolar={self.isolar}", start_time=start.isoformat(),
                )
            legacy_vs3_path = out_dir / "facets.vs3"
            if legacy_vs3_path.exists() and (out_dir / f"facets.{sim.expnr}.vs3").exists():
                legacy_vs3_path.unlink()
            return

        start = datetime(
            self.year,
            self.month,
            self.day,
            self.hour,
            self.minute,
            self.second,
        )
        nsun, zenith, azimuth, irradiance, dsky = self._solar_state_time(start)

        lscatter = self.lEB
        albedo = sim.assign_prop_to_fac("al")
        face_normals = sim.geom.stl.face_normals
        fss = (1.0 + face_normals[:, 2]) * 0.5 if not lscatter else None

        method, resolution = self._shortwave_method()
        vf = None
        svf = None
        if lscatter:
            vf, svf, _ = self.calc_view_factors(maxD=self.maxD)

        sdir, knet, s_veg = self._compute_knet(
            nsun,
            irradiance,
            dsky,
            method,
            resolution,
            lscatter,
            albedo,
            vf,
            svf,
            fss,
        )
        self.write_netsw(knet, s_veg=s_veg)
        np.savetxt(sdir_path, sdir, fmt="%8.2f")
        _write_sig(sdir_path, sw_sig)
        write_shortwave_forcing(
            forcing_path,
            np.array([0.0]), np.array([irradiance]), np.array([dsky]),
            np.array([zenith]), np.array([azimuth]),
            source=f"uDALES isolar={self.isolar}", start_time=start.isoformat(),
            overwrite=True,
        )

    def _timedep_shortwave_atmosphere(
        self, times: np.ndarray
    ) -> Tuple[datetime, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Evaluate the same solar inputs used by the timedep facet loop."""
        start = datetime(self.year, self.month, self.day, self.hour, self.minute, self.second)
        nt = times.size
        nsun_all = np.zeros((nt, 3), dtype=float)
        zenith_all = np.zeros(nt, dtype=float)
        azimuth_all = np.zeros(nt, dtype=float)
        irradiance_all = np.zeros(nt, dtype=float)
        dsky_all = np.zeros(nt, dtype=float)

        if self.isolar == 3:
            weather = self._read_weather_table(Path(self.weatherfname))
            date_val = int(start.strftime("%d%m%y"))
            rows = weather["date"] == date_val
            if not np.any(rows):
                raise ValueError(f"No weather data for date {date_val} in {self.weatherfname}")

            timedep_time = weather["TIME"][rows]
            timedep_zenith = weather["SOLAR"][rows]
            timedep_azimuth = weather["SOLAR_1"][rows] + 90.0
            timedep_I = weather["HELIOM"][rows]
            timedep_Dsky = weather["DIFSOLAR"][rows]

            shift = -start.hour
            timedep_zenith = np.roll(timedep_zenith, shift)
            timedep_azimuth = np.roll(timedep_azimuth, shift)
            timedep_I = np.roll(timedep_I, shift)
            timedep_Dsky = np.roll(timedep_Dsky, shift)

            x = np.concatenate([timedep_time, [86400.0]])
            zenith_all[:] = self._interp_makima(x, np.concatenate([timedep_zenith, [timedep_zenith[0]]]), times)
            azimuth_all[:] = self._interp_makima(x, np.concatenate([timedep_azimuth, [timedep_azimuth[0]]]), times) - self.xazimuth
            irradiance_all[:] = self._interp_makima(x, np.concatenate([timedep_I, [timedep_I[0]]]), times)
            dsky_all[:] = self._interp_makima(x, np.concatenate([timedep_Dsky, [timedep_Dsky[0]]]), times)

            for n in range(nt):
                if (zenith_all[n] < 90.0 and irradiance_all[n] > 0.0
                        and abs(np.cos(np.radians(zenith_all[n]))) >= _MIN_SUN_VERTICAL):
                    nsun_all[n] = nsun_from_angles(float(zenith_all[n]), float(azimuth_all[n]))
        else:
            for n, time_value in enumerate(times):
                when = start + timedelta(seconds=float(time_value))
                nsun, zenith, azimuth, irradiance, dsky = self._solar_state_time(when)
                nsun_all[n] = nsun
                zenith_all[n] = zenith
                azimuth_all[n] = azimuth
                irradiance_all[n] = irradiance
                dsky_all[n] = dsky

        return start, nsun_all, zenith_all, azimuth_all, irradiance_all, dsky_all

    def _veg_forcing_ok(self) -> bool:
        """A cached shortwave result is only reusable if veg_forcing.nc.inp still drives veg.nc.inp.

        The vegetation stage (or the stale-file purge of a full run) may have deleted it; the
        cached text outputs know nothing about that, so with trees on the shortwave is recomputed.
        """
        sim = self._require_sim()
        return not getattr(sim, "ltrees", False) or _nc.veg_forcing_current(sim)

    def run_short_wave_timedep(self, force: bool = False) -> None:
        """
        Compute and write time-dependent shortwave (``seb_forcing.nc.inp /sw`` + ``Sdir.nc``).
        """
        if not self.ltimedepsw:
            return

        sim = self._require_sim()
        out_dir = Path(sim.path)

        sdir_nc_path = out_dir / "Sdir.nc"
        seb_forcing_path = out_dir / file_name("seb_forcing", sim.expnr)
        timedepsveg_path = out_dir / f"timedepsveg.inp.{sim.expnr}"
        forcing_path = out_dir / f"shortwave_forcing.{sim.expnr}.nc"
        # P5 remainder: validate the cached outputs against the current inputs
        # (defensive signature; missing sidecar = valid, mismatch = recompute).
        sw_sig = self._shortwave_output_signature(timedep=True)
        stored_sig = _read_sig(seb_forcing_path)
        if (
            not force
            and sdir_nc_path.exists()
            and self._seb_forcing_sw_ok(timedep=True)
            and (stored_sig is None or stored_sig == sw_sig)
            and self._veg_forcing_ok()
        ):
            if timedepsveg_path.exists() or not sim.ltrees:
                if not forcing_path.exists():
                    cached_times = np.arange(0.0, self.runtime + 0.5 * self.dtSP, self.dtSP, dtype=float)
                    sf_data, _ = _nc.existing(sim, "seb_forcing")
                    g_sw = group_path("seb_forcing", "sw")
                    v_time = var_name("seb_forcing", "sw", "time_sw")
                    saved_times = np.asarray(sf_data[g_sw][v_time], dtype=float).reshape(-1)
                    if saved_times.shape != cached_times.shape or not np.allclose(
                        saved_times, cached_times, rtol=0.0, atol=0.005
                    ):
                        raise ValueError(
                            f"Cached {seb_forcing_path.name} {g_sw}/{v_time} does not match "
                            "runtime/dtSP; cannot archive its original shortwave forcing"
                        )
                    start, _, zenith, azimuth, irradiance, dsky = self._timedep_shortwave_atmosphere(cached_times)
                    write_shortwave_forcing(
                        forcing_path, cached_times, irradiance, dsky, zenith, azimuth,
                        source=f"uDALES isolar={self.isolar}", start_time=start.isoformat(),
                    )
                return

        tSP = np.arange(0.0, self.runtime + 0.5 * self.dtSP, self.dtSP, dtype=float)
        nt = tSP.size
        start, nsun_all, zenith_all, azimuth_all, irradiance_all, dsky_all = (
            self._timedep_shortwave_atmosphere(tSP)
        )

        lscatter = self.lEB
        albedo = sim.assign_prop_to_fac("al")
        face_normals = sim.geom.stl.face_normals
        fss = (1.0 + face_normals[:, 2]) * 0.5 if not lscatter else None

        method, resolution = self._shortwave_method()

        vf = None
        svf = None
        if lscatter:
            vf, svf, _ = self.calc_view_factors(maxD=float(self.maxD))

        sdir_all = np.zeros((albedo.size, nt), dtype=float)
        knet_all = np.zeros((albedo.size, nt), dtype=float)
        # The solver returns s_veg (veg_absorb) as an array of length nveg
        # (empty for no-veg / scanline runs), never None. nveg is generally
        # != nfcts, so s_veg_all is allocated lazily as (nveg, nt) on the first
        # daytime step that carries vegetation absorption. Left None when no
        # step has any vegetation, in which case no timedepsveg file is written.
        s_veg_all: np.ndarray | None = None

        for n, t_val in enumerate(tSP):
            solarzenith = float(zenith_all[n])
            irradiance = float(irradiance_all[n])
            if (
                solarzenith < 90.0
                and irradiance > 0.0
                and abs(np.cos(np.radians(solarzenith))) >= _MIN_SUN_VERTICAL
            ):
                step_start = time.perf_counter()
                sdir, knet, s_veg = self._compute_knet(
                    nsun_all[n],
                    irradiance,
                    float(dsky_all[n]),
                    method,
                    resolution,
                    lscatter,
                    albedo,
                    vf,
                    svf,
                    fss,
                )
                self._print_timedep_shortwave_progress(
                    n, nt, t_val, method, time.perf_counter() - step_start
                )
                sdir_all[:, n] = sdir
                knet_all[:, n] = knet
                if s_veg is not None and s_veg.size > 0:
                    if s_veg_all is None:
                        s_veg_all = np.zeros((s_veg.size, nt), dtype=float)
                    s_veg_all[:, n] = s_veg

        self._write_sdir_nc(sdir_nc_path, tSP, sdir_all)
        self.write_timedepsw(tSP, knet_all)
        if s_veg_all is not None:
            self._write_veg_sw(s_veg_all[:, 0])
            self.write_timedepsveg(tSP, s_veg_all)
        _write_sig(seb_forcing_path, sw_sig)
        write_shortwave_forcing(
            forcing_path, tSP, irradiance_all, dsky_all, zenith_all, azimuth_all,
            source=f"uDALES isolar={self.isolar}", start_time=start.isoformat(),
            overwrite=True,
        )

    @staticmethod
    def _print_timedep_shortwave_progress(
        index: int,
        total: int,
        model_time_seconds: float,
        method: str,
        wall_seconds: float,
    ) -> None:
        print(
            f"[shortwave {index + 1:3d}/{total}] "
            f"t={model_time_seconds:8.1f}s mode=direct "
            f"method={method} wall={wall_seconds:.3f}s",
            flush=True,
        )

    def _write_veg_sw(self, s_veg: np.ndarray) -> None:
        """Write constant vegetation absorbed shortwave to ``veg_forcing.nc.inp /sw``."""
        sim = self._require_sim()
        sw = np.ascontiguousarray(s_veg, dtype=np.float64).reshape(-1)
        if sw.size == 0:
            return
        _nc.write(
            sim,
            "veg_forcing",
            {
                group_path("veg_forcing", "sw"): {
                    var_name("veg_forcing", "sw", "time_sw"): np.zeros(1, dtype=np.float64),
                    var_name("veg_forcing", "sw", "sw"): sw.reshape(1, -1),
                }
            },
        )

    def write_timedepsw(self, tSP: np.ndarray, knet: np.ndarray) -> None:
        """Write time-dependent net shortwave to ``seb_forcing.nc.inp /sw`` at full precision.

        ``knet`` has shape ``(nfcts, nt)`` and is stored as ``(time_sw, nfcts)``.
        """
        sim = self._require_sim()
        t_arr = np.ascontiguousarray(tSP, dtype=np.float64).reshape(-1)
        netsw_arr = np.ascontiguousarray(np.asarray(knet, dtype=np.float64).T)
        _nc.write(
            sim,
            "seb_forcing",
            {
                group_path("seb_forcing", "sw"): {
                    var_name("seb_forcing", "sw", "time_sw"): t_arr,
                    var_name("seb_forcing", "sw", "netsw"): netsw_arr,
                }
            },
        )

    def write_timedepsveg(self, tSP: np.ndarray, s_veg: np.ndarray) -> None:
        """Write time-dependent vegetation absorption per vegetation cell (timedepsveg.inp.<expnr>)."""
        sim = self._require_sim()

        path = Path(sim.path) / f"timedepsveg.inp.{sim.expnr}"
        with path.open("w", encoding="ascii", newline="\n") as f:
            f.write(
                "# time-dependent vegetation absorption on vegetation cells [W/m3]. "
                "First line: times (1 x nt), then sveg (nveg x nt)\n"
            )
        with path.open("a", encoding="ascii", newline="\n") as f:
            np.savetxt(f, tSP[None, :], fmt="%9.2f")
            np.savetxt(f, s_veg, fmt="%9.4f")

    def write_netsw(self, knet: np.ndarray, s_veg: np.ndarray | None = None) -> None:
        """Write constant net shortwave on facets to ``seb_forcing.nc.inp /sw`` and the
        vegetation absorption to ``veg_forcing.nc.inp /sw`` (at full precision)."""
        sim = self._require_sim()
        knet_arr = np.ascontiguousarray(knet, dtype=np.float64).reshape(-1)
        seb_path = Path(sim.path) / file_name("seb", sim.expnr)
        if seb_path.is_file() or bool(getattr(sim, "lEB", False)) or s_veg is None or s_veg.size == 0:
            _nc.write(
                sim,
                "seb_forcing",
                {
                    group_path("seb_forcing", "sw"): {
                        var_name("seb_forcing", "sw", "time_sw"): np.zeros(1, dtype=np.float64),
                        var_name("seb_forcing", "sw", "netsw"): knet_arr.reshape(1, -1),
                    }
                },
            )
        if s_veg is not None and s_veg.size > 0:
            self._write_veg_sw(s_veg)

    def _require_sim(self):
        if self.sim is None:
            raise ValueError("RadiationSection requires a UDBase instance (sim).")
        return self.sim

    def _veg_data_key(self, veg_data: Dict[str, Any] | None) -> str | None:
        """Stable content token for the solver cache (P20).

        Keyed on the vegetation content, not ``id(veg_data)``: a recreated dict
        at a recycled address must not silently reuse a stale solver. The last
        token is memoised by object identity — and a strong reference to that
        object is retained — so the address cannot be recycled while cached and
        the (potentially large) hash is computed at most once per object.
        """
        if veg_data is None:
            return None
        cache = self._veg_key_cache
        if cache is not None and cache[0] is veg_data:
            return cache[1]
        token = self._hash_veg_data(veg_data)
        self._veg_key_cache = (veg_data, token)
        return token

    @staticmethod
    def _hash_veg_data(veg_data: Dict[str, Any]) -> str:
        import hashlib

        h = hashlib.blake2b(digest_size=16)
        try:
            points = np.ascontiguousarray(veg_data.get("points", []))
            h.update(str((points.shape, points.dtype.str)).encode("ascii"))
            h.update(points.tobytes())
            params = veg_data.get("params", {}) or {}
            for name in sorted(params):
                arr = np.ascontiguousarray(params[name])
                h.update(name.encode("ascii"))
                h.update(str((arr.shape, arr.dtype.str)).encode("ascii"))
                h.update(arr.tobytes())
        except Exception:
            # Unexpected veg_data shape: fall back to a per-object token so the
            # cache decision never crashes (still not raw id() reuse, since the
            # object is held strongly by the caller's memo entry).
            return f"unhashable-{id(veg_data):x}"
        return h.hexdigest()

    def _get_veg_data(self) -> Dict[str, Any] | None:
        sim = self._require_sim()
        ltree = sim.ltrees
        if not ltree:
            return None
        if hasattr(sim, "veg") and sim.veg is not None:
            return sim.veg
        if not hasattr(sim, "load_veg"):
            raise ValueError("Vegetation data not available; sim.load_veg() is required")
        return sim.load_veg(zero_based=True, cache=True)

    def _shortwave_method(self) -> Tuple[str, float | None]:
        if self.ishortwave == 2:
            raise ValueError(
                "ishortwave=2 is the MATLAB-only scanline debug implementation; "
                "use 1, 3, or 4 in Python."
            )
        if self.ishortwave == 0:
            return "scanline_legacy", self.psc_res
        if self.ishortwave == 1:
            return "scanline_f2py", self.psc_res
        if self.ishortwave == 3:
            return "facsec", None
        if self.ishortwave == 4:
            return "moller", None
        raise ValueError(
            f"Unsupported ishortwave value: {self.ishortwave}. "
            "Valid Python namelist values are 1 (scanline_f2py), "
            "3 (facsec), or 4 (moller)."
        )

    def _shortwave_output_signature(self, *, timedep: bool) -> str:
        """Signature of the inputs that determine run_short_wave[_timedep]'s
        outputs (Sdir/netsw or Sdir.nc/timedepsw).

        Computed DEFENSIVELY: every field is read via getattr with a fallback
        and the stl mtime / solver method lookups are wrapped, so signing never
        crashes on a minimal sim that lacks e.g. ``stl_file`` or ``ishortwave``.
        A MISSING sidecar is always treated as valid (backward compatible); only
        a genuine MISMATCH forces a recompute.
        """
        sim = self.sim

        def g(name: str, default: Any = None) -> Any:
            return getattr(self, name, default)

        stl_mtime = None
        try:
            stl_file = getattr(sim, "stl_file", None)
            if stl_file:
                stl_path = Path(sim.path) / stl_file
                if stl_path.exists():
                    stl_mtime = stl_path.stat().st_mtime
        except Exception:
            stl_mtime = None

        try:
            method, resolution = self._shortwave_method()
        except Exception:
            method, resolution = None, None

        return _shortwave_signature(
            kind="timedep" if timedep else "single",
            year=g("year"), month=g("month"), day=g("day"),
            hour=g("hour"), minute=g("minute"), second=g("second"),
            isolar=g("isolar"), isolarpos=g("isolarpos", 1),
            solarzenith=g("solarzenith"), solarazimuth=g("solarazimuth"),
            xazimuth=g("xazimuth"), I=g("I"), Dsky=g("Dsky"),
            longitude=g("longitude"), latitude=g("latitude"),
            timezone=g("timezone"), elevation=g("elevation"),
            weatherfname=g("weatherfname"),
            lEB=g("lEB"), method=method, resolution=resolution,
            maxD=g("maxD"), stl_mtime=stl_mtime,
            runtime=g("runtime"), dtSP=g("dtSP"),
        )

    def _solar_state_time(
        self,
        time_of_day: datetime,
    ) -> Tuple[np.ndarray, float, float, float, float]:
        if self.isolar == 1:
            zenith = self.solarzenith
            azimuth = self.solarazimuth - self.xazimuth
            nsun = nsun_from_angles(zenith, azimuth)
            return nsun, zenith, azimuth, self.I, self.Dsky

        if self.isolar == 2:
            zenith, azimuth = self.solar_position(time_of_day)
            azimuth = azimuth - self.xazimuth
            nsun = nsun_from_angles(zenith, azimuth)
            irradiance, dsky = solar_strength_ashrae(time_of_day.month, zenith)
            return nsun, zenith, azimuth, float(irradiance), float(dsky)

        if self.isolar == 3:
            weather = self._read_weather_table(Path(self.weatherfname))
            date_val = int(time_of_day.strftime("%d%m%y"))
            time_val = int(time_of_day.hour * 3600)
            rows = (weather["date"] == date_val) & (weather["time"] == time_val)
            if not np.any(rows):
                raise ValueError(
                    f"No weather data for date {date_val} and time {time_val} in {self.weatherfname}"
                )
            solarzenith = float(weather["SOLAR"][rows][0])
            solarazimuth = float(weather["SOLAR_1"][rows][0]) + 90.0
            irradiance = float(weather["HELIOM"][rows][0])
            dsky = float(weather["DIFSOLAR"][rows][0])
            azimuth = solarazimuth - self.xazimuth
            nsun = nsun_from_angles(solarzenith, azimuth)
            return nsun, solarzenith, azimuth, irradiance, dsky

        raise ValueError(f"Unsupported isolar value: {self.isolar}")

    def _compute_knet(
        self,
        nsun: np.ndarray,
        irradiance: float,
        dsky: float,
        method: str,
        resolution: float | None,
        lscatter: bool,
        albedo: np.ndarray,
        vf,
        svf: np.ndarray | None,
        fss: np.ndarray | None,
        *,
        timing: Dict[str, float] | None = None,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        if timing is not None:
            direct_wall_start = time.perf_counter()
            direct_cpu_start = time.process_time()
        sdir, s_veg, _ = self.calc_direct_sw(
            nsun,
            irradiance,
            method=method,
            resolution=resolution,
        )
        if timing is not None:
            timing["direct_wall_seconds"] = time.perf_counter() - direct_wall_start
            timing["direct_cpu_seconds"] = time.process_time() - direct_cpu_start
        if method == "scanline_f2py":
            # MATLAB's Fortran route writes Sdir.txt with f8.2 and reads it
            # back before computing Knet, so use the same precision here.
            sdir = np.round(sdir, 2)
        if timing is not None:
            net_wall_start = time.perf_counter()
            net_cpu_start = time.process_time()
        if lscatter:
            if vf is None or svf is None:
                raise ValueError("View factors are required for shortwave reflections")
            knet = self.calc_reflections_sw(sdir, dsky, vf, svf, albedo)
        else:
            if fss is None:
                raise ValueError("Fss is required for non-scattering shortwave")
            knet = _radiation_compute.net_shortwave_nonscattering(sdir, dsky, fss, albedo)
        if timing is not None:
            timing["net_wall_seconds"] = time.perf_counter() - net_wall_start
            timing["net_cpu_seconds"] = time.process_time() - net_cpu_start
        return sdir, knet, s_veg

    @staticmethod
    def _read_weather_table(path: Path) -> Dict[str, np.ndarray]:
        if not path.exists():
            raise FileNotFoundError(f"Weather file not found: {path}")

        with path.open("r", encoding="ascii", errors="ignore") as f:
            header = ""
            for line in f:
                if line.strip() and not line.strip().startswith("#"):
                    header = line.strip()
                    break
            if not header:
                raise ValueError(f"Weather file is empty: {path}")

            delimiter = "," if "," in header else None
            names = header.split(",") if delimiter == "," else header.split()
            names = [n.strip() for n in names]

            rows = []
            dropped = 0
            for line in f:
                if not line.strip() or line.strip().startswith("#"):
                    continue
                parts = line.split(",") if delimiter == "," else line.split()
                if len(parts) != len(names):
                    dropped += 1
                    continue
                rows.append([float(p) for p in parts])

        if dropped:
            warnings.warn(
                f"Weather file {path}: dropped {dropped} malformed row(s) "
                f"(column count != {len(names)} header fields)."
            )

        if not rows:
            raise ValueError(f"Weather file contains no data rows: {path}")

        data = np.asarray(rows, dtype=float)
        table = {name: data[:, i] for i, name in enumerate(names)}
        table["date"] = data[:, 0].astype(int)
        table["time"] = data[:, 1].astype(int)
        return table

    @staticmethod
    def _interp_makima(x: np.ndarray, y: np.ndarray, x_new: np.ndarray) -> np.ndarray:
        """Modified-Akima interpolation (wrapper over :func:`_radiation_compute.interp_makima`)."""
        return _radiation_compute.interp_makima(x, y, x_new)
    @staticmethod
    def _write_sdir_nc(path: Path, tSP: np.ndarray, sdir: np.ndarray) -> None:
        try:
            from netCDF4 import Dataset
        except ImportError as exc:
            raise DependencyError("netCDF4 is required to write Sdir.nc") from exc

        with Dataset(path, "w", format="NETCDF4") as ds:
            ds.createDimension("rows", sdir.shape[0])
            ds.createDimension("columns", sdir.shape[1])
            var_t = ds.createVariable("tSP", "f4", ("columns",))
            var_s = ds.createVariable("Sdir", "f4", ("rows", "columns"))
            var_t[:] = tSP.astype(np.float32)
            var_s[:, :] = sdir.astype(np.float32)


SPEC = SectionSpec(
    name="radiation",
    fields=FIELDS,
    defaults=DEFAULTS,
    section_cls=RadiationSection,
)
