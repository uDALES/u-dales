"""Large-scale forcing and initial condition preprocessing for uDALES.

Generates the initial profiles (``/init`` of udales.nc.inp) and the large-scale forcing
(``/largescale`` of udales_forcing.nc.inp), formerly prof.inp and lscale.inp: initial profiles of
velocity, temperature, moisture, and TKE together with vertical profiles
of large-scale forcings (pressure-gradient, volume-flow-rate, profile, or
Coriolis forcing, subsidence, and radiation-cooling).
"""
from __future__ import annotations

import logging
import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
from scipy.interpolate import CubicSpline

from udbase_inputs.schema import file_name, group_path, var_name

from . import _netcdf_io as _nc
from ._section import Section, SectionSpec
from ._user_arrays import as_array

logger = logging.getLogger(__name__)

DEFAULTS: Dict[str, Any] = Section.load_defaults_json().get("forcing", {})
FIELDS: List[str] = list(DEFAULTS.keys())

# /largescale semantic variable ids (lscale.inp columns 2-10)
_LSCALE_IDS = ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar")
_INIT_PROFILE_IDS = ("thl", "qt", "u", "v", "tke")


class ForcingSection(Section):
    def run_all(self) -> None:
        """Run initial condition and large-scale forcing preprocessing steps."""
        if self.idriver == 2:
            steps = [
                ("generate_prof", self.generate_prof),
                ("write_prof", self.write_prof),
                ("update_prof", self._update_prof_from_driver),
                ("generate_lscale", self.generate_lscale),
                ("write_lscale", self.write_lscale),
            ]
        elif self.ltimedepnudge and self._nudge_supplied():
            logger.info("%s of %s exists (set_nudging): the initial "
                        "profiles are not updated from profsourcefile",
                        group_path("udales_forcing", "nudge"),
                        file_name("udales_forcing", self.expnr))
            steps = [
                ("generate_prof", self.generate_prof),
                ("write_prof", self.write_prof),
                ("generate_lscale", self.generate_lscale),
                ("write_lscale", self.write_lscale),
            ]
        elif self.ltimedepnudge:
            steps = [
                ("generate_prof", self.generate_prof),
                ("write_prof", self.write_prof),
                ("update_prof", self._update_prof_from_nudge_data),
                ("generate_lscale", self.generate_lscale),
                ("write_lscale", self.write_lscale),
            ]
        else:
            steps = [
                ("generate_prof", self.generate_prof),
                ("write_prof", self.write_prof),
                ("generate_lscale", self.generate_lscale),
                ("write_lscale", self.write_lscale),
            ]
        self.run_steps("forcing", steps)

    def _nudge_supplied(self) -> bool:
        """True when a matching udales_forcing.nc.inp already holds ``/nudge`` (set_nudging)."""
        existing, _ = _nc.existing(self.sim, "udales_forcing")
        return existing is not None and group_path("udales_forcing", "nudge") in existing

    def generate_prof(self) -> None:
        """Generate initial vertical profiles (generate_prof in MATLAB)."""
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")

        pr = np.zeros((self.ktot, 6), dtype=float)
        
        pr[:, 0] = self.zt

        lapse = float(self.lapse)
        if lapse:
            thl = np.zeros(self.ktot, dtype=float)
            thl[0] = float(self.thl0)
            for k in range(self.ktot - 1):
                thl[k + 1] = thl[k] + lapse * (self.dzt[k] + self.dzt[k+1]) * 0.5
            pr[:, 1] = thl
        else:
            pr[:, 1] = float(self.thl0)

        pr[:, 2] = float(self.qt0)
        pr[:, 3] = float(self.u0)
        pr[:, 4] = float(self.v0)
        pr[:, 5] = float(self.tke)
        
        self.sim.pr = pr

    def _update_prof_from_driver(self) -> None:
        """Update self.sim.pr with driver simulation output if idriver=2."""
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        self.update_prof_from_driver(self.driverjobnr, self.driveroutpath, self.drivertimeidx)

    def _update_prof_from_nudge_data(self) -> None:
        """Update self.sim.pr with nudging data."""
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        self.update_prof_from_nudge_data(self.profsourcefile)

    def update_prof_from_nudge_data(
            self,
            profsourcefile: str) -> None:
        """Update the initial profiles with nudging data."""
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")

        def _warn_keep_original(reason: str) -> None:
            warnings.warn(
                f"Profile sourcefile {profsourcefile!r} is {reason}; "
                "original initial profiles are kept without updating although time dependent nudging is true.",
                stacklevel=1,
            )
        
        try:
            pr = self.sim.load_prof()
        except FileNotFoundError as exc:
            raise FileNotFoundError(
                f"initial profiles ({group_path('udales', 'init')} of "
                f"{file_name('udales', self.expnr)}) not found for "
                f"updating from nudge data: {exc}") from exc
        
        if profsourcefile is None or not str(profsourcefile).strip():
            _warn_keep_original("empty or not set")
            return

        path = Path(profsourcefile)
        if not path.is_absolute():
            path = Path(self.path) / path
        if not path.is_file():
            _warn_keep_original(f"not a valid file at {path}")
            return

        try:
            prdata = self.sim.read_matrix(path, 1)
        except Exception as exc:
            _warn_keep_original(f"invalid ({exc})")
            return

        prdata = np.asarray(prdata, dtype=float)
        if prdata.size == 0:
            _warn_keep_original("empty")
            return
        prdata = np.atleast_2d(prdata)
        if prdata.shape[1] < 5:
            _warn_keep_original(f"invalid; expected at least 5 columns, found {prdata.shape[1]}")
            return
        prdata = prdata[:, :5]

        if prdata[0, 0] > 0:
            surface_thl = float(self.thl0)
            prdata = np.vstack(([0.0, 0.0, 0.0, surface_thl, 0.0], prdata))
        if prdata.shape[0] < 2 or np.any(np.diff(prdata[:, 0]) <= 0):
            _warn_keep_original("invalid; height column must contain at least two strictly increasing values")
            return

        try:
            pr[:, 1] = CubicSpline(prdata[:, 0], prdata[:, 3])(pr[:, 0])
            pr[:, 2] = CubicSpline(prdata[:, 0], prdata[:, 4])(pr[:, 0])
            pr[:, 3] = CubicSpline(prdata[:, 0], prdata[:, 1])(pr[:, 0])
            pr[:, 4] = CubicSpline(prdata[:, 0], prdata[:, 2])(pr[:, 0])
        except Exception as exc:
            _warn_keep_original(f"invalid ({exc})")
            return

        warnings.warn(f"Using profile sourcefile {path} for prof.inp generation with time dependent nudging.", stacklevel=1)
        self.sim.pr = pr
        self.write_prof(force=True)  # overwrite /init with the updated profiles

    @staticmethod
    def _driver_profile_on_grid(zdriver: np.ndarray, values: np.ndarray, ztarget: np.ndarray) -> np.ndarray:
        """Return a driver profile on the cell centres *ztarget* of this case.

        The driver and the driven simulation may use different vertical grids
        (different ktot or stretching). Copying by level index would then assign
        values to the wrong heights, so the profile is interpolated linearly
        unless the two sets of cell centres coincide. Target levels outside the
        driver range take the nearest driver value.
        """
        zdriver = np.asarray(zdriver, dtype=float).reshape(-1)
        values = np.asarray(values, dtype=float).reshape(-1)
        ztarget = np.asarray(ztarget, dtype=float).reshape(-1)
        if zdriver.size != values.size:
            raise ValueError(
                f"driver profile has {values.size} levels but its zt coordinate has {zdriver.size}"
            )
        if zdriver.size == ztarget.size and np.allclose(zdriver, ztarget, rtol=1e-5, atol=1e-8):
            return values.copy()
        if ztarget.min() < zdriver.min() - 1e-8 or ztarget.max() > zdriver.max() + 1e-8:
            warnings.warn(
                "Target grid extends beyond the driver cell centres "
                f"({zdriver.min():.6g}..{zdriver.max():.6g} m); nearest driver values are used there.",
                stacklevel=2,
            )
        return np.interp(ztarget, zdriver, values)

    def update_prof_from_driver(
        self,
        driverjobnr: str,
        driveroutpath: str,
        drivertimeidx: Optional[int]) -> None:
        """Overwrite the initial profiles thl, qt, u, v, tke with time-averaged driver simulation output.

        Loads stats_xyt.<driverjobnr>.nc from *driveroutpath* and replaces the thl,
        qt, u, v, and tke columns of *pr* with the slice at *drivertimeidx*.
        Issues a warning and leaves *pr* unchanged if the file is missing or the
        index is out of range.
        """
        from udbase import UDBase

        if self.sim is None:
            raise ValueError("UDBase instance must be provided")

        try:
            pr = self.sim.load_prof()
        except FileNotFoundError as exc:
            raise FileNotFoundError(
                f"initial profiles ({group_path('udales', 'init')} of "
                f"{file_name('udales', self.expnr)}) not found for "
                f"updating from driver output: {exc}") from exc
        
        path = Path(driveroutpath) / f"stats_xyt.{driverjobnr}.nc"
        if not path.exists():
            warnings.warn(
                f"Driver output file {path} not found; original initial profiles are kept without updating.",
                stacklevel=1,
            )
            return

        simdriver = UDBase(driverjobnr, driveroutpath, load_geometry=False, suppress_load_warnings=True)
        u   = simdriver.load_stat_xyt('u')
        v   = simdriver.load_stat_xyt('v')
        thl = simdriver.load_stat_xyt('thl')
        qt  = simdriver.load_stat_xyt('qt')
        tke = simdriver.load_stat_xyt('tke')

        if drivertimeidx is not None and 0 < drivertimeidx <= u.shape[1]:
            warnings.warn(
                f"Using driver simulation output stats_xyt.{driverjobnr}.nc data "
                "for prof.inp generation.",
                stacklevel=1,
            )
            zdriver = np.asarray(simdriver.load_stat_xyt('zt'), dtype=float).reshape(-1)
            columns = (thl, qt, u, v, tke)
            for col, data in enumerate(columns, start=1):
                pr[:, col] = self._driver_profile_on_grid(zdriver, data[:, drivertimeidx - 1], pr[:, 0])
        else:
            warnings.warn(
                "drivertimeidx is not set or out of bounds for driver output; "
                "original initial profiles are kept without updating.",
                stacklevel=1,
            )
            return

        self.sim.pr = pr
        self.write_prof(force=True)  # overwrite /init with the updated profiles

    def write_prof(self, force: bool = False) -> None:
        """Write the initial profiles to ``/init`` of udales.nc.inp.

        The values are written at full precision.
        An existing ``/init`` of a file whose signature matches the case is kept unless
        ``force``; the scalar profiles ``/init/sv`` of such a file survive a rewrite.
        """
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")

        g_init = group_path("udales", "init")
        v_zt = var_name("udales", "init", "zt")
        v_sv = var_name("udales", "init", "sv")
        ufname = file_name("udales", self.expnr)

        existing, why = _nc.existing(self.sim, "udales")
        old_init = None if existing is None else existing.get(g_init)
        with _nc.forcing_rollback(self.sim):     # a failing write leaves /nudge in place
            if not force:
                pr0 = np.asarray(self.pr, dtype=float)[:, 0]
                old_init = _nc.keep_init(self.sim, old_init, "write_prof", zt=pr0)
            if old_init is not None and not force:
                warnings.warn(
                    f"{g_init} of {ufname} in {self.path} already exists; "
                    "NOT overwriting.", stacklevel=1)
                return
            text = Path(self.path) / f"prof.inp.{self.expnr}"
            if old_init is None and text.is_file():
                warnings.warn(
                    f"{text.name} exists but is ignored: the solver reads {g_init} of {ufname}; "
                    "convert the text (ud_inp2nc / udbase.convert_legacy_inputs) or set the "
                    "profiles with prep.forcing.set_profiles.", stacklevel=1)
            pr = np.asarray(self.pr, dtype=float)
            init = {v_zt: pr[:, 0].copy()}
            same_grid = old_init is not None and _nc.same_levels(old_init[v_zt], init[v_zt])
            if force and old_init is not None and not same_grid:
                _nc.drop_nudge(self.sim, "the vertical grid changed")
            for col, vid in enumerate(_INIT_PROFILE_IDS, start=1):
                init[var_name("udales", "init", vid)] = pr[:, col].copy()
            if old_init is not None and v_sv in old_init and same_grid:
                init[v_sv] = old_init[v_sv]
            _nc.write(self.sim, "udales", {g_init: init})

    def set_profiles(self, thl, qt, u, v, tke, sv=None) -> Path:
        """Write user-supplied initial profiles to ``/init`` of udales.nc.inp, replacing it.

        ``thl``, ``qt``, ``u``, ``v``, ``tke`` are 1-D arrays of shape ``(ktot,)`` on the case's
        full levels ``zt``; ``sv`` has shape ``(nsv, ktot)`` and is required when ``nsv > 0``.
        Values are stored as given (float64, no rounding); ``zt`` is ``sim.zt``.  If the vertical
        grid changed, an existing ``/nudge`` is removed.  A later ``write_prof`` (or a full ``run_all`` with an unchanged signature and
        vertical grid) keeps these profiles; ``write_prof(force=True)`` replaces them.  The file's
        other groups (e.g. ``/ibm``) stay.
        """
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        g_init = group_path("udales", "init")
        v_zt = var_name("udales", "init", "zt")
        v_sv = var_name("udales", "init", "sv")
        ktot, nsv = int(self.sim.ktot), int(self.sim.nsv or 0)
        as_array("zt (sim.zt)", self.sim.zt, (ktot,))
        init = {v_zt: _nc.init_zt(self.sim)}
        for vid, val in zip(_INIT_PROFILE_IDS, (thl, qt, u, v, tke)):
            init[var_name("udales", "init", vid)] = as_array(vid, val, (ktot,))
        if nsv > 0:
            if sv is None:
                raise ValueError(f"sv: required when nsv > 0; expected shape {(nsv, ktot)}")
            init[v_sv] = as_array("sv", sv, (nsv, ktot))
        elif sv is not None:
            raise ValueError("sv given but nsv = 0: leave sv out (or set nsv in namoptions)")
        existing, _ = _nc.existing(self.sim, "udales")
        old = None if existing is None else existing.get(g_init)
        with _nc.forcing_rollback(self.sim):     # a failing write leaves /nudge in place
            if old is not None and not _nc.same_levels(old[v_zt], init[v_zt]):
                _nc.drop_nudge(self.sim, f"set_profiles changes the vertical grid of {g_init}")
            return _nc.write(self.sim, "udales", {g_init: init})

    def generate_lscale(self) -> None:
        """Compute the large-scale forcing array (generate_lscale in MATLAB)."""
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")

        ls = np.zeros((self.ktot, 10), dtype=float)

        ls[:, 0] = self.zt
        ls[:, 5] = float(self.w_s)
        ls[:, 6] = float(self.dqtdxls)
        ls[:, 7] = float(self.dqtdyls)
        ls[:, 8] = float(self.dqtdtls)
        ls[:, 9] = float(self.R)

        idriver = int(self.idriver)
        no_forcing = not any([self.luoutflowr, self.lvoutflowr, self.luvolflowr,
                               self.lvvolflowr, self.lprofforc, self.lcoriol, self.lnudge])
        
        ldp = no_forcing and (idriver != 2)
        if ldp:
            warnings.warn(
                "No forcing switch config. setup and not a driven simulation so "
                "initial velocities and/or pressure gradients applied.",
                stacklevel=1,
            )

        forcing_flags = (
            bool(self.luoutflowr or self.lvoutflowr)
            + bool(self.luvolflowr or self.lvvolflowr)
            + bool(self.lprofforc)
            + bool(self.lcoriol)
        )

        if forcing_flags + int(ldp) > 1:
            raise ValueError("More than one forcing type specified in namoptions which is not allowed")
        
        if self.lprofforc or self.lcoriol:
            ls[:, 1] = float(self.u0)
            ls[:, 2] = float(self.v0)
        elif ldp:
            ls[:, 3] = float(self.dpdx)
            ls[:, 4] = float(self.dpdy)
        
        self.sim.ls = ls

    def write_lscale(self) -> None:
        """Write the large-scale forcing to ``/largescale`` of udales_forcing.nc.inp.

        A length-1 series on ``time_largescale``, at full precision.  The file
        records the ``signature_id`` of udales.nc.inp, which must exist (``write_prof``).
        """
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")

        if not hasattr(self.sim, "ls"):
            self.generate_lscale()

        ls = np.asarray(self.ls, dtype=float)
        g_ls = group_path("udales_forcing", "largescale")
        group = {var_name("udales_forcing", "largescale", "time_largescale"): np.zeros(1)}
        for col, vid in enumerate(_LSCALE_IDS, start=1):
            group[var_name("udales_forcing", "largescale", vid)] = ls[:, col].reshape(1, -1).copy()
        _nc.write(self.sim, "udales_forcing", {g_ls: group})


SPEC = SectionSpec(name="forcing", fields=FIELDS, defaults=DEFAULTS, section_cls=ForcingSection)
