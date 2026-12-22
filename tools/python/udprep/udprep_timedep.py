"""Time-dependent forcing supplied by the user (issues #437, #438).

The solver reads surface fluxes and nudging profiles from ``/surf`` and ``/nudge`` of
``udales_forcing.nc.inp``, and downward sky longwave radiation from ``/lw`` of
``seb_forcing.nc.inp``.  There is no generator for them: build the arrays in Python and call a
setter, which validates them against the case and writes the group (the file's other groups
stay)::

    prep.timedep.set_surface_fluxes(time, bctfxm, bctfxp, bctfym, bctfyp, bctfz)
    prep.timedep.set_nudging(time, thl, qt, u, v)         # arrays of shape (ntime, ktot)
    prep.timedep.set_sky_longwave(time, skyLW)            # 1-D array of shape (ntime,)

Setting a group does not switch it on: set ``ltimedepsurf`` / ``ltimedepnudge`` /
``ltimedeplw = .true.`` in namoptions (the setter warns when the switch is off).
``udales.nc.inp`` must exist before writing ``udales_forcing.nc.inp`` (the forcing stage or
``prep.forcing.set_profiles``), and ``seb.nc.inp`` before writing ``seb_forcing.nc.inp`` (the
IBM stage or ``prep.ibm.write_factypes``); each forcing file records its component's signature.
"""
from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Dict, List

from udbase_inputs.schema import file_name, group_path, var_name

from . import _netcdf_io as _nc
from ._section import Section, SectionSpec
from ._user_arrays import as_array, as_time

logger = logging.getLogger(__name__)

DEFAULTS: Dict[str, Any] = Section.load_defaults_json().get("timedep", {})
FIELDS: List[str] = list(DEFAULTS.keys())

_SURF_IDS = ("bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz")
_NUDGE_IDS = ("thl", "qt", "u", "v")


class TimedepSection(Section):
    def _write_forcing(self, gid: str, data: dict, switch: str) -> Path:
        sim = self.sim
        gpath = group_path("udales_forcing", gid)
        ufname = file_name("udales", sim.expnr)
        ffname = file_name("udales_forcing", sim.expnr)
        existing, why = _nc.existing(sim, "udales")
        if existing is None:
            raise ValueError(
                f"cannot write {gpath} of {ffname}: it records the "
                f"signature of {ufname}, which is not usable ({why}); run the forcing "
                f"stage (prep.forcing.run_all()) or prep.forcing.set_profiles(...) first"
            )
        if gid == "nudge":
            g_init = group_path("udales", "init")
            v_zt = var_name("udales", "init", "zt")
            zt = _nc.init_zt(sim)
            old = existing[g_init][v_zt] if g_init in existing else None
            if old is None or not _nc.same_levels(old, zt):
                raise ValueError(
                    f"cannot write {gpath}: {g_init}/{v_zt} of {ufname} does not match "
                    "the case's vertical grid (sim.zt); rerun the forcing stage or "
                    "prep.forcing.set_profiles first, so that the profiles and the nudging "
                    "series sit on the same levels"
                )
        v_time = var_name("udales_forcing", gid, f"time_{gid}")
        time = data[v_time]
        if time.size > 1 and time[0] > 0:
            logger.warning("%s starts at t = %g > 0 with %d times: the solver reads before the "
                           "first time out of range; let the series start at 0 and span the run",
                           gpath, time[0], time.size)
        path = _nc.write(sim, "udales_forcing", {gpath: data})
        if not getattr(sim, switch, False):
            logger.warning("%s written to %s, but %s is not set: set %s = .true. in namoptions "
                           "for the solver to use it (the setter does not change namelist "
                           "switches)", gpath, path.name, switch, switch)
        return path

    def set_surface_fluxes(self, time, bctfxm, bctfxp, bctfym, bctfyp, bctfz) -> Path:
        """Write the time-dependent surface heat fluxes to ``/surf`` of udales_forcing.nc.inp.

        ``time`` is a strictly increasing 1-D array of ``ntime >= 1`` seconds (length 1 means
        constant); each flux is a 1-D array of shape ``(ntime,)`` in K m s-1 (west, east, south,
        north, top).  Stored as given.  Needs ``ltimedepsurf = .true.`` in namoptions.
        """
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        t = as_time("time", time)
        data = {var_name("udales_forcing", "surf", "time_surf"): t}
        for vid, val in zip(_SURF_IDS, (bctfxm, bctfxp, bctfym, bctfyp, bctfz)):
            vname = var_name("udales_forcing", "surf", vid)
            data[vname] = as_array(vid, val, t.shape)
        return self._write_forcing("surf", data, "ltimedepsurf")

    def set_nudging(self, time, thl, qt, u, v) -> Path:
        """Write the nudging profiles to ``/nudge`` of udales_forcing.nc.inp.

        ``time`` as for ``set_surface_fluxes``; ``thl``, ``qt``, ``u``, ``v`` have shape
        ``(ntime, ktot)`` (rows are times, columns the case's full levels ``zt``).  Stored as
        given.  Needs ``ltimedepnudge = .true.`` in namoptions.
        """
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        t = as_time("time", time)
        ktot = int(self.sim.ktot)
        data = {var_name("udales_forcing", "nudge", "time_nudge"): t}
        for vid, val in zip(_NUDGE_IDS, (thl, qt, u, v)):
            vname = var_name("udales_forcing", "nudge", vid)
            data[vname] = as_array(vid, val, (t.size, ktot))
        return self._write_forcing("nudge", data, "ltimedepnudge")

    def set_sky_longwave(self, time, skyLW) -> Path:
        """Write time-dependent downward sky longwave radiation to ``/lw`` of seb_forcing.nc.inp.

        ``time`` is a strictly increasing 1-D array of ``ntime >= 1`` seconds (length 1 means
        constant); ``skyLW`` is a 1-D array of shape ``(ntime,)`` in W m-2.  Stored as given.
        Needs ``ltimedeplw = .true.`` in namoptions.
        """
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        sim = self.sim
        t = as_time("time", time)
        lw = as_array("skyLW", skyLW, t.shape)
        g_lw = group_path("seb_forcing", "lw")
        v_time = var_name("seb_forcing", "lw", "time_lw")
        v_skylw = var_name("seb_forcing", "lw", "skyLW")
        seb_fname = file_name("seb", sim.expnr)
        sf_fname = file_name("seb_forcing", sim.expnr)
        existing, why = _nc.existing(sim, "seb")
        if existing is None:
            raise ValueError(
                f"cannot write {g_lw} of {sf_fname}: it records the "
                f"signature of {seb_fname}, which is not usable ({why}); run the IBM "
                f"stage (prep.ibm.run_all()) or prep.ibm.write_factypes() first"
            )
        if t.size > 1 and t[0] > 0:
            logger.warning("%s starts at t = %g > 0 with %d times: the solver reads before the "
                           "first time out of range; let the series start at 0 and span the run",
                           g_lw, t[0], t.size)
        path = _nc.write(sim, "seb_forcing", {g_lw: {v_time: t, v_skylw: lw}})
        if not getattr(sim, "ltimedeplw", False):
            logger.warning("%s written to %s, but ltimedeplw is not set: set ltimedeplw = .true. "
                           "in namoptions for the solver to use it (the setter does not change "
                           "namelist switches)", g_lw, path.name)
        return path


SPEC = SectionSpec(name="timedep", fields=FIELDS, defaults=DEFAULTS, section_cls=TimedepSection)
