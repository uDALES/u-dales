"""Time-dependent forcing supplied by the user (issue #437).

The solver reads surface fluxes and nudging profiles from ``/surf`` and ``/nudge`` of
``udales_forcing.nc.inp``.  There is no generator for them: build the arrays in Python and call a
setter, which validates them against the case and writes the group (the file's other groups
stay)::

    prep.timedep.set_surface_fluxes(time, bctfxm, bctfxp, bctfym, bctfyp, bctfz)
    prep.timedep.set_nudging(time, thl, qt, u, v)         # arrays of shape (ntime, ktot)

Setting a group does not switch it on: set ``ltimedepsurf`` / ``ltimedepnudge = .true.`` in
namoptions (the setter warns when the switch is off).  ``udales.nc.inp`` must exist first (the
forcing stage or ``prep.forcing.set_profiles``); the forcing file records its signature.
"""
from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Dict, List

from . import _netcdf_io as _nc
from ._section import Section, SectionSpec
from ._user_arrays import as_array, as_time

logger = logging.getLogger(__name__)

DEFAULTS: Dict[str, Any] = Section.load_defaults_json().get("timedep", {})
FIELDS: List[str] = list(DEFAULTS.keys())

_SURF = ("bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz")
_NUDGE = ("thl", "qt", "u", "v")


class TimedepSection(Section):
    def _write_forcing(self, group: str, data: dict, switch: str) -> Path:
        sim = self.sim
        existing, why = _nc.existing(sim, "udales")
        if existing is None:
            raise ValueError(
                f"cannot write /{group} of udales_forcing.nc.inp.{sim.expnr}: it records the "
                f"signature of udales.nc.inp, which is not usable ({why}); run the forcing "
                f"stage (prep.forcing.run_all()) or prep.forcing.set_profiles(...) first")
        if group == "nudge":
            zt = _nc.init_zt(sim)
            old = existing["/init"]["zt"] if "/init" in existing else None
            if old is None or old.tobytes() != zt.tobytes():
                raise ValueError(
                    f"cannot write /nudge: /init/zt of udales.nc.inp.{sim.expnr} does not match "
                    "the case's vertical grid (sim.zt); rerun the forcing stage or "
                    "prep.forcing.set_profiles first, so that the profiles and the nudging "
                    "series sit on the same levels")
        time = data[f"time_{group}"]
        if time.size > 1 and time[0] > 0:
            logger.warning("/%s starts at t = %g > 0 with %d times: the solver reads before the "
                           "first time out of range; let the series start at 0 and span the run",
                           group, time[0], time.size)
        path = _nc.write(sim, "udales_forcing", {f"/{group}": data})
        if not getattr(sim, switch, False):
            logger.warning("/%s written to %s, but %s is not set: set %s = .true. in namoptions "
                           "for the solver to use it (the setter does not change namelist "
                           "switches)", group, path.name, switch, switch)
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
        data = {"time_surf": t}
        for name, val in zip(_SURF, (bctfxm, bctfxp, bctfym, bctfyp, bctfz)):
            data[name] = as_array(name, val, t.shape)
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
        data = {"time_nudge": t}
        for name, val in zip(_NUDGE, (thl, qt, u, v)):
            data[name] = as_array(name, val, (t.size, ktot))
        return self._write_forcing("nudge", data, "ltimedepnudge")


SPEC = SectionSpec(name="timedep", fields=FIELDS, defaults=DEFAULTS, section_cls=TimedepSection)
