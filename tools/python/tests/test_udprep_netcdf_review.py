"""Review fixes of PR #438 in the udprep NetCDF stages (issue #437).

Each test fails on the code before its fix (checked by reverting the fix).
"""
import logging
import unittest
import warnings
from unittest import mock

import numpy as np

from test_udprep_netcdf_inputs import (Base, NAMOPTIONS, PR, KTOT, nc, make_case)  # noqa: F401
from udbase_inputs.ncio import read_input_file
from udbase_inputs.schema import file_name
from udprep import _netcdf_io as _nc
import udbase


def convert_like_text(case, sim, ndigits=15):
    """Write ``/init`` as a converted legacy prof.inp holds it: zt rounded to the text's %.15f."""
    zt = np.round(np.asarray(sim.zt, dtype=np.float64), ndigits)
    zt = zt * (1 + 3e-13)               # more than a rounding, less than the solver's rtol 1e-9
    init = {"zt": zt}
    for name in ("thl", "qt", "u", "v", "tke"):
        init[name] = np.full(zt.size, 1.0)
    udbase.write_input_groups(case, "udales", {"/init": init}, expnr="001", cfg=None)


class TestZtTolerance(Base):
    def _nudge(self, ntime=2):
        t = np.arange(ntime, dtype=float)
        a = np.zeros((ntime, KTOT))
        return t, a

    def test_converted_case_run_all_then_set_nudging(self):
        """The loop in the review: converted prof (zt off by 1e-13), grid.run_all, set_nudging."""
        convert_like_text(self.case, self.sim)
        self.prep.grid.run_all()                        # recomputes sim.zt at full precision
        self.assertNotEqual(self.sim.zt.tobytes(),
                            read_input_file(self.case / file_name("udales", "001"))[1]["/init"]["zt"].tobytes())
        t, a = self._nudge()
        self.prep.timedep.set_nudging(t, a, a, a, a)   # must not ask for a forcing rerun
        self.assertIn("/nudge", nc(self.case, "udales_forcing")[1])

    def test_set_nudging_still_refuses_another_grid(self):
        convert_like_text(self.case, self.sim)
        self.sim.zt = self.sim.zt * 1.01
        t, a = self._nudge()
        with self.assertRaisesRegex(ValueError, "vertical grid"):
            self.prep.timedep.set_nudging(t, a, a, a, a)

    def test_set_profiles_same_grid_keeps_nudge(self):
        v = np.zeros(KTOT)
        self.prep.forcing.set_profiles(v, v, v, v, v, sv=np.zeros((2, KTOT)))
        t, a = self._nudge()
        self.prep.timedep.set_nudging(t, a, a, a, a)
        self.sim.zt = self.sim.zt * (1 + 1e-13)         # float noise, not another grid
        v = np.zeros(KTOT)
        self.prep.forcing.set_profiles(v, v, v, v, v, sv=np.zeros((2, KTOT)))
        self.assertIn("/nudge", nc(self.case, "udales_forcing")[1])

    def test_set_profiles_other_grid_drops_nudge(self):
        v = np.zeros(KTOT)
        self.prep.forcing.set_profiles(v, v, v, v, v, sv=np.zeros((2, KTOT)))
        t, a = self._nudge()
        self.prep.timedep.set_nudging(t, a, a, a, a)
        self.sim.zt = self.sim.zt * 1.01
        v = np.zeros(KTOT)
        self.prep.forcing.set_profiles(v, v, v, v, v, sv=np.zeros((2, KTOT)))
        self.assertFalse((self.case / file_name("udales_forcing", "001")).exists())  # held only /nudge


if __name__ == "__main__":
    unittest.main()
