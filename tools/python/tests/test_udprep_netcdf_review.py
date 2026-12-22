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


class TestVegZt(Base):
    def setUp(self):
        super().setUp()
        self.prep.forcing.write_prof()
        self.veg()          # puts sim.zt on the levels of the profiles
        self.prep.vegetation.save()
        self.prep.radiation.write_netsw(np.zeros(2), s_veg=np.ones(3))
        self.fpath = self.case / file_name("veg_forcing", "001")
        self.assertTrue(self.fpath.is_file())

    def _groups(self, zt):
        g = {k: v.copy() for k, v in nc(self.case, "veg")[1]["/"].items()}
        g["zt"] = zt
        return {"/": g}

    def test_write_veg_zt_change_refused_in_single_stage_and_deletes_in_full_run(self):
        new_zt = self.sim.zt * 1.1
        with self.assertRaisesRegex(ValueError, "vertical grid.*delete"):
            _nc.write_veg(self.sim, self._groups(new_zt))
        self.assertTrue(self.fpath.is_file())
        self.sim._udprep_full_run = True
        with self.assertLogs("udprep._netcdf_io", logging.WARNING):
            _nc.write_veg(self.sim, self._groups(new_zt))
        self.sim._udprep_full_run = False
        self.assertFalse(self.fpath.exists())

    def test_write_veg_zt_float_noise_keeps_forcing(self):
        _nc.write_veg(self.sim, self._groups(self.sim.zt * (1 + 1e-13)))
        self.assertTrue(self.fpath.is_file())

    def test_save_refuses_voxels_on_other_levels_than_init(self):
        self.sim.zt = self.sim.zt * 1.1          # voxels now built on new levels, /init on old
        with self.assertRaisesRegex(ValueError, "other levels"):
            self.prep.vegetation.save()

    def test_save_stamps_init_zt_when_grid_is_the_same(self):
        self.sim.zt = self.sim.zt * (1 + 1e-13)
        self.prep.vegetation.save()
        init = nc(self.case, "udales")[1]["/init"]["zt"]
        self.assertEqual(nc(self.case, "veg")[1]["/"]["zt"].tobytes(), init.tobytes())


class TestStaleF2py(Base):
    """An old compiled ibm_preproc_f2py gets a rebuild message, not an f2py TypeError."""

    def _run_with(self, fake):
        import udprep
        with mock.patch.object(udprep, "ibm_preproc_f2py", fake, create=True):
            return self.prep.ibm._run_ibm_via_f2py()

    def test_module_without_result_arrays_or_write_text(self):
        def old_run(*a):                      # before #437: no write_text keyword
            raise AssertionError("must not be called")
        old_run.__doc__ = "counts = run_ibm_preproc_f2py(vertices,facets,tol,[n_vert])"
        fake = mock.Mock(spec=["run_ibm_preproc_f2py"], run_ibm_preproc_f2py=old_run)
        with self.assertRaisesRegex(RuntimeError, "stale.*build_preprocessing.sh"):
            self._run_with(fake)

    def test_module_with_result_arrays_but_no_write_text(self):
        def run(*a):
            raise AssertionError("must not be called")
        run.__doc__ = "counts = run_ibm_preproc_f2py(vertices,facets,tol,[n_vert])"
        fake = mock.Mock(spec=["run_ibm_preproc_f2py", "ibm_preproc_mod"],
                         run_ibm_preproc_f2py=run, ibm_preproc_mod=object())
        with self.assertRaisesRegex(RuntimeError, "stale.*build_preprocessing.sh"):
            self._run_with(fake)


class TestDropNudgeIsAtomic(Base):
    """/nudge is removed only together with a successful /init write."""

    def setUp(self):
        super().setUp()
        self.sim.zt = PR[:, 0].copy()
        self.prep.forcing.write_prof()
        self.fpath = self.case / file_name("udales_forcing", "001")
        a = np.zeros((2, KTOT))
        self.prep.timedep.set_nudging(np.arange(2.0), a, a, a, a)   # a file with /nudge only
        self.before = self.fpath.read_bytes()

    def _assert_untouched(self):
        self.assertEqual(self.fpath.read_bytes(), self.before)
        self.assertIn("/nudge", nc(self.case, "udales_forcing")[1])
        self.assertIn("/nudge", self.sim._inputs.groups("udales_forcing"))   # cache agrees

    def test_set_profiles_failing_write_keeps_nudge(self):
        self.sim.zt = self.sim.zt * 1.1
        v = np.zeros(KTOT)
        with mock.patch.object(_nc, "write", side_effect=OSError("disk full")), \
                self.assertRaises(OSError):
            self.prep.forcing.set_profiles(v, v, v, v, v, sv=np.zeros((2, KTOT)))
        self._assert_untouched()

    def test_write_prof_force_failing_write_keeps_nudge(self):
        pr = PR.copy()
        pr[:, 0] = pr[:, 0] * 1.1
        self.sim.pr = pr
        with mock.patch.object(_nc, "write", side_effect=OSError("disk full")), \
                self.assertRaises(OSError):
            self.prep.forcing.write_prof(force=True)
        self._assert_untouched()

    def test_successful_change_still_drops_nudge(self):
        pr = PR.copy()
        pr[:, 0] = pr[:, 0] * 1.1
        self.sim.pr = pr
        self.prep.forcing.write_prof(force=True)
        self.assertFalse(self.fpath.exists())


class TestLegacyIbmCleanup(Base):
    TEXT = [f"{stem}_{x}.txt" for stem in ("solid", "fluid_boundary", "facet_sections")
            for x in "uvwc"]

    def _run(self, fail=False):
        ibm = self.prep.ibm
        def fake_legacy():
            for n in self.TEXT + ["info_fort.txt"]:
                (self.case / n).write_text("x\n")
        with mock.patch.object(ibm, "_write_ibm_input_files"), \
                mock.patch.object(ibm, "_run_ibm_via_legacy", side_effect=fake_legacy), \
                mock.patch.object(ibm, "_update_counts_from_info_fort"), \
                mock.patch.object(ibm, "_write_ibm_from_text",
                                  side_effect=OSError("boom") if fail else None), \
                mock.patch.object(ibm, "_reload_ibm_outputs"):
            ibm.run_ibm(backend="legacy")

    def test_legacy_backend_removes_the_twelve_text_files(self):
        self._run()
        self.assertEqual([n for n in self.TEXT + ["info_fort.txt"] if (self.case / n).exists()], [])

    def test_text_files_stay_when_the_conversion_fails(self):
        with self.assertRaises(OSError):
            self._run(fail=True)
        self.assertTrue((self.case / "solid_u.txt").exists())     # kept to diagnose the failure


if __name__ == "__main__":
    unittest.main()
