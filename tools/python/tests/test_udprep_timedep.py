"""udprep setters for user-supplied inputs (issue #437, Task 12c).

``prep.forcing.set_profiles``, ``prep.timedep.set_surface_fluxes`` and ``set_nudging`` validate
arrays the user built in Python and write them to ``udales.nc.inp`` /init and
``udales_forcing.nc.inp`` /surf and /nudge.  Values are stored as given (no quantisation).
"""
import logging
import unittest
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from _common import PYTHON_DIR  # noqa: E402,F401

from test_udprep_netcdf_inputs import KTOT, LS, PR, make_case, nc, same  # noqa: E402
from udbase_inputs.schema import file_name  # noqa: E402

NSV = 2
RNG = np.random.default_rng(11)
TIME = np.array([0.0, 100.0, 250.5])
SURF = {k: RNG.random(3) / 7 for k in ("bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz")}
NUDGE = {k: RNG.random((3, KTOT)) / 3 for k in ("thl", "qt", "u", "v")}
PROF = {k: RNG.random(KTOT) / 3 + 1e-13 for k in ("thl", "qt", "u", "v", "tke")}
SV = RNG.random((NSV, KTOT)) / 3


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.case, self.prep = make_case(self.tmp.name)
        self.sim = self.prep.sim
        self.sim.pr, self.sim.ls = PR.copy(), LS.copy()
        self.td = self.prep.timedep
        handler = logging.NullHandler()   # the "set the switch" warnings are not test output
        logging.getLogger("udprep.udprep_timedep").addHandler(handler)
        self.addCleanup(logging.getLogger("udprep.udprep_timedep").removeHandler, handler)
        self.warn = warnings.catch_warnings()
        self.warn.__enter__()
        warnings.simplefilter("ignore")
        self.addCleanup(self.warn.__exit__, None, None, None)

    def profiles(self):
        return self.prep.forcing.set_profiles(sv=SV, **PROF)

    def surf(self, **kw):
        return self.td.set_surface_fluxes(TIME, **{**SURF, **kw})

    def nudge(self, **kw):
        return self.td.set_nudging(TIME, **{**NUDGE, **kw})


class TestSetProfiles(Base):
    def test_writes_init_bit_exactly(self):
        path = self.profiles()
        self.assertEqual(path, self.case / file_name("udales", "001"))
        init = nc(self.case, "udales")[1]["/init"]
        for k, v in PROF.items():
            self.assertEqual(init[k].dtype, np.float64)
            self.assertEqual(init[k].tobytes(), v.tobytes(), k)
        self.assertEqual(init["sv"].tobytes(), SV.tobytes())
        self.assertEqual(init["zt"].tobytes(), np.asarray(self.sim.zt, float).tobytes())

    def test_replaces_existing_init(self):
        self.prep.forcing.write_prof()
        self.profiles()
        init = nc(self.case, "udales")[1]["/init"]
        self.assertEqual(init["thl"].tobytes(), PROF["thl"].tobytes())

    def test_sv_required_when_nsv_positive(self):
        with self.assertRaisesRegex(ValueError, r"sv.*\(2, 3\)"):
            self.prep.forcing.set_profiles(**PROF)

    def test_sv_not_needed_without_scalars(self):
        self.sim.nsv = 0
        self.prep.forcing.set_profiles(**PROF)
        self.assertNotIn("sv", nc(self.case, "udales")[1]["/init"])

    def test_wrong_shapes_name_the_argument(self):
        with self.assertRaisesRegex(ValueError, r"thl.*\(3,\)"):
            self.prep.forcing.set_profiles(sv=SV, **{**PROF, "thl": np.zeros(KTOT + 1)})
        with self.assertRaisesRegex(ValueError, r"sv.*\(2, 3\)"):
            self.prep.forcing.set_profiles(sv=SV.T, **PROF)
        with self.assertRaisesRegex(ValueError, r"tke.*\(3,\)"):
            self.prep.forcing.set_profiles(sv=SV, **{**PROF, "tke": np.zeros((KTOT, 1))})

    def test_non_finite_raises_naming_the_argument(self):
        bad = PROF["u"].copy()
        bad[1] = np.nan
        with self.assertRaisesRegex(ValueError, "u.*finite"):
            self.prep.forcing.set_profiles(sv=SV, **{**PROF, "u": bad})
        self.assertFalse((self.case / file_name("udales", "001")).exists())

    def test_write_prof_keeps_the_custom_profiles(self):
        self.profiles()
        self.prep.forcing.write_prof()
        init = nc(self.case, "udales")[1]["/init"]
        self.assertEqual(init["thl"].tobytes(), PROF["thl"].tobytes())
        self.assertEqual(init["sv"].tobytes(), SV.tobytes())


class TestSurfaceFluxes(Base):
    def test_writes_surf_bit_exactly(self):
        self.profiles()
        path = self.surf()
        self.assertEqual(path, self.case / file_name("udales_forcing", "001"))
        g = nc(self.case, "udales_forcing")[1]["/surf"]
        self.assertEqual(g["time_surf"].tobytes(), TIME.tobytes())
        for k, v in SURF.items():
            self.assertEqual(g[k].dtype, np.float64)
            self.assertEqual(g[k].tobytes(), v.tobytes(), k)

    def test_length_one_is_valid(self):
        self.profiles()
        self.td.set_surface_fluxes([5.0], *[[x[0]] for x in SURF.values()])
        self.assertEqual(nc(self.case, "udales_forcing")[1]["/surf"]["time_surf"].shape, (1,))

    def test_values_are_not_quantised(self):
        self.profiles()
        self.surf(bctfz=np.array([1 / 3, 2 / 3, 1e-13]))
        g = nc(self.case, "udales_forcing")[1]["/surf"]
        self.assertEqual(g["bctfz"].tobytes(), np.array([1 / 3, 2 / 3, 1e-13]).tobytes())

    def test_bad_arguments_name_the_argument(self):
        self.profiles()
        with self.assertRaisesRegex(ValueError, r"bctfxp.*\(3,\)"):
            self.surf(bctfxp=np.zeros(2))
        with self.assertRaisesRegex(ValueError, "time.*strictly increasing"):
            self.td.set_surface_fluxes([0.0, 10.0, 10.0], **SURF)
        with self.assertRaisesRegex(ValueError, "time.*strictly increasing"):
            self.td.set_surface_fluxes([0.0, 20.0, 10.0], **SURF)
        with self.assertRaisesRegex(ValueError, "time.*finite"):
            self.td.set_surface_fluxes([0.0, np.inf, 1e9], **SURF)
        with self.assertRaisesRegex(ValueError, "time.*1-D"):
            self.td.set_surface_fluxes(np.zeros((3, 1)), **SURF)
        with self.assertRaisesRegex(ValueError, "time.*at least one"):
            self.td.set_surface_fluxes([], **{k: [] for k in SURF})
        with self.assertRaisesRegex(ValueError, "bctfz.*finite"):
            self.surf(bctfz=np.array([0.0, np.nan, 1.0]))
        self.assertNotIn("/surf", nc(self.case, "udales_forcing")[1]
                         if (self.case / file_name("udales_forcing", "001")).exists() else {})

    def test_requires_udales_file(self):
        with self.assertRaisesRegex(ValueError, "forcing stage.*set_profiles"):
            self.surf()
        self.assertFalse((self.case / file_name("udales_forcing", "001")).exists())

    def test_component_id(self):
        self.profiles()
        self.surf()
        self.assertEqual(nc(self.case, "udales_forcing")[2]["component_signature_id"],
                         nc(self.case, "udales")[2]["signature_id"])

    def test_does_not_flip_the_switch_but_says_so(self):
        self.profiles()
        self.sim.ltimedepsurf = False
        with self.assertLogs("udprep.udprep_timedep", logging.WARNING) as cm:
            self.surf()
        self.assertIn("ltimedepsurf", cm.output[0])
        self.assertFalse(self.sim.ltimedepsurf)


class TestNudging(Base):
    def test_writes_nudge_bit_exactly(self):
        self.profiles()
        self.nudge()
        g = nc(self.case, "udales_forcing")[1]["/nudge"]
        self.assertEqual(g["time_nudge"].tobytes(), TIME.tobytes())
        for k, v in NUDGE.items():
            self.assertEqual(g[k].shape, (3, KTOT))
            self.assertEqual(g[k].tobytes(), v.tobytes(), k)

    def test_bad_arguments_name_the_argument(self):
        self.profiles()
        with self.assertRaisesRegex(ValueError, r"qt.*\(3, 3\)"):
            self.nudge(qt=np.zeros((3, KTOT + 1)))
        with self.assertRaisesRegex(ValueError, r"v.*\(3, 3\).*\(3, 4\)|v.*\(3, 3\)"):
            self.nudge(v=np.zeros((KTOT, 4)))
        with self.assertRaisesRegex(ValueError, "time.*strictly increasing"):
            self.td.set_nudging([3.0, 2.0, 1.0], **NUDGE)
        with self.assertRaisesRegex(ValueError, "u.*finite"):
            self.nudge(u=np.full((3, KTOT), np.inf))

    def test_warns_about_the_switch(self):
        self.profiles()
        self.sim.ltimedepnudge = False
        with self.assertLogs("udprep.udprep_timedep", logging.WARNING) as cm:
            self.nudge()
        self.assertIn("ltimedepnudge", cm.output[0])


class TestMerge(Base):
    def test_nudging_after_surface_keeps_surf(self):
        self.profiles()
        self.surf()
        self.nudge()
        data = nc(self.case, "udales_forcing")[1]
        self.assertIn("/surf", data)
        self.assertEqual(data["/surf"]["bctfz"].tobytes(), SURF["bctfz"].tobytes())

    def test_surface_after_nudging_keeps_nudge(self):
        self.profiles()
        self.nudge()
        self.surf()
        self.assertIn("/nudge", nc(self.case, "udales_forcing")[1])

    def test_write_lscale_after_both_keeps_them(self):
        self.profiles()
        self.surf()
        self.nudge()
        self.prep.forcing.write_lscale()
        data = nc(self.case, "udales_forcing")[1]
        self.assertEqual(set(data) - {"/"}, {"/surf", "/nudge", "/largescale"})
        self.assertEqual(data["/nudge"]["thl"].tobytes(), NUDGE["thl"].tobytes())

    def test_setters_keep_largescale(self):
        self.profiles()
        self.prep.forcing.write_lscale()
        self.surf()
        self.assertIn("/largescale", nc(self.case, "udales_forcing")[1])

    def test_set_profiles_keeps_the_ibm_group(self):
        from udbase_inputs.ncio import read_input_file
        self.profiles()
        before = read_input_file(self.case / file_name("udales", "001"))[2]["signature_id"]
        self.profiles()
        self.assertEqual(read_input_file(self.case / file_name("udales", "001"))[2]["signature_id"],
                         before)


class TestAfterConverter(Base):
    def test_setters_update_files_made_by_the_converter(self):
        """A converted case (source_files and created_by from ud_inp2nc) accepts the setters."""
        import udbase
        from test_udprep_netcdf_inputs import SC, old_lscale, old_prof, old_scalar
        old_prof(self.case / "prof.inp.001", PR)
        old_scalar(self.case / "scalar.inp.001", SC)
        old_lscale(self.case / "lscale.inp.001", LS)
        udbase.convert_legacy_inputs(self.case, kinds=["udales", "udales_forcing"])
        self.assertIn("ud_inp2nc", nc(self.case, "udales_forcing")[2]["created_by"])
        self.surf()
        self.nudge()
        data = nc(self.case, "udales_forcing")[1]
        self.assertEqual(set(data) - {"/"}, {"/largescale", "/surf", "/nudge"})
        self.profiles()
        self.assertEqual(nc(self.case, "udales")[1]["/init"]["u"].tobytes(), PROF["u"].tobytes())


class TestFullRun(Base):
    def test_run_all_with_unchanged_signature_keeps_surf_and_nudge(self):
        self.sim.ltrees = False
        self.profiles()
        self.surf()
        self.nudge()
        with self.assertNoLogs("udbase_inputs.writer", logging.WARNING):
            self.prep.run_all()
        ud, fo = nc(self.case, "udales"), nc(self.case, "udales_forcing")
        self.assertEqual(fo[1]["/surf"]["bctfz"].tobytes(), SURF["bctfz"].tobytes())
        self.assertEqual(fo[1]["/nudge"]["u"].tobytes(), NUDGE["u"].tobytes())
        self.assertIn("/largescale", fo[1])
        self.assertEqual(ud[1]["/init"]["thl"].tobytes(), PROF["thl"].tobytes())
        self.assertEqual(fo[2]["component_signature_id"], ud[2]["signature_id"])

    def test_run_all_with_changed_signature_purges_them(self):
        self.sim.ltrees = False
        self.profiles()
        self.surf()
        self.sim.xlen = 41.0
        with self.assertLogs("udbase_inputs.writer", logging.WARNING):
            from udprep import _netcdf_io
            _netcdf_io.begin_full_run(self.sim)
        _netcdf_io.end_full_run(self.sim)
        self.assertFalse((self.case / file_name("udales_forcing", "001")).exists())


if __name__ == "__main__":
    unittest.main()
