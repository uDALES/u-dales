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

from test_udprep_netcdf_inputs import KTOT, LS, PR, SC, make_case, nc, same  # noqa: E402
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
        pr = PR.copy()
        pr[:, 0] = self.sim.zt
        self.sim.pr, self.sim.ls = pr, LS.copy()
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
        old_prof(self.case / "prof.inp.001", self.sim.pr)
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


class TestKeepSv(Base):
    def test_write_scalar_keeps_custom_sv_with_a_warning(self):
        self.profiles()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            self.prep.scalars.write_scalar()
        self.assertTrue(any("NOT overwriting" in str(x.message) for x in w))
        self.assertEqual(nc(self.case, "udales")[1]["/init"]["sv"].tobytes(), SV.tobytes())

    def test_write_scalar_force_replaces(self):
        self.profiles()
        self.prep.scalars.write_scalar(force=True)
        sv = nc(self.case, "udales")[1]["/init"]["sv"]
        self.assertNotEqual(sv.tobytes(), SV.tobytes())
        self.assertEqual(sv.shape, (NSV, KTOT))

    def test_write_scalar_writes_when_absent(self):
        self.prep.forcing.write_prof()
        self.prep.scalars.write_scalar()
        self.assertEqual(nc(self.case, "udales")[1]["/init"]["sv"].shape, (NSV, KTOT))


class TestGridPinning(Base):
    """zsize / stretching are not in the signature: /init also has to sit on the case's zt."""

    def move_grid(self):
        self.sim.zt = np.asarray(self.sim.zt, float) * 1.5
        pr = self.sim.pr.copy()
        pr[:, 0] = self.sim.zt
        self.sim.pr = pr
        self.sim.sc = np.column_stack([self.sim.zt, SC[:, 1:]])

    def test_single_stage_write_prof_refuses(self):
        self.profiles()
        self.move_grid()
        with self.assertRaisesRegex(ValueError, "write_prof.*vertical grid"):
            self.prep.forcing.write_prof()
        with self.assertRaisesRegex(ValueError, "write_scalar.*vertical grid"):
            self.prep.scalars.write_scalar()
        self.assertEqual(nc(self.case, "udales")[1]["/init"]["thl"].tobytes(),
                         PROF["thl"].tobytes())

    def test_full_run_replaces_init_and_drops_nudge(self):
        self.profiles()
        self.surf()
        self.nudge()
        self.move_grid()
        self.sim._udprep_full_run = True
        with self.assertLogs("udprep._netcdf_io", logging.WARNING) as cm:
            self.prep.forcing.write_prof()
        self.assertTrue(any("vertical grid changed" in m for m in cm.output))
        init = nc(self.case, "udales")[1]["/init"]
        self.assertNotEqual(init["thl"].tobytes(), PROF["thl"].tobytes())
        self.assertNotIn("sv", init)
        fo = nc(self.case, "udales_forcing")[1]
        self.assertNotIn("/nudge", fo)
        self.assertIn("/surf", fo)
        self.prep.scalars.write_scalar()     # now sits on the new grid: written, not refused
        self.assertEqual(nc(self.case, "udales")[1]["/init"]["sv"].shape, (NSV, KTOT))

    def test_set_profiles_on_a_new_grid_drops_nudge(self):
        self.profiles()
        self.nudge()
        self.move_grid()
        self.profiles()     # /nudge was the file's only group: the file goes, the next stage recreates it
        self.assertFalse((self.case / file_name("udales_forcing", "001")).exists())
        self.surf()
        self.profiles()
        self.assertIn("/surf", nc(self.case, "udales_forcing")[1])

    def test_set_nudging_refuses_when_init_is_on_another_grid(self):
        self.profiles()
        self.move_grid()
        with self.assertRaisesRegex(ValueError, "nudge.*vertical grid"):
            self.nudge()

    def test_matching_grid_is_kept(self):
        self.profiles()
        self.sim._udprep_full_run = True
        self.prep.forcing.write_prof()
        self.assertEqual(nc(self.case, "udales")[1]["/init"]["thl"].tobytes(),
                         PROF["thl"].tobytes())


class TestReviewFixes(Base):
    def test_set_nudging_without_sim_raises_valueerror(self):
        from udprep.udprep_timedep import TimedepSection
        with self.assertRaisesRegex(ValueError, "UDBase"):
            TimedepSection("timedep", {}, sim=None).set_nudging(TIME, **NUDGE)

    def test_run_all_with_ltimedepnudge_keeps_setter_data_quietly(self):
        self.sim.ltrees = False
        self.sim.ltimedepnudge = True
        self.sim.profsourcefile = ""
        self.profiles()
        self.nudge()
        with warnings.catch_warnings(record=True) as w, \
                self.assertLogs("udprep.udprep_forcing", logging.INFO) as cm:
            warnings.simplefilter("always")
            self.prep.forcing.run_all()
        self.assertFalse(any("Profile sourcefile" in str(x.message) for x in w))
        self.assertTrue(any("set_nudging" in m for m in cm.output))
        self.assertEqual(nc(self.case, "udales")[1]["/init"]["thl"].tobytes(),
                         PROF["thl"].tobytes())
        self.assertEqual(nc(self.case, "udales_forcing")[1]["/nudge"]["qt"].tobytes(),
                         NUDGE["qt"].tobytes())

    def test_nsv_zero_with_sv(self):
        self.sim.nsv = 0
        with self.assertRaisesRegex(ValueError, "sv given but nsv = 0"):
            self.prep.forcing.set_profiles(sv=SV, **PROF)

    def test_list_and_int_input(self):
        self.profiles()
        self.td.set_surface_fluxes([0, 10], [1, 2], [3, 4], [5, 6], [7, 8], [9, 10])
        g = nc(self.case, "udales_forcing")[1]["/surf"]
        self.assertEqual(g["time_surf"].dtype, np.float64)
        self.assertEqual(g["bctfz"].tolist(), [9.0, 10.0])
        self.td.set_nudging([0, 10], *[[[1, 2, 3], [4, 5, 6]]] * 4)
        self.assertEqual(nc(self.case, "udales_forcing")[1]["/nudge"]["u"].shape, (2, KTOT))

    def test_transposed_nonsquare_nudge_array(self):
        self.profiles()
        with self.assertRaisesRegex(ValueError, r"thl.*\(2, 3\).*\(3, 2\)"):
            self.td.set_nudging([0.0, 10.0], np.zeros((KTOT, 2)), *[np.zeros((2, KTOT))] * 3)

    def test_non_real_dtypes_and_masked_arrays_are_rejected(self):
        self.profiles()
        z = np.zeros(3)
        for bad in (z.astype(complex), np.array(["a", "b", "c"]), np.array([True, False, True]),
                    np.array([1, None, 2], dtype=object)):
            with self.assertRaisesRegex(ValueError, "bctfz.*real"):
                self.surf(bctfz=bad)
        with self.assertRaisesRegex(ValueError, "time.*real"):
            self.td.set_surface_fluxes(np.array([True, True]), [0, 0], [0, 0], [0, 0], [0, 0], [0, 0])
        masked = np.ma.masked_array(z, mask=[False, True, False])
        with self.assertRaisesRegex(ValueError, "bctfz.*masked"):
            self.surf(bctfz=masked)
        self.surf(bctfz=np.ma.masked_array(z))      # nothing masked: fine

    def test_late_start_warns(self):
        self.profiles()
        with self.assertLogs("udprep.udprep_timedep", logging.WARNING) as cm:
            self.td.set_surface_fluxes([5.0, 10.0], *[[0.0, 0.0]] * 5)
        self.assertTrue(any("starts at t = 5" in m for m in cm.output))
        with self.assertNoLogs("udprep.udprep_timedep", logging.WARNING) as _:
            self.sim.ltimedepsurf = True
            self.td.set_surface_fluxes([5.0], *[[0.0]] * 5)   # constant: nothing to warn about

    def test_purge_log_lists_groups_and_does_not_promise_a_rebuild_of_them(self):
        from udprep import _netcdf_io
        self.profiles()
        self.surf()
        self.sim.xlen = 41.0
        with self.assertLogs("udbase_inputs.writer", logging.WARNING) as cm:
            _netcdf_io.begin_full_run(self.sim)
        _netcdf_io.end_full_run(self.sim)
        text = "\n".join(cm.output)
        self.assertIn("/surf", text)
        self.assertIn("/init", text)
        self.assertIn("supplied again", text)

    def test_no_task_number_in_user_facing_text(self):
        import inspect
        from udprep import udprep_forcing, udprep_timedep, _user_arrays
        for mod in (udprep_forcing, udprep_timedep, _user_arrays):
            self.assertNotIn("Task 12c", inspect.getsource(mod))


class TestProvenanceAndConverter(Base):
    NAMOPTIONS = None

    def convert_case(self):
        import udbase
        from test_udprep_netcdf_inputs import NAMOPTIONS, old_lscale, old_prof, old_scalar
        (self.case / "namoptions.001").write_text(
            NAMOPTIONS + "&PHYSICS\nltimedepsurf = .true.\nntimedepsurf = 2\n/\n")
        old_prof(self.case / "prof.inp.001", self.sim.pr)
        old_scalar(self.case / "scalar.inp.001", SC)
        old_lscale(self.case / "lscale.inp.001", LS)
        (self.case / "timedepsurf.inp.001").write_text(
            "# t\n# t f f f f f\n 0.0 1 1 1 1 1\n 9.0 2 2 2 2 2\n")
        return udbase

    def sources(self, kind):
        import json
        return [e["name"] for e in json.loads(nc(self.case, kind)[2]["source_files"])]

    def test_setter_drops_the_replaced_text_source(self):
        udbase = self.convert_case()
        udbase.convert_legacy_inputs(self.case, kinds=["udales", "udales_forcing"])
        self.assertIn("timedepsurf.inp.001", self.sources("udales_forcing"))
        self.surf()
        src = self.sources("udales_forcing")
        self.assertNotIn("timedepsurf.inp.001", src)
        self.assertIn("lscale.inp.001", src)
        self.prep.scalars.write_scalar()       # keeps converted sv: scalar.inp stays listed
        self.assertIn("scalar.inp.001", self.sources("udales"))
        self.profiles()
        self.assertEqual(self.sources("udales"), [])

    def test_converter_refuses_over_a_setter_group_and_force_drops_it(self):
        udbase = self.convert_case()
        udbase.convert_legacy_inputs(self.case, kinds=["udales"])
        self.profiles()
        self.surf()
        (self.case / "timedepnudge.inp.001").write_text("x")
        with self.assertRaises(udbase.ConvertRefused):
            udbase.convert_legacy_inputs(self.case, kinds=["udales_forcing"])
        self.assertIn("/surf", nc(self.case, "udales_forcing")[1])
        udbase.convert_legacy_inputs(self.case, kinds=["udales_forcing"], force=True)
        self.assertEqual(nc(self.case, "udales_forcing")[1]["/surf"]["time_surf"].tolist(),
                         [0.0, 9.0])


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
        self.assertEqual(ud[1]["/init"]["sv"].tobytes(), SV.tobytes())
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
