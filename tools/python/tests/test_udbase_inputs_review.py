"""Review fixes of PR #438 in udbase_inputs, UDBase and the tools (issue #437).

Each test fails on the code before its fix (checked by reverting the fix).
"""
import os
import subprocess
import sys
import unittest
import warnings
from unittest import mock
from pathlib import Path
from tempfile import TemporaryDirectory

import netCDF4
import numpy as np

from _common import PYTHON_DIR, REPO_ROOT  # noqa: F401
import udbase
from udbase import UDBase
from udbase_inputs import ncio, writer
from udbase_inputs.ncio import read_input_file
from udbase_inputs.schema import file_name
from udbase_inputs.signature import compare_signature

from test_udprep_netcdf_inputs import NAMOPTIONS, PR, make_case


class TestSignatureNames(unittest.TestCase):
    def test_filename_empty_on_one_side_is_a_difference(self):
        for key in ("sig_geometry_file", "sig_tree_source"):
            self.assertEqual(len(compare_signature({key: ""}, {key: "x"})), 1)
            self.assertEqual(len(compare_signature({key: "x"}, {key: ""})), 1)
            self.assertEqual(compare_signature({key: "x"}, {key: "x"}), [])

    def test_unknown_digest_is_still_not_a_difference(self):
        for key in ("sig_geometry_sha256", "sig_tree_source_sha256"):
            self.assertEqual(compare_signature({key: ""}, {key: "ab"}), [])
            self.assertEqual(compare_signature({key: "ab"}, {key: ""}), [])
            self.assertEqual(len(compare_signature({key: "cd"}, {key: "ab"})), 1)

    def test_stl_file_added_after_the_first_write_makes_the_file_stale(self):
        with TemporaryDirectory() as t:
            d, prep = make_case(t)
            prep.sim.pr = PR.copy()
            prep.forcing.write_prof()
            self.assertEqual(read_input_file(d / file_name("udales", "001"))[2]["sig_geometry_file"], "")
            prep.sim.stl_file = "geom.001.stl"      # now named in namoptions (file absent: digest unknown)
            with self.assertRaisesRegex(ValueError, "sig_geometry_file"):
                prep.forcing.write_prof(force=True)
            removed = writer.purge_stale(d, writer.config_from_sim(prep.sim))
            self.assertEqual([p.name for p in removed], [file_name("udales", "001")])


class TestValidationGaps(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.case, self.prep = make_case(self.tmp.name)
        self.sim = self.prep.sim
        self.sim.pr = PR.copy()
        self.prep.forcing.write_prof()
        self.path = self.case / file_name("udales", "001")

    def test_write_input_groups_refuses_non_finite(self):
        for bad in (np.inf, -np.inf, np.nan):
            with self.subTest(bad):
                init = {"zt": PR[:, 0].copy(), **{k: np.ones(3) for k in ("thl", "qt", "u", "v", "tke")}}
                init["u"][1] = bad
                with self.assertRaisesRegex(ValueError, r"'u'.*non-finite"):
                    udbase.write_input_groups(self.case, "udales", {"/init": init}, expnr="001",
                                              cfg=writer.config_from_sim(self.sim))

    def test_read_requires_signature_id(self):
        with netCDF4.Dataset(self.path, "a") as ds:
            ds.delncattr("signature_id")
        with self.assertRaisesRegex(ValueError, "signature_id.*missing"):
            read_input_file(self.path)
        self.assertNotIn("signature_id", read_input_file(self.path, validate=False)[2])

    def test_read_requires_component_signature_id_of_a_forcing_file(self):
        self.prep.forcing.write_lscale()
        fpath = self.case / file_name("udales_forcing", "001")
        read_input_file(fpath)
        with netCDF4.Dataset(fpath, "a") as ds:
            ds.delncattr("component_signature_id")
        with self.assertRaisesRegex(ValueError, "component_signature_id.*missing"):
            read_input_file(fpath)

    def test_veg_forcing_with_a_veg_file_without_nvegpts_is_a_clean_error(self):
        # a file that is not a veg file where veg.nc.inp is expected: no /nvegpts dimension
        os.replace(self.path, self.case / file_name("veg", "001"))
        (self.case / "sveg.inp.001").write_text("# s\n1.0\n")
        with self.assertRaisesRegex(ValueError, "no nvegpts dimension"):
            udbase.convert_legacy_inputs(self.case, kinds=["veg_forcing"])

    def test_veg_forcing_write_without_sw_variable_is_a_clean_error(self):
        self.sim.veg = {"points": np.array([[0, 0, 0]]), "params": {
            "id": np.array([1]), "lad": np.array([1.0]), "cd": np.array([0.2]),
            "ud": np.array([0.1]), "dec": np.array([0.1]), "lsize": np.array([0.1]),
            "r_s": np.array([100.0])}}
        self.sim.zt = PR[:, 0].copy()
        self.prep.vegetation.save()
        for sw in ({}, {"sw": np.ones(2)}, {"time_sw": np.zeros(1)}):
            with self.subTest(sorted(sw)):
                with self.assertRaisesRegex(ValueError, "'sw' in '/sw'"):
                    udbase.write_input_groups(self.case, "veg_forcing", {"/sw": sw}, expnr="001",
                                              cfg=writer.config_from_sim(self.sim))


class TestUDBaseCorruptInputs(unittest.TestCase):
    """A corrupt NetCDF input: DataFormatError for the grid, warnings for optional fields."""

    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.case, self.prep = make_case(self.tmp.name)
        self.prep.sim.pr = PR.copy()
        self.prep.forcing.write_prof()

    def open(self, **kw):
        return UDBase("1", self.case, load_geometry=False, **kw)

    def corrupt(self, kind):
        (self.case / file_name(kind, "001")).write_bytes(b"this is not a netCDF file")

    def test_corrupt_udales_file_gives_data_format_error_and_one_count_warning(self):
        from exceptions import DataFormatError
        self.corrupt("udales")
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            with self.assertRaisesRegex(DataFormatError, "udales.nc.inp.001"):
                self.open()
        counts = [str(x.message) for x in w if "Cannot derive" in str(x.message)]
        self.assertEqual(len(counts), 1, counts)     # not one warning per count key

    def test_invalid_attribute_gives_data_format_error(self):
        from exceptions import DataFormatError
        with netCDF4.Dataset(self.case / file_name("udales", "001"), "a") as ds:
            ds.setncattr("signature_id", "xyz")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with self.assertRaises(DataFormatError):
                self.open()

    def test_corrupt_veg_file_warns_and_leaves_veg_unloaded(self):
        self.corrupt("veg")
        with self.assertWarnsRegex(UserWarning, "Error loading vegetation data"):
            sim = self.open()
        self.assertIsNone(sim.veg)

    def test_unreadable_ibm_warns_and_leaves_masks_and_sections_unloaded(self):
        from udbase_inputs.reader import CaseInputs
        boom = ValueError("corrupt /ibm")
        with mock.patch.object(CaseInputs, "ibm", side_effect=boom), \
                mock.patch.object(CaseInputs, "sections", side_effect=boom):
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                sim = self.open()
        msgs = " ".join(str(x.message) for x in w)
        self.assertIn("Solid mask not loaded", msgs)
        self.assertIn("Facet sections not loaded", msgs)
        self.assertEqual(sim.facsec, {})

    def test_counts_do_not_read_arrays_or_reopen_the_file(self):
        from udbase_inputs import reader
        sim = self.open(suppress_load_warnings=True)
        with mock.patch.object(reader, "read_input_file") as rd, \
                mock.patch.object(reader, "input_dim", wraps=reader.input_dim) as dim:
            sim._inputs._cache.clear()
            for key in reader.COUNT_KEYS:
                sim._inputs.count(key, 3)
        rd.assert_not_called()
        self.assertGreater(dim.call_count, 0)

    def test_counts_match_the_array_lengths(self):
        self.prep.sim.zt = PR[:, 0].copy()
        a = np.zeros((2, 3))
        self.prep.timedep.set_nudging(np.arange(2.0), a, a, a, a)
        sim = self.open(suppress_load_warnings=True)
        self.assertEqual(sim._inputs.count("ntimedepnudge", 3), 2)
        self.assertIsNone(sim._inputs.count("ntimedepsurf", 3))


class TestToolNits(unittest.TestCase):
    def test_ud_inp2nc_works_through_a_symlink(self):
        with TemporaryDirectory() as t:
            link = Path(t) / "ud_inp2nc"
            link.symlink_to(REPO_ROOT / "bin" / "ud_inp2nc")
            env = dict(os.environ)
            if "PYTHONPATH" in env:
                keep = [p for p in env["PYTHONPATH"].split(os.pathsep)
                        if p and Path(p).resolve() != PYTHON_DIR.resolve()]
                if keep:
                    env["PYTHONPATH"] = os.pathsep.join(keep)
                else:
                    del env["PYTHONPATH"]
            empty = Path(t) / "case"
            empty.mkdir()
            r = subprocess.run([sys.executable, str(link), str(empty)], capture_output=True,
                               text=True, env=env, cwd=t)
            self.assertNotIn("ModuleNotFoundError", r.stderr)     # tools/python was found
            self.assertIn("expected exactly one namoptions", r.stderr)

    def test_nan_fill_value_attribute_compares_equal(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "ud_compare_inputs_nits", REPO_ROOT / "tools" / "ud_compare_inputs.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        mod.try_import_netcdf()
        with TemporaryDirectory() as t:
            paths = []
            for n, fill in (("a.nc", np.nan), ("b.nc", np.nan), ("c.nc", -1.0)):
                with netCDF4.Dataset(Path(t) / n, "w") as ds:
                    ds.createDimension("n", 2)
                    ds.createVariable("x", "f8", ("n",), fill_value=fill)
                paths.append(str(Path(t) / n))
            self.assertTrue(mod._compare_attrs("x", paths[:2]))      # NaN == NaN
            self.assertFalse(mod._compare_attrs("x", [paths[0], paths[2]]))   # a real difference

    def test_string_and_number_attributes_are_not_coerced(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "ud_compare_inputs_types", REPO_ROOT / "tools" / "ud_compare_inputs.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        mod.try_import_netcdf()
        self.assertFalse(mod._attr_equal("1", 1))
        self.assertFalse(mod._attr_equal(1.0, "1.0"))
        self.assertFalse(mod._attr_equal(b"1", 1))
        self.assertTrue(mod._attr_equal(1, 1.0))
        self.assertTrue(mod._attr_equal("abc", "abc"))
        self.assertTrue(mod._attr_equal([float("nan"), 1.0], [float("nan"), 1.0]))   # as _attr_value passes them


class TestCountSources(unittest.TestCase):
    """An unreadable count source skips only its own counts, with one warning per source."""

    def test_other_sources_still_give_their_counts(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        case, prep = make_case(tmp.name)
        prep.sim.pr = PR.copy()
        prep.forcing.write_prof()

        def count(_self, key, ktot=None):
            if key.startswith(("nsolpts_", "nbndpts_", "nfctsecs_")):
                raise OSError("udales.nc.inp.001 is unreadable")
            return 7

        with mock.patch("udbase_inputs.reader.CaseInputs.count", count), \
                warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            sim = UDBase("1", case, load_geometry=False)
        self.assertEqual(
            (sim.ntrees, sim.ntimedepsurf, sim.ntimedepnudge,
             sim.nfcts, sim.nnz, sim.nfaclyrs, sim.ntimedepsw, sim.ntimedeplw),
            (7, 7, 7, 7, 7, 7, 7, 7),
        )
        self.assertFalse(hasattr(sim, "nsolpts_u"))
        msgs = [str(x.message) for x in w if "Cannot derive" in str(x.message)]
        self.assertEqual(len(msgs), 1, msgs)
        self.assertIn("udales inputs", msgs[0])


if __name__ == "__main__":
    unittest.main()
