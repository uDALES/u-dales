"""Review fixes of PR #438 in udbase_inputs, UDBase and the tools (issue #437).

Each test fails on the code before its fix (checked by reverting the fix).
"""
import os
import subprocess
import sys
import unittest
import warnings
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


if __name__ == "__main__":
    unittest.main()
