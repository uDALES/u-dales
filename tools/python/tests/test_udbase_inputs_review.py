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


if __name__ == "__main__":
    unittest.main()
