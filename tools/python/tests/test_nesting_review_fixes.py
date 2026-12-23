"""Regression tests for the PR #376 review findings (Python side)."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

TESTS_DIR = Path(__file__).resolve().parent
if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

from _common import PYTHON_DIR, REPO_ROOT  # noqa: E402

if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from exceptions import ConfigurationError  # noqa: E402

from test_nesting_top import _TmpCase, random_top_data  # noqa: E402
from udprep.nesting import (  # noqa: E402
    NESTPARENT_SPEC,
    SPEC as NESTING_SPEC,
    NestGrid,
    NestingAlignmentError,
    NestingSchemaError,
    _check_nzone_top,
    _unwritten_values,
    apply_divergence_correction,
    check_alignment,
    ghost_extended_grid,
    read_nesting_file,
    validate_nesting_file,
    write_nesting_file,
)

DEFAULT_FILL = 9.969209968386869e36


class TestFileValidation(_TmpCase):

    def written(self, name="a.nc", **kwargs):
        data = random_top_data(**kwargs)
        apply_divergence_correction(data)
        return write_nesting_file(self.tmp / name, data)

    def test_default_fill_value_is_rejected(self):
        path = self.written()
        with Dataset(path, "a") as ds:
            ds.variables["w_top"][1, 0, 0, 0] = DEFAULT_FILL
        with self.assertRaises(NestingSchemaError):
            validate_nesting_file(path)
        with self.assertRaises(NestingSchemaError):
            read_nesting_file(path)

    def test_explicit_fill_value_and_masks_are_unwritten(self):
        class Var:
            _FillValue = -999.0

        self.assertTrue(_unwritten_values(np.array([1.0, -999.0]), Var()))
        self.assertTrue(_unwritten_values(np.array([1.0, DEFAULT_FILL])))
        self.assertTrue(_unwritten_values(np.ma.masked_array([1.0, 2.0], mask=[0, 1])))
        self.assertFalse(_unwritten_values(np.array([1.0, 2.0]), Var()))

    def test_origin_must_be_zero(self):
        path = self.written()
        with Dataset(path, "a") as ds:
            for name in ("xh", "xf"):
                ds.variables[name][:] = ds.variables[name][:] + 1.0
        with self.assertRaises(NestingSchemaError) as ctx:
            validate_nesting_file(path)
        self.assertIn("origin", str(ctx.exception))

    def test_bad_zh_with_a_top_is_a_schema_error_not_a_configuration_error(self):
        path = self.written()
        with Dataset(path, "a") as ds:
            zh = ds.variables["zh"][:]
            zh[2] = zh[1]
            ds.variables["zh"][:] = zh
        with self.assertRaises(NestingSchemaError) as ctx:
            validate_nesting_file(path)
        self.assertIn("not increasing", str(ctx.exception))

    def test_raw_backend_validates(self):
        data = random_top_data()
        apply_divergence_correction(data)
        path = write_nesting_file(self.tmp / "r.dat", data)
        read_nesting_file(path)                      # clean: fine
        blob = np.fromfile(path, dtype="<f8")
        blob[3] = np.nan
        blob.tofile(path)
        with self.assertRaises(NestingSchemaError):
            read_nesting_file(path, validate=True)
        read_nesting_file(path, validate=False)      # opt-out still reads

    def test_nzone_top_must_be_below_ktot(self):
        grid = random_top_data().grid
        _check_nzone_top(grid, grid.ktot - 1)
        with self.assertRaises(ConfigurationError):
            _check_nzone_top(grid, grid.ktot)
        path = self.written()
        with Dataset(path, "a") as ds:
            ds.setncattr("nzone_top", np.int32(grid.ktot))
        with self.assertRaises(NestingSchemaError) as ctx:
            validate_nesting_file(path)
        self.assertIn("below ktot", str(ctx.exception))


class TestEndpointAlignment(unittest.TestCase):

    def test_child_ends_inside_parent_cells_is_rejected(self):
        parent = NestGrid.from_faces([0.0, 10, 20, 30], [0.0, 10, 20, 30], [0.0, 10, 20, 30])
        child = NestGrid.from_faces([5.0, 10, 15, 20, 25], [0.0, 10, 20, 30], [0.0, 10, 20, 30])
        with self.assertRaises(NestingAlignmentError):
            check_alignment(parent, child)

    def test_aligned_endpoints_and_ghost_top_still_pass(self):
        parent = NestGrid.from_faces([0.0, 10, 20, 30], [0.0, 10, 20, 30], [0.0, 30, 60])
        child = NestGrid.from_faces([10.0, 15, 20], [0.0, 10, 20, 30], [0.0, 10, 20, 30])
        report = check_alignment(parent, child)
        self.assertEqual(report["x"], 0.0)
        ghost = ghost_extended_grid(child)           # upper z face at 40: no parent face
        with self.assertRaises(NestingAlignmentError):
            check_alignment(parent, ghost)
        check_alignment(parent, ghost, ghost_top=True)


class TestNamelistDefaults(unittest.TestCase):
    """defaults.json carries every key of the Fortran &NESTING / &NESTPARENT namelists."""

    @staticmethod
    def fortran_keys(namelist):
        import re
        src = (REPO_ROOT / "src" / "in_readnamelists.f90").read_text()
        match = re.search(rf"namelist/{namelist}/((?:[^\n]*&\s*\n)*[^\n]*)", src)
        return {k for k in re.sub(r"[&\s]", "", match.group(1)).split(",") if k}

    def test_every_namelist_key_has_a_default(self):
        for namelist, spec in (("NESTING", NESTING_SPEC), ("NESTPARENT", NESTPARENT_SPEC)):
            keys = self.fortran_keys(namelist)
            self.assertGreater(len(keys), 5)
            self.assertEqual(keys, set(spec.fields), namelist)

    def test_defaults_match_the_solver(self):
        d = NESTING_SPEC.defaults
        self.assertEqual((d["nest_topguardwidth"], d["nest_topzonewidth"], d["dt_nest_stats"]),
                         (0.0, 0.0, -1.0))
        self.assertIs(d["l_nest_endabort"], True)


if __name__ == "__main__":
    unittest.main()
