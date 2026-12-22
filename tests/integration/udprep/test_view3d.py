from __future__ import annotations

import os
import subprocess
import unittest
from pathlib import Path

import netCDF4
import numpy as np
from scipy import sparse

from tools.python.tests._common import REPO_ROOT, copy_case
from udbase_inputs.ncio import read_input_file
from udbase_inputs.schema import file_name, group_path, var_name
from udprep import UDPrep
from udgeom.view3d import (
    read_view3d_output,
    resolve_view3d_exe,
)


DATA_DIR = Path(__file__).resolve().parent / "data"


class TestView3D(unittest.TestCase):
    def setUp(self):
        self._old_preproc_ncpu = os.environ.get("PREPROC_NCPU")
        if self._old_preproc_ncpu is None:
            os.environ["PREPROC_NCPU"] = "8"
        self.addCleanup(self._restore_preproc_ncpu)

        self.temp_dir, self.case_dir = copy_case(REPO_ROOT / "examples" / "101")
        self.addCleanup(self.temp_dir.cleanup)

        exe = resolve_view3d_exe()
        if not exe.exists():
            raise unittest.SkipTest(f"View3D executable not found at {exe}")

    def _restore_preproc_ncpu(self):
        if self._old_preproc_ncpu is None:
            os.environ.pop("PREPROC_NCPU", None)
        else:
            os.environ["PREPROC_NCPU"] = self._old_preproc_ncpu

    def _assert_geometry_nc_vf(self, geom_path: Path, vf, svf: np.ndarray) -> None:
        g_fac = group_path("geometry", "facets")
        g_vf = group_path("geometry", "viewfactors")
        v_svf = var_name("geometry", "facets", "svf")
        v_row = var_name("geometry", "viewfactors", "vf_row")
        v_col = var_name("geometry", "viewfactors", "vf_col")
        v_vf = var_name("geometry", "viewfactors", "vf")

        kind, data, _ = read_input_file(geom_path)
        self.assertEqual(kind, "geometry")
        self.assertIn(g_fac, data)
        self.assertIn(v_svf, data[g_fac])
        self.assertTrue(np.array_equal(data[g_fac][v_svf], svf))

        self.assertIn(g_vf, data)
        rows = data[g_vf][v_row]
        cols = data[g_vf][v_col]
        vals = data[g_vf][v_vf]
        self.assertEqual(len(rows), vf.nnz)
        self.assertEqual(len(cols), vf.nnz)
        self.assertEqual(len(vals), vf.nnz)
        self.assertEqual(rows.dtype, np.int32)
        self.assertEqual(cols.dtype, np.int32)
        self.assertEqual(vals.dtype, np.float64)
        self.assertGreaterEqual(int(rows.min()), 1)
        self.assertLessEqual(int(rows.max()), vf.shape[0])
        self.assertGreaterEqual(int(cols.min()), 1)
        self.assertLessEqual(int(cols.max()), vf.shape[1])

        order = np.lexsort((cols, rows))
        self.assertTrue(np.array_equal(order, np.arange(len(rows))), "sparse COO must be sorted by (row, col)")
        reconstructed = sparse.csr_matrix((vals, (rows - 1, cols - 1)), shape=vf.shape)
        self.assertEqual((reconstructed - vf.tocsr()).nnz, 0)

        with netCDF4.Dataset(geom_path, "r") as ds:
            grp = ds
            for part in g_vf.strip("/").split("/"):
                grp = grp.groups[part]
            for vname in (v_row, v_col, v_vf):
                filters = grp.variables[vname].filters() or {}
                self.assertTrue(filters.get("zlib", False), f"{g_vf}/{vname} must be zlib-compressed")

    def _assert_no_legacy_vf_files(self) -> None:
        for name in ("vf.nc.inp.101", "vfsparse.inp.101", "svf.inp.101", "vf.txt", "vf.bin"):
            self.assertFalse((self.case_dir / name).exists(), f"legacy file {name} must not be written")
        self.assertNotIn("nnz", (self.case_dir / "namoptions.101").read_text(encoding="ascii").lower())

    def test_calc_view_factors(self):
        prep = UDPrep("101", self.case_dir, load_geometry=True)
        prep.radiation.view3d_out = 0
        prep.radiation.lvfsparse = False
        legacy_vs3 = self.case_dir / "facets.vs3"
        legacy_vs3.write_text("legacy view3d input\n", encoding="ascii")

        vf, svf, paths = prep.radiation.calc_view_factors(maxD=100.0, force=True)
        vf_cached, svf_cached, cached_paths = prep.radiation.calc_view_factors(maxD=100.0, force=False)

        self.assertEqual(vf.shape[0], prep.sim.geom.stl.faces.shape[0])
        self.assertEqual(vf.shape[0], vf.shape[1])
        self.assertEqual(svf.shape[0], vf.shape[0])
        self.assertEqual(paths["vs3"].name, "facets.101.vs3")
        self.assertEqual(paths["geometry"].name, file_name("geometry", "101"))
        self.assertTrue(paths["vs3"].exists())
        self.assertTrue(paths["geometry"].exists())
        self.assertFalse(legacy_vs3.exists())
        self.assertGreater(vf.nnz, 0)
        self._assert_geometry_nc_vf(paths["geometry"], vf, svf)
        self._assert_no_legacy_vf_files()
        self.assertEqual(cached_paths["vs3"], paths["vs3"])
        self.assertEqual(cached_paths["geometry"], paths["geometry"])
        self.assertIs(vf_cached, vf)
        self.assertIs(svf_cached, svf)

    def test_calc_view_factors_direct_sparse(self):
        prep = UDPrep("101", self.case_dir, load_geometry=True)
        prep.radiation.view3d_out = 2
        prep.radiation.lvfsparse = True

        vf, svf, paths = prep.radiation.calc_view_factors(maxD=100.0, force=True)
        vf_cached, svf_cached, cached_paths = prep.radiation.calc_view_factors(maxD=100.0, force=False)

        self.assertEqual(vf.shape[0], prep.sim.geom.stl.faces.shape[0])
        self.assertEqual(vf.shape[0], vf.shape[1])
        self.assertEqual(svf.shape[0], vf.shape[0])
        self.assertEqual(paths["vs3"].name, "facets.101.vs3")
        self.assertEqual(paths["geometry"].name, file_name("geometry", "101"))
        self.assertTrue(paths["vs3"].exists())
        self.assertTrue(paths["geometry"].exists())
        self.assertGreater(vf.nnz, 0)
        self._assert_geometry_nc_vf(paths["geometry"], vf, svf)
        self._assert_no_legacy_vf_files()
        self.assertEqual(cached_paths["vs3"], paths["vs3"])
        self.assertEqual(cached_paths["geometry"], paths["geometry"])
        self.assertIs(vf_cached, vf)
        self.assertIs(svf_cached, svf)

        # Fresh UDPrep instance reuses geometry.nc.inp without running View3D again
        prep_reload = UDPrep("101", self.case_dir, load_geometry=True)
        prep_reload.radiation.view3d_out = 2
        vf_disk, svf_disk, disk_paths = prep_reload.radiation.calc_view_factors(maxD=100.0, force=False)
        self.assertEqual(disk_paths["geometry"], paths["geometry"])
        self.assertEqual((vf_disk.tocsr() - vf.tocsr()).nnz, 0)
        self.assertTrue(np.array_equal(svf_disk, svf))

    def test_adjacent_obstructor_does_not_increase_view_factor(self):
        source = DATA_DIR / "view3d_adjacent_obstructor.vs3"
        obstructed_input = self.case_dir / source.name
        unobstructed_input = self.case_dir / "view3d_unobstructed.vs3"
        obstructed_input.write_bytes(source.read_bytes())
        unobstructed_input.write_text(
            "\n".join(
                line
                for line in source.read_text(encoding="ascii").splitlines()
                if not line.startswith("O 3 ")
            )
            + "\n",
            encoding="ascii",
        )

        exe = resolve_view3d_exe()
        obstructed_output = self.case_dir / "view3d_obstructed.out"
        unobstructed_output = self.case_dir / "view3d_unobstructed.out"
        env = os.environ.copy()
        env["VIEW3D_NUM_THREADS"] = "1"
        env["OMP_NUM_THREADS"] = "1"
        for input_path, output_path in (
            (obstructed_input, obstructed_output),
            (unobstructed_input, unobstructed_output),
        ):
            subprocess.run(
                [str(exe), str(input_path), str(output_path)],
                cwd=self.case_dir,
                env=env,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )

        obstructed = read_view3d_output(
            obstructed_output, nfacets=2, outformat=2
        )
        unobstructed = read_view3d_output(
            unobstructed_output, nfacets=2, outformat=2
        )
        self.assertLessEqual(
            float(obstructed[0, 1]),
            float(unobstructed[0, 1]) + 1.0e-6,
        )
        self.assertLess(
            float(obstructed[0, 1]),
            float(unobstructed[0, 1]) - 1.0e-3,
        )


if __name__ == "__main__":
    unittest.main()
