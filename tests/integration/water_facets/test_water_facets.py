"""Exercise the water-facet (walltype -21) energy-balance behaviour.

Self-contained on examples/201: ground facets west of x = 64 m are retyped to
the water band in ``geometry.nc.inp``, a water material (nfaclyrs = 5) with an
effective conductivity of 1000 W/m/K is appended to ``seb.nc.inp /materials``,
and short MPI runs verify that

 * the water column stays isothermal at the anchor temperature (waterT, or
   flrT when waterT is not set), while ordinary facets keep the bldT anchor;
 * water facets produce a negative (evaporative) latent heat flux ef through
   the saturated, resistance-free open-water branch, while non-vegetated,
   non-water facets produce none.

Skips when the executable, an MPI launcher, or trimesh are unavailable.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import f90nml
import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools" / "python"))

from udbase import write_input_groups  # noqa: E402
from udbase_inputs.ncio import pack_names, read_input_file, unpack_names  # noqa: E402
from udbase_inputs.schema import file_name, group_path, var_name  # noqa: E402

FIXTURE = ROOT / "examples" / "201"
EXECUTABLE = Path(os.environ.get("UDALES_EXE", ROOT / "bin" / "u-dales")).resolve()

CASE = 201
CASE_STR = f"{CASE:03d}"
FLRT = 295.0
BLDT = 301.0
WATER_LAMBDA = 1000.0
WATER_C = 4.18e6
RUNTIME = 30.0


def _water_facet_ids() -> np.ndarray:
    """Ground-level upward facets west of x=64 m, in STL (= facets.inp) order."""
    import trimesh

    mesh = trimesh.load(FIXTURE / "geom.201.STL", process=False)
    normals = np.asarray(mesh.face_normals)
    centres = np.asarray(mesh.triangles_center)
    ground = (normals[:, 2] > 0.99) & (np.abs(centres[:, 2]) < 1e-3)
    return np.flatnonzero(ground & (centres[:, 0] < 64.0))


class WaterFacetTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not EXECUTABLE.is_file():
            raise unittest.SkipTest(f"uDALES executable not found: {EXECUTABLE}")
        cls.mpiexec = shutil.which(os.environ.get("MPIEXEC", "mpiexec"))
        if cls.mpiexec is None:
            raise unittest.SkipTest("MPI launcher not found")
        try:
            cls.water = _water_facet_ids()
        except ImportError:
            raise unittest.SkipTest("trimesh not available")
        g_fac = group_path("geometry", "facets")
        v_fac = var_name("geometry", "facets", "facets")
        geom = read_input_file(FIXTURE / file_name("geometry", CASE_STR))[1]
        cls.types = np.asarray(geom[g_fac][v_fac], dtype=int)

    def _build_case(self, case_dir: Path, *, watert: float | None) -> None:
        case_dir.mkdir(parents=True)
        for source in FIXTURE.iterdir():
            if source.name in ("config.sh", "info.txt"):
                continue
            shutil.copy(source, case_dir / source.name)

        eb_patch = {"flrt": FLRT}
        if watert is not None:
            eb_patch["watert"] = watert
        nml_path = case_dir / f"namoptions.{CASE}"
        # Drop obsolete tfielddump line if present, then patch cleanly (preserving stl_file)
        nml_text = "\n".join(
            ln for ln in nml_path.read_text(encoding="utf-8").splitlines()
            if not ln.lstrip().lower().startswith("tfielddump")
        ) + "\n"
        nml_path.write_text(nml_text, encoding="utf-8")
        patched = nml_path.with_suffix(".patched")
        f90nml.patch(
            str(nml_path),
            {
                "run": {"runtime": RUNTIME, "trestart": 1.0e6},
                "output": {
                    "lfielddump": False, "ltdump": False, "lxytdump": False,
                    "tinstantdump": 1.0e6,
                },
                "energybalance": eb_patch,
            },
            str(patched),
        )
        patched.replace(nml_path)

        # Retype selected ground facets to walltype -21 in geometry.nc.inp /facets
        g_fac = group_path("geometry", "facets")
        v_fac = var_name("geometry", "facets", "facets")
        geom_path = case_dir / file_name("geometry", CASE_STR)
        fac_group = dict(read_input_file(geom_path)[1][g_fac])
        new_facets = fac_group[v_fac].copy()
        new_facets[self.water] = np.int32(-21)
        fac_group[v_fac] = new_facets
        write_input_groups(case_dir, "geometry", {g_fac: fac_group}, expnr=CASE_STR)

        # Append material -21 (nfaclyrs = 5) to seb.nc.inp /materials and update /init for water facets
        g_mat = group_path("seb", "materials")
        g_init = group_path("seb", "init")
        vn = lambda vid: var_name("seb", "materials", vid)  # noqa: E731
        v_off = var_name("seb", "init", "facnode_offset")
        v_facT = var_name("seb", "init", "facT")
        seb_path = case_dir / file_name("seb", CASE_STR)
        seb_data = read_input_file(seb_path)[1]
        mat = dict(seb_data[g_mat])
        n_layers = int(mat[vn("nlayers")][0])
        k = WATER_LAMBDA / WATER_C
        mat[vn("material_id")] = np.append(mat[vn("material_id")], np.int32(-21)).astype(np.int32)
        mat[vn("material_name")] = pack_names(unpack_names(mat[vn("material_name")]) + ["water"])
        mat[vn("faclGR")] = np.append(mat[vn("faclGR")], np.int32(0)).astype(np.int32)
        mat[vn("facz0")] = np.append(mat[vn("facz0")], np.float64(0.003))
        mat[vn("facz0h")] = np.append(mat[vn("facz0h")], np.float64(0.00003))
        mat[vn("facalb")] = np.append(mat[vn("facalb")], np.float64(0.06))
        mat[vn("facem")] = np.append(mat[vn("facem")], np.float64(0.95))
        mat[vn("nlayers")] = np.append(mat[vn("nlayers")], np.int32(n_layers)).astype(np.int32)
        mat[vn("matlyr_offset")] = np.append(
            mat[vn("matlyr_offset")],
            np.int32(int(mat[vn("matlyr_offset")][-1]) + n_layers),
        ).astype(np.int32)
        mat[vn("matnode_offset")] = np.append(
            mat[vn("matnode_offset")],
            np.int32(int(mat[vn("matnode_offset")][-1]) + n_layers + 1),
        ).astype(np.int32)
        mat[vn("facd")] = np.concatenate([mat[vn("facd")], np.full(n_layers, 0.30, dtype=np.float64)])
        mat[vn("faccp")] = np.concatenate([mat[vn("faccp")], np.full(n_layers, WATER_C, dtype=np.float64)])
        mat[vn("faclam")] = np.concatenate([mat[vn("faclam")], np.full(n_layers, WATER_LAMBDA, dtype=np.float64)])
        mat[vn("fackappa")] = np.concatenate([mat[vn("fackappa")], np.full(n_layers + 1, k, dtype=np.float64)])

        init = {k_: v_.copy() for k_, v_ in seb_data[g_init].items()}
        anchor = FLRT if watert is None else float(watert)
        facT_2d = init[v_facT].reshape(len(self.types), n_layers + 1)
        facT_2d[self.water, :] = anchor
        init[v_facT] = np.ascontiguousarray(facT_2d.reshape(-1), dtype=np.float64)
        write_input_groups(case_dir, "seb", {g_mat: mat, g_init: init}, expnr=CASE_STR)

    def _run(self, case_dir: Path) -> None:
        result = subprocess.run(
            [self.mpiexec, "-n", "4", str(EXECUTABLE), f"namoptions.{CASE}"],
            cwd=case_dir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, timeout=1800,
        )
        tail = "\n".join(result.stdout.splitlines()[-30:])
        self.assertEqual(result.returncode, 0, f"solver failed:\n{tail}")

    def _facet_temperature(self, case_dir: Path) -> np.ndarray:
        with Dataset(case_dir / f"facT.{CASE}.nc") as ds:
            ds.set_auto_mask(False)
            return np.asarray(ds.variables["T"][-1])  # (layers, facets) at t_end

    def test_water_column_anchored_at_watert_and_evaporating(self):
        watert = 296.5
        with tempfile.TemporaryDirectory() as tmp:
            case_dir = Path(tmp) / "case"
            self._build_case(case_dir, watert=watert)
            self._run(case_dir)

            T = self._facet_temperature(case_dir)
            water = np.zeros(len(self.types), dtype=bool)
            water[self.water] = True
            # column isothermal at the anchor; deep node exactly the anchor
            self.assertLess(np.abs(T[-1, :][water] - watert).max(), 1e-6)
            self.assertLess(np.abs(T[:, water] - watert).max(), 0.5)
            # ordinary facets keep the building anchor
            self.assertLess(np.abs(T[-1, :][~water] - BLDT).max(), 1e-6)

            with Dataset(case_dir / f"facEB.{CASE}.nc") as ds:
                ds.set_auto_mask(False)
                ef = np.asarray(ds.variables["ef"][-1])
            ef_water = ef[self.water]
            # evaporation: energy leaves the facet (uDALES sign: into facet > 0)
            self.assertLess(ef_water.mean(), -1.0)
            self.assertGreater(ef_water.min(), -2000.0)
            # non-water, non-vegetated facets have no latent flux
            self.assertEqual(float(np.abs(ef[~water]).max()), 0.0)

    def test_default_anchor_falls_back_to_flrt(self):
        with tempfile.TemporaryDirectory() as tmp:
            case_dir = Path(tmp) / "case"
            self._build_case(case_dir, watert=None)
            self._run(case_dir)
            T = self._facet_temperature(case_dir)
            water = np.zeros(len(self.types), dtype=bool)
            water[self.water] = True
            self.assertLess(np.abs(T[-1, :][water] - FLRT).max(), 1e-6)
            self.assertLess(np.abs(T[:, water] - FLRT).max(), 0.5)


if __name__ == "__main__":
    unittest.main()
