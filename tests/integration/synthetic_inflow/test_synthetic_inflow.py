#!/usr/bin/env python3
"""Integration test for tools/syntheticInflow/modSyntheticInflow.f90.

Compiles the synthetic inflow generator with FFTW3, OpenMP, and ``-fcheck=bounds``,
runs a small non-square case (``jtot = 12 < ktot = 20``, ``jh = kh = 2``,
``ltempeq = lmoist = .true.``, ``nprocy = 2``), and checks:
- zero out-of-bounds accesses (guards the former ``massFluxCorrection`` and
  ``bilinear_interp`` indexing bugs),
- mass-flux conservation (``u_bulk``),
- exact ghost-cell halo replication in the binary driver files,
- line-delimited text driver dumps and well-formed ``driver_generation.log``,
- shell syntax of ``tools/generate_synthetic_inflow.sh``.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import textwrap
import unittest
from pathlib import Path
from typing import List, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
SRC_FILE = REPO_ROOT / "tools" / "syntheticInflow" / "modSyntheticInflow.f90"
SCRIPT_FILE = REPO_ROOT / "tools" / "generate_synthetic_inflow.sh"


def _fftw_flags() -> Tuple[List[str], List[str]]:
    for env_var in ("EBROOTFFTW", "FFTW_ROOT"):
        root = os.environ.get(env_var)
        if root and Path(root, "include", "fftw3.f").is_file():
            return [f"-I{root}/include"], [f"-L{root}/lib", f"-Wl,-rpath,{root}/lib", "-lfftw3"]

    if shutil.which("pkg-config") and subprocess.run(["pkg-config", "--exists", "fftw3"]).returncode == 0:
        inc = subprocess.check_output(["pkg-config", "--variable=includedir", "fftw3"], text=True).strip()
        libs = subprocess.check_output(["pkg-config", "--libs", "fftw3"], text=True).split()
        return ([f"-I{inc}"] if inc else []), libs

    for inc in ("/opt/homebrew/include", "/usr/local/include", "/usr/include"):
        if Path(inc, "fftw3.f").is_file():
            lib = str(Path(inc).parent / "lib")
            return [f"-I{inc}"], ([f"-L{lib}", "-lfftw3"] if inc != "/usr/include" else ["-lfftw3"])

    return [], ["-lfftw3"]


class SyntheticInflowTests(unittest.TestCase):
    def test_shell_script_syntax(self) -> None:
        res = subprocess.run(["bash", "-n", str(SCRIPT_FILE)], capture_output=True, text=True, check=False)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("-lfftw3", SCRIPT_FILE.read_text(encoding="utf-8"))

    def test_build_and_run_nonsquare_grid(self) -> None:
        fc = os.environ.get("SYNINFLOW_FC") or shutil.which("gfortran")
        if not fc:
            raise RuntimeError("gfortran not found in PATH")
        cflags, libs = _fftw_flags()

        expnr = "990"
        itot, jtot, ktot, nprocy = 8, 12, 20, 2  # ny < nz exercises massFluxCorrection & bilinear_interp
        jh, kh = 2, 2  # iadv_mom = 5 (fluxlimiter)
        dtmax, runtime, dz = 0.5, 2.0, 1.0
        nt_steps = int(round(runtime / dtmax)) + 1

        with tempfile.TemporaryDirectory(prefix="udales-syninflow-") as tmp:
            run_dir = Path(tmp)
            exe = run_dir / "synInflow_executable"
            comp = subprocess.run(
                [fc, "-O2", "-fopenmp", "-fcheck=bounds", *cflags, str(SRC_FILE), "-o", str(exe), *libs],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(comp.returncode, 0, f"compile failed:\n{comp.stderr}")

            (run_dir / f"namoptions.{expnr}").write_text(
                textwrap.dedent(f"""\
                    &RUN
                    iexpnr = 990
                    runtime = {runtime}
                    dtmax = {dtmax}
                    nprocy = {nprocy}
                    /
                    &DOMAIN
                    itot = {itot}
                    jtot = {jtot}
                    ktot = {ktot}
                    xlen = {float(itot)}
                    ylen = {float(jtot)}
                    /
                    &PHYSICS
                    ltempeq = .true.
                    lmoist = .true.
                    /
                    &DYNAMICS
                    iadv_mom = 5
                    /
                    &STG
                    lcalc_time_and_length_scale = .true.
                    lcheck_driver_outputs = .true.
                    /
                """),
                encoding="utf-8",
            )
            (run_dir / f"prof.inp.{expnr}").write_text(
                "# prof\n# z\n" + "\n".join(f"{(k + 0.5) * dz:.6f}" for k in range(ktot)) + "\n",
                encoding="utf-8",
            )

            umean = np.array([2.0 + 0.1 * k for k in range(ktot + 1)], dtype=np.float64)
            (run_dir / "Reynolds_stress_profiles_velocity.txt").write_text(
                "# z u R11 R21 R22 R31 R32 R33\n"
                + "\n".join(f"{k * dz:.6f} {umean[k]:.6f} 0.25 0.02 0.16 -0.05 0.01 0.12" for k in range(ktot + 1))
                + "\n",
                encoding="utf-8",
            )
            (run_dir / "Reynolds_stress_profiles_temp.txt").write_text(
                "# z T R41 R42 R43 R44\n"
                + "\n".join(f"{k * dz:.6f} 300.0 0.01 0.0 0.01 0.04" for k in range(ktot + 1))
                + "\n",
                encoding="utf-8",
            )
            (run_dir / "Reynolds_stress_profiles_moist.txt").write_text(
                "# z q R51 R52 R53 R54 R55\n"
                + "\n".join(f"{k * dz:.6f} 0.010 0.0 0.0 0.0 0.0 1.0e-6" for k in range(ktot + 1))
                + "\n",
                encoding="utf-8",
            )

            env = {**os.environ, "OMP_NUM_THREADS": "2"}
            run = subprocess.run([str(exe), expnr], cwd=run_dir, env=env, capture_output=True, text=True, check=False)
            self.assertEqual(run.returncode, 0, f"run failed:\n{run.stdout}\n{run.stderr}")

            # Log file: complete and free of format overflow
            log = (run_dir / "driver_generation.log").read_text(encoding="utf-8")
            self.assertIn("Driver file generation completed successfully.", log)
            self.assertNotIn("****", log)

            # Text output: one line per vertical level, exact mass-flux conservation
            u_lines = (run_dir / "u_driver.txt").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(u_lines), (ktot + 1) * nt_steps)
            u_vals = np.loadtxt(run_dir / "u_driver.txt").reshape((nt_steps, ktot + 1, jtot + 1))
            self.assertTrue(np.all(np.isfinite(u_vals)))

            weights = np.full(ktot + 1, dz)
            weights[0] = weights[-1] = 0.5 * dz
            u_bulk_expected = float(np.dot(umean, weights) / weights.sum())
            for slab in u_vals:
                unew = (slab[:, 1:-1].sum(axis=1) + 0.5 * (slab[:, 0] + slab[:, -1])) / jtot
                self.assertAlmostEqual(float(np.dot(unew, weights) / weights.sum()), u_bulk_expected, places=9)

            # Binary driver files: finite values and exact lateral ghost-cell replication
            ny_rec, nz_rec = jtot // nprocy + 2 * jh, ktot + 2 * kh
            for prefix in ("udriver", "vdriver", "wdriver", "hdriver", "qdriver"):
                for pid in range(nprocy):
                    arr = np.fromfile(run_dir / f"{prefix}_{pid:03d}.{expnr}", dtype="<f8")
                    arr = arr.reshape((nt_steps, nz_rec, ny_rec))
                    self.assertTrue(np.all(np.isfinite(arr)))
                    if pid == 0:
                        for g in range(jh):
                            np.testing.assert_array_equal(arr[:, :, g], arr[:, :, jh])
                    if pid == nprocy - 1:
                        for g in range(jh):
                            np.testing.assert_array_equal(arr[:, :, -(g + 1)], arr[:, :, -(jh + 1)])


if __name__ == "__main__":
    unittest.main(verbosity=2)
