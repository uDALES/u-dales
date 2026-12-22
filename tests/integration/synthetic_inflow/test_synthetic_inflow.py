#!/usr/bin/env python3
"""Integration and numerical verification tests for tools/syntheticInflow.

Verifies:
1. ``tools/syntheticInflow/modSyntheticInflow.f90`` compiles and links with
   FFTW3 and OpenMP (including ``-fcheck=bounds``).
2. Running the compiled generator on a non-square grid (``jtot != ktot``,
   specifically ``ny = 12 < nz = 20``) with ``ltempeq = .true.``,
   ``lmoist = .true.``, ``lcheck_driver_outputs = .true.``, ``nprocy = 2``,
   and ``iadv_mom = 5`` (``jh = kh = 2``) succeeds with bounds checking
   enabled — catching the former ``udriver(nz,iz)`` out-of-bounds bug in
   ``massFluxCorrection`` and ``u0(jb-j,:) = u0(:,jb-j+1)`` shape-mismatch
   bugs in ``bilinear_interp``.
3. Mass-flux correction preserves ``u_bulk``, ghost-cell halo replication in
   the binary driver files is exact, text driver files have one line per
   vertical level, and ``driver_generation.log`` is well-formed.
4. The real-to-complex / complex-to-real FFT correlation algorithm used in
   ``calc_psi`` matches the direct 2D correlation to machine precision
   (``< 1e-13``) across uneven filter lengths and ``ny != nz`` grids.
5. ``tools/generate_synthetic_inflow.sh`` passes shell syntax validation.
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


def _resolve_fftw_flags() -> Tuple[List[str], List[str]]:
    """Resolve FFTW3 include and library flags for gfortran."""
    for env_var in ("EBROOTFFTW", "FFTW_ROOT"):
        root = os.environ.get(env_var)
        if root and Path(root, "include", "fftw3.f").is_file():
            return (
                [f"-I{root}/include"],
                [f"-L{root}/lib", f"-Wl,-rpath,{root}/lib", "-lfftw3"],
            )

    pkg = shutil.which("pkg-config")
    if pkg:
        check = subprocess.run([pkg, "--exists", "fftw3"], check=False)
        if check.returncode == 0:
            inc = subprocess.check_output(
                [pkg, "--variable=includedir", "fftw3"], text=True
            ).strip()
            libs = subprocess.check_output(
                [pkg, "--libs", "fftw3"], text=True
            ).split()
            cflags = [f"-I{inc}"] if inc else []
            return cflags, libs

    brew = shutil.which("brew")
    if brew:
        res = subprocess.run([brew, "--prefix", "fftw"], capture_output=True, text=True, check=False)
        if res.returncode == 0:
            prefix = res.stdout.strip()
            return [f"-I{prefix}/include"], [f"-L{prefix}/lib", "-lfftw3"]

    for candidate in ("/usr/include", "/usr/local/include"):
        if Path(candidate, "fftw3.f").is_file():
            return [f"-I{candidate}"], ["-lfftw3"]

    return [], ["-lfftw3"]


def _compiler() -> str:
    fc = os.environ.get("SYNINFLOW_FC") or shutil.which("gfortran")
    if not fc:
        raise RuntimeError("gfortran not found in PATH")
    return fc


class SyntheticInflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp = tempfile.TemporaryDirectory(prefix="udales-syninflow-")
        cls._root = Path(cls._tmp.name)
        cls._fc = _compiler()
        cls._cflags, cls._libs = _resolve_fftw_flags()

        cls._exe = cls._root / "synInflow_executable"
        cmd = [
            cls._fc,
            "-O2",
            "-fopenmp",
            "-fcheck=bounds",
            *cls._cflags,
            str(SRC_FILE),
            "-o",
            str(cls._exe),
            *cls._libs,
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(
                f"Failed to compile {SRC_FILE}:\nCMD: {' '.join(cmd)}\n"
                f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def test_shell_script_syntax(self) -> None:
        res = subprocess.run(
            ["bash", "-n", str(SCRIPT_FILE)], capture_output=True, text=True, check=False
        )
        self.assertEqual(res.returncode, 0, f"bash -n failed:\n{res.stderr}")
        script_text = SCRIPT_FILE.read_text(encoding="utf-8")
        self.assertIn("-lfftw3", script_text)

    def test_end_to_end_nonsquare_grid_with_bounds_checks(self) -> None:
        """Run with ny = 12 < nz = 20, jh = kh = 2, ltempeq = lmoist = .true."""
        run_dir = self._root / "run_990"
        run_dir.mkdir()
        expnr = "990"
        itot, jtot, ktot = 8, 12, 20  # ny < nz specifically exercises massFluxCorrection & bilinear_interp
        nprocy = 2
        jh, kh = 2, 2  # iadv_mom = 5 (fluxlimiter)
        dtmax, runtime = 0.5, 2.0  # nt = 4 -> 5 steps
        xlen, ylen, zsize = 8.0, 12.0, 20.0
        dz = zsize / ktot
        nt_steps = int(round(runtime / dtmax)) + 1

        (run_dir / f"namoptions.{expnr}").write_text(
            textwrap.dedent(
                f"""\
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
                xlen = {xlen}
                ylen = {ylen}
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
                """
            ),
            encoding="utf-8",
        )

        # prof.inp: cell centres zf(1..ktot)
        prof_lines = ["# profile", "# z"] + [f"{(k + 0.5) * dz:.6f}" for k in range(ktot)]
        (run_dir / f"prof.inp.{expnr}").write_text("\n".join(prof_lines) + "\n", encoding="utf-8")

        # Reynolds stresses on cell edges z = 0..ktot (length ktot + 1)
        vel_lines = ["# z u R11 R21 R22 R31 R32 R33"]
        temp_lines = ["# z T R41 R42 R43 R44"]
        moist_lines = ["# z q R51 R52 R53 R54 R55"]
        umean = np.array([2.0 + 0.1 * k for k in range(ktot + 1)], dtype=np.float64)
        for k in range(ktot + 1):
            z = k * dz
            vel_lines.append(f"{z:.6f} {umean[k]:.6f} 0.25 0.02 0.16 -0.05 0.01 0.12")
            temp_lines.append(f"{z:.6f} 300.0 0.01 0.0 0.01 0.04")
            moist_lines.append(f"{z:.6f} 0.010 0.0 0.0 0.0 0.0 1.0e-6")
        (run_dir / "Reynolds_stress_profiles_velocity.txt").write_text(
            "\n".join(vel_lines) + "\n", encoding="utf-8"
        )
        (run_dir / "Reynolds_stress_profiles_temp.txt").write_text(
            "\n".join(temp_lines) + "\n", encoding="utf-8"
        )
        (run_dir / "Reynolds_stress_profiles_moist.txt").write_text(
            "\n".join(moist_lines) + "\n", encoding="utf-8"
        )

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "2"
        res = subprocess.run(
            [str(self._exe), expnr],
            cwd=run_dir,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            res.returncode,
            0,
            f"synInflow_executable failed ({res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}",
        )

        # Verify log file exists, has all steps, no format overflow, and completion banner
        log_text = (run_dir / "driver_generation.log").read_text(encoding="utf-8")
        self.assertNotIn("***", log_text.replace("*** Starting to write data for driver simulation ***", ""))
        self.assertIn("Driver file generation completed successfully.", log_text)
        for step in range(1, nt_steps + 1):
            self.assertIn(f"Step: {step:8d} / {nt_steps:8d}", log_text)

        # Verify text driver outputs: one line per vertical level per timestep, exact mass flux
        u_lines = (run_dir / "u_driver.txt").read_text(encoding="utf-8").splitlines()
        self.assertEqual(len(u_lines), (ktot + 1) * nt_steps)
        u_vals = np.array([[float(x) for x in line.split()] for line in u_lines], dtype=np.float64)
        self.assertEqual(u_vals.shape, ((ktot + 1) * nt_steps, jtot + 1))
        self.assertTrue(np.all(np.isfinite(u_vals)))

        # Check trapezoidal u_bulk matches input umean bulk on every timestep
        dz_arr = np.full(ktot + 1, dz, dtype=np.float64)
        ztotal = dz_arr[1:-1].sum() + 0.5 * (dz_arr[0] + dz_arr[-1])
        u_bulk_expected = (
            np.sum(umean[1:-1] * dz_arr[1:-1]) + 0.5 * (umean[0] * dz_arr[0] + umean[-1] * dz_arr[-1])
        ) / ztotal
        for s in range(nt_steps):
            slab = u_vals[s * (ktot + 1) : (s + 1) * (ktot + 1), :]  # shape (nz+1, ny+1)
            unew = (slab[:, 1:-1].sum(axis=1) + 0.5 * (slab[:, 0] + slab[:, -1])) / jtot
            u_bulk_got = (
                np.sum(unew[1:-1] * dz_arr[1:-1]) + 0.5 * (unew[0] * dz_arr[0] + unew[-1] * dz_arr[-1])
            ) / ztotal
            self.assertAlmostEqual(u_bulk_got, u_bulk_expected, places=9)

        # Verify binary driver files and ghost-cell halo replication in bilinear_interp
        y_len = jtot // nprocy
        ny_rec = y_len + 2 * jh
        nz_rec = ktot + 2 * kh
        expected_bytes = nt_steps * ny_rec * nz_rec * 8
        for prefix in ("udriver", "vdriver", "wdriver", "hdriver", "qdriver"):
            for pid in range(nprocy):
                fpath = run_dir / f"{prefix}_{pid:03d}.{expnr}"
                self.assertTrue(fpath.is_file(), f"missing {fpath.name}")
                self.assertEqual(fpath.stat().st_size, expected_bytes)
                arr = np.fromfile(fpath, dtype="<f8").reshape((nt_steps, nz_rec, ny_rec))
                self.assertTrue(np.all(np.isfinite(arr)))
                if pid == 0:
                    # Left ghost columns j = jb-1..jb-jh must equal column jb (index jh)
                    for g in range(jh):
                        np.testing.assert_array_equal(arr[:, :, g], arr[:, :, jh])
                if pid == nprocy - 1:
                    # Right ghost columns must equal last interior column
                    for g in range(jh):
                        np.testing.assert_array_equal(arr[:, :, -(g + 1)], arr[:, :, -(jh + 1)])

    def test_fft_correlation_matches_direct_reference(self) -> None:
        """Verify r2c/c2r FFT calc_psi matches direct 2D correlation to < 1e-13."""
        test_src = self._root / "test_calc_psi_equiv.f90"
        test_exe = self._root / "test_calc_psi_equiv"
        test_src.write_text(
            textwrap.dedent(
                """\
                PROGRAM test_calc_psi_equiv
                    USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_INTPTR_T
                    IMPLICIT NONE
                    INCLUDE 'fftw3.f'
                    INTEGER, PARAMETER :: dp = KIND(1.0d0)

                    CALL check_case(17, 29)
                    CALL check_case(36, 13)
                    CALL check_case(64, 64)
                    WRITE(*,'(A)') 'ALL_OK'

                CONTAINS

                    SUBROUTINE check_case(ny, nz)
                        INTEGER, INTENT(IN) :: ny, nz
                        INTEGER, DIMENSION(0:nz) :: NLY2, NLZ2
                        REAL(KIND=dp), ALLOCATABLE :: by(:,:), bz(:,:), randn(:,:)
                        REAL(KIND=dp), ALLOCATABLE :: psi_ref(:,:), psi_fft(:,:)
                        REAL(KIND=dp), ALLOCATABLE :: data_buf(:), kernel_buf(:)
                        COMPLEX(KIND=dp), ALLOCATABLE :: data_hat(:), kernel_hat(:)
                        INTEGER(KIND=C_INTPTR_T) :: plan_r2c, plan_c2r
                        REAL(KIND=dp) :: fft_norm, w_k, max_err
                        INTEGER :: max_fl, nry, nrz, req_len, nfft, nfft_half
                        INTEGER :: iy, iy_max, iz, j, k

                        DO iz = 0, nz
                            NLY2(iz) = 4 + MOD(iz * 3, 13)
                            NLZ2(iz) = 4 + MOD(iz * 5, 11)
                        END DO

                        ALLOCATE(by(0:MAXVAL(NLY2), 0:nz), bz(0:MAXVAL(NLZ2), 0:nz))
                        by = 0.0_dp
                        bz = 0.0_dp
                        DO iz = 0, nz
                            DO j = 0, NLY2(iz)
                                by(j, iz) = EXP(-0.2_dp * REAL(j, dp)) * (1.0_dp + 0.05_dp * REAL(MOD(iz, 5), dp))
                            END DO
                            DO k = 0, NLZ2(iz)
                                bz(k, iz) = EXP(-0.15_dp * REAL(k, dp)) * (1.0_dp + 0.03_dp * REAL(MOD(iz, 7), dp))
                            END DO
                        END DO

                        max_fl = MAX(MAXVAL(NLY2), MAXVAL(NLZ2))
                        nry = ny + 2 * max_fl
                        nrz = nz + 2 * max_fl
                        ALLOCATE(randn(0:nry, 0:nrz), psi_ref(0:ny, 0:nz), psi_fft(0:ny, 0:nz))
                        DO k = 0, nrz
                            DO j = 0, nry
                                randn(j, k) = SIN(0.37_dp * REAL(j + 1, dp) + 0.71_dp * REAL(k + 1, dp))
                            END DO
                        END DO

                        ! Direct reference
                        psi_ref = 0.0_dp
                        DO iz = 0, nz
                            DO iy = 0, ny
                                DO k = 0, NLZ2(iz)
                                    DO j = 0, NLY2(iz)
                                        psi_ref(iy, iz) = psi_ref(iy, iz) + by(j, iz) * bz(k, iz) * randn(iy + j, iz + k)
                                    END DO
                                END DO
                            END DO
                        END DO

                        ! FFT implementation matching calc_psi
                        req_len = ny + MAXVAL(NLY2) + 1
                        nfft = 1
                        DO WHILE (nfft < req_len)
                            nfft = 2 * nfft
                        END DO
                        nfft_half = nfft / 2

                        ALLOCATE(data_buf(0:nfft-1), data_hat(0:nfft_half))
                        CALL dfftw_plan_dft_r2c_1d(plan_r2c, nfft, data_buf, data_hat, &
                                                   IOR(FFTW_ESTIMATE, FFTW_UNALIGNED))
                        CALL dfftw_plan_dft_c2r_1d(plan_c2r, nfft, data_hat, data_buf, &
                                                   IOR(FFTW_ESTIMATE, FFTW_UNALIGNED))
                        DEALLOCATE(data_buf, data_hat)

                        fft_norm = 1.0_dp / REAL(nfft, dp)

                        !$OMP PARALLEL DEFAULT(SHARED) &
                        !$OMP PRIVATE(iz, iy, iy_max, j, k, w_k, data_buf, kernel_buf, data_hat, kernel_hat)
                        ALLOCATE(data_buf(0:nfft-1), kernel_buf(0:nfft-1))
                        ALLOCATE(data_hat(0:nfft_half), kernel_hat(0:nfft_half))
                        !$OMP DO SCHEDULE(DYNAMIC)
                        DO iz = 0, nz
                            iy_max = ny + NLY2(iz)
                            data_buf = 0.0_dp
                            DO k = 0, NLZ2(iz)
                                w_k = bz(k, iz)
                                DO iy = 0, iy_max
                                    data_buf(iy) = data_buf(iy) + w_k * randn(iy, iz + k)
                                END DO
                            END DO
                            kernel_buf = 0.0_dp
                            DO j = 0, NLY2(iz)
                                kernel_buf(j) = by(j, iz)
                            END DO
                            CALL dfftw_execute_dft_r2c(plan_r2c, data_buf, data_hat)
                            CALL dfftw_execute_dft_r2c(plan_r2c, kernel_buf, kernel_hat)
                            data_hat = data_hat * CONJG(kernel_hat)
                            CALL dfftw_execute_dft_c2r(plan_c2r, data_hat, data_buf)
                            DO iy = 0, ny
                                psi_fft(iy, iz) = data_buf(iy) * fft_norm
                            END DO
                        END DO
                        !$OMP END DO
                        DEALLOCATE(data_buf, kernel_buf, data_hat, kernel_hat)
                        !$OMP END PARALLEL

                        CALL dfftw_destroy_plan(plan_r2c)
                        CALL dfftw_destroy_plan(plan_c2r)

                        max_err = MAXVAL(ABS(psi_fft - psi_ref))
                        IF (max_err > 1.0e-13_dp) THEN
                            WRITE(0, '(A,I0,A,I0,A,ES12.4)') 'FAIL ny=', ny, ' nz=', nz, ' max_err=', max_err
                            STOP 1
                        END IF
                    END SUBROUTINE check_case
                END PROGRAM test_calc_psi_equiv
                """
            ),
            encoding="utf-8",
        )
        cmd = [
            self._fc,
            "-O2",
            "-fopenmp",
            "-fcheck=bounds",
            *self._cflags,
            str(test_src),
            "-o",
            str(test_exe),
            *self._libs,
        ]
        comp = subprocess.run(cmd, capture_output=True, text=True, check=False)
        self.assertEqual(comp.returncode, 0, f"compile failed:\n{comp.stderr}")

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "4"
        run = subprocess.run([str(test_exe)], env=env, capture_output=True, text=True, check=False)
        self.assertEqual(run.returncode, 0, f"equivalence failed:\n{run.stdout}\n{run.stderr}")
        self.assertIn("ALL_OK", run.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)
