#!/usr/bin/env python3
"""Warm-start convective outflow velocity regression test.

Verifies two bugs in convective scalar outflow (BCxs = 2) with luvolflowr = .true.:

1. Warm-started periodic-momentum + open-scalar runs (luvolflowr = .true.,
   linoutflow = .false., BCxs = 2): before the fix, modstartup left ubulk = 0
   on warm start, causing uouttot = 0 so scalar piled up at the east boundary.
2. Profile-inflow runs with luvolflowr = .true. (BCxm = 3 => linoutflow = .true.,
   uflowrate = 1.0 != u_inflow = 4.0): modforces does not apply the volume-flow
   correction when linoutflow is true, so uouttot must follow ubulk (= 4.0)
   rather than the unused namelist value uflowrate (= 1.0).

Environment:
  UDALES_BUILD            path to the u-dales executable
                          (default build/release/u-dales)
  UDALES_RUNTIME_MODULES  module stack loaded before the run
  MPIEXEC                 MPI launcher
"""

from __future__ import annotations

import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
CASE_ID = 300
CASE_DIR = REPO_ROOT / "tests" / "cases" / str(CASE_ID)

UDALES_BUILD = Path(os.environ.get("UDALES_BUILD", REPO_ROOT / "build" / "release" / "u-dales"))
RUNTIME_MODULES = os.environ.get(
    "UDALES_RUNTIME_MODULES",
    "intel/2021a netCDF/4.8.0-iimpi-2021a netCDF-Fortran/4.5.3-iimpi-2021a "
    "FFTW/3.3.9-intel-2021a",
)

sys.path.insert(0, str(REPO_ROOT / "tests" / "integration"))
import mpi_env  # noqa: E402


def _shell_prefix() -> str:
    prefix = ""
    if Path("/etc/profile.d/modules.sh").is_file():
        prefix = "source /etc/profile.d/modules.sh >/dev/null 2>&1 || true; "
    mod_cmd = ""
    if RUNTIME_MODULES.strip():
        mod_cmd = f"if command -v module >/dev/null 2>&1; then module load {RUNTIME_MODULES}; fi && "
    return f"{prefix}{mod_cmd}export HDF5_USE_FILE_LOCKING=FALSE && "


def _run(run_dir: Path) -> subprocess.CompletedProcess:
    mpi_env.preflight(1)
    mpiexec, extra_args = mpi_env.mpi_exec_and_args()
    command = (
        f"{_shell_prefix()}cd '{run_dir}' && "
        f"'{mpiexec}' {extra_args} -n 1 '{UDALES_BUILD}' namoptions.{CASE_ID}"
    )
    return subprocess.run(
        ["bash", "-c", command], cwd=REPO_ROOT, check=False, capture_output=True, text=True
    )


def _records(path: Path) -> list[bytes]:
    data = path.read_bytes()
    out: list[bytes] = []
    off = 0
    while off < len(data):
        (n,) = struct.unpack("<i", data[off : off + 4])
        off += 4
        out.append(data[off : off + n])
        off += n + 4
    return out


def _write_scalar_inp(run_dir: Path, sv_val: float, ktot: int = 32) -> None:
    lines = [
        "Initial scalar profile",
        "height   sv(1)",
    ]
    for k in range(ktot):
        z = 0.5 + k
        lines.append(f"{z:8.3f}  {sv_val:.6f}")
    (run_dir / f"scalar.inp.{CASE_ID}").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_prof_u(run_dir: Path, u_val: float) -> None:
    prof = run_dir / f"prof.inp.{CASE_ID}"
    lines = prof.read_text(encoding="utf-8").splitlines()
    body = []
    for line in lines[2:]:
        if line.strip():
            cols = line.split()
            cols[3] = f"{u_val:.6f}"
            cols[4] = "0.000000"
            body.append("  ".join(cols))
    prof.write_text("\n".join(lines[:2] + body) + "\n", encoding="utf-8")


def _write_scalar_source_p(run_dir: Path, x_s: float, y_s: float, z_s: float, ss: float, sig: float) -> None:
    lines = [
        "# Point scalar source",
        "# xS  yS  zS  SS  sigS",
        f"{x_s:8.3f} {y_s:8.3f} {z_s:8.3f} {ss:8.3f} {sig:8.3f}",
    ]
    (run_dir / f"scalarsourcep.inp.1.{CASE_ID}").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_namoptions(
    run_dir: Path,
    *,
    runtime: float,
    trestart: float,
    dtmax: float,
    u_init: float,
    uflowrate: float,
    bcxm: int,
    lwarmstart: bool,
    startfile: str = "",
    lscasrc: bool = False,
) -> None:
    warm_lines = ""
    scal_extra = ""
    if lwarmstart:
        warm_lines = (
            f"lwarmstart   = .true.\n"
            f"startfile    = '{startfile}'\n"
        )
        scal_extra += "lreadscal    = .true.\n"
    if lscasrc:
        scal_extra += "lscasrc      = .true.\nnscasrc      = 1\n"
    bctopm = 3 if bcxm == 2 else 1
    text = f"""&RUN
iexpnr       = {CASE_ID}
runtime      = {runtime:g}
trestart     = {trestart:g}
dtmax        = {dtmax:g}
ladaptive    = .false.
libm         = .false.
lles         = .true.
nprocx       = 1
nprocy       = 1
{warm_lines}/

&OUTPUT
lfielddump   = .false.
ltdump       = .false.
lxytdump     = .false.
tstatstart   = 0.
tstatsdump   = 100.
tsample      = 1.
/

&DOMAIN
itot         = 16
jtot         = 16
ktot         = 32
xlen         = 16.
ylen         = 16.
/

&PHYSICS
ltempeq      = .false.
lmoist       = .false.
luvolflowr   = .true.
uflowrate    = {uflowrate:g}
/

&DYNAMICS
ipoiss       = 0
iadv_sv      = 2
/

&BC
BCxm         = {bcxm}
BCxs         = 2
BCtopm       = {bctopm}
BCtops       = 1
/

&SCALARS
nsv          = 1
{scal_extra}/

&NAMSUBGRID
lvreman      = .true.
/

&WALLS
nfcts        = 0
/

&INPS
zsize        = 32.
u0           = {u_init:g}
dpdx         = 0.
/
"""
    (run_dir / f"namoptions.{CASE_ID}").write_text(text, encoding="utf-8")


def _read_scalar_interior(inits_path: Path, itot: int = 16, jtot: int = 16, ktot: int = 32) -> np.ndarray:
    """Read sv0 interior [k, j, i] from sequential-unformatted scalar restart file."""
    recs = _records(inits_path)
    # modsave writes sv0 in record 0 (shape (ktot+1, jtot+2, itot+2) for ih=jh=kh=1), then timee in record 1
    sv0 = np.frombuffer(recs[0], dtype="<f8").reshape((ktot + 1, jtot + 2, itot + 2))
    return sv0[:-1, 1:-1, 1:-1]


class WarmstartOutflow(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise unittest.SkipTest(f"u-dales executable not found: {UDALES_BUILD}")

    def _run_two_stage(self, *, bcxm: int, u_init: float, uflowrate: float, warm_runtime: float) -> np.ndarray:
        with tempfile.TemporaryDirectory(prefix="udales_warmstart_outflow_") as td:
            run_dir = Path(td)
            shutil.copytree(CASE_DIR, run_dir, dirs_exist_ok=True)
            _write_prof_u(run_dir, u_init)
            # Stage 1 (cold start): fill domain with uniform scalar = 1.0 and write restart
            _write_scalar_inp(run_dir, 1.0)
            _write_namoptions(
                run_dir,
                runtime=0.2,
                trestart=0.2,
                dtmax=0.05,
                u_init=u_init,
                uflowrate=uflowrate,
                bcxm=bcxm,
                lwarmstart=False,
            )
            res1 = _run(run_dir)
            self.assertEqual(res1.returncode, 0, msg=f"cold start failed:\n{res1.stdout}\n{res1.stderr}")

            initd_files = sorted(run_dir.glob(f"initd*.{CASE_ID}"))
            self.assertEqual(len(initd_files), 1, msg=f"expected 1 initd restart, found {initd_files}")
            startfile = initd_files[0].name

            # Stage 2 (warm start): switch upstream inlet scalar to 0.0 and advect
            # ~half a domain pass so the initial sv=1.0 exits across the east boundary (ie).
            _write_scalar_inp(run_dir, 0.0)
            _write_namoptions(
                run_dir,
                runtime=warm_runtime,
                trestart=warm_runtime,
                dtmax=0.05,
                u_init=u_init,
                uflowrate=uflowrate,
                bcxm=bcxm,
                lwarmstart=True,
                startfile=startfile,
            )
            res2 = _run(run_dir)
            self.assertEqual(res2.returncode, 0, msg=f"warm start failed:\n{res2.stdout}\n{res2.stderr}")

            inits_files = sorted(run_dir.glob(f"inits*.{CASE_ID}"))
            self.assertGreaterEqual(len(inits_files), 2, msg=f"expected warm-start inits, found {inits_files}")
            return _read_scalar_interior(inits_files[-1])

    def test_periodic_momentum_warmstart_outflow_advects_cleanly(self) -> None:
        """Warm-started luvolflowr + BCxs=2 must not stall with uouttot=0."""
        # u = 2.0 m/s across 16 m domain for 4.0 s (~8 m = 0.5 domain pass).
        # With uouttot=2.0, sv leaves smoothly: mean drops to ~0.5, east boundary stays <= 1.15.
        # With the pre-fix uouttot=0 bug, sv stalls and piles up strongly at ie.
        sv = self._run_two_stage(bcxm=1, u_init=2.0, uflowrate=2.0, warm_runtime=4.0)
        east_mean = float(sv[:, :, -1].mean())
        domain_mean = float(sv.mean())
        print(f"[BCxm=1 warmstart] mean(sv)={domain_mean:.3f}  east_mean={east_mean:.3f}")
        self.assertLess(domain_mean, 0.65, msg=f"scalar did not exit cleanly (mean={domain_mean:.3f})")
        self.assertLess(east_mean, 1.15, msg=f"scalar piled up at east outflow (east_mean={east_mean:.3f})")

    def test_profile_inflow_warmstart_uses_ubulk_not_unused_uflowrate(self) -> None:
        """Profile inflow (BCxm=2, linoutflow=.true.) must not switch uouttot to unused uflowrate."""
        # Note: on warm start with linoutflow=.true., modstartup sets svprof from the
        # restart inlet plane sv0(ib). We therefore seed a localized Gaussian puff at
        # x = 10.5 m (keeping the inlet plane at sv = 0) during cold start, then turn the
        # source off on warm start and advect 8 m at u = 4.0 m/s (with unused uflowrate = 1.0).
        # With uouttot = ubulk = 4.0 m/s, the puff exits cleanly out the east boundary;
        # with uouttot = uflowrate = 1.0 m/s, 4x incoming vs 1x outgoing flux piles up at ie.
        with tempfile.TemporaryDirectory(prefix="udales_warmstart_profile_") as td:
            run_dir = Path(td)
            shutil.copytree(CASE_DIR, run_dir, dirs_exist_ok=True)
            _write_prof_u(run_dir, 4.0)
            _write_scalar_inp(run_dir, 0.0)
            _write_scalar_source_p(run_dir, x_s=10.5, y_s=8.0, z_s=16.0, ss=50.0, sig=1.5)
            _write_namoptions(
                run_dir,
                runtime=0.2,
                trestart=0.2,
                dtmax=0.05,
                u_init=4.0,
                uflowrate=1.0,
                bcxm=2,
                lwarmstart=False,
                lscasrc=True,
            )
            res1 = _run(run_dir)
            self.assertEqual(res1.returncode, 0, msg=f"cold start failed:\n{res1.stdout}\n{res1.stderr}")

            initd_files = sorted(run_dir.glob(f"initd*.{CASE_ID}"))
            inits_files = sorted(run_dir.glob(f"inits*.{CASE_ID}"))
            self.assertEqual(len(initd_files), 1)
            self.assertEqual(len(inits_files), 1)
            sv_before = _read_scalar_interior(inits_files[0])
            mass_before = float(sv_before.sum())
            self.assertGreater(mass_before, 0.1, msg="seeded puff missing in Stage 1 restart")

            _write_namoptions(
                run_dir,
                runtime=3.2,
                trestart=3.0,
                dtmax=0.05,
                u_init=4.0,
                uflowrate=1.0,
                bcxm=2,
                lwarmstart=True,
                startfile=initd_files[0].name,
                lscasrc=False,
            )
            res2 = _run(run_dir)
            self.assertEqual(res2.returncode, 0, msg=f"warm start failed:\n{res2.stdout}\n{res2.stderr}")

            inits_files = sorted(run_dir.glob(f"inits*.{CASE_ID}"))
            self.assertGreaterEqual(len(inits_files), 2)
            sv_after = _read_scalar_interior(inits_files[-1])
            mass_after = float(sv_after.sum())
            east_max = float(sv_after[:, :, -1].max())
            peak_before = float(sv_before.max())
            print(
                f"[BCxm=2 warmstart] mass_ratio={mass_after / mass_before:.3f}  "
                f"east_max/peak_before={east_max / peak_before:.3f}"
            )
            self.assertLess(
                abs(mass_after),
                0.15 * mass_before,
                msg=f"puff failed to exit cleanly (mass_after={mass_after:.3f}, mass_before={mass_before:.3f})",
            )
            self.assertLess(
                east_max,
                0.50 * peak_before,
                msg=f"puff piled up at east outflow (east_max={east_max:.3f}, peak_before={peak_before:.3f})",
            )


if __name__ == "__main__":
    unittest.main()
