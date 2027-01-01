"""Planning of the Poisson solver's FFTW transforms: lfftwmeasure (issue #399).

The Poisson solver (ipoiss = 0) plans its FFTW transforms with FFTW_MEASURE, which
times several algorithms at start-up and keeps the fastest. The pick can differ
between two runs of the same case, and a different algorithm gives different
round-off, so the runs are not identical to the bit. With lfftwmeasure = .false.
the solver plans with FFTW_ESTIMATE, which picks by fixed heuristics.

This test runs a small periodic case (tests/cases/300, random start-up noise so the
pressure solve is not trivial) for a few time steps and checks that
  * two runs with lfftwmeasure = .false. write byte-identical restart files, and
    the solver reports the FFTW_ESTIMATE planning in its log;
  * a run with lfftwmeasure = .true. (the default) gives the same fields to
    round-off: the switch changes the planning only.

Environment:
  UDALES_BUILD            path to the u-dales executable (default build/release/u-dales)
  UDALES_RUNTIME_MODULES  optional space-separated modules to load before the run
  MPIEXEC                 MPI launcher
"""
from __future__ import annotations

import os
import shutil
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
RUNTIME_MODULES = os.environ.get("UDALES_RUNTIME_MODULES", "")

DT = 0.05
RUNTIME = 0.6        # 12 steps
TRESTART = 0.5       # one restart set, written at the first step with timee >= 0.5
RTOL = 1e-9          # FFTW_MEASURE against FFTW_ESTIMATE: round-off of 12 pressure solves
LOG_LINE = "FFTW transforms planned with FFTW_ESTIMATE"

sys.path.insert(0, str(REPO_ROOT / "tests" / "integration"))
import mpi_env  # noqa: E402


def _shell_prefix() -> str:
    if not RUNTIME_MODULES.strip():
        return "export HDF5_USE_FILE_LOCKING=FALSE && "
    prefix = ""
    if Path("/etc/profile.d/modules.sh").is_file():
        prefix = "source /etc/profile.d/modules.sh >/dev/null 2>&1 || true; "
    return (
        f"{prefix}"
        f"if command -v module >/dev/null 2>&1; then module load {RUNTIME_MODULES}; fi && "
        f"export HDF5_USE_FILE_LOCKING=FALSE && "
    )


def _write_namoptions(run_dir: Path, lfftwmeasure: bool) -> None:
    text = f"""&RUN
iexpnr       = {CASE_ID}
runtime      = {RUNTIME:g}
trestart     = {TRESTART:g}
dtmax        = {DT:g}
ladaptive    = .false.
libm         = .false.
lles         = .true.
nprocx       = 1
nprocy       = 1
/

&OUTPUT
lfielddump   = .false.
ltdump       = .false.
lxytdump     = .false.
/

&DOMAIN
itot         = 16
jtot         = 16
ktot         = 32
xlen         = 16.
ylen         = 16.
/

&PHYSICS
ltempeq      = .true.
lmoist       = .false.
/

&DYNAMICS
ipoiss       = 0
lfftwmeasure = {'.true.' if lfftwmeasure else '.false.'}
/

&NAMSUBGRID
lvreman      = .true.
/

&WALLS
nfcts        = 0
/

&INPS
zsize        = 32.
u0           = 1.
dpdx         = 0.
/

&BC
thls         = 288.
/
"""
    (run_dir / f"namoptions.{CASE_ID}").write_text(text, encoding="utf-8")


def _run(root: Path, name: str, lfftwmeasure: bool) -> tuple[Path, str]:
    """Run the case in root/name; return the restart file and the solver log."""
    run_dir = root / name / str(CASE_ID)
    shutil.copytree(CASE_DIR, run_dir)
    _write_namoptions(run_dir, lfftwmeasure)
    mpi_env.preflight(1)
    mpiexec, extra_args = mpi_env.mpi_exec_and_args()
    command = (
        f"{_shell_prefix()}cd '{run_dir}' && "
        f"'{mpiexec}' {extra_args} -n 1 '{UDALES_BUILD}' namoptions.{CASE_ID}"
    )
    result = subprocess.run(["bash", "-c", command], cwd=REPO_ROOT, check=False, capture_output=True, text=True)
    if result.returncode != 0:
        raise AssertionError(
            f"u-dales failed in run '{name}' (rc={result.returncode})\n--- stdout ---\n{result.stdout[-4000:]}"
            f"\n--- stderr ---\n{result.stderr[-4000:]}"
        )
    initd = sorted(run_dir.glob(f"initd*_000_000.{CASE_ID}"))
    if not initd:
        raise AssertionError(f"no restart file written in {run_dir}\n{result.stdout[-2000:]}")
    return initd[-1], result.stdout


class FftwPlanningTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise unittest.SkipTest(f"u-dales executable not found at {UDALES_BUILD}")
        cls.tmp = tempfile.TemporaryDirectory(prefix="udales_fftw_planning_")
        root = Path(cls.tmp.name)
        cls.estimate_a, cls.log_a = _run(root, "estimate_a", lfftwmeasure=False)
        cls.estimate_b, cls.log_b = _run(root, "estimate_b", lfftwmeasure=False)
        cls.measure, cls.log_m = _run(root, "measure", lfftwmeasure=True)

    @classmethod
    def tearDownClass(cls) -> None:
        cls.tmp.cleanup()

    def test_estimate_planning_is_reported(self) -> None:
        self.assertIn(LOG_LINE, self.log_a)
        self.assertIn(LOG_LINE, self.log_b)
        self.assertNotIn(LOG_LINE, self.log_m)

    def test_two_estimate_runs_are_identical(self) -> None:
        self.assertEqual(self.estimate_a.name, self.estimate_b.name)
        a, b = self.estimate_a.read_bytes(), self.estimate_b.read_bytes()
        self.assertGreater(len(a), 0)
        same = a == b
        print(f"restart file {self.estimate_a.name}: {len(a)} bytes, identical = {same}", flush=True)
        self.assertTrue(same, msg="two runs with lfftwmeasure = .false. wrote different restart files")

    def test_measure_run_agrees_to_roundoff(self) -> None:
        a = np.frombuffer(self.estimate_a.read_bytes(), dtype="<u1")
        m = np.frombuffer(self.measure.read_bytes(), dtype="<u1")
        self.assertEqual(a.size, m.size)
        # The restart file is a sequence of Fortran records of 8-byte reals; the 4-byte
        # record markers are equal in both files, so compare the whole file as bytes
        # first and as reals record by record only when it differs.
        if np.array_equal(a, m):
            print("FFTW_MEASURE run: restart file identical to the FFTW_ESTIMATE run", flush=True)
            return
        worst = 0.0
        off = 0
        raw_a, raw_m = a.tobytes(), m.tobytes()
        while off < len(raw_a):
            n = int(np.frombuffer(raw_a[off : off + 4], dtype="<i4")[0])
            off += 4
            if n % 8 == 0 and n >= 8:
                fa = np.frombuffer(raw_a[off : off + n], dtype="<f8")
                fm = np.frombuffer(raw_m[off : off + n], dtype="<f8")
                scale = max(np.abs(fa).max(), 1e-30)
                worst = max(worst, float(np.abs(fa - fm).max() / scale))
            else:
                self.assertEqual(raw_a[off : off + n], raw_m[off : off + n])
            off += n + 4
        print(f"FFTW_MEASURE run: largest relative field difference {worst:.3e}", flush=True)
        self.assertLess(worst, RTOL, msg="lfftwmeasure changed the solution beyond round-off")


if __name__ == "__main__":
    unittest.main()
