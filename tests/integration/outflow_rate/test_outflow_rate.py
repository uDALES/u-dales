"""Prescribed outflow rate in x and in y: luoutflowr and lvoutflowr (issue #404, item 1).

With luoutflowr (lvoutflowr) and periodic boundaries, modforces:masscorr adds a
uniform tendency every substep so that the mean velocity through the east (north)
boundary plane equals uflowrate (vflowrate). The y branch summed the north plane
with the y-sum operator and the slice vp(ib:je, je, kb:ke): it wrote
(ie-ib+1)*(ke-kb+1) values into work arrays of ke-kb+1 and did not give the plane
flux. The x branch was correct.

This test runs a small periodic case (tests/cases/300, no start-up noise) twice,
once with luoutflowr and once with lvoutflowr, each starting from a uniform
velocity of 0.2 in both directions and asking for 0.5. It reads the velocities from
the restart file and checks that the height-weighted mean through the outlet plane
equals the requested rate, in both runs, and that the other velocity component is
not changed by the correction.

Environment:
  UDALES_BUILD            path to the u-dales executable (default build/release/u-dales)
  UDALES_RUNTIME_MODULES  optional space-separated modules to load before the run
  MPIEXEC                 MPI launcher
"""
from __future__ import annotations

import os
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
RUNTIME_MODULES = os.environ.get("UDALES_RUNTIME_MODULES", "")

ITOT, JTOT, KTOT = 16, 16, 32
DT = 0.05
RUNTIME = 0.6        # 12 steps
TRESTART = 0.5       # one restart set, written at the first step with timee >= 0.5
START = 0.2          # initial u and v
RATE = 0.5           # requested outlet mean velocity
TOL = 1e-12          # the correction is one uniform shift per substep: round-off only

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


def _write_prof(run_dir: Path) -> np.ndarray:
    """Rewrite prof.inp with u = v = START; return the level thicknesses dzf."""
    prof = run_dir / f"prof.inp.{CASE_ID}"
    lines = prof.read_text(encoding="utf-8").splitlines()
    header, body = lines[:2], [l for l in lines[2:] if l.strip()]
    out, zf = [], []
    for line in body:
        z = line.split()[0]
        zf.append(float(z))
        out.append(f"  {z}  288.000000  0.000000  {START:.6f}  {START:.6f}  0.100000")
    prof.write_text("\n".join(header + out) + "\n", encoding="utf-8")
    # as modglobal: zh(kb) = 0, zh(k+1) = zh(k) + 2 (zf(k) - zh(k)), dzf(k) = zh(k+1) - zh(k)
    zh = [0.0]
    for z in zf:
        zh.append(zh[-1] + 2.0 * (z - zh[-1]))
    return np.diff(np.array(zh))


def _write_namoptions(run_dir: Path, direction: str) -> None:
    flow = (
        f"luoutflowr   = .true.\nuflowrate    = {RATE:g}"
        if direction == "x"
        else f"lvoutflowr   = .true.\nvflowrate    = {RATE:g}"
    )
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
randu        = 0.
/

&OUTPUT
lfielddump   = .false.
ltdump       = .false.
lxytdump     = .false.
/

&DOMAIN
itot         = {ITOT}
jtot         = {JTOT}
ktot         = {KTOT}
xlen         = 16.
ylen         = 16.
/

&PHYSICS
ltempeq      = .true.
lmoist       = .false.
{flow}
/

&NAMSUBGRID
lvreman      = .true.
/

&WALLS
nfcts        = 0
/

&INPS
zsize        = 32.
u0           = {START:g}
dpdx         = 0.
/

&BC
thls         = 288.
/
"""
    (run_dir / f"namoptions.{CASE_ID}").write_text(text, encoding="utf-8")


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


def _run(root: Path, direction: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Run with the outflow rate prescribed in `direction`; return u0, v0 (k, j, i, with
    ghost cells) from the restart file and dzf."""
    run_dir = root / direction / str(CASE_ID)
    shutil.copytree(CASE_DIR, run_dir)
    dzf = _write_prof(run_dir)
    _write_namoptions(run_dir, direction)
    mpi_env.preflight(1)
    mpiexec, extra_args = mpi_env.mpi_exec_and_args()
    command = (
        f"{_shell_prefix()}cd '{run_dir}' && "
        f"'{mpiexec}' {extra_args} -n 1 '{UDALES_BUILD}' namoptions.{CASE_ID}"
    )
    result = subprocess.run(["bash", "-c", command], cwd=REPO_ROOT, check=False, capture_output=True, text=True)
    if result.returncode != 0:
        raise AssertionError(
            f"u-dales failed with the outflow rate prescribed in {direction} (rc={result.returncode})"
            f"\n--- stdout ---\n{result.stdout[-4000:]}\n--- stderr ---\n{result.stderr[-4000:]}"
        )
    initd = sorted(run_dir.glob(f"initd*_000_000.{CASE_ID}"))
    if not initd:
        raise AssertionError(f"no restart file written in {run_dir}\n{result.stdout[-2000:]}")
    # modsave writes, in order: mindist, wall, u0, v0, ...; ih = jh = kh = 1
    recs = _records(initd[-1])
    shape = (KTOT + 1, JTOT + 2, ITOT + 2)
    u0 = np.frombuffer(recs[2], dtype="<f8").reshape(shape)
    v0 = np.frombuffer(recs[3], dtype="<f8").reshape(shape)
    return u0, v0, dzf


def _plane_mean(plane: np.ndarray, dzf: np.ndarray) -> float:
    """Height-weighted mean of a (k, horizontal) plane."""
    return float((plane.mean(axis=1) * dzf).sum() / dzf.sum())


class OutflowRateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise unittest.SkipTest(f"u-dales executable not found at {UDALES_BUILD}")
        cls.tmp = tempfile.TemporaryDirectory(prefix="udales_outflow_rate_")
        root = Path(cls.tmp.name)
        cls.x = _run(root, "x")
        cls.y = _run(root, "y")

    @classmethod
    def tearDownClass(cls) -> None:
        cls.tmp.cleanup()

    def test_x_outflow_rate(self) -> None:
        u0, v0, dzf = self.x
        east = _plane_mean(u0[:KTOT, 1 : JTOT + 1, ITOT], dzf)          # i = ie
        other = _plane_mean(v0[:KTOT, JTOT, 1 : ITOT + 1], dzf)         # j = je
        print(f"luoutflowr: mean u through the east plane {east:.15f}, mean v through the north plane {other:.15f}", flush=True)
        self.assertLess(abs(east - RATE), TOL)
        self.assertLess(abs(other - START), 1e-6)

    def test_y_outflow_rate(self) -> None:
        u0, v0, dzf = self.y
        north = _plane_mean(v0[:KTOT, JTOT, 1 : ITOT + 1], dzf)         # j = je
        other = _plane_mean(u0[:KTOT, 1 : JTOT + 1, ITOT], dzf)         # i = ie
        print(f"lvoutflowr: mean v through the north plane {north:.15f}, mean u through the east plane {other:.15f}", flush=True)
        self.assertLess(abs(north - RATE), TOL)
        self.assertLess(abs(other - START), 1e-6)


if __name__ == "__main__":
    unittest.main()
