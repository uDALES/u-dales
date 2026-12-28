"""South (y) profile inlet: the ghost row follows the inlet profiles.

With BCym = 2 (and BCyT = 2, BCyq = 2) the inlet routines of modboundary set the
south ghost cells so that the inlet face value equals the prescribed profile,
    (phi(jb-1) + phi(jb)) / 2 = phi_prof,
for the velocities, temperature, moisture, scalars and, with the one-equation SGS
model, the subgrid TKE e12. This test runs a small inflow/outflow case in y with
loneeqn = .true. (ldelta = .true.: the stability-dependent length scale divides by
the stratification and is a separate defect, see tests/integration/tke_top_bc),
ltempeq = .true. and lmoist = .true. for a few time steps, writes
a restart set, and checks that relation in the restart file for e120, thl0 and qt0
over the whole inlet row (ib-1 .. ie+1) and all levels kb .. ke. The restart file
holds the fields with their ghost cells, exactly as left by the last boundary call
of the step, so the relation must hold to round-off.

Before the fix (#455) the TKE ghost was mirrored about its own previous value,
    e120(i, jb-1, k) = 2*e12prof(k) - e120(i, jb-1, k),
so it alternated about the profile instead of enforcing it, and the moisture ghost
loop ran over jb-1 .. ie+1 instead of ib-1 .. ie+1 (identical only while ib = jb).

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
RTOL = 1e-12         # ghost = 2*prof - interior is one subtraction: round-off only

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


def _run(run_dir: Path) -> subprocess.CompletedProcess:
    mpi_env.preflight(1)
    mpiexec, extra_args = mpi_env.mpi_exec_and_args()
    command = (
        f"{_shell_prefix()}cd '{run_dir}' && "
        f"'{mpiexec}' {extra_args} -n 1 '{UDALES_BUILD}' namoptions.{CASE_ID}"
    )
    return subprocess.run(["bash", "-c", command], cwd=REPO_ROOT, check=False, capture_output=True, text=True)


def _write_prof(run_dir: Path) -> dict[str, np.ndarray]:
    """Rewrite prof.inp with v = 1 (inflow through the south face), u = 0 and
    height-dependent thl, qt and e12 so a wrong ghost is detectable at every level."""
    prof = run_dir / f"prof.inp.{CASE_ID}"
    lines = prof.read_text(encoding="utf-8").splitlines()
    header, body = lines[:2], [l for l in lines[2:] if l.strip()]
    thl = 288.0 + 0.05 * np.arange(len(body))
    qt = 1.0e-3 + 2.0e-5 * np.arange(len(body))
    e12 = 0.10 + 0.02 * np.arange(len(body))
    out = []
    for k, line in enumerate(body):
        z = line.split()[0]
        out.append(f"  {z}  {thl[k]:.6f}  {qt[k]:.8f}  0.000000  1.000000  {e12[k]:.6f}")
    prof.write_text("\n".join(header + out) + "\n", encoding="utf-8")
    return {"thl0": thl, "qt0": qt, "e120": e12}


def _write_namoptions(run_dir: Path) -> None:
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
itot         = {ITOT}
jtot         = {JTOT}
ktot         = {KTOT}
xlen         = 16.
ylen         = 16.
/

&PHYSICS
ltempeq      = .true.
lmoist       = .true.
lbuoyancy    = .false.
luvolflowr   = .false.
lvvolflowr   = .false.
/

&DYNAMICS
ipoiss       = 0
/

&BC
BCxm         = 1
BCym         = 2
BCyT         = 2
BCyq         = 2
BCxs         = 1
BCys         = 1
BCtopm       = 3
thls         = 300.
qts          = 0.
/

&SCALARS
nsv          = 0
/

&NAMSUBGRID
loneeqn      = .true.
ldelta       = .true.
lvreman      = .false.
lsmagorinsky = .false.
/

&WALLS
nfcts        = 0
/

&INPS
zsize        = 32.
u0           = 0.
dpdx         = 0.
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


# modsave writes, in order: mindist, wall, u0, v0, w0, pres0, thl0, e120, ekm, qt0, ql0, ql0h, (timee, dt)
INITD_RECORD = {"thl0": 6, "e120": 7, "qt0": 9}


def _read_initd_field(initd_path: Path, name: str) -> np.ndarray:
    """Field with its ghost cells, shape (ktot+1, jtot+2, itot+2) for ih = jh = kh = 1
    (second-order advection), as (k, j, i)."""
    recs = _records(initd_path)
    field = np.frombuffer(recs[INITD_RECORD[name]], dtype="<f8")
    return field.reshape((KTOT + 1, JTOT + 2, ITOT + 2))


class YProfileInletGhostTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise unittest.SkipTest(f"u-dales executable not found at {UDALES_BUILD}")
        cls.tmp = tempfile.TemporaryDirectory(prefix="udales_y_inlet_")
        cls.run_dir = Path(cls.tmp.name) / str(CASE_ID)
        shutil.copytree(CASE_DIR, cls.run_dir)
        cls.prof = _write_prof(cls.run_dir)
        _write_namoptions(cls.run_dir)
        result = _run(cls.run_dir)
        if result.returncode != 0:
            raise AssertionError(
                f"u-dales failed (rc={result.returncode})\n--- stdout ---\n{result.stdout[-4000:]}"
                f"\n--- stderr ---\n{result.stderr[-4000:]}"
            )
        initd = sorted(cls.run_dir.glob(f"initd*_000_000.{CASE_ID}"))
        if not initd:
            raise AssertionError(f"no restart file written in {cls.run_dir}\n{result.stdout[-2000:]}")
        cls.initd = initd[-1]

    @classmethod
    def tearDownClass(cls) -> None:
        cls.tmp.cleanup()

    def _check(self, name: str) -> None:
        field = _read_initd_field(self.initd, name)
        prof = self.prof[name]
        ghost = field[:KTOT, 0, :]      # j = jb - 1, all i = ib-1 .. ie+1
        interior = field[:KTOT, 1, :]   # j = jb
        target = 2.0 * prof[:, None] - interior
        scale = max(np.abs(prof).max(), np.abs(interior).max())
        err = np.abs(ghost - target).max() / scale
        # The interior must have moved away from the profile, otherwise the
        # mirrored-about-itself ghost would coincide with the correct one.
        moved = np.abs(interior - prof[:, None]).max() / scale
        print(f"{name}: inlet ghost mismatch {err:.3e} (interior departure from profile {moved:.3e})", flush=True)
        self.assertGreater(moved, 1e-6, msg=f"{name}: interior did not evolve; test not discriminating")
        self.assertLess(err, RTOL, msg=f"{name}: south inlet ghost row does not satisfy (ghost + interior)/2 = profile")

    def test_tke_ghost_follows_profile(self) -> None:
        self._check("e120")

    def test_moisture_ghost_follows_profile(self) -> None:
        self._check("qt0")

    def test_temperature_ghost_follows_profile(self) -> None:
        self._check("thl0")


if __name__ == "__main__":
    unittest.main()
