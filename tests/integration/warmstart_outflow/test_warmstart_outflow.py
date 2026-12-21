#!/usr/bin/env python3
"""Warm-start convective outflow velocity regression tests.

Verifies three bugs/paths in convective scalar outflow (BCxs = 2 / BCys = 2) with
luvolflowr = .true., using the bounded kappa advection scheme (iadv_sv = 7) and a
continuous scalar point source 4 m upstream of the open outlet so a strong scalar
gradient crosses the outlet cell and its ghost cell:

1. Warm-started periodic-momentum + x-open-scalar runs (BCxm = 1, luvolflowr = .true.,
   linoutflow = .false., BCxs = 2): compares warm start (0 -> 0.5 -> 3.0 s) against
   continuous cold start (0 -> 3.0 s) at the east ghost cell sv0(ie + 1). Before the
   fix, uouttot = 0 on warm start froze sv0(ie + 1).
2. Warm-started profile-inflow runs with luvolflowr = .true. (BCxm = 2 =>
   linoutflow = .true., u_inflow = 4.0 m/s, unused uflowrate = 1.0 m/s): compares
   luvolflowr = .true. against luvolflowr = .false. under the same warm start at
   sv0(ie + 1). Because modforces ignores luvolflowr when linoutflow = .true.,
   uouttot must remain ubulk (= 4.0); unguarded uouttot = uflowrate (= 1.0) causes
   large divergence at the east ghost cell.
3. Warm-started periodic-momentum + y-open-scalar runs with luvolflowr = .true. and
   lvvolflowr = .false. (BCxm = 1, BCym = 1, BCxs = 1, BCys = 2, u = 0, v = 2.0 m/s):
   compares warm start (0 -> 0.5 -> 3.0 s) against continuous cold start (0 -> 3.0 s)
   at the north ghost cell sv0(je + 1). Here modboundary sets vouttot = vbulk, directly
   testing the modstartup warm-start ubulk/vbulk vertical integration (without which
   vbulk remained 0 on warm start and froze sv0(je + 1)).

Environment:
  UDALES_BUILD            path to the u-dales executable
                          (default build/release/u-dales)
  UDALES_RUNTIME_MODULES  optional space-separated modules to load before the run
                          (empty by default; uses inherited environment)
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
from typing import Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
CASE_ID = 300
CASE_DIR = REPO_ROOT / "tests" / "cases" / str(CASE_ID)

UDALES_BUILD = Path(os.environ.get("UDALES_BUILD", REPO_ROOT / "build" / "release" / "u-dales"))
RUNTIME_MODULES = os.environ.get("UDALES_RUNTIME_MODULES", "")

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


def _write_scalar_source_p(
    run_dir: Path, x_s: float, y_s: float, z_s: float, ss: float, sig: float
) -> None:
    lines = [
        "# Point scalar source",
        "# xS  yS  zS  SS  sigS",
        f"{x_s:8.3f} {y_s:8.3f} {z_s:8.3f} {ss:8.3f} {sig:8.3f}",
    ]
    (run_dir / f"scalarsourcep.inp.1.{CASE_ID}").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_prof_uv(run_dir: Path, u_val: float, v_val: float = 0.0) -> None:
    prof = run_dir / f"prof.inp.{CASE_ID}"
    lines = prof.read_text(encoding="utf-8").splitlines()
    body = []
    for line in lines[2:]:
        if line.strip():
            cols = line.split()
            cols[3] = f"{u_val:.6f}"
            cols[4] = f"{v_val:.6f}"
            body.append("  ".join(cols))
    prof.write_text("\n".join(lines[:2] + body) + "\n", encoding="utf-8")


def _write_namoptions(
    run_dir: Path,
    *,
    runtime: float,
    trestart: float,
    dtmax: float,
    u_init: float,
    luvolflowr: bool,
    uflowrate: float,
    bcxm: int,
    lwarmstart: bool,
    lvvolflowr: bool = False,
    bcym: int = 1,
    bcxs: int = 2,
    bcys: int = 1,
    startfile: str = "",
) -> None:
    warm_lines = ""
    scal_extra = "lscasrc      = .true.\nnscasrc      = 1\n"
    if lwarmstart:
        warm_lines = (
            f"lwarmstart   = .true.\n"
            f"startfile    = '{startfile}'\n"
        )
        scal_extra += "lreadscal    = .true.\n"
    bctopm = 3 if bcxm == 2 else 1
    luvol_str = ".true." if luvolflowr else ".false."
    lvvol_str = ".true." if lvvolflowr else ".false."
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
luvolflowr   = {luvol_str}
lvvolflowr   = {lvvol_str}
uflowrate    = {uflowrate:g}
/

&DYNAMICS
ipoiss       = 0
iadv_sv      = 7
/

&BC
BCxm         = {bcxm}
BCym         = {bcym}
BCxs         = {bcxs}
BCys         = {bcys}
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


def _read_scalar_with_halo(
    inits_path: Path, itot: int = 16, jtot: int = 16, ktot: int = 32
) -> np.ndarray:
    """Read sv0[kb:ke, jb-1:je+1, ib-1:ie+1] of shape (ktot, jtot+2, itot+2) from inits*."""
    recs = _records(inits_path)
    # modsave writes sv0 in record 0 (shape (ktot+1, jtot+2, itot+2) for ih=jh=kh=1), then timee in record 1
    sv0 = np.frombuffer(recs[0], dtype="<f8").reshape((ktot + 1, jtot + 2, itot + 2))
    return sv0[:-1, :, :]


class WarmstartOutflow(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise unittest.SkipTest(f"u-dales executable not found: {UDALES_BUILD}")

    def _run_cold_or_warm(
        self,
        *,
        bcxm: int = 1,
        bcym: int = 1,
        bcxs: int = 2,
        bcys: int = 1,
        u_init: float = 0.0,
        v_init: float = 0.0,
        luvolflowr: bool = True,
        lvvolflowr: bool = False,
        uflowrate: float = 0.0,
        source_xyz: Tuple[float, float, float] = (12.0, 8.0, 16.0),
        t_split: float = 0.5,
        t_end: float = 3.0,
        warm: bool = True,
    ) -> np.ndarray:
        with tempfile.TemporaryDirectory(prefix=f"udales_outflow_bcxm{bcxm}_bcys{bcys}_") as td:
            run_dir = Path(td)
            shutil.copytree(CASE_DIR, run_dir, dirs_exist_ok=True)
            _write_prof_uv(run_dir, u_init, v_init)
            _write_scalar_inp(run_dir, 0.0)
            _write_scalar_source_p(
                run_dir, x_s=source_xyz[0], y_s=source_xyz[1], z_s=source_xyz[2], ss=50.0, sig=1.5
            )

            if not warm:
                _write_namoptions(
                    run_dir,
                    runtime=t_end,
                    trestart=t_end,
                    dtmax=0.05,
                    u_init=u_init,
                    luvolflowr=luvolflowr,
                    lvvolflowr=lvvolflowr,
                    uflowrate=uflowrate,
                    bcxm=bcxm,
                    bcym=bcym,
                    bcxs=bcxs,
                    bcys=bcys,
                    lwarmstart=False,
                )
                res = _run(run_dir)
                self.assertEqual(res.returncode, 0, msg=f"cold run failed:\n{res.stdout}\n{res.stderr}")
                inits = sorted(run_dir.glob(f"inits*.{CASE_ID}"))
                self.assertEqual(len(inits), 1, msg=f"expected 1 inits file, found {inits}")
                return _read_scalar_with_halo(inits[0])

            # Stage 1: cold start to t_split
            _write_namoptions(
                run_dir,
                runtime=t_split,
                trestart=t_split,
                dtmax=0.05,
                u_init=u_init,
                luvolflowr=luvolflowr,
                lvvolflowr=lvvolflowr,
                uflowrate=uflowrate,
                bcxm=bcxm,
                bcym=bcym,
                bcxs=bcxs,
                bcys=bcys,
                lwarmstart=False,
            )
            res1 = _run(run_dir)
            self.assertEqual(res1.returncode, 0, msg=f"cold stage failed:\n{res1.stdout}\n{res1.stderr}")
            initd = sorted(run_dir.glob(f"initd*.{CASE_ID}"))
            self.assertEqual(len(initd), 1, msg=f"expected 1 initd file, found {initd}")

            # Stage 2: warm start from t_split to t_end
            _write_namoptions(
                run_dir,
                runtime=t_end,
                trestart=t_end - t_split,
                dtmax=0.05,
                u_init=u_init,
                luvolflowr=luvolflowr,
                lvvolflowr=lvvolflowr,
                uflowrate=uflowrate,
                bcxm=bcxm,
                bcym=bcym,
                bcxs=bcxs,
                bcys=bcys,
                lwarmstart=True,
                startfile=initd[0].name,
            )
            res2 = _run(run_dir)
            self.assertEqual(res2.returncode, 0, msg=f"warm stage failed:\n{res2.stdout}\n{res2.stderr}")
            inits = sorted(run_dir.glob(f"inits*.{CASE_ID}"))
            self.assertGreaterEqual(len(inits), 2, msg=f"expected >=2 inits files, found {inits}")
            return _read_scalar_with_halo(inits[-1])

    def test_periodic_momentum_warmstart_matches_cold_outflow(self) -> None:
        """Warm-started BCxm=1, luvolflowr + BCxs=2 must match cold outflow (not freeze east ghost with uouttot=0)."""
        sv_cold = self._run_cold_or_warm(
            bcxm=1, u_init=2.0, luvolflowr=True, uflowrate=2.0, t_split=0.5, t_end=3.0, warm=False
        )
        sv_warm = self._run_cold_or_warm(
            bcxm=1, u_init=2.0, luvolflowr=True, uflowrate=2.0, t_split=0.5, t_end=3.0, warm=True
        )
        east_cold, ghost_cold = sv_cold[:, 1:-1, -2], sv_cold[:, 1:-1, -1]
        east_warm, ghost_warm = sv_warm[:, 1:-1, -2], sv_warm[:, 1:-1, -1]
        ghost_peak = float(ghost_cold.max())
        self.assertGreater(ghost_peak, 0.5, msg=f"plume did not reach east ghost cell (ghost_peak={ghost_peak:.4f})")
        east_rel_err = float(np.max(np.abs(east_warm - east_cold))) / float(east_cold.max())
        ghost_rel_err = float(np.max(np.abs(ghost_warm - ghost_cold))) / ghost_peak
        ghost_ratio = float(ghost_warm.max()) / ghost_peak
        print(
            f"[BCxm=1 cold-vs-warm] east_rel_err={east_rel_err:.3e}  "
            f"ghost_rel_err={ghost_rel_err:.3e}  ghost_warm/ghost_cold={ghost_ratio:.4f}",
            flush=True,
        )
        # Ghost-cell threshold sits cleanly between fixed (~0.014, residual tracked in #436) and broken uouttot=0 (~0.971).
        self.assertLess(ghost_rel_err, 0.10, msg=f"warm east ghost diverged from cold (rel_err={ghost_rel_err:.3e})")

    def test_profile_inflow_warmstart_ignores_unused_uflowrate(self) -> None:
        """Warm-started BCxm=2 (linoutflow=.true.) with unused uflowrate=1.0 must match luvolflowr=.false."""
        sv_ref = self._run_cold_or_warm(
            bcxm=2, u_init=4.0, luvolflowr=False, uflowrate=1.0, t_split=0.5, t_end=2.0, warm=True
        )
        sv_test = self._run_cold_or_warm(
            bcxm=2, u_init=4.0, luvolflowr=True, uflowrate=1.0, t_split=0.5, t_end=2.0, warm=True
        )
        east_ref, ghost_ref = sv_ref[:, 1:-1, -2], sv_ref[:, 1:-1, -1]
        east_test, ghost_test = sv_test[:, 1:-1, -2], sv_test[:, 1:-1, -1]
        ghost_peak = float(ghost_ref.max())
        self.assertGreater(ghost_peak, 0.5, msg=f"plume did not reach east ghost cell (ghost_peak={ghost_peak:.4f})")
        east_rel_err = float(np.max(np.abs(east_test - east_ref))) / float(east_ref.max())
        ghost_rel_err = float(np.max(np.abs(ghost_test - ghost_ref))) / ghost_peak
        print(
            f"[BCxm=2 luvolflowr T-vs-F] east_rel_err={east_rel_err:.3e}  "
            f"ghost_rel_err={ghost_rel_err:.3e}",
            flush=True,
        )
        # Ghost-cell threshold sits cleanly between fixed (~1.6e-4) and broken unguarded uflowrate (~0.147).
        self.assertLess(ghost_rel_err, 0.01, msg=f"unused uflowrate perturbed east ghost (rel_err={ghost_rel_err:.3e})")

    def test_y_outflow_warmstart_computes_vbulk(self) -> None:
        """Warm-started luvolflowr=T, lvvolflowr=F + BCys=2 must compute vbulk (not freeze north ghost with vouttot=0)."""
        common = dict(
            bcxm=1,
            bcym=1,
            bcxs=1,
            bcys=2,
            u_init=0.0,
            v_init=2.0,
            luvolflowr=True,
            lvvolflowr=False,
            uflowrate=0.0,
            source_xyz=(8.0, 12.0, 16.0),
            t_split=0.5,
            t_end=3.0,
        )
        sv_cold = self._run_cold_or_warm(**common, warm=False)
        sv_warm = self._run_cold_or_warm(**common, warm=True)
        north_cold, ghost_cold = sv_cold[:, -2, 1:-1], sv_cold[:, -1, 1:-1]
        north_warm, ghost_warm = sv_warm[:, -2, 1:-1], sv_warm[:, -1, 1:-1]
        ghost_peak = float(ghost_cold.max())
        self.assertGreater(ghost_peak, 0.5, msg=f"plume did not reach north ghost cell (ghost_peak={ghost_peak:.4f})")
        north_rel_err = float(np.max(np.abs(north_warm - north_cold))) / float(north_cold.max())
        ghost_rel_err = float(np.max(np.abs(ghost_warm - ghost_cold))) / ghost_peak
        ghost_ratio = float(ghost_warm.max()) / ghost_peak
        print(
            f"[BCys=2 vbulk cold-vs-warm] north_rel_err={north_rel_err:.3e}  "
            f"ghost_rel_err={ghost_rel_err:.3e}  ghost_warm/ghost_cold={ghost_ratio:.4f}",
            flush=True,
        )
        # Ghost-cell threshold sits cleanly between fixed (~0.014, residual tracked in #436) and broken vbulk=0 (~0.971).
        self.assertLess(ghost_rel_err, 0.10, msg=f"warm north ghost diverged from cold (rel_err={ghost_rel_err:.3e})")


if __name__ == "__main__":
    unittest.main()
