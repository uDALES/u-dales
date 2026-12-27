#!/usr/bin/env python3
"""Warm-start convective outflow velocity regression tests.

Verifies five bugs/paths in convective scalar outflow (BCxs = 2 / BCys = 2) with
luvolflowr = .true., using the bounded kappa advection scheme (iadv_sv = 7) and a
continuous scalar point source 4 m upstream of the open outlet so a strong scalar
gradient crosses the outlet cell and its ghost cell:

1. Warm-started periodic-momentum + x-open-scalar runs (BCxm = 1, luvolflowr = .true.,
   linoutflow = .false., BCxs = 2): compares warm start (0 -> 0.5 -> 3.0 s) against
   continuous cold start (0 -> 3.0 s) at the east ghost cell sv0(ie + 1). Before the
   fix, uouttot = 0 on warm start froze sv0(ie + 1).

   Both runs write restart files every time step (trestart = dtmax) and the fields
   are compared at every time present in both runs, so the comparison is exact
   in time: the restart trigger time is reached one step later after a restart
   (tnextrestart = btime + trestart in floating point), so the last restart files
   of the two runs are generally one step apart. With the time step fixed, a warm
   start reproduces the continuous run to round-off; the tolerance is set
   accordingly. Before the fix in modboundary, the boundary call before the time
   loop applied the convective outflow update once more with rk3step = 0, moving
   the restarted ghost cells by up to 5e-4 of the plume peak.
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
4. Warm-started profile-inflow runs with luvolflowr = .true. (BCxm = 2, u_inflow =
   4.0 m/s, unused uflowrate = 1.0 m/s, BCtops = 2) against the continuous cold run,
   on one rank and on two ranks in x, over the whole scalar field at every common
   restart time. Here uouttot = ubulk is frozen at its start-up value: the cold
   start integrates the inlet profile, while the warm start used to take the
   domain-averaged u0 at the restart (and left vbulk to the v0av fallback), so the
   outlet ran at a different speed after the restart. The warm start now rebuilds
   the inlet profile on the inlet rank, broadcasts it and integrates it as the
   cold start does, so the two runs agree to round-off. BCtops = 2 reads sv_top,
   which the in/outflow warm-start branch did not allocate (segmentation fault).
5. Warm-started y-profile-inflow runs (BCxm = 1, BCym = 2, v_inflow = 2.0 m/s,
   luvolflowr = .true. so that vouttot = vbulk is frozen at start-up) against the
   continuous cold run, on one rank and on two ranks in y, over the whole scalar
   field at every common restart time. The in/outflow warm start used to rebuild
   every inlet profile from the west column, which for a y inlet is an interior
   column, so the south inlet imposed a wrong profile after the restart. The
   profiles are now rebuilt from the south row when the only profile inlet is in y.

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
from typing import Dict, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
CASE_ID = 300
CASE_DIR = REPO_ROOT / "tests" / "cases" / str(CASE_ID)

UDALES_BUILD = Path(os.environ.get("UDALES_BUILD", REPO_ROOT / "build" / "release" / "u-dales"))
RUNTIME_MODULES = os.environ.get("UDALES_RUNTIME_MODULES", "")

DT = 0.05            # fixed time step (ladaptive = .false.)
RESTART_RTOL = 1e-10  # warm vs continuous run at the same time, same binary: round-off only
VBULK_RTOL = 1e-6     # y case: vbulk on warm start is the bulk velocity at the restart, on cold
                      # start that of the initial profile; v is not forced, so they differ by ~1e-8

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


def _run(run_dir: Path, nranks: int = 1) -> subprocess.CompletedProcess:
    """Run the case on nranks MPI ranks (nprocx * nprocy of the namelist)."""
    mpi_env.preflight(nranks)
    mpiexec, extra_args = mpi_env.mpi_exec_and_args()
    command = (
        f"{_shell_prefix()}cd '{run_dir}' && "
        f"'{mpiexec}' {extra_args} -n {nranks} '{UDALES_BUILD}' namoptions.{CASE_ID}"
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
    nprocx: int = 1,
    nprocy: int = 1,
    bctops: int = 1,
) -> None:
    warm_lines = ""
    scal_extra = "lscasrc      = .true.\nnscasrc      = 1\n"
    if lwarmstart:
        warm_lines = (
            f"lwarmstart   = .true.\n"
            f"startfile    = '{startfile}'\n"
        )
        scal_extra += "lreadscal    = .true.\n"
    bctopm = 3 if (bcxm == 2 or bcym == 2) else 1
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
nprocx       = {nprocx}
nprocy       = {nprocy}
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
BCtops       = {bctops}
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
    inits_path: Path, imax: int = 16, jmax: int = 16, ktot: int = 32
) -> Tuple[float, np.ndarray]:
    """Read (timee, sv0[kb:ke, jb-1:je+1, ib-1:ie+1]) of shape (ktot, jmax+2, imax+2) from one inits* file."""
    recs = _records(inits_path)
    # modsave writes sv0 in record 0 (shape (ktot+1, jmax+2, imax+2) for ih=jh=kh=1), then timee in record 1
    sv0 = np.frombuffer(recs[0], dtype="<f8").reshape((ktot + 1, jmax + 2, imax + 2))
    (timee,) = struct.unpack("<d", recs[1][:8])
    return timee, sv0[:-1, :, :]


def _read_all_scalars(
    run_dir: Path, nprocx: int = 1, nprocy: int = 1, itot: int = 16, jtot: int = 16
) -> Dict[float, np.ndarray]:
    """Map timee (rounded to 1e-9 s) -> global sv0 field (ktot, jtot+2, itot+2) for every restart of a run.

    Restart files are written per rank as inits<ntrun>_<x>_<y>.<expnr>. The interior cells of
    the ranks are concatenated along x and y and the outer ghost cells of the first/last rank
    in each direction are kept, so the result has the same shape as a single-rank field.
    """
    by_step: Dict[str, Dict[Tuple[int, int], Path]] = {}
    for path in sorted(run_dir.glob(f"inits*.{CASE_ID}")):
        stem = path.name.split(".")[0]  # inits<ntrun>_<x>_<y>
        _, xr, yr = stem.split("_")
        by_step.setdefault(stem[:13], {})[(int(xr), int(yr))] = path
    fields: Dict[float, np.ndarray] = {}
    imax, jmax = itot // nprocx, jtot // nprocy
    for step, paths in by_step.items():
        if len(paths) != nprocx * nprocy:
            raise AssertionError(f"restart {step}: expected {nprocx * nprocy} rank files, found {sorted(paths)}")
        times: list = []
        rows = []
        for yr in range(nprocy):
            parts = []
            for xr in range(nprocx):
                timee, sv0 = _read_scalar_with_halo(paths[(xr, yr)], imax=imax, jmax=jmax)
                times.append(timee)
                parts.append(sv0)
            if nprocx == 1:
                rows.append(parts[0])
            else:
                rows.append(np.concatenate(
                    [parts[0][:, :, :1]] + [p[:, :, 1:-1] for p in parts] + [parts[-1][:, :, -1:]], axis=2
                ))
        if max(times) - min(times) > 1e-12:
            raise AssertionError(f"restart {step}: ranks disagree on timee {times}")
        if nprocy == 1:
            field = rows[0]
        else:
            field = np.concatenate(
                [rows[0][:, :1, :]] + [r[:, 1:-1, :] for r in rows] + [rows[-1][:, -1:, :]], axis=1
            )
        fields[round(times[0], 9)] = field
    return fields


def _at_last_common_time(
    a: Dict[float, np.ndarray], b: Dict[float, np.ndarray]
) -> Tuple[float, np.ndarray, np.ndarray]:
    common = sorted(set(a) & set(b))
    if not common:
        raise AssertionError(f"no common restart time: {sorted(a)} vs {sorted(b)}")
    t = common[-1]
    return t, a[t], b[t]


def _max_rel_err_over_common_times(
    a: Dict[float, np.ndarray], b: Dict[float, np.ndarray], select, peak: float
) -> Tuple[float, float]:
    """Largest |a - b| / peak of the selected cells over all common restart times."""
    worst, t_worst = 0.0, float("nan")
    for t in sorted(set(a) & set(b)):
        err = float(np.max(np.abs(select(a[t]) - select(b[t])))) / peak
        if err > worst:
            worst, t_worst = err, t
    return worst, t_worst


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
        nprocx: int = 1,
        nprocy: int = 1,
        bctops: int = 1,
    ) -> Dict[float, np.ndarray]:
        nranks = nprocx * nprocy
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
                    trestart=DT,  # restart files every step: compared at matching times
                    dtmax=DT,
                    u_init=u_init,
                    luvolflowr=luvolflowr,
                    lvvolflowr=lvvolflowr,
                    uflowrate=uflowrate,
                    bcxm=bcxm,
                    bcym=bcym,
                    bcxs=bcxs,
                    bcys=bcys,
                    lwarmstart=False,
                    nprocx=nprocx,
                    nprocy=nprocy,
                    bctops=bctops,
                )
                res = _run(run_dir, nranks)
                self.assertEqual(res.returncode, 0, msg=f"cold run failed:\n{res.stdout}\n{res.stderr}")
                fields = _read_all_scalars(run_dir, nprocx, nprocy)
                self.assertGreater(len(fields), 1, msg=f"expected inits files at every step, found {sorted(fields)}")
                return fields

            # Stage 1: cold start to t_split
            _write_namoptions(
                run_dir,
                runtime=t_split,
                trestart=t_split,
                dtmax=DT,
                u_init=u_init,
                luvolflowr=luvolflowr,
                lvvolflowr=lvvolflowr,
                uflowrate=uflowrate,
                bcxm=bcxm,
                bcym=bcym,
                bcxs=bcxs,
                bcys=bcys,
                lwarmstart=False,
                nprocx=nprocx,
                nprocy=nprocy,
                bctops=bctops,
            )
            res1 = _run(run_dir, nranks)
            self.assertEqual(res1.returncode, 0, msg=f"cold stage failed:\n{res1.stdout}\n{res1.stderr}")
            initd = sorted(run_dir.glob(f"initd*.{CASE_ID}"))
            self.assertEqual(len(initd), nranks, msg=f"expected {nranks} initd file(s), found {initd}")

            # Stage 2: warm start from t_split to t_end
            _write_namoptions(
                run_dir,
                runtime=t_end - t_split,
                trestart=DT,  # restart files every step: compared at matching times
                dtmax=DT,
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
                nprocx=nprocx,
                nprocy=nprocy,
                bctops=bctops,
            )
            res2 = _run(run_dir, nranks)
            self.assertEqual(res2.returncode, 0, msg=f"warm stage failed:\n{res2.stdout}\n{res2.stderr}")
            fields = _read_all_scalars(run_dir, nprocx, nprocy)
            self.assertGreater(len(fields), 2, msg=f"expected inits files at every step, found {sorted(fields)}")
            return fields

    def test_periodic_momentum_warmstart_matches_cold_outflow(self) -> None:
        """Warm-started BCxm=1, luvolflowr + BCxs=2 must match cold outflow (not freeze east ghost with uouttot=0)."""
        cold = self._run_cold_or_warm(
            bcxm=1, u_init=2.0, luvolflowr=True, uflowrate=2.0, t_split=0.5, t_end=3.0, warm=False
        )
        warm = self._run_cold_or_warm(
            bcxm=1, u_init=2.0, luvolflowr=True, uflowrate=2.0, t_split=0.5, t_end=3.0, warm=True
        )
        t, sv_cold, sv_warm = _at_last_common_time(cold, warm)
        self.assertGreater(t, 2.5, msg=f"last common restart time {t} too early")
        east_cold, ghost_cold = sv_cold[:, 1:-1, -2], sv_cold[:, 1:-1, -1]
        east_warm, ghost_warm = sv_warm[:, 1:-1, -2], sv_warm[:, 1:-1, -1]
        ghost_peak = float(ghost_cold.max())
        self.assertGreater(ghost_peak, 0.5, msg=f"plume did not reach east ghost cell (ghost_peak={ghost_peak:.4f})")
        east_rel_err, t_east = _max_rel_err_over_common_times(warm, cold, lambda f: f[:, 1:-1, -2], float(east_cold.max()))
        ghost_rel_err, t_ghost = _max_rel_err_over_common_times(warm, cold, lambda f: f[:, 1:-1, -1], ghost_peak)
        ghost_ratio = float(ghost_warm.max()) / ghost_peak
        print(
            f"[BCxm=1 cold-vs-warm] t_last={t:.3f}  east_rel_err={east_rel_err:.3e} (t={t_east:.3f})  "
            f"ghost_rel_err={ghost_rel_err:.3e} (t={t_ghost:.3f})  ghost_warm/ghost_cold={ghost_ratio:.4f}",
            flush=True,
        )
        # Same times, same binary, fixed step: the restart must reproduce the continuous run to
        # round-off at every step (broken uouttot = 0: ~0.97 at the end; the pre-loop convective
        # update: 5e-4 at the first step after the restart, decaying to 4e-7 by the end).
        self.assertLess(ghost_rel_err, RESTART_RTOL, msg=f"warm east ghost diverged from cold (rel_err={ghost_rel_err:.3e})")
        self.assertLess(east_rel_err, RESTART_RTOL, msg=f"warm east cell diverged from cold (rel_err={east_rel_err:.3e})")

    def test_profile_inflow_warmstart_ignores_unused_uflowrate(self) -> None:
        """Warm-started BCxm=2 (linoutflow=.true.) with unused uflowrate=1.0 must match luvolflowr=.false."""
        ref = self._run_cold_or_warm(
            bcxm=2, u_init=4.0, luvolflowr=False, uflowrate=1.0, t_split=0.5, t_end=2.0, warm=True
        )
        test = self._run_cold_or_warm(
            bcxm=2, u_init=4.0, luvolflowr=True, uflowrate=1.0, t_split=0.5, t_end=2.0, warm=True
        )
        t, sv_ref, sv_test = _at_last_common_time(ref, test)
        east_ref, ghost_ref = sv_ref[:, 1:-1, -2], sv_ref[:, 1:-1, -1]
        east_test, ghost_test = sv_test[:, 1:-1, -2], sv_test[:, 1:-1, -1]
        ghost_peak = float(ghost_ref.max())
        self.assertGreater(ghost_peak, 0.5, msg=f"plume did not reach east ghost cell (ghost_peak={ghost_peak:.4f})")
        east_rel_err = float(np.max(np.abs(east_test - east_ref))) / float(east_ref.max())
        ghost_rel_err = float(np.max(np.abs(ghost_test - ghost_ref))) / ghost_peak
        print(
            f"[BCxm=2 luvolflowr T-vs-F] t={t:.3f}  east_rel_err={east_rel_err:.3e}  "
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
        cold = self._run_cold_or_warm(**common, warm=False)
        warm = self._run_cold_or_warm(**common, warm=True)
        t, sv_cold, sv_warm = _at_last_common_time(cold, warm)
        self.assertGreater(t, 2.5, msg=f"last common restart time {t} too early")
        north_cold, ghost_cold = sv_cold[:, -2, 1:-1], sv_cold[:, -1, 1:-1]
        north_warm, ghost_warm = sv_warm[:, -2, 1:-1], sv_warm[:, -1, 1:-1]
        ghost_peak = float(ghost_cold.max())
        self.assertGreater(ghost_peak, 0.5, msg=f"plume did not reach north ghost cell (ghost_peak={ghost_peak:.4f})")
        north_rel_err, t_north = _max_rel_err_over_common_times(warm, cold, lambda f: f[:, -2, 1:-1], float(north_cold.max()))
        ghost_rel_err, t_ghost = _max_rel_err_over_common_times(warm, cold, lambda f: f[:, -1, 1:-1], ghost_peak)
        ghost_ratio = float(ghost_warm.max()) / ghost_peak
        print(
            f"[BCys=2 vbulk cold-vs-warm] t_last={t:.3f}  north_rel_err={north_rel_err:.3e} (t={t_north:.3f})  "
            f"ghost_rel_err={ghost_rel_err:.3e} (t={t_ghost:.3f})  ghost_warm/ghost_cold={ghost_ratio:.4f}",
            flush=True,
        )
        # Broken vbulk = 0: ~0.97 at the end; the pre-loop convective update: 5e-4 at the first step
        # after the restart. What remains (~7e-8) is the bulk velocity itself: the cold start uses
        # the initial profile, the warm start the field at the restart, and v is not forced.
        self.assertLess(ghost_rel_err, VBULK_RTOL, msg=f"warm north ghost diverged from cold (rel_err={ghost_rel_err:.3e})")
        self.assertLess(north_rel_err, VBULK_RTOL, msg=f"warm north cell diverged from cold (rel_err={north_rel_err:.3e})")

    def test_profile_inflow_warmstart_matches_cold(self) -> None:
        """Warm-started BCxm=2 + luvolflowr (uouttot = ubulk) must reproduce the continuous cold run, on 1 and 2 x-ranks."""
        for nprocx in (1, 2):
            with self.subTest(nprocx=nprocx):
                common = dict(
                    bcxm=2,
                    u_init=4.0,
                    luvolflowr=True,
                    uflowrate=1.0,
                    t_split=0.5,
                    t_end=2.0,
                    nprocx=nprocx,
                    bctops=2,  # reads sv_top, which the in/outflow warm start did not allocate
                )
                cold = self._run_cold_or_warm(**common, warm=False)
                warm = self._run_cold_or_warm(**common, warm=True)
                t, sv_cold, _ = _at_last_common_time(cold, warm)
                self.assertGreater(t, 1.5, msg=f"last common restart time {t} too early")
                peak = float(sv_cold.max())
                self.assertGreater(peak, 0.5, msg=f"plume too weak (peak={peak:.4f})")
                field_rel_err, t_field = _max_rel_err_over_common_times(warm, cold, lambda f: f, peak)
                ghost_rel_err, t_ghost = _max_rel_err_over_common_times(warm, cold, lambda f: f[:, 1:-1, -1], peak)
                print(
                    f"[BCxm=2 cold-vs-warm nprocx={nprocx}] t_last={t:.3f}  field_rel_err={field_rel_err:.3e} (t={t_field:.3f})  "
                    f"east_ghost_rel_err={ghost_rel_err:.3e} (t={t_ghost:.3f})",
                    flush=True,
                )
                # Unfixed: ubulk from the domain-averaged u0 at the restart instead of the inlet
                # profile gives ~1e-4 at the east ghost cell from the first restarted step.
                self.assertLess(field_rel_err, RESTART_RTOL, msg=f"warm start diverged from cold (rel_err={field_rel_err:.3e})")

    def test_y_profile_inflow_warmstart_matches_cold(self) -> None:
        """Warm-started BCym=2 (y profile inlet) + luvolflowr (vouttot = vbulk) must reproduce the continuous cold run, on 1 and 2 y-ranks."""
        for nprocy in (1, 2):
            with self.subTest(nprocy=nprocy):
                common = dict(
                    bcxm=1,
                    bcym=2,
                    bcxs=1,
                    bcys=2,
                    u_init=0.0,
                    v_init=2.0,
                    luvolflowr=True,
                    lvvolflowr=False,
                    uflowrate=0.0,
                    source_xyz=(8.0, 12.0, 16.0),
                    t_split=0.5,
                    t_end=2.0,
                    nprocy=nprocy,
                )
                cold = self._run_cold_or_warm(**common, warm=False)
                warm = self._run_cold_or_warm(**common, warm=True)
                t, sv_cold, _ = _at_last_common_time(cold, warm)
                self.assertGreater(t, 1.5, msg=f"last common restart time {t} too early")
                peak = float(sv_cold.max())
                self.assertGreater(peak, 0.5, msg=f"plume too weak (peak={peak:.4f})")
                field_rel_err, t_field = _max_rel_err_over_common_times(warm, cold, lambda f: f, peak)
                south_rel_err, t_south = _max_rel_err_over_common_times(warm, cold, lambda f: f[:, 0, 1:-1], peak)
                print(
                    f"[BCym=2 cold-vs-warm nprocy={nprocy}] t_last={t:.3f}  field_rel_err={field_rel_err:.3e} (t={t_field:.3f})  "
                    f"south_ghost_rel_err={south_rel_err:.3e} (t={t_south:.3f})",
                    flush=True,
                )
                # Unfixed: the inlet profiles were rebuilt from the west column, not the south row.
                self.assertLess(field_rel_err, RESTART_RTOL, msg=f"warm start diverged from cold (rel_err={field_rel_err:.3e})")


if __name__ == "__main__":
    unittest.main()
