#!/usr/bin/env python3
"""Verify periodicEBcorr interaction with prescribed lid fluxes (wttop / wqtop).

When ``lperiodicEBcorr = .true.``, ``periodicEBcorr`` removes ``fraction`` of
the surface sensible/latent heat input as a volume sink above ``sinkbase`` and
removes the remaining ``(1 - fraction)`` share in the top cell (``phi_theta_t``
/ ``phi_q_t``) unless an active top flux boundary condition (``BCtopT = 1``
with non-zero ``wttop``, or ``BCtopq = 1`` with non-zero ``wqtop``) carries
that share through the lid instead.

This test runs case 064 on a single rank with prescribed horizontal surface
fluxes (``iwalltemp = 1``, ``iwallmoist = 1``, ``lEB = .false.``,
``lbuoyancy = .false.``, ``lrandomize = .false.``, uniform initial fields, and
all wall types marked moisture-active in the temporary copy so every ``+z``
facet emits ``bcqfz``):

1. ``wttop = 0``, ``wqtop = 0``, ``fraction = 0.5`` (default top-cell volume
   removal): fluid-domain mean ``thl`` and ``qt`` are conserved and the top
   ghost layer has zero vertical gradient (adiabatic lid).
2. ``BCtopT = 1``, ``BCtopq = 1``, ``wttop = (1 - fraction) * bctfz``,
   ``wqtop = (1 - fraction) * bcqfz``, ``fraction = 0.5``: ``periodicEBcorr``
   skips ``phi_theta_t`` / ``phi_q_t``, the lid carries the ``(1 - fraction)``
   flux (non-zero top ghost gradient), and fluid-domain mean ``thl`` and ``qt``
   remain conserved rather than being double-removed.
3. ``BCtopT = 2`` (``thl_top``), ``BCtopq = 2`` (``qt_top``): setting non-zero
   ``wttop`` / ``wqtop`` must have no effect on ``thl`` or ``qt`` (bit-for-bit
   identical to ``wttop = wqtop = 0``), because the flux top BC is inactive.
4. ``fraction = 0.`` with ``BCtopT = 1``, ``wttop = bctfz``, ``BCtopq = 1``,
   ``wqtop = bcqfz``: runs cleanly without dividing by zero and conserves
   fluid-domain mean ``thl`` and ``qt``.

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
from typing import Dict, List, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
CASE_ID = "064"
CASE_DIR = REPO_ROOT / "tests" / "cases" / CASE_ID

UDALES_BUILD = Path(os.environ.get("UDALES_BUILD", REPO_ROOT / "build" / "release" / "u-dales"))
RUNTIME_MODULES = os.environ.get(
    "UDALES_RUNTIME_MODULES",
    "intel/2021a netCDF/4.8.0-iimpi-2021a netCDF-Fortran/4.5.3-iimpi-2021a "
    "FFTW/3.3.9-intel-2021a",
)

#: Restart record indices (src/modsave.f90): thl0, qt0, (timee, dt).
THL0_RECORD, QT0_RECORD, TIME_RECORD = 6, 9, 12

RUNTIME = 0.4
DT = 0.2
BCTFZ = -1.0      # [K m/s] downward-positive convention: heats fluid
BCQFZ = -1.0e-3   # [kg/kg m/s] moistens fluid
THL_INIT = 301.0
QT_INIT = 0.01

sys.path.insert(0, str(REPO_ROOT / "tests" / "integration"))
sys.path.insert(0, str(REPO_ROOT / "tools" / "python"))
import mpi_env  # noqa: E402
from udbase import write_input_groups  # noqa: E402
from udbase_inputs.ncio import read_input_file  # noqa: E402
from udbase_inputs.schema import file_name, group_path, var_name  # noqa: E402


def _shell_prefix() -> str:
    prefix = ""
    if Path("/etc/profile.d/modules.sh").is_file():
        prefix = "source /etc/profile.d/modules.sh >/dev/null 2>&1 || true; "
    return (
        f"{prefix}"
        f"if command -v module >/dev/null 2>&1; then module purge && module load {RUNTIME_MODULES}; fi && "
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
        ["bash", "-lc", command], cwd=REPO_ROOT, check=False, capture_output=True, text=True
    )


def _set(text: str, key: str, value: str) -> str:
    text, n = re.subn(rf"(?m)^(\s*{key}\s*=\s*).*$", lambda m: m.group(1) + value, text)
    if n != 1:
        raise RuntimeError(f"expected exactly one '{key}' setting in namoptions.{CASE_ID}, found {n}")
    return text


def _insert_in_group(text: str, group: str, extra_lines: str) -> str:
    pattern = rf"(?ms)(&{group}\b.*?)(^\s*/)"
    new_text, n = re.subn(pattern, rf"\1{extra_lines}\n\2", text, count=1)
    if n != 1:
        raise RuntimeError(f"could not find namelist group &{group}")
    return new_text


def _write_case(
    run_dir: Path,
    *,
    fraction: float,
    bc_top_t: int,
    bc_top_q: int,
    wttop: float,
    wqtop: float,
) -> None:
    shutil.copytree(CASE_DIR, run_dir, dirs_exist_ok=True)

    # Mark all wall types as moisture-active (faclGR = 1) in seb.nc.inp so every +z facet
    # emits bcqfz when iwallmoist = 1, giving E_proj = bcqfz over xlen * ylen.
    seb_path = run_dir / file_name("seb", CASE_ID)
    g_mat = group_path("seb", "materials")
    v_lgr = var_name("seb", "materials", "faclGR")
    mat = dict(read_input_file(seb_path)[1][g_mat])
    mat[v_lgr] = np.ones_like(mat[v_lgr], dtype=np.int32)
    write_input_groups(run_dir, "seb", {g_mat: mat}, expnr=CASE_ID)

    path = run_dir / f"namoptions.{CASE_ID}"
    text = path.read_text(encoding="utf-8")
    text = _set(text, "runtime", f"{RUNTIME:g}")
    text = _set(text, "trestart", f"{RUNTIME:g}")
    text = _set(text, "dtmax", f"{DT:g}")
    text = _set(text, "ladaptive", ".false.")
    text = _set(text, "nprocx", "1")
    text = _set(text, "nprocy", "1")
    text = _set(text, "lrandomize", ".false.")
    text = _set(text, "lfielddump", ".false.")
    text = _set(text, "ltdump", ".false.")
    text = _set(text, "lxytdump", ".false.")
    text = _set(text, "lbuoyancy", ".false.")
    text = _set(text, "iwalltemp", "1")
    text = _set(text, "iwallmoist", "1")
    text = _set(text, "lEB", ".false.")
    text = _set(text, "lwriteEBfiles", ".false.")
    text = _set(text, "lperiodicEBcorr", ".true.")
    text = _set(text, "fraction", f"{fraction:g}")

    bc_extra = (
        f"BCtopT       = {bc_top_t}\n"
        f"BCtopq       = {bc_top_q}\n"
        f"bctfz        = {BCTFZ:g}\n"
        f"bcqfz        = {BCQFZ:g}\n"
        f"wttop        = {wttop:g}\n"
        f"wqtop        = {wqtop:g}\n"
        f"thl_top      = {THL_INIT:g}\n"
        f"qt_top       = {QT_INIT:g}"
    )
    text = _insert_in_group(text, "BC", bc_extra)
    path.write_text(text, encoding="utf-8")


def _records(path: Path) -> List[bytes]:
    """Split a sequential-unformatted restart file into raw record payloads."""
    data = path.read_bytes()
    out: List[bytes] = []
    off = 0
    while off < len(data):
        (n,) = struct.unpack("<i", data[off:off + 4])
        off += 4
        out.append(data[off:off + n])
        off += n + 4
    return out


def _fluid_mask(case_dir: Path, nx: int, ny: int, nz: int) -> np.ndarray:
    mask = np.ones((nz, ny, nx), dtype=bool)
    nc_path = case_dir / file_name("udales", CASE_ID)
    g_ibm_c = group_path("udales", "ibm_c")
    v_solid = var_name("udales", "ibm_c", "solid")
    solid = np.asarray(read_input_file(nc_path)[1][g_ibm_c][v_solid], dtype=np.int64)
    for i, j, k in solid:
        mask[k - 1, j - 1, i - 1] = False
    return mask


def _read_fields(run_dir: Path) -> Tuple[np.ndarray, np.ndarray, float]:
    """Return full (ktot+1, jtot, itot) arrays for thl0 and qt0 (including top ghost) and time."""
    nx = ny = nz = 64
    files = sorted(run_dir.glob(f"initd*.{CASE_ID}"))
    if len(files) != 1:
        raise RuntimeError(f"expected one restart file in {run_dir}, found {len(files)}")
    recs = _records(files[0])
    thl = np.frombuffer(recs[THL0_RECORD], dtype="<f8").reshape((nz + 1, ny + 2, nx + 2))[:, 1:-1, 1:-1]
    qt = np.frombuffer(recs[QT0_RECORD], dtype="<f8").reshape((nz + 1, ny + 2, nx + 2))[:, 1:-1, 1:-1]
    t = float(np.frombuffer(recs[TIME_RECORD], dtype="<f8")[0])
    return thl.copy(), qt.copy(), t


class PeriodicEBCorrLidFlux(unittest.TestCase):
    _results: Dict[str, Tuple[np.ndarray, np.ndarray, float]] = {}

    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise RuntimeError(f"u-dales executable not found at {UDALES_BUILD}")
        cls._tmp = tempfile.TemporaryDirectory(prefix="udales-periodic-eb-corr-")
        cls._root = Path(cls._tmp.name)
        cls._mask = _fluid_mask(CASE_DIR, 64, 64, 64)

        configs = {
            "top_cell_sink": dict(fraction=0.5, bc_top_t=1, bc_top_q=1, wttop=0.0, wqtop=0.0),
            "lid_flux": dict(
                fraction=0.5, bc_top_t=1, bc_top_q=1, wttop=0.5 * BCTFZ, wqtop=0.5 * BCQFZ
            ),
            "dirichlet_zero": dict(fraction=0.5, bc_top_t=2, bc_top_q=2, wttop=0.0, wqtop=0.0),
            "dirichlet_nonzero": dict(
                fraction=0.5, bc_top_t=2, bc_top_q=2, wttop=0.5 * BCTFZ, wqtop=0.5 * BCQFZ
            ),
            "fraction_zero": dict(
                fraction=0.0, bc_top_t=1, bc_top_q=1, wttop=BCTFZ, wqtop=BCQFZ
            ),
        }
        for name, kwargs in configs.items():
            run_dir = cls._root / name
            _write_case(run_dir, **kwargs)
            done = _run(run_dir)
            if done.returncode != 0:
                tail = "\n".join((done.stdout or "").strip().splitlines()[-40:])
                raise RuntimeError(
                    f"run '{name}' exited {done.returncode}\n{tail}\n{(done.stderr or '')[-2000:]}"
                )
            cls._results[name] = _read_fields(run_dir)

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def _assert_budget_conserved(self, name: str) -> None:
        thl, qt, t = self._results[name]
        self.assertAlmostEqual(t, RUNTIME, delta=1.0e-6)
        thl_mean = float(thl[:-1][self._mask].mean())
        qt_mean = float(qt[:-1][self._mask].mean())
        # Double-removing (1 - fraction) * flux over RUNTIME = 0.4 s would drift
        # mean thl by ~3.1e-3 K and mean qt by ~3.1e-6 kg/kg.
        self.assertAlmostEqual(thl_mean, THL_INIT, delta=1.0e-5, msg=f"{name}: thl budget drift")
        self.assertAlmostEqual(qt_mean, QT_INIT, delta=1.0e-8, msg=f"{name}: qt budget drift")

    def test_top_cell_sink_baseline(self) -> None:
        self._assert_budget_conserved("top_cell_sink")
        thl, qt, _ = self._results["top_cell_sink"]
        self.assertEqual(float(np.max(np.abs(thl[-1] - thl[-2]))), 0.0)
        self.assertEqual(float(np.max(np.abs(qt[-1] - qt[-2]))), 0.0)

    def test_lid_flux_replaces_top_cell_sink_for_heat_and_moisture(self) -> None:
        self._assert_budget_conserved("lid_flux")
        thl, qt, _ = self._results["lid_flux"]
        # Non-zero negative lid flux produces a negative ghost-to-top-cell difference.
        self.assertLess(float(np.mean(thl[-1] - thl[-2])), -1.0e-4)
        self.assertLess(float(np.mean(qt[-1] - qt[-2])), -1.0e-7)

    def test_dirichlet_top_bc_ignores_wttop_and_wqtop(self) -> None:
        thl0, qt0, _ = self._results["dirichlet_zero"]
        thl1, qt1, _ = self._results["dirichlet_nonzero"]
        # Erroneously suppressing phi_theta_t / phi_q_t would shift the top cell by
        # ~0.2 K / ~2e-4 kg/kg; allow only FFT/reduction rounding (~1e-11).
        np.testing.assert_allclose(thl0, thl1, rtol=1.0e-11, atol=1.0e-11)
        np.testing.assert_allclose(qt0, qt1, rtol=1.0e-11, atol=1.0e-14)

    def test_fraction_zero_lid_only_runs_and_conserves_budget(self) -> None:
        self._assert_budget_conserved("fraction_zero")
        thl, qt, _ = self._results["fraction_zero"]
        self.assertLess(float(np.mean(thl[-1] - thl[-2])), -1.0e-4)
        self.assertLess(float(np.mean(qt[-1] - qt[-2])), -1.0e-7)


if __name__ == "__main__":
    unittest.main(verbosity=2)
