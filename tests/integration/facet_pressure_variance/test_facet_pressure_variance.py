#!/usr/bin/env python3
"""Verify the facet pressure variance written to ``fac.<expnr>.nc``.

``ibmwallfun`` (src/modibm.f90) accumulates ``dt``-weighted sums of the
facet-averaged pressure and of its square over each output window and writes

    pres_flc = <p^2> - <p>^2

where both averages must be normalised by the same actual window length
``tfac``. The second term used to divide one factor by the nominal interval
``dtfac`` instead, so whenever a window was longer than ``dtfac`` (the time
step does not divide ``dtfac``, or the step is larger than ``dtfac``) the
subtracted term was inflated by ``tfac/dtfac`` and the "variance" went
negative wherever the mean pressure dominates the fluctuations.

This test runs case 064 on one rank with a fixed time step that does not
divide ``dtfac``, so some windows are longer than ``dtfac``, and checks that
every facet pressure variance is non-negative in every record.

Environment:
  UDALES_BUILD            path to the u-dales executable
                          (default build/release/u-dales)
  UDALES_RUNTIME_MODULES  optional space-separated modules to load before the run
                          (empty by default; uses the inherited environment)
  MPIEXEC                 MPI launcher
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
CASE_ID = "064"
CASE_DIR = REPO_ROOT / "tests" / "cases" / CASE_ID

UDALES_BUILD = Path(os.environ.get("UDALES_BUILD", REPO_ROOT / "build" / "release" / "u-dales"))
RUNTIME_MODULES = os.environ.get("UDALES_RUNTIME_MODULES", "")

DT = 0.2        # fixed time step
DTFAC = 0.5     # nominal facet output interval; DT does not divide it
RUNTIME = 1.6   # enough for three or four output windows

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


def _write_case(run_dir: Path) -> None:
    shutil.copytree(CASE_DIR, run_dir, dirs_exist_ok=True)
    path = run_dir / f"namoptions.{CASE_ID}"
    text = path.read_text(encoding="utf-8")
    text = _set(text, "runtime", f"{RUNTIME:g}")
    text = _set(text, "dtmax", f"{DT:g}")
    text = _set(text, "ladaptive", ".false.")
    text = _set(text, "nprocx", "1")
    text = _set(text, "nprocy", "1")
    text = _set(text, "lrandomize", ".false.")
    text = _set(text, "lfielddump", ".false.")
    text = _set(text, "ltdump", ".false.")
    text = _set(text, "lxytdump", ".false.")
    text = _set(text, "lEB", ".false.")
    text = _set(text, "lwriteEBfiles", ".false.")
    text = _insert_in_group(text, "WALLS", f"lwritefac    = .true.\ndtfac        = {DTFAC:g}")
    path.write_text(text, encoding="utf-8")


class FacetPressureVariance(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise unittest.SkipTest(f"u-dales executable not found: {UDALES_BUILD}")
        cls.tmpdir = tempfile.TemporaryDirectory(prefix="udales_facet_pres_var_")
        cls.run_dir = Path(cls.tmpdir.name)
        _write_case(cls.run_dir)
        res = _run(cls.run_dir)
        if res.returncode != 0:
            raise AssertionError(f"run failed (exit {res.returncode}):\n{res.stdout}\n{res.stderr}")
        import netCDF4  # noqa: WPS433

        with netCDF4.Dataset(cls.run_dir / f"fac.{CASE_ID}.nc") as ds:
            cls.t = np.array(ds.variables["t"][:], dtype=float)
            cls.pres = np.array(ds.variables["pres"][:], dtype=float)
            cls.pres_flc = np.array(ds.variables["pres_flc"][:], dtype=float)

    @classmethod
    def tearDownClass(cls) -> None:
        cls.tmpdir.cleanup()

    def test_some_window_is_longer_than_dtfac(self) -> None:
        """The run must contain a window longer than dtfac, or the variance check is vacuous."""
        self.assertGreaterEqual(len(self.t), 2, msg=f"expected at least two facet records, got t={self.t}")
        windows = np.diff(np.concatenate(([0.0], self.t)))
        print(f"[facet pres_flc] record times={np.round(self.t, 3).tolist()} windows={np.round(windows, 3).tolist()}", flush=True)
        self.assertGreater(float(windows.max()), DTFAC * 1.05,
                           msg=f"no output window exceeds dtfac={DTFAC}: windows={windows}")

    def test_pressure_variance_is_non_negative(self) -> None:
        """<p^2> - <p>^2 over the same window with the same normalisation is never negative."""
        scale = float(np.max(self.pres_flc + self.pres**2))  # ~ max <p^2>, sets the round-off tolerance
        tol = 1e-6 * max(scale, 1.0)
        n_neg = int((self.pres_flc < -tol).sum())
        print(f"[facet pres_flc] min={self.pres_flc.min():.4e} tol={tol:.1e} negative={n_neg} of {self.pres_flc.size}", flush=True)
        self.assertEqual(n_neg, 0, msg=f"{n_neg} negative facet pressure variances (min {self.pres_flc.min():.4e})")


if __name__ == "__main__":
    unittest.main()
