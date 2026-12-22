#!/usr/bin/env python3
"""Verify the startup check on ``kslice`` versus the receptor heights.

With ``ltkslicedump = .true.`` and ``ltdump = .false.`` the planes
``kslice(1:nkslice)`` are the only record of the scalar fields. The solver
interpolates the wind speed ``ws_local`` at the receptor heights itself, but
temperature, humidity and pressure at those heights are reconstructed
afterwards from the two scalar levels bracketing each height (one level when
the height coincides with a scalar level). ``stats_check_kslice_receptor_levels``
(src/out_stats.f90) stops the run before time stepping when a required level
is missing from ``kslice``.

This test runs case 064 (``dz = 1 m``, scalar levels at 0.5, 1.5, 2.5, ... m)
on a single rank:

1. ``receptor_height = 1.1`` with ``kslice = 5``: the run stops and names the
   missing levels k = 1 and 2.
2. ``receptor_height = 1.1`` with ``kslice = 1, 2, 5``: the run completes and
   ``stats_tkslice`` holds the three planes.
3. ``receptor_heights = 1.1, 2.5`` with ``kslice = 1, 2``: the run stops and
   names level k = 3 for the 2.5 m height (exact match, single level).
4. ``receptor_height = 2.5`` with ``kslice = 3``: the run completes.
5. ``receptor_height = 1.1`` with ``kslice = 5`` and ``ltdump = .true.``: the
   run completes because the full 3-D statistics hold every level.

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
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from typing import List, Optional

REPO_ROOT = Path(__file__).resolve().parents[3]
CASE_ID = "064"
CASE_DIR = REPO_ROOT / "tests" / "cases" / CASE_ID

UDALES_BUILD = Path(os.environ.get("UDALES_BUILD", REPO_ROOT / "build" / "release" / "u-dales"))
RUNTIME_MODULES = os.environ.get(
    "UDALES_RUNTIME_MODULES",
    "intel/2021a netCDF/4.8.0-iimpi-2021a netCDF-Fortran/4.5.3-iimpi-2021a "
    "FFTW/3.3.9-intel-2021a",
)

RUNTIME = 1.0
TSTATSDUMP = 0.5  # must be < RUNTIME for a time-averaged record to be written
DT = 0.5

sys.path.insert(0, str(REPO_ROOT / "tests" / "integration"))
import mpi_env  # noqa: E402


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
    kslice: List[int],
    receptor_height: float,
    receptor_heights: Optional[List[float]] = None,
    ltdump: bool = False,
) -> None:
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
    text = _set(text, "ltdump", ".true." if ltdump else ".false.")
    text = _set(text, "lxytdump", ".false.")
    text = _set(text, "tsample", f"{DT:g}")
    text = _set(text, "tstatsdump", f"{TSTATSDUMP:g}")
    text = _set(text, "lEB", ".false.")
    text = _set(text, "lwriteEBfiles", ".false.")

    extra = (
        "ltkslicedump = .true.\n"
        f"nkslice      = {len(kslice)}\n"
        f"kslice       = {', '.join(str(k) for k in kslice)}\n"
        f"receptor_height = {receptor_height:g}"
    )
    if receptor_heights is not None:
        extra += (
            f"\nnreceptor_heights = {len(receptor_heights)}\n"
            f"receptor_heights  = {', '.join(f'{h:g}' for h in receptor_heights)}"
        )
    text = _insert_in_group(text, "OUTPUT", extra)
    path.write_text(text, encoding="utf-8")


class KsliceReceptorLevels(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise RuntimeError(f"u-dales executable not found at {UDALES_BUILD}")
        cls._tmp = tempfile.TemporaryDirectory(prefix="udales-kslice-receptor-")
        cls._root = Path(cls._tmp.name)

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def _run_scenario(self, name: str, **kwargs) -> subprocess.CompletedProcess:
        run_dir = self._root / name
        _write_case(run_dir, **kwargs)
        done = _run(run_dir)
        done.run_dir = run_dir  # type: ignore[attr-defined]
        return done

    def _assert_completed(self, done: subprocess.CompletedProcess) -> None:
        tail = "\n".join((done.stdout or "").strip().splitlines()[-40:])
        self.assertEqual(done.returncode, 0, f"{tail}\n{(done.stderr or '')[-2000:]}")

    def _assert_stopped(self, done: subprocess.CompletedProcess, *fragments: str) -> None:
        self.assertNotEqual(done.returncode, 0, "run should have stopped at startup")
        output = (done.stdout or "") + (done.stderr or "")
        for fragment in fragments:
            self.assertIn(fragment, output)
        self.assertFalse(list(done.run_dir.glob(f"stats_tkslice.*.{CASE_ID}.nc")))  # type: ignore[attr-defined]

    def test_missing_bracket_levels_stop_the_run(self) -> None:
        done = self._run_scenario("missing_pair", kslice=[5], receptor_height=1.1)
        self._assert_stopped(done, "needs scalar levels k = 1 and 2 in kslice",
                             "kslice must contain the scalar levels bracketing every receptor height")

    def test_bracket_levels_present_run_completes(self) -> None:
        done = self._run_scenario("complete_pair", kslice=[1, 2, 5], receptor_height=1.1)
        self._assert_completed(done)
        files = sorted(done.run_dir.glob(f"stats_tkslice.*.{CASE_ID}.nc"))  # type: ignore[attr-defined]
        self.assertEqual(len(files), 1)
        try:
            from netCDF4 import Dataset
        except ImportError:  # pragma: no cover - optional dependency
            self.skipTest("netCDF4 not available to inspect stats_tkslice")
        with Dataset(files[0]) as ds:
            self.assertEqual(ds["tha"].shape[1], 3)
            self.assertIn("ws_local", ds.variables)

    def test_exact_level_missing_for_second_height(self) -> None:
        done = self._run_scenario("missing_exact", kslice=[1, 2], receptor_height=1.1,
                                  receptor_heights=[1.1, 2.5])
        self._assert_stopped(done, "needs scalar level k = 3 in kslice")
        self.assertNotIn("needs scalar levels k = 1 and 2", (done.stdout or "") + (done.stderr or ""))

    def test_exact_level_present_run_completes(self) -> None:
        done = self._run_scenario("exact_present", kslice=[3], receptor_height=2.5)
        self._assert_completed(done)

    def test_check_skipped_with_full_statistics(self) -> None:
        done = self._run_scenario("ltdump_on", kslice=[5], receptor_height=1.1, ltdump=True)
        self._assert_completed(done)


if __name__ == "__main__":
    unittest.main(verbosity=2)
