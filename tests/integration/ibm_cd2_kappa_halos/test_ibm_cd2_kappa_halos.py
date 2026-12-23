#!/usr/bin/env python3
"""IBM cd2 scalar correction with a kappa scalar present (item 2 of #404).

`advecc2nd_corr_conservative` and `advecc2nd_corr_liberal` in `modibm` declared
their `var`/`rhs` dummies with the `ih/jh/kh` halos.  With a kappa scalar in the
run, `modglobal` sets `ih = 1` but `ihc = 2`, and `sv0`/`svp` are allocated with
the `ihc` halos, so the explicit-shape dummies were misaligned and the cd2
correction acted on the wrong cells of the cd2 scalar.

The test runs case 101 (IBM, 2x1 ranks) for a few steps with two scalars, with
a fixed time step so that the scheme choice cannot change `dt`:

* reference: `iadv_sv = 2,2` -- both scalars cd2, `ihc = ih = 1`, always aligned;
* test:      `iadv_sv = 2,7` -- scalar 1 cd2, scalar 2 kappa, `ihc = 2 != ih`.

The scalars are independent, so scalar 1 (cd2 in both runs) must be the same in
both.  Before the fix it differed by ~1.4e-4 (max|s1| = 0.47) after 20 steps; after
the fix it is identical.  Both IBM variants are covered
(`lconservativeibm`).

Environment:
  UDALES_BUILD            path to the u-dales executable (default build/release/u-dales)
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
from typing import Dict, List

import numpy as np
from netCDF4 import Dataset

REPO_ROOT = Path(__file__).resolve().parents[3]
CASE_ID = 101
CASE_DIR = REPO_ROOT / "tests" / "cases" / str(CASE_ID)
NPROCS = 2  # nprocx = 2, nprocy = 1: fits the 3-CPU macOS CI runner (case 101 ships 2x2)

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
    return (
        f"{prefix}"
        f"if command -v module >/dev/null 2>&1; then module load {RUNTIME_MODULES}; fi && "
        f"export HDF5_USE_FILE_LOCKING=FALSE && "
    )


def _run(run_dir: Path) -> subprocess.CompletedProcess:
    mpi_env.preflight(NPROCS)
    mpiexec, extra_args = mpi_env.mpi_exec_and_args()
    command = (
        f"{_shell_prefix()}cd '{run_dir}' && "
        f"'{mpiexec}' {extra_args} -n {NPROCS} '{UDALES_BUILD}' namoptions.{CASE_ID}"
    )
    return subprocess.run(
        ["bash", "-lc", command], cwd=REPO_ROOT, check=False, capture_output=True, text=True
    )


def _write_case(run_dir: Path, iadv_sv: str, conservative: bool) -> None:
    """Case 101 with two scalars (the second one with its own line source), short fixed-dt run."""
    shutil.copytree(CASE_DIR, run_dir, dirs_exist_ok=True)

    path = run_dir / f"namoptions.{CASE_ID}"
    text = path.read_text(encoding="utf-8")
    edits = {
        "nprocy": "1",
        "runmode": "1",  # cold start (case 101 ships with the sparse-input test mode)
        "runtime": "1.",
        "trestart": "1.",
        "dtmax": "0.05",
        "ladaptive": ".false.",
        "iadv_sv": iadv_sv,
        "nsv": "2",
        "tinstantdump": "1.",
        "lxytdump": ".false.",
        "fieldvars": "'th,s1,s2'",
    }
    for key, value in edits.items():
        text, n = re.subn(rf"(?m)^(\s*{key}\s*=\s*).*$", lambda m: m.group(1) + value, text)
        if n != 1:
            raise RuntimeError(f"expected exactly one '{key}' setting in namoptions.{CASE_ID}, found {n}")
    text, n = re.subn(r"(?m)^(\s*ltempeq\s*=\s*).*$",
                      rf"\g<1>.true.\nlconservativeibm = {'.true.' if conservative else '.false.'}", text)
    if n != 1:
        raise RuntimeError("expected exactly one ltempeq setting in the &PHYSICS group")
    path.write_text(text, encoding="utf-8")

    # Second scalar: zero profile, same line source as scalar 1 with twice the strength.
    scalar = run_dir / f"scalar.inp.{CASE_ID}"
    lines = scalar.read_text(encoding="utf-8").splitlines()
    scalar.write_text(
        "\n".join(l if l.startswith("#") else l.rstrip() + "  0.0" for l in lines) + "\n", encoding="utf-8")
    src1 = (run_dir / f"scalarsourcel.inp.1.{CASE_ID}").read_text(encoding="utf-8").splitlines()
    src2 = []
    for line in src1:
        cols = line.split()
        if line.startswith("#") or len(cols) < 8:
            src2.append(line)
        else:
            cols[6] = "2.0"
            src2.append("  ".join(cols))
    (run_dir / f"scalarsourcel.inp.2.{CASE_ID}").write_text("\n".join(src2) + "\n", encoding="utf-8")


def _last_field(run_dir: Path, name: str) -> List[np.ndarray]:
    """The last stored time of `name` from every fielddump file (one per x-rank)."""
    files = sorted(run_dir.glob(f"ins_field.*.{CASE_ID}.nc"))
    if len(files) != 2:
        raise RuntimeError(f"expected two fielddump files in {run_dir}, found {len(files)}")
    out = []
    for f in files:
        with Dataset(f) as ds:
            out.append(np.asarray(ds[name][:])[-1])
    return out


class IbmCd2KappaHalos(unittest.TestCase):
    _fields: Dict[tuple, Dict[str, List[np.ndarray]]] = {}

    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise RuntimeError(f"u-dales executable not found at {UDALES_BUILD}")
        cls._tmp = tempfile.TemporaryDirectory(prefix="udales-ibm-cd2-kappa-")
        cls._root = Path(cls._tmp.name)

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def _run_case(self, iadv_sv: str, conservative: bool) -> Dict[str, List[np.ndarray]]:
        key = (iadv_sv, conservative)
        if key not in self._fields:
            run_dir = self._root / f"sv{iadv_sv.replace(',', '')}-{'cons' if conservative else 'lib'}"
            _write_case(run_dir, iadv_sv, conservative)
            done = _run(run_dir)
            if done.returncode != 0:
                tail = "\n".join((done.stdout or "").strip().splitlines()[-40:])
                self.fail(f"iadv_sv = {iadv_sv} exited {done.returncode}\n{tail}")
            self._fields[key] = {n: _last_field(run_dir, n) for n in ("s1", "s2")}
        return self._fields[key]

    def _check(self, conservative: bool) -> None:
        ref = self._run_case("2,2", conservative)["s1"]
        test = self._run_case("2,7", conservative)["s1"]
        scale = max(float(np.abs(x).max()) for x in ref)
        self.assertGreater(scale, 0.1, "scalar 1 stayed empty: the test does not exercise the correction")
        diff = max(float(np.abs(a - b).max()) for a, b in zip(ref, test))
        print(f"[lconservativeibm={conservative}] max|s1(cd2,kappa) - s1(cd2,cd2)| = {diff:.3e} "
              f"(max|s1| = {scale:.3e})", flush=True)
        self.assertLessEqual(
            diff, 1.0e-9 * scale,
            f"cd2 scalar differs by {diff:.3e} when another scalar uses kappa (ihc != ih): "
            f"the IBM cd2 correction is misaligned with the sv0/svp halos",
        )

    def test_conservative_ibm(self) -> None:
        self._check(True)

    def test_liberal_ibm(self) -> None:
        self._check(False)


if __name__ == "__main__":
    unittest.main()
