#!/usr/bin/env python3
"""tkestats closure and consistency checks on case 300 (and 101 for IBM).

Runs a short turbulent-ish case (randomised initial field) with ltkedump and
ltkeclosure on, then checks on the 3-D tke_t output:

* closure:  tke_sum == tke_closure and mke_sum == mke_closure at every fluid point;
* symmetry: mke_exch == -tke_prod;
* decomposition independence: 1 rank vs 2x2 ranks.

See docs/udales-tkestats.md for the method.

Environment:
  UDALES_BUILD            path to the u-dales executable
                          (default build/release/u-dales)
  UDALES_RUNTIME_MODULES  module stack loaded before the run
  MPIEXEC                 MPI launcher
  TMPDIR_PARENT           parent directory for the run directories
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
CASE_ID = 300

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
        # "|| true": Lmod returns nonzero on its harmless dependent-module warnings (HX1)
        f"if command -v module >/dev/null 2>&1; then module load {RUNTIME_MODULES} || true; fi && "
        f"export HDF5_USE_FILE_LOCKING=FALSE && "
    )


def _run(run_dir: Path, nproc: int = 1, case_id: int = CASE_ID) -> subprocess.CompletedProcess:
    mpi_env.preflight(nproc)
    mpiexec, extra_args = mpi_env.mpi_exec_and_args()
    command = (
        f"{_shell_prefix()}cd '{run_dir}' && "
        f"'{mpiexec}' {extra_args} -n {nproc} '{UDALES_BUILD}' namoptions.{case_id}"
    )
    return subprocess.run(
        ["bash", "-lc", command], cwd=REPO_ROOT, check=False, capture_output=True, text=True
    )

RUNTIME = 6.0


def _write_case(run_dir: Path, nprocx: int = 1, nprocy: int = 1, case_id: int = 300,
                runtime: float = RUNTIME) -> None:
    case_dir = REPO_ROOT / "tests" / "cases" / str(case_id)
    shutil.copytree(case_dir, run_dir, dirs_exist_ok=True)
    path = run_dir / f"namoptions.{case_id}"
    text = path.read_text(encoding="utf-8")
    # one full window must fit after tstatstart: the clock only counts from
    # tstatstart, so tstatsdump <= runtime - tstatstart - dtmax
    edits = {"runtime": f"{runtime:g}", "trestart": f"{runtime:g}",
             "nprocx": str(nprocx), "nprocy": str(nprocy),
             "tstatsdump": f"{runtime - 2.0:g}", "tsample": "0.5", "tstatstart": "1."}
    for key, value in edits.items():
        text, n = re.subn(rf"(?m)^(\s*{key}\s*=\s*).*$", lambda m: m.group(1) + value, text)
        if n == 0:
            text = re.sub(r"(?m)^&OUTPUT\s*$", f"&OUTPUT\n{key:<12} = {value}", text, count=1)
    # case 101 ships with runmode = 1004 (sparse-input test); run it as a normal cold start
    text = re.sub(r"(?m)^(\s*runmode\s*=\s*).*$", r"\g<1>1", text)
    text = re.sub(r"(?m)^(\s*l\w*dump\s*=\s*).*$", r"\g<1>.false.", text)
    text = re.sub(r"(?m)^&OUTPUT\s*$", "&OUTPUT\nltkedump     = .true.\nltkeclosure  = .true.", text, count=1)
    # randu is in &RUN (in_readnamelists.f90:68-71); lrandomize defaults to true and
    # randomize_field uses global indices, so the field is decomposition-independent
    text, n = re.subn(r"(?m)^(\s*randu\s*=\s*).*$", r"\g<1>0.3", text)
    if n == 0:
        text = re.sub(r"(?m)^&RUN\s*$", "&RUN\nrandu        = 0.3", text, count=1)
    path.write_text(text, encoding="utf-8")


def _read_tke(run_dir: Path, case_id: int = 300) -> Dict[str, np.ndarray]:
    """Concatenate the per-x-rank tke_t files along x; return the last record."""
    files = sorted(run_dir.glob(f"tke_t.*.{case_id:03d}.nc"))
    out: Dict[str, List[np.ndarray]] = {}
    for f in files:
        with Dataset(f) as ds:
            for name, var in ds.variables.items():
                if var.ndim == 4:
                    out.setdefault(name, []).append(np.ma.filled(var[-1], np.nan))
    # dims are (z, y, x) in the file; x-rank files tile x
    return {k: np.concatenate(v, axis=-1) for k, v in out.items()}


def _checks(log: str) -> Dict[str, float]:
    """TKECHECK lines printed by tkestats_dump when ltkeclosure is on (last window wins).

    The closure identities are checked in Fortran in double precision: the NetCDF
    output is single precision (define_nc uses NF90_FLOAT), far too coarse for them.
    """
    return {k: float(v) for k, v in re.findall(r"TKECHECK\s+(\S+)\s+(\S+)", log)}


class TkestatsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not UDALES_BUILD.is_file():
            raise unittest.SkipTest(f"u-dales not built: {UDALES_BUILD}")
        cls.tmp = Path(tempfile.mkdtemp(prefix="tkestats-", dir=os.environ.get("TMPDIR_PARENT")))
        cls.serial = cls.tmp / "serial"
        _write_case(cls.serial)
        proc = _run(cls.serial, nproc=1)
        if proc.returncode != 0:
            raise RuntimeError(proc.stdout[-4000:] + proc.stderr[-4000:])
        cls.f1 = _read_tke(cls.serial)
        cls.checks = _checks(proc.stdout)

    @classmethod
    def tearDownClass(cls) -> None:
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def _check(self, label: str, tol: float = 1e-10) -> None:
        self.assertIn(label, self.checks, f"no TKECHECK {label} in the log")
        self.assertLess(self.checks[label], tol, f"{label}: relative max error {self.checks[label]:.3e}")

    def _close(self, a: np.ndarray, b: np.ndarray, label: str, tol: float = 1e-5) -> None:
        """NetCDF (single precision) comparison."""
        mask = np.isfinite(a) & np.isfinite(b)
        scale = max(np.nanmax(np.abs(b)), 1e-30)
        err = np.max(np.abs(a[mask] - b[mask])) / scale
        self.assertLess(err, tol, f"{label}: relative max error {err:.3e}")

    def test_tke_closure(self) -> None:
        self._check("tke_closure")

    def test_mke_closure(self) -> None:
        self._check("mke_closure")

    def test_tke_nonnegative_and_nonzero(self) -> None:
        tke = self.f1["tke"]
        self.assertGreaterEqual(np.nanmin(tke), -1e-14)
        self.assertGreater(np.nanmax(tke), 1e-8, "no fluctuations: randu not applied?")

    def test_sgs_resampled_matches_captured(self) -> None:
        # Non-trivial: div<tau> from the tau re-sampled after subgrid must equal the
        # captured <T_SGS> on every face (same ekm, same fields). Checked in Fortran.
        self._check("sgs_resample")
        self._check("sgs_resample_v")
        self._check("sgs_resample_w")

    def test_sgs_dissipation_negative_on_average(self) -> None:
        self.assertLess(np.nanmean(self.f1["tke_sgsds"]), 0.0)

    def test_production_present(self) -> None:
        # madv+prod+ttr == adv holds by construction (ttr is the remainder), so it is
        # not tested; the pair form itself is pinned by runmode 1009.
        self.assertGreater(np.nanmax(np.abs(self.f1["tke_prod"])), 0.0)
        self.assertGreater(np.nanmax(np.abs(self.f1["tke_madv"])), 0.0)

    def test_physics_sanity(self) -> None:
        # dissipation removes energy over the volume; tke non-negative was checked above
        self.assertLess(np.nansum(self.f1["tke_sgsds"]), 0.0)
        # production takes energy from the mean flow on the whole
        self.assertGreater(np.nansum(self.f1["tke_prod"]), 0.0)

    def test_mke_exch_is_minus_production(self) -> None:
        """Holds by construction (mke_exch is defined as -tke_prod); this only guards the
        output wiring (variable names and sign), not the physics."""
        self._close(self.f1["mke_exch"], -self.f1["tke_prod"], "mke_exch vs -tke_prod")

    # mke_madv+mke_rsw == mke_adv and exch+rstr == rsw hold by construction, so they are
    # not tested. The MKE SGS split is not a tautology (ub.div<tau> from re-sampled tau vs
    # the captured ub.<T_SGS>): transport + dissipation is ub.div<tau>; mke_sgs is
    # ub.<div(tau)> -- identical because div is linear and <tau> is the average of the
    # sampled tau. Checked in Fortran at double precision.
    def test_mke_sgs_split(self) -> None:
        self._check("mke_sgs_split")

    def test_mke_madv_present(self) -> None:
        self.assertGreater(np.nanmax(np.abs(self.f1["mke_madv"])), 0.0)

    def test_xyt_matches_3d(self) -> None:
        path = self.serial / "tke_xyt.300.nc"
        with Dataset(path) as ds:
            prof = np.asarray(ds.variables["tke_prod"][-1])
        mean3d = np.nanmean(self.f1["tke_prod"], axis=(1, 2))   # case 300 has no solids
        scale = np.max(np.abs(mean3d))
        np.testing.assert_allclose(prof, mean3d, rtol=0, atol=1e-5 * scale)   # single-precision files

    def test_decomposition_independence(self) -> None:
        run = self.tmp / "xysplit"
        _write_case(run, nprocx=2, nprocy=2)
        proc = _run(run, nproc=4)
        self.assertEqual(proc.returncode, 0, proc.stdout[-4000:] + proc.stderr[-4000:])
        f4 = _read_tke(run)
        for name in ("tke", "tke_prod", "tke_ttr", "tke_sgstr", "tke_sgsds", "tke_pres", "mke_rstr"):
            self._close(f4[name], self.f1[name], f"{name} 1 vs 2x2 ranks", tol=1e-5)


class TkestatsIbmTest(unittest.TestCase):
    """Closure with immersed boundaries (case 101, 2x2 ranks): ibmwallfun, ibmnorm, masscorr..."""

    def test_tke_closure_ibm(self) -> None:
        if not UDALES_BUILD.is_file():
            self.skipTest(f"u-dales not built: {UDALES_BUILD}")
        tmp = Path(tempfile.mkdtemp(prefix="tkestats-ibm-", dir=os.environ.get("TMPDIR_PARENT")))
        try:
            run_dir = tmp / "ibm"
            _write_case(run_dir, nprocx=2, nprocy=2, case_id=101, runtime=4.0)
            proc = _run(run_dir, nproc=4, case_id=101)
            if proc.returncode != 0:
                raise RuntimeError(proc.stdout[-4000:] + proc.stderr[-4000:])
            checks = _checks(proc.stdout)
            for label in ("tke_closure", "mke_closure"):
                self.assertIn(label, checks, f"no TKECHECK {label} in the log")
                self.assertLess(checks[label], 1e-10, f"{label}: relative max error {checks[label]:.3e}")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class TkestatsDnsTest(unittest.TestCase):
    """DNS (lles = .false.): the SGS stress uses the molecular viscosity numol in
    tkestats_sample_sgs, a path the LES runs do not take."""

    @staticmethod
    def _set(path: Path, **kv: str) -> None:
        text = path.read_text(encoding="utf-8")
        for key, value in kv.items():
            text, n = re.subn(rf"(?m)^(\s*{key}\s*=\s*).*$", lambda m: m.group(1) + value, text)
            if n == 0:
                text = re.sub(r"(?m)^&RUN\s*$", f"&RUN\n{key:<12} = {value}", text, count=1)
        path.write_text(text, encoding="utf-8")

    def test_closure_dns(self) -> None:
        if not UDALES_BUILD.is_file():
            self.skipTest(f"u-dales not built: {UDALES_BUILD}")
        tmp = Path(tempfile.mkdtemp(prefix="tkestats-dns-", dir=os.environ.get("TMPDIR_PARENT")))
        try:
            # lrandomize is refused with lles = .false., so the turbulent initial field comes
            # from a short LES run (ltkedump off: only its restart file is used) that the DNS
            # warm-starts from. Without fluctuations the covariances lose all their digits.
            les = tmp / "les"
            _write_case(les, runtime=4.0)
            self._set(les / "namoptions.300", ltkedump=".false.", ltkeclosure=".false.")
            proc = _run(les, nproc=1)
            if proc.returncode != 0:
                raise RuntimeError(proc.stdout[-4000:] + proc.stderr[-4000:])
            starts = sorted(f.name for f in les.glob("initd*_000_000.300"))
            self.assertEqual(len(starts), 1, f"expected one restart file, found {starts}")
            dns = tmp / "dns"
            _write_case(dns, runtime=10.0)
            shutil.copy(les / starts[0], dns / starts[0])
            # the clock continues from the restart (t = 4): sample from t = 5 for 4 s
            self._set(dns / "namoptions.300", lles=".false.", lrandomize=".false.", lwarmstart=".true.",
                      startfile=f"'{starts[0]}'", tstatstart="5.", tstatsdump="4.")
            proc = _run(dns, nproc=1)
            if proc.returncode != 0:
                raise RuntimeError(proc.stdout[-4000:] + proc.stderr[-4000:])
            checks = _checks(proc.stdout)
            for label in ("tke_closure", "mke_closure", "sgs_resample", "sgs_resample_v",
                          "sgs_resample_w", "mke_sgs_split"):
                self.assertIn(label, checks, f"no TKECHECK {label} in the log")
                self.assertLess(checks[label], 1e-10, f"{label}: relative max error {checks[label]:.3e}")
            self.assertGreater(np.nanmax(_read_tke(dns)["tke"]), 1e-8, "DNS run has no fluctuations")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class TkestatsProfforcTest(unittest.TestCase):
    """lprofforc = .true. with lcoriol = .false.: coriolis writes up in its lprofforc branch,
    so the Coriolis term must be active or the inactive-term guard aborts the run."""

    def test_closure_profforc(self) -> None:
        if not UDALES_BUILD.is_file():
            self.skipTest(f"u-dales not built: {UDALES_BUILD}")
        tmp = Path(tempfile.mkdtemp(prefix="tkestats-profforc-", dir=os.environ.get("TMPDIR_PARENT")))
        try:
            run_dir = tmp / "profforc"
            _write_case(run_dir, runtime=4.0)
            path = run_dir / "namoptions.300"
            text = path.read_text(encoding="utf-8")
            text, n = re.subn(r"(?m)^&PHYSICS\s*$", "&PHYSICS\nlprofforc    = .true.\nlcoriol      = .false.",
                              text, count=1)
            self.assertEqual(n, 1, "no &PHYSICS group in the case namelist")
            path.write_text(text, encoding="utf-8")
            proc = _run(run_dir, nproc=1)
            self.assertEqual(proc.returncode, 0, proc.stdout[-4000:] + proc.stderr[-4000:])
            checks = _checks(proc.stdout)
            for label in ("tke_closure", "mke_closure"):
                self.assertIn(label, checks, f"no TKECHECK {label} in the log")
                self.assertLess(checks[label], 1e-10, f"{label}: relative max error {checks[label]:.3e}")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
