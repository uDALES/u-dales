"""Facet surface energy balance closure with longwave reflections (issue #445).

Self-contained on examples/201. Before the solver runs, the fixture is changed so
the answer is known exactly:

* view factors are made exactly reciprocal (A_n F_nm = A_m F_mn) and closed
  (sum_m F_nm + svf_n = 1), so radiation can neither appear nor disappear in
  the exchange itself;
* facets are spread over three types with emissivities 0.95, 0.7 and 0.4, so
  reflected longwave is a large part of the exchange.

Two short MPI runs are made: dense view factors with every facet at T0 and
L_sky = sigma T0^4, and sparse view factors (lvfsparse) with random initial
facet temperatures. facEB/facT are then checked for:

* uniform temperature: net longwave L* = LWin - LWout is zero on every facet,
  whatever its emissivity (without reflections a facet that sees no sky
  loses (eps - eps^2) sigma T^4);
* global energy conservation: the area-weighted net longwave of all facets
  equals what they receive from the sky minus what escapes to it,
  sum A L* = sum A svf (L_sky - L_up);
* local radiosity: LWin (L_down) and LWout (L_up) of every facet agree with
  a direct solve of the radiosity system from the facet temperatures at the
  start of each energy-balance interval;
* local surface energy balance: netsw + LWin - LWout + hf + ef equals the
  conductive flux into the facet, -lambda dT/dz at the surface;
* shortwave: Kin - Kout = netsw and Kout = albedo * Kin.

facEB/facT are written in single precision, so tolerances are relative ~1e-5.
Skips when the executable or an MPI launcher is unavailable.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import f90nml
import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tests" / "integration"))
import mpi_env  # noqa: E402

FIXTURE = ROOT / "examples" / "201"
EXECUTABLE = Path(
    os.environ.get("UDALES_BUILD", ROOT / "build" / "release" / "u-dales")
).resolve()

CASE = 201
NRANKS = 2               # nprocx = 1, nprocy = 2: fits CI runners
SIGMA = 5.67e-8          # boltz in modglobal
T0 = 295.0
RUNTIME = 6.0            # dtEB = 2 s in examples/201: three EB records
NFACLYRS = 5
# facet type -> emissivity; facets are assigned round-robin
EMISSIVITY = {1: 0.95, 2: 0.7, 3: 0.4}
RTOL = 2e-5              # single-precision output


def _read_inputs():
    """Fixture view factors (Fortran vf(n, m) = from n to m), areas, types."""
    with Dataset(FIXTURE / f"vf.nc.inp.{CASE}") as ds:
        ds.set_auto_mask(False)
        # netCDF4 returns the Fortran array with dimensions reversed
        F = np.asarray(ds.variables["view factor"][:], dtype=float).T
    A = np.loadtxt(FIXTURE / f"facetarea.inp.{CASE}", skiprows=1)
    return F, A


def _reciprocal_closed(F: np.ndarray, A: np.ndarray):
    """Exactly reciprocal view factors and the sky view factors closing them."""
    G = A[:, None] * F
    G = 0.5 * (G + G.T)
    F = G / A[:, None]
    rowsum = F.sum(axis=1)
    F = F / max(1.0, rowsum.max())        # uniform scaling keeps reciprocity
    return F, 1.0 - F.sum(axis=1)


class FacetRadiationBalanceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not EXECUTABLE.is_file():
            raise unittest.SkipTest(f"uDALES executable not found: {EXECUTABLE}")
        cls.mpiexec, cls.extra_args = mpi_env.mpi_exec_and_args()
        if shutil.which(cls.mpiexec) is None:
            raise unittest.SkipTest("MPI launcher not found")
        mpi_env.preflight(NRANKS)

        F, cls.area = _read_inputs()
        cls.F, cls.svf = _reciprocal_closed(F, cls.area)
        nfcts = len(cls.area)
        cls.types = np.array([1 + n % 3 for n in range(nfcts)])
        cls.em = np.array([EMISSIVITY[t] for t in cls.types])

        factypes = np.loadtxt(FIXTURE / f"factypes.inp.{CASE}", comments="#")
        rows = {int(r[0]): r for r in factypes}
        cls.albedo = np.array([rows[t][4] for t in cls.types])
        cls.lam1 = np.array([rows[t][6 + 2 * NFACLYRS] for t in cls.types])

        cls._tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls._tmp.name)
        cls.runs = {}
        rng = np.random.default_rng(445)
        for name, sparse, tinit, skylw in (
            ("uniform_dense", False, np.full(nfcts, T0), SIGMA * T0**4),
            ("random_sparse", True, rng.uniform(270.0, 330.0, nfcts), 380.0),
        ):
            case_dir = tmp / name
            cls._build_case(case_dir, sparse=sparse, tinit=tinit, skylw=skylw)
            cls._run(case_dir)
            cls.runs[name] = cls._read_outputs(case_dir, tinit, skylw)

    @classmethod
    def tearDownClass(cls):
        tmp = getattr(cls, "_tmp", None)
        if tmp is not None:
            tmp.cleanup()

    # ----- case setup ---------------------------------------------------------

    @classmethod
    def _build_case(cls, case_dir: Path, *, sparse: bool, tinit, skylw: float):
        case_dir.mkdir(parents=True)
        skip = {f"namoptions.{CASE}", f"facets.inp.{CASE}", f"factypes.inp.{CASE}",
                f"vf.nc.inp.{CASE}", f"svf.inp.{CASE}", f"Tfacinit.inp.{CASE}",
                "config.sh", "info.txt"}
        for source in FIXTURE.iterdir():
            if source.name not in skip:
                shutil.copy(source, case_dir / source.name)

        lines = (FIXTURE / f"facets.inp.{CASE}").read_text().splitlines()
        for n, t in enumerate(cls.types):
            parts = lines[n + 1].split()
            parts[0] = str(t)
            lines[n + 1] = "  ".join(parts)
        (case_dir / f"facets.inp.{CASE}").write_text("\n".join(lines) + "\n")

        out = []
        for line in (FIXTURE / f"factypes.inp.{CASE}").read_text().splitlines():
            parts = line.split()
            if parts and not line.lstrip().startswith("#") and int(parts[0]) in EMISSIVITY:
                parts[5] = f"{EMISSIVITY[int(parts[0])]:.4f}"
                line = "  ".join(parts)
            out.append(line)
        (case_dir / f"factypes.inp.{CASE}").write_text("\n".join(out) + "\n")

        np.savetxt(case_dir / f"Tfacinit.inp.{CASE}", tinit, fmt="%.10f",
                   header="initial facet temperatures", comments="# ")
        np.savetxt(case_dir / f"svf.inp.{CASE}", cls.svf, fmt="%.17g",
                   header="sky view factors", comments="# ")

        namelist = f90nml.read(FIXTURE / f"namoptions.{CASE}")
        namelist["run"].update(runtime=RUNTIME, trestart=1.0e6)
        namelist["run"].update(nprocx=1, nprocy=NRANKS)
        output = namelist["output"]
        output.pop("tfielddump", None)
        output.update(lfielddump=False, ltdump=False, lxytdump=False, tinstantdump=1.0e6)
        eb = namelist["energybalance"]
        eb["skylw"] = skylw
        if sparse:
            i, j = np.nonzero(cls.F)
            np.savetxt(case_dir / f"vfsparse.inp.{CASE}",
                       np.column_stack([i + 1, j + 1, cls.F[i, j]]),
                       fmt=["%d", "%d", "%.17g"])
            eb["lvfsparse"] = True
            eb["nnz"] = int(len(i))
        else:
            shutil.copy(FIXTURE / f"vf.nc.inp.{CASE}", case_dir / f"vf.nc.inp.{CASE}")
            with Dataset(case_dir / f"vf.nc.inp.{CASE}", "r+") as ds:
                ds.variables["view factor"][:] = cls.F.T
            eb["lvfsparse"] = False
        namelist.write(case_dir / f"namoptions.{CASE}", force=True)

    @classmethod
    def _run(cls, case_dir: Path):
        cmd = [cls.mpiexec, *cls.extra_args.split(), "-n", str(NRANKS),
               str(EXECUTABLE), f"namoptions.{CASE}"]
        result = subprocess.run(cmd, cwd=case_dir, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, timeout=1800)
        if result.returncode != 0:
            tail = "\n".join(result.stdout.splitlines()[-30:])
            raise RuntimeError(f"solver failed in {case_dir.name}:\n{tail}")

    @staticmethod
    def _read_outputs(case_dir: Path, tinit, skylw: float) -> dict:
        out = {"skylw": skylw}
        with Dataset(case_dir / f"facEB.{CASE}.nc") as ds:
            ds.set_auto_mask(False)
            for name in ds.variables:
                if ds.variables[name].dimensions == ("time", "fct"):
                    out[name] = np.asarray(ds.variables[name][:], dtype=float)
        with Dataset(case_dir / f"facT.{CASE}.nc") as ds:
            ds.set_auto_mask(False)
            T = np.asarray(ds.variables["T"][:], dtype=float)        # (time, lyr, fct)
            out["dTdz"] = np.asarray(ds.variables["dTdz"][:], dtype=float)
        # surface temperature at the start of each EB interval
        out["Tstart"] = np.vstack([np.asarray(tinit)[None, :], T[:-1, 0, :]])
        return out

    # ----- reference radiosity -----------------------------------------------

    def _radiosity(self, Ts: np.ndarray, skylw: float):
        """Direct solve: L_up = E + (1-eps) L_down, L_down = svf L_sky + F L_up."""
        E = self.em * SIGMA * Ts**4
        R = 1.0 - self.em
        M = np.eye(len(E)) - R[:, None] * self.F
        lup = np.linalg.solve(M, E + R * self.svf * skylw)
        ldown = self.svf * skylw + self.F @ lup
        return ldown, lup

    # ----- tests ----------------------------------------------------------------

    def test_uniform_temperature_has_zero_net_longwave(self):
        run = self.runs["uniform_dense"]
        bb = SIGMA * T0**4
        lstar = run["LWin"][0] - run["LWout"][0]          # first interval: all at T0
        self.assertLess(np.abs(lstar).max(), RTOL * bb,
                        f"max |L*| = {np.abs(lstar).max():.3f} W/m2 at uniform T")
        np.testing.assert_allclose(run["LWin"][0], bb, rtol=RTOL)
        np.testing.assert_allclose(run["LWout"][0], bb, rtol=RTOL)

    def test_global_longwave_conservation(self):
        for name, run in self.runs.items():
            for k in range(run["LWin"].shape[0]):
                with self.subTest(run=name, record=k):
                    lin, lout = run["LWin"][k], run["LWout"][k]
                    surface = np.sum(self.area * (lin - lout))
                    sky = np.sum(self.area * self.svf * (run["skylw"] - lout))
                    scale = np.sum(self.area * lout)
                    self.assertLess(
                        abs(surface - sky), RTOL * scale,
                        f"sum A L* = {surface:.6g} W, sky exchange = {sky:.6g} W",
                    )

    def test_local_longwave_matches_radiosity_solution(self):
        for name, run in self.runs.items():
            for k in range(run["LWin"].shape[0]):
                with self.subTest(run=name, record=k):
                    ldown, lup = self._radiosity(run["Tstart"][k], run["skylw"])
                    np.testing.assert_allclose(run["LWin"][k], ldown, rtol=RTOL)
                    np.testing.assert_allclose(run["LWout"][k], lup, rtol=RTOL)

    def test_local_surface_energy_balance_closes(self):
        for name, run in self.runs.items():
            for k in range(run["LWin"].shape[0]):
                with self.subTest(run=name, record=k):
                    terms = [run[v][k] for v in ("netsw", "LWin", "LWout", "hf", "ef")]
                    netsw, lin, lout, hf, ef = terms
                    G = -self.lam1 * run["dTdz"][k, 0, :]   # conduction into the facet
                    residual = netsw + lin - lout + hf + ef - G
                    scale = sum(np.abs(t) for t in terms) + np.abs(G)
                    worst = int(np.argmax(np.abs(residual) / scale))
                    self.assertTrue(
                        np.all(np.abs(residual) <= RTOL * scale),
                        f"facet {worst}: residual {residual[worst]:.4g} W/m2",
                    )

    def test_shortwave_components(self):
        for name, run in self.runs.items():
            with self.subTest(run=name):
                self.assertIn("Kin", run)
                np.testing.assert_allclose(run["Kin"] - run["Kout"], run["netsw"],
                                           rtol=RTOL, atol=1e-3)
                np.testing.assert_allclose(run["Kout"], self.albedo * run["Kin"],
                                           rtol=RTOL, atol=1e-3)


if __name__ == "__main__":
    unittest.main()
