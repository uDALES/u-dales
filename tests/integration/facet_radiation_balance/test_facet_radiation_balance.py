"""Facet surface energy balance closure with longwave reflections (issue #445).

Self-contained on examples/201. Before the solver runs, the fixture is changed so
the answer is known exactly:

* view factors are made exactly reciprocal (A_n F_nm = A_m F_mn) and closed
  (sum_m F_nm + svf_n = 1), so radiation can neither appear nor disappear in
  the exchange itself;
* facets are spread over three types with emissivities 0.95, 0.7 and 0.4, so
  reflected longwave is a large part of the exchange; every 50th facet is a
  pure reflector (emissivity 0) and every 50th (offset 25) has no energy
  balance (type < -100: fixed temperature, still part of the exchange).

Three short MPI runs are made, all with sparse view factors: every facet at T0
and L_sky = sigma T0^4; random initial facet temperatures; and random
temperatures with heat capacities divided by 3000 and dtEB = 2 s, 1.4-1.8
thermal relaxation times of the outer layer (as dtEB = 600 s on a light layer
with C d = 17.5 kJ/m2K), an interval the limit of #446 cut to half a relaxation
time. Much larger ratios are unstable: the sensible heat flux from the LES is
explicit, and it is the larger part of the surface exchange.

The facet column is backward Euler with the facet's own emission linearised
about the temperature T_n at the start of the interval, so a facet loses
dL = 4 eps sigma T_n^3 (T_n+1 - T_n) more than the others receive (issue #457).
LWout is what the facet lost: L_up sent to the others is LWout - dL. facEB/facT
are checked for:

* uniform temperature: net longwave at T_n, LWin - (LWout - dL), is zero on
  every facet, whatever its emissivity;
* global longwave budget: sum A (LWin - LWout) equals the exchange with the
  sky, sum A svf (L_sky - L_up), to round-off once dL is accounted for, and to
  within sum A |dL| without it;
* local radiosity: LWin (L_down) and L_up of every facet agree with a direct
  solve of the radiosity system from the facet temperatures at the start of each
  interval, within the convergence criterion of the facet radiation exchange
  (0.1 W/m2 + 0.1 %);
* large dtEB: the interval is dtEB, not shortened, the log has a warning, and the lightweight facets
  stay bounded and settle;
* surface flux output consistency: netsw + LWin - LWout + hf + ef equals
  the conductive flux into the facet, -lambda dT/dz at the surface;
* column heat storage: between records, the storage the facet column scheme
  conserves changes by the conduction through the surface minus that through
  the inner boundary, so no heat is lost inside the wall;
* facets of type < -100 keep their temperature;
* shortwave: Kin - Kout = netsw and Kout = albedo * Kin;
* start-up aborts: dense view factors (lvfsparse = .false., or only vf.nc.inp
  present) and an nnz that does not match vfsparse.inp.

facEB/facT are written in single precision (relative ~1e-5 on top of the
convergence criterion).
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
EMISSIVITY = {1: 0.95, 2: 0.7, 3: 0.4, 5: 0.0, -102: 0.85}
# types not in the fixture, copied from fixture type 1 (z0 etc. unchanged)
NEW_TYPES = {5: 1, -102: 1}
RTOL = 2e-5              # single-precision output
# convergence criterion of the facet radiation exchange (modEB rad_rtol/rad_atol)
RAD_RTOL = 1e-3
RAD_ATOL = 0.1           # W/m2
CSCALE_LIGHT = 1.0 / 3000.0
DTEB_LIGHT = 2.0
HC_NOMINAL = 20.0         # W/m2K, for the relaxation time of the outer layer


def _read_inputs():
    """Fixture view factors (F[n, m] = from n to m) and areas."""
    A = np.loadtxt(FIXTURE / f"facetarea.inp.{CASE}", skiprows=1)
    ijv = np.loadtxt(FIXTURE / f"vfsparse.inp.{CASE}")
    F = np.zeros((len(A), len(A)))
    F[ijv[:, 0].astype(int) - 1, ijv[:, 1].astype(int) - 1] = ijv[:, 2]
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
        types = [1 + n % 3 for n in range(nfcts)]
        for n in range(nfcts):
            if n % 50 == 0:
                types[n] = 5
            elif n % 50 == 25:
                types[n] = -102
        cls.types = np.array(types)
        cls.em = np.array([EMISSIVITY[t] for t in cls.types])
        cls.seb = cls.types > -100           # facets with an energy balance

        factypes = np.loadtxt(FIXTURE / f"factypes.inp.{CASE}", comments="#")
        rows = {int(r[0]): r for r in factypes}
        for new, src in NEW_TYPES.items():
            rows[new] = rows[src].copy()
            rows[new][0] = new
        cls.rows = rows
        cls.albedo = np.array([rows[t][4] for t in cls.types])
        cls.lam1 = np.array([rows[t][6 + 2 * NFACLYRS] for t in cls.types])

        cls._tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls._tmp.name)
        cls.runs = {}
        rng = np.random.default_rng(445)
        for name, tinit, skylw, cscale, dteb in (
            ("uniform", np.full(nfcts, T0), SIGMA * T0**4, 1.0, None),
            ("random", rng.uniform(270.0, 330.0, nfcts), 380.0, 1.0, None),
            ("lightweight", rng.uniform(285.0, 315.0, nfcts), 380.0,
             CSCALE_LIGHT, DTEB_LIGHT),
        ):
            case_dir = tmp / name
            cls._build_case(case_dir, tinit=tinit, skylw=skylw,
                            cscale=cscale, dteb=dteb,
                            runtime=RUNTIME if dteb is None else 5 * dteb)
            log = cls._run(case_dir)
            cls.runs[name] = cls._read_outputs(case_dir, tinit, skylw)
            cls.runs[name].update(cscale=cscale, dteb=dteb, log=log)

    @classmethod
    def tearDownClass(cls):
        tmp = getattr(cls, "_tmp", None)
        if tmp is not None:
            tmp.cleanup()

    # ----- case setup ---------------------------------------------------------

    @classmethod
    def _build_case(cls, case_dir: Path, *, tinit, skylw: float,
                    cscale: float = 1.0, dteb=None, runtime=RUNTIME):
        case_dir.mkdir(parents=True)
        skip = {f"namoptions.{CASE}", f"facets.inp.{CASE}", f"factypes.inp.{CASE}",
                f"vfsparse.inp.{CASE}", f"svf.inp.{CASE}", f"Tfacinit.inp.{CASE}",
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

        out, source_rows = [], {}
        for line in (FIXTURE / f"factypes.inp.{CASE}").read_text().splitlines():
            parts = line.split()
            if parts and not line.lstrip().startswith("#"):
                source_rows[int(parts[0])] = list(parts)
                if int(parts[0]) in EMISSIVITY:
                    parts[5] = f"{EMISSIVITY[int(parts[0])]:.4f}"
                    cls._scale_capacity(parts, cscale)
                    line = "  ".join(parts)
            out.append(line)
        for new, src in NEW_TYPES.items():
            parts = list(source_rows[src])
            parts[0] = str(new)
            parts[5] = f"{EMISSIVITY[new]:.4f}"
            cls._scale_capacity(parts, cscale)
            out.append("  ".join(parts))
        (case_dir / f"factypes.inp.{CASE}").write_text("\n".join(out) + "\n")

        np.savetxt(case_dir / f"Tfacinit.inp.{CASE}", tinit, fmt="%.10f",
                   header="initial facet temperatures", comments="# ")
        np.savetxt(case_dir / f"svf.inp.{CASE}", cls.svf, fmt="%.17g",
                   header="sky view factors", comments="# ")

        namelist = f90nml.read(FIXTURE / f"namoptions.{CASE}")
        namelist["run"].update(runtime=runtime, trestart=1.0e6)
        namelist["run"].update(nprocx=1, nprocy=NRANKS)
        output = namelist["output"]
        output.pop("tfielddump", None)
        output.update(lfielddump=False, ltdump=False, lxytdump=False, tinstantdump=1.0e6)
        eb = namelist["energybalance"]
        eb["skylw"] = skylw
        if dteb is not None:
            eb["dteb"] = dteb
        i, j = np.nonzero(cls.F)
        np.savetxt(case_dir / f"vfsparse.inp.{CASE}",
                   np.column_stack([i + 1, j + 1, cls.F[i, j]]),
                   fmt=["%d", "%d", "%.17g"])
        eb["lvfsparse"] = True
        eb["nnz"] = int(len(i))
        namelist.write(case_dir / f"namoptions.{CASE}", force=True)

    @staticmethod
    def _scale_capacity(parts, cscale):
        for col in range(6 + NFACLYRS, 6 + 2 * NFACLYRS):
            parts[col] = f"{float(parts[col]) * cscale:.17g}"

    @classmethod
    def _launch(cls, case_dir: Path):
        cmd = [cls.mpiexec, *cls.extra_args.split(), "-n", str(NRANKS),
               str(EXECUTABLE), f"namoptions.{CASE}"]
        return subprocess.run(cmd, cwd=case_dir, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, timeout=1800)

    @classmethod
    def _run(cls, case_dir: Path):
        result = cls._launch(case_dir)
        if result.returncode != 0:
            tail = "\n".join(result.stdout.splitlines()[-30:])
            raise RuntimeError(f"solver failed in {case_dir.name}:\n{tail}")
        return result.stdout

    @staticmethod
    def _read_outputs(case_dir: Path, tinit, skylw: float) -> dict:
        out = {"skylw": skylw}
        with Dataset(case_dir / f"facEB.{CASE}.nc") as ds:
            ds.set_auto_mask(False)
            out["convention"] = getattr(ds, "radiation_convention", None)
            out["t"] = np.asarray(ds.variables["t"][:], dtype=float)
            for name in ds.variables:
                if ds.variables[name].dimensions == ("time", "fct"):
                    out[name] = np.asarray(ds.variables[name][:], dtype=float)
        with Dataset(case_dir / f"facT.{CASE}.nc") as ds:
            ds.set_auto_mask(False)
            T = np.asarray(ds.variables["T"][:], dtype=float)        # (time, lyr, fct)
            out["T"] = T
            out["dTdz"] = np.asarray(ds.variables["dTdz"][:], dtype=float)
        # surface temperature at the start of each EB interval
        out["Tstart"] = np.vstack([np.asarray(tinit)[None, :], T[:-1, 0, :]])
        return out

    def _extra_loss(self, run: dict) -> np.ndarray:
        """dL = 4 eps sigma T_n^3 (T_n+1 - T_n) per record and facet (0 without EB)."""
        Tn = run["Tstart"]
        return 4.0 * self.em * SIGMA * Tn**3 * (run["T"][:, 0, :] - Tn)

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
        run = self.runs["uniform"]
        bb = SIGMA * T0**4
        lup = run["LWout"] - self._extra_loss(run)
        lstar = run["LWin"][0] - lup[0]                   # first interval: all at T0
        # L* = eps (L_down - bb) + (1 - eps) (L_down - L_down of the previous
        # pass): each term within the criterion, so L* is too
        tol = RAD_ATOL + RAD_RTOL * bb + RTOL * bb
        self.assertTrue(np.all(np.abs(lstar) <= tol),
                        f"max |L*| = {np.abs(lstar).max():.3f} W/m2 at uniform T")
        np.testing.assert_allclose(run["LWin"][0], bb, rtol=RAD_RTOL + RTOL, atol=RAD_ATOL)
        np.testing.assert_allclose(lup[0], bb, rtol=RAD_RTOL + RTOL, atol=RAD_ATOL)

    def test_global_longwave_conservation(self):
        for name, run in self.runs.items():
            extra = self._extra_loss(run)
            for k in range(run["LWin"].shape[0]):
                with self.subTest(run=name, record=k):
                    lin, lout = run["LWin"][k], run["LWout"][k]
                    lup = lout - extra[k]
                    surface = np.sum(self.area * (lin - lout))
                    sky = np.sum(self.area * self.svf * (run["skylw"] - lup))
                    # the imbalance is what the facets lost beyond what they sent,
                    # so the budget including it closes to single precision
                    # (dL from single-precision T: 4 eps sigma T^4 * 2^-23),
                    # independently of the convergence criterion
                    tol = RTOL * np.sum(self.area * (lin + lout))
                    imbalance = np.sum(self.area * extra[k])
                    self.assertLess(
                        abs(surface + imbalance - sky), tol,
                        f"sum A L* = {surface:.6g} W, sky exchange = {sky:.6g} W, "
                        f"linearised emission {imbalance:.6g} W",
                    )
                    self.assertLess(abs(surface - sky),
                                    np.sum(self.area * np.abs(extra[k])) + tol)

    def test_local_longwave_matches_radiosity_solution(self):
        for name, run in self.runs.items():
            sent = run["LWout"] - self._extra_loss(run)
            for k in range(run["LWin"].shape[0]):
                with self.subTest(run=name, record=k):
                    ldown, lup = self._radiosity(run["Tstart"][k], run["skylw"])
                    np.testing.assert_allclose(run["LWin"][k], ldown,
                                               rtol=RAD_RTOL + RTOL, atol=RAD_ATOL)
                    np.testing.assert_allclose(sent[k], lup,
                                               rtol=RAD_RTOL + RTOL, atol=RAD_ATOL)

    def test_surface_flux_output_is_consistent(self):
        # facEB holds exactly the fluxes the column solve was given:
        # -lambda dT/dz at the surface (facT) equals their sum.
        for name, run in self.runs.items():
            for k in range(run["LWin"].shape[0]):
                with self.subTest(run=name, record=k):
                    terms = [run[v][k][self.seb] for v in ("netsw", "LWin", "LWout", "hf", "ef")]
                    netsw, lin, lout, hf, ef = terms
                    G = -self.lam1[self.seb] * run["dTdz"][k, 0, self.seb]
                    residual = netsw + lin - lout + hf + ef - G
                    scale = sum(np.abs(t) for t in terms) + np.abs(G)
                    worst = int(np.argmax(np.abs(residual) / scale))
                    self.assertTrue(
                        np.all(np.abs(residual) <= RTOL * scale),
                        f"facet {worst}: residual {residual[worst]:.4g} W/m2",
                    )

    def _column(self, facet_type, cscale=1.0):
        """Storage weights and interface conductivities of the column scheme.

        Mirrors modEB/initfac: the heat the scheme conserves is
        E = sum over the layer rows of F T, F = C + D A^-1 B, and
        F (T_new - T_old) = dt E_m T'_new sums to
        dt (lam_{N+1} T'_{N+1} - lam_1 T'_1).
        """
        row = self.rows[facet_type]
        N = NFACLYRS
        d = row[6:6 + N]
        C = row[6 + N:6 + 2 * N] * cscale
        lcol = row[6 + 2 * N:6 + 3 * N]
        lam = np.empty(N + 1)
        lam[0] = lcol[0]
        lam[1:N] = 0.5 * (lcol[:-1] + lcol[1:])
        lam[N] = lam[N - 1]
        A = np.zeros((N + 1, N + 1))
        B = np.zeros((N + 1, N + 1))
        Cm = np.zeros((N + 1, N + 1))
        D = np.zeros((N + 1, N + 1))
        A[0, 0] = 1.0
        for j in range(N):
            A[j + 1, j] = A[j + 1, j + 1] = 0.5
            B[j + 1, j] = -1.0 / d[j]
            B[j + 1, j + 1] = 1.0 / d[j]
            Cm[j, j] = Cm[j, j + 1] = C[j] * d[j] / 2.0
            D[j, j] = C[j] * d[j] ** 2 / 12.0
            D[j, j + 1] = -D[j, j]
        F = Cm + D @ np.linalg.solve(A, B)
        return F[:N], lam

    def test_column_heat_storage_is_conserved(self):
        for name, run in self.runs.items():
            for k in range(1, run["T"].shape[0]):
                with self.subTest(run=name, record=k):
                    dt = run["t"][k] - run["t"][k - 1]
                    worst = 0.0
                    for ftype in np.unique(self.types[self.seb]):
                        F, lam = self._column(ftype, run["cscale"])
                        idx = np.flatnonzero(self.types == ftype)
                        Tn, To = run["T"][k][:, idx], run["T"][k - 1][:, idx]
                        Tp = run["dTdz"][k][:, idx]
                        storage = (F @ (Tn - To)).sum(axis=0)
                        conduction = dt * (lam[-1] * Tp[-1] - lam[0] * Tp[0])
                        # single-precision T and dT/dz: worst-case rounding of the
                        # stored values (half an ulp)
                        eps32 = 2.0 ** -24
                        noise = (np.abs(F) @ (np.abs(Tn) + np.abs(To))).sum(axis=0) * eps32 \
                            + dt * (lam[-1] * np.abs(Tp[-1]) + lam[0] * np.abs(Tp[0])) * eps32
                        ratio = np.abs(storage - conduction) / noise
                        worst = max(worst, float(ratio.max()))
                        self.assertTrue(
                            np.all(ratio <= 1.0),
                            f"type {ftype}: storage change {storage[ratio.argmax()]:.6g} J/m2 vs "
                            f"conduction {conduction[ratio.argmax()]:.6g} J/m2",
                        )

    def test_longwave_solve_converges_within_iteration_cap(self):
        # calclw warns (and continues) if 100 iterations are not enough
        for name, run in self.runs.items():
            with self.subTest(run=name):
                self.assertNotIn("radiosity not converged", run["log"])

    def test_large_interval_is_stable_and_not_shortened(self):
        run = self.runs["lightweight"]
        C1 = np.array([self.rows[t][6 + NFACLYRS] for t in self.types[self.seb]]) * run["cscale"]
        d1 = np.array([self.rows[t][6] for t in self.types[self.seb]])
        tau = C1 * d1 / (2.0 * (4.0 * self.em[self.seb] * SIGMA * T0**3 + HC_NOMINAL))
        self.assertGreater(run["dteb"], tau.max())     # #446 limited it to 0.5 tau.min()
        # the EB runs at the first LES step past the next EB time, t + dtEB
        # rounded to a whole second, so never earlier than dtEB - 0.5 s
        interval = np.diff(np.concatenate([[0.0], run["t"]]))
        self.assertGreaterEqual(len(run["t"]), 4)
        self.assertTrue(np.all(interval >= run["dteb"] - 0.5 - 1e-6), f"{interval}")
        T = run["T"][:, 0, self.seb]
        self.assertTrue(np.isfinite(T).all())
        self.assertGreater(T.min(), 280.0)            # initial range 285-315 K, bldT = 301 K
        self.assertLess(T.max(), 340.0)
        # settles instead of oscillating with growing amplitude
        change = np.abs(np.diff(np.vstack([run["Tstart"][:1, self.seb], T]), axis=0)).max(axis=1)
        self.assertLess(change[-1], 0.5 * change[0], f"largest change per interval {change}")

    def test_warns_when_interval_exceeds_relaxation_time(self):
        for name, run in self.runs.items():
            with self.subTest(run=name):
                warned = "exceeds the thermal relaxation time of the outer layer on" in run["log"]
                self.assertEqual(warned, name == "lightweight")
        self.assertIn(f"on {self.seb.sum()} facets", self.runs["lightweight"]["log"])

    def _abort_log(self, name, *, namelist_changes, dense=False) -> str:
        case_dir = Path(self._tmp.name) / name
        self._build_case(case_dir, tinit=np.full(len(self.area), T0), skylw=380.0)
        if dense:
            (case_dir / f"vfsparse.inp.{CASE}").unlink()
            (case_dir / f"vf.nc.inp.{CASE}").write_bytes(b"")
        path = case_dir / f"namoptions.{CASE}"
        namelist = f90nml.read(path)
        namelist["energybalance"].update(namelist_changes)
        namelist.write(path, force=True)
        result = self._launch(case_dir)
        self.assertNotEqual(result.returncode, 0, result.stdout[-2000:])
        self.assertFalse((case_dir / f"facEB.{CASE}.nc").exists())
        return result.stdout

    def test_dense_view_factors_abort(self):
        for name, changes, dense in (("abort_key", {"lvfsparse": False}, False),
                                     ("abort_file", {}, True)):
            with self.subTest(case=name):
                log = self._abort_log(name, namelist_changes=changes, dense=dense)
                self.assertIn("no longer supported", log)
                self.assertIn(f"vfsparse.inp.{CASE}", log)
                self.assertIn("udprep.convert_view_factors", log)
                self.assertIn("lvfsparse = .true.", log)

    def test_wrong_nnz_aborts(self):
        nnz = int(np.count_nonzero(self.F))
        log = self._abort_log("abort_nnz", namelist_changes={"nnz": 0})
        self.assertIn(f"nnz = 0 in &ENERGYBALANCE, but vfsparse.inp.{CASE} has {nnz} entries", log)

    def test_facets_without_energy_balance_keep_their_temperature(self):
        skipped = ~self.seb
        self.assertTrue(skipped.any())
        for name, run in self.runs.items():
            with self.subTest(run=name):
                T = run["T"][:, :, skipped]
                np.testing.assert_array_equal(T, np.broadcast_to(T[:1], T.shape))

    def test_file_records_radiation_convention(self):
        for name, run in self.runs.items():
            with self.subTest(run=name):
                self.assertEqual(run["convention"], "Kdown_Kup_Ldown_Lup")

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
