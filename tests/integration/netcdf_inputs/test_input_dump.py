"""Dump test of the solver's input arrays (issue #437, runmode TEST_DUMP_INPUTS = 1008).

For each case: take the case's text as of REF (``export_ref_case``), convert a COPY with
``bin/ud_inp2nc`` (the text is kept), run the solver at 1 rank with ``runmode = 1008`` and
compare EVERY array the solver dumped (``inputdump.<expnr>.nc``) with ``np.array_equal``
against the ``udbase_inputs.legacy`` parse of the REF text. The dump holds the solver's own
arrays, never a re-read of the files, so this proves the solver read the NetCDF correctly.

Environment (the test is skipped when no solver is given):

    UDALES_EXE         path of a built solver executable (e.g. build/gnu-debug/u-dales)
    UDALES_MPIEXEC     launcher, default "mpiexec"
    UDALES_ENV_SCRIPT  optional shell script sourced before the run (modules)

    UDALES_EXE=$PWD/build/gnu-debug/u-dales env -u PYTHONPATH tools/python/.venv/bin/python \
        -m unittest discover -s tests/integration/netcdf_inputs -p 'test_input_dump*.py'

Adding an input (Tasks 9-10): append rows to ``MAPPINGS`` below, ``(dump variable, function
(case text dir, config) -> expected array)``, and add the new variables to the solver's
``tests_dump_inputs`` (src/tests.f90), named after the Fortran array.

Transformation of the solver's arrays versus the file: ``e12prof`` of a cold start with
``loneeqn`` is clipped to ``e12min`` (5e-5) when read; ``expected_e12`` applies the same
clip, so the comparison stays exact.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2] / "tools" / "python"))
import f90nml  # noqa: E402
from bitwise import patch_namoptions  # noqa: E402
from ref import REPO_ROOT, env_cmd, export_ref_case  # noqa: E402
from udbase_inputs import legacy  # noqa: E402

E12MIN = 5.0e-5     # src/modglobal.f90 e12min


def _prof(case, cfg):
    return legacy.read_prof(case / f"prof.inp.{cfg.expnr}", cfg.ktot)


def _lscale(case, cfg):
    return legacy.read_lscale(case / f"lscale.inp.{cfg.expnr}", cfg.ktot)


def expected_e12(case, cfg):
    e12 = _prof(case, cfg)["tke"].copy()
    nml = f90nml.read(str(case / f"namoptions.{cfg.expnr}"))
    flag = lambda key: any(g.get(key, False) for g in nml.values() if isinstance(g, dict))  # noqa: E731
    # the solver clips on a cold and on a warm start, but NOT under lstratstart (modstartup.f90:464)
    if flag("loneeqn") and not flag("lstratstart") and e12.min() < E12MIN:
        e12 = np.maximum(e12, E12MIN)
    return e12


def _sv(case, cfg):
    # the solver dumps svprof(zt, nsv); netCDF4-python shows it reversed, (nsv, zt), like the legacy parse
    return legacy.read_scalar(case / f"scalar.inp.{cfg.expnr}", cfg.ktot, cfg.nsv)


# (dumped variable, expected value, only when nsv > 0)
MAPPINGS = [
    ("zf",      lambda c, g: _prof(c, g)["zt"],  False),
    ("thlprof", lambda c, g: _prof(c, g)["thl"], False),
    ("qtprof",  lambda c, g: _prof(c, g)["qt"],  False),
    ("uprof",   lambda c, g: _prof(c, g)["u"],   False),
    ("vprof",   lambda c, g: _prof(c, g)["v"],   False),
    ("e12prof", expected_e12,                    False),
    ("svprof",  _sv,                             True),
] + [(k, (lambda k: lambda c, g: _lscale(c, g)[k])(k), False)
     for k in ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar")]

# ---- IBM (IBM): the solver dumps, per grid X in u v w c, solid_X (nsolpts, 3), boundary_X
# (nbndpts, 3) and sections_X (nfctsecs, 4: facet_id, area, boundary_point_id, distance); an
# empty array or a group the solver does not read is not written.
GRIDS = "uvwc"


def _ibm_read(cfg, kind, grid):
    """Does the solver read this IBM input? (initibm: solid_u/v/w always when libm; boundary and
    sections of u/v/w when iwallmom > 1; everything of c with ltempeq/lmoist/nsv/lwritefac.)"""
    if not cfg.libm:
        return False
    if grid == "c":
        return bool(cfg.ltempeq or cfg.lmoist or cfg.nsv > 0 or cfg.lwritefac)
    return kind == "solid" or cfg.iwallmom > 1


def _ibm_expected(kind, grid):
    def fn(case, cfg):
        name = {"solid": f"solid_{grid}.txt", "boundary": f"fluid_boundary_{grid}.txt",
                "sections": f"facet_sections_{grid}.txt"}[kind]
        if kind == "sections":
            d = legacy.read_facet_sections(case / name)
            return np.column_stack([d["secfacids"], d["secareas"], d["secbndptids"], d["bnddst"]]
                                   ).astype(np.float64).reshape(-1, 4)
        return legacy.read_ijk(case / name).reshape(-1, 3)
    return fn


IBM_MAPPINGS = [(f"{kind}_{g}", kind, g, _ibm_expected(kind, g))
                for g in GRIDS for kind in ("solid", "boundary", "sections")]

# ---- vegetation (vegetation): the solver dumps pts_glob (nvegpts, 3), id_all, lad_all, cd_all, ud_all,
# dec_all, lsize_all, rs_all and, when the file has it, sveg_all, as read on rank 0.  The expected
# values are the legacy parses of the REF text: the point count is the rows of veg.inp, and a
# longer sveg.inp (tests/cases/526 has 26325 rows for 1872 points) is cut to that count, as the
# solver and the converter do.
def _veg(case, cfg):
    return legacy.read_veg(case / f"veg.inp.{cfg.expnr}")


def _veg_params(case, cfg):
    return legacy.read_veg_params(case / f"veg_params.inp.{cfg.expnr}", len(_veg(case, cfg)))


def _sveg(case, cfg):
    return legacy.read_sveg(case / f"sveg.inp.{cfg.expnr}", len(_veg(case, cfg)))


VEG_MAPPINGS = [("pts_glob", lambda c, g: _veg(c, g).reshape(-1, 3))] + \
    [(f"{p}_all" if p != "r_s" else "rs_all", (lambda p: lambda c, g: _veg_params(c, g)[p])(p))
     for p in ("id", "lad", "cd", "ud", "dec", "lsize", "r_s")] + \
    [("sveg_all", _sveg)]

# ---- time-dependent inputs (time-dependent): the solver dumps, when the switch is on, timeflux, bctfxmt,
# bctfxpt, bctfymt, bctfypt, bctfzt (time_surf) and timenudge (time_nudge), thlproft, qtproft, uproft,
# vproft (Fortran (zt, time_nudge), shown by netCDF4-python as (time_nudge, zt) like the legacy parse).
# The expected values are the legacy parses of timedepsurf.inp / timedepnudge.inp.
SURF_NAMES = ("timeflux", "bctfxmt", "bctfxpt", "bctfymt", "bctfypt", "bctfzt")
SURF_COLS = ("time", "bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz")


def _surf(case, cfg):
    return legacy.read_timedepsurf(case / f"timedepsurf.inp.{cfg.expnr}", cfg.counts["ntimedepsurf"])


def _nudge(case, cfg):
    return legacy.read_timedepnudge(case / f"timedepnudge.inp.{cfg.expnr}", cfg.counts["ntimedepnudge"], cfg.ktot)


TD_MAPPINGS = [(n, "surf", (lambda c: lambda case, cfg: _surf(case, cfg)[c])(c))
               for n, c in zip(SURF_NAMES, SURF_COLS)] + \
    [("timenudge", "nudge", lambda case, cfg: _nudge(case, cfg)["time"])] + \
    [(f"{k}proft", "nudge", (lambda k: lambda case, cfg: _nudge(case, cfg)[k])(k))
     for k in ("thl", "qt", "u", "v")]

# case ids: (case_rel, expnr)
CASES = [("tests/cases/300", "300"), ("examples/101", "101")]


def distinct_forcing(case, expnr, ktot):
    """Rewrite lscale.inp so that all nine columns and all rows differ (the committed cases have
    all-zero or nearly all-zero forcing, which could not show a swapped column)."""
    rows = ["# distinct forcing", "# z ug vg pgx pgy wfls dqtdx dqtdy dqtdt thlp"]
    for k in range(ktot):
        vals = [(c + 1) * 1.0e-3 * (1 + 0.37 * k) + 1.0e-5 * c for c in range(9)]
        rows.append(f"{k + 1.0:.1f} " + " ".join(f"{v:.9e}" for v in vals))
    (case / f"lscale.inp.{expnr}").write_text("\n".join(rows) + "\n")


def solver_exe():
    exe = os.environ.get("UDALES_EXE")
    if not exe or not Path(exe).is_file():
        raise unittest.SkipTest("set UDALES_EXE to a built solver executable to run the input dump test")
    return Path(exe)


def run_dump(case_dir, expnr, exe):
    """Run the solver at 1 rank with runmode 1008 in case_dir; return the dump's path."""
    patch_namoptions(case_dir / f"namoptions.{expnr}",
                     {"RUN": {"runmode": 1008, "nprocx": 1, "nprocy": 1}})
    script = os.environ.get("UDALES_ENV_SCRIPT")
    cmd = [*os.environ.get("UDALES_MPIEXEC", "mpiexec").split(), "-n", "1", str(exe), f"namoptions.{expnr}"]
    r = subprocess.run(env_cmd(cmd, Path(script) if script else None), cwd=str(case_dir),
                       capture_output=True, text=True, timeout=900)
    if r.returncode != 0:
        raise RuntimeError(f"solver failed ({r.returncode}):\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    return case_dir / f"inputdump.{expnr}.nc"


class InputDumpTest(unittest.TestCase):
    def check_case(self, case_rel, expnr, prepare=None, fixture=None, extra_check=None, skip=()):
        import netCDF4
        exe = solver_exe()
        with tempfile.TemporaryDirectory(prefix="udales-dump-") as tmp:
            tmp = Path(tmp)
            ref_case = export_ref_case(case_rel, tmp / "ref")      # REF text (SkipTest if no history)
            if fixture is not None:                                # overlay of the harness fixture
                for f in (HERE / "fixtures" / fixture).iterdir():
                    if f.is_file() and f.name not in ("BASE", "harness.json"):
                        shutil.copy2(f, ref_case / f.name)
            if prepare is not None:
                prepare(ref_case, expnr, legacy.load_case_config(ref_case, expnr).ktot)
            work = tmp / "work"
            shutil.copytree(ref_case, work)
            conv = subprocess.run([sys.executable, str(REPO_ROOT / "bin" / "ud_inp2nc"), "--force", str(work)],
                                  capture_output=True, text=True)
            self.assertEqual(conv.returncode, 0, conv.stdout + conv.stderr)
            self.assertTrue((work / f"udales.nc.inp.{expnr}").is_file())
            self.assertTrue((work / f"udales_forcing.nc.inp.{expnr}").is_file())
            self.assertTrue((work / f"prof.inp.{expnr}").is_file(), "the text must be kept")
            dump = run_dump(work, expnr, exe)
            cfg = legacy.load_case_config(ref_case, expnr)
            with netCDF4.Dataset(str(dump)) as ds:
                for name, fn, needs_sv in MAPPINGS:
                    if name in skip:      # overridden by the test's own check
                        continue
                    if needs_sv and cfg.nsv == 0:
                        self.assertNotIn(name, ds.variables)
                        continue
                    got = np.asarray(ds.variables[name][:])
                    want = np.asarray(fn(ref_case, cfg), dtype=np.float64)
                    self.assertEqual(got.shape, want.shape, f"{case_rel}: {name} shape")
                    self.assertTrue(np.array_equal(got, want),
                                    f"{case_rel}: {name} differs (max |d| = "
                                    f"{np.abs(got - want).max():.3e})")
                self.check_ibm(ds, ref_case, cfg, case_rel)
                self.check_veg(ds, ref_case, cfg, case_rel)
                self.check_timedep(ds, ref_case, cfg, case_rel)
                if extra_check is not None:
                    extra_check(ds, ref_case, cfg)

    def check_timedep(self, ds, ref_case, cfg, case_rel):
        for name, group, fn in TD_MAPPINGS:
            live = cfg.ltimedepsurf if group == "surf" else cfg.ltimedepnudge
            if not live:
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            self.assertIn(name, ds.variables, f"{case_rel}: {name} missing from the dump")
            got = np.asarray(ds.variables[name][:])
            want = np.asarray(fn(ref_case, cfg), dtype=np.float64)
            self.assertEqual(got.shape, want.shape, f"{case_rel}: {name} shape")
            self.assertTrue(np.array_equal(got, want), f"{case_rel}: {name} differs")

    def check_veg(self, ds, ref_case, cfg, case_rel):
        has_veg = cfg.ltrees and (ref_case / f"veg.inp.{cfg.expnr}").is_file()
        for name, fn in VEG_MAPPINGS:
            if not has_veg or (name == "sveg_all" and not (ref_case / f"sveg.inp.{cfg.expnr}").is_file()):
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            self.assertIn(name, ds.variables, f"{case_rel}: {name} missing from the dump")
            got = np.asarray(ds.variables[name][:])
            want = np.asarray(fn(ref_case, cfg))
            self.assertEqual(got.shape, want.shape, f"{case_rel}: {name} shape")
            self.assertTrue(np.array_equal(got, want), f"{case_rel}: {name} differs")

    def check_ibm(self, ds, ref_case, cfg, case_rel):
        for name, kind, grid, fn in IBM_MAPPINGS:
            want = np.asarray(fn(ref_case, cfg)) if _ibm_read(cfg, kind, grid) else None
            if want is None or want.shape[0] == 0:
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            self.assertIn(name, ds.variables, f"{case_rel}: {name} missing from the dump")
            got = np.asarray(ds.variables[name][:])
            self.assertEqual(got.shape, want.shape, f"{case_rel}: {name} shape")
            self.assertEqual(got.dtype, want.dtype if kind == "sections" else np.int32,
                             f"{case_rel}: {name} type")
            self.assertTrue(np.array_equal(got, want), f"{case_rel}: {name} differs")

    def test_cases_300(self):
        self.check_case(*CASES[0])

    def test_examples_101(self):
        self.check_case(*CASES[1])

    def test_cases_064(self):
        self.check_case("tests/cases/064", "064")

    def test_examples_001(self):
        # nsolpts_c = 0: zero-length dimensions of /ibm/c
        self.check_case("examples/001", "001")

    def test_cases_526_vegetation(self):
        # ltrees, 1872 points, stale longer sveg.inp
        self.check_case("tests/cases/526", "526")

    def test_cases_525_vegetation(self):
        # 525 has BCxm = 3 (driver inflow, which forces idriver = 2) but no driver files: periodic x
        # instead (it does not touch the vegetation)
        def no_driver(case, expnr, ktot):
            patch_namoptions(case / f"namoptions.{expnr}", {"BC": {"BCxm": 1}, "DRIVER": {"idriver": 0}})
        self.check_case("tests/cases/525", "525", prepare=no_driver)

    def test_timedep_300(self):
        # ltimedepsurf + ltimedepnudge (4 rows each), lw (text, not dumped)
        self.check_case("tests/cases/300", "300", fixture="timedep_300")

    def test_timedep_064(self):
        # ltimedepsurf (4 rows); timedepsw/lw stay text
        self.check_case("tests/cases/064", "064", fixture="timedep_064")

    def test_timedep_length_one_is_constant(self):
        self.check_length_one(0.5)

    def test_timedep_length_one_is_constant_time_zero(self):
        # time(1) = 0.0: without the special case this fails on the value (bctfxm 0.0 != 0.0125),
        # not by an out-of-range read
        self.check_length_one(0.0)

    def check_length_one(self, t0):
        """A series of length 1 is a constant (format rule).  REF's interpolation loop
        never applied a single row: it leaves t = n = 1 (or, with time(1) > timee = 0, takes t = 0
        and indexes element 0, out of range), so a length-1 case did not get the file's row; the
        solver now applies element 1.  The dump holds the fluxes and profiles AFTER the first
        timedep call: they must be the file's row."""
        surf = [t0, 0.0125, 0.0250, 0.0375, 0.0500]       # time, bctfxm, bctfxp, bctfym, bctfyp
        bctfz = 0.0625

        def prepare(case, expnr, ktot):
            nml = case / f"namoptions.{expnr}"
            patch_namoptions(nml, {"PHYSICS": {"ntimedepsurf": 1, "ntimedepnudge": 1}})
            (case / f"timedepsurf.inp.{expnr}").write_text(
                "# length-1 surface fluxes\n# time bctfxm bctfxp bctfym bctfyp bctfz\n"
                + " ".join(f"{v:.6f}" for v in surf + [bctfz]) + "\n")
            rows = ["# length-1 nudging profile", f"# {t0:.4f}"]
            for k in range(ktot):
                rows.append(f"{k + 1.0:.1f} {289.0 + 0.01 * k:.6f} {0.001 * (k + 1):.6f} "
                            f"{1.5 + 0.02 * k:.6f} {-0.5 + 0.03 * k:.6f}")
            (case / f"timedepnudge.inp.{expnr}").write_text("\n".join(rows) + "\n")

        def check(ds, ref_case, cfg):
            for name, want in zip(("bctfxm", "bctfxp", "bctfym", "bctfyp"), surf[1:]):
                self.assertEqual(ds.getncattr(name), float(f"{want:.6f}"), name)
            self.assertEqual(ds.getncattr("bctfz"), float(f"{bctfz:.6f}"), "bctfz")
            nud = _nudge(ref_case, cfg)
            for k in ("thl", "qt", "u", "v"):
                self.assertTrue(np.array_equal(np.asarray(ds.variables[f"{k}prof"][:]), nud[k][0]), f"{k}prof")
                self.assertFalse(np.array_equal(nud[k][0], _prof(ref_case, cfg)[k]), "fixture must differ from prof.inp")

        self.check_case("tests/cases/300", "300", prepare=prepare, fixture="timedep_300", extra_check=check,
                        skip=("thlprof", "qtprof", "uprof", "vprof"))  # the constant nudge profile replaces prof.inp

    def test_cases_300_distinct_forcing(self):
        self.check_case(*CASES[0], prepare=distinct_forcing)


if __name__ == "__main__":
    unittest.main()
