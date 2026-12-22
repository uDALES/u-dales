"""Dump test of the solver's input arrays (issue #437, runmode TEST_DUMP_INPUTS = 1008).

Self-contained at HEAD: for each case the committed case is copied, the solver runs at 1 rank
with ``runmode = 1008`` and EVERY array it dumped (``inputdump.<expnr>.nc``) is compared with
``np.array_equal`` against the same variable read from the NetCDF input files the solver was
given (``udbase_inputs.ncio.read_input_file``). The dump holds the solver's own arrays, never a
re-read of the files, so this proves that the solver reads exactly what the files hold. Nothing
here depends on the text-era history (no REF export, no converter, no legacy text of a case), so
updating a committed case does not break the test.

Where the committed data cannot show a wrong read (profiles constant in z, all-zero forcing, no
time-dependent series), a test edits the staged copy's arrays with ``ncinputs.restage_inputs``
(distinct values in every row and column) and patches its namoptions; the series of the
``fixtures/`` overlays are parsed from their text with ``udbase_inputs.legacy`` and written as
NetCDF the same way.

Environment (the test is skipped when no solver is given):

    UDALES_EXE         path of a built solver executable (e.g. build/gnu-debug/u-dales)
    UDALES_MPIEXEC     launcher, default "mpiexec"
    UDALES_ENV_SCRIPT  optional shell script sourced before the run (modules)

    UDALES_EXE=$PWD/build/gnu-debug/u-dales env -u PYTHONPATH tools/python/.venv/bin/python \
        -m unittest discover -s tests/integration/netcdf_inputs -p 'test_input_dump*.py'

Adding an input: append a row to the mapping tables below, ``(dumped variable, function (files,
config) -> expected array)``, and add the variable to the solver's ``tests_dump_inputs``
(src/tests.f90), named after the Fortran array.

Transformation of the solver's arrays versus the file: ``e12prof`` of a cold start with
``loneeqn`` is clipped to ``e12min`` (5e-5) when read; ``expected_e12`` applies the same clip, so
the comparison stays exact.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2] / "tools" / "python"))
import f90nml  # noqa: E402
from ncinputs import REPO_ROOT, env_cmd, patch_namoptions, restage_inputs  # noqa: E402
from udbase_inputs import legacy  # noqa: E402
from udbase_inputs.ncio import read_input_file  # noqa: E402
from udbase_inputs.schema import FILES  # noqa: E402

FIXTURES = HERE / "fixtures"
E12MIN = 5.0e-5     # src/modglobal.f90 e12min


def var(files, kind, group, name):
    """The array ``name`` of ``group`` in the file of ``kind``, or ``None`` when the file, the
    group or the variable is absent."""
    return files.get(kind, {}).get(group, {}).get(name)


def _init(name):
    return lambda files, cfg: var(files, "udales", "/init", name)


def expected_e12(files, cfg):
    e12 = var(files, "udales", "/init", "tke").copy()
    nml = f90nml.read(str(cfg.case_dir / f"namoptions.{cfg.expnr}"))
    flag = lambda key: any(g.get(key, False) for g in nml.values() if isinstance(g, dict))  # noqa: E731
    # the solver clips on a cold and on a warm start, but NOT under lstratstart (modstartup.f90:464)
    if flag("loneeqn") and not flag("lstratstart") and e12.min() < E12MIN:
        e12 = np.maximum(e12, E12MIN)
    return e12


def _largescale(name):
    # an absent group or variable means zero forcing; a constant series has length 1
    def fn(files, cfg):
        a = var(files, "udales_forcing", "/largescale", name)
        return np.zeros(cfg.ktot) if a is None else a[0]
    return fn


# (dumped variable, expected value, only when nsv > 0)
MAPPINGS = [
    ("zf",      _init("zt"),  False),
    ("thlprof", _init("thl"), False),
    ("qtprof",  _init("qt"),  False),
    ("uprof",   _init("u"),   False),
    ("vprof",   _init("v"),   False),
    ("e12prof", expected_e12, False),
    # the solver dumps svprof(zt, nsv); netCDF4-python shows it reversed, (nsv, zt), like the file
    ("svprof",  _init("sv"),  True),
] + [(k, _largescale(k), False)
     for k in ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar")]

# ---- IBM: the solver dumps, per grid X in u v w c, solid_X (nsolpts, 3), boundary_X (nbndpts, 3)
# and sections_X (nfctsecs, 4: facet_id, area, boundary_point_id, distance); an empty array or a
# group the solver does not read is not written.
GRIDS = "uvwc"


def _ibm_read(cfg, kind, grid):
    """Does the solver read this IBM input? (initibm: solid_u/v/w always when libm; boundary and
    sections of u/v/w when iwallmom > 1; everything of c with ltempeq/lmoist/nsv/lwritefac.)"""
    if not cfg.libm:
        return False
    if grid == "c":
        return bool(cfg.ltempeq or cfg.lmoist or cfg.nsv > 0 or cfg.lwritefac)
    return kind == "solid" or cfg.iwallmom > 1


IBM_MAPPINGS = [(f"{kind}_{g}", kind, g) for g in GRIDS for kind in ("solid", "boundary", "sections")]

# ---- vegetation: the solver dumps pts_glob (nvegpts, 3), id_all, lad_all, cd_all, ud_all, dec_all,
# lsize_all, rs_all and, when the file has it, sveg_all, as read on rank 0.
VEG_MAPPINGS = [
    ("pts_glob", lambda f, c: np.column_stack([var(f, "veg", "/", k) for k in "ijk"])),
    *[(n, (lambda p: lambda f, c: var(f, "veg", "/", p))(p))
      for n, p in (("id_all", "id"), ("lad_all", "lad"), ("cd_all", "cd"), ("ud_all", "ud"),
                   ("dec_all", "dec"), ("lsize_all", "lsize"), ("rs_all", "r_s"))],
    ("sveg_all", lambda f, c: var(f, "veg_forcing", "/sw", "sw")[0]),
]

# ---- time-dependent inputs: the solver dumps, when the switch is on, timeflux, bctfxmt, bctfxpt,
# bctfymt, bctfypt, bctfzt (/surf) and timenudge (time_nudge), thlproft, qtproft, uproft, vproft
# (/nudge; Fortran (zt, time_nudge), shown by netCDF4-python as (time_nudge, zt) like the file).
TD_MAPPINGS = [(n, "/surf", c) for n, c in zip(
    ("timeflux", "bctfxmt", "bctfxpt", "bctfymt", "bctfypt", "bctfzt"),
    ("time_surf", "bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz"))] + \
    [("timenudge", "/nudge", "time_nudge")] + \
    [(f"{k}proft", "/nudge", k) for k in ("thl", "qt", "u", "v")]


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


def distinct_forcing(ktot):
    """/largescale edits with a different value in every row and column (the committed cases have
    all-zero or nearly all-zero forcing, which could not show a swapped column)."""
    names = ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar")
    return {"/largescale": {
        "time_largescale": np.zeros(1),
        **{n: np.array([[(c + 1) * 1.0e-3 * (1 + 0.37 * k) + 1.0e-5 * c for k in range(ktot)]])
           for c, n in enumerate(names)}}}


def distinct_profiles(ktot, zt, nsv):
    """/init edits: five profile columns, tke above e12min (the clip does not act) and sv distinct
    per (scalar, level), all different in every row."""
    k = np.arange(ktot, dtype=np.float64)
    init = {"zt": zt, "thl": 288 + 0.013 * k, "qt": 1e-3 + 1.7e-5 * k, "u": 1 + 0.031 * k,
            "v": -0.5 + 0.007 * k, "tke": 0.1 + 0.0011 * k}
    if nsv:
        init["sv"] = np.array([(n + 1) * 10 + 0.0171 * k + 0.3 * n * k for n in range(nsv)])
    return {"/init": init}


def timedep_edits(fixture, expnr, ktot):
    """The ``/surf`` and ``/nudge`` series of a fixture overlay (hand-written text in
    ``fixtures/<fixture>``), parsed with the legacy reader, as ``udales_forcing`` edits."""
    d = FIXTURES / fixture
    groups = {}
    warnings.simplefilter("ignore", UserWarning)     # "ntimedep* is not in namoptions": the row count is the file's
    if (d / f"timedepsurf.inp.{expnr}").is_file():
        ts = legacy.read_timedepsurf(d / f"timedepsurf.inp.{expnr}")
        groups["/surf"] = {("time_surf" if k == "time" else k): np.asarray(v, np.float64)
                           for k, v in ts.items()}
    if (d / f"timedepnudge.inp.{expnr}").is_file():
        nd = legacy.read_timedepnudge(d / f"timedepnudge.inp.{expnr}", None, ktot)
        groups["/nudge"] = {"time_nudge": np.asarray(nd["time"], np.float64),
                            **{k: np.asarray(nd[k], np.float64) for k in ("thl", "qt", "u", "v")}}
    return groups


def merge(*edits):
    """Combine ``/group`` edit dictionaries of the same file."""
    out = {}
    for e in edits:
        for g, v in e.items():
            out.setdefault(g, {}).update(v)
    return out


class InputDumpMixin:
    """``check_case`` (no ``test_`` methods: safe to inherit without re-running anything)."""

    def check_case(self, case_rel, expnr, namoptions=None, edits=None, overlay=None, skip=(),
                   extra_check=None, prepare=None):
        """Copy the committed ``case_rel``, apply ``namoptions`` (a ``patch_namoptions`` dict),
        ``edits`` (``{kind: {group: {variable: array}}}``, written with ``restage_inputs``) and the
        text files of ``fixtures/<overlay>`` (and ``prepare(work)``, for other staging), run the solver and compare its dump with the files."""
        import netCDF4
        exe = solver_exe()
        with tempfile.TemporaryDirectory(prefix="udales-dump-") as tmp:
            work = Path(tmp) / "work"
            shutil.copytree(REPO_ROOT / case_rel, work)
            if overlay is not None:       # live text inputs the solver still reads (timedeplw/sw)
                for f in (FIXTURES / overlay).iterdir():
                    if f.name.startswith(("timedeplw.", "timedepsw.")):
                        shutil.copy2(f, work / f.name)
            if prepare is not None:
                prepare(work)
            if namoptions:
                patch_namoptions(work / f"namoptions.{expnr}", namoptions)
            if edits:
                restage_inputs(work, expnr, edits)
            cfg = legacy.load_case_config(work, expnr)
            cfg.case_dir = work
            files = {k: read_input_file(work / f"{k}.nc.inp.{expnr}")[1]
                     for k in FILES if (work / f"{k}.nc.inp.{expnr}").is_file()}
            dump = run_dump(work, expnr, exe)
            with netCDF4.Dataset(str(dump)) as ds:
                for name, fn, needs_sv in MAPPINGS:
                    if name in skip:      # overridden by the test's own check
                        continue
                    if needs_sv and cfg.nsv == 0:
                        self.assertNotIn(name, ds.variables)
                        continue
                    self.compare(ds, name, fn(files, cfg), case_rel)
                self.check_ibm(ds, files, cfg, case_rel)
                self.check_veg(ds, files, cfg, case_rel)
                self.check_timedep(ds, files, cfg, case_rel)
                if extra_check is not None:
                    extra_check(ds, files, cfg)

    def compare(self, ds, name, want, case_rel):
        self.assertIn(name, ds.variables, f"{case_rel}: {name} missing from the dump")
        got = np.asarray(ds.variables[name][:])
        want = np.asarray(want)
        self.assertEqual(got.shape, want.shape, f"{case_rel}: {name} shape")
        self.assertTrue(np.array_equal(got, want),
                        f"{case_rel}: {name} differs (max |d| = {np.abs(got - want).max():.3e})")
        return got

    def check_timedep(self, ds, files, cfg, case_rel):
        for name, group, src in TD_MAPPINGS:
            live = cfg.ltimedepsurf if group == "/surf" else cfg.ltimedepnudge
            if not live:
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            want = var(files, "udales_forcing", group, src)
            self.assertIsNotNone(want, f"{case_rel}: switch on but the file has no {group}/{src}")
            self.compare(ds, name, want, case_rel)

    def check_veg(self, ds, files, cfg, case_rel):
        has_veg = cfg.ltrees and "veg" in files
        for name, fn in VEG_MAPPINGS:
            if not has_veg or (name == "sveg_all" and "veg_forcing" not in files):
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            self.compare(ds, name, fn(files, cfg), case_rel)

    def check_ibm(self, ds, files, cfg, case_rel):
        for name, kind, grid in IBM_MAPPINGS:
            want = var(files, "udales", f"/ibm/{grid}", kind) if _ibm_read(cfg, kind, grid) else None
            if want is None or want.shape[0] == 0:
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            got = self.compare(ds, name, want, case_rel)
            self.assertEqual(got.dtype, want.dtype, f"{case_rel}: {name} type")


# switches of the timedep fixtures' namoptions (the overlays' own namoptions are REF-era text)
TIMEDEP_300 = {"PHYSICS": {"lnudge": True, "lnudgevel": True, "tnudge": 5.0, "nnudge": 8,
                           "ltimedepsurf": True, "ltimedepnudge": True,
                           "ltimedeplw": True, "ntimedeplw": 4}}
TIMEDEP_064 = {"PHYSICS": {"ltimedepsurf": True, "ltimedeplw": True, "ntimedeplw": 4,
                           "ltimedepsw": True, "ntimedepsw": 4},
               "WALLS": {"iwalltemp": 1}, "ENERGYBALANCE": {"dtEB": 0.5}}


class InputDumpTest(InputDumpMixin, unittest.TestCase):
    def test_cases_300(self):
        self.check_case("tests/cases/300", "300")

    def test_examples_101(self):
        self.check_case("examples/101", "101")

    def test_cases_064(self):
        self.check_case("tests/cases/064", "064")

    def test_examples_001(self):
        # nsolpts_c = 0: zero-length dimensions of /ibm/c
        self.check_case("examples/001", "001")

    def test_cases_526_vegetation(self):
        # ltrees, 1872 points, sveg cut to the point count
        self.check_case("tests/cases/526", "526")

    def test_cases_525_vegetation(self):
        # 525 has BCxm = 3 (driver inflow, which forces idriver = 2) but no driver files: periodic x
        # instead (it does not touch the vegetation)
        self.check_case("tests/cases/525", "525",
                        namoptions={"BC": {"BCxm": 1}, "DRIVER": {"idriver": 0}})

    def test_timedep_300(self):
        # ltimedepsurf + ltimedepnudge (4 rows each), lw (text, not dumped)
        ktot = legacy.load_case_config(REPO_ROOT / "tests/cases/300", "300").ktot
        self.check_case("tests/cases/300", "300", namoptions=TIMEDEP_300, overlay="timedep_300",
                        edits={"udales_forcing": timedep_edits("timedep_300", "300", ktot)})

    def test_timedep_064(self):
        # ltimedepsurf (4 rows); timedepsw/lw stay text
        ktot = legacy.load_case_config(REPO_ROOT / "tests/cases/064", "064").ktot
        self.check_case("tests/cases/064", "064", namoptions=TIMEDEP_064, overlay="timedep_064",
                        edits={"udales_forcing": timedep_edits("timedep_064", "064", ktot)})

    def test_timedep_length_one_is_constant(self):
        self.check_length_one(0.5)

    def test_timedep_length_one_is_constant_time_zero(self):
        # time(1) = 0.0: a length-1 series must be applied as a constant, not by interpolation
        self.check_length_one(0.0)

    def check_length_one(self, t0):
        """A series of length 1 is a constant (format rule): the dump holds the fluxes and
        profiles AFTER the first timedep call, and they must be the file's single row."""
        surf = [t0, 0.0125, 0.0250, 0.0375, 0.0500]       # time, bctfxm, bctfxp, bctfym, bctfyp
        bctfz = 0.0625
        ktot = legacy.load_case_config(REPO_ROOT / "tests/cases/300", "300").ktot
        k = np.arange(ktot, dtype=np.float64)
        nudge = {"time_nudge": np.array([t0]), "thl": (289.0 + 0.01 * k)[None, :],
                 "qt": (0.001 * (k + 1))[None, :], "u": (1.5 + 0.02 * k)[None, :],
                 "v": (-0.5 + 0.03 * k)[None, :]}
        edits = {"udales_forcing": {
            "/surf": {n: np.array([v]) for n, v in zip(
                ("time_surf", "bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz"), surf + [bctfz])},
            "/nudge": nudge}}

        def check(ds, files, cfg):
            for name, want in zip(("bctfxm", "bctfxp", "bctfym", "bctfyp"), surf[1:]):
                self.assertEqual(ds.getncattr(name), want, name)
            self.assertEqual(ds.getncattr("bctfz"), bctfz, "bctfz")
            for key in ("thl", "qt", "u", "v"):
                self.assertTrue(np.array_equal(np.asarray(ds.variables[f"{key}prof"][:]), nudge[key][0]),
                                f"{key}prof")
                self.assertFalse(np.array_equal(nudge[key][0], var(files, "udales", "/init", key)),
                                 "the constant nudge profile must differ from /init")

        # the constant nudge profile replaces /init in the dumped *prof arrays
        self.check_case("tests/cases/300", "300", namoptions=TIMEDEP_300, overlay="timedep_300",
                        edits=edits, extra_check=check, skip=("thlprof", "qtprof", "uprof", "vprof"))

    def test_cases_300_distinct_forcing(self):
        ktot = legacy.load_case_config(REPO_ROOT / "tests/cases/300", "300").ktot
        self.check_case("tests/cases/300", "300", edits={"udales_forcing": distinct_forcing(ktot)})


if __name__ == "__main__":
    unittest.main()
