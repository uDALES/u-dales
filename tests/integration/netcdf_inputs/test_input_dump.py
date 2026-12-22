"""Dump test of the solver's input arrays (issues #437, #438, runmode TEST_DUMP_INPUTS = 1008).

Self-contained at HEAD: for each case the committed case is copied, the solver runs at 1 rank
with ``runmode = 1008`` and EVERY array it dumped (``inputdump.<expnr>.nc``) is compared with
``np.array_equal`` against the same variable read from the NetCDF input files the solver was
given (``udbase_inputs.ncio.read_input_file``). The dump holds the solver's own arrays, never a
re-read of the files, so this proves that the solver reads exactly what the files hold. Nothing
here depends on the text-era history (no REF export, no converter, no legacy text of a case), so
updating a committed case does not break the test.

Where the committed data cannot show a wrong read (profiles constant in z, all-zero forcing, no
time-dependent series, linearly interpolated facet temperatures), a test edits the staged copy's
arrays with ``ncinputs.restage_inputs`` (distinct values in every row and column) and patches its
namoptions; the series of the ``fixtures/`` overlays are parsed from their text with
``udbase_inputs.legacy`` and written as NetCDF the same way.

Environment (the test is skipped when no solver is given):

    UDALES_EXE         path of a built solver executable (e.g. build/gnu-debug/u-dales)
    UDALES_MPIEXEC     launcher, default "mpiexec"
    UDALES_ENV_SCRIPT  optional shell script sourced before the run (modules)

    UDALES_EXE=$PWD/build/gnu-debug/u-dales env -u PYTHONPATH tools/python/.venv/bin/python \
        -m unittest discover -s tests/integration/netcdf_inputs -p 'test_input_dump*.py'

Adding an input: append a row to the mapping tables below, ``(dumped variable, function (files,
config) -> expected array)``, and add the variable to the solver's ``tests_dump_inputs``
(src/tests.f90), named after the Fortran array.

Transformation of the solver's arrays versus the file:
* ``e12prof`` of a cold start with ``loneeqn`` is clipped to ``e12min`` (5e-5) when read;
  ``expected_e12`` applies the same clip, so the comparison stays exact.
* Material properties in ``seb.nc.inp /materials`` are unpacked onto every facet via
  ``geometry.nc.inp /facets/facets``, zeroing ``facd``/``faccp``/``faclam`` for ``facets < -100``
  and averaging interior ``faclam`` interfaces (``src/initfac.f90``).
* ``facT`` from ``seb.nc.inp /init`` is unpacked via ``facnode_offset``, with ``waterT`` (or
  ``flrT``) applied to water facets (``-30 < facets <= -20``).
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
from udbase import write_input_groups  # noqa: E402
from udbase_inputs import legacy  # noqa: E402
from udbase_inputs.ncio import read_input_file  # noqa: E402
from udbase_inputs.schema import FILES, file_name, group_path, var_name  # noqa: E402

FIXTURES = HERE / "fixtures"
E12MIN = 5.0e-5     # src/modglobal.f90 e12min

# Schema-derived group and variable names (zero hard-coded NetCDF strings)
_G_UDALES_INIT = group_path("udales", "init")
_G_UDALES_IBM = {g: group_path("udales", f"ibm_{g}") for g in "uvwc"}
_G_LARGESCALE = group_path("udales_forcing", "largescale")
_G_SURF = group_path("udales_forcing", "surf")
_G_NUDGE = group_path("udales_forcing", "nudge")
_G_VEG = group_path("veg", "root")
_G_VEG_SW = group_path("veg_forcing", "sw")
_G_GEOM_FACETS = group_path("geometry", "facets")
_G_GEOM_VF = group_path("geometry", "viewfactors")
_G_SEB_MAT = group_path("seb", "materials")
_G_SEB_INIT = group_path("seb", "init")
_G_SEB_SW = group_path("seb_forcing", "sw")
_G_SEB_LW = group_path("seb_forcing", "lw")


def var(files, kind, group, name):
    """The array ``name`` of ``group`` in the file of ``kind``, or ``None`` when the file, the
    group or the variable is absent."""
    return files.get(kind, {}).get(group, {}).get(name)


def _init(vid):
    vname = var_name("udales", "init", vid)
    return lambda files, cfg: var(files, "udales", _G_UDALES_INIT, vname)


def expected_e12(files, cfg):
    e12 = var(files, "udales", _G_UDALES_INIT, var_name("udales", "init", "tke")).copy()
    nml = f90nml.read(str(cfg.case_dir / f"namoptions.{cfg.expnr}"))
    flag = lambda key: any(g.get(key, False) for g in nml.values() if isinstance(g, dict))  # noqa: E731
    # the solver clips on a cold and on a warm start, but NOT under lstratstart (modstartup.f90:464)
    if flag("loneeqn") and not flag("lstratstart") and e12.min() < E12MIN:
        e12 = np.maximum(e12, E12MIN)
    return e12


def _largescale(vid):
    # an absent group or variable means zero forcing; a constant series has length 1
    vname = var_name("udales_forcing", "largescale", vid)

    def fn(files, cfg):
        a = var(files, "udales_forcing", _G_LARGESCALE, vname)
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
    ("pts_glob", lambda f, c: np.column_stack([
        var(f, "veg", _G_VEG, var_name("veg", "root", k)) for k in ("i", "j", "k")
    ])),
    *[(n, (lambda vname: lambda f, c: var(f, "veg", _G_VEG, vname))(var_name("veg", "root", p)))
      for n, p in (("id_all", "id"), ("lad_all", "lad"), ("cd_all", "cd"), ("ud_all", "ud"),
                   ("dec_all", "dec"), ("lsize_all", "lsize"), ("rs_all", "r_s"))],
    ("sveg_all", lambda f, c: var(f, "veg_forcing", _G_VEG_SW, var_name("veg_forcing", "sw", "sw"))[0]),
]

# ---- time-dependent fluid inputs: the solver dumps, when the switch is on, timeflux, bctfxmt,
# bctfxpt, bctfymt, bctfypt, bctfzt (/surf) and timenudge (time_nudge), thlproft, qtproft, uproft,
# vproft (/nudge; Fortran (zt, time_nudge), shown by netCDF4-python as (time_nudge, zt) like the file).
TD_MAPPINGS = [
    (n, _G_SURF, var_name("udales_forcing", "surf", c))
    for n, c in zip(
        ("timeflux", "bctfxmt", "bctfxpt", "bctfymt", "bctfypt", "bctfzt"),
        ("time_surf", "bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz"),
    )
] + [
    ("timenudge", _G_NUDGE, var_name("udales_forcing", "nudge", "time_nudge")),
] + [
    (f"{k}proft", _G_NUDGE, var_name("udales_forcing", "nudge", k))
    for k in ("thl", "qt", "u", "v")
]

# ---- facet / geometry / SEB variables dumped by tests_dump_inputs
FACET_VARS = (
    "facets", "facnorm", "faca",
    "facz0", "facz0h", "faclGR", "facem", "facd", "faccp", "faclam",
    "svf", "netsw", "ivfsparse", "jvfsparse", "vfsparse", "facT",
)


def _has_facT(cfg):
    """True when the solver allocates and reads facT (mirrors src/in_readinputcounts.f90 and
    src/modstartup.f90 checkinitvalues downgrading iwallmom=2 -> 3)."""
    eff_iwallmom = 3 if (cfg.iwallmom == 2 and ((not cfg.ltempeq) or cfg.iwalltemp == 1)) else cfg.iwallmom
    return bool(cfg.lEB or cfg.iwalltemp == 2 or cfg.iwallmoist == 2 or eff_iwallmom == 2)


def _expected_materials(files):
    """Unpack ``seb.nc.inp /materials`` onto every facet, matching ``src/initfac.f90`` bit-exact."""
    facets = var(files, "geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "facets"))
    nfcts = len(facets)
    mat = files["seb"][_G_SEB_MAT]
    vn = lambda vid: var_name("seb", "materials", vid)  # noqa: E731

    mat_ids = mat[vn("material_id")]
    mat_lgr = mat[vn("faclGR")]
    mat_z0 = mat[vn("facz0")]
    mat_z0h = mat[vn("facz0h")]
    mat_em = mat[vn("facem")]
    mat_nlayers = mat[vn("nlayers")]
    matlyr_off = mat[vn("matlyr_offset")]
    mat_d = mat[vn("facd")]
    mat_cp = mat[vn("faccp")]
    mat_lam = mat[vn("faclam")]

    n_layers = int(mat_nlayers[0])
    id_to_idx = {int(mid): idx for idx, mid in enumerate(mat_ids)}

    facz0 = np.zeros(nfcts, dtype=np.float64)
    facz0h = np.zeros(nfcts, dtype=np.float64)
    faclGR = np.zeros(nfcts, dtype=np.int32)
    facem = np.zeros(nfcts, dtype=np.float64)
    facd = np.zeros((nfcts, n_layers), dtype=np.float64)
    faccp = np.zeros((nfcts, n_layers), dtype=np.float64)
    faclam = np.zeros((nfcts, n_layers + 1), dtype=np.float64)

    for n, fid in enumerate(facets):
        i = id_to_idx[int(fid)]
        faclGR[n] = np.int32(1 if mat_lgr[i] != 0 else 0)
        facz0[n] = mat_z0[i]
        facz0h[n] = mat_z0h[i]
        facem[n] = mat_em[i]
        if fid < -100:
            facd[n, :] = 0.0
            faccp[n, :] = 0.0
            faclam[n, :] = 0.0
        else:
            off = int(matlyr_off[i])
            facd[n, :n_layers] = mat_d[off : off + n_layers]
            faccp[n, :n_layers] = mat_cp[off : off + n_layers]
            faclam[n, 0] = mat_lam[off]
            for j in range(1, n_layers):
                faclam[n, j] = (mat_lam[off + j - 1] + mat_lam[off + j]) / 2.0
        faclam[n, n_layers] = faclam[n, n_layers - 1]

    return {
        "facz0": facz0,
        "facz0h": facz0h,
        "faclGR": faclGR,
        "facem": facem,
        "facd": facd,
        "faccp": faccp,
        "faclam": faclam,
    }


def _expected_facT(files, cfg):
    """Unpack ``seb.nc.inp /init/facT`` via ``facnode_offset``."""
    facets = var(files, "geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "facets"))
    nfcts = len(facets)
    n_layers = int(var(files, "seb", _G_SEB_MAT, var_name("seb", "materials", "nlayers"))[0])
    off = var(files, "seb", _G_SEB_INIT, var_name("seb", "init", "facnode_offset"))
    flat = var(files, "seb", _G_SEB_INIT, var_name("seb", "init", "facT"))

    facT = np.empty((nfcts, n_layers + 1), dtype=np.float64)
    for n in range(nfcts):
        facT[n, :] = flat[int(off[n]) : int(off[n + 1])]
    return facT


def solver_exe():
    exe = os.environ.get("UDALES_EXE")
    if not exe or not Path(exe).is_file():
        raise unittest.SkipTest("set UDALES_EXE to a built solver executable to run the input dump test")
    return Path(exe)


def _run_solver(case_dir, expnr, exe):
    """Run the solver at 1 rank with runmode 1008 in case_dir; return CompletedProcess."""
    patch_namoptions(case_dir / f"namoptions.{expnr}",
                     {"RUN": {"runmode": 1008, "nprocx": 1, "nprocy": 1}})
    script = os.environ.get("UDALES_ENV_SCRIPT")
    cmd = [*os.environ.get("UDALES_MPIEXEC", "mpiexec").split(), "-n", "1", str(exe), f"namoptions.{expnr}"]
    return subprocess.run(env_cmd(cmd, Path(script) if script else None), cwd=str(case_dir),
                          capture_output=True, text=True, timeout=900)


def run_dump(case_dir, expnr, exe):
    """Run the solver at 1 rank with runmode 1008 in case_dir; return the dump's path."""
    r = _run_solver(case_dir, expnr, exe)
    if r.returncode != 0:
        raise RuntimeError(f"solver failed ({r.returncode}):\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    return case_dir / f"inputdump.{expnr}.nc"


def distinct_forcing(ktot):
    """/largescale edits with a different value in every row and column (the committed cases have
    all-zero or nearly all-zero forcing, which could not show a swapped column)."""
    names = ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar")
    return {_G_LARGESCALE: {
        var_name("udales_forcing", "largescale", "time_largescale"): np.zeros(1),
        **{var_name("udales_forcing", "largescale", n):
           np.array([[(c + 1) * 1.0e-3 * (1 + 0.37 * k) + 1.0e-5 * c for k in range(ktot)]])
           for c, n in enumerate(names)}}}


def distinct_profiles(ktot, zt, nsv):
    """/init edits: five profile columns, tke above e12min (the clip does not act) and sv distinct
    per (scalar, level), all different in every row."""
    k = np.arange(ktot, dtype=np.float64)
    vn = lambda vid: var_name("udales", "init", vid)  # noqa: E731
    init = {
        vn("zt"): zt,
        vn("thl"): 288 + 0.013 * k,
        vn("qt"): 1e-3 + 1.7e-5 * k,
        vn("u"): 1 + 0.031 * k,
        vn("v"): -0.5 + 0.007 * k,
        vn("tke"): 0.1 + 0.0011 * k,
    }
    if nsv:
        init[vn("sv")] = np.array([(n + 1) * 10 + 0.0171 * k + 0.3 * n * k for n in range(nsv)])
    return {_G_UDALES_INIT: init}


def timedep_edits(fixture, expnr, ktot):
    """Parse a fixture overlay (hand-written text in ``fixtures/<fixture>``) with the legacy
    readers and return ``{kind: {group: {variable: array}}}`` edits for ``udales_forcing``
    (``/surf``, ``/nudge``) and ``seb_forcing`` (``/lw``, ``/sw``)."""
    d = FIXTURES / fixture
    out = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # "ntimedep* is not in namoptions": row count is the file's
        if (d / f"timedepsurf.inp.{expnr}").is_file():
            ts = legacy.read_timedepsurf(d / f"timedepsurf.inp.{expnr}")
            out.setdefault("udales_forcing", {})[_G_SURF] = {
                var_name("udales_forcing", "surf", "time_surf" if k == "time" else k):
                np.asarray(v, np.float64)
                for k, v in ts.items()
            }
        if (d / f"timedepnudge.inp.{expnr}").is_file():
            nd = legacy.read_timedepnudge(d / f"timedepnudge.inp.{expnr}", None, ktot)
            out.setdefault("udales_forcing", {})[_G_NUDGE] = {
                var_name("udales_forcing", "nudge", "time_nudge"): np.asarray(nd["time"], np.float64),
                **{var_name("udales_forcing", "nudge", k): np.asarray(nd[k], np.float64)
                   for k in ("thl", "qt", "u", "v")},
            }
        if (d / f"timedeplw.inp.{expnr}").is_file():
            tlw = legacy.read_timedeplw(d / f"timedeplw.inp.{expnr}")
            out.setdefault("seb_forcing", {})[_G_SEB_LW] = {
                var_name("seb_forcing", "lw", "time_lw"): np.asarray(tlw["time"], np.float64),
                var_name("seb_forcing", "lw", "skyLW"): np.asarray(tlw["skyLW"], np.float64),
            }
        if (d / f"timedepsw.inp.{expnr}").is_file():
            tsw = legacy.read_timedepsw(d / f"timedepsw.inp.{expnr}")
            out.setdefault("seb_forcing", {})[_G_SEB_SW] = {
                var_name("seb_forcing", "sw", "time_sw"): np.asarray(tsw["time"], np.float64),
                var_name("seb_forcing", "sw", "netsw"): np.ascontiguousarray(tsw["netsw"].T, np.float64),
            }
    return out


def merge(*edits):
    """Combine ``/group`` edit dictionaries of the same file."""
    out = {}
    for e in edits:
        for g, v in e.items():
            out.setdefault(g, {}).update(v)
    return out


def _merge_kind_edits(*kind_edits):
    """Combine ``{kind: {group: {var: array}}}`` edit dictionaries."""
    out = {}
    for ke in kind_edits:
        if not ke:
            continue
        for kind, groups in ke.items():
            for g, vs in groups.items():
                out.setdefault(kind, {}).setdefault(g, {}).update(vs)
    return out


class InputDumpMixin:
    """``check_case`` (no ``test_`` methods: safe to inherit without re-running anything)."""

    def check_case(self, case_rel, expnr, namoptions=None, edits=None, overlay=None, skip=(),
                   extra_check=None, prepare=None):
        """Copy the committed ``case_rel``, apply ``namoptions`` (a ``patch_namoptions`` dict),
        ``overlay`` (staged as NetCDF via ``timedep_edits``) and ``edits``
        (``{kind: {group: {variable: array}}}``, written with ``restage_inputs``) (and
        ``prepare(work)``, for other staging), run the solver and compare its dump with the files."""
        import netCDF4
        exe = solver_exe()
        with tempfile.TemporaryDirectory(prefix="udales-dump-") as tmp:
            work = Path(tmp) / "work"
            shutil.copytree(REPO_ROOT / case_rel, work)
            if prepare is not None:
                prepare(work)
            if namoptions:
                patch_namoptions(work / f"namoptions.{expnr}", namoptions)
            cfg_pre = legacy.load_case_config(work, expnr)
            combined_edits = _merge_kind_edits(
                timedep_edits(overlay, expnr, cfg_pre.ktot) if overlay is not None else None,
                edits,
            )
            if combined_edits:
                restage_inputs(work, expnr, combined_edits)
            cfg = legacy.load_case_config(work, expnr)
            cfg.case_dir = work
            files = {k: read_input_file(work / file_name(k, expnr))[1]
                     for k in FILES if (work / file_name(k, expnr)).is_file()}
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
                self.check_facets_and_seb(ds, files, cfg, case_rel)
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

    def check_facets_and_seb(self, ds, files, cfg, case_rel):
        facets_arr = var(files, "geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "facets"))
        nfcts = len(facets_arr) if (cfg.libm and facets_arr is not None) else 0
        vf_row = var(files, "geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf_row"))
        nnz = len(vf_row) if (cfg.libm and cfg.lEB and vf_row is not None) else 0
        nlayers_arr = var(files, "seb", _G_SEB_MAT, var_name("seb", "materials", "nlayers"))
        nfaclyrs = int(nlayers_arr[0]) if (cfg.libm and nfcts > 0 and nlayers_arr is not None) else 3

        self.assertEqual(int(ds.getncattr("nfcts")), nfcts, f"{case_rel}: nfcts attr")
        self.assertEqual(int(ds.getncattr("nnz")), nnz, f"{case_rel}: nnz attr")
        self.assertEqual(int(ds.getncattr("nfaclyrs")), nfaclyrs, f"{case_rel}: nfaclyrs attr")

        if not (cfg.libm and nfcts > 0):
            for name in FACET_VARS:
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
            return

        # ---- geometry.nc.inp /facets
        self.compare(ds, "facets", facets_arr, case_rel)
        self.compare(
            ds, "facnorm",
            var(files, "geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "facnorm")),
            case_rel,
        )
        # initfac.f90 reads faca only when lEB or lwritefac; otherwise it stays 0
        faca_file = var(files, "geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "faca"))
        want_faca = (
            faca_file if ((cfg.lEB or cfg.lwritefac) and faca_file is not None)
            else np.zeros(nfcts, dtype=np.float64)
        )
        self.compare(ds, "faca", want_faca, case_rel)

        # ---- seb.nc.inp /materials mapped onto facets
        for name, want in _expected_materials(files).items():
            self.compare(ds, name, want, case_rel)

        # ---- geometry.nc.inp /facets/svf, /viewfactors, and seb_forcing.nc.inp /sw row 0
        if cfg.lEB:
            self.compare(
                ds, "svf",
                var(files, "geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "svf")),
                case_rel,
            )
            sw_arr = var(files, "seb_forcing", _G_SEB_SW, var_name("seb_forcing", "sw", "netsw"))
            self.assertIsNotNone(sw_arr, f"{case_rel}: lEB on but seb_forcing /sw/netsw missing")
            self.compare(ds, "netsw", sw_arr[0], case_rel)
            if nnz > 0:
                self.compare(ds, "ivfsparse", vf_row, case_rel)
                self.compare(
                    ds, "jvfsparse",
                    var(files, "geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf_col")),
                    case_rel,
                )
                self.compare(
                    ds, "vfsparse",
                    var(files, "geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf")),
                    case_rel,
                )
            else:
                for name in ("ivfsparse", "jvfsparse", "vfsparse"):
                    self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
        else:
            for name in ("svf", "netsw", "ivfsparse", "jvfsparse", "vfsparse"):
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")

        # ---- seb.nc.inp /init/facT
        if _has_facT(cfg):
            self.compare(ds, "facT", _expected_facT(files, cfg), case_rel)
        else:
            self.assertNotIn("facT", ds.variables, f"{case_rel}: facT must not be dumped")

    def check_timedep(self, ds, files, cfg, case_rel):
        for name, group, src in TD_MAPPINGS:
            live = cfg.ltimedepsurf if group == _G_SURF else cfg.ltimedepnudge
            if not live:
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            want = var(files, "udales_forcing", group, src)
            self.assertIsNotNone(want, f"{case_rel}: switch on but the file has no {group}/{src}")
            self.compare(ds, name, want, case_rel)

        # ---- seb_forcing.nc.inp /lw
        time_lw = var(files, "seb_forcing", _G_SEB_LW, var_name("seb_forcing", "lw", "time_lw"))
        nt_lw = len(time_lw) if (cfg.ltimedeplw and time_lw is not None) else 0
        self.assertEqual(int(ds.getncattr("ntimedeplw")), nt_lw, f"{case_rel}: ntimedeplw attr")
        if cfg.ltimedeplw and nt_lw > 0:
            self.compare(ds, "timelw", time_lw, case_rel)
            self.compare(
                ds, "skyLWt",
                var(files, "seb_forcing", _G_SEB_LW, var_name("seb_forcing", "lw", "skyLW")),
                case_rel,
            )
        else:
            for name in ("timelw", "skyLWt"):
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")

        # ---- seb_forcing.nc.inp /sw (time-dependent shortwave)
        time_sw = var(files, "seb_forcing", _G_SEB_SW, var_name("seb_forcing", "sw", "time_sw"))
        nt_sw = len(time_sw) if (cfg.ltimedepsw and time_sw is not None) else 0
        self.assertEqual(int(ds.getncattr("ntimedepsw")), nt_sw, f"{case_rel}: ntimedepsw attr")
        nfcts = int(ds.getncattr("nfcts"))
        if cfg.ltimedepsw and nt_sw > 0 and cfg.libm and nfcts > 0:
            self.compare(ds, "timesw", time_sw, case_rel)
            self.compare(
                ds, "netswt",
                var(files, "seb_forcing", _G_SEB_SW, var_name("seb_forcing", "sw", "netsw")),
                case_rel,
            )
        else:
            for name in ("timesw", "netswt"):
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")

    def check_veg(self, ds, files, cfg, case_rel):
        has_veg = cfg.ltrees and "veg" in files
        for name, fn in VEG_MAPPINGS:
            if not has_veg or (name == "sveg_all" and "veg_forcing" not in files):
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            self.compare(ds, name, fn(files, cfg), case_rel)

    def check_ibm(self, ds, files, cfg, case_rel):
        for name, kind, grid in IBM_MAPPINGS:
            vname = var_name("udales", f"ibm_{grid}", kind)
            want = var(files, "udales", _G_UDALES_IBM[grid], vname) if _ibm_read(cfg, kind, grid) else None
            if want is None or want.shape[0] == 0:
                self.assertNotIn(name, ds.variables, f"{case_rel}: {name} must not be dumped")
                continue
            got = self.compare(ds, name, want, case_rel)
            self.assertEqual(got.dtype, want.dtype, f"{case_rel}: {name} type")


# switches of the timedep fixtures' namoptions (the overlays' own namoptions are REF-era text)
TIMEDEP_300 = {"PHYSICS": {"lnudge": True, "lnudgevel": True, "tnudge": 5.0, "nnudge": 8,
                           "ltimedepsurf": True, "ltimedepnudge": True, "ltimedeplw": True}}
TIMEDEP_064 = {"PHYSICS": {"ltimedepsurf": True, "ltimedeplw": True, "ltimedepsw": True},
               "WALLS": {"iwalltemp": 1}, "ENERGYBALANCE": {"dtEB": 0.5}}


class InputDumpTest(InputDumpMixin, unittest.TestCase):
    def test_cases_300(self):
        self.check_case("tests/cases/300", "300")

    def test_examples_101(self):
        self.check_case("examples/101", "101")

    def test_cases_064(self):
        self.check_case("tests/cases/064", "064")

    def test_examples_201(self):
        # lEB=.true., dense-converted sparse view factors (nnz = 132562), nfaclyrs = 5
        def check(ds, files, cfg):
            self.assertEqual(int(ds.getncattr("nnz")), 132562)
            self.assertEqual(int(ds.getncattr("nfaclyrs")), 5)
            self.assertGreater(int(ds.getncattr("nfcts")), 0)

        self.check_case("examples/201", "201", extra_check=check)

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
        # ltimedepsurf + ltimedepnudge (4 rows each) + ltimedeplw (4 rows in seb_forcing /lw)
        self.check_case("tests/cases/300", "300", namoptions=TIMEDEP_300, overlay="timedep_300")

    def test_timedep_064(self):
        # ltimedepsurf + ltimedeplw + ltimedepsw (4 rows each, all NetCDF)
        self.check_case("tests/cases/064", "064", namoptions=TIMEDEP_064, overlay="timedep_064")

    def test_timedep_seb_length_one(self):
        # length-1 /sw and /lw in seb_forcing.nc.inp
        geom = read_input_file(REPO_ROOT / "tests/cases/064" / file_name("geometry", "064"))[1]
        nfcts = len(geom[_G_GEOM_FACETS][var_name("geometry", "facets", "facets")])
        netsw_row = 120.0 + 1.25 * np.arange(nfcts, dtype=np.float64)
        edits = {
            "seb_forcing": {
                _G_SEB_SW: {
                    var_name("seb_forcing", "sw", "time_sw"): np.array([0.0], dtype=np.float64),
                    var_name("seb_forcing", "sw", "netsw"): netsw_row[None, :],
                },
                _G_SEB_LW: {
                    var_name("seb_forcing", "lw", "time_lw"): np.array([0.0], dtype=np.float64),
                    var_name("seb_forcing", "lw", "skyLW"): np.array([412.5], dtype=np.float64),
                },
            }
        }

        def check(ds, files, cfg):
            self.assertEqual(int(ds.getncattr("ntimedepsw")), 1)
            self.assertEqual(int(ds.getncattr("ntimedeplw")), 1)
            self.assertTrue(np.array_equal(np.asarray(ds.variables["netsw"][:]), netsw_row))
            self.assertTrue(np.array_equal(np.asarray(ds.variables["netswt"][:]), netsw_row[None, :]))
            self.assertTrue(np.array_equal(np.asarray(ds.variables["skyLWt"][:]), np.array([412.5])))

        self.check_case(
            "tests/cases/064", "064",
            namoptions={"PHYSICS": {"ltimedepsw": True, "ltimedeplw": True}},
            edits=edits,
            extra_check=check,
        )

    def test_distinct_facT_layers(self):
        # Non-linear interior node temperatures in seb.nc.inp /init/facT: solver reads every node
        # verbatim rather than linearly interpolating between surface and inner anchor.
        geom = read_input_file(REPO_ROOT / "tests/cases/064" / file_name("geometry", "064"))[1]
        seb = read_input_file(REPO_ROOT / "tests/cases/064" / file_name("seb", "064"))[1]
        nfcts = len(geom[_G_GEOM_FACETS][var_name("geometry", "facets", "facets")])
        n_layers = int(seb[_G_SEB_MAT][var_name("seb", "materials", "nlayers")][0])

        n_idx = np.arange(nfcts, dtype=np.float64)[:, None]
        j_idx = np.arange(n_layers + 1, dtype=np.float64)[None, :]
        facT_2d = 290.0 + 0.05 * n_idx + 1.3 * j_idx + 0.4 * (j_idx ** 2)
        edits = {
            "seb": {
                _G_SEB_INIT: {
                    var_name("seb", "init", "facnode_offset"):
                        np.arange(nfcts + 1, dtype=np.int32) * np.int32(n_layers + 1),
                    var_name("seb", "init", "facT"):
                        np.ascontiguousarray(facT_2d.reshape(-1), dtype=np.float64),
                }
            }
        }

        def check(ds, files, cfg):
            got = np.asarray(ds.variables["facT"][:])
            linear_j1 = got[:, 0] - (got[:, 0] - got[:, -1]) / n_layers
            self.assertFalse(np.allclose(got[:, 1], linear_j1), "interior nodes must be non-linear")

        self.check_case("tests/cases/064", "064", edits=edits, extra_check=check)

    def test_variable_layers_aborts_naming_313(self):
        # Non-uniform nlayers in seb.nc.inp /materials must abort naming issue #313.
        exe = solver_exe()
        with tempfile.TemporaryDirectory(prefix="udales-dump-313-") as tmp:
            work = Path(tmp) / "work"
            shutil.copytree(REPO_ROOT / "tests/cases/064", work)
            seb_path = work / file_name("seb", "064")
            _, sdata, _ = read_input_file(seb_path)
            mat = {k: v.copy() for k, v in sdata[_G_SEB_MAT].items()}
            vn = lambda vid: var_name("seb", "materials", vid)  # noqa: E731

            nl = mat[vn("nlayers")]
            self.assertGreaterEqual(len(nl), 2, "case 064 must have at least 2 materials")
            self.assertGreaterEqual(int(nl[-1]), 2, "case 064 must have at least 2 thermal layers")
            # Drop one layer from the last material while keeping valid CSR invariants
            nl[-1] = np.int32(nl[-1] - 1)
            mat[vn("matlyr_offset")][-1] = np.int32(mat[vn("matlyr_offset")][-1] - 1)
            mat[vn("matnode_offset")][-1] = np.int32(mat[vn("matnode_offset")][-1] - 1)
            for vid in ("facd", "faccp", "faclam", "fackappa"):
                mat[vn(vid)] = np.ascontiguousarray(mat[vn(vid)][:-1], dtype=np.float64)
            write_input_groups(work, "seb", {_G_SEB_MAT: mat}, expnr="064")

            r = _run_solver(work, "064", exe)
            self.assertNotEqual(r.returncode, 0, "solver should abort on non-uniform material nlayers")
            combined = r.stdout + r.stderr
            self.assertIn("#313", combined, f"abort message should reference #313:\n{combined[-1500:]}")

    def test_refuses_stale_seb_init_temperatures(self):
        # Changing bldT, flrT or waterT in namoptions without rebuilding seb.nc.inp /init
        # must abort naming the mismatched sig_* group attribute.
        exe = solver_exe()
        for key, val, expected_att in (
            ("bldT", 300.0, "sig_bldT"),
            ("flrT", 300.0, "sig_flrT"),
            ("waterT", 296.0, "sig_waterT"),
        ):
            with self.subTest(key=key):
                with tempfile.TemporaryDirectory(prefix=f"udales-stale-{key}-") as tmp:
                    work = Path(tmp) / "work"
                    shutil.copytree(REPO_ROOT / "tests/cases/064", work)
                    patch_namoptions(work / "namoptions.064", {"ENERGYBALANCE": {key: val}})
                    r = _run_solver(work, "064", exe)
                    self.assertNotEqual(r.returncode, 0, f"solver should abort when {key} changed")
                    combined = r.stdout + r.stderr
                    self.assertIn(expected_att, combined, f"missing {expected_att}:\n{combined[-1500:]}")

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
        vn_nudge = lambda vid: var_name("udales_forcing", "nudge", vid)  # noqa: E731
        nudge = {
            vn_nudge("time_nudge"): np.array([t0]),
            vn_nudge("thl"): (289.0 + 0.01 * k)[None, :],
            vn_nudge("qt"): (0.001 * (k + 1))[None, :],
            vn_nudge("u"): (1.5 + 0.02 * k)[None, :],
            vn_nudge("v"): (-0.5 + 0.03 * k)[None, :],
        }
        edits = {"udales_forcing": {
            _G_SURF: {
                var_name("udales_forcing", "surf", n): np.array([v])
                for n, v in zip(("time_surf", "bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz"),
                                surf + [bctfz])
            },
            _G_NUDGE: nudge,
        }}

        def check(ds, files, cfg):
            for name, want in zip(("bctfxm", "bctfxp", "bctfym", "bctfyp"), surf[1:]):
                self.assertEqual(ds.getncattr(name), want, name)
            self.assertEqual(ds.getncattr("bctfz"), bctfz, "bctfz")
            for key in ("thl", "qt", "u", "v"):
                self.assertTrue(
                    np.array_equal(np.asarray(ds.variables[f"{key}prof"][:]), nudge[vn_nudge(key)][0]),
                    f"{key}prof",
                )
                self.assertFalse(
                    np.array_equal(
                        nudge[vn_nudge(key)][0],
                        var(files, "udales", _G_UDALES_INIT, var_name("udales", "init", key)),
                    ),
                    "the constant nudge profile must differ from /init",
                )

        # the constant nudge profile replaces /init in the dumped *prof arrays
        self.check_case("tests/cases/300", "300", namoptions=TIMEDEP_300, overlay="timedep_300",
                        edits=edits, extra_check=check, skip=("thlprof", "qtprof", "uprof", "vprof"))

    def test_cases_300_distinct_forcing(self):
        ktot = legacy.load_case_config(REPO_ROOT / "tests/cases/300", "300").ktot
        self.check_case("tests/cases/300", "300", edits={"udales_forcing": distinct_forcing(ktot)})


if __name__ == "__main__":
    unittest.main()
