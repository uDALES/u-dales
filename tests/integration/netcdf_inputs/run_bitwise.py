#!/usr/bin/env python3
"""Bit-for-bit REF (text inputs) vs HEAD (NetCDF inputs) campaign driver.

Examples (from the repository root, with the modules the HEAD build used loaded):

  # GNU, debug: build REF and HEAD once (cached under --workdir), run two cases
  python tests/integration/netcdf_inputs/run_bitwise.py --compiler gnu --build-type debug \
      --cases 300 timedep_300 --workdir ~/tmp/bitwise

  # any committed case at REF, e.g. an example, with its own decomposition
  python tests/integration/netcdf_inputs/run_bitwise.py --cases examples/001 --nprocx 2 --nprocy 2

  # self-test of the harness: REF against REF
  python tests/integration/netcdf_inputs/run_bitwise.py --self-test ref --cases 300

Exit status 0: every case byte-identical; 1: a difference (or a dead fixture row);
2: a build or run failed (a later case's failure never hides an earlier 1: the worst code wins).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from bitwise import CaseRun, diff_stats, make_stratstart, pair_dirs, run_pair  # noqa: E402
from ref import REF_COMMIT, REPO_ROOT, build_solver, fft_diff  # noqa: E402

FIXTURES = HERE / "fixtures"

# The cmake arguments of the supported builds (see AGENTS.md / the udales-exec skill).
CMAKE_ARGS = {
    "intel": ["-DNETCDF_DIR=/gpfs/easybuild/prod/software/netCDF/4.9.2-iimpi-2023a",
              "-DNETCDF_FORTRAN_DIR=/gpfs/easybuild/prod/software/netCDF-Fortran/4.6.1-iimpi-2023a",
              "-DCMAKE_Fortran_COMPILER=mpiifort"],
    "gnu": ["-DNETCDF_DIR=/gpfs/easybuild/prod/software/netCDF/4.9.0-gompi-2022a",
            "-DNETCDF_FORTRAN_DIR=/gpfs/easybuild/prod/software/netCDF-Fortran/4.6.0-gompi-2022a",
            "-DCMAKE_Fortran_COMPILER=mpif90", "-DMPI_Fortran_COMPILER=mpif90"],
}

def _literal(text: str):
    low = text.lower().strip(".")
    if low in ("true", "t"):
        return True
    if low in ("false", "f"):
        return False
    for conv in (int, float):
        try:
            return conv(text)
        except ValueError:
            pass
    return text


def _parse_patch(items):
    patch = {}
    for item in items:
        key, _, val = item.partition("=")
        group, _, k = key.partition(".")
        patch.setdefault(group.upper(), {})[k] = _literal(val)
    return patch


# per-case run parameters and namelist extras for the committed cases that are not runnable as is
CASE_DEFAULTS = {
    "064": ({"nprocx": 2, "nprocy": 2, "nsteps": 6, "dt": 0.25},   # 64^3 with lEB: keep it small
            {"OUTPUT": {"lxytdump": False}}),                       # run shorter than the stats interval
    # the committed 101 cases: statistics interval (tstatsdump = 10) longer than the short run; tests/cases/101
    # also carries runmode = 1004 (the sparse-i,j,k self test, which writes no restart): RUN_COLDSTART = 1
    "tests/cases/101": ({}, {"RUN": {"runmode": 1}, "OUTPUT": {"lxytdump": False}}),
    "examples/101": ({}, {"OUTPUT": {"lxytdump": False}}),
    # warm start (committed restart decomposition 2x2, dtmax 1); stats and field dumps off for the short run
    "examples/102": ({"nprocx": 2, "nprocy": 2, "nsteps": 3, "dt": 1.0},
                     {"OUTPUT": {"lxytdump": False, "lfielddump": False, "ltdump": False}}),
}


# aliases: another name for a repository case with extra namelist overrides.  Both committed vegetation
# cases (525, 526) use itree_mode = 99, where sveg is never used; 526-mode2 runs 526 with itree_mode = 2, so
# that the absorbed shortwave (veg_forcing.nc.inp /sw) is read and used.
ALIASES = {"526-mode2": "526"}
CASE_DEFAULTS["526-mode2"] = ({}, {"TREES": {"itree_mode": 2}})


# restart files staged into the run directory of both sides (warm start: startfile = initd..._xxx_xxx)
STAGE = {"examples/102": "examples/102/warmstart_files"}


def make_case(name: str, args) -> CaseRun:
    """A CaseRun for a registry name, a fixture directory name or ``<tests/cases|examples>/NNN``."""
    # run parameters: defaults, then the fixture's harness.json, then the command line
    params = dict(nprocx=1, nprocy=1, nsteps=8, dt=0.5)
    params.update(CASE_DEFAULTS.get(name, ({}, {}))[0])
    if (FIXTURES / name / "harness.json").is_file():
        params.update(json.loads((FIXTURES / name / "harness.json").read_text()))
    params.update({k: getattr(args, k) for k in params if getattr(args, k) is not None})
    common = params
    fixture = FIXTURES / name
    if fixture.is_dir():
        # fixture dir "<base>_<NNN>" carries namoptions.<NNN>; a BASE file names the
        # repository case it overlays (exported at REF), else the dir is the whole case
        case = name.rsplit("_", 1)[1]
        if (fixture / "BASE").is_file():
            return CaseRun(case=case, source="ref", case_rel=(fixture / "BASE").read_text().strip(),
                           overlay=str(fixture), **common)
        return CaseRun(case=case, source=str(fixture), **common)
    base = ALIASES.get(name, name)
    if "/" in base:
        rel = base
    else:
        rel = f"tests/cases/{base}"
    extra = {g: dict(kv) for g, kv in CASE_DEFAULTS.get(base, ({}, {}))[1].items()}
    for g, kv in CASE_DEFAULTS.get(name, ({}, {}))[1].items():
        extra.setdefault(g, {}).update(kv)
    if base == "525":      # BCxm = 3 (driver inflow, forces idriver = 2) without driver files: not runnable as is
        extra.setdefault("DRIVER", {})["idriver"] = 0
        extra.setdefault("BC", {})["BCxm"] = 1
        extra.setdefault("RUN", {})["runmode"] = 1     # RUN_COLDSTART; the case's own runmode = 1005 is the MPI-operator self test
        extra.setdefault("OUTPUT", {}).update({"lxytdump": False, "ltdump": False})   # run shorter than tstatsdump
        extra.setdefault("TREES", {})["ltreedump"] = False                           # idem (tree statistics)
    return CaseRun(case=rel.rsplit("/", 1)[1], source="ref", case_rel=rel, extra=extra,
                   stage_dir=str(REPO_ROOT / STAGE[rel]) if rel in STAGE else "", **common)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cases", nargs="+", default=["300"],
                    help="300, 064, ..., a fixture name (timedep_300) or tests/cases/NNN|examples/NNN")
    ap.add_argument("--compiler", choices=["gnu", "intel"], default="gnu")
    ap.add_argument("--build-type", choices=["debug", "release"], default="debug")
    ap.add_argument("--fft-plan", choices=["estimate", "measure"], default="estimate",
                    help="FFTW planner of both builds. estimate (default for comparisons) is "
                         "deterministic; measure picks plans by timing, which makes 64-point "
                         "cases irreproducible even REF vs REF")
    ap.add_argument("--allow-fft-diff", action="store_true",
                    help="do not fail when src/modpois.f90 or 2decomp-fft differ from REF")
    ap.add_argument("--env-script", help="file sourced before cmake, make and mpiexec only "
                    "(e.g. tests/integration/netcdf_inputs/hx1_intel.sh)")
    ap.add_argument("--head-exe", help="use this solver as HEAD instead of building the worktree "
                    "(only meaningful with --fft-plan measure)")
    ap.add_argument("--ref-exe", help="use this REF solver instead of building one")
    ap.add_argument("--cmake-arg", action="append", default=None,
                    help="cmake argument(s) replacing the compiler preset (repeatable)")
    ap.add_argument("--workdir", help="scratch directory outside the repository (default: $TMPDIR/udales-bitwise)")
    ap.add_argument("--mpiexec", default=os.environ.get("MPIEXEC", "mpiexec"))
    ap.add_argument("--nprocx", type=int, default=None)
    ap.add_argument("--nprocy", type=int, default=None)
    ap.add_argument("--nsteps", type=int, default=None)
    ap.add_argument("--dt", type=float, default=None)
    ap.add_argument("--keep-text", dest="keep_text", action="store_true", default=False,
                    help="keep the converted in-scope text on the HEAD side (default: delete it, "
                         "the solver runs on NetCDF only; timedepsw/lw stay text)")
    ap.add_argument("--no-keep-text", dest="keep_text", action="store_false",
                    help="delete the converted text (the default)")
    ap.add_argument("--extra", action="append", default=[], metavar="GROUP.key=value",
                    help="namelist override applied to both sides (repeatable)")
    ap.add_argument("--perturb-new", action="append", default=[], metavar="GROUP.key=value",
                    help="patch the HEAD side's namelist only (harness self-test: must report differences)")
    ap.add_argument("--lstratstart", action="store_true",
                    help="run REF on each case from a cold start for 5 steps, stage its initd files on both "
                         "sides and run the pair with RUN.lstratstart=.true. and RUN.startfile=<that file>")
    ap.add_argument("--self-test", choices=["ref"], help="run the REF solver on both sides")
    ap.add_argument("--diagnose-noise", action="store_true",
                    help="after a difference, also run REF against REF (a difference there means "
                         "the build is not reproducible)")
    ap.add_argument("--row-check", action="store_true",
                    help="perturb each time row of each series of the timedep fixtures in turn; "
                         "every perturbation must change the restart files")
    args = ap.parse_args(argv)

    workdir = Path(args.workdir or Path(os.environ.get("TMPDIR", tempfile.gettempdir())) / "udales-bitwise")
    workdir.mkdir(parents=True, exist_ok=True)
    env_script = Path(args.env_script).resolve() if args.env_script else None
    cmake = args.cmake_arg if args.cmake_arg is not None else CMAKE_ARGS[args.compiler]

    try:
        diff_text = fft_diff()
        (workdir / "fft_diff.txt").write_text(diff_text)
        if diff_text.strip() and not args.allow_fft_diff:
            print(f"FAIL: src/modpois.f90 or 2decomp-fft differ from REF {REF_COMMIT} (diff in "
                  f"{workdir / 'fft_diff.txt'}); the FFT-plan patch and the comparison assume they "
                  "do not. Pass --allow-fft-diff to proceed anyway.")
            return 2
        if args.ref_exe:
            ref_exe, ref_info = Path(args.ref_exe), {}
        else:
            b = build_solver("ref", args.build_type, workdir, cmake, args.fft_plan, env_script)
            ref_exe, ref_info = b["exe"], b["info"]
        if args.self_test == "ref":
            new_exe, new_info = ref_exe, {"note": "REF on both sides"}
        elif args.head_exe:
            new_exe, new_info = Path(args.head_exe), {"note": "user-supplied executable"}
        else:
            b = build_solver("head", args.build_type, workdir, cmake, args.fft_plan, env_script)
            new_exe, new_info = b["exe"], b["info"]
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR building: {exc}")
        return 2
    log = (f"REF {REF_COMMIT}: {ref_exe} {ref_info}\nNEW: {new_exe} {new_info}\n"
           f"fft_plan={args.fft_plan} keep_text={args.keep_text} env_script={env_script}")
    print(log)
    (workdir / "bitwise.log").write_text(log + "\n")

    perturb = _parse_patch(args.perturb_new)
    extra = _parse_patch(args.extra)
    rc = 0
    for name in args.cases:
        t0 = time.time()
        try:
            run = make_case(name, args)
            for g, kv in extra.items():
                run.extra.setdefault(g, {}).update(kv)
            wd = workdir / args.compiler / args.build_type / name.replace("/", "_")
            if args.row_check:
                from rowcheck import mutations, run_row_check
                if not mutations(name):
                    print(f"{name}: no row check defined")
                    continue
                res = run_row_check(run, name, ref_exe, new_exe, wd, args.mpiexec, env_script)
                for label, changed in res.items():
                    print(f"  {label:14s} {'DIFFERENT (ok)' if changed else 'IDENTICAL  <-- dead row'}")
                if not all(res.values()):
                    rc = max(rc, 1)
                print(f"{name}: row check {'ok' if all(res.values()) else 'FAILED'} ({time.time() - t0:.1f} s)")
                continue
            if args.lstratstart:
                make_stratstart(run, ref_exe, wd / "strat-prep", args.mpiexec, env_script)
            diff = run_pair(run, ref_exe, new_exe, wd, args.mpiexec, args.keep_text,
                            perturb or None, env_script)
            status = "IDENTICAL" if not diff else "DIFFERENT: " + ", ".join(diff)
            print(f"{name}: {status} ({time.time() - t0:.1f} s)")
            if diff:
                rc = max(rc, 1)
                st = diff_stats(*pair_dirs(run, wd))
                if st:
                    print(f"  relative L-inf per file: max {max(v[0] for v in st.values()):.3e}, "
                          f"absolute max {max(v[1] for v in st.values()):.3e} ({len(st)} files)")
                if args.diagnose_noise and args.self_test != "ref":
                    nd = run_pair(run, ref_exe, ref_exe, wd.with_name(wd.name + "-noise"),
                                  args.mpiexec, True, None, env_script)
                    print(f"  noise diagnostic, REF vs REF: "
                          f"{'IDENTICAL' if not nd else 'DIFFERENT: ' + ', '.join(nd)}")
        except Exception as exc:  # noqa: BLE001 - report and continue with the next case
            print(f"ERROR {name}: {exc}")
            rc = max(rc, 2)
    return rc


if __name__ == "__main__":
    sys.exit(main())
