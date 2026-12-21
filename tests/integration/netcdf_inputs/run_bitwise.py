#!/usr/bin/env python3
"""Bit-for-bit REF (text inputs) vs HEAD (NetCDF inputs) campaign driver.

Examples (from the repository root, with the modules the HEAD build used loaded):

  # GNU, debug: build REF once (cached under --workdir), run two cases
  python tests/integration/netcdf_inputs/run_bitwise.py --compiler gnu --build-type debug \
      --cases 300 timedep_300 --workdir ~/tmp/bitwise

  # any committed case at REF, e.g. an example, with its own decomposition
  python tests/integration/netcdf_inputs/run_bitwise.py --cases examples/001 --nprocx 2 --nprocy 2

  # self-test of the harness: REF against REF
  python tests/integration/netcdf_inputs/run_bitwise.py --self-test ref --cases 300

Exit status 0: every case byte-identical; 1: a difference; 2: a run failed;
3: a difference on a case where REF does not reproduce itself (noisy: see README).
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
from bitwise import CaseRun, pair_dirs, rel_diff, run_pair  # noqa: E402
from ref import REF_COMMIT, REPO_ROOT, build_ref_solver  # noqa: E402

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
# HEAD build directory of each (compiler, build type) as tools/build_executable.sh and the
# GNU recipe leave it.
HEAD_BUILD = {("intel", "debug"): "debug", ("intel", "release"): "release",
              ("gnu", "debug"): "gnu-debug", ("gnu", "release"): "gnu-release"}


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


def make_case(name: str, args) -> CaseRun:
    """A CaseRun for a registry name, a fixture directory name or ``<tests/cases|examples>/NNN``."""
    # run parameters: defaults, then the fixture's harness.json, then the command line
    params = dict(nprocx=1, nprocy=1, nsteps=8, dt=0.5)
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
    if "/" in name:
        rel = name
    else:
        rel = f"tests/cases/{name}"
    extra = {}
    if name == "525":      # idriver=2 without driver files: not runnable as is
        extra = {"INLET": {"idriver": 0}}
    return CaseRun(case=rel.rsplit("/", 1)[1], source="ref", case_rel=rel, extra=extra, **common)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cases", nargs="+", default=["300"],
                    help="300, 064, ..., a fixture name (timedep_300) or tests/cases/NNN|examples/NNN")
    ap.add_argument("--compiler", choices=["gnu", "intel"], default="gnu")
    ap.add_argument("--build-type", choices=["debug", "release"], default="debug")
    ap.add_argument("--head-exe", help="HEAD solver (default: build/<dir>/u-dales of the repository)")
    ap.add_argument("--ref-exe", help="use this REF solver instead of building one")
    ap.add_argument("--cmake-arg", action="append", default=None,
                    help="extra cmake argument(s) replacing the compiler preset (repeatable)")
    ap.add_argument("--workdir", help="scratch directory outside the repository (default: $TMPDIR/udales-bitwise)")
    ap.add_argument("--mpiexec", default=os.environ.get("MPIEXEC", "mpiexec"))
    ap.add_argument("--nprocx", type=int, default=None)
    ap.add_argument("--nprocy", type=int, default=None)
    ap.add_argument("--nsteps", type=int, default=None)
    ap.add_argument("--dt", type=float, default=None)
    ap.add_argument("--keep-text", dest="keep_text", action="store_true", default=True,
                    help="keep the in-scope text on the HEAD side (default until the solver reads NetCDF, Task 10)")
    ap.add_argument("--no-keep-text", dest="keep_text", action="store_false",
                    help="delete the converted text: the solver must read NetCDF")
    ap.add_argument("--extra", action="append", default=[], metavar="GROUP.key=value",
                    help="namelist override applied to both sides (repeatable)")
    ap.add_argument("--perturb-new", action="append", default=[], metavar="GROUP.key=value",
                    help="patch the HEAD side's namelist only (harness self-test: must report differences)")
    ap.add_argument("--self-test", choices=["ref"], help="run the REF solver on both sides")
    args = ap.parse_args(argv)

    workdir = Path(args.workdir or Path(os.environ.get("TMPDIR", tempfile.gettempdir())) / "udales-bitwise")
    workdir.mkdir(parents=True, exist_ok=True)
    cmake = args.cmake_arg if args.cmake_arg is not None else CMAKE_ARGS[args.compiler]
    ref_exe = Path(args.ref_exe) if args.ref_exe else build_ref_solver(args.build_type, workdir, cmake)
    head_dir = HEAD_BUILD[(args.compiler, args.build_type)]
    head_exe = Path(args.head_exe or REPO_ROOT / "build" / head_dir / "u-dales")
    new_exe = ref_exe if args.self_test == "ref" else head_exe
    print(f"REF {REF_COMMIT}: {ref_exe}\nNEW: {new_exe}\nkeep_text={args.keep_text}")

    perturb = _parse_patch(args.perturb_new)
    extra = _parse_patch(args.extra)
    rc = 0
    for name in args.cases:
        run = make_case(name, args)
        for g, kv in extra.items():
            run.extra.setdefault(g, {}).update(kv)
        t0 = time.time()
        try:
            diff = run_pair(run, ref_exe, new_exe, workdir / args.compiler / args.build_type / name.replace("/", "_"),
                            args.mpiexec, args.keep_text, perturb or None)
        except Exception as exc:  # noqa: BLE001 - report and continue with the next case
            print(f"ERROR {name}: {exc}")
            rc = max(rc, 2)
            continue
        status = "IDENTICAL" if not diff else "DIFFERENT: " + ", ".join(diff)
        print(f"{name}: {status} ({time.time() - t0:.1f} s)")
        if diff:
            rc = max(rc, 1)
            wd = workdir / args.compiler / args.build_type / name.replace("/", "_")
            rd = rel_diff(*pair_dirs(run, wd))
            if rd:
                print(f"  relative L-inf per file: max {max(rd.values()):.3e} "
                      f"(min {min(rd.values()):.3e}, {len(rd)} files)")
            if args.self_test != "ref":
                # noise floor: does the REF solver reproduce itself on this case?
                nd = run_pair(run, ref_exe, ref_exe, wd.with_name(wd.name + "-noise"),
                              args.mpiexec, args.keep_text)
                if nd:
                    nrd = rel_diff(*pair_dirs(run, wd.with_name(wd.name + "-noise")))
                    print(f"  NOISY CASE: REF vs REF also differs ({len(nd)} files, max rel "
                          f"{max(nrd.values()):.3e}): the byte gate does not apply here "
                          "(FFTW_MEASURE plans are timing dependent); use the relative "
                          "difference against this noise floor")
                    rc = max(rc, 3)
    return rc


if __name__ == "__main__":
    sys.exit(main())
