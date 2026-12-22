"""Solver builds for the bit-for-bit NetCDF-input checks: the pinned reference (REF, text
inputs) and the code under test (HEAD, the current worktree incl. uncommitted edits).

``REF_COMMIT`` is the last master commit that reads the text inputs. A solver frozen there
diverges legitimately at the first results-changing PR, so this harness is temporary (it is
removed after the NetCDF-input PR merges).

Nothing here writes inside the repository: both source trees are out-of-repo copies under a
caller-given ``workdir`` (REF from ``git archive``, HEAD from the worktree's files) and the
builds are cached there. The repository's ``build/*`` is never used or modified.

FFT plans: the pressure solver plans its transforms with ``FFTW_MEASURE`` (``src/modpois.f90``,
``2decomp-fft/src/fft_fftw3.f90``). The plan chosen depends on timings, so a 64-point case is
not reproducible even REF against REF. For comparisons both copies are therefore built with
``FFTW_ESTIMATE`` (a deterministic planner): ``fft_plan="estimate"``. Those builds exist only
for the comparison; they are never installed or used for production runs.
"""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
import unittest
from pathlib import Path
from typing import Dict, List, Optional

REF_COMMIT = "2a43b168"     # last master commit with text inputs
REPO_ROOT = Path(__file__).resolve().parents[3]

# What the CMake build needs from a source tree.
BUILD_FILES = ["CMakeLists.txt", "downloadFindFFTW.cmake.in", "cmake", "src"]
# FFTW_MEASURE -> FFTW_ESTIMATE: file -> number of occurrences that must be found (both trees).
FFT_PATCH = {"src/modpois.f90": 10, "2decomp-fft/src/fft_fftw3.f90": 1}
FFT_DIFF_PATHS = ["src/modpois.f90", "2decomp-fft"]


def _git(*args: str, cwd: Optional[Path] = None, **kw) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=str(cwd or REPO_ROOT), capture_output=True, **kw)


def ref_available() -> bool:
    """True when REF_COMMIT is in the object database."""
    return _git("cat-file", "-e", f"{REF_COMMIT}^{{commit}}").returncode == 0


def ref_problem() -> Optional[str]:
    """Why REF cannot be used and the caller may skip: ``None`` when it is available, a reason when
    there is no git repository or the clone is shallow. Any other git failure (git missing, a broken
    repository, REF absent from a full clone) raises ``RuntimeError``."""
    if _git("rev-parse", "--git-dir").returncode != 0:
        return "no git repository"
    shallow = _git("rev-parse", "--is-shallow-repository")
    if shallow.returncode == 0 and shallow.stdout.decode().strip() == "true":
        return "shallow clone"
    if ref_available():
        return None
    raise RuntimeError(f"REF commit {REF_COMMIT} is not in this (full) clone, or git failed: "
                       "fetch it (git fetch origin) or check the repository")


def _require_ref() -> None:
    """Skip (``unittest.SkipTest``) without a usable history, except when the ``CI`` or
    ``UDALES_REQUIRE_REF`` environment variable is set: then a missing REF is a failure."""
    why = ref_problem()
    if why is None:
        return
    msg = f"REF commit {REF_COMMIT} is not available ({why}): fetch full history (git fetch --unshallow)"
    if os.environ.get("CI") or os.environ.get("UDALES_REQUIRE_REF"):
        raise RuntimeError(msg + "; CI / UDALES_REQUIRE_REF is set, so this is a failure, not a skip")
    raise unittest.SkipTest(msg)


def export_ref_case(case_rel: str, dest: Path) -> Path:
    """Extract ``case_rel`` (e.g. ``tests/cases/300``) as of REF_COMMIT below ``dest``.

    Returns ``dest/case_rel``. Raises unittest.SkipTest when REF is not in the clone.
    """
    _require_ref()
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    archive = subprocess.run(["git", "archive", REF_COMMIT, case_rel], cwd=str(REPO_ROOT),
                             capture_output=True)
    if archive.returncode != 0:
        raise RuntimeError(f"git archive {REF_COMMIT} {case_rel} failed: "
                           f"{archive.stderr.decode(errors='replace')}")
    untar = subprocess.run(["tar", "-x", "-C", str(dest)], input=archive.stdout,
                           capture_output=True)
    if untar.returncode != 0:
        raise RuntimeError(f"tar -x failed: {untar.stderr.decode(errors='replace')}")
    out = dest / case_rel
    if not out.is_dir():
        raise RuntimeError(f"{case_rel} does not exist at {REF_COMMIT}")
    return out


# ---------------------------------------------------------------- environment-aware commands

def env_cmd(cmd: List[str], env_script: Optional[Path]) -> List[str]:
    """``cmd`` run after sourcing ``env_script`` (modules for the compiler family), so the
    Python interpreter itself never runs under that environment."""
    if not env_script:
        return list(cmd)
    # the script's stdout is discarded (module prints there); its stderr is kept: it ends up in the
    # caller's log (build.log for builds, run.log for runs), where a module warning belongs
    return ["bash", "-c", 'source "$1" >/dev/null || exit 97; shift; exec "$@"',
            "env_script", str(env_script), *cmd]


# ---------------------------------------------------------------- source trees

def apply_fft_plan(tree: Path, fft_plan: str) -> None:
    """``estimate``: s/FFTW_MEASURE/FFTW_ESTIMATE/g in the two files; the replacement counts
    are asserted (a different count means the FFT code changed: fail loudly)."""
    if fft_plan == "measure":
        return
    if fft_plan != "estimate":
        raise ValueError(f"fft_plan must be 'estimate' or 'measure', not {fft_plan!r}")
    for rel, expected in FFT_PATCH.items():
        p = Path(tree) / rel
        text = p.read_text()
        n = text.count("FFTW_MEASURE")
        if n != expected:
            raise RuntimeError(f"{p}: found {n} FFTW_MEASURE, expected {expected}: the FFT planner "
                               "code changed; update FFT_PATCH in ref.py after checking it")
        p.write_text(text.replace("FFTW_MEASURE", "FFTW_ESTIMATE"))


def _submodule_into(tree: Path, sha: str) -> None:
    """2decomp-fft at ``sha`` from the repository's own submodule checkout (no network)."""
    sub = REPO_ROOT / "2decomp-fft"
    if _git("cat-file", "-e", f"{sha}^{{commit}}", cwd=sub).returncode != 0:
        raise RuntimeError(f"2decomp-fft commit {sha} is not in {sub}: run "
                           "'git submodule update --init 2decomp-fft'")
    dst = Path(tree) / "2decomp-fft"
    shutil.rmtree(dst, ignore_errors=True)
    dst.mkdir(parents=True)
    arc = subprocess.run(["git", "archive", sha], cwd=str(sub), capture_output=True)
    if arc.returncode != 0:
        raise RuntimeError(f"git archive of 2decomp-fft {sha} failed")
    subprocess.run(["tar", "-x", "-C", str(dst)], input=arc.stdout, check=True)


def _gitlink(rev: Optional[str]) -> str:
    """SHA of the 2decomp-fft submodule at ``rev`` (None: the index, i.e. the worktree)."""
    if rev:
        out = _git("ls-tree", rev, "2decomp-fft").stdout.split()
        return out[2].decode() if len(out) >= 3 else ""
    out = _git("ls-files", "-s", "2decomp-fft").stdout.split()
    return out[1].decode() if len(out) >= 2 else ""


def tree_info() -> Dict[str, object]:
    """HEAD sha and whether the worktree has uncommitted changes (for the run log)."""
    sha = _git("rev-parse", "HEAD").stdout.decode().strip()
    dirty = bool(_git("status", "--porcelain", "--untracked-files=no").stdout.strip())
    untracked = [p for p in _git("ls-files", "--others", "--exclude-standard", "-z", "--", *BUILD_FILES
                                 ).stdout.decode().split("\0") if p]
    return {"sha": sha, "dirty": dirty or bool(untracked), "untracked_build_files": untracked}


def fft_diff() -> str:
    """``git diff REF_COMMIT -- src/modpois.f90 2decomp-fft`` against the worktree."""
    return _git("diff", REF_COMMIT, "--", *FFT_DIFF_PATHS).stdout.decode(errors="replace")


def prepare_tree(which: str, dest: Path, fft_plan: str) -> Path:
    """Write the build sources of ``which`` (``ref`` | ``head``) into ``dest`` and patch the plans.

    ``ref``: ``git archive REF_COMMIT``. ``head``: the worktree's files (tracked, plus
    untracked-but-not-ignored ones so new sources count; uncommitted edits included).
    """
    dest = Path(dest)
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    if which == "ref":
        _require_ref()
        arc = subprocess.run(["git", "archive", REF_COMMIT, *BUILD_FILES], cwd=str(REPO_ROOT),
                             capture_output=True)
        if arc.returncode != 0:
            raise RuntimeError("git archive failed: " + arc.stderr.decode(errors="replace"))
        subprocess.run(["tar", "-x", "-C", str(dest)], input=arc.stdout, check=True)
        _submodule_into(dest, _gitlink(REF_COMMIT))
    elif which == "head":
        out = _git("ls-files", "-z", "--cached", "--others", "--exclude-standard", "--",
                   *BUILD_FILES).stdout.decode()
        for rel in sorted({p for p in out.split("\0") if p}):
            src = REPO_ROOT / rel
            if not src.is_file():       # deleted in the worktree
                continue
            (dest / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest / rel)
        _submodule_into(dest, _gitlink(None))
    else:
        raise ValueError(which)
    apply_fft_plan(dest, fft_plan)
    return dest


def tree_hash(tree: Path) -> str:
    h = hashlib.sha1()
    for p in sorted(Path(tree).rglob("*")):
        if p.is_file():
            h.update(str(p.relative_to(tree)).encode())
            h.update(p.read_bytes())
    return h.hexdigest()[:12]


# ---------------------------------------------------------------- builds

def cache_key(which: str, ident: str, build_type: str, cmake_args: List[str], fft_plan: str) -> str:
    """Directory name of a cached build: what is built (REF commit / HEAD tree hash), the build
    type, a hash of the sorted cmake arguments and the source-patch variant (FFT plan). The
    compiler is not guessed: it is read from the CMake cache after configuring and checked
    against the one stored with the build (see ``build_solver``)."""
    args = hashlib.sha1("\0".join(sorted(cmake_args)).encode()).hexdigest()[:8]
    return f"{which}-{ident}-{build_type.lower()}-{args}-{fft_plan}"


def stage_name(which: str, build_type: str, cmake_args: List[str], fft_plan: str) -> str:
    """Directory name of a build's source copy: includes the Fortran compiler named by the cmake
    arguments (``mpiifort``, ``mpif90``) and the argument hash, so a GNU and an Intel build (or a
    debug and a release build) in one ``workdir`` never share, and never delete, a source tree."""
    comp = next((a.split("=", 1)[1] for a in cmake_args if a.startswith("-DCMAKE_Fortran_COMPILER=")),
                "default")
    comp = re.sub(r"[^A-Za-z0-9_.+-]", "_", Path(comp).name)
    args = hashlib.sha1("\0".join(sorted(cmake_args)).encode()).hexdigest()[:8]
    return f"{which}-src-{fft_plan}-{build_type.lower()}-{comp}-{args}"


def _cmake_compiler(build: Path) -> str:
    for line in (build / "CMakeCache.txt").read_text().splitlines():
        m = re.match(r"CMAKE_Fortran_COMPILER:\w+=(.*)", line)
        if m:
            return m.group(1)
    raise RuntimeError(f"no CMAKE_Fortran_COMPILER in {build}/CMakeCache.txt")


def _compiler_id(compiler: str, env_script: Optional[Path]) -> str:
    banner = subprocess.run(env_cmd([compiler, "--version"], env_script), capture_output=True,
                            text=True).stdout
    return f"{compiler}|{hashlib.sha1(banner.encode()).hexdigest()[:10]}"


def build_solver(which: str, build_type: str, workdir: Path, cmake_args: List[str],
                 fft_plan: str = "estimate", env_script: Optional[Path] = None
                 ) -> Dict[str, object]:
    """Build (or reuse) the solver of ``which`` (``ref``|``head``); returns a dict with ``exe``,
    ``compiler`` and ``info`` (sha, dirty flag, source hash).

    The sources are an out-of-repo copy under ``workdir`` (``<which>-src-<fft>-<type>-<compiler>-<args>``, so
    builds of different compilers or types can run side by side). The copy is removed after a
    successful build and kept for inspection when the build fails. A cached build is reused only when its sources hash, the cmake arguments, the FFT
    plan, the build type and the compiler (from the build's CMake cache, with its version
    banner under ``env_script``) are unchanged.
    """
    workdir = Path(workdir).resolve()
    if workdir == REPO_ROOT or REPO_ROOT in workdir.parents:
        raise ValueError(f"workdir {workdir} is inside the repository {REPO_ROOT}: "
                         "worktrees and temporary files must live outside it")
    stage = workdir / stage_name(which, build_type, cmake_args, fft_plan)
    tree = prepare_tree(which, stage, fft_plan)
    ident = REF_COMMIT if which == "ref" else tree_hash(tree)
    root = workdir / cache_key(which, ident, build_type, cmake_args, fft_plan)
    build, exe, marker = root / "build", root / "build" / "u-dales", root / "compiler.txt"
    info = {"which": which, "ident": ident, "fft_plan": fft_plan}
    if which == "head":
        info.update(tree_info())
    if exe.is_file() and marker.is_file() and (build / "CMakeCache.txt").is_file():
        compiler = _cmake_compiler(build)
        if marker.read_text() == _compiler_id(compiler, env_script):
            shutil.rmtree(stage, ignore_errors=True)
            return {"exe": exe, "compiler": marker.read_text(), "info": info}
    shutil.rmtree(root, ignore_errors=True)
    build.mkdir(parents=True)
    log = root / "build.log"
    with open(log, "w") as lg:
        for cmd in (["cmake", f"-DCMAKE_BUILD_TYPE={build_type.capitalize()}", *cmake_args, str(tree)],
                    ["make", "-j4"]):
            lg.write("$ " + " ".join(cmd) + "\n")
            lg.flush()
            r = subprocess.run(env_cmd(cmd, env_script), cwd=str(build), stdout=lg,
                               stderr=subprocess.STDOUT)
            if r.returncode != 0:
                tail = "\n".join(log.read_text().splitlines()[-30:])
                raise RuntimeError(f"{which} build failed ({cmd[0]}); see {log}:\n{tail}")
    if not exe.is_file():
        raise RuntimeError(f"{which} build produced no {exe}")
    marker.write_text(_compiler_id(_cmake_compiler(build), env_script))
    shutil.rmtree(stage, ignore_errors=True)
    return {"exe": exe, "compiler": marker.read_text(), "info": info}


def build_ref_solver(build_type: str, workdir: Path, cmake_args: List[str],
                     fft_plan: str = "estimate", env_script: Optional[Path] = None) -> Path:
    """The REF executable (see ``build_solver``)."""
    return build_solver("ref", build_type, workdir, cmake_args, fft_plan, env_script)["exe"]
