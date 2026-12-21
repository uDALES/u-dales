"""Pinned reference solver (REF, text inputs) for the bit-for-bit NetCDF-input checks.

``REF_COMMIT`` is the last master commit that reads the text inputs. A solver frozen
there diverges legitimately at the first results-changing PR, so this harness is
temporary (it is removed after the NetCDF-input PR merges).

Nothing here writes inside the repository: the REF source worktree and its build live
under a caller-given ``workdir``.
"""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
import unittest
from pathlib import Path
from typing import List, Optional

REF_COMMIT = "2a43b168"     # last master commit with text inputs
REPO_ROOT = Path(__file__).resolve().parents[3]


def _git(*args: str, cwd: Optional[Path] = None, **kw) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=str(cwd or REPO_ROOT),
                          capture_output=True, **kw)


def ref_available() -> bool:
    """True when REF_COMMIT is in the object database (false on a shallow CI clone)."""
    return _git("cat-file", "-e", f"{REF_COMMIT}^{{commit}}").returncode == 0


def _require_ref() -> None:
    if not ref_available():
        raise unittest.SkipTest(
            f"REF commit {REF_COMMIT} is not available (shallow clone?): "
            "fetch full history (git fetch --unshallow)")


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


def _fortran_compiler(cmake_args: List[str]) -> str:
    for a in cmake_args:
        m = re.match(r"-DCMAKE_Fortran_COMPILER(?::\w+)?=(.*)", a)
        if m:
            return m.group(1)
    return os.environ.get("FC") or ("mpiifort" if shutil.which("mpiifort") else "mpif90")


def compiler_id(cmake_args: List[str]) -> str:
    """Short id of the Fortran compiler a build with ``cmake_args`` would use:
    its name plus a hash of its ``--version`` banner (so a module change re-keys the cache)."""
    fc = _fortran_compiler(cmake_args)
    try:
        banner = subprocess.run([fc, "--version"], capture_output=True, text=True,
                                timeout=60).stdout
    except (OSError, subprocess.TimeoutExpired):
        banner = ""
    return f"{Path(fc).name}-{hashlib.sha1(banner.encode()).hexdigest()[:8]}"


def _checkout_submodule(src: Path) -> None:
    """Populate ``src/2decomp-fft``: copy the repository's checkout when it is at the commit
    REF pins (no network), else ``git submodule update --init``."""
    pinned = _git("ls-tree", REF_COMMIT, "2decomp-fft").stdout.split()
    pinned_sha = pinned[2].decode() if len(pinned) >= 3 else ""
    have = _git("rev-parse", "HEAD", cwd=REPO_ROOT / "2decomp-fft")
    if have.returncode == 0 and have.stdout.decode().strip() == pinned_sha:
        dst = src / "2decomp-fft"
        shutil.rmtree(dst, ignore_errors=True)
        shutil.copytree(REPO_ROOT / "2decomp-fft", dst, ignore=shutil.ignore_patterns(".git"))
        return
    r = _git("submodule", "update", "--init", "2decomp-fft", cwd=src)
    if r.returncode != 0:
        raise RuntimeError("cannot populate 2decomp-fft for the REF build: "
                           + r.stderr.decode(errors="replace"))


def build_ref_solver(build_type: str, workdir: Path, cmake_args: List[str]) -> Path:
    """Build the solver at REF_COMMIT and return the executable.

    The source is a detached ``git worktree`` under ``workdir`` (never inside a
    repository folder), removed once the build has finished. The build is cached in
    ``workdir`` by (commit, build_type, compiler id). ``cmake_args`` are the same
    arguments as the HEAD build (NETCDF dirs, compiler); the environment (modules)
    must be the one the HEAD build used.
    """
    _require_ref()
    workdir = Path(workdir).resolve()
    if REPO_ROOT in workdir.parents or workdir == REPO_ROOT:
        raise ValueError(f"workdir {workdir} is inside the repository {REPO_ROOT}: "
                         "worktrees and temporary files must live outside it")
    key = f"ref-{REF_COMMIT}-{build_type.lower()}-{compiler_id(cmake_args)}"
    root = workdir / key
    build = root / "build"
    exe = build / "u-dales"
    if exe.is_file():
        return exe
    src = root / "src"
    root.mkdir(parents=True, exist_ok=True)
    if src.exists():
        _git("worktree", "remove", "--force", str(src))
        shutil.rmtree(src, ignore_errors=True)
    add = _git("worktree", "add", "--detach", str(src), REF_COMMIT)
    if add.returncode != 0:
        raise RuntimeError(f"git worktree add failed: {add.stderr.decode(errors='replace')}")
    try:
        _checkout_submodule(src)
        build.mkdir(parents=True, exist_ok=True)
        cm_type = build_type.capitalize()
        log = root / "build.log"
        with open(log, "w") as lg:
            for cmd in (["cmake", f"-DCMAKE_BUILD_TYPE={cm_type}", *cmake_args, str(src)],
                        ["make", "-j4"]):
                lg.write("$ " + " ".join(cmd) + "\n")
                lg.flush()
                r = subprocess.run(cmd, cwd=str(build), stdout=lg, stderr=subprocess.STDOUT)
                if r.returncode != 0:
                    tail = "\n".join(log.read_text().splitlines()[-30:])
                    raise RuntimeError(f"REF build failed ({' '.join(cmd[:1])}); see {log}:\n{tail}")
    finally:
        _git("worktree", "remove", "--force", str(src))
        shutil.rmtree(src, ignore_errors=True)
        _git("worktree", "prune")
    if not exe.is_file():
        raise RuntimeError(f"REF build produced no {exe}")
    return exe
