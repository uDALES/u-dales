from __future__ import annotations

from pathlib import Path
import atexit
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = Path(__file__).resolve().parents[3]
PYTHON_DIR = REPO_ROOT / "tools" / "python"

# Base directory for test scratch space. Defaults to the OS temp dir (robust on
# read-only or OneDrive-synced checkouts, where an in-tree .tmp can't be
# created); override with UDALES_TEST_TMPDIR to place it elsewhere.
TEST_TMP_DIR = Path(os.environ.get("UDALES_TEST_TMPDIR") or tempfile.gettempdir())

# The numba-JIT direct-shortwave ray tracers are slow (compilation + tracing)
# and blow past the normal per-module timeout in `unittest discover`. Gate them
# so ordinary discovery stays bounded. They run in CI only via the
# `experimental` suites in tests/test_suites.yml, which set
# UDALES_RUN_SLOW_TESTS=1; the default `supported` PR gate leaves it unset and
# skips them. Set UDALES_RUN_SLOW_TESTS=1 to include them locally.
RUN_SLOW_TESTS = os.environ.get("UDALES_RUN_SLOW_TESTS", "").strip().lower() not in (
    "",
    "0",
    "false",
    "no",
)
requires_slow_tests = unittest.skipUnless(
    RUN_SLOW_TESTS,
    "slow numba direct-shortwave integration test; set UDALES_RUN_SLOW_TESTS=1 to run",
)

class _CaseDir:
    def __init__(self, path: Path):
        self.name = str(path)
        self._path = path

    def cleanup(self) -> None:
        shutil.rmtree(self._path, ignore_errors=True)

def copy_case(source: Path) -> tuple[_CaseDir, Path]:
    TEST_TMP_DIR.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="udales_case_", dir=TEST_TMP_DIR))
    temp_dir = _CaseDir(root)
    case_dir = root / source.name
    shutil.copytree(source, case_dir)
    return temp_dir, case_dir


# ---------------------------------------------------------------- legacy text cases
#
# The committed cases hold their solver inputs as NetCDF (#437). Converter and
# legacy-reader tests need the *text* those inputs were converted from, so they
# take it from the last commit that still had it (REF_COMMIT, the same one the
# bit-for-bit harness uses) via `git archive`. A checkout without that commit
# (shallow clone) skips those tests; CI fetches full history.

def _ref_module():
    path = REPO_ROOT / "tests" / "integration" / "netcdf_inputs" / "ref.py"
    spec = importlib.util.spec_from_file_location("_netcdf_inputs_ref", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_LEGACY_ROOT: Path | None = None


def legacy_case(rel: str) -> Path:
    """Directory of ``rel`` (e.g. ``tests/cases/101``) as it was at REF, with text inputs.

    Exported once per process into a scratch directory removed at exit; callers must not
    modify it (use ``copy_case``). Raises ``unittest.SkipTest`` when REF is unavailable.
    """
    global _LEGACY_ROOT
    ref = _ref_module()
    if _LEGACY_ROOT is None:
        TEST_TMP_DIR.mkdir(parents=True, exist_ok=True)
        _LEGACY_ROOT = Path(tempfile.mkdtemp(prefix="udales_legacy_", dir=TEST_TMP_DIR))
        atexit.register(shutil.rmtree, _LEGACY_ROOT, ignore_errors=True)
    out = _LEGACY_ROOT / rel
    if not out.is_dir():
        ref.export_ref_case(rel, _LEGACY_ROOT)
    return out


class LegacyTree:
    """``LegacyTree("tests/cases") / "101"`` -> ``legacy_case("tests/cases/101")`` (lazy)."""

    def __init__(self, rel: str):
        self.rel = rel

    def __truediv__(self, name: str) -> Path:
        return legacy_case(f"{self.rel}/{name}")
