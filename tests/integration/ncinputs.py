"""Helpers for integration tests that stage a committed case and change its inputs (#437).

The committed cases carry their solver inputs as NetCDF (``udales.nc.inp.NNN`` ...). A test
that edits namoptions (nsv, libm, grid) or the initial profiles/forcing of a staged copy
rebuilds those files with :func:`restage_inputs`, which keeps their data, applies the edits
and re-stamps the signature from the edited namoptions. The solver's signature check stays
strict; nothing here relaxes it.

Because the signature is re-stamped, :func:`restage_inputs` itself must not let a stale file
through: it REFUSES (``ValueError``) a change of ``itot``, ``jtot``, ``ktot``, ``xlen`` or ``ylen``
(against the grid the existing files were built for) when the case has ``/ibm`` point lists,
whose 1-based indices belong to that grid. It validates only that; the writer checks array
shapes against the new namoptions (``ktot``, ``nsv``), nothing checks that the geometry or the
profiles still make physical sense. Rebuild such a case with the preprocessing instead.

The module also holds the helpers that tests share for the *legacy text* of a case: the cases
were converted to NetCDF at ``REF_COMMIT`` (the last master commit that read text inputs), and a
test of the converter or of a text-era reference solver takes the text from there
(:func:`export_ref_case`, a ``git archive``; stable for as long as that commit is in the history).
:func:`patch_namoptions` edits a staged namelist file.
"""
from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path
from typing import Dict, List, Optional

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "tools" / "python"))

from udbase import write_input_groups  # noqa: E402
from udbase_inputs.legacy import load_case_config  # noqa: E402
from udbase_inputs.ncio import read_input_file  # noqa: E402
from udbase_inputs.schema import COMPONENT, FILES, file_name, group_path  # noqa: E402

REF_COMMIT = "2a43b168"     # last master commit with text solver inputs

#: component files first: a forcing file records the id of the component it drives
KINDS = tuple(k for k in FILES if k not in COMPONENT) + tuple(k for k in FILES if k in COMPONENT)


def restage_inputs(case_dir, expnr, edits=None):
    """Rewrite the NetCDF input files of a staged case against its current namoptions.

    ``edits`` is ``{kind: {group: {variable: array}}}``: variables replaced (or added) in the
    existing groups, e.g. ``{"udales": {"/init": {"u": zeros}}}``. Every other variable is
    carried over unchanged. A kind that does not exist yet is created from its edits alone.
    Returns ``{kind: path}``. Raises ``ValueError`` (from the writer) when the data does not fit
    the new namoptions, e.g. a changed ``ktot``.
    """
    case_dir, expnr, edits = Path(case_dir), str(expnr), edits or {}
    for kind in edits:
        if kind not in KINDS:
            raise ValueError(f"unknown input kind {kind!r}; expected one of {KINDS}")
    data = {}
    old = case_dir / file_name("udales", expnr)
    if old.is_file():
        _, odata, oattrs = read_input_file(old)
        ibm_prefix = group_path("udales", "ibm")
        if any(g.startswith(ibm_prefix) for g in odata):
            cfg = load_case_config(case_dir, expnr)
            now = {"itot": cfg.itot, "jtot": cfg.jtot, "ktot": cfg.ktot, "xlen": cfg.xlen, "ylen": cfg.ylen}
            changed = {k: (float(oattrs[f"sig_{k}"]), float(v)) for k, v in now.items()
                       if float(oattrs[f"sig_{k}"]) != float(v)}
            if changed:
                raise ValueError(
                    f"{old}: the case has {ibm_prefix} point lists (1-based indices on the grid they were built "
                    f"for) and namoptions changes the grid/domain {changed} (file, namoptions): restaging "
                    "would stamp stale indices as valid; regenerate the IBM inputs instead")
    for kind in KINDS:
        path = case_dir / file_name(kind, expnr)
        if path.is_file():
            data[kind] = {g: dict(v) for g, v in read_input_file(path)[1].items() if v}
            path.unlink()
    for kind, groups in edits.items():
        for group, variables in groups.items():
            data.setdefault(kind, {}).setdefault(group, {}).update(variables)
    out = {}
    for kind in KINDS:
        if kind in data:
            out[kind] = write_input_groups(case_dir, kind, data[kind], expnr=expnr)
    return out


# ---------------------------------------------------------------- legacy text of a case (REF_COMMIT)

def _git(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=str(REPO_ROOT), capture_output=True)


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


def require_ref() -> None:
    """Skip (``unittest.SkipTest``) without a usable history, except when the ``CI`` or
    ``UDALES_REQUIRE_REF`` environment variable is set: then a missing REF is a failure."""
    why = ref_problem()
    if why is None:
        return
    msg = f"REF commit {REF_COMMIT} is not available ({why}): fetch full history (git fetch --unshallow)"
    if os.environ.get("CI") or os.environ.get("UDALES_REQUIRE_REF"):
        raise RuntimeError(msg + "; CI / UDALES_REQUIRE_REF is set, so this is a failure, not a skip")
    raise unittest.SkipTest(msg)


def export_ref_case(case_rel: str, dest) -> Path:
    """Extract ``case_rel`` (e.g. ``tests/cases/300``) as of REF_COMMIT below ``dest``.

    Returns ``dest/case_rel``. Raises unittest.SkipTest when REF is not in the clone.
    """
    require_ref()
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


def env_cmd(cmd: List[str], env_script: Optional[Path]) -> List[str]:
    """``cmd`` run after sourcing ``env_script`` (modules), so the Python interpreter itself
    never runs under that environment. The script's stdout is discarded (module prints there)."""
    if not env_script:
        return list(cmd)
    return ["bash", "-c", 'source "$1" >/dev/null || exit 97; shift; exec "$@"',
            "env_script", str(env_script), *cmd]


def patch_namoptions(path, patch: Dict[str, Dict[str, object]]) -> None:
    """Apply ``patch`` (``{GROUP: {key: value}}``) to the namelist file. Existing keys are replaced
    where they stand; a key absent from an existing group is appended to it; a missing group is
    appended."""
    import f90nml
    path = Path(path)
    text = path.read_text()
    if not text.endswith("\n"):       # f90nml cannot find the end of a last group closed by "/" at EOF
        path.write_text(text + "\n")
    out = path.with_suffix(path.suffix + ".patched")
    f90nml.patch(str(path), patch, str(out))
    out.replace(path)
