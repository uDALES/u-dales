"""Grid/geometry signature stored in every NetCDF input file and its check."""
from __future__ import annotations

import hashlib
import math
from pathlib import Path

from .legacy import CaseConfig
from .schema import FILES


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def build_signature(cfg: CaseConfig, case_dir, kind: str) -> dict:
    """The ``sig_*`` attributes of file ``kind``, in the types the schema requires.

    ``sig_geometry_sha256`` is the digest of the ``stl_file`` in ``case_dir``, or ``""``
    when no geometry is named or the file is absent; likewise ``sig_tree_source_sha256`` for
    namoptions ``treesfile`` (``trees.inp.<expnr>`` when that is empty and the file exists).
    """
    stl = Path(case_dir) / cfg.stl_file if cfg.stl_file else None
    tree_source = cfg.treesfile
    if not tree_source and (Path(case_dir) / f"trees.inp.{cfg.expnr}").is_file():
        tree_source = f"trees.inp.{cfg.expnr}"   # udprep's fallback (udprep_vegetation.py:105)
    trees = Path(case_dir) / tree_source if tree_source else None
    values = {
        "sig_itot": int(cfg.itot), "sig_jtot": int(cfg.jtot), "sig_ktot": int(cfg.ktot),
        "sig_xlen": float(cfg.xlen), "sig_ylen": float(cfg.ylen),
        "sig_nsv": int(cfg.nsv), "sig_libm": int(cfg.libm),
        "sig_geometry_file": cfg.stl_file,
        "sig_geometry_sha256": _sha256(stl) if stl is not None and stl.is_file() else "",
        "sig_tree_source": tree_source,
        "sig_tree_source_sha256": _sha256(trees) if trees is not None and trees.is_file() else "",
    }
    return {k: values[k] for k in FILES[kind].sig_items}


def compare_signature(file_attrs: dict, expected: dict) -> list[str]:
    """Mismatches between a file's attributes and the case, e.g. ``sig_itot: file 64, namoptions 128``.

    Only keys of ``expected`` are checked.  The geometry and tree-source digests are compared only when both
    sides know them (non-empty), as an absent STL cannot disagree.  The file *names*
    (``sig_geometry_file``, ``sig_tree_source``) are always compared: a file built with none
    is stale once ``stl_file`` / ``treesfile`` names one (and the reverse), else staleness
    detection would stay off for the life of the file.
    """
    out = []
    for key, want in expected.items():
        if key not in file_attrs:
            out.append(f"{key}: missing in file, namoptions {want}")
            continue
        have = file_attrs[key]
        if key.endswith("_sha256") and (have == "" or want == ""):
            continue
        if isinstance(want, float):
            same = (isinstance(have, (int, float)) and not isinstance(have, bool)
                    and math.isclose(have, want, rel_tol=1e-9))
        else:
            same = have == want
        if not same:
            out.append(f"{key}: file {have}, namoptions {want}")
    return out
