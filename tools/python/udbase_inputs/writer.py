"""Write groups into a case's NetCDF input files (the entry point is ``udbase.write_input_groups``).

Every preprocessing stage writes only the groups it produces; the other groups of the file stay.
The signature attributes come from the case's namoptions; a forcing file also records the
``signature_id`` of the component file it drives.
"""
from __future__ import annotations

import logging
from pathlib import Path

from .convert import COMPONENT, _grid_attrs
from .legacy import load_case_config
from .ncio import check_nvegpts, read_input_file, update_input_file
from .schema import FILES, file_name, signature_id
from .signature import build_signature

log = logging.getLogger(__name__)

CREATED_BY_UDPREP = "udbase_inputs 1 (udprep)"


def _need_component(target, comp, cpath):
    if not cpath.is_file():
        raise ValueError(f"{target}: it drives {cpath.name}, which does not exist in "
                         f"{cpath.parent}; write the {comp} file first (run the preprocessing "
                         f"stage that produces it)")


def write_groups(case_dir, kind, groups, expnr=None) -> Path:
    """Merge ``groups`` into the ``kind`` file of the case and return its path.

    See ``udbase.write_input_groups``.  Raises ``ValueError`` when the existing file's
    signature differs from the case (delete it or rerun the preprocessing), or, for a forcing
    kind, when the component file it drives is missing or does not match namoptions.
    """
    if kind not in FILES:
        raise ValueError(f"unknown kind {kind!r}; expected one of {sorted(FILES)}")
    case_dir = Path(case_dir)
    cfg = load_case_config(case_dir, expnr)
    target = case_dir / file_name(kind, cfg.expnr)
    attrs = build_signature(cfg, case_dir, kind)
    attrs["source_files"] = "[]"
    attrs["created_by"] = CREATED_BY_UDPREP
    if target.is_file():
        try:
            attrs["source_files"] = read_input_file(target)[2].get("source_files", "[]")
        except ValueError:
            pass   # unreadable: update_input_file reports it
    if kind == "veg":
        attrs.update(_grid_attrs(cfg))
    if kind in COMPONENT:
        comp = COMPONENT[kind]
        cpath = case_dir / file_name(comp, cfg.expnr)
        _need_component(target, comp, cpath)
        _, cdata, cattrs = read_input_file(cpath)
        want = signature_id(build_signature(cfg, case_dir, comp))
        if cattrs["signature_id"] != want:
            raise ValueError(f"{target}: it drives {cpath}, whose signature does not match "
                             f"namoptions.{cfg.expnr}; delete {cpath.name} or rerun the "
                             f"preprocessing")
        attrs["component_signature_id"] = cattrs["signature_id"]
        if kind == "veg_forcing" and "/sw" in groups:
            check_nvegpts(groups["/sw"]["sw"].shape[1], target,
                          len(cdata["/"]["i"]) if "/" in cdata else None, cpath)
    update_input_file(target, kind, groups, attrs)
    return target


def current_groups(case_dir, kind, expnr=None):
    """The groups of the ``kind`` file when it exists and its signature matches the case, else ``None``."""
    case_dir = Path(case_dir)
    cfg = load_case_config(case_dir, expnr)
    path = case_dir / file_name(kind, cfg.expnr)
    if not path.is_file():
        return None
    try:
        _, data, attrs = read_input_file(path)
    except ValueError:
        return None
    if attrs.get("signature_id") != signature_id(build_signature(cfg, case_dir, kind)):
        return None
    return data


def purge_stale(case_dir, expnr=None) -> list[Path]:
    """Delete the NetCDF input files whose signature no longer matches the case; return them.

    Called at the start of a full ``UDPrep.run_all``: a component file (udales, veg) whose
    ``signature_id`` differs from the one namoptions gives, an unreadable file, and a forcing
    file that does not match namoptions or does not drive the component the case now describes.
    Each deletion is logged.
    """
    case_dir = Path(case_dir)
    cfg = load_case_config(case_dir, expnr)
    removed = []

    def stale(kind, extra=None):
        path = case_dir / file_name(kind, cfg.expnr)
        if not path.is_file():
            return
        try:
            attrs = read_input_file(path)[2]
            why = None
            if attrs.get("signature_id") != signature_id(build_signature(cfg, case_dir, kind)):
                why = "its signature no longer matches namoptions"
            elif extra is not None and attrs.get("component_signature_id") != extra:
                why = "it drives a different component file than namoptions describes"
        except ValueError as e:
            why = f"it is unreadable ({e})"
        if why:
            log.warning("deleting stale %s: %s; the preprocessing rebuilds it", path, why)
            path.unlink()
            removed.append(path)

    for kind in ("udales", "veg"):
        stale(kind)
    for forcing, comp in COMPONENT.items():
        stale(forcing, signature_id(build_signature(cfg, case_dir, comp)))
    return removed
