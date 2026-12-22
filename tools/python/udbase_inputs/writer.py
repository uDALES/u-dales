"""Write groups into a case's NetCDF input files (the entry point is ``udbase.write_input_groups``).

Every preprocessing stage writes only the groups it produces; the other groups of the file stay.
The signature attributes come from a :class:`~udbase_inputs.legacy.CaseConfig`: the case's
namoptions by default, or the values a preprocessing run holds in memory (``config_from_sim``;
the tutorial workflow overrides parameters in Python and only then writes namoptions).  A forcing
file also records the ``signature_id`` of the component file it drives.

Staleness follows the converter: ``compare_signature`` decides, an empty geometry / tree-source
digest means "unknown" and never makes a file stale, and a file keeps the digests it stores.
"""
from __future__ import annotations

import dataclasses
import logging
from pathlib import Path

import numpy as np

from .convert import COMPONENT, _component_id, _grid_attrs
from .legacy import load_case_config
from .ncio import check_nvegpts, read_input_file, update_input_file
from .schema import FILES, file_name, signature_id
from .signature import build_signature, compare_signature

log = logging.getLogger(__name__)

CREATED_BY_UDPREP = "udbase_inputs 1 (udprep)"

_SIM_VALUES = (("itot", int), ("jtot", int), ("ktot", int), ("xlen", float), ("ylen", float),
               ("nsv", int), ("libm", bool), ("stl_file", str), ("treesfile", str))


_GROUP_TEXT = {("udales_forcing", "/largescale"): ("lscale.inp",),
               ("udales_forcing", "/surf"): ("timedepsurf.inp",),
               ("udales_forcing", "/nudge"): ("timedepnudge.inp",),
               ("veg_forcing", "/sw"): ("sveg.inp",)}


def _text_names(kind, group, var):
    """Names (prefixes) of the legacy text files that ``group``/``var`` is converted from."""
    if kind == "udales" and group == "/init":
        return ("scalar.inp",) if var == "sv" else ("prof.inp",)
    if kind == "udales" and group.startswith("/ibm/"):
        x = group.rsplit("/", 1)[1]
        return (f"solid_{x}", f"fluid_boundary_{x}", f"facet_sections_{x}")
    if kind == "veg" and group == "/":
        return ("veg.inp",) if var in ("i", "j", "k") else ("veg_params.inp",)
    return _GROUP_TEXT.get((kind, group), ())


def _remaining_sources(source_files, kind, old, new) -> str:
    """``source_files`` without the text files whose data a write replaces with other values."""
    import json
    try:
        entries = json.loads(source_files)
    except ValueError:
        return source_files
    gone = []
    for group, vars_ in new.items():
        for var, b in vars_.items():
            a = old.get(group, {}).get(var)
            if a is None or a.shape != b.shape or a.tobytes() != b.tobytes():
                gone += _text_names(kind, group, var)
    kept = [e for e in entries if not any(str(e.get("name", "")).startswith(n) for n in gone)]
    return json.dumps(kept) if kept != entries else source_files


def config_from_sim(sim, case_dir=None, expnr=None):
    """The case's namoptions config with the values ``sim`` holds in memory laid over it."""
    base = load_case_config(Path(sim.path if case_dir is None else case_dir),
                            sim.expnr if expnr is None else expnr)
    over = {k: conv(getattr(sim, k)) for k, conv in _SIM_VALUES if getattr(sim, k, None) is not None}
    return dataclasses.replace(base, **over)


def _read(path):
    """``(kind, data, attrs)`` of an existing file, or ``None`` if absent."""
    return read_input_file(path) if path.is_file() else None


def current_groups(case_dir, kind, cfg):
    """``(groups, None)`` when the ``kind`` file exists and matches the case, else ``(None, why)``."""
    path = Path(case_dir) / file_name(kind, cfg.expnr)
    if not path.is_file():
        return None, f"{path.name} does not exist"
    try:
        _, data, attrs = read_input_file(path)
    except ValueError as e:
        return None, f"{path.name} is unreadable ({e})"
    bad = compare_signature(attrs, build_signature(cfg, case_dir, kind))
    if bad:
        return None, f"the signature of {path.name} does not match the case ({'; '.join(bad)})"
    return data, None


def write_groups(case_dir, kind, groups, expnr=None, cfg=None) -> Path:
    """Merge ``groups`` into the ``kind`` file of the case and return its path.

    See ``udbase.write_input_groups``.  Raises ``ValueError`` when the existing file's
    signature differs from the case (delete it or rerun the preprocessing), or, for a forcing
    kind, when the component file it drives is missing or does not match the case.
    """
    if kind not in FILES:
        raise ValueError(f"unknown kind {kind!r}; expected one of {sorted(FILES)}")
    case_dir = Path(case_dir)
    if cfg is None:
        cfg = load_case_config(case_dir, expnr)
    spec = FILES[kind]
    target = case_dir / file_name(kind, cfg.expnr)
    attrs = build_signature(cfg, case_dir, kind)
    sig = dict(attrs)       # what the case says; source_files / created_by are provenance
    attrs["source_files"] = "[]"
    attrs["created_by"] = CREATED_BY_UDPREP
    existing = _read(target)
    if existing is not None:
        ekind, edata, eattrs = existing
        if ekind == kind:
            bad = compare_signature(eattrs, sig)
            if bad:
                raise ValueError(f"{target}: does not match the case ({'; '.join(bad)}); delete "
                                 f"{target.name} or rerun the preprocessing (UDPrep.run_all) to "
                                 f"rebuild it")
            # the file keeps the signature it was built with (a digest unknown on either side
            # is not a difference), so its signature_id and the forcing files' ids stay valid
            for k in spec.sig_items:
                attrs[k] = eattrs[k]
            attrs["source_files"] = _remaining_sources(eattrs.get("source_files", "[]"),
                                                       kind, edata, groups)
    if kind == "veg":
        attrs.update(_grid_attrs(dataclasses.replace(
            cfg, itot=attrs["sig_itot"], jtot=attrs["sig_jtot"], ktot=attrs["sig_ktot"],
            xlen=attrs["sig_xlen"], ylen=attrs["sig_ylen"])))
    if kind in COMPONENT:
        comp = COMPONENT[kind]
        cpath = case_dir / file_name(comp, cfg.expnr)
        if not cpath.is_file():
            raise ValueError(f"{target}: it drives {cpath.name}, which does not exist in "
                             f"{cpath.parent}; write the {comp} file first (run the "
                             f"preprocessing stage that produces it)")
        attrs["component_signature_id"] = _component_id(case_dir, cfg, comp, target, {})
        if kind == "veg_forcing" and "/sw" in groups:
            sw = groups["/sw"].get("sw")
            if not isinstance(sw, np.ndarray) or sw.ndim != 2:     # before the shape is used
                raise ValueError(f"{target}: variable 'sw' in '/sw' must be a 2-D numpy array "
                                 f"(time_sw, nvegpts), got "
                                 f"{'nothing' if sw is None else type(sw).__name__}"
                                 f"{'' if not isinstance(sw, np.ndarray) else f' of shape {sw.shape}'}")
            cdata = read_input_file(cpath)[1]
            check_nvegpts(sw.shape[1], target,
                          len(cdata["/"]["i"]) if "/" in cdata else None, cpath)
    update_input_file(target, kind, groups, attrs)
    return target


def purge_stale(case_dir, cfg) -> list[Path]:
    """Delete the NetCDF input files that no longer match the case; return them.

    Called at the start of a full ``UDPrep.run_all``: an unreadable file, a file whose signature
    ``compare_signature`` finds different from the case (a digest that is unknown on one side
    does not count), and a forcing file that drives another component than the case now has.
    Each deletion is logged.
    """
    case_dir = Path(case_dir)
    removed = []

    def drop(path, why):
        try:
            groups = sorted(g for g in read_input_file(path)[1] if g != "/") or ["/"]
        except ValueError:
            groups = []
        log.warning("deleting stale %s: %s; groups lost: %s. The preprocessing rebuilds only "
                    "the groups it generates; user-supplied ones (prep.forcing.set_profiles, "
                    "prep.timedep.set_surface_fluxes / set_nudging, converted text) must be "
                    "supplied again", path, why, ", ".join(groups) or "(unreadable)")
        path.unlink()
        removed.append(path)

    for kind in ("udales", "veg") + tuple(COMPONENT):
        path = case_dir / file_name(kind, cfg.expnr)
        if not path.is_file():
            continue
        try:
            ekind, _, attrs = read_input_file(path)
        except ValueError as e:
            drop(path, f"it is unreadable ({e})")
            continue
        bad = compare_signature(attrs, build_signature(cfg, case_dir, kind))
        if bad:
            drop(path, f"its signature no longer matches the case ({'; '.join(bad)})")
        elif kind in COMPONENT:
            cpath = case_dir / file_name(COMPONENT[kind], cfg.expnr)
            want = (read_input_file(cpath)[2]["signature_id"] if cpath.is_file() else
                    signature_id(build_signature(cfg, case_dir, COMPONENT[kind])))
            if attrs.get("component_signature_id") != want:
                drop(path, f"it drives another {COMPONENT[kind]} file than the case has "
                           f"(component_signature_id {attrs.get('component_signature_id')}, "
                           f"now {want})")
    return removed
