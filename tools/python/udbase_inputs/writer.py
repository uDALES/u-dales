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

from .convert import _component_id, _grid_attrs
from .legacy import CaseConfig, load_case_config
from .ncio import (check_nfcts, check_nvegpts, input_dim, read_input_file,
                   update_input_file)
from .schema import COMPONENT, FILES, file_name, group_path, signature_id, var_name
from .signature import build_signature, compare_signature

log = logging.getLogger(__name__)

CREATED_BY_UDPREP = "udbase_inputs 1 (udprep)"

_SIM_VALUES = (("itot", int), ("jtot", int), ("ktot", int), ("xlen", float), ("ylen", float),
               ("nsv", int), ("libm", bool), ("stl_file", str), ("treesfile", str))


def _var_dim(kind: str, gid: str, vid: str, axis: int = 0) -> str:
    for v in FILES[kind].group_by_id(gid).vars:
        if v.id == vid:
            return v.dims[axis]
    raise KeyError(f"unknown var id {vid!r} in {kind}:{gid}")


_G_UDALES_INIT = group_path("udales", "init")
_G_UDALES_IBM = group_path("udales", "ibm")
_G_VEG = group_path("veg", "root")
_G_VEG_SW = group_path("veg_forcing", "sw")
_G_GEOM_FACETS = group_path("geometry", "facets")
_G_GEOM_VF = group_path("geometry", "viewfactors")
_G_SEB_MAT = group_path("seb", "materials")
_G_SEB_INIT = group_path("seb", "init")
_G_SEB_SW = group_path("seb_forcing", "sw")
_G_SEB_LW = group_path("seb_forcing", "lw")

_V_UDALES_SV = var_name("udales", "init", "sv")
_V_VEG_IJK = tuple(var_name("veg", "root", c) for c in ("i", "j", "k"))
_V_VEG_SW = var_name("veg_forcing", "sw", "sw")
_V_GEOM_FACA = var_name("geometry", "facets", "faca")
_V_GEOM_SVF = var_name("geometry", "facets", "svf")
_V_SEB_FACNODE_OFFSET = var_name("seb", "init", "facnode_offset")
_V_SEB_NETSW = var_name("seb_forcing", "sw", "netsw")
_D_GEOM_NFCTS = _var_dim("geometry", "facets", "facets")

_GROUP_TEXT = {
    ("udales_forcing", group_path("udales_forcing", "largescale")): ("lscale.inp",),
    ("udales_forcing", group_path("udales_forcing", "surf")): ("timedepsurf.inp",),
    ("udales_forcing", group_path("udales_forcing", "nudge")): ("timedepnudge.inp",),
    ("veg_forcing", _G_VEG_SW): ("sveg.inp",),
    ("geometry", _G_GEOM_VF): ("vfsparse.inp", "vf.nc.inp"),
    ("seb", _G_SEB_MAT): ("factypes.inp",),
    ("seb", _G_SEB_INIT): ("Tfacinit.inp", "Tfacinit_layers.inp"),
    ("seb_forcing", _G_SEB_SW): ("netsw.inp", "timedepsw.inp"),
    ("seb_forcing", _G_SEB_LW): ("timedeplw.inp",),
}


def _text_names(kind, group, var):
    """Names (prefixes) of the legacy text files that ``group``/``var`` is converted from."""
    if kind == "udales" and group == _G_UDALES_INIT:
        return ("scalar.inp",) if var == _V_UDALES_SV else ("prof.inp",)
    if kind == "udales" and group.startswith(_G_UDALES_IBM + "/"):
        x = group.rsplit("/", 1)[1]
        return (f"solid_{x}", f"fluid_boundary_{x}", f"facet_sections_{x}")
    if kind == "veg" and group == _G_VEG:
        return ("veg.inp",) if var in _V_VEG_IJK else ("veg_params.inp",)
    if kind == "geometry" and group == _G_GEOM_FACETS:
        if var == _V_GEOM_FACA:
            return ("facetarea.inp",)
        if var == _V_GEOM_SVF:
            return ("svf.inp",)
        return ("facets.inp",)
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
    cdir = Path(sim.path if case_dir is None else case_dir)
    ex = sim.expnr if expnr is None else expnr
    ex_str = f"{int(ex):03d}" if str(ex).isdigit() else str(ex)
    if (cdir / f"namoptions.{ex_str}").is_file():
        base = load_case_config(cdir, ex)
    else:
        # Synthetic unit-test sim without a namoptions file on disk
        base = CaseConfig(
            expnr=ex_str,
            itot=int(getattr(sim, "itot", 1) or 1),
            jtot=int(getattr(sim, "jtot", 1) or 1),
            ktot=int(getattr(sim, "ktot", 1) or 1),
            xlen=float(getattr(sim, "xlen", 1.0) or 1.0),
            ylen=float(getattr(sim, "ylen", 1.0) or 1.0),
            nsv=int(getattr(sim, "nsv", 0) or 0),
            libm=bool(getattr(sim, "libm", True)),
            ltrees=bool(getattr(sim, "ltrees", False)),
            lwritefac=bool(getattr(sim, "lwritefac", False)),
            iwallmom=int(getattr(sim, "iwallmom", 2) or 2),
            stl_file=str(getattr(sim, "stl_file", "") or ""),
            treesfile=str(getattr(sim, "treesfile", "") or ""),
            ltimedepsurf=bool(getattr(sim, "ltimedepsurf", False)),
            ltimedepnudge=bool(getattr(sim, "ltimedepnudge", False)),
            ltimedeplw=bool(getattr(sim, "ltimedeplw", False)),
            ltimedepsw=bool(getattr(sim, "ltimedepsw", False)),
            itree_mode=int(getattr(sim, "itree_mode", 0) or 0),
            lEB=bool(getattr(sim, "lEB", False)),
            lvfsparse=bool(getattr(sim, "lvfsparse", False)),
            lfacTlyrs=bool(getattr(sim, "lfacTlyrs", False)),
            nfaclyrs=int(getattr(sim, "nfaclyrs", 3) or 3),
            iwalltemp=int(getattr(sim, "iwalltemp", 1) or 1),
            iwallmoist=int(getattr(sim, "iwallmoist", 1) or 1),
            ltempeq=bool(getattr(sim, "ltempeq", False)),
            lmoist=bool(getattr(sim, "lmoist", False)),
            nfcts=int(getattr(sim, "nfcts", 0) or 0),
            bldT=float(getattr(sim, "bldT", 0.0) or 0.0),
            flrT=float(getattr(sim, "flrT", 0.0) or 0.0),
            waterT=float(getattr(sim, "waterT", -1.0) if getattr(sim, "waterT", None) is not None else -1.0),
            skyLW=float(getattr(sim, "skyLW", 0.0) or 0.0),
            counts={},
        )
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
    group_attrs = None
    if kind == "seb" and _G_SEB_INIT in groups:
        group_attrs = {
            _G_SEB_INIT: {
                "sig_bldT": float(cfg.bldT),
                "sig_flrT": float(cfg.flrT),
                "sig_waterT": float(cfg.waterT),
            }
        }
        gpath = case_dir / file_name("geometry", cfg.expnr)
        if gpath.is_file():
            off = groups[_G_SEB_INIT].get(_V_SEB_FACNODE_OFFSET)
            if isinstance(off, np.ndarray) and off.ndim == 1 and len(off) >= 1:
                check_nfcts(len(off) - 1, target, input_dim(gpath, "/", _D_GEOM_NFCTS), gpath)
    if kind in COMPONENT:
        comp = COMPONENT[kind]
        cpath = case_dir / file_name(comp, cfg.expnr)
        lw_only_without_seb = (
            kind == "seb_forcing"
            and not cpath.is_file()
            and _G_SEB_SW not in groups
            and set(groups) <= {_G_SEB_LW}
            and (existing is None or _G_SEB_SW not in existing[1])
        )
        if lw_only_without_seb:
            attrs["component_signature_id"] = signature_id(build_signature(cfg, case_dir, comp))
        elif not cpath.is_file():
            raise ValueError(f"{target}: it drives {cpath.name}, which does not exist in "
                             f"{cpath.parent}; write the {comp} file first (run the "
                             f"preprocessing stage that produces it)")
        else:
            attrs["component_signature_id"] = _component_id(case_dir, cfg, comp, target, {})
        if kind == "veg_forcing" and _G_VEG_SW in groups:
            sw = groups[_G_VEG_SW].get(_V_VEG_SW)
            if not isinstance(sw, np.ndarray) or sw.ndim != 2:     # before the shape is used
                raise ValueError(f"{target}: variable {_V_VEG_SW!r} in {_G_VEG_SW!r} must be a "
                                 f"2-D numpy array (time_sw, nvegpts), got "
                                 f"{'nothing' if sw is None else type(sw).__name__}"
                                 f"{'' if not isinstance(sw, np.ndarray) else f' of shape {sw.shape}'}")
            cdata = read_input_file(cpath)[1]
            check_nvegpts(sw.shape[1], target,
                          len(cdata[_G_VEG][_V_VEG_IJK[0]]) if _G_VEG in cdata else None, cpath)
        if kind == "seb_forcing" and _G_SEB_SW in groups:
            gpath = case_dir / file_name("geometry", cfg.expnr)
            if gpath.is_file():
                nsw = groups[_G_SEB_SW].get(_V_SEB_NETSW)
                if isinstance(nsw, np.ndarray) and nsw.ndim == 2:
                    check_nfcts(nsw.shape[1], target, input_dim(gpath, "/", _D_GEOM_NFCTS), gpath)
    update_input_file(target, kind, groups, attrs, group_attrs=group_attrs)
    return target


def purge_stale(case_dir, cfg) -> list[Path]:
    """Delete the NetCDF input files that no longer match the case; return them.

    Called at the start of a full ``UDPrep.run_all``: an unreadable file, a file whose signature
    ``compare_signature`` finds different from the case (a digest that is unknown on one side
    does not count), ``seb``/``seb_forcing`` when ``geometry`` is stale, and a forcing file that
    drives another component than the case now has.  Each deletion is logged.
    """
    case_dir = Path(case_dir)
    removed = []
    dropped_kinds = set()

    def drop(path, why, kind):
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
        dropped_kinds.add(kind)

    for kind in ("udales", "veg", "geometry", "seb") + tuple(COMPONENT):
        path = case_dir / file_name(kind, cfg.expnr)
        if not path.is_file():
            continue
        try:
            ekind, _, attrs = read_input_file(path)
        except ValueError as e:
            drop(path, f"it is unreadable ({e})", kind)
            continue
        bad = compare_signature(attrs, build_signature(cfg, case_dir, kind))
        if bad:
            drop(path, f"its signature no longer matches the case ({'; '.join(bad)})", kind)
        elif kind in ("seb", "seb_forcing") and "geometry" in dropped_kinds:
            drop(path, f"{file_name('geometry', cfg.expnr)} was stale and deleted", kind)
        elif kind in COMPONENT:
            comp = COMPONENT[kind]
            cpath = case_dir / file_name(comp, cfg.expnr)
            want = (read_input_file(cpath)[2]["signature_id"] if cpath.is_file() else
                    signature_id(build_signature(cfg, case_dir, comp)))
            if attrs.get("component_signature_id") != want:
                drop(path, f"it drives another {comp} file than the case has "
                           f"(component_signature_id {attrs.get('component_signature_id')}, "
                           f"now {want})", kind)
    return removed
