"""Convert the legacy text inputs of a case into the NetCDF-4 input files.

The entry point for users is :func:`udbase.convert_legacy_inputs`, which delegates to
:func:`convert_case`.  Rules (see ``docs/udales-input-files.md``):

* every in-scope text file becomes its group; facet and SEB text stays text;
* an existing NetCDF file is merged at group level: a group already present is not
  replaced (:class:`ConvertRefused`) unless ``force`` rewrites the whole file from text;
* before updating, the file's signature is compared with namoptions; a mismatch aborts;
* ``verify`` reads the file back and demands bit-exact equality with what was parsed.
"""
from __future__ import annotations

import json
import logging
import os
import stat
import warnings
from pathlib import Path

import netCDF4
import numpy as np

from . import legacy
from .legacy import load_case_config
from .ncio import (_check_attrs, _spec, check_input, check_nvegpts, check_zt,
                   commit_input_file, input_dim, pack_sections, read_input_file,
                   write_input_file)
from .schema import FILES, file_name, signature_id
from .signature import _sha256, build_signature, compare_signature

log = logging.getLogger(__name__)

CREATED_BY = "udbase_inputs 1 (ud_inp2nc)"
_IBM = "uvwc"

# kind -> text files it converts; {expnr} is the experiment number, {x} each of u v w c
# (the IBM files carry no experiment number)
LEGACY_FILES: dict[str, list[str]] = {
    "udales": ["prof.inp.{expnr}", "scalar.inp.{expnr}",
               "solid_{x}.txt", "fluid_boundary_{x}.txt", "facet_sections_{x}.txt"],
    "udales_forcing": ["lscale.inp.{expnr}", "timedepsurf.inp.{expnr}",
                       "timedepnudge.inp.{expnr}"],
    "veg": ["veg.inp.{expnr}", "veg_params.inp.{expnr}"],
    "veg_forcing": ["sveg.inp.{expnr}"],
}
# facet and SEB time series stay text: never converted, never removed (issue #437)
STAYS_TEXT = ["timedepsw.inp.{expnr}", "timedeplw.inp.{expnr}", "timedepsveg.inp.{expnr}"]

# the component file each forcing file drives
COMPONENT = {"udales_forcing": "udales", "veg_forcing": "veg"}


# Group and variable names the converter places legacy data under.  Every name of the
# NetCDF layout used in the logic below comes from here (the layout itself is defined in
# ``schema.py``), so a rename of the format is a change to this table only.
G_INIT, G_LARGESCALE, G_IBM = "/init", "/largescale", "/ibm/{x}"
G_SURF, G_NUDGE, G_SW = "/surf", "/nudge", "/sw"
G_VEG = "/"
V_SV, V_SOLID, V_BOUNDARY, V_SECTIONS = "sv", "solid", "boundary", "sections"
V_VEG_IJK = ("i", "j", "k")
V_SW = "sw"
V_ZT, V_HEIGHT = "zt", "height"   # prof column 1; the height column of legacy files
# time axis (dimension and coordinate variable) of each forcing group; the legacy readers
# call it "time"
T_AXIS = {G_LARGESCALE: "time_largescale", G_SURF: "time_surf", G_NUDGE: "time_nudge",
          G_SW: "time_sw"}
_TIMEDEP_SWITCH = {G_SURF: "ltimedepsurf", G_NUDGE: "ltimedepnudge"}
_COMPLETE = (G_INIT,)  # groups the solver needs in udales.nc.inp


class ConvertRefused(FileExistsError):
    """An existing NetCDF input file already holds a group that would be written."""


def _expand(pattern, expnr):
    if "{x}" in pattern:
        return [pattern.format(x=x, expnr=expnr) for x in _IBM]
    return [pattern.format(expnr=expnr)]


def legacy_sources(case_dir, cfg) -> dict[str, list[Path]]:
    """Kind -> the legacy text files of the case that exist (kinds without any are absent)."""
    case_dir = Path(case_dir)
    out = {}
    for kind, patterns in LEGACY_FILES.items():
        found = [case_dir / n for p in patterns for n in _expand(p, cfg.expnr)
                 if (case_dir / n).is_file()]
        if found:
            out[kind] = found
    return out


def _info_text_stays(case_dir, cfg):
    left = [n for p in STAYS_TEXT for n in _expand(p, cfg.expnr) if (case_dir / n).is_file()]
    if left:
        log.info("%s stay text: not converted and not removed (facet and SEB inputs, "
                 "issue #313)", ", ".join(left))


# ---------------------------------------------------------------- builders

def _check_height(path, height, ref, ref_name):
    if ref is not None and not np.allclose(height, ref, rtol=1e-6, atol=0.0):
        warnings.warn(f"{path}: height column differs from {ref_name} column 1 by more than "
                      f"1e-6 (relative); the solver discards it, the NetCDF file does not store it",
                      stacklevel=3)


def _hint(on, switch, stale):
    """What to do about a lone text file: ``stale`` names the file that does exist."""
    return "" if on else f"; delete {stale} if unused (namoptions {switch} = .false.)"


def _warn_switches(kind, cfg, data, target):
    """Existence keys the conversion; say when the solver would not read what was converted."""
    def off(what, label):
        warnings.warn(f"{target}: {what} converted although {label} = .false.; the solver "
                      f"will not read it", stacklevel=3)
    if kind == "veg" and not cfg.ltrees:
        off("veg.inp", "ltrees")
    if kind == "veg_forcing" and not cfg.ltrees:
        off("sveg.inp", "ltrees")
    ibm = G_IBM.split("/{x}")[0]
    if kind == "udales" and not cfg.libm and any(g.startswith(ibm + "/") for g in data):
        off(ibm, "libm")
    if kind == "udales_forcing":
        for g in data:
            if g in _TIMEDEP_SWITCH and not getattr(cfg, _TIMEDEP_SWITCH[g]):
                off(g, _TIMEDEP_SWITCH[g])


def _axis(group, d):
    """Rename the legacy ``time`` key of a timedep group to its time axis name."""
    d = dict(d)
    d[T_AXIS[group]] = d.pop("time")
    return d


def ibm_group(solid, boundary=None, sections=None):
    """The ``/ibm/<x>`` group of udales.nc.inp: the one builder of the converter and of udprep.

    ``solid`` and ``boundary`` are ``(n, 3)`` 1-based (i, j, k); ``sections`` is the tuple
    ``(facet ids, areas, boundary point ids, distances)`` of ``facet_sections_<x>.txt``.
    ``boundary`` and ``sections`` go together.
    """
    if (boundary is None) != (sections is None):
        raise ValueError("boundary and sections of an /ibm group are given together")
    g = {V_SOLID: np.ascontiguousarray(solid, dtype=np.int32).reshape(-1, 3)}
    if boundary is not None:
        g[V_BOUNDARY] = np.ascontiguousarray(boundary, dtype=np.int32).reshape(-1, 3)
        g[V_SECTIONS] = pack_sections(*sections)
    return g


def _build_ibm(case_dir, cfg, use_counts=True):
    """``({'/ibm/<x>': group}, files read)`` from the solid/fluid_boundary/facet_sections text.

    ``use_counts=False`` reads every row instead of the namoptions counts (text just written
    by the IBM preprocessor, whose namoptions counts may be stale).
    """
    case_dir = Path(case_dir)
    p = lambda name: case_dir / name  # noqa: E731
    data, used = {}, []
    c = cfg.counts if use_counts else {}
    for x in _IBM:
        solid, fb, fs = (p(f"{n}_{x}.txt") for n in ("solid", "fluid_boundary", "facet_sections"))
        if not (solid.is_file() or fb.is_file() or fs.is_file()):
            continue
        if not solid.is_file():
            lone = fb if fb.is_file() else fs
            raise ValueError(f"{lone.name} exists but {solid.name} is missing"
                             f"{_hint(cfg.libm, 'libm', lone.name)}")
        if fb.is_file() != fs.is_file():
            have, lack = (fb, fs) if fb.is_file() else (fs, fb)
            raise ValueError(f"{have.name} exists but {lack.name} is missing; "
                             f"fluid_boundary_{x}.txt and facet_sections_{x}.txt are converted "
                             f"together{_hint(cfg.libm, 'libm', have.name)}")
        solid_pts = legacy.read_ijk(solid, c.get(f"nsolpts_{x}"))
        used.append(solid)
        if fb.is_file():
            fsec = legacy.read_facet_sections(fs, c.get(f"nfctsecs_{x}"))
            g = ibm_group(solid_pts, legacy.read_ijk(fb, c.get(f"nbndpts_{x}")),
                          (fsec["secfacids"], fsec["secareas"], fsec["secbndptids"],
                           fsec["bnddst"]))
            used += [fb, fs]
        else:
            g = ibm_group(solid_pts)
        data[G_IBM.format(x=x)] = g
    return data, used


def _build_udales(case_dir, cfg, files):
    ex = cfg.expnr
    p = lambda name: case_dir / name  # noqa: E731
    data, used = {}, []
    prof_p, scal_p = (p(f"{n}.inp.{ex}") for n in ("prof", "scalar"))
    zt_ref = None
    if prof_p.is_file():
        prof = legacy.read_prof(prof_p, cfg.ktot)
        zt_ref = prof[V_ZT]
        data[G_INIT] = prof
        used.append(prof_p)
        if cfg.nsv > 0:
            if not scal_p.is_file():
                raise ValueError(f"{scal_p}: not found, but namoptions nsv = {cfg.nsv} needs it")
            height, sv = legacy.read_scalar_with_height(scal_p, cfg.ktot, cfg.nsv)
            _check_height(scal_p, height, zt_ref, prof_p.name)
            data[G_INIT][V_SV] = sv
            used.append(scal_p)
    elif scal_p.is_file() and cfg.nsv > 0:
        raise ValueError(f"{prof_p}: not found; {scal_p.name} is stored with it in "
                         f"{G_INIT}")
    if scal_p.is_file() and cfg.nsv == 0:
        warnings.warn(f"{scal_p}: ignored, namoptions nsv = 0 (the solver does not read it)",
                      stacklevel=2)
    ibm, ibm_used = _build_ibm(case_dir, cfg)
    data.update(ibm)
    used += ibm_used
    return data, used


def _prof_zt(case_dir, cfg):
    prof_p = case_dir / f"prof.inp.{cfg.expnr}"
    return legacy.read_prof(prof_p, cfg.ktot)[V_ZT] if prof_p.is_file() else None


def _build_veg(case_dir, cfg, files):
    ex = cfg.expnr
    veg, par = (case_dir / f"{n}.inp.{ex}" for n in ("veg", "veg_params"))
    present = [f for f in (veg, par) if f.is_file()]
    if len(present) < 2:
        miss = [f.name for f in (veg, par) if not f.is_file()]
        raise ValueError(f"{present[0].name} exists but {miss[0]} is missing"
                         f"{_hint(cfg.ltrees, 'ltrees', present[0].name)}")
    zt = _prof_zt(case_dir, cfg)
    if zt is None:
        ud = case_dir / file_name("udales", ex)
        if ud.is_file():
            zt = read_input_file(ud)[1].get(G_INIT, {}).get(V_ZT)
        if zt is None:
            raise ValueError(f"{case_dir / f'prof.inp.{ex}'}: not found; the vegetation file "
                             f"stores the heights zt of prof.inp column 1 (or of {ud.name})")
    pts = legacy.read_veg(veg)
    n = pts.shape[0]
    g = {c: np.ascontiguousarray(pts[:, m]) for m, c in enumerate(V_VEG_IJK)}
    for c, top in zip(V_VEG_IJK, (cfg.itot, cfg.jtot, cfg.ktot)):
        if n and (g[c].min() < 1 or g[c].max() > top):
            raise ValueError(f"{veg}: variable {c!r} ranges {g[c].min()}..{g[c].max()}, outside "
                             f"1..{top} (1-based, namoptions {'ijk'[V_VEG_IJK.index(c)]}tot)")
    g.update(legacy.read_veg_params(par, n))
    g[V_ZT] = np.array(zt, np.float64)
    return {G_VEG: g}, [veg, par]


def _build_veg_forcing(case_dir, cfg, files):
    ex = cfg.expnr
    sv, veg = case_dir / f"sveg.inp.{ex}", case_dir / f"veg.inp.{ex}"
    vnc = case_dir / file_name("veg", ex)
    if veg.is_file():
        n = legacy.read_veg(veg).shape[0]
    elif vnc.is_file():
        n = input_dim(vnc, G_VEG, "nvegpts")
        if n is None:
            raise ValueError(f"{sv}: the number of vegetation points comes from {vnc.name}, "
                             f"which has no nvegpts dimension (not a valid veg file?)")
    else:
        raise ValueError(f"{sv}: the number of vegetation points comes from {veg.name} or "
                         f"{vnc.name}, and neither exists")
    sw = legacy.read_sveg(sv, n)
    return {G_SW: {T_AXIS[G_SW]: np.zeros(1), V_SW: sw.reshape(1, n)}}, [sv]


def _build_udales_forcing(case_dir, cfg, files):
    ex, c = cfg.expnr, cfg.counts
    p = lambda n: case_dir / f"{n}.inp.{ex}"  # noqa: E731
    data, used = {}, []
    zt_ref = _prof_zt(case_dir, cfg)
    prof_name = p("prof").name
    if p("lscale").is_file():
        ls = legacy.read_lscale(p("lscale"), cfg.ktot)
        _check_height(p("lscale"), ls.pop(V_HEIGHT), zt_ref, prof_name)
        data[G_LARGESCALE] = {T_AXIS[G_LARGESCALE]: np.zeros(1),
                              **{k: v.reshape(1, -1) for k, v in ls.items()}}
        used.append(p("lscale"))
    if p("timedepsurf").is_file():
        data[G_SURF] = _axis(G_SURF, legacy.read_timedepsurf(p("timedepsurf"),
                                                              c.get("ntimedepsurf")))
        used.append(p("timedepsurf"))
    if p("timedepnudge").is_file():
        nd = legacy.read_timedepnudge(p("timedepnudge"), c.get("ntimedepnudge"), cfg.ktot)
        if zt_ref is not None:
            _check_height(p("timedepnudge"), nd[V_HEIGHT], zt_ref[np.newaxis, :], prof_name)
        del nd[V_HEIGHT]
        data[G_NUDGE] = _axis(G_NUDGE, nd)
        used.append(p("timedepnudge"))
    return data, used


_BUILDERS = {"udales": _build_udales, "udales_forcing": _build_udales_forcing,
             "veg": _build_veg, "veg_forcing": _build_veg_forcing}


# ---------------------------------------------------------------- verify / merge

def _verify(path, kind, expected, attrs):
    """Read ``path`` back; return a message for the first difference, else None."""
    got_kind, got, got_attrs = read_input_file(path)
    if got_kind != kind:
        return f"kind {got_kind!r}, expected {kind!r}"
    if set(got) != set(expected):
        return f"groups {sorted(got)} differ from {sorted(expected)}"
    for g, vs in expected.items():
        if set(got[g]) != set(vs):
            return f"variables of {g}: {sorted(got[g])} differ from {sorted(vs)}"
        for name, a in vs.items():
            b = got[g][name]
            if a.dtype != b.dtype:
                return f"{g}/{name}: dtype {b.dtype}, expected {a.dtype}"
            if a.shape != b.shape or not np.array_equal(a, b):
                return f"{g}/{name}: values differ from the parse"
    want = _check_attrs(_spec(kind), attrs)
    if set(got_attrs) != set(want):
        return f"attributes {sorted(got_attrs)} differ from {sorted(want)}"
    for k, v in want.items():
        h = got_attrs[k]
        if isinstance(v, str):
            same = h == v
        else:
            same = np.asarray(h).dtype == np.asarray(v).dtype and h == v
        if not same:
            return f"attribute {k}: {h!r}, expected {v!r}"
    return None


def _sources_json(paths, previous=None):
    merged = {s["name"]: s["sha256"] for s in json.loads(previous)} if previous else {}
    for p in paths:
        merged[p.name] = _sha256(p)
    return json.dumps([{"name": n, "sha256": h} for n, h in sorted(merged.items())])


def _check_pairs(case_dir, cfg, built):
    """Cross-file checks of every forcing file against its component file.

    ``zt`` (udales_forcing) and ``nvegpts`` (veg_forcing) must agree with the component;
    each side comes from the data about to be written, else from the file already there.
    """
    done = {b[0]: b for b in built}
    for forcing, comp in COMPONENT.items():
        fpath, cpath = case_dir / file_name(forcing, cfg.expnr), case_dir / file_name(comp, cfg.expnr)

        def dim(kind, path, group, name, shape_of):
            if kind in done:
                return shape_of(done[kind][2], done[kind][3])
            return input_dim(path, group, name) if path.is_file() else None

        if forcing == "udales_forcing":
            check_zt(dim(forcing, fpath, "/", "zt", lambda d, a: a["sig_ktot"]), fpath,
                     dim(comp, cpath, "/", "zt", lambda d, a: a["sig_ktot"]), cpath)
        else:
            check_nvegpts(
                dim(forcing, fpath, "/", "nvegpts", lambda d, a: d[G_SW][V_SW].shape[1]), fpath,
                dim(comp, cpath, G_VEG, "nvegpts", lambda d, a: d[G_VEG][V_VEG_IJK[0]].shape[0]),
                cpath)


def _id_of(case_dir, cfg, kind, done, key):
    """Attribute ``key`` of ``kind``'s file: as built in this run, else on disk, else None."""
    if kind in done:
        return done[kind][3].get(key)
    path = case_dir / file_name(kind, cfg.expnr)
    if not path.is_file():
        return None
    with netCDF4.Dataset(path, "r") as ds:
        return ds.getncattr(key) if key in ds.ncattrs() else None


def _check_stale_forcing(case_dir, cfg, built):
    """A forcing file must drive the component file as it will be after this run."""
    done = {b[0]: b for b in built}
    for forcing, comp in COMPONENT.items():
        if forcing in done:
            continue   # rewritten now: its component id was derived from the component
        fpath, cpath = case_dir / file_name(forcing, cfg.expnr), case_dir / file_name(comp, cfg.expnr)
        if not fpath.is_file():
            continue
        want = _id_of(case_dir, cfg, forcing, done, "component_signature_id")
        have = _id_of(case_dir, cfg, comp, done, "signature_id")
        if have is not None and want != have:
            raise ValueError(
                f"{fpath} is stale: it drives {comp} signature_id {want}, but {cpath} will have "
                f"signature_id {have}; delete {fpath.name}, or reconvert it with its text, or "
                f"rerun preprocessing")


def _check_veg_zt(case_dir, cfg, built):
    """veg ``zt`` must equal ``/init/zt`` of the udales file (built now, else on disk)."""
    done = {b[0]: b for b in built}
    if "veg" not in done:
        return
    vzt = done["veg"][2][G_VEG][V_ZT]
    upath = case_dir / file_name("udales", cfg.expnr)
    if "udales" in done:
        uzt = done["udales"][2].get(G_INIT, {}).get(V_ZT)
    elif upath.is_file():
        uzt = read_input_file(upath)[1].get(G_INIT, {}).get(V_ZT)
    else:
        uzt = None
    if uzt is not None and not (uzt.shape == vzt.shape and np.allclose(uzt, vzt, rtol=1e-9,
                                                                       atol=0.0)):
        raise ValueError(f"zt differs: {case_dir / file_name('veg', cfg.expnr)} (prof.inp) vs "
                         f"{upath} /init/zt")


def _warn_missing_sveg(case_dir, cfg, built):
    if cfg.ltrees and cfg.itree_mode == 2 and "veg_forcing" not in {b[0] for b in built} \
            and not (case_dir / file_name("veg_forcing", cfg.expnr)).is_file():
        warnings.warn(f"{case_dir}: the solver will stop: itree_mode = 2 needs "
                      f"{file_name('veg_forcing', cfg.expnr)} /sw (from sveg.inp), and neither "
                      f"exists", stacklevel=3)


def _grid_attrs(cfg):
    return {"grid_itot": int(cfg.itot), "grid_jtot": int(cfg.jtot), "grid_ktot": int(cfg.ktot),
            "grid_dx": float(cfg.xlen) / int(cfg.itot), "grid_dy": float(cfg.ylen) / int(cfg.jtot)}


def _component_id(case_dir, cfg, comp, target, built_attrs):
    """``signature_id`` of the component file a forcing file at ``target`` drives."""
    if comp in built_attrs:
        return built_attrs[comp]["signature_id"]
    path = case_dir / file_name(comp, cfg.expnr)
    sig = build_signature(cfg, case_dir, comp)
    if not path.is_file():
        return signature_id(sig)
    kind, _, attrs = read_input_file(path)
    bad = compare_signature(attrs, sig)
    if bad:
        raise ValueError(f"{target}: drives {path}, which does not match "
                         f"namoptions.{cfg.expnr} ({'; '.join(bad)}); delete it or rerun the "
                         f"preprocessing")
    return attrs["signature_id"]


def convert_case(case_dir, expnr=None, kinds=None, force=False, verify=True,
                 remove_text=False) -> list[Path]:
    """Convert the legacy text inputs of ``case_dir``; return the NetCDF files written.

    ``kinds`` restricts the conversion to some of ``udales``/``udales_forcing``/``veg``/
    ``veg_forcing``.  An
    existing file is updated at group level; a group it already holds raises
    :class:`ConvertRefused` (nothing is written then) unless ``force``, which rewrites
    the whole file from text.  A file whose signature does not match namoptions raises
    ``ValueError`` (``force`` rewrites it).  ``remove_text`` deletes the text files that
    were converted, after every write has been verified; it needs ``verify``.
    Never edits namoptions.  Parse warnings (surplus rows ...) are Python warnings.
    """
    if remove_text and not verify:
        raise ValueError("remove_text needs verify=True: text is deleted only after a "
                         "verified write")
    case_dir = Path(case_dir)
    cfg = load_case_config(case_dir, expnr)
    kinds = list(FILES) if kinds is None else list(kinds)
    for k in kinds:
        if k not in FILES:
            raise ValueError(f"unknown kind {k!r}; expected one of {sorted(FILES)}")
    sources = legacy_sources(case_dir, cfg)
    _info_text_stays(case_dir, cfg)

    plans, refusals = [], []
    for kind in (k for k in FILES if k in kinds and k in sources):
        data, used = _BUILDERS[kind](case_dir, cfg, sources[kind])
        if not data:  # e.g. only an ignored scalar.inp: nothing is converted
            continue
        target = case_dir / file_name(kind, cfg.expnr)
        sig = build_signature(cfg, case_dir, kind)
        existing = None
        if target.exists() and force:
            unreadable = False
            try:
                edata = read_input_file(target)[1]
            except (ValueError, OSError):
                edata, unreadable = {}, True
            if unreadable and remove_text:
                refusals.append(f"{target}: unreadable, so --force cannot prove that nothing "
                                f"is dropped; rerun without --remove-text")
            elif unreadable:
                warnings.warn(f"{target}: unreadable; --force replaces it from text",
                              stacklevel=2)
            dropped = [f"group {g}" for g in edata if g not in data]
            dropped += [f"variable {v}" if g == "/" else f"variable {g}/{v}"
                        for g in edata if g in data for v in edata[g] if v not in data[g]]
            if dropped and remove_text:
                refusals.append(f"{target}: --force would drop group(s)/variable(s) {', '.join(dropped)} "
                                f"that have no text source; rerun without --remove-text")
            elif dropped:
                warnings.warn(f"{target}: --force rewrites the whole file; dropping group(s)/variable(s) "
                              f"{', '.join(dropped)} that have no text source", stacklevel=2)
        elif target.exists():
            ekind, edata, eattrs = read_input_file(target)
            if ekind != kind:
                raise ValueError(f"{target}: holds kind {ekind!r}, expected {kind!r}")
            bad = compare_signature(eattrs, sig)
            if bad:
                raise ValueError(f"{target}: does not match namoptions.{cfg.expnr} "
                                 f"({'; '.join(bad)}); delete the file or rerun the "
                                 f"preprocessing, or use --force to rewrite it from text")
            clash = [g for g in data if g in edata]
            if clash:
                refusals.append(f"{target} already has group(s) {', '.join(clash)}; "
                                f"not overwritten (use --force to rewrite the whole file "
                                f"from text)")
            existing = (edata, eattrs)
        _warn_switches(kind, cfg, data, target)
        plans.append((kind, target, data, used, sig, existing))
    if refusals:
        raise ConvertRefused("; ".join(refusals))

    # Phase 0: build and validate every file before anything is written.
    built = []
    for kind, target, data, used, sig, existing in plans:
        attrs = dict(sig)
        previous = None
        merged = data
        if existing is not None:
            edata, eattrs = existing
            merged = {**edata, **data}
            previous = eattrs.get("source_files")
            for k in ("sig_geometry_file", "sig_geometry_sha256", "sig_tree_source",
                      "sig_tree_source_sha256"):
                if k in eattrs and attrs.get(k) == "":
                    attrs[k] = eattrs[k]
        attrs["source_files"] = _sources_json(used, previous)
        attrs["created_by"] = CREATED_BY
        if kind == "veg":
            attrs.update(_grid_attrs(cfg))
        if kind in COMPONENT:
            attrs["component_signature_id"] = _component_id(
                case_dir, cfg, COMPONENT[kind], target, {b[0]: b[3] for b in built})
            if existing is not None:
                have = existing[1].get("component_signature_id")
                if have != attrs["component_signature_id"]:
                    raise ValueError(
                        f"{target}: drives a different {COMPONENT[kind]} file "
                        f"(component_signature_id file {have}, now "
                        f"{attrs['component_signature_id']}); delete it or use --force")
        attrs["signature_id"] = signature_id({k: attrs[k] for k in _spec(kind).sig_items})
        check_input(kind, merged, attrs, partial=True)
        if kind == "udales":
            for g in _COMPLETE:
                if g not in merged:
                    warnings.warn(f"{target}: has no {g} group; the solver needs it",
                                  stacklevel=2)
        built.append((kind, target, merged, attrs, used))

    _check_pairs(case_dir, cfg, built)
    _check_stale_forcing(case_dir, cfg, built)
    _check_veg_zt(case_dir, cfg, built)
    _warn_missing_sveg(case_dir, cfg, built)

    # Phase 1: write every file to a temporary beside its target and verify it; phase 2:
    # move them all into place.  Any failure removes the temporaries; no target is touched.
    pending = []
    try:
        for kind, target, merged, attrs, used in built:
            tmp = write_input_file(target, kind, merged, attrs, partial=True, commit=False)
            pending.append((tmp, target))
            if target.exists():
                os.chmod(tmp, stat.S_IMODE(target.stat().st_mode))
            if verify:
                bad = _verify(tmp, kind, merged, attrs)
                if bad:
                    raise ValueError(f"{target}: verification failed: {bad}; nothing was "
                                     f"written")
        written = []
        while pending:
            tmp, target = pending[0]
            try:
                commit_input_file(tmp, target)
            except OSError as e:
                done = ", ".join(str(t) for t in written) or "none"
                msg = (f"{e.strerror or e}; failed replacing {target}; already replaced: "
                       f"{done}; the text files were kept")
                if e.errno is None:
                    raise OSError(msg) from e
                raise type(e)(e.errno, msg, e.filename) from e
            pending.pop(0)
            written.append(target)
    finally:
        for tmp, _ in pending:
            if os.path.exists(tmp):
                os.remove(tmp)
    if remove_text:
        for *_, used in built:
            for f in used:
                f.unlink()
    return written
