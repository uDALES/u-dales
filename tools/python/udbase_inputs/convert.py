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
import os
import stat
import warnings
from pathlib import Path

import numpy as np

from . import legacy
from .legacy import load_case_config
from .ncio import (_check_attrs, _spec, check_input, check_nvegpts, commit_input_file,
                   input_dim, pack_sections, read_input_file, write_input_file)
from .schema import FILES, file_name
from .signature import _sha256, build_signature, compare_signature

CREATED_BY = "udbase_inputs 1 (ud_inp2nc)"
_IBM = "uvwc"

# kind -> text files it converts; {expnr} is the experiment number, {x} each of u v w c
# (the IBM files carry no experiment number)
LEGACY_FILES: dict[str, list[str]] = {
    "udales": ["prof.inp.{expnr}", "scalar.inp.{expnr}", "lscale.inp.{expnr}",
               "solid_{x}.txt", "fluid_boundary_{x}.txt", "facet_sections_{x}.txt"],
    "veg": ["veg.inp.{expnr}", "veg_params.inp.{expnr}", "sveg.inp.{expnr}"],
    "timedep": ["timedepsurf.inp.{expnr}", "timedepnudge.inp.{expnr}", "timedeplw.inp.{expnr}",
                "timedepsw.inp.{expnr}", "timedepsveg.inp.{expnr}"],
}


# Group and variable names the converter places legacy data under.  Every name of the
# NetCDF layout used in the logic below comes from here (the layout itself is defined in
# ``schema.py``), so a rename of the format is a change to this table only.
G_INIT, G_FORCING, G_IBM = "/init", "/forcing", "/ibm/{x}"
G_SURF, G_NUDGE, G_LW, G_SW = "/surf", "/nudge", "/lw", "/sw"
G_VEG = "/"
V_SV, V_SOLID, V_BOUNDARY, V_SECTIONS = "sv", "solid", "boundary", "sections"
V_VEG_IJK = ("i", "j", "k")
V_SVEG, V_NETSW = "sveg", "netsw"
V_ZT, V_HEIGHT = "zt", "height"   # prof column 1; the height column of legacy files
# time axis (dimension and coordinate variable) of each timedep group; the legacy readers
# call it "time"
T_AXIS = {G_SURF: "time_surf", G_NUDGE: "time_nudge", G_LW: "time_lw", G_SW: "time_sw"}
_TIMEDEP_SWITCH = {G_SURF: "ltimedepsurf", G_NUDGE: "ltimedepnudge", G_LW: "ltimedeplw",
                   G_SW: "ltimedepsw"}
_COMPLETE = (G_INIT,)  # groups the solver needs in udales.nc.inp (/forcing is optional)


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
    ibm = G_IBM.split("/{x}")[0]
    if kind == "udales" and not cfg.libm and any(g.startswith(ibm + "/") for g in data):
        off(ibm, "libm")
    if kind == "timedep":
        for g in data:
            if not getattr(cfg, _TIMEDEP_SWITCH[g]):
                off(g, _TIMEDEP_SWITCH[g])
            elif g == G_SW and V_NETSW not in data[g]:
                warnings.warn(f"{target}: {G_SW} has no {V_NETSW} (only the vegetation "
                              f"shortwave, which the solver never reads) but namoptions "
                              f"ltimedepsw = .true. makes the solver read {V_NETSW}",
                              stacklevel=3)


def _axis(group, d):
    """Rename the legacy ``time`` key of a timedep group to its time axis name."""
    d = dict(d)
    d[T_AXIS[group]] = d.pop("time")
    return d


def _build_udales(case_dir, cfg, files):
    ex = cfg.expnr
    p = lambda name: case_dir / name  # noqa: E731
    data, used = {}, []
    prof_p, scal_p, ls_p = (p(f"{n}.inp.{ex}") for n in ("prof", "scalar", "lscale"))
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
    if ls_p.is_file():
        ls = legacy.read_lscale(ls_p, cfg.ktot)
        _check_height(ls_p, ls.pop(V_HEIGHT), zt_ref, prof_p.name)
        data[G_FORCING] = ls
        used.append(ls_p)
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
        c = cfg.counts
        g = {V_SOLID: legacy.read_ijk(solid, c.get(f"nsolpts_{x}"))}
        used.append(solid)
        if fb.is_file():
            g[V_BOUNDARY] = legacy.read_ijk(fb, c.get(f"nbndpts_{x}"))
            fsec = legacy.read_facet_sections(fs, c.get(f"nfctsecs_{x}"))
            g[V_SECTIONS] = pack_sections(fsec["secfacids"], fsec["secareas"],
                                          fsec["secbndptids"], fsec["bnddst"])
            used += [fb, fs]
        data[G_IBM.format(x=x)] = g
    return data, used


def _build_veg(case_dir, cfg, files):
    ex = cfg.expnr
    veg, par, sv = (case_dir / f"{n}.inp.{ex}" for n in ("veg", "veg_params", "sveg"))
    present = [f for f in (veg, par) if f.is_file()]
    if len(present) < 2:
        have = present or [sv]   # only sveg.inp left: that is what exists
        miss = [f.name for f in (veg, par) if not f.is_file()]
        raise ValueError(f"{have[0].name} exists but {' and '.join(miss)} "
                         f"{'is' if len(miss) == 1 else 'are'} missing"
                         f"{_hint(cfg.ltrees, 'ltrees', have[0].name)}")
    pts = legacy.read_veg(veg)
    n = pts.shape[0]
    g = {c: np.ascontiguousarray(pts[:, m]) for m, c in enumerate(V_VEG_IJK)}
    g.update(legacy.read_veg_params(par, n))
    used = [veg, par]
    if sv.is_file():
        g[V_SVEG] = legacy.read_sveg(sv, n)
        used.append(sv)
    return {G_VEG: g}, used


def _build_timedep(case_dir, cfg, files):
    ex, c = cfg.expnr, cfg.counts
    p = lambda n: case_dir / f"{n}.inp.{ex}"  # noqa: E731
    data, used = {}, []
    if p("timedepsurf").is_file():
        data[G_SURF] = _axis(G_SURF, legacy.read_timedepsurf(p("timedepsurf"),
                                                              c.get("ntimedepsurf")))
        used.append(p("timedepsurf"))
    if p("timedepnudge").is_file():
        nd = legacy.read_timedepnudge(p("timedepnudge"), c.get("ntimedepnudge"), cfg.ktot)
        prof_p = p("prof")
        if prof_p.is_file():
            zt = legacy.read_prof(prof_p, cfg.ktot)[V_ZT]
            _check_height(p("timedepnudge"), nd[V_HEIGHT], zt[np.newaxis, :], prof_p.name)
        del nd[V_HEIGHT]
        data[G_NUDGE] = _axis(G_NUDGE, nd)
        used.append(p("timedepnudge"))
    if p("timedeplw").is_file():
        data[G_LW] = _axis(G_LW, legacy.read_timedeplw(p("timedeplw"), c.get("ntimedeplw")))
        used.append(p("timedeplw"))
    sw = {}
    if p("timedepsw").is_file():
        sw = _axis(G_SW, legacy.read_timedepsw(p("timedepsw"), c.get("ntimedepsw"), cfg.nfcts))
        used.append(p("timedepsw"))
    if p("timedepsveg").is_file():
        # written by udprep, never read by the solver; it shares /sw and its time axis
        tv = _axis(G_SW, legacy.read_timedepsveg(p("timedepsveg"), c.get("ntimedepsw")))
        ax = T_AXIS[G_SW]
        if sw and not np.array_equal(sw[ax], tv[ax]):
            raise ValueError(
                f"{p('timedepsw')} and {p('timedepsveg')}: the time rows differ "
                f"({sw[ax].shape[0]} vs {tv[ax].shape[0]} entries or different values); the "
                f"facet and vegetation shortwave share one time axis ({ax}) in {G_SW}")
        sw.update(tv)
        used.append(p("timedepsveg"))
    if sw:
        data[G_SW] = sw
    return data, used


_BUILDERS = {"udales": _build_udales, "veg": _build_veg, "timedep": _build_timedep}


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


def _check_nfcts(cfg, target, merged):
    """``netsw`` of ``/sw`` (new or already in the file) must have namoptions ``nfcts`` facets."""
    netsw = merged.get(G_SW, {}).get(V_NETSW)
    if netsw is not None and cfg.nfcts is not None and cfg.nfcts >= 0 \
            and netsw.shape[0] != cfg.nfcts:
        raise ValueError(f"{target}: {G_SW} has nfcts = {netsw.shape[0]}, but "
                         f"namoptions.{cfg.expnr} has nfcts = {cfg.nfcts}")


def _check_vegetation_counts(case_dir, cfg, built):
    """``nvegpts`` of ``/sw/sveg`` in timedep.nc.inp must equal that of veg.nc.inp.

    Each side comes from the data about to be written, else from the file already there.
    """
    names = {k: file_name(k, cfg.expnr) for k in ("veg", "timedep")}
    counts = {}
    for kind, target, merged, attrs, used in built:
        if kind == "veg":
            counts[kind] = merged[G_VEG][V_VEG_IJK[0]].shape[0]
        elif kind == "timedep" and V_SVEG in merged.get(G_SW, {}):
            counts[kind] = merged[G_SW][V_SVEG].shape[0]
    done = {b[0] for b in built}
    if "veg" not in done and (case_dir / names["veg"]).is_file():
        counts["veg"] = input_dim(case_dir / names["veg"], G_VEG, "nvegpts")
    if "timedep" not in done and (case_dir / names["timedep"]).is_file():
        counts["timedep"] = input_dim(case_dir / names["timedep"], G_SW, "nvegpts")
    check_nvegpts(counts.get("timedep"), case_dir / names["timedep"],
                  counts.get("veg"), case_dir / names["veg"])


def convert_case(case_dir, expnr=None, kinds=None, force=False, verify=True,
                 remove_text=False) -> list[Path]:
    """Convert the legacy text inputs of ``case_dir``; return the NetCDF files written.

    ``kinds`` restricts the conversion to some of ``udales``/``veg``/``timedep``.  An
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
            for k in ("sig_geometry_file", "sig_geometry_sha256"):
                if k in eattrs and attrs.get(k) == "":
                    attrs[k] = eattrs[k]
        attrs["source_files"] = _sources_json(used, previous)
        attrs["created_by"] = CREATED_BY
        _check_nfcts(cfg, target, merged)
        check_input(kind, merged, attrs, partial=True)
        if kind == "udales":
            for g in _COMPLETE:
                if g not in merged:
                    warnings.warn(f"{target}: has no {g} group; the solver needs it",
                                  stacklevel=2)
        built.append((kind, target, merged, attrs, used))

    _check_vegetation_counts(case_dir, cfg, built)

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
