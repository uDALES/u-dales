"""Convert the legacy text inputs of a case into the NetCDF-4 input files.

The entry point for users is :func:`udbase.convert_legacy_inputs`, which delegates to
:func:`convert_case`.  Rules (see ``docs/udales-input-files.md``):

* every in-scope legacy input file becomes its group; only ``timedepsveg.inp`` stays text;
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
from .ncio import (_check_attrs, _spec, check_input, check_nfcts, check_nvegpts, check_zt,
                   commit_input_file, input_dim, pack_sections, read_input_file,
                   write_input_file)
from .schema import COMPONENT, FILES, file_name, group_path, signature_id, var_name
from .signature import _sha256, build_signature, compare_signature

log = logging.getLogger(__name__)

CREATED_BY = "udbase_inputs 1 (ud_inp2nc)"
_IBM = "uvwc"

# kind -> legacy files it converts; {expnr} is the experiment number, {x} each of u v w c
# (the IBM files carry no experiment number)
LEGACY_FILES: dict[str, list[str]] = {
    "udales": ["prof.inp.{expnr}", "scalar.inp.{expnr}",
               "solid_{x}.txt", "fluid_boundary_{x}.txt", "facet_sections_{x}.txt"],
    "udales_forcing": ["lscale.inp.{expnr}", "timedepsurf.inp.{expnr}",
                       "timedepnudge.inp.{expnr}"],
    "veg": ["veg.inp.{expnr}", "veg_params.inp.{expnr}"],
    "veg_forcing": ["sveg.inp.{expnr}"],
    "geometry": ["facets.inp.{expnr}", "facetarea.inp.{expnr}", "svf.inp.{expnr}",
                 "vfsparse.inp.{expnr}", "vf.nc.inp.{expnr}"],
    "seb": ["factypes.inp.{expnr}", "Tfacinit.inp.{expnr}", "Tfacinit_layers.inp.{expnr}"],
    "seb_forcing": ["netsw.inp.{expnr}", "timedepsw.inp.{expnr}", "timedeplw.inp.{expnr}"],
}
# vegetation shortwave time series stays text: never converted, never removed
STAYS_TEXT = ["timedepsveg.inp.{expnr}"]


def _var_dim(kind: str, gid: str, vid: str, axis: int = 0) -> str:
    for v in FILES[kind].group_by_id(gid).vars:
        if v.id == vid:
            return v.dims[axis]
    raise KeyError(f"unknown var id {vid!r} in {kind}:{gid}")


# Group, variable and dimension names derived from the JSON schema (zero hard-coded names).
G_INIT = group_path("udales", "init")
G_IBM_PREFIX = group_path("udales", "ibm")
G_IBM = {x: group_path("udales", f"ibm_{x}") for x in _IBM}
G_LARGESCALE = group_path("udales_forcing", "largescale")
G_SURF = group_path("udales_forcing", "surf")
G_NUDGE = group_path("udales_forcing", "nudge")
G_VEG = group_path("veg", "root")
G_VEG_SW = group_path("veg_forcing", "sw")
G_GEOM_FACETS = group_path("geometry", "facets")
G_GEOM_VF = group_path("geometry", "viewfactors")
G_SEB_MAT = group_path("seb", "materials")
G_SEB_INIT = group_path("seb", "init")
G_SEB_SW = group_path("seb_forcing", "sw")
G_SEB_LW = group_path("seb_forcing", "lw")

V_ZT = var_name("udales", "init", "zt")
V_SV = var_name("udales", "init", "sv")
V_SOLID = var_name("udales", "ibm_u", "solid")
V_BOUNDARY = var_name("udales", "ibm_u", "boundary")
V_SECTIONS = var_name("udales", "ibm_u", "sections")
V_VEG_IJK = tuple(var_name("veg", "root", c) for c in ("i", "j", "k"))
V_VEG_ZT = var_name("veg", "root", "zt")
V_VEG_TIME_SW = var_name("veg_forcing", "sw", "time_sw")
V_VEG_SW = var_name("veg_forcing", "sw", "sw")
V_FACETS = var_name("geometry", "facets", "facets")
V_FACNORM = var_name("geometry", "facets", "facnorm")
V_FACA = var_name("geometry", "facets", "faca")
V_SVF = var_name("geometry", "facets", "svf")
V_VF_ROW = var_name("geometry", "viewfactors", "vf_row")
V_VF_COL = var_name("geometry", "viewfactors", "vf_col")
V_VF = var_name("geometry", "viewfactors", "vf")
V_MAT_NLAYERS = var_name("seb", "materials", "nlayers")
V_FACNODE_OFFSET = var_name("seb", "init", "facnode_offset")
V_FACT = var_name("seb", "init", "facT")
V_SEB_TIME_SW = var_name("seb_forcing", "sw", "time_sw")
V_NETSW = var_name("seb_forcing", "sw", "netsw")
V_SEB_TIME_LW = var_name("seb_forcing", "lw", "time_lw")
V_SKYLW = var_name("seb_forcing", "lw", "skyLW")

D_ZT = _var_dim("udales", "init", "zt")
D_NVEGPTS = _var_dim("veg", "root", "i")
D_NFCTS = _var_dim("geometry", "facets", "facets")
D_NFCTS_P1 = _var_dim("seb", "init", "facnode_offset")
D_SEB_SW_NFCTS = _var_dim("seb_forcing", "sw", "netsw", 1)

V_HEIGHT = "height"  # internal key returned by legacy.read_lscale / read_timedepnudge
T_AXIS = {
    G_LARGESCALE: var_name("udales_forcing", "largescale", "time_largescale"),
    G_SURF: var_name("udales_forcing", "surf", "time_surf"),
    G_NUDGE: var_name("udales_forcing", "nudge", "time_nudge"),
}
_TIMEDEP_SWITCH = {G_SURF: "ltimedepsurf", G_NUDGE: "ltimedepnudge"}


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
        log.info("%s stay text: not converted and not removed (solver does not read timedepsveg)",
                 ", ".join(left))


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
    if kind == "udales" and not cfg.libm and any(g.startswith(G_IBM_PREFIX + "/") for g in data):
        off(G_IBM_PREFIX, "libm")
    if kind == "udales_forcing":
        for g in data:
            if g in _TIMEDEP_SWITCH and not getattr(cfg, _TIMEDEP_SWITCH[g]):
                off(g, _TIMEDEP_SWITCH[g])
    if kind == "geometry" and not cfg.lEB:
        if G_GEOM_VF in data:
            off(G_GEOM_VF, "lEB")
        if V_SVF in data.get(G_GEOM_FACETS, {}):
            off("svf.inp", "lEB")
    if kind == "seb_forcing":
        if G_SEB_SW in data and not cfg.lEB:
            off(G_SEB_SW, "lEB")
        if G_SEB_LW in data and not cfg.ltimedeplw:
            off(G_SEB_LW, "ltimedeplw")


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
        data[G_IBM[x]] = g
    return data, used


def _build_udales(case_dir, cfg, files):
    ex = cfg.expnr
    p = lambda name: case_dir / name  # noqa: E731
    data, used = {}, []
    prof_p, scal_p = (p(f"{n}.inp.{ex}") for n in ("prof", "scalar"))
    zt_ref = None
    if prof_p.is_file():
        prof_raw = legacy.read_prof(prof_p, cfg.ktot)
        prof = {var_name("udales", "init", k): v for k, v in prof_raw.items()}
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
    return legacy.read_prof(prof_p, cfg.ktot)["zt"] if prof_p.is_file() else None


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
                             f"stores the heights {V_VEG_ZT} of prof.inp column 1 (or of {ud.name})")
    pts = legacy.read_veg(veg)
    n = pts.shape[0]
    g = {c: np.ascontiguousarray(pts[:, m]) for m, c in enumerate(V_VEG_IJK)}
    for c, top in zip(V_VEG_IJK, (cfg.itot, cfg.jtot, cfg.ktot)):
        if n and (g[c].min() < 1 or g[c].max() > top):
            raise ValueError(f"{veg}: variable {c!r} ranges {g[c].min()}..{g[c].max()}, outside "
                             f"1..{top} (1-based, namoptions {'ijk'[V_VEG_IJK.index(c)]}tot)")
    par_raw = legacy.read_veg_params(par, n)
    g.update({var_name("veg", "root", k): v for k, v in par_raw.items()})
    g[V_VEG_ZT] = np.array(zt, np.float64)
    return {G_VEG: g}, [veg, par]


def _build_veg_forcing(case_dir, cfg, files):
    ex = cfg.expnr
    sv, veg = case_dir / f"sveg.inp.{ex}", case_dir / f"veg.inp.{ex}"
    vnc = case_dir / file_name("veg", ex)
    if veg.is_file():
        n = legacy.read_veg(veg).shape[0]
    elif vnc.is_file():
        n = input_dim(vnc, G_VEG, D_NVEGPTS)
        if n is None:
            raise ValueError(f"{sv}: the number of vegetation points comes from {vnc.name}, "
                             f"which has no {D_NVEGPTS} dimension (not a valid veg file?)")
    else:
        raise ValueError(f"{sv}: the number of vegetation points comes from {veg.name} or "
                         f"{vnc.name}, and neither exists")
    sw = legacy.read_sveg(sv, n)
    return {G_VEG_SW: {V_VEG_TIME_SW: np.zeros(1), V_VEG_SW: sw.reshape(1, n)}}, [sv]


def _build_udales_forcing(case_dir, cfg, files):
    ex, c = cfg.expnr, cfg.counts
    p = lambda n: case_dir / f"{n}.inp.{ex}"  # noqa: E731
    data, used = {}, []
    zt_ref = _prof_zt(case_dir, cfg)
    prof_name = p("prof").name
    if p("lscale").is_file():
        ls = legacy.read_lscale(p("lscale"), cfg.ktot)
        _check_height(p("lscale"), ls.pop(V_HEIGHT), zt_ref, prof_name)
        data[G_LARGESCALE] = {
            T_AXIS[G_LARGESCALE]: np.zeros(1),
            **{var_name("udales_forcing", "largescale", k): v.reshape(1, -1)
               for k, v in ls.items()},
        }
        used.append(p("lscale"))
    if p("timedepsurf").is_file():
        sf = legacy.read_timedepsurf(p("timedepsurf"), c.get("ntimedepsurf"))
        sf_mapped = {
            (T_AXIS[G_SURF] if k == "time" else var_name("udales_forcing", "surf", k)): v
            for k, v in sf.items()
        }
        data[G_SURF] = sf_mapped
        used.append(p("timedepsurf"))
    if p("timedepnudge").is_file():
        nd = legacy.read_timedepnudge(p("timedepnudge"), c.get("ntimedepnudge"), cfg.ktot)
        if zt_ref is not None:
            _check_height(p("timedepnudge"), nd[V_HEIGHT], zt_ref[np.newaxis, :], prof_name)
        del nd[V_HEIGHT]
        nd_mapped = {
            (T_AXIS[G_NUDGE] if k == "time" else var_name("udales_forcing", "nudge", k)): v
            for k, v in nd.items()
        }
        data[G_NUDGE] = nd_mapped
        used.append(p("timedepnudge"))
    return data, used


def _expected_nfcts(cfg):
    return cfg.nfcts if (cfg.nfcts is not None and cfg.nfcts > 0) else None


def _load_facets_array(case_dir, cfg):
    """Return facet type ids ``i4(nfcts)`` from facets.inp or geometry.nc.inp, else None."""
    ex = cfg.expnr
    facets_p = case_dir / f"facets.inp.{ex}"
    if facets_p.is_file():
        return legacy.read_facets(facets_p, _expected_nfcts(cfg))["facets"]
    geom_p = case_dir / file_name("geometry", ex)
    if geom_p.is_file():
        return read_input_file(geom_p)[1].get(G_GEOM_FACETS, {}).get(V_FACETS)
    return None


def _build_geometry(case_dir, cfg, files):
    ex = cfg.expnr
    facets_p = case_dir / f"facets.inp.{ex}"
    faca_p = case_dir / f"facetarea.inp.{ex}"
    svf_p = case_dir / f"svf.inp.{ex}"
    vfs_p = case_dir / f"vfsparse.inp.{ex}"
    vfd_p = case_dir / f"vf.nc.inp.{ex}"

    if not facets_p.is_file():
        have = ", ".join(f.name for f in files)
        raise ValueError(f"{facets_p.name} is missing, but {have} exist(s); "
                         f"{facets_p.name} is required to build {file_name('geometry', ex)}")

    data, used = {}, []
    fac = legacy.read_facets(facets_p, _expected_nfcts(cfg))
    nfcts = len(fac["facets"])
    used.append(facets_p)
    g_facets = {
        V_FACETS: fac["facets"],
        V_FACNORM: fac["facnorm"],
    }
    if faca_p.is_file():
        g_facets[V_FACA] = legacy.read_facetarea(faca_p, nfcts)
        used.append(faca_p)
    if svf_p.is_file():
        g_facets[V_SVF] = legacy.read_svf(svf_p, nfcts)
        used.append(svf_p)
    data[G_GEOM_FACETS] = g_facets

    vf_src = None
    if vfs_p.is_file() and vfd_p.is_file():
        if cfg.lvfsparse:
            vf_src = vfs_p
            warnings.warn(f"{vfd_p}: ignored because namoptions lvfsparse = .true. "
                          f"(using {vfs_p.name})", stacklevel=2)
        else:
            vf_src = vfd_p
            warnings.warn(f"{vfs_p}: ignored because namoptions lvfsparse = .false. "
                          f"(using {vfd_p.name})", stacklevel=2)
    elif vfs_p.is_file():
        vf_src = vfs_p
    elif vfd_p.is_file():
        vf_src = vfd_p

    if vf_src is not None:
        if vf_src == vfs_p:
            vf_raw = legacy.read_vfsparse(vfs_p, cfg.counts.get("nnz"))
            if len(vf_raw["vf_row"]) > 1:
                order = np.lexsort((vf_raw["vf_col"], vf_raw["vf_row"]))
                vf_row = np.ascontiguousarray(vf_raw["vf_row"][order], dtype=np.int32)
                vf_col = np.ascontiguousarray(vf_raw["vf_col"][order], dtype=np.int32)
                vf_val = np.ascontiguousarray(vf_raw["vf"][order], dtype=np.float64)
            else:
                vf_row, vf_col, vf_val = vf_raw["vf_row"], vf_raw["vf_col"], vf_raw["vf"]
        else:
            vf_raw = legacy.read_vf_dense(vfd_p, expected_nfcts=nfcts)
            vf_row, vf_col, vf_val = vf_raw["vf_row"], vf_raw["vf_col"], vf_raw["vf"]
        if len(vf_row) > 0:
            if nfcts == 0 or int(vf_row.min()) < 1 or int(vf_row.max()) > nfcts:
                raise ValueError(f"{vf_src}: {V_VF_ROW} ranges {int(vf_row.min())}.."
                                 f"{int(vf_row.max())}, outside 1..{nfcts}")
            if int(vf_col.min()) < 1 or int(vf_col.max()) > nfcts:
                raise ValueError(f"{vf_src}: {V_VF_COL} ranges {int(vf_col.min())}.."
                                 f"{int(vf_col.max())}, outside 1..{nfcts}")
        data[G_GEOM_VF] = {V_VF_ROW: vf_row, V_VF_COL: vf_col, V_VF: vf_val}
        used.append(vf_src)
    return data, used


def _build_seb(case_dir, cfg, files):
    ex = cfg.expnr
    ft_p = case_dir / f"factypes.inp.{ex}"
    tf_p = case_dir / f"Tfacinit.inp.{ex}"
    tfl_p = case_dir / f"Tfacinit_layers.inp.{ex}"

    data, used = {}, []
    L = None
    if ft_p.is_file():
        mat_raw = legacy.read_factypes(ft_p, nfaclyrs=cfg.counts.get("nfaclyrs"))
        L = int(mat_raw["nlayers"][0])
        data[G_SEB_MAT] = {var_name("seb", "materials", k): v for k, v in mat_raw.items()}
        used.append(ft_p)
    else:
        seb_p = case_dir / file_name("seb", ex)
        if seb_p.is_file():
            mat_g = read_input_file(seb_p)[1].get(G_SEB_MAT)
            if mat_g is not None and V_MAT_NLAYERS in mat_g and len(mat_g[V_MAT_NLAYERS]) > 0:
                L = int(mat_g[V_MAT_NLAYERS][0])
        if L is None:
            L = int(cfg.nfaclyrs)

    if tf_p.is_file() or tfl_p.is_file():
        facets = _load_facets_array(case_dir, cfg)
        if facets is None or len(facets) == 0:
            present = ", ".join(p.name for p in (tf_p, tfl_p) if p.is_file())
            warnings.warn(f"{present}: skipped because no facets exist (facets.inp / "
                          f"{file_name('geometry', ex)} absent or nfcts = 0)", stacklevel=2)
        else:
            nfcts = len(facets)
            if cfg.lfacTlyrs and tfl_p.is_file():
                use_layers = True
                if tf_p.is_file():
                    warnings.warn(f"{tf_p}: ignored because namoptions lfacTlyrs = .true. "
                                  f"(using {tfl_p.name})", stacklevel=2)
            elif not cfg.lfacTlyrs and tf_p.is_file():
                use_layers = False
                if tfl_p.is_file():
                    warnings.warn(f"{tfl_p}: ignored because namoptions lfacTlyrs = .false. "
                                  f"(using {tf_p.name})", stacklevel=2)
            elif tfl_p.is_file():
                use_layers = True
            else:
                use_layers = False

            # Bit-for-bit match to src/initfac.f90:299-351
            facT = np.empty((nfcts, L + 1), dtype=np.float64)
            inner = np.where(facets > 0, float(cfg.bldT), float(cfg.flrT))
            if use_layers:
                t_lyrs = legacy.read_Tfacinit_layers(tfl_p, L, nfcts)
                facT[:, :L] = t_lyrs
                facT[:, L] = inner
                used.append(tfl_p)
            else:
                t_init = legacy.read_Tfacinit(tf_p, nfcts)
                facT[:, 0] = t_init
                facT[:, L] = inner
                for j in range(1, L):
                    facT[:, j] = t_init - (t_init - inner) / L * j
                used.append(tf_p)

            wT = float(cfg.flrT) if cfg.waterT < 0.0 else float(cfg.waterT)
            facwater = (facets <= -20) & (facets > -30)
            facT[facwater, :] = wT

            facnode_offset = np.arange(nfcts + 1, dtype=np.int32) * np.int32(L + 1)
            data[G_SEB_INIT] = {
                V_FACNODE_OFFSET: facnode_offset,
                V_FACT: np.ascontiguousarray(facT.reshape(-1), dtype=np.float64),
            }
    return data, used


def _build_seb_forcing(case_dir, cfg, files):
    ex = cfg.expnr
    netsw_p = case_dir / f"netsw.inp.{ex}"
    tsw_p = case_dir / f"timedepsw.inp.{ex}"
    tlw_p = case_dir / f"timedeplw.inp.{ex}"

    data, used = {}, []
    if tsw_p.is_file() or netsw_p.is_file():
        facets_p = case_dir / f"facets.inp.{ex}"
        geom_p = case_dir / file_name("geometry", ex)
        if facets_p.is_file():
            nfcts = len(legacy.read_facets(facets_p, _expected_nfcts(cfg))["facets"])
        elif geom_p.is_file():
            nfcts = input_dim(geom_p, "/", D_NFCTS)
        else:
            nfcts = _expected_nfcts(cfg)

        if tsw_p.is_file():
            tsw = legacy.read_timedepsw(tsw_p, cfg.counts.get("ntimedepsw"), nfcts)
            time_sw = np.ascontiguousarray(tsw["time"], dtype=np.float64)
            netsw_2d = np.ascontiguousarray(tsw["netsw"].T, dtype=np.float64)
            data[G_SEB_SW] = {V_SEB_TIME_SW: time_sw, V_NETSW: netsw_2d}
            used.append(tsw_p)
            if netsw_p.is_file():
                nsw0 = legacy.read_netsw(netsw_p, netsw_2d.shape[1])
                if netsw_2d.shape[0] > 0 and not np.allclose(nsw0, netsw_2d[0],
                                                             rtol=1e-6, atol=1e-9):
                    warnings.warn(f"{netsw_p}: values differ from {tsw_p.name} time step 0; "
                                  f"{tsw_p.name} is stored in {G_SEB_SW}", stacklevel=2)
                used.append(netsw_p)
        else:
            nsw = legacy.read_netsw(netsw_p, nfcts)
            data[G_SEB_SW] = {
                V_SEB_TIME_SW: np.zeros(1, dtype=np.float64),
                V_NETSW: np.ascontiguousarray(nsw.reshape(1, -1), dtype=np.float64),
            }
            used.append(netsw_p)

    if tlw_p.is_file():
        tlw = legacy.read_timedeplw(tlw_p, cfg.counts.get("ntimedeplw"))
        data[G_SEB_LW] = {
            V_SEB_TIME_LW: np.ascontiguousarray(tlw["time"], dtype=np.float64),
            V_SKYLW: np.ascontiguousarray(tlw["skyLW"], dtype=np.float64),
        }
        used.append(tlw_p)
    return data, used


_BUILDERS = {
    "udales": _build_udales,
    "udales_forcing": _build_udales_forcing,
    "veg": _build_veg,
    "veg_forcing": _build_veg_forcing,
    "geometry": _build_geometry,
    "seb": _build_seb,
    "seb_forcing": _build_seb_forcing,
}


# ---------------------------------------------------------------- verify / merge

def _verify(path, kind, expected, attrs, group_attrs=None):
    """Read ``path`` back; return a message for the first difference, else None."""
    from .ncio import _resolve_group_attrs, read_group_attrs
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
    want_ga = _resolve_group_attrs(_spec(kind), expected, want, group_attrs)
    if want_ga:
        got_gattrs = read_group_attrs(path)
        for gpath, expected_ga in want_ga.items():
            have_ga = got_gattrs.get(gpath, {})
            for k, v in expected_ga.items():
                if k not in have_ga:
                    return f"group {gpath} attribute {k}: missing, expected {v!r}"
                h = have_ga[k]
                if isinstance(v, str):
                    same = h == v
                else:
                    same = np.asarray(h).dtype == np.asarray(v).dtype and h == v
                if not same:
                    return f"group {gpath} attribute {k}: {h!r}, expected {v!r}"
    return None


def _sources_json(paths, previous=None):
    merged = {s["name"]: s["sha256"] for s in json.loads(previous)} if previous else {}
    for p in paths:
        merged[p.name] = _sha256(p)
    return json.dumps([{"name": n, "sha256": h} for n, h in sorted(merged.items())])


def _check_pairs(case_dir, cfg, built):
    """Cross-file checks of every forcing/SEB file against its component/geometry file.

    ``zt`` (udales_forcing), ``nvegpts`` (veg_forcing), and ``nfcts`` (geometry, seb /init,
    seb_forcing /sw) must agree; each side comes from the data about to be written, else from
    the file already there.
    """
    done = {b[0]: b for b in built}
    for forcing, comp in COMPONENT.items():
        fpath, cpath = case_dir / file_name(forcing, cfg.expnr), case_dir / file_name(comp, cfg.expnr)

        def dim(kind, path, group, name, shape_of):
            if kind in done:
                return shape_of(done[kind][2], done[kind][3])
            return input_dim(path, group, name) if path.is_file() else None

        if forcing == "udales_forcing":
            check_zt(dim(forcing, fpath, "/", D_ZT, lambda d, a: a["sig_ktot"]), fpath,
                     dim(comp, cpath, "/", D_ZT, lambda d, a: a["sig_ktot"]), cpath)
        elif forcing == "veg_forcing":
            check_nvegpts(
                dim(forcing, fpath, "/", D_NVEGPTS, lambda d, a: d[G_VEG_SW][V_VEG_SW].shape[1]), fpath,
                dim(comp, cpath, G_VEG, D_NVEGPTS, lambda d, a: d[G_VEG][V_VEG_IJK[0]].shape[0]),
                cpath)

    gpath = case_dir / file_name("geometry", cfg.expnr)
    spath = case_dir / file_name("seb", cfg.expnr)
    sfpath = case_dir / file_name("seb_forcing", cfg.expnr)

    if "geometry" in done:
        g_nfcts = (done["geometry"][2][G_GEOM_FACETS][V_FACETS].shape[0]
                   if G_GEOM_FACETS in done["geometry"][2] else None)
    else:
        g_nfcts = input_dim(gpath, "/", D_NFCTS) if gpath.is_file() else None

    if "seb" in done:
        s_nfcts = (len(done["seb"][2][G_SEB_INIT][V_FACNODE_OFFSET]) - 1
                   if G_SEB_INIT in done["seb"][2] else None)
    elif spath.is_file():
        n_p1 = input_dim(spath, G_SEB_INIT, D_NFCTS_P1)
        s_nfcts = n_p1 - 1 if n_p1 is not None else None
    else:
        s_nfcts = None

    if "seb_forcing" in done:
        sf_nfcts = (done["seb_forcing"][2][G_SEB_SW][V_NETSW].shape[1]
                    if G_SEB_SW in done["seb_forcing"][2] else None)
    else:
        sf_nfcts = input_dim(sfpath, G_SEB_SW, D_SEB_SW_NFCTS) if sfpath.is_file() else None

    check_nfcts(s_nfcts, spath, g_nfcts, gpath)
    check_nfcts(sf_nfcts, sfpath, g_nfcts, gpath)
    check_nfcts(sf_nfcts, sfpath, s_nfcts, spath)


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
    vzt = done["veg"][2][G_VEG][V_VEG_ZT]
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

    ``kinds`` restricts the conversion to a subset of ``udales``, ``udales_forcing``,
    ``veg``, ``veg_forcing``, ``geometry``, ``seb``, ``seb_forcing``.  An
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

    # Always process component files (udales, veg, geometry, seb) before forcing files
    # (udales_forcing, veg_forcing, seb_forcing) so component_signature_id sees newly built files.
    ordered_kinds = [k for k in FILES if k in kinds and k in sources and k not in COMPONENT] + [
        k for k in FILES if k in kinds and k in sources and k in COMPONENT
    ]

    plans, refusals = [], []
    for kind in ordered_kinds:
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
            from .ncio import read_group_attrs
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
            existing = (edata, eattrs, read_group_attrs(target))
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
        group_attrs = {}
        if existing is not None:
            edata, eattrs, egattrs = existing
            merged = {**edata, **data}
            for gpath, ga in egattrs.items():
                if gpath not in data and gpath in merged:
                    group_attrs[gpath] = dict(ga)
            previous = eattrs.get("source_files")
            for k in ("sig_geometry_file", "sig_geometry_sha256", "sig_tree_source",
                      "sig_tree_source_sha256"):
                if k in eattrs and attrs.get(k) == "":
                    attrs[k] = eattrs[k]
        if kind == "seb" and G_SEB_INIT in data:
            group_attrs[G_SEB_INIT] = {
                "sig_bldT": float(cfg.bldT),
                "sig_flrT": float(cfg.flrT),
                "sig_waterT": float(cfg.waterT),
            }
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
        for g in _spec(kind).groups:
            if not g.optional and g.path not in merged:
                warnings.warn(f"{target}: has no {g.path} group; the solver needs it",
                              stacklevel=2)
        built.append((kind, target, merged, attrs, used, group_attrs))

    _check_pairs(case_dir, cfg, built)
    _check_stale_forcing(case_dir, cfg, built)
    _check_veg_zt(case_dir, cfg, built)
    _warn_missing_sveg(case_dir, cfg, built)

    # Phase 1: write every file to a temporary beside its target and verify it; phase 2:
    # move them all into place.  Any failure removes the temporaries; no target is touched.
    pending = []
    try:
        for kind, target, merged, attrs, used, group_attrs in built:
            tmp = write_input_file(target, kind, merged, attrs, partial=True, commit=False,
                                   group_attrs=group_attrs)
            pending.append((tmp, target))
            if target.exists():
                os.chmod(tmp, stat.S_IMODE(target.stat().st_mode))
            if verify:
                bad = (_verify(tmp, kind, merged, attrs, group_attrs=group_attrs)
                       if group_attrs else _verify(tmp, kind, merged, attrs))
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
        for *_, used, _ in built:
            for f in used:
                f.unlink()
    return written
