"""What :class:`udbase.UDBase` reads from a case's NetCDF input files.

Each method returns the data from the NetCDF file holding it, or ``None`` when
that file (or group) is absent so the caller falls back to the legacy text.
Files are read once per instance (large forcing series such as ``seb_forcing /sw``
are sliced directly from NetCDF without caching the full 2-D array).
"""
from __future__ import annotations

import operator
import warnings
from pathlib import Path

import netCDF4
import numpy as np

from . import legacy
from .legacy import _LSCALE, _VEG_PARAMS
from .ncio import input_dim, read_input_file, unpack_names
from .schema import FILES, FORMAT_VERSION, file_name, group_path, var_name


def _var_dim(kind: str, gid: str, vid: str, axis: int = 0) -> str:
    for v in FILES[kind].group_by_id(gid).vars:
        if v.id == vid:
            return v.dims[axis]
    raise KeyError(f"unknown var id {vid!r} in {kind}:{gid}")


_G_UDALES_INIT = group_path("udales", "init")
_G_UDALES_IBM = {x: group_path("udales", f"ibm_{x}") for x in "uvwc"}
_G_LARGESCALE = group_path("udales_forcing", "largescale")
_G_SURF = group_path("udales_forcing", "surf")
_G_NUDGE = group_path("udales_forcing", "nudge")
_G_VEG = group_path("veg", "root")
_G_GEOM_FACETS = group_path("geometry", "facets")
_G_GEOM_VF = group_path("geometry", "viewfactors")
_G_SEB_MAT = group_path("seb", "materials")
_G_SEB_INIT = group_path("seb", "init")
_G_SEB_SW = group_path("seb_forcing", "sw")
_G_SEB_LW = group_path("seb_forcing", "lw")

_PROF = tuple(var_name("udales", "init", k) for k in ("zt", "thl", "qt", "u", "v", "tke"))
_V_UDALES_ZT = var_name("udales", "init", "zt")
_V_IBM_BOUNDARY = var_name("udales", "ibm_u", "boundary")
_V_IBM_SECTIONS = var_name("udales", "ibm_u", "sections")
_V_LSCALE = tuple(var_name("udales_forcing", "largescale", k) for k in _LSCALE)
_V_VEG_IJK = tuple(var_name("veg", "root", k) for k in ("i", "j", "k"))
_V_VEG_PARAMS = tuple((k, var_name("veg", "root", k)) for k in _VEG_PARAMS)

_V_FACETS = var_name("geometry", "facets", "facets")
_V_FACNORM = var_name("geometry", "facets", "facnorm")
_V_FACA = var_name("geometry", "facets", "faca")
_V_SVF = var_name("geometry", "facets", "svf")
_V_VF_ROW = var_name("geometry", "viewfactors", "vf_row")
_V_VF_COL = var_name("geometry", "viewfactors", "vf_col")
_V_VF = var_name("geometry", "viewfactors", "vf")

_MAT_IDS = (
    "material_id", "material_name", "faclGR", "facz0", "facz0h", "facalb", "facem",
    "nlayers", "matlyr_offset", "matnode_offset", "facd", "faccp", "faclam", "fackappa",
)
_V_MAT = {k: var_name("seb", "materials", k) for k in _MAT_IDS}
_V_MAT_NLAYERS = _V_MAT["nlayers"]
_V_MAT_NAME = _V_MAT["material_name"]
_V_FACNODE_OFFSET = var_name("seb", "init", "facnode_offset")
_V_FACT = var_name("seb", "init", "facT")

_V_SEB_TIME_SW = var_name("seb_forcing", "sw", "time_sw")
_V_SEB_NETSW = var_name("seb_forcing", "sw", "netsw")
_V_SEB_TIME_LW = var_name("seb_forcing", "lw", "time_lw")
_V_SEB_SKYLW = var_name("seb_forcing", "lw", "skyLW")

_D_NVEGPTS = _var_dim("veg", "root", "i")
_D_TIME_SURF = _var_dim("udales_forcing", "surf", "time_surf")
_D_TIME_NUDGE = _var_dim("udales_forcing", "nudge", "time_nudge")
_D_NFCTS = _var_dim("geometry", "facets", "facets")
_D_NNZ = _var_dim("geometry", "viewfactors", "vf_row")
_D_TIME_SW = _var_dim("seb_forcing", "sw", "time_sw")
_D_TIME_LW = _var_dim("seb_forcing", "lw", "time_lw")

_IBM_COUNTS = {
    _var_dim("udales", "ibm_u", "solid"): (var_name("udales", "ibm_u", "solid"), "solid_{}.txt"),
    _var_dim("udales", "ibm_u", "boundary"): (_V_IBM_BOUNDARY, "fluid_boundary_{}.txt"),
    _var_dim("udales", "ibm_u", "sections"): (_V_IBM_SECTIONS, "facet_sections_{}.txt"),
}
COUNT_KEYS = tuple(f"{k}_{x}" for k in _IBM_COUNTS for x in "uvwc") + (
    "ntrees", "ntimedepsurf", "ntimedepnudge",
    "nfcts", "nnz", "nfaclyrs", "ntimedepsw", "ntimedeplw",
)
# text sources per kind, for the stale-NetCDF check ({} = expnr, * = glob)
_TEXT = {
    "udales": ("prof.inp.{}", "scalar.inp.{}", "solid_?.txt", "fluid_boundary_?.txt",
               "facet_sections_?.txt"),
    "udales_forcing": ("lscale.inp.{}", "timedepsurf.inp.{}", "timedepnudge.inp.{}"),
    "veg": ("veg.inp.{}", "veg_params.inp.{}"),
    "veg_forcing": ("sveg.inp.{}",),
    "geometry": ("facets.inp.{}", "facetarea.inp.{}", "svf.inp.{}",
                 "vfsparse.inp.{}", "vf.nc.inp.{}"),
    "seb": ("factypes.inp.{}", "Tfacinit.inp.{}", "Tfacinit_layers.inp.{}"),
    "seb_forcing": ("netsw.inp.{}", "timedepsw.inp.{}", "timedeplw.inp.{}"),
}


def _nc_group(ds, path):
    """Return netCDF4 group at ``path`` (``"/"`` -> root), or ``None`` if absent."""
    grp = ds
    if path != "/":
        for part in path.strip("/").split("/"):
            if part not in grp.groups:
                return None
            grp = grp.groups[part]
    return grp


class CaseInputs:
    def __init__(self, path, expnr, warn=None):
        self.path, self.expnr, self._warn = Path(path), expnr, warn
        self._cache = {}
        self._warned = set()

    def invalidate(self, kind=None):
        """Clear cached file contents (one ``kind`` or all) so updated files are re-read."""
        if kind is None:
            self._cache.clear()
            self._warned.clear()
        else:
            self._cache.pop(kind, None)
            self._warned.discard(kind)

    def _warn_if_stale(self, kind, p):
        if self._warn is None or kind in self._warned:
            return
        self._warned.add(kind)
        newer = [t.name for pat in _TEXT[kind]
                 for t in self.path.glob(pat.format(self.expnr))
                 if t.stat().st_mtime > p.stat().st_mtime]
        if newer:
            self._warn(f"{p.name} is older than {', '.join(sorted(newer))}; the NetCDF "
                       f"file is used. Re-convert it, or remove it to use the text.")

    def _open_checked(self, kind):
        """Open ``file_name(kind, expnr)`` if present, checking kind/format, else return None."""
        p = self.path / file_name(kind, self.expnr)
        if not p.is_file():
            return None
        try:
            ds = netCDF4.Dataset(p, "r")
        except OSError as e:
            raise ValueError(f"{p}: not a uDALES input file ({e})") from e
        try:
            got_kind = ds.getncattr("udales_input_kind") if "udales_input_kind" in ds.ncattrs() else None
            got_fmt = ds.getncattr("udales_input_format") if "udales_input_format" in ds.ncattrs() else None
            if got_kind != kind:
                raise ValueError(f"{p}: holds udales_input_kind {got_kind!r}, expected {kind!r}")
            if got_fmt != FORMAT_VERSION:
                raise ValueError(f"{p}: unsupported udales_input_format {got_fmt!r}")
        except BaseException:
            ds.close()
            raise
        self._warn_if_stale(kind, p)
        return ds

    def groups(self, kind):
        """``{group path: {variable: array}}`` of the ``kind`` file, or ``None`` if absent."""
        if kind not in self._cache:
            p = self.path / file_name(kind, self.expnr)
            if not p.is_file():
                return None
            try:
                self._cache[kind] = read_input_file(p)[1]
            except ValueError as exc:
                self._cache[kind] = exc       # an unreadable file is read (and fails) only once
            if not isinstance(self._cache[kind], Exception):
                self._warn_if_stale(kind, p)
        if isinstance(self._cache[kind], Exception):
            raise self._cache[kind]
        return self._cache[kind]

    def _group(self, kind, name):
        data = self.groups(kind)
        return None if data is None else data.get(name)

    def prof(self):
        """``(ktot, 6)`` array: zt, thl, qt, u, v, tke (the columns of prof.inp)."""
        g = self._group("udales", _G_UDALES_INIT)
        return None if g is None else np.column_stack([g[k] for k in _PROF])

    def lscale(self, zt=None):
        """``(ktot, 10)`` array: zt then the nine large-scale columns.

        An absent /largescale group (or variable) is zero.  ``zt`` is udales /init/zt, or the
        given text-profile heights when udales.nc.inp is absent; ``None`` if neither exists.
        """
        if self.groups("udales_forcing") is None:
            return None
        init = self._group("udales", _G_UDALES_INIT)
        zt = init[_V_UDALES_ZT] if init is not None else zt
        if zt is None:
            return None
        g = self._group("udales_forcing", _G_LARGESCALE) or {}
        cols = [g[k][0] if k in g else np.zeros_like(zt) for k in _V_LSCALE]
        return np.column_stack([zt, *cols])

    def sections(self, x):
        """``(sections (n,4) float, boundary (m,3) int32 1-based)`` copies, or ``None``."""
        g = self.ibm(x)
        if g is None or _V_IBM_SECTIONS not in g or _V_IBM_BOUNDARY not in g:
            return None
        return g[_V_IBM_SECTIONS].copy(), g[_V_IBM_BOUNDARY].copy()

    def ibm(self, x):
        """``{'solid', 'boundary', 'sections'}`` (1-based int32 / float64; missing ones absent)."""
        return self._group("udales", _G_UDALES_IBM[x])

    def veg(self):
        """``(points (n,3) int32 1-based, params dict)`` of veg.nc.inp, or ``None``."""
        g = self._group("veg", _G_VEG)
        if g is None:
            return None
        return (np.column_stack([g[k] for k in _V_VEG_IJK]),
                {k: g[vname] for k, vname in _V_VEG_PARAMS})

    def facets(self):
        """Per-facet geometry dict from ``geometry.nc.inp`` ``/facets``, or ``None``."""
        g = self._group("geometry", _G_GEOM_FACETS)
        if g is None:
            return None
        out = {"facets": g[_V_FACETS], "facnorm": g[_V_FACNORM]}
        if _V_FACA in g:
            out["faca"] = g[_V_FACA]
        if _V_SVF in g:
            out["svf"] = g[_V_SVF]
        return out

    def viewfactors(self):
        """Sparse COO view-factor dict from ``geometry.nc.inp`` ``/viewfactors``, or ``None``."""
        g = self._group("geometry", _G_GEOM_VF)
        if g is None:
            return None
        return {"vf_row": g[_V_VF_ROW], "vf_col": g[_V_VF_COL], "vf": g[_V_VF]}

    def materials(self):
        """Material definitions dict from ``seb.nc.inp`` ``/materials``, or ``None``."""
        g = self._group("seb", _G_SEB_MAT)
        if g is None:
            return None
        out = {k: g[vname] for k, vname in _V_MAT.items() if k != "material_name"}
        out["material_name"] = unpack_names(g[_V_MAT_NAME])
        return out

    def facet_init(self):
        """Initial facet temperature CSR dict from ``seb.nc.inp`` ``/init``, or ``None``."""
        g = self._group("seb", _G_SEB_INIT)
        if g is None:
            return None
        return {"facnode_offset": g[_V_FACNODE_OFFSET], "facT": g[_V_FACT]}

    def timedepsw(self, facet_indices=None, time_index=None):
        """Net shortwave series from ``seb_forcing.nc.inp`` ``/sw`` via direct NetCDF slicing.

        Returns ``{"time": ..., "netsw": ...}`` matching ``UDBase.load_timedepsw`` shapes:
        ``netsw`` has shape ``(nfcts_sel, nt)`` when ``time_index is None`` or ``(nfcts_sel,)``
        when a single ``time_index`` is selected.  Returns ``None`` if file or ``/sw`` absent.
        """
        ds = self._open_checked("seb_forcing")
        if ds is None:
            return None
        with ds:
            grp = _nc_group(ds, _G_SEB_SW)
            if grp is None or _V_SEB_TIME_SW not in grp.variables or _V_SEB_NETSW not in grp.variables:
                return None
            tvar = grp.variables[_V_SEB_TIME_SW]
            tvar.set_auto_maskandscale(False)
            times = np.array(tvar[...], dtype=np.float64)
            svar = grp.variables[_V_SEB_NETSW]
            svar.set_auto_maskandscale(False)

            if time_index is not None:
                time_index = operator.index(time_index)
                if not 0 <= time_index < len(times):
                    raise IndexError(f"timedepsw time index {time_index} outside 0..{len(times) - 1}")

            selected = None
            if facet_indices is not None:
                selected = np.atleast_1d(np.asarray(facet_indices))
                if not np.issubdtype(selected.dtype, np.integer):
                    raise TypeError("facet_indices must contain integers")
                if np.any(selected < 0) or len(np.unique(selected)) != len(selected):
                    raise ValueError("facet_indices must be unique, nonnegative zero-based indices")
                if np.any(selected >= svar.shape[1]):
                    raise IndexError("facet_indices exceed nfcts")

            if selected is None:
                if time_index is not None:
                    vals = (np.asarray(svar[time_index, :], dtype=np.float64).reshape(svar.shape[1])
                            if svar.size > 0 else np.empty(svar.shape[1], dtype=np.float64))
                else:
                    vals = (np.ascontiguousarray(
                                np.asarray(svar[:, :], dtype=np.float64)
                                .reshape(len(times), svar.shape[1]).T)
                            if svar.size > 0 else np.empty((svar.shape[1], len(times)), dtype=np.float64))
            elif len(selected) == 0:
                vals = np.empty((0,) if time_index is not None else (0, len(times)), dtype=np.float64)
            else:
                order = np.argsort(selected)
                sorted_idx = selected[order]
                inv = np.empty_like(order)
                inv[order] = np.arange(len(order))
                if time_index is not None:
                    row = np.asarray(svar[time_index, sorted_idx], dtype=np.float64).reshape(len(sorted_idx))
                    vals = np.ascontiguousarray(row[inv], dtype=np.float64)
                else:
                    sub = np.asarray(svar[:, sorted_idx], dtype=np.float64).reshape(len(times), len(sorted_idx))
                    vals = np.ascontiguousarray(sub[:, inv].T, dtype=np.float64)

            return {"time": times if time_index is None else times[time_index], "netsw": vals}

    def netsw(self):
        """First-step net shortwave ``f8(nfcts)`` from ``seb_forcing.nc.inp`` ``/sw``, or ``None``."""
        ds = self._open_checked("seb_forcing")
        if ds is None:
            return None
        with ds:
            grp = _nc_group(ds, _G_SEB_SW)
            if grp is None or _V_SEB_NETSW not in grp.variables:
                return None
            svar = grp.variables[_V_SEB_NETSW]
            if svar.shape[0] == 0:
                return None
            svar.set_auto_maskandscale(False)
            return np.array(svar[0, :], dtype=np.float64)

    def timedeplw(self):
        """Sky longwave series from ``seb_forcing.nc.inp`` ``/lw`` without loading ``/sw``, or ``None``."""
        ds = self._open_checked("seb_forcing")
        if ds is None:
            return None
        with ds:
            grp = _nc_group(ds, _G_SEB_LW)
            if grp is None or _V_SEB_TIME_LW not in grp.variables or _V_SEB_SKYLW not in grp.variables:
                return None
            tvar = grp.variables[_V_SEB_TIME_LW]
            lvar = grp.variables[_V_SEB_SKYLW]
            tvar.set_auto_maskandscale(False)
            lvar.set_auto_maskandscale(False)
            return {
                "time": np.array(tvar[...], dtype=np.float64),
                "skyLW": np.array(lvar[...], dtype=np.float64),
            }

    def _dim(self, kind, group, dim):
        """Length of ``dim`` of ``group`` in the ``kind`` file, or ``None`` (file/group/dim absent).

        Reads the dimension only, not the arrays; raises OSError on an unreadable file.
        """
        p = self.path / file_name(kind, self.expnr)
        return input_dim(p, group, dim) if p.is_file() else None

    def count(self, key, ktot=None):
        """One deprecated namelist count from the NetCDF dims or the text rows, else ``None``.

        The NetCDF count is the length of the file's dimension (no array is read).  May raise
        OSError/ValueError/EOFError on an unreadable source; the caller guards.
        """
        kind, _, x = key.partition("_")
        if x in tuple("uvwc") and kind in _IBM_COUNTS:
            text = _IBM_COUNTS[kind][1]
            n = self._dim("udales", _G_UDALES_IBM[x], kind)
            if n is not None:
                return n
            p = self.path / text.format(x)
            return legacy._nonblank_rows(p, 1) if p.is_file() else None
        if key == "ntrees":
            n = self._dim("veg", _G_VEG, _D_NVEGPTS)
            if n is not None:
                return n
            p = self.path / f"veg.inp.{self.expnr}"
            return len(legacy.read_veg(p)) if p.is_file() else None
        if key == "nfcts":
            n = self._dim("geometry", "/", _D_NFCTS)
            if n is not None:
                return n
            p = self.path / f"facets.inp.{self.expnr}"
            return legacy._nonblank_rows(p, 1) if p.is_file() else None
        if key == "nnz":
            n = self._dim("geometry", _G_GEOM_VF, _D_NNZ)
            if n is not None:
                return n
            p = self.path / f"vfsparse.inp.{self.expnr}"
            return legacy._nonblank_rows(p, 0) if p.is_file() else None
        if key == "nfaclyrs":
            p = self.path / file_name("seb", self.expnr)
            if p.is_file():
                with netCDF4.Dataset(p, "r") as ds:
                    grp = _nc_group(ds, _G_SEB_MAT)
                    if grp is not None and _V_MAT_NLAYERS in grp.variables:
                        var = grp.variables[_V_MAT_NLAYERS]
                        var.set_auto_maskandscale(False)
                        if var.size > 0:
                            return int(var[0])
            return None
        if key == "ntimedepsw":
            n = self._dim("seb_forcing", _G_SEB_SW, _D_TIME_SW)
            if n is not None:
                return n
            p = self.path / f"timedepsw.inp.{self.expnr}"
            if not p.is_file():
                return None
            with open(p, "r", encoding="ascii") as f:
                f.readline()
                line = f.readline()
            toks = line.split()
            return len(toks) if toks else None
        if key == "ntimedeplw":
            n = self._dim("seb_forcing", _G_SEB_LW, _D_TIME_LW)
            if n is not None:
                return n
            p = self.path / f"timedeplw.inp.{self.expnr}"
            return legacy._nonblank_rows(p, 2) if p.is_file() else None
        group, dim, text, skip = {
            "ntimedepsurf": (_G_SURF, _D_TIME_SURF, "timedepsurf.inp", 2),
            "ntimedepnudge": (_G_NUDGE, _D_TIME_NUDGE, "timedepnudge.inp", 1),
        }[key]
        n = self._dim("udales_forcing", group, dim)
        if n is not None:
            return n
        p = self.path / f"{text}.{self.expnr}"
        if not p.is_file():
            return None
        if key == "ntimedepsurf":
            return legacy._nonblank_rows(p, skip)
        if not ktot:
            return None
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return len(legacy.read_timedepnudge(p, None, ktot)["time"])


def netcdf_prof(case_dir, expnr):
    """prof.inp as an ``(ktot, 6)`` array from ``udales.nc.inp``, or ``None`` when absent."""
    return CaseInputs(case_dir, expnr).prof()
