"""What :class:`udbase.UDBase` reads from a case's NetCDF input files.

Each method returns the data from the NetCDF file holding it, or ``None`` when
that file (or group) is absent so the caller falls back to the legacy text.
Files are read once per instance.
"""
import warnings
from pathlib import Path

import numpy as np

from . import legacy
from .legacy import _LSCALE, _VEG_PARAMS
from .ncio import input_dim, read_input_file
from .schema import file_name

_PROF = ("zt", "thl", "qt", "u", "v", "tke")
_IBM_COUNTS = {"nsolpts": ("solid", "solid_{}.txt"), "nbndpts": ("boundary", "fluid_boundary_{}.txt"),
               "nfctsecs": ("sections", "facet_sections_{}.txt")}
COUNT_KEYS = tuple(f"{k}_{x}" for k in _IBM_COUNTS for x in "uvwc") + (
    "ntrees", "ntimedepsurf", "ntimedepnudge")
# text sources per kind, for the stale-NetCDF check ({} = expnr, * = glob)
_TEXT = {"udales": ("prof.inp.{}", "scalar.inp.{}", "solid_?.txt", "fluid_boundary_?.txt",
                    "facet_sections_?.txt"),
         "udales_forcing": ("lscale.inp.{}", "timedepsurf.inp.{}", "timedepnudge.inp.{}"),
         "veg": ("veg.inp.{}", "veg_params.inp.{}"), "veg_forcing": ("sveg.inp.{}",)}


class CaseInputs:
    def __init__(self, path, expnr, warn=None):
        self.path, self.expnr, self._warn = Path(path), expnr, warn
        self._cache = {}

    def groups(self, kind):
        """``{group path: {variable: array}}`` of the ``kind`` file, or ``None`` if absent."""
        if kind not in self._cache:
            p = self.path / file_name(kind, self.expnr)
            try:
                self._cache[kind] = read_input_file(p)[1] if p.is_file() else None
            except ValueError as exc:
                self._cache[kind] = exc       # an unreadable file is read (and fails) only once
            if (self._cache[kind] is not None and not isinstance(self._cache[kind], Exception)
                    and self._warn is not None):
                newer = [t.name for pat in _TEXT[kind]
                         for t in self.path.glob(pat.format(self.expnr))
                         if t.stat().st_mtime > p.stat().st_mtime]
                if newer:
                    self._warn(f"{p.name} is older than {', '.join(sorted(newer))}; the NetCDF "
                               f"file is used. Re-convert it, or remove it to use the text.")
        if isinstance(self._cache[kind], Exception):
            raise self._cache[kind]
        return self._cache[kind]

    def _group(self, kind, name):
        data = self.groups(kind)
        return None if data is None else data.get(name)

    def prof(self):
        """``(ktot, 6)`` array: zt, thl, qt, u, v, tke (the columns of prof.inp)."""
        g = self._group("udales", "/init")
        return None if g is None else np.column_stack([g[k] for k in _PROF])

    def lscale(self, zt=None):
        """``(ktot, 10)`` array: zt then the nine large-scale columns.

        An absent /largescale group (or variable) is zero.  ``zt`` is udales /init/zt, or the
        given text-profile heights when udales.nc.inp is absent; ``None`` if neither exists.
        """
        if self.groups("udales_forcing") is None:
            return None
        init = self._group("udales", "/init")
        zt = init["zt"] if init is not None else zt
        if zt is None:
            return None
        g = self._group("udales_forcing", "/largescale") or {}
        cols = [g[k][0] if k in g else np.zeros_like(zt) for k in _LSCALE]
        return np.column_stack([zt, *cols])

    def sections(self, x):
        """``(sections (n,4) float, boundary (m,3) int32 1-based)`` copies, or ``None``."""
        g = self.ibm(x)
        if g is None or "sections" not in g or "boundary" not in g:
            return None
        return g["sections"].copy(), g["boundary"].copy()

    def ibm(self, x):
        """``{'solid', 'boundary', 'sections'}`` (1-based int32 / float64; missing ones absent)."""
        return self._group("udales", f"/ibm/{x}")

    def veg(self):
        """``(points (n,3) int32 1-based, params dict)`` of veg.nc.inp, or ``None``."""
        g = self._group("veg", "/")
        if g is None:
            return None
        return np.column_stack([g["i"], g["j"], g["k"]]), {k: g[k] for k in _VEG_PARAMS}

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
            n = self._dim("udales", f"/ibm/{x}", kind)
            if n is not None:
                return n
            p = self.path / text.format(x)
            return legacy._nonblank_rows(p, 1) if p.is_file() else None
        if key == "ntrees":
            n = self._dim("veg", "/", "nvegpts")
            if n is not None:
                return n
            p = self.path / f"veg.inp.{self.expnr}"
            return len(legacy.read_veg(p)) if p.is_file() else None
        group, dim, text, skip = {"ntimedepsurf": ("/surf", "time_surf", "timedepsurf.inp", 2),
                                  "ntimedepnudge": ("/nudge", "time_nudge", "timedepnudge.inp", 1)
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
