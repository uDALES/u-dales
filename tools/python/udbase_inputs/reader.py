"""What :class:`udbase.UDBase` reads from a case's NetCDF input files.

Each method returns the data from the NetCDF file holding it, or ``None`` when
that file (or group) is absent so the caller falls back to the legacy text.
Files are read once per instance.
"""
import warnings
from pathlib import Path

import numpy as np

from . import legacy
from .ncio import read_input_file
from .schema import file_name

_LSCALE = ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar")
_PROF = ("zt", "thl", "qt", "u", "v", "tke")
_VEG_PARAMS = ("id", "lad", "cd", "ud", "dec", "lsize", "r_s")


class CaseInputs:
    def __init__(self, path, expnr):
        self.path, self.expnr = Path(path), expnr
        self._cache = {}

    def groups(self, kind):
        """``{group path: {variable: array}}`` of the ``kind`` file, or ``None`` if absent."""
        if kind not in self._cache:
            p = self.path / file_name(kind, self.expnr)
            self._cache[kind] = read_input_file(p)[1] if p.is_file() else None
        return self._cache[kind]

    def _group(self, kind, name):
        data = self.groups(kind)
        return None if data is None else data.get(name)

    def prof(self):
        """``(ktot, 6)`` array: zt, thl, qt, u, v, tke (the columns of prof.inp)."""
        g = self._group("udales", "/init")
        return None if g is None else np.column_stack([g[k] for k in _PROF])

    def lscale(self):
        """``(ktot, 10)`` array: zt then the nine large-scale columns (absent ones zero)."""
        g, init = self._group("udales_forcing", "/largescale"), self._group("udales", "/init")
        if g is None or init is None:
            return None
        zt = init["zt"]
        cols = [g[k][0] if k in g else np.zeros_like(zt) for k in _LSCALE]
        return np.column_stack([zt, *cols])

    def ibm(self, x):
        """``{'solid', 'boundary', 'sections'}`` (1-based int32 / float64; missing ones absent)."""
        return self._group("udales", f"/ibm/{x}")

    def veg(self):
        """``(points (n,3) int32 1-based, params dict)`` of veg.nc.inp, or ``None``."""
        g = self._group("veg", "/")
        if g is None:
            return None
        return np.column_stack([g["i"], g["j"], g["k"]]), {k: g[k] for k in _VEG_PARAMS}

    def counts(self, ktot=None):
        """The deprecated namelist counts, from the NetCDF dims or the text row counts."""
        out = {}
        for x in "uvwc":
            g = self.ibm(x)
            if g is not None:
                for key, var in (("nsolpts", "solid"), ("nbndpts", "boundary"),
                                 ("nfctsecs", "sections")):
                    if var in g:
                        out[f"{key}_{x}"] = len(g[var])
                continue
            for key, name, var in (("nsolpts", "solid_{}.txt", "solid"),
                                   ("nbndpts", "fluid_boundary_{}.txt", "boundary"),
                                   ("nfctsecs", "facet_sections_{}.txt", "sections")):
                p = self.path / name.format(x)
                if p.is_file():
                    out[f"{key}_{x}"] = legacy._nonblank_rows(p, 1)
        veg = self.veg()
        p = self.path / f"veg.inp.{self.expnr}"
        if veg is not None:
            out["ntrees"] = len(veg[0])
        elif p.is_file():
            out["ntrees"] = len(legacy.read_veg(p))
        forcing = self.groups("udales_forcing") or {}
        p = self.path / f"timedepsurf.inp.{self.expnr}"
        if "/surf" in forcing:
            out["ntimedepsurf"] = len(forcing["/surf"]["time_surf"])
        elif p.is_file():
            out["ntimedepsurf"] = legacy._nonblank_rows(p, 2)
        p = self.path / f"timedepnudge.inp.{self.expnr}"
        if "/nudge" in forcing:
            out["ntimedepnudge"] = len(forcing["/nudge"]["time_nudge"])
        elif p.is_file() and ktot:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                out["ntimedepnudge"] = len(legacy.read_timedepnudge(p, None, ktot)["time"])
        return out


def netcdf_prof(case_dir, expnr):
    """prof.inp as an ``(ktot, 6)`` array from ``udales.nc.inp``, or ``None`` when absent."""
    return CaseInputs(case_dir, expnr).prof()
