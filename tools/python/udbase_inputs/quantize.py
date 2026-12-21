"""Round values exactly as the legacy text writers did.

udprep used to write its inputs as text with printf-style formats (``-20.15f`` ...); the solver
read the rounded decimals back.  The NetCDF files must hold the same doubles, so the stages
pass their values through :func:`quantize` with the format the text writer used.
"""
from __future__ import annotations

import re

import numpy as np

_FMT = re.compile(r"%-?(\d*)(?:\.(\d+))?f")


def _width(fmt):
    m = _FMT.fullmatch(fmt)
    if m is None:
        raise ValueError(f"quantize supports '%[-][width][.prec]f' formats, got {fmt!r}")
    return int(m.group(1)) if m.group(1) else 0


def quantize(values, fmt, fixed_width=True):
    """``float(fmt % v)`` for each element of ``values``, as float64 of the same shape.

    Raises ``ValueError`` for a non-finite value, and (``fixed_width=True``) for a value whose
    text overflows the field width of ``fmt``: a fixed-width Fortran column would run into the
    next one.  Writers of whitespace-separated text, where the width is only a minimum and an
    overflowing value was written in full, pass ``fixed_width=False``.
    """
    width = _width(fmt)
    a = np.asarray(values, dtype=np.float64)
    out = np.empty(a.shape, np.float64)
    flat_in, flat_out = a.reshape(-1), out.reshape(-1)
    for n, v in enumerate(flat_in):
        v = float(v)
        if not np.isfinite(v):
            raise ValueError(f"cannot write non-finite value {v!r} with format {fmt!r}")
        text = fmt % v
        if fixed_width and len(text) > width:
            raise ValueError(f"value {v!r} overflows the field width {width} of format "
                             f"{fmt!r} ({text!r})")
        flat_out[n] = float(text)
    return out
