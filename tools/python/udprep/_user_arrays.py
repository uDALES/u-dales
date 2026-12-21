"""Validation of the arrays users hand to the udprep setters (issue #437).

Every setter converts to float64, checks the shape against the case and that every value is
finite; errors name the offending argument and its expected shape.  Values are stored as given
(there is no legacy text format to match, so nothing is quantised).
"""
from __future__ import annotations

import numpy as np


def _numeric(name: str, value, expected: str) -> np.ndarray:
    """``value`` as an ndarray of a real numeric dtype (ints and floats); no masked entries."""
    if isinstance(value, np.ma.MaskedArray) and np.ma.is_masked(value):
        raise ValueError(f"{name}: masked entries are not allowed; expected {expected}")
    arr = np.asarray(value)
    if arr.dtype.kind not in "iuf":
        raise ValueError(f"{name}: expected real numbers (int or float) as {expected}, got dtype "
                         f"{arr.dtype}")
    return arr


def as_array(name: str, value, shape: tuple) -> np.ndarray:
    """``value`` as a finite float64 array of exactly ``shape`` (a copy), else ``ValueError``."""
    try:
        arr = np.array(_numeric(name, value, f"an array of shape {shape}"), dtype=np.float64)
    except (TypeError, ValueError) as e:
        if str(e).startswith(f"{name}:"):
            raise
        raise ValueError(f"{name}: expected a numeric array of shape {shape}, got {value!r:.60} "
                         f"({e})") from None
    if arr.shape != shape:
        raise ValueError(f"{name}: expected shape {shape}, got {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name}: all values must be finite (no NaN or inf)")
    return arr


def as_time(name: str, value) -> np.ndarray:
    """A 1-D, finite, strictly increasing float64 time axis of at least one element.

    Length 1 is valid and means a constant (the solver applies it as one).
    """
    try:
        arr = np.array(_numeric(name, value, "a 1-D array of shape (ntime,)"), dtype=np.float64)
    except (TypeError, ValueError) as e:
        if str(e).startswith(f"{name}:"):
            raise
        raise ValueError(f"{name}: expected a 1-D numeric array, got {value!r:.60} ({e})") from None
    if arr.ndim != 1:
        raise ValueError(f"{name}: expected a 1-D array of shape (ntime,), got shape {arr.shape}")
    if arr.size < 1:
        raise ValueError(f"{name}: needs at least one time (length 1 means constant)")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name}: all values must be finite (no NaN or inf)")
    if np.any(np.diff(arr) <= 0):
        raise ValueError(f"{name}: must be strictly increasing")
    return arr
