"""Strict reader for the legacy machine-written text inputs of the solver.

It reproduces what Fortran list-directed ``read(unit,*)`` statements obtain
from such files, and rejects anything outside that well-defined subset
(commas, ``/``, repeat counts ``r*c``, unparsable tokens) instead of guessing.
"""
from __future__ import annotations

import re

import numpy as np

_REAL = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?\Z")
_INT = re.compile(r"[+-]?\d+\Z")
_FORBIDDEN = frozenset("/*,")


def parse_real(tok: str) -> float:
    """Parse a Fortran real token (``D`` exponents allowed); correctly rounded."""
    if not _REAL.match(tok):
        raise ValueError(f"not a real number: {tok!r}")
    return float(tok.replace("d", "e").replace("D", "e"))


def parse_int(tok: str) -> int:
    """Parse an integer token; Fortran rejects e.g. ``1.0`` for an integer item."""
    if not _INT.match(tok):
        raise ValueError(f"not an integer: {tok!r}")
    return int(tok)


def _check_kinds(kinds: str) -> None:
    if not kinds or set(kinds) - {"i", "r"}:
        raise ValueError(f"kinds must be a non-empty string of 'i'/'r', got {kinds!r}")


class LegacyText:
    """Whole-file reader with a record cursor (``lineno`` is the next line, 1-based)."""

    def __init__(self, path):
        self.path = str(path)
        with open(self.path, encoding="ascii", errors="replace") as f:
            self._lines = f.read().splitlines()
        self._pos = 0

    @property
    def lineno(self) -> int:
        return self._pos + 1

    def _err(self, cls, msg, line=None):
        return cls(f"{self.path}:{self.lineno if line is None else line}: {msg}")

    def skip_lines(self, n: int) -> None:
        if self._pos + n > len(self._lines):
            raise self._err(EOFError, f"cannot skip {n} lines, file ends")
        self._pos += n

    def read(self, kinds: str) -> list:
        """One READ statement: fill ``kinds`` from tokens, spilling over records."""
        _check_kinds(kinds)
        out = []
        pos = self._pos
        while len(out) < len(kinds):
            if pos >= len(self._lines):
                self._pos = pos
                raise self._err(
                    EOFError,
                    f"end of file after {len(out)} of {len(kinds)} items",
                    len(self._lines),
                )
            toks = self._lines[pos].split()
            pos += 1
            for tok in toks:
                if len(out) == len(kinds):
                    break  # rest of the record is discarded
                kind = kinds[len(out)]
                try:
                    if _FORBIDDEN & set(tok):
                        raise ValueError(f"unsupported list-directed syntax in {tok!r}")
                    out.append(parse_int(tok) if kind == "i" else parse_real(tok))
                except ValueError as exc:
                    raise self._err(ValueError, str(exc), pos) from None
        self._pos = pos
        return out

    def _read_n_fast(self, n: int, kinds: str):
        """Numpy parse of n single-line records, or None if the layout is odd."""
        block = self._lines[self._pos : self._pos + n]
        if len(block) < n:
            return None
        if _FORBIDDEN & set("".join(block)):
            return None
        dtype = np.dtype(
            [(f"f{j}", "U24" if k == "i" else np.float64) for j, k in enumerate(kinds)]
        )
        try:
            rec = np.loadtxt(
                block, dtype=dtype, usecols=range(len(kinds)), comments=None,
                ndmin=1,
            )
        except (ValueError, OverflowError):
            return None
        if rec.shape[0] != n:  # blank lines were skipped
            return None
        cols = []
        for j, k in enumerate(kinds):
            col = rec[f"f{j}"]
            if k == "r":
                if not np.isfinite(col).all():
                    return None
                cols.append(np.ascontiguousarray(col))
                continue
            # numpy would accept "1.0" for an integer column; Fortran does not,
            # so integer columns are parsed from text and checked explicitly.
            digits = np.char.lstrip(col, "+-")
            if (np.char.str_len(col) - np.char.str_len(digits) > 1).any():
                return None
            if not np.char.isdigit(digits).all() or (np.char.str_len(digits) == 0).any():
                return None
            if (np.char.str_len(digits) > 9).any():
                return None  # let the slow path report overflow properly
            cols.append(col.astype(np.int64).astype(np.int32))
        return cols

    def read_n(self, n: int, kinds: str) -> list[np.ndarray]:
        """n READ statements; one array per item (int32 for 'i', float64 for 'r')."""
        _check_kinds(kinds)
        if n == 0:
            return [np.empty(0, np.int32 if k == "i" else np.float64) for k in kinds]
        cols = self._read_n_fast(n, kinds)
        if cols is not None:
            self._pos += n
            return cols
        rows = [self.read(kinds) for _ in range(n)]
        return [
            np.array([r[j] for r in rows], dtype=np.int32 if k == "i" else np.float64)
            for j, k in enumerate(kinds)
        ]

    def count_until_failure(self, kinds: str) -> int:
        """Number of successful records until a read fails or the file ends.

        The cursor is left after the last successful record.
        """
        count = 0
        while True:
            start = self._pos
            try:
                self.read(kinds)
            except (ValueError, EOFError):
                self._pos = start
                return count
            count += 1

    def find_marker(self, kinds_after: str) -> list:
        """Items after the next ``#`` record (first token starts with '#').

        Mirrors ``read(ifinput,*,iostat=ierr) chmess1, x`` with ``character(1)
        chmess1``: the first token is taken whole (its first character kept),
        and the record matches only when the following items parse.
        """
        _check_kinds(kinds_after)
        while self._pos < len(self._lines):
            start = self._pos
            toks = self._lines[start].split()
            self._pos += 1
            if not toks or not toks[0].startswith("#") or len(toks) <= 1:
                continue
            try:
                items = []
                for kind, tok in zip(kinds_after, toks[1:]):
                    if _FORBIDDEN & set(tok):
                        raise ValueError(tok)
                    items.append(parse_int(tok) if kind == "i" else parse_real(tok))
                if len(items) == len(kinds_after):
                    return items
            except ValueError:
                continue
        raise self._err(EOFError, "no marker record found")
