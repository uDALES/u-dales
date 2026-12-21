"""Strict reader for the legacy machine-written text inputs of the solver.

It reproduces what Fortran list-directed ``read(unit,*)`` statements obtain
from such files, and rejects anything outside that well-defined subset
(commas, ``/``, repeat counts ``r*c``, unparsable tokens) instead of guessing.
"""
from __future__ import annotations

import io
import math
import re

import numpy as np

_REAL = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?\Z")
_INT = re.compile(r"[+-]?\d+\Z")
_FORBIDDEN = frozenset("/*,")
_FORBIDDEN_BYTES = (b"/", b"*", b",")
_INT32_MAX = 2**31 - 1
_CHUNK = 500_000  # records per numpy fast-path chunk; bounds temporaries


def parse_real(tok: str) -> float:
    """Parse a Fortran real token (``D`` exponents allowed); correctly rounded."""
    if not _REAL.match(tok):
        raise ValueError(f"not a real number: {tok!r}")
    val = float(tok.replace("d", "e").replace("D", "e"))
    if not math.isfinite(val):
        raise ValueError(f"real out of range: {tok!r}")
    return val


def parse_int(tok: str) -> int:
    """Parse an integer token; Fortran rejects e.g. ``1.0`` for an integer item."""
    if not _INT.match(tok):
        raise ValueError(f"not an integer: {tok!r}")
    val = int(tok)
    if not -_INT32_MAX - 1 <= val <= _INT32_MAX:
        raise ValueError(f"integer out of 32-bit range: {tok!r}")
    return val


def _check_kinds(kinds: str) -> None:
    if not kinds or set(kinds) - {"i", "r"}:
        raise ValueError(f"kinds must be a non-empty string of 'i'/'r', got {kinds!r}")


class LegacyText:
    """Whole-file reader with a record cursor (``lineno`` is the next line, 1-based).

    The file is kept as one bytes object plus line offsets (not a list of str),
    so city-scale files with tens of millions of rows stay within a few GB.
    """

    def __init__(self, path):
        self.path = str(path)
        with open(self.path, "rb") as f:
            self._data = f.read()
        data = self._data
        nl = [
            np.flatnonzero(np.frombuffer(data, np.uint8, count=min(1 << 26, len(data) - o), offset=o) == 10) + o
            for o in range(0, len(data), 1 << 26)
        ]
        ends = np.concatenate(nl) if nl else np.empty(0, np.int64)
        if data and not data.endswith(b"\n"):
            ends = np.append(ends, len(data))
        self._ends = ends
        self._starts = np.concatenate(([0], ends[:-1] + 1)) if len(ends) else ends
        self._nlines = len(ends)
        self._pos = 0

    @property
    def lineno(self) -> int:
        return self._pos + 1

    def remaining_lines(self) -> int:
        """Lines after the cursor, not counting trailing blank lines."""
        end = self._nlines
        while end > self._pos and not self._line(end - 1).strip():
            end -= 1
        return end - self._pos

    def peek_token_count(self) -> int:
        """Number of whitespace-separated tokens in the next line (cursor unchanged)."""
        if self._pos >= self._nlines:
            raise self._err(EOFError, "end of file")
        return len(self._line(self._pos).split())

    def _line(self, i: int) -> str:
        return self._data[self._starts[i] : self._ends[i]].decode("ascii", "replace")

    def _err(self, cls, msg, line=None):
        return cls(f"{self.path}:{self.lineno if line is None else line}: {msg}")

    def skip_lines(self, n: int) -> None:
        if n < 0 or self._pos + n > self._nlines:
            raise self._err(EOFError, f"cannot skip {n} lines, file ends")
        self._pos += n

    def _items(self, toks, kinds, line):
        out = []
        for kind, tok in zip(kinds, toks):
            try:
                if _FORBIDDEN & set(tok):
                    raise ValueError(f"unsupported list-directed syntax in {tok!r}")
                out.append(parse_int(tok) if kind == "i" else parse_real(tok))
            except ValueError as exc:
                raise self._err(ValueError, str(exc), line) from None
        return out

    def read(self, kinds: str) -> list:
        """One READ statement: fill ``kinds`` from tokens, spilling over records."""
        _check_kinds(kinds)
        out = []
        pos = self._pos
        while len(out) < len(kinds):
            if pos >= self._nlines:
                self._pos = pos
                raise self._err(
                    EOFError,
                    f"end of file after {len(out)} of {len(kinds)} items",
                    self._nlines,
                )
            toks = self._line(pos).split()
            pos += 1
            toks = toks[: len(kinds) - len(out)]  # rest of the record is discarded
            out += self._items(toks, kinds[len(out):], pos)
        self._pos = pos
        return out

    def _read_chunk_fast(self, m: int, kinds: str):
        """Numpy parse of the next m single-line records, or None to decline."""
        a, b = self._pos, self._pos + m
        if b > self._nlines:
            return None
        chunk = self._data[self._starts[a] : self._ends[b - 1]]
        if any(c in chunk for c in _FORBIDDEN_BYTES):
            return None
        if not chunk.strip():  # all blank: loadtxt would warn "no data"; the slow path reports EOF
            return None
        try:
            text = chunk.decode("ascii")
            dtype = np.dtype(
                [(f"f{j}", "U24" if k == "i" else np.float64) for j, k in enumerate(kinds)]
            )
            rec = np.loadtxt(
                io.StringIO(text), dtype=dtype, usecols=range(len(kinds)),
                comments=None, ndmin=1,
            )
        except (ValueError, OverflowError):
            return None
        if rec.shape[0] != m:  # blank lines were skipped
            return None
        cols = []
        for j, k in enumerate(kinds):
            col = rec[f"f{j}"]
            if k == "r":
                if not np.isfinite(col).all():
                    return None
                cols.append(col)
                continue
            # numpy would accept "1.0" for an integer column; Fortran does not,
            # so integer columns are parsed from text and checked explicitly.
            digits = np.char.lstrip(col, "+-")
            n_len = np.char.str_len(digits)
            if (np.char.str_len(col) - n_len > 1).any() or (n_len == 0).any():
                return None
            if not np.char.isdigit(digits).all() or (n_len > 9).any():
                return None  # the slow path decides acceptance and errors
            cols.append(col.astype(np.int64).astype(np.int32))
        return cols

    def read_n(self, n: int, kinds: str) -> list[np.ndarray]:
        """n READ statements; one array per item (int32 for 'i', float64 for 'r')."""
        _check_kinds(kinds)
        if n < 0:
            raise ValueError(f"n must be >= 0, got {n}")
        if n > self._nlines - self._pos:
            raise self._err(
                EOFError, f"{n} records requested but only {self._nlines - self._pos} lines remain",
                self._nlines,
            )
        out = [np.empty(n, np.int32 if k == "i" else np.float64) for k in kinds]
        done = 0
        while done < n:
            m = min(_CHUNK, n - done)
            cols = self._read_chunk_fast(m, kinds)
            if cols is not None:
                self._pos += m
                for o, c in zip(out, cols):
                    o[done : done + m] = c
            else:  # odd layout: per-record reads (cursor advances as the reads decide)
                for i in range(done, done + m):
                    for o, v in zip(out, self.read(kinds)):
                        o[i] = v
            done += m
        return out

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
        chmess1``: the first token is taken whole (its first character kept).
        Records not starting with '#' are skipped, as are '#' records whose items
        do not parse (comment text). Restriction: the items must be on the same
        record as the '#' token (Fortran would continue onto the next record);
        a '#' record with too few tokens, e.g. a lone '#', raises ``ValueError``
        instead of being skipped silently.

        Two remaining divergences from Fortran: a single-token record that does
        not start with '#' is skipped alone (Fortran would continue onto the next
        record to fill the second item), and a '#' record whose items do not
        parse, e.g. ``# 5,``, is skipped (Fortran's iostat read fails and moves on
        too, but ``5,`` would be accepted by the list-directed parser).
        """
        _check_kinds(kinds_after)
        while self._pos < self._nlines:
            toks = self._line(self._pos).split()
            self._pos += 1
            if not toks or not toks[0].startswith("#"):
                continue
            if len(toks) - 1 < len(kinds_after):
                raise self._err(
                    ValueError,
                    f"marker record needs {len(kinds_after)} item(s) after '#' on the same line",
                    self._pos,
                )
            try:
                return self._items(toks[1:], kinds_after, self._pos)
            except ValueError:
                continue  # e.g. "# header text": Fortran's iostat read fails and it moves on
        raise self._err(EOFError, "no marker record found")
