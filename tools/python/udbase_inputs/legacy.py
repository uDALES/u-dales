"""Readers for the legacy text inputs, mirroring the solver's read semantics.

Every reader cites the solver read it mirrors (file:line in ``src/``), so that
the values written to NetCDF are exactly those the Fortran list-directed reads
produced.  Counts come from the namelist where the solver used them; a file
that is shorter than the solver needs raises, naming file and line.
"""
from __future__ import annotations

import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from udconfig import parse_namoptions

from .legacy_text import LegacyText

# Count keys the NetCDF inputs make redundant; still accepted in namoptions.
COUNT_KEYS = (
    "nsolpts_u", "nsolpts_v", "nsolpts_w", "nsolpts_c",
    "nbndpts_u", "nbndpts_v", "nbndpts_w", "nbndpts_c",
    "nfctsecs_u", "nfctsecs_v", "nfctsecs_w", "nfctsecs_c",
    "ntrees", "ntimedepsurf", "ntimedepnudge", "ntimedeplw", "ntimedepsw",
)


@dataclass
class CaseConfig:
    """namoptions values the input tools need, with the solver's defaults for absent keys."""

    expnr: str
    ktot: int
    itot: int
    jtot: int
    xlen: float
    ylen: float
    nsv: int
    libm: bool
    ltempeq: bool
    lmoist: bool
    lwritefac: bool
    iwallmom: int
    ltrees: bool
    itree_mode: int
    nfcts: int | None
    ltimedepsurf: bool
    ltimedepnudge: bool
    ltimedeplw: bool
    ltimedepsw: bool
    counts: dict[str, int] = field(default_factory=dict)  # deprecated count keys present
    stl_file: str = ""
    treesfile: str = ""  # &INPS treesfile: the tree source (STL or trees block file); tools only


def _bool(key, v):
    if isinstance(v, bool):
        return v
    if isinstance(v, str) and v.strip().lower() in (".t.", ".true.", "t"):
        return True
    if isinstance(v, str) and v.strip().lower() in (".f.", ".false.", "f"):
        return False
    raise ValueError(f"namoptions {key}: not a logical: {v!r}")


def _int(key, v):
    if isinstance(v, bool):
        raise ValueError(f"namoptions {key}: not an integer: {v!r}")
    if isinstance(v, int):
        return v
    if isinstance(v, float) and v == int(v):
        return int(v)
    raise ValueError(f"namoptions {key}: not an integer: {v!r}")


def _float(key, v):
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return float(v)
    if isinstance(v, str):
        try:
            return float(v.lower().replace("d", "e"))  # Fortran 1.5d3
        except ValueError:
            pass
    raise ValueError(f"namoptions {key}: not a real: {v!r}")


_QUOTED = re.compile(r"'[^']*'|\"[^\"]*\"")


def _check_one_assignment_per_line(path):
    """The shared namoptions parser reads one ``key = value`` per line; refuse anything else."""
    with open(path, encoding="utf-8") as f:
        for lineno, line in enumerate(f, 1):
            s = line.strip()
            if s.startswith(("&", "!")) or "=" not in line:
                continue
            value = _QUOTED.sub("", line.partition("=")[2].split("!")[0]).strip()
            if "=" in value or value.endswith(","):
                raise ValueError(f"{path}:{lineno}: more than one assignment (or a trailing comma) "
                                 f"on one namoptions line is not supported: {s!r}")


def load_case_config(case_dir, expnr=None) -> CaseConfig:
    """Read ``namoptions.<expnr>``; absent keys take the solver's declared defaults.

    A namoptions with missing groups (e.g. ``&RUN`` only) is valid.  ``expnr``
    defaults to the suffix of the only ``namoptions.*`` file in ``case_dir``.
    """
    case_dir = Path(case_dir)
    if expnr is None:
        found = sorted(case_dir.glob("namoptions.*"))
        if len(found) != 1:
            raise FileNotFoundError(
                f"{case_dir}: expected exactly one namoptions.<expnr>, found {[p.name for p in found]}")
        expnr = found[0].name.split(".", 1)[1]
    expnr = f"{expnr:03d}" if isinstance(expnr, int) else str(expnr)
    path = case_dir / f"namoptions.{expnr}"
    if not path.is_file():
        raise FileNotFoundError(str(path))
    _check_one_assignment_per_line(path)
    # Fortran namelists are case-insensitive.
    nml = {k.lower(): v for k, v in parse_namoptions(path).items()}

    def get(key, default, conv):
        return conv(key, nml[key]) if key in nml else default

    return CaseConfig(
        expnr=expnr,
        itot=get("itot", 96, _int),         # src/modglobal.f90:33
        jtot=get("jtot", 96, _int),         # src/modglobal.f90:34
        ktot=get("ktot", 96, _int),         # src/modglobal.f90:35
        xlen=get("xlen", -1.0, _float),     # src/modglobal.f90:561 (solver cannot run with it)
        ylen=get("ylen", -1.0, _float),     # src/modglobal.f90:562
        nsv=get("nsv", 0, _int),            # src/modglobal.f90:56
        libm=get("libm", True, _bool),      # src/modglobal.f90:192
        ltempeq=get("ltempeq", False, _bool),    # src/modglobal.f90:186
        lmoist=get("lmoist", False, _bool),      # src/modglobal.f90:442
        lwritefac=get("lwritefac", False, _bool),  # src/modglobal.f90:223
        iwallmom=get("iwallmom", 2, _int),       # src/modglobal.f90:346
        ltrees=get("ltrees", False, _bool),      # src/modglobal.f90:206
        itree_mode=get("itree_mode", 1, _int),   # src/modglobal.f90:207 (TREE_MODE_DRAG_ONLY)
        nfcts=get("nfcts", None, _int),          # src/modglobal.f90:66 is -1 = unset
        ltimedepsurf=get("ltimedepsurf", False, _bool),    # src/modtimedep.f90:44
        ltimedepnudge=get("ltimedepnudge", False, _bool),  # src/modtimedep.f90:45
        ltimedeplw=get("ltimedeplw", False, _bool),        # src/modtimedep.f90:46
        ltimedepsw=get("ltimedepsw", False, _bool),        # src/modtimedep.f90:47
        counts={k: _int(k, nml[k]) for k in COUNT_KEYS if k in nml},
        treesfile=str(nml.get("treesfile", "")),  # src/ never reads it; udprep/defaults.json ""
        stl_file=str(nml.get("stl_file", "")),   # src/ never reads it (tools only); udprep/defaults.json ""
    )


def _stack(cols, dtype):
    out = np.empty((len(cols[0]), len(cols)), dtype)
    for j, c in enumerate(cols):
        out[:, j] = c
    return out


# ---------------------------------------------------------------- profiles

def read_prof(path, ktot) -> dict[str, np.ndarray]:
    """prof.inp: 2 header lines, ktot x 6 reals (src/modstartup.f90:562-573).

    Column 1 is also read into ``zf`` by src/modglobal.f90:746-753.
    """
    r = LegacyText(path)
    r.skip_lines(2)
    zt, thl, qt, u, v, tke = r.read_n(ktot, "rrrrrr")
    return {"zt": zt, "thl": thl, "qt": qt, "u": u, "v": v, "tke": tke}


def read_scalar_with_height(path, ktot, nsv):
    """scalar.inp: 2 headers, ktot x (height, nsv reals) (src/modstartup.f90:1001-1008).

    Returns ``(height(ktot), sv(nsv, ktot))``; the solver discards the height.
    """
    r = LegacyText(path)
    r.skip_lines(2)
    cols = r.read_n(ktot, "r" * (nsv + 1))
    return cols[0], np.array(cols[1:], np.float64).reshape(nsv, ktot)


def read_scalar(path, ktot, nsv) -> np.ndarray:
    """scalar.inp scalar columns as ``sv(nsv, ktot)`` (see :func:`read_scalar_with_height`)."""
    return read_scalar_with_height(path, ktot, nsv)[1]


_LSCALE = ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar")


def read_lscale(path, ktot) -> dict[str, np.ndarray]:
    """lscale.inp: 2 headers, ktot x (height + 9 reals) (src/modstartup.f90:1532-1552).

    The dict also holds ``height`` (read and discarded by the solver) so the
    converter can compare it with prof.inp.
    """
    r = LegacyText(path)
    r.skip_lines(2)
    cols = r.read_n(ktot, "r" * 10)
    return {"height": cols[0], **dict(zip(_LSCALE, cols[1:]))}


# ---------------------------------------------------------------- IBM

def _nonblank_rows(path, skip):
    """Non-blank lines after ``skip`` header lines (blank lines are not records)."""
    with open(path, "rb") as f:
        for _ in range(skip):
            f.readline()
        return sum(1 for line in f if line.strip())


def _resolve_count(path, npts, skip):
    """Records to read: the namelist count if given, else every non-blank data row."""
    return _nonblank_rows(path, skip) if npts is None else npts


def _warn_extra(r, path, npts, source="the namoptions count"):
    if npts is not None and r.remaining_lines() > 0:
        warnings.warn(f"{path}: {r.remaining_lines()} more data row(s) after the {npts} "
                      f"{source} asks for; ignored as the solver does", stacklevel=3)


def read_ijk(path, npts=None) -> np.ndarray:
    """solid_*.txt, fluid_boundary_*.txt, veg.inp: 1 header, npts x 3 ints (1-based).

    Mirrors ``read_sparse_ijk`` (REF 2a43b168 src/in_readsparsefiles.f90:31-135).  ``npts`` is the
    namelist count; fewer rows raise, more rows warn; ``None`` reads all rows.
    """
    r = LegacyText(path)
    r.skip_lines(1)
    n = _resolve_count(path, npts, 1)
    cols = r.read_n(n, "iii")
    _warn_extra(r, path, npts)
    return _stack(cols, np.int32)


def read_facet_sections(path, n=None) -> dict[str, np.ndarray]:
    """facet_sections_*.txt: 1 header, n x (int, real, int, real) (src/modibm.f90:362-368)."""
    r = LegacyText(path)
    r.skip_lines(1)
    cnt = _resolve_count(path, n, 1)
    ids, areas, bndids, dst = r.read_n(cnt, "irir")
    _warn_extra(r, path, n)
    return {"secfacids": ids, "secareas": areas, "secbndptids": bndids, "bnddst": dst}


# ---------------------------------------------------------------- vegetation

def read_veg(path) -> np.ndarray:
    """veg.inp: 1 header; the point count is the rows read before the first failure.

    Mirrors the count loop at src/vegetation.f90:84-104 (the solver ignores ``ntrees``).
    """
    r = LegacyText(path)
    r.skip_lines(1)
    try:
        return _stack(r.read_n(r.remaining_lines(), "iii"), np.int32)
    except (ValueError, EOFError):  # something that is not a point row: count as the solver does
        r = LegacyText(path)
        r.skip_lines(1)
        n = r.count_until_failure("iii")
        r = LegacyText(path)
        r.skip_lines(1)
        return _stack(r.read_n(n, "iii"), np.int32)


_VEG_PARAMS = ("id", "lad", "cd", "ud", "dec", "lsize", "r_s")


def read_veg_params(path, n) -> dict[str, np.ndarray]:
    """veg_params.inp: 1 header, n x (int, 6 reals) (src/vegetation.f90:106-130)."""
    r = LegacyText(path)
    r.skip_lines(1)
    cols = r.read_n(n, "irrrrrr")
    return dict(zip(_VEG_PARAMS, cols))


def read_sveg(path, n) -> np.ndarray:
    """sveg.inp: 1 header; the first n values (``read_sparse_real``, REF 2a43b168 src/in_readsparsefiles.f90:142-197).

    Rows beyond n are ignored, as the solver ignores them.
    """
    r = LegacyText(path)
    r.skip_lines(1)
    vals = r.read_n(n, "r")[0]
    _warn_extra(r, path, n, "points of veg.inp (the point count)")
    return vals


# ---------------------------------------------------------------- time dependent

def _fallback(path, key, n):
    warnings.warn(f"{path}: {key} is not in namoptions; using the {n} record(s) the file holds",
                  stacklevel=3)


def read_timedepsurf(path, n=None) -> dict[str, np.ndarray]:
    """timedepsurf.inp: 2 headers, n x 6 reals (src/modtimedep.f90:110-124).

    The solver silently kept its defaults for rows missing from a short file
    (iostat is ignored); this raises, naming file and line.  ``n=None``: every record.
    """
    r = LegacyText(path)
    r.skip_lines(2)
    if n is None:
        n = _nonblank_rows(path, 2)
        _fallback(path, "ntimedepsurf", n)
    cols = r.read_n(n, "rrrrrr")
    return dict(zip(("time", "bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz"), cols))


def read_timedepnudge(path, n, ktot) -> dict[str, np.ndarray]:
    """timedepnudge.inp: 1 header; per time a ``# t`` marker then ktot x 5 reals
    (src/modtimedep.f90:167-185).  ``n=None``: read until no marker is left.

    Returns time(n) and thl/qt/u/v/height of shape (n, ktot).
    """
    r = LegacyText(path)
    r.skip_lines(1)
    times, blocks = [], []
    while n is None or len(times) < n:
        try:
            times.append(r.find_marker("r")[0])
        except EOFError:
            if n is not None:
                raise
            break
        blocks.append(r.read_n(ktot, "rrrrr"))
    if n is None:
        _fallback(path, "ntimedepnudge", len(times))
    out = {"time": np.array(times, np.float64)}
    for j, name in enumerate(("height", "thl", "qt", "u", "v")):
        out[name] = np.array([b[j] for b in blocks], np.float64).reshape(len(times), ktot)
    return out


def read_timedeplw(path, n=None) -> dict[str, np.ndarray]:
    """timedeplw.inp: 2 headers, n x 2 reals (src/modtimedep.f90:217-229); raises when short."""
    r = LegacyText(path)
    r.skip_lines(2)
    if n is None:
        n = _nonblank_rows(path, 2)
        _fallback(path, "ntimedeplw", n)
    time, sky = r.read_n(n, "rr")
    return {"time": time, "skyLW": sky}


def _read_time_by_point(path, key, n, npoints):
    """1 header; one READ of n times; then one READ of n values per point."""
    r = LegacyText(path)
    r.skip_lines(1)
    if n is None:
        n = r.peek_token_count()
        _fallback(path, key, n)
    time = np.array(r.read("r" * n), np.float64)
    given = npoints is not None
    if not given:
        npoints = r.remaining_lines()
    cols = r.read_n(npoints, "r" * n)
    if given:
        _warn_extra(r, path, npoints)
    vals = np.empty((npoints, n), np.float64)
    for j, c in enumerate(cols):
        vals[:, j] = c
    return time, vals


def read_timedepsw(path, n, nfcts) -> dict[str, np.ndarray]:
    """timedepsw.inp: 1 header, one READ of n times, nfcts READs of n values
    (src/modtimedep.f90:265-272).  ``n=None``: the token count of the times line."""
    time, netsw = _read_time_by_point(path, "ntimedepsw", n, nfcts)
    return {"time": time, "netsw": netsw}


def read_timedepsveg(path, n=None) -> dict[str, np.ndarray]:
    """timedepsveg.inp: same layout as timedepsw (writer udprep_radiation.py:1049).

    The solver does not read it; the point count is the records available and the
    time count ``n`` (ntimedepsw) if given, else the times record.
    """
    time, sveg = _read_time_by_point(path, "ntimedepsw", n, None)
    return {"time": time, "sveg": sveg}
