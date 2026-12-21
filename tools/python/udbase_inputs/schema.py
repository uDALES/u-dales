"""Single source of truth for the NetCDF-4 solver input files (format version 1).

Dimension names are C order (Python); Fortran sees them reversed.  Dimensions
in ``FileSpec.root_dims`` live in the root group, those in ``Group.dims`` in
that group.  Indices stored in the files are 1-based.
"""
from dataclasses import dataclass

FORMAT_VERSION = 1


@dataclass(frozen=True)
class Var:
    name: str
    dtype: str  # "f8" or "i4"
    dims: tuple
    units: str
    long_name: str
    legacy: str  # where the values come from in the legacy text inputs
    optional: bool = False
    attrs: tuple = ()  # ((name, str value), ...) variable attributes
    int_cols: tuple = ()  # f8 variable (n, m): columns that hold integers, exact below 2**53


@dataclass(frozen=True)
class Group:
    path: str  # "/" for the root group
    dims: tuple  # dimensions created in this group
    vars: tuple
    optional: bool
    # how the optional variables of a present group combine: "all_or_none",
    # "free" (any subset) or "at_least_one" (any non-empty subset)
    var_rule: str = "all_or_none"
    note: str = ""


@dataclass(frozen=True)
class FileSpec:
    kind: str
    stem: str
    root_dims: tuple
    groups: tuple
    sig_items: tuple
    attrs: tuple = ()  # further required global attributes (not part of the signature)


_GRID_SIG = ("sig_itot", "sig_jtot", "sig_ktot", "sig_xlen", "sig_ylen")
_GEOM_SIG = ("sig_geometry_file", "sig_geometry_sha256")


def _f(name, dims, units, long_name, legacy, optional=False, **kw):
    return Var(name, "f8", tuple(dims), units, long_name, legacy, optional, **kw)


def _i(name, dims, units, long_name, legacy, optional=False, **kw):
    return Var(name, "i4", tuple(dims), units, long_name, legacy, optional, **kw)


SECTIONS_COLUMNS = "facet_id area boundary_point_id distance"


def _ibm_group(x):
    return Group(
        "/ibm/" + x, ("nsolpts", "nbndpts", "nfctsecs"),
        (
            _i("solid", ("nsolpts", "ijk"), "1", "solid points (1-based i,j,k)",
               f"solid_{x}.txt"),
            _i("boundary", ("nbndpts", "ijk"), "1",
               "fluid boundary points (1-based i,j,k)", f"fluid_boundary_{x}.txt", True),
            _f("sections", ("nfctsecs", "nsec"), "1",
               "facet sections: facet id, area [m2], boundary point id, distance [m]",
               f"facet_sections_{x}.txt cols 1-4", True,
               attrs=(("columns", SECTIONS_COLUMNS), ("column_units", "1 m2 1 m")), int_cols=(0, 2)),
        ),
        True, note="the same variable and dimension names in every grid; `boundary` and "
                   "`sections` are both present or both absent; the id columns of "
                   "`sections` are integers stored exactly as doubles")


_UDALES = FileSpec(
    "udales", "udales", ("zt", "ijk", "nsec"),
    (
        Group("/init", ("nsv",), (
            _f("zt", ("zt",), "m", "full-level height", "prof.inp col 1"),
            _f("thl", ("zt",), "K", "liquid water potential temperature", "prof.inp col 2"),
            _f("qt", ("zt",), "kg kg-1", "total specific humidity", "prof.inp col 3"),
            _f("u", ("zt",), "m s-1", "x velocity", "prof.inp col 4"),
            _f("v", ("zt",), "m s-1", "y velocity", "prof.inp col 5"),
            _f("tke", ("zt",), "m2 s-2", "subgrid turbulent kinetic energy", "prof.inp col 6"),
            _f("sv", ("nsv", "zt"), "1", "scalar profiles", "scalar.inp cols 2..nsv+1", True),
        ), False),
        Group("/ibm", (), (), True),
        _ibm_group("u"), _ibm_group("v"), _ibm_group("w"), _ibm_group("c"),
    ),
    _GRID_SIG + ("sig_nsv", "sig_libm") + _GEOM_SIG)

_UDALES_FORCING = FileSpec(
    "udales_forcing", "udales_forcing", ("zt",),
    (
        Group("/largescale", ("time_largescale",), (
            _f("time_largescale", ("time_largescale",), "s", "time (0: constant)",
               "lscale.inp (constant: length 1)"),
            _f("ug", ("time_largescale", "zt"), "m s-1", "geostrophic wind x", "lscale.inp col 2", True),
            _f("vg", ("time_largescale", "zt"), "m s-1", "geostrophic wind y", "lscale.inp col 3", True),
            _f("pgx", ("time_largescale", "zt"), "m s-2", "pressure gradient x", "lscale.inp col 4", True),
            _f("pgy", ("time_largescale", "zt"), "m s-2", "pressure gradient y", "lscale.inp col 5", True),
            _f("wfls", ("time_largescale", "zt"), "m s-1", "large-scale vertical velocity", "lscale.inp col 6", True),
            _f("dqtdxls", ("time_largescale", "zt"), "kg kg-1 m-1", "large-scale dqt/dx", "lscale.inp col 7", True),
            _f("dqtdyls", ("time_largescale", "zt"), "kg kg-1 m-1", "large-scale dqt/dy", "lscale.inp col 8", True),
            _f("dqtdtls", ("time_largescale", "zt"), "kg kg-1 s-1", "large-scale dqt/dt", "lscale.inp col 9", True),
            _f("thlpcar", ("time_largescale", "zt"), "K s-1", "large-scale thl tendency", "lscale.inp col 10", True),
        ), True, "free",
              "constant large-scale forcing as a length-1 series; an absent group or variable "
              "means zero; the solver aborts if time_largescale has more than one entry"),
        Group("/surf", ("time_surf",), (
            _f("time_surf", ("time_surf",), "s", "time", "timedepsurf.inp col 1"),
            _f("bctfxm", ("time_surf",), "K m s-1", "heat flux west", "timedepsurf.inp col 2"),
            _f("bctfxp", ("time_surf",), "K m s-1", "heat flux east", "timedepsurf.inp col 3"),
            _f("bctfym", ("time_surf",), "K m s-1", "heat flux south", "timedepsurf.inp col 4"),
            _f("bctfyp", ("time_surf",), "K m s-1", "heat flux north", "timedepsurf.inp col 5"),
            _f("bctfz", ("time_surf",), "K m s-1", "heat flux top", "timedepsurf.inp col 6"),
        ), True),
        Group("/nudge", ("time_nudge",), (
            _f("time_nudge", ("time_nudge",), "s", "time", "timedepnudge.inp time rows"),
            _f("thl", ("time_nudge", "zt"), "K", "nudging thl", "timedepnudge.inp"),
            _f("qt", ("time_nudge", "zt"), "kg kg-1", "nudging qt", "timedepnudge.inp"),
            _f("u", ("time_nudge", "zt"), "m s-1", "nudging u", "timedepnudge.inp"),
            _f("v", ("time_nudge", "zt"), "m s-1", "nudging v", "timedepnudge.inp"),
        ), True),
    ),
    _GRID_SIG, ("component_signature_id",))

_VEG = FileSpec(
    "veg", "veg", ("nvegpts", "zt"),
    (
        Group("/", (), (
            _i("i", ("nvegpts",), "1", "vegetation point index i (1-based)", "veg.inp col 1"),
            _i("j", ("nvegpts",), "1", "vegetation point index j (1-based)", "veg.inp col 2"),
            _i("k", ("nvegpts",), "1", "vegetation point index k (1-based)", "veg.inp col 3"),
            _i("id", ("nvegpts",), "1", "vegetation type id", "veg_params.inp col 1"),
            _f("lad", ("nvegpts",), "m2 m-3", "leaf area density", "veg_params.inp col 2"),
            _f("cd", ("nvegpts",), "1", "drag coefficient", "veg_params.inp col 3"),
            _f("ud", ("nvegpts",), "m s-1", "threshold velocity", "veg_params.inp col 4"),
            _f("dec", ("nvegpts",), "1", "extinction coefficient", "veg_params.inp col 5"),
            _f("lsize", ("nvegpts",), "m", "characteristic leaf size", "veg_params.inp col 6"),
            _f("r_s", ("nvegpts",), "s m-1", "stomatal resistance", "veg_params.inp col 7"),
            _f("zt", ("zt",), "m", "full-level heights the voxel k index refers to",
               "prof.inp col 1"),
        ), False),
    ),
    _GRID_SIG + ("sig_tree_source", "sig_tree_source_sha256"),
    ("grid_itot", "grid_jtot", "grid_ktot", "grid_dx", "grid_dy"))


_VEG_FORCING = FileSpec(
    "veg_forcing", "veg_forcing", ("nvegpts",),
    (
        Group("/sw", ("time_sw",), (
            _f("time_sw", ("time_sw",), "s", "time (0: constant)", "sveg.inp (length 1)"),
            _f("sw", ("time_sw", "nvegpts"), "W m-3", "absorbed shortwave",
               "sveg.inp (first nvegpts values)"),
        ), False, note="the solver aborts if time_sw has more than one entry"),
    ),
    _GRID_SIG, ("component_signature_id",))

# Global attribute types: "int" (NC_INT), "double" (NC_DOUBLE), "str" (ASCII NC_CHAR).
ATTR_TYPES = {
    "udales_input_format": "int", "udales_input_kind": "str",
    "sig_itot": "int", "sig_jtot": "int", "sig_ktot": "int",
    "sig_xlen": "double", "sig_ylen": "double",
    "sig_nsv": "int", "sig_libm": "int",
    "sig_geometry_file": "str", "sig_geometry_sha256": "str",
    "sig_tree_source": "str", "sig_tree_source_sha256": "str",
    "signature_id": "str", "component_signature_id": "str",
    "grid_itot": "int", "grid_jtot": "int", "grid_ktot": "int",
    "grid_dx": "double", "grid_dy": "double",
    "source_files": "str", "created_by": "str",
}

FILES = {"udales": _UDALES, "udales_forcing": _UDALES_FORCING, "veg": _VEG,
         "veg_forcing": _VEG_FORCING}


def signature_id(sig_attrs):
    """Hex sha256 of the canonical JSON of ``sig_attrs`` (the ``sig_*`` attributes).

    Keys sorted, ints as ints, doubles as ``repr``, strings as given; no whitespace.  Values
    are coerced to the attribute's type first (``ATTR_TYPES``), so 64 and 64.0 agree.
    """
    import hashlib
    import json

    def plain(v):
        if isinstance(v, str):
            return v
        if hasattr(v, "item"):
            v = v.item()
        if isinstance(v, bool):
            raise ValueError(f"signature value must not be bool: {v!r}")
        return v

    def typed(k, v):
        v = plain(v)
        t = ATTR_TYPES.get(k)
        if t == "double" and not isinstance(v, str):
            return float(v)
        if t == "int" and not isinstance(v, str):
            return int(v)
        return v

    blob = json.dumps({k: typed(k, v) for k, v in sig_attrs.items()}, sort_keys=True,
                      separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(blob.encode("ascii")).hexdigest()


def file_name(kind, expnr):
    """Name of the input file of ``kind`` for experiment ``expnr``."""
    return f"{FILES[kind].stem}.nc.inp.{expnr}"


def schema_markdown():
    """Markdown tables (one per file kind) generated from ``FILES``."""
    out = []
    for kind, spec in FILES.items():
        out.append(f"#### `{file_name(kind, 'NNN')}`")
        out.append("")
        out.append(f"Root dimensions: {', '.join('`%s`' % d for d in spec.root_dims)}. "
                   f"Global `sig_*` attributes: "
                   f"{', '.join('`%s`' % s for s in spec.sig_items)}; `signature_id` (sha256 "
                   f"of their canonical JSON)"
                   + (f"; further required attributes: "
                      f"{', '.join('`%s`' % s for s in spec.attrs)}" if spec.attrs else "")
                   + ".")
        out.append("")
        out.append("| group | optional | dimensions created in the group |")
        out.append("|---|---|---|")
        for g in spec.groups:
            dims = ", ".join(f"`{d}`" for d in g.dims) or "-"
            out.append(f"| `{g.path}` | {'yes' if g.optional else 'no'} | {dims} |")
        out.append("")
        for g in spec.groups:
            if g.note:
                out.append(f"`{g.path}`: {g.note}.")
                out.append("")
        out.append("| group | variable | optional | type | dims | units | meaning | "
                   "legacy source |")
        out.append("|---|---|---|---|---|---|---|---|")
        for g in spec.groups:
            for v in g.vars:
                typ = {"f8": "double", "i4": "int"}[v.dtype]
                meaning = v.long_name
                for k, val in v.attrs:
                    meaning += f"; attribute {k} = \"{val}\""
                out.append(f"| `{g.path}` | `{v.name}` | {'yes' if v.optional else 'no'} | "
                           f"{typ} | ({', '.join(v.dims)}) | {v.units} | {meaning} | "
                           f"{v.legacy} |")
        out.append("")
    return "\n".join(out)
