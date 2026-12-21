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


@dataclass(frozen=True)
class Group:
    path: str  # "/" for the root group
    dims: tuple  # dimensions created in this group
    vars: tuple
    optional: bool


@dataclass(frozen=True)
class FileSpec:
    kind: str
    stem: str
    root_dims: tuple
    groups: tuple
    sig_items: tuple


_COMMON_SIG = ("sig_itot", "sig_jtot", "sig_ktot", "sig_xlen", "sig_ylen",
               "sig_geometry_file", "sig_geometry_sha256")


def _f(name, dims, units, long_name, legacy, optional=False):
    return Var(name, "f8", tuple(dims), units, long_name, legacy, optional)


def _i(name, dims, units, long_name, legacy, optional=False):
    return Var(name, "i4", tuple(dims), units, long_name, legacy, optional)


def _ibm_group(x):
    return Group(
        "/ibm/" + x, ("nsolpts", "nbndpts", "nfctsecs"),
        (
            _i("solid", ("nsolpts", "ijk"), "1", "solid points (1-based i,j,k)",
               f"solid_{x}.txt"),
            _i("fluid_boundary", ("nbndpts", "ijk"), "1",
               "fluid boundary points (1-based i,j,k)", f"fluid_boundary_{x}.txt", True),
            _i("secfacids", ("nfctsecs",), "1", "facet id of each section",
               f"facet_sections_{x}.txt col 1", True),
            _f("secareas", ("nfctsecs",), "m2", "area of each facet section",
               f"facet_sections_{x}.txt col 2", True),
            _i("secbndptids", ("nfctsecs",), "1", "boundary point id of each section",
               f"facet_sections_{x}.txt col 3", True),
            _f("bnddst", ("nfctsecs",), "m", "distance to the facet of each section",
               f"facet_sections_{x}.txt col 4", True),
        ),
        True)


_UDALES = FileSpec(
    "udales", "udales", ("zt", "ijk"),
    (
        Group("/profiles", ("nsv",), (
            _f("zt", ("zt",), "m", "full-level height", "prof.inp col 1"),
            _f("thl", ("zt",), "K", "liquid water potential temperature", "prof.inp col 2"),
            _f("qt", ("zt",), "kg kg-1", "total specific humidity", "prof.inp col 3"),
            _f("u", ("zt",), "m s-1", "x velocity", "prof.inp col 4"),
            _f("v", ("zt",), "m s-1", "y velocity", "prof.inp col 5"),
            _f("tke", ("zt",), "m2 s-2", "subgrid turbulent kinetic energy", "prof.inp col 6"),
            _f("sv", ("nsv", "zt"), "1", "scalar profiles", "scalar.inp cols 2..nsv+1", True),
        ), False),
        Group("/lscale", (), (
            _f("ug", ("zt",), "m s-1", "geostrophic wind x", "lscale.inp col 2"),
            _f("vg", ("zt",), "m s-1", "geostrophic wind y", "lscale.inp col 3"),
            _f("pgx", ("zt",), "m s-2", "pressure gradient x", "lscale.inp col 4"),
            _f("pgy", ("zt",), "m s-2", "pressure gradient y", "lscale.inp col 5"),
            _f("wfls", ("zt",), "m s-1", "large-scale vertical velocity", "lscale.inp col 6"),
            _f("dqtdxls", ("zt",), "kg kg-1 m-1", "large-scale dqt/dx", "lscale.inp col 7"),
            _f("dqtdyls", ("zt",), "kg kg-1 m-1", "large-scale dqt/dy", "lscale.inp col 8"),
            _f("dqtdtls", ("zt",), "kg kg-1 s-1", "large-scale dqt/dt", "lscale.inp col 9"),
            _f("thlpcar", ("zt",), "K s-1", "large-scale thl tendency", "lscale.inp col 10"),
        ), False),
        Group("/ibm", (), (), True),
        _ibm_group("u"), _ibm_group("v"), _ibm_group("w"), _ibm_group("c"),
    ),
    _COMMON_SIG + ("sig_nsv", "sig_libm"))

_VEG = FileSpec(
    "veg", "veg", ("nvegpts", "ijk"),
    (
        Group("/", (), (
            _i("vegpts", ("nvegpts", "ijk"), "1", "vegetation points (1-based i,j,k)",
               "veg.inp"),
            _i("id", ("nvegpts",), "1", "vegetation type id", "veg_params.inp col 1"),
            _f("lad", ("nvegpts",), "m2 m-3", "leaf area density", "veg_params.inp col 2"),
            _f("cd", ("nvegpts",), "1", "drag coefficient", "veg_params.inp col 3"),
            _f("ud", ("nvegpts",), "m s-1", "threshold velocity", "veg_params.inp col 4"),
            _f("dec", ("nvegpts",), "1", "extinction coefficient", "veg_params.inp col 5"),
            _f("lsize", ("nvegpts",), "m", "characteristic leaf size", "veg_params.inp col 6"),
            _f("r_s", ("nvegpts",), "s m-1", "stomatal resistance", "veg_params.inp col 7"),
            _f("sveg", ("nvegpts",), "1", "vegetation scalar source", "sveg.inp", True),
        ), False),
    ),
    _COMMON_SIG)

_TIMEDEP = FileSpec(
    "timedep", "timedep", ("zt",),
    (
        Group("/surf", ("time",), (
            _f("time", ("time",), "s", "time", "timedepsurf.inp col 1"),
            _f("bctfxm", ("time",), "K m s-1", "heat flux west", "timedepsurf.inp col 2"),
            _f("bctfxp", ("time",), "K m s-1", "heat flux east", "timedepsurf.inp col 3"),
            _f("bctfym", ("time",), "K m s-1", "heat flux south", "timedepsurf.inp col 4"),
            _f("bctfyp", ("time",), "K m s-1", "heat flux north", "timedepsurf.inp col 5"),
            _f("bctfz", ("time",), "K m s-1", "heat flux top", "timedepsurf.inp col 6"),
        ), True),
        Group("/nudge", ("time",), (
            _f("time", ("time",), "s", "time", "timedepnudge.inp time rows"),
            _f("thl", ("time", "zt"), "K", "nudging thl", "timedepnudge.inp"),
            _f("qt", ("time", "zt"), "kg kg-1", "nudging qt", "timedepnudge.inp"),
            _f("u", ("time", "zt"), "m s-1", "nudging u", "timedepnudge.inp"),
            _f("v", ("time", "zt"), "m s-1", "nudging v", "timedepnudge.inp"),
        ), True),
        Group("/lw", ("time",), (
            _f("time", ("time",), "s", "time", "timedeplw.inp col 1"),
            _f("skyLW", ("time",), "W m-2", "incoming sky longwave", "timedeplw.inp col 2"),
        ), True),
        Group("/sw", ("time", "nfcts"), (
            _f("time", ("time",), "s", "time", "timedepsw.inp time row"),
            _f("netsw", ("nfcts", "time"), "W m-2", "net shortwave per facet", "timedepsw.inp"),
        ), True),
        Group("/sveg", ("time", "nvegpts"), (
            _f("time", ("time",), "s", "time", "timedepsveg.inp time row"),
            _f("sveg", ("nvegpts", "time"), "1", "vegetation scalar source", "timedepsveg.inp"),
        ), True),
    ),
    _COMMON_SIG)

# Global attribute types: "int" (NC_INT), "double" (NC_DOUBLE), "str" (ASCII NC_CHAR).
ATTR_TYPES = {
    "udales_input_format": "int", "udales_input_kind": "str",
    "sig_itot": "int", "sig_jtot": "int", "sig_ktot": "int",
    "sig_xlen": "double", "sig_ylen": "double",
    "sig_nsv": "int", "sig_libm": "int",
    "sig_geometry_file": "str", "sig_geometry_sha256": "str",
    "source_files": "str", "created_by": "str",
}

FILES = {"udales": _UDALES, "veg": _VEG, "timedep": _TIMEDEP}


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
                   f"{', '.join('`%s`' % s for s in spec.sig_items)}.")
        out.append("")
        out.append("| group | optional | dimensions created in the group |")
        out.append("|---|---|---|")
        for g in spec.groups:
            dims = ", ".join(f"`{d}`" for d in g.dims) or "-"
            out.append(f"| `{g.path}` | {'yes' if g.optional else 'no'} | {dims} |")
        out.append("")
        out.append("| group | variable | optional | type | dims | units | meaning | "
                   "legacy source |")
        out.append("|---|---|---|---|---|---|---|---|")
        for g in spec.groups:
            for v in g.vars:
                typ = {"f8": "double", "i4": "int"}[v.dtype]
                out.append(f"| `{g.path}` | `{v.name}` | {'yes' if v.optional else 'no'} | "
                           f"{typ} | ({', '.join(v.dims)}) | {v.units} | {v.long_name} | "
                           f"{v.legacy} |")
        out.append("")
    return "\n".join(out)
