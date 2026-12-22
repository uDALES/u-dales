"""Single source of truth loader for the NetCDF-4 solver input files (format version 1).

All file, group, variable, dimension and attribute names come from
``docs/schemas/udales_input_schema.json`` (top-level ``"x-netcdf-inputs"`` section).
Dimension names are C order (Python); Fortran sees them reversed.  Dimensions
in ``FileSpec.root_dims`` live in the root group, those in ``Group.dims`` in
that group.  Indices stored in the files are 1-based; CSR ragged offsets are
0-based.
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Var:
    name: str
    dtype: str  # "f8", "i4", or "S1"
    dims: tuple
    units: str
    long_name: str
    legacy: str  # where the values come from in the legacy text inputs
    optional: bool = False
    attrs: tuple = ()  # ((name, str value), ...) variable attributes
    int_cols: tuple = ()  # f8 variable (n, m): columns that hold integers, exact below 2**53
    zlib: bool = False
    id: str = ""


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
    group_attrs: tuple = ()  # required group-level attributes (e.g. ("geometry_signature_id",))
    id: str = ""


@dataclass(frozen=True)
class FileSpec:
    kind: str
    stem: str
    root_dims: tuple
    groups: tuple
    sig_items: tuple
    attrs: tuple = ()  # further required global attributes (not part of the signature)
    component: str | None = None
    fixed_dims: tuple = ()  # ((dim_name, fixed_len), ...)

    def group_by_id(self, gid: str) -> Group:
        for g in self.groups:
            if g.id == gid:
                return g
        raise KeyError(f"unknown group id {gid!r} in file kind {self.kind!r}")

    def group_path(self, gid: str) -> str:
        return self.group_by_id(gid).path

    def var_name(self, gid: str, vid: str) -> str:
        for v in self.group_by_id(gid).vars:
            if v.id == vid:
                return v.name
        raise KeyError(f"unknown var id {vid!r} in {self.kind}:{gid}")


def _schema_json_path() -> Path:
    env = os.environ.get("UDALES_INPUT_SCHEMA")
    if env:
        return Path(env)
    # tools/python/udbase_inputs/schema.py -> repo root -> docs/schemas/udales_input_schema.json
    p = Path(__file__).resolve().parents[3] / "docs" / "schemas" / "udales_input_schema.json"
    if p.is_file():
        return p
    raise FileNotFoundError(
        f"cannot locate docs/schemas/udales_input_schema.json (looked at {p})"
    )


def _load_schema():
    raw = json.loads(_schema_json_path().read_text(encoding="utf-8"))
    nc = raw["x-netcdf-inputs"]
    fmt_ver = int(nc["format_version"])
    attr_types = dict(nc["attr_types"])
    files: dict[str, FileSpec] = {}
    components: dict[str, str] = {}
    for kind, fdef in nc["files"].items():
        groups = []
        for gdef in fdef["groups"]:
            vs = []
            for vdef in gdef["vars"]:
                vattrs = tuple(vdef.get("attrs", {}).items())
                vs.append(Var(
                    name=vdef["name"],
                    dtype=vdef["dtype"],
                    dims=tuple(vdef["dims"]),
                    units=vdef["units"],
                    long_name=vdef["long_name"],
                    legacy=vdef["legacy"],
                    optional=bool(vdef.get("optional", False)),
                    attrs=vattrs,
                    int_cols=tuple(vdef.get("int_cols", ())),
                    zlib=bool(vdef.get("zlib", False)),
                    id=vdef.get("id", vdef["name"]),
                ))
            groups.append(Group(
                path=gdef["path"],
                dims=tuple(gdef.get("dims", ())),
                vars=tuple(vs),
                optional=bool(gdef.get("optional", False)),
                var_rule=gdef.get("var_rule", "all_or_none"),
                note=gdef.get("note", ""),
                group_attrs=tuple(gdef.get("group_attrs", ())),
                id=gdef.get("id", gdef["path"].strip("/") or "root"),
            ))
        comp = fdef.get("component")
        if comp is not None:
            components[kind] = comp
        files[kind] = FileSpec(
            kind=kind,
            stem=fdef["stem"],
            root_dims=tuple(fdef.get("root_dims", ())),
            groups=tuple(groups),
            sig_items=tuple(fdef.get("sig_items", ())),
            attrs=tuple(fdef.get("required_attrs", ())),
            component=comp,
            fixed_dims=tuple(fdef.get("fixed_dims", {}).items()),
        )
    return fmt_ver, attr_types, files, components


FORMAT_VERSION, ATTR_TYPES, FILES, COMPONENT = _load_schema()

SECTIONS_COLUMNS = dict(
    FILES["udales"].group_by_id("ibm_u").vars[2].attrs
)["columns"]


def group_path(kind: str, gid: str) -> str:
    """On-disk NetCDF group path for semantic ``(kind, gid)`` from the JSON schema."""
    return FILES[kind].group_path(gid)


def var_name(kind: str, gid: str, vid: str) -> str:
    """On-disk NetCDF variable name for semantic ``(kind, gid, vid)`` from the JSON schema."""
    return FILES[kind].var_name(gid, vid)


def signature_id(sig_attrs):
    """Hex sha256 of the canonical JSON of ``sig_attrs`` (the ``sig_*`` attributes).

    Keys sorted, ints as ints, doubles as ``repr``, strings as given; no whitespace.  Values
    are coerced to the attribute's type first (``ATTR_TYPES``), so 64 and 64.0 agree.
    """
    import hashlib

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
    type_labels = {"f8": "double", "i4": "int", "S1": "char"}
    for kind, spec in FILES.items():
        out.append(f"#### `{file_name(kind, 'NNN')}`")
        out.append("")
        root_str = ", ".join("`%s`" % d for d in spec.root_dims) or "none"
        out.append(f"Root dimensions: {root_str}. "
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
                typ = type_labels[v.dtype]
                meaning = v.long_name
                for k, val in v.attrs:
                    meaning += f"; attribute {k} = \"{val}\""
                if v.zlib:
                    meaning += "; zlib compressed"
                out.append(f"| `{g.path}` | `{v.name}` | {'yes' if v.optional else 'no'} | "
                           f"{typ} | ({', '.join(v.dims)}) | {v.units} | {meaning} | "
                           f"{v.legacy} |")
        out.append("")
    return "\n".join(out)


def schema_fortran_module() -> str:
    """Generate ``src/in_ncschema.f90`` from ``docs/schemas/udales_input_schema.json``."""
    lines = [
        "!> \\file in_ncschema.f90",
        "!!  Auto-generated NetCDF input schema constants from docs/schemas/udales_input_schema.json.",
        "!!  DO NOT EDIT BY HAND — regenerate with:",
        "!!    python3 -c 'from pathlib import Path; from udbase_inputs.schema import schema_fortran_module; "
        "Path(\"src/in_ncschema.f90\").write_text(schema_fortran_module(), encoding=\"utf-8\")'",
        "module ncinputschema",
        "  implicit none",
        "  public",
        "",
        f"  integer, parameter :: NC_INPUT_FORMAT = {FORMAT_VERSION}",
        "",
        "  ! File kinds and stems",
    ]
    for kind, spec in FILES.items():
        uk = kind.upper()
        lines.append(f"  character(len=*), parameter :: KIND_{uk} = '{spec.kind}'")
        lines.append(f"  character(len=*), parameter :: STEM_{uk} = '{spec.stem}.nc.inp.'")

    lines.append("")
    lines.append("  ! Global and group attribute names")
    for att in ATTR_TYPES:
        lines.append(f"  character(len=*), parameter :: ATT_{att.upper()} = '{att}'")

    lines.append("")
    lines.append("  ! Dimension names")
    dims_seen: list[str] = []
    for spec in FILES.values():
        for d in spec.root_dims:
            if d not in dims_seen:
                dims_seen.append(d)
        for g in spec.groups:
            for d in g.dims:
                if d not in dims_seen:
                    dims_seen.append(d)
    for d in dims_seen:
        lines.append(f"  character(len=*), parameter :: DIM_{d.upper()} = '{d}'")

    lines.append("")
    lines.append("  ! Group paths and variable names")
    for kind, spec in FILES.items():
        uk = kind.upper()
        for g in spec.groups:
            ug = g.id.upper()
            lines.append(f"  character(len=*), parameter :: GRP_{uk}_{ug} = '{g.path}'")
            for v in g.vars:
                uv = v.id.upper()
                lines.append(f"  character(len=*), parameter :: VAR_{uk}_{ug}_{uv} = '{v.name}'")
                if len(v.dims) > 1:
                    dstr = ",".join(v.dims)
                    lines.append(f"  character(len=*), parameter :: DIMS_{uk}_{ug}_{uv} = '{dstr}'")

    lines.append("")
    lines.append("end module ncinputschema")
    lines.append("")
    return "\n".join(lines)
