"""Write and read the NetCDF-4 solver input files described in ``schema.py``."""
import os
import tempfile

import netCDF4
import numpy as np

from .schema import FILES, FORMAT_VERSION

# {group path: {variable name: array}}; the root group is "/"
InputData = dict

_BASE_ATTRS = ("udales_input_format", "udales_input_kind", "source_files", "created_by")
_AUTO_ATTRS = ("udales_input_format", "udales_input_kind")


def _spec(kind):
    if kind not in FILES:
        raise ValueError(f"unknown input file kind {kind!r}; expected one of {sorted(FILES)}")
    return FILES[kind]


def _check_attrs(spec, attrs):
    attrs = dict(attrs)
    attrs.setdefault("udales_input_format", FORMAT_VERSION)
    attrs.setdefault("udales_input_kind", spec.kind)
    allowed = set(_BASE_ATTRS) | set(spec.sig_items)
    for k in attrs:
        if k not in allowed:
            raise ValueError(f"unknown global attribute {k!r} for kind {spec.kind!r}")
    for k in sorted(allowed - set(attrs)):
        raise ValueError(f"missing global attribute {k!r} for kind {spec.kind!r}")
    if attrs["udales_input_format"] != FORMAT_VERSION:
        raise ValueError(f"udales_input_format must be {FORMAT_VERSION}")
    if attrs["udales_input_kind"] != spec.kind:
        raise ValueError(f"udales_input_kind must be {spec.kind!r}")
    return attrs


def _validate(spec, data):
    """Return {group path: {dim name: length}} after checking data against spec."""
    by_path = {g.path: g for g in spec.groups}
    for path in data:
        if path not in by_path:
            raise ValueError(f"unknown group {path!r} for kind {spec.kind!r}")
    for g in spec.groups:
        if not g.optional and g.path not in data:
            raise ValueError(f"required group {g.path!r} is missing")
    if all(g.optional for g in spec.groups if g.path != "/ibm") and not data:
        raise ValueError(f"kind {spec.kind!r} needs at least one group")

    root = {}
    lengths = {}
    for path, vs in data.items():
        g = by_path[path]
        known = {v.name: v for v in g.vars}
        for name in vs:
            if name not in known:
                raise ValueError(f"unknown variable {name!r} in group {path!r}")
        opt = [v for v in g.vars if v.optional]
        present_opt = [v.name for v in opt if v.name in vs]
        if opt and present_opt and len(present_opt) != len(opt):
            missing = [v.name for v in opt if v.name not in vs]
            raise ValueError(f"group {path!r}: optional variables are all-or-none; "
                             f"missing {missing}")
        local = {}
        for v in g.vars:
            if v.name not in vs:
                if not v.optional:
                    raise ValueError(f"required variable {v.name!r} missing in group {path!r}")
                continue
            a = vs[v.name]
            if not isinstance(a, np.ndarray) or a.dtype != np.dtype(v.dtype):
                got = getattr(a, "dtype", type(a).__name__)
                raise ValueError(f"variable {v.name!r} in {path!r}: dtype must be "
                                 f"{np.dtype(v.dtype)}, got {got}")
            if a.ndim != len(v.dims):
                raise ValueError(f"variable {v.name!r} in {path!r}: expected dims {v.dims}, "
                                 f"got shape {a.shape}")
            for d, n in zip(v.dims, a.shape):
                if d == "ijk" and n != 3:
                    raise ValueError(f"variable {v.name!r} in {path!r}: dimension 'ijk' "
                                     f"must have length 3, got {n}")
                scope = root if d in spec.root_dims else local
                if scope.setdefault(d, n) != n:
                    raise ValueError(f"variable {v.name!r} in {path!r}: dimension {d!r} has "
                                     f"length {n}, expected {scope[d]}")
        lengths[path] = local
    return root, lengths


def _group(ds, path):
    grp = ds
    for part in path.strip("/").split("/") if path != "/" else []:
        grp = grp.groups[part] if part in grp.groups else grp.createGroup(part)
    return grp


def write_input_file(path, kind, data, attrs):
    """Validate ``data``/``attrs`` against ``FILES[kind]`` and write ``path`` atomically."""
    spec = _spec(kind)
    attrs = _check_attrs(spec, attrs)
    root_len, group_len = _validate(spec, data)
    by_path = {g.path: g for g in spec.groups}

    d = os.path.dirname(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(dir=d, prefix=os.path.basename(path) + ".", suffix=".tmp")
    os.close(fd)
    try:
        with netCDF4.Dataset(tmp, "w", format="NETCDF4") as ds:
            for k, v in attrs.items():
                if isinstance(v, (bool, int, np.integer)):
                    v = np.int32(v)
                elif isinstance(v, (float, np.floating)):
                    v = np.float64(v)
                ds.setncattr(k, v)
            for dim, n in root_len.items():
                ds.createDimension(dim, n)
            for gpath, vs in data.items():
                grp = _group(ds, gpath)
                for dim, n in group_len[gpath].items():
                    grp.createDimension(dim, n)
                known = {v.name: v for v in by_path[gpath].vars}
                for name, arr in vs.items():
                    v = known[name]
                    var = grp.createVariable(name, v.dtype, v.dims)
                    var.units = v.units
                    var.long_name = v.long_name
                    if arr.size:
                        var[...] = arr
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def _walk(grp, path, out):
    vars_ = {}
    for name, var in grp.variables.items():
        var.set_auto_maskandscale(False)
        vars_[name] = np.array(var[...]) if var.size else np.zeros(var.shape, var.dtype)
    if vars_:
        out[path] = vars_
    for name, sub in grp.groups.items():
        _walk(sub, (path.rstrip("/") + "/" + name), out)


def read_input_file(path):
    """Return ``(kind, data, attrs)``; data arrays keep their stored f8/i4 dtype."""
    with netCDF4.Dataset(path, "r") as ds:
        attrs = {k: ds.getncattr(k) for k in ds.ncattrs()}
        kind = attrs.get("udales_input_kind")
        _spec(kind)
        if attrs.get("udales_input_format") != FORMAT_VERSION:
            raise ValueError(f"{path}: unsupported udales_input_format "
                             f"{attrs.get('udales_input_format')!r}")
        data = {}
        _walk(ds, "/", data)
    return kind, data, attrs
