"""Write and read the NetCDF-4 solver input files described in ``schema.py``."""
import os
import re
import secrets

import netCDF4
import numpy as np

from .schema import ATTR_TYPES, FILES, FORMAT_VERSION, signature_id

# {group path: {variable name: array}}; the root group is "/"
InputData = dict[str, dict[str, np.ndarray]]

_POSITIVE = ("sig_itot", "sig_jtot", "sig_ktot")
_BASE_ATTRS = ("udales_input_format", "udales_input_kind", "source_files", "created_by")


def _spec(kind):
    if kind not in FILES:
        raise ValueError(f"unknown input file kind {kind!r}; expected one of {sorted(FILES)}")
    return FILES[kind]


_HEX64 = re.compile(r"[0-9a-f]{64}")


def _coerce_attr(name, value):
    typ = ATTR_TYPES[name]
    if name in ("signature_id", "component_signature_id") and not (
            isinstance(value, str) and _HEX64.fullmatch(value)):
        raise ValueError(f"attribute {name!r} must be 64 lowercase hex characters, "
                         f"got {value!r}")
    if typ == "str":
        if not isinstance(value, str) or not value.isascii():
            raise ValueError(f"attribute {name!r} must be an ASCII str, got {value!r}")
        return value
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"attribute {name!r} must be {typ}, got bool {value!r}")
    if typ == "int":
        if not isinstance(value, (int, np.integer)):
            raise ValueError(f"attribute {name!r} must be int, got {value!r}")
        info = np.iinfo(np.int32)
        if not info.min <= int(value) <= info.max:
            raise ValueError(f"attribute {name!r} out of int32 range: {value!r}")
        lo = 0 if name == "sig_nsv" else 1 if name in _POSITIVE else None
        if lo is not None and int(value) < lo:
            raise ValueError(f"attribute {name!r} must be >= {lo}, got {value!r}")
        return np.int32(value)
    if not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"attribute {name!r} must be double, got {value!r}")
    try:
        finite = np.isfinite(float(value))
    except OverflowError:
        finite = False
    if not finite:
        raise ValueError(f"attribute {name!r} must be finite, got {value!r}")
    return np.float64(value)


def _check_attrs(spec, attrs):
    attrs = dict(attrs)
    attrs.setdefault("udales_input_format", FORMAT_VERSION)
    attrs.setdefault("udales_input_kind", spec.kind)
    allowed = set(_BASE_ATTRS) | set(spec.sig_items) | set(spec.attrs) | {"signature_id"}
    for k in attrs:
        if k not in allowed:
            raise ValueError(f"unknown global attribute {k!r} for kind {spec.kind!r}")
    for k in sorted(allowed - set(attrs) - {"signature_id"}):
        raise ValueError(f"missing global attribute {k!r} for kind {spec.kind!r}")
    attrs = {k: _coerce_attr(k, v) for k, v in attrs.items() if k != "signature_id"} | {
        "signature_id": attrs.get("signature_id")}
    want_id = signature_id({k: attrs[k] for k in spec.sig_items})
    if attrs["signature_id"] is None:
        attrs["signature_id"] = want_id
    attrs["signature_id"] = _coerce_attr("signature_id", attrs["signature_id"])
    if attrs["signature_id"] != want_id:
        raise ValueError(f"attribute 'signature_id' is {attrs['signature_id']!r}, but the "
                         f"sig_* attributes give {want_id!r}")
    if spec.kind == "veg":
        for g, s in (("grid_itot", "sig_itot"), ("grid_jtot", "sig_jtot"),
                     ("grid_ktot", "sig_ktot")):
            if attrs[g] != attrs[s]:
                raise ValueError(f"attribute {g!r} = {attrs[g]} differs from {s} = {attrs[s]}")
        for g, n, l in (("grid_dx", "sig_itot", "sig_xlen"), ("grid_dy", "sig_jtot", "sig_ylen")):
            if not np.isclose(attrs[g], attrs[l] / attrs[n], rtol=1e-12, atol=0.0):
                raise ValueError(f"attribute {g!r} = {attrs[g]} differs from {l}/{n} = "
                                 f"{attrs[l] / attrs[n]}")
    if attrs["udales_input_format"] != FORMAT_VERSION:
        raise ValueError(f"udales_input_format must be {FORMAT_VERSION}")
    if attrs["udales_input_kind"] != spec.kind:
        raise ValueError(f"udales_input_kind must be {spec.kind!r}")
    return attrs


def _ancestors(path):
    parts = path.strip("/").split("/") if path != "/" else []
    return ["/" + "/".join(parts[:i]) for i in range(1, len(parts) + 1)]


_EXACT = float(2 ** 53)


def _check_int_cols(path, v, a):
    for c in v.int_cols:
        col = a[:, c]
        if not (np.isfinite(col).all() and (col == np.floor(col)).all()
                and (np.abs(col) < _EXACT).all()):
            raise ValueError(f"variable {v.name!r} in {path!r}: column {c + 1} must hold "
                             f"integers with abs < 2**53 (stored exactly as doubles)")


def pack_sections(ids, areas, bndids, dist):
    """The ``(n, 4)`` double ``sections`` array from the parsed columns (int32 ids, f8 reals)."""
    out = np.empty((len(ids), 4), np.float64)
    out[:, 0], out[:, 1], out[:, 2], out[:, 3] = ids, areas, bndids, dist
    return out


def unpack_sections(sections):
    """Inverse of :func:`pack_sections`: ``(ids int32, areas f8, bndids int32, dist f8)``."""
    return (sections[:, 0].astype(np.int32), sections[:, 1].copy(),
            sections[:, 2].astype(np.int32), sections[:, 3].copy())


def _validate(spec, data, attrs, partial=False):
    """Return ({root dim: length}, {group path: {dim: length}}) after checking.

    ``partial`` allows required groups to be absent (a file built group by group).
    """
    by_path = {g.path: g for g in spec.groups}
    for path in data:
        if path not in by_path:
            raise ValueError(f"unknown group {path!r} for kind {spec.kind!r}")
    for g in spec.groups:
        if not g.optional and g.path not in data and not partial:
            raise ValueError(f"required group {g.path!r} is missing")
    if not data:
        raise ValueError(f"kind {spec.kind!r} needs at least one group")

    root = {}
    if "ijk" in spec.root_dims:
        root["ijk"] = 3
    if "nsec" in spec.root_dims:
        root["nsec"] = 4
    if "zt" in spec.root_dims:
        root["zt"] = int(attrs["sig_ktot"])
    lengths = {}
    for path, vs in data.items():
        g = by_path[path]
        scope_dims = set(g.dims)
        for anc in _ancestors(path)[:-1]:
            if anc in by_path:
                scope_dims |= set(by_path[anc].dims)
        if not vs:
            raise ValueError(f"group {path!r} is empty (no variables); leave it out instead")
        for name in vs:
            if name not in {v.name for v in g.vars}:
                raise ValueError(f"unknown variable {name!r} in group {path!r}")
        opt = [v.name for v in g.vars if v.optional]
        present_opt = [n for n in opt if n in vs]
        if g.var_rule == "all_or_none" and present_opt and len(present_opt) != len(opt):
            raise ValueError(f"group {path!r}: optional variables are all-or-none; "
                             f"missing {[n for n in opt if n not in vs]}")
        if g.var_rule == "at_least_one" and opt and not present_opt:
            raise ValueError(f"group {path!r}: at least one of {opt} is required")
        local = {}
        for v in g.vars:
            if v.name not in vs:
                if not v.optional:
                    raise ValueError(f"required variable {v.name!r} missing in group {path!r}")
                continue
            a = vs[v.name]
            if not isinstance(a, np.ndarray) or a.ndim == 0:
                raise ValueError(f"variable {v.name!r} in {path!r}: must be a numpy array "
                                 f"with dims {v.dims}, got {type(a).__name__}"
                                 f"{' (0-d)' if isinstance(a, np.ndarray) else ''}")
            if a.dtype != np.dtype(v.dtype):
                raise ValueError(f"variable {v.name!r} in {path!r}: dtype must be "
                                 f"{np.dtype(v.dtype)}, got {a.dtype}")
            if a.ndim != len(v.dims):
                raise ValueError(f"variable {v.name!r} in {path!r}: expected dims {v.dims}, "
                                 f"got shape {a.shape}")
            for d, n in zip(v.dims, a.shape):
                if d in spec.root_dims:
                    scope = root
                elif d in scope_dims:
                    scope = local
                else:
                    raise ValueError(f"variable {v.name!r} in {path!r}: dimension {d!r} is "
                                     f"not defined for the group")
                if d not in scope:
                    scope[d] = n
                elif scope[d] != n:
                    what = {"ijk": "must be 3", "nsec": "must be 4",
                            "zt": "must equal sig_ktot"}.get(
                        d, "must match the other variables")
                    raise ValueError(f"variable {v.name!r} in {path!r}: dimension {d!r} has "
                                     f"length {n}, {what} ({scope[d]})")
            if v.int_cols:
                _check_int_cols(path, v, a)
        if path == "/init":
            nsv = int(attrs["sig_nsv"])
            if nsv > 0 and "sv" not in vs and not partial:
                raise ValueError(f"variable 'sv' in '/init' is required when "
                                 f"sig_nsv={nsv} > 0")
            if nsv == 0 and "sv" in vs:
                raise ValueError("variable 'sv' in '/init' must be absent when sig_nsv=0")
            if nsv > 0 and "sv" in vs and local["nsv"] != nsv:
                raise ValueError(f"variable 'sv' in '/init': nsv={local['nsv']} differs "
                                 f"from sig_nsv={nsv}")
        lengths[path] = local
    return root, lengths


def _group(ds, path):
    grp = ds
    if path != "/":
        for part in path.strip("/").split("/"):
            grp = grp.groups[part] if part in grp.groups else grp.createGroup(part)
    return grp


def check_input(kind, data, attrs, partial=False):
    """Run the writer's validation without writing; raises ``ValueError``."""
    spec = _spec(kind)
    _validate(spec, data, _check_attrs(spec, attrs), partial)


def write_input_file(path, kind, data, attrs, partial=False, commit=True):
    """Validate ``data``/``attrs`` against ``FILES[kind]`` and write ``path`` atomically.

    The file gets the mode a plainly created file would (0666 & ~umask).  With
    ``partial=True`` required groups may be absent: files are filled group by group by
    several writers and only the solver insists on completeness.  With ``commit=False``
    the finished temporary file (same directory) is returned instead of being moved to
    ``path``: the caller verifies it and calls :func:`commit_input_file`, or removes it.
    """
    spec = _spec(kind)
    attrs = _check_attrs(spec, attrs)
    root_len, group_len = _validate(spec, data, attrs, partial)
    by_path = {g.path: g for g in spec.groups}

    d = os.path.dirname(os.path.abspath(path))
    tmp = os.path.join(d, f".{os.path.basename(path)}.{os.getpid()}.{secrets.token_hex(4)}.tmp")
    os.close(os.open(tmp, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666))
    try:
        with netCDF4.Dataset(tmp, "w", format="NETCDF4") as ds:
            for k, v in attrs.items():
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
                    for k, val in v.attrs:
                        var.setncattr(k, val)
                    if arr.size:
                        var[...] = arr
        if commit:
            os.replace(tmp, path)
            return None
        return tmp
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def _sig_differences(spec, file_attrs, attrs):
    """Names (with both values) of the ``sig_*`` / component attributes that differ."""
    out = []
    for k in tuple(spec.sig_items) + tuple(a for a in spec.attrs if a == "component_signature_id"):
        have = file_attrs.get(k)
        if have is None or have != attrs[k]:
            out.append(f"{k}: file {have!r}, new {attrs[k]!r}")
    return out


def _same_content(want, got):
    """First difference between two ``{group: {variable: array}}`` dicts, else ``None``."""
    if set(want) != set(got):
        return f"groups {sorted(got)} differ from {sorted(want)}"
    for g, vs in want.items():
        if set(vs) != set(got[g]):
            return f"variables of {g}: {sorted(got[g])} differ from {sorted(vs)}"
        for name, a in vs.items():
            b = got[g][name]
            if a.dtype != b.dtype or a.shape != b.shape or not np.array_equal(a, b):
                return f"{g}/{name} differs from what was to be written"
    return None


def update_input_file(path, kind, groups, attrs):
    """Replace the given ``groups`` of the ``kind`` file ``path``, keeping all its other groups.

    ``attrs`` are the complete global attributes of the file as it will be (the ``sig_*``
    items and the other attributes ``FILES[kind]`` requires; ``signature_id`` is derived).
    An existing file must be of the same kind and carry the same signature (and, for a
    forcing file, the same ``component_signature_id``); otherwise ``ValueError`` names the
    differing items and says to delete the file or rerun the preprocessing, as the groups
    it keeps would no longer belong to the new signature.  Required groups may be absent
    (files are filled group by group; the solver checks completeness).  The whole file is
    validated, written to a temporary in the same directory, read back and compared, then
    moved into place with ``os.replace``; the existing file is never appended to.
    """
    spec = _spec(kind)
    attrs = _check_attrs(spec, attrs)
    merged = dict(groups)
    mode = None
    if os.path.exists(path):
        ekind, edata, eattrs = read_input_file(path)
        if ekind != kind:
            raise ValueError(f"{path}: holds kind {ekind!r}, expected {kind!r}")
        diffs = _sig_differences(spec, eattrs, attrs)
        if diffs:
            raise ValueError(f"{path}: its signature differs from the new one "
                             f"({'; '.join(diffs)}); delete {os.path.basename(path)} or rerun "
                             f"the preprocessing (UDPrep.run_all) to rebuild it")
        merged = {**edata, **groups}
        mode = os.stat(path).st_mode & 0o7777
    tmp = write_input_file(path, kind, merged, attrs, partial=True, commit=False)
    try:
        if mode is not None:
            os.chmod(tmp, mode)
        bad = _same_content(merged, read_input_file(tmp)[1])
        if bad:
            raise ValueError(f"{path}: verification of the new file failed: {bad}; "
                             f"nothing was written")
        commit_input_file(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def commit_input_file(tmp, path):
    """Atomically move a file made by ``write_input_file(..., commit=False)`` to ``path``."""
    os.replace(tmp, path)


def _walk(grp, path, out):
    vars_ = {}
    for name, var in grp.variables.items():
        var.set_auto_maskandscale(False)
        vars_[name] = np.array(var[...]) if var.size else np.zeros(var.shape, var.dtype)
    if vars_:
        out[path] = vars_
    for name, sub in grp.groups.items():
        _walk(sub, path.rstrip("/") + "/" + name, out)


def read_input_file(path, validate=True):
    """Return ``(kind, data, attrs)``; data arrays keep their stored f8/i4 dtype.

    ``validate`` applies the writer's checks to the ``sig_*``, ``signature_id`` and
    ``component_signature_id`` attributes found on disk (``sig_nsv >= 0``,
    ``sig_itot/jtot/ktot >= 1``, finite lengths, 64 lowercase hex ids) and raises
    ``ValueError`` naming the file and attribute.
    """
    with open(path, "rb"):  # raises the genuine FileNotFoundError / PermissionError
        pass
    try:
        ds = netCDF4.Dataset(path, "r")
    except OSError as e:
        raise ValueError(f"{path}: not a uDALES input file ({e})") from e
    with ds:
        attrs = {k: ds.getncattr(k) for k in ds.ncattrs()}
        kind = attrs.get("udales_input_kind")
        if kind is None:
            raise ValueError(f"{path}: not a uDALES input file "
                             f"(no udales_input_kind attribute)")
        if kind not in FILES:
            raise ValueError(f"{path}: unknown udales_input_kind {kind!r}")
        if attrs.get("udales_input_format") != FORMAT_VERSION:
            raise ValueError(f"{path}: unsupported udales_input_format "
                             f"{attrs.get('udales_input_format')!r}")
        if validate:
            ids = ("signature_id", "component_signature_id")
            for name in sorted(k for k in attrs
                               if (k.startswith("sig_") or k in ids) and k in ATTR_TYPES):
                try:
                    _coerce_attr(name, attrs[name])
                except ValueError as e:
                    raise ValueError(f"{path}: {e}") from e
        data = {}
        _walk(ds, "/", data)
    return kind, data, attrs


def check_nvegpts(forcing_n, forcing_name, veg_n, veg_name):
    """Raise ``ValueError`` naming both files when the vegetation point counts differ.

    ``forcing_n`` is ``nvegpts`` of ``veg_forcing.nc.inp``, ``veg_n`` that of ``veg.nc.inp``;
    ``None`` means the file does not exist or does not hold the dimension: nothing to check.
    """
    if forcing_n is not None and veg_n is not None and int(forcing_n) != int(veg_n):
        raise ValueError(f"nvegpts differs: {forcing_name} has nvegpts = {forcing_n}, "
                         f"{veg_name} has nvegpts = {veg_n}")


def input_dim(path, group, dim):
    """Length of dimension ``dim`` created in ``group`` of ``path``, or ``None``."""
    with netCDF4.Dataset(path, "r") as ds:
        grp = ds
        for part in group.strip("/").split("/") if group != "/" else []:
            if part not in grp.groups:
                return None
            grp = grp.groups[part]
        return len(grp.dimensions[dim]) if dim in grp.dimensions else None


def check_nvegpts_files(veg_forcing_path, veg_path):
    """:func:`check_nvegpts` on ``veg_forcing.nc.inp`` and ``veg.nc.inp`` on disk."""
    check_nvegpts(input_dim(veg_forcing_path, "/", "nvegpts"), veg_forcing_path,
                  input_dim(veg_path, "/", "nvegpts"), veg_path)


def check_zt(forcing_n, forcing_name, component_n, component_name):
    """Raise ``ValueError`` naming both files when their ``zt`` dimensions differ."""
    if forcing_n is not None and component_n is not None and int(forcing_n) != int(component_n):
        raise ValueError(f"zt differs: {forcing_name} has zt = {forcing_n}, "
                         f"{component_name} has zt = {component_n}")


def check_zt_files(forcing_path, component_path):
    """:func:`check_zt` on a forcing file and the udales file it drives."""
    check_zt(input_dim(forcing_path, "/", "zt"), forcing_path,
             input_dim(component_path, "/", "zt"), component_path)


def check_component_signature(forcing_path, component_path):
    """The forcing file's ``component_signature_id`` must be the component's ``signature_id``."""
    with netCDF4.Dataset(forcing_path, "r") as f, netCDF4.Dataset(component_path, "r") as c:
        want = f.getncattr("component_signature_id") if "component_signature_id" in f.ncattrs() \
            else None
        have = c.getncattr("signature_id") if "signature_id" in c.ncattrs() else None
    if want != have:
        raise ValueError(f"{forcing_path}: component_signature_id {want!r} does not match "
                         f"signature_id {have!r} of {component_path}")
