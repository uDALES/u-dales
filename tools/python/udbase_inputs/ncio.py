"""Write and read the NetCDF-4 solver input files described in ``schema.py``."""
from __future__ import annotations

import os
import re
import secrets

import netCDF4
import numpy as np

from .schema import ATTR_TYPES, FILES, FORMAT_VERSION, group_path, signature_id, var_name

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
    if name in ("signature_id", "component_signature_id", "geometry_signature_id") and not (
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


def pack_names(names) -> np.ndarray:
    """Pack an iterable of ASCII strings into a 2-D ``|S1`` NUL-padded array."""
    items = list(names)
    for s in items:
        if not isinstance(s, str) or not s.isascii():
            raise ValueError(f"char array entry must be an ASCII str, got {s!r}")
    width = max(1, max((len(s) for s in items), default=1))
    out = np.zeros((len(items), width), dtype="S1")
    for i, s in enumerate(items):
        if s:
            out[i, :len(s)] = np.frombuffer(s.encode("ascii"), dtype="S1")
    return out


def unpack_names(arr) -> list[str]:
    """Inverse of :func:`pack_names`: decode a 2-D ``|S1`` char array to ASCII strings."""
    arr = np.asarray(arr)
    if arr.ndim != 2 or arr.dtype != np.dtype("S1"):
        raise ValueError(f"expected 2-D '|S1' array, got shape {arr.shape}, dtype {arr.dtype}")
    out = []
    for i in range(arr.shape[0]):
        raw = arr[i].tobytes().rstrip(b"\x00")
        try:
            out.append(raw.decode("ascii"))
        except UnicodeDecodeError as e:
            raise ValueError(f"non-ASCII bytes in char array row {i}") from e
    return out


def _check_csr_offset(path, name, off, total, expected_n=None):
    """Validate 0-based CSR offset invariants: start 0, monotonic non-decreasing, end == total."""
    if off.ndim != 1 or len(off) == 0:
        raise ValueError(f"variable {name!r} in {path!r}: CSR offset must be a non-empty 1-D array")
    if expected_n is not None and len(off) != expected_n + 1:
        raise ValueError(f"variable {name!r} in {path!r}: length {len(off)} must equal "
                         f"{expected_n} + 1")
    if int(off[0]) != 0:
        raise ValueError(f"variable {name!r} in {path!r}: CSR offset must start at 0, "
                         f"got {int(off[0])}")
    if len(off) > 1 and (np.diff(off) < 0).any():
        raise ValueError(f"variable {name!r} in {path!r}: CSR offset must be monotonic "
                         f"non-decreasing")
    if int(off[-1]) != int(total):
        raise ValueError(f"variable {name!r} in {path!r}: CSR offset ends at {int(off[-1])}, "
                         f"expected {int(total)}")


def _validate(spec, data, attrs, partial=False, allow_missing_sv=False):
    """Return ({root dim: length}, {group path: {dim: length}}) after checking.

    ``partial`` allows required groups to be absent (a file built group by group);
    ``allow_missing_sv`` lets ``/init`` lack ``sv`` although ``sig_nsv > 0`` (the scalar
    profiles are written by their own stage).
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

    fixed = dict(spec.fixed_dims)
    root = {d: fixed[d] for d in spec.root_dims if d in fixed}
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
        local = {d: fixed[d] for d in g.dims if d in fixed}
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
            if a.dtype.kind == "f" and not np.isfinite(a).all():
                bad = a[~np.isfinite(a)].reshape(-1)[0]
                raise ValueError(f"variable {v.name!r} in {path!r}: non-finite value "
                                 f"{float(bad)!r}; the inputs must hold finite numbers")
            if a.dtype == np.dtype("S1") and a.size > 0:
                raw = np.frombuffer(a.tobytes(), dtype=np.uint8)
                if (raw >= 128).any():
                    raise ValueError(f"variable {v.name!r} in {path!r}: must contain ASCII "
                                     f"bytes (< 128)")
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
                    what = (f"must be {fixed[d]}" if d in fixed
                            else "must equal sig_ktot" if d == "zt"
                            else "must match the other variables")
                    raise ValueError(f"variable {v.name!r} in {path!r}: dimension {d!r} has "
                                     f"length {n}, {what} ({scope[d]})")
            if v.int_cols:
                _check_int_cols(path, v, a)
        if spec.kind == "udales" and path == group_path("udales", "init"):
            sv_name = var_name("udales", "init", "sv")
            nsv = int(attrs["sig_nsv"])
            if nsv > 0 and sv_name not in vs and not allow_missing_sv:
                raise ValueError(f"variable {sv_name!r} in {path!r} is required when "
                                 f"sig_nsv={nsv} > 0")
            if nsv == 0 and sv_name in vs:
                raise ValueError(f"variable {sv_name!r} in {path!r} must be absent when sig_nsv=0")
            if nsv > 0 and sv_name in vs and local["nsv"] != nsv:
                raise ValueError(f"variable {sv_name!r} in {path!r}: nsv={local['nsv']} differs "
                                 f"from sig_nsv={nsv}")
        if spec.kind == "seb" and path == group_path("seb", "materials"):
            v_matlyr = var_name("seb", "materials", "matlyr_offset")
            v_matnode = var_name("seb", "materials", "matnode_offset")
            v_nlayers = var_name("seb", "materials", "nlayers")
            v_facd = var_name("seb", "materials", "facd")
            v_fackappa = var_name("seb", "materials", "fackappa")
            n_mat = len(vs[v_nlayers])
            _check_csr_offset(path, v_matlyr, vs[v_matlyr], len(vs[v_facd]), expected_n=n_mat)
            _check_csr_offset(path, v_matnode, vs[v_matnode], len(vs[v_fackappa]), expected_n=n_mat)
            nl = vs[v_nlayers]
            if (nl < 1).any():
                raise ValueError(f"variable {v_nlayers!r} in {path!r}: nlayers must be >= 1")
            if not np.array_equal(np.diff(vs[v_matlyr]), nl):
                raise ValueError(f"variable {v_matlyr!r} in {path!r}: differences must equal "
                                 f"{v_nlayers!r}")
            if not np.array_equal(np.diff(vs[v_matnode]), nl + 1):
                raise ValueError(f"variable {v_matnode!r} in {path!r}: differences must equal "
                                 f"{v_nlayers!r} + 1")
        if spec.kind == "seb" and path == group_path("seb", "init"):
            v_facnode = var_name("seb", "init", "facnode_offset")
            v_facT = var_name("seb", "init", "facT")
            _check_csr_offset(path, v_facnode, vs[v_facnode], len(vs[v_facT]))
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


def _resolve_group_attrs(spec, data, attrs, group_attrs):
    """Validate and return ``{gpath: {att: coerced_value}}`` for groups in ``data``."""
    by_path = {g.path: g for g in spec.groups}
    supplied = group_attrs or {}
    out = {}
    for gpath in data:
        gspec = by_path[gpath]
        if not gspec.group_attrs:
            continue
        g_in = supplied.get(gpath, {})
        g_out = {}
        for gatt in gspec.group_attrs:
            if gatt == "geometry_signature_id" and gatt not in g_in:
                val = attrs["signature_id"]
            elif gatt in g_in:
                val = g_in[gatt]
            else:
                raise ValueError(
                    f"group {gpath!r} is missing required group attribute {gatt!r}"
                )
            g_out[gatt] = _coerce_attr(gatt, val)
        out[gpath] = g_out
    return out


def write_input_file(path, kind, data, attrs, partial=False, commit=True,
                     allow_missing_sv=False, group_attrs=None):
    """Validate ``data``/``attrs`` against ``FILES[kind]`` and write ``path`` atomically.

    The file gets the mode a plainly created file would (0666 & ~umask).  With
    ``partial=True`` required groups may be absent: files are filled group by group by
    several writers and only the solver insists on completeness.  With ``commit=False``
    the finished temporary file (same directory) is returned instead of being moved to
    ``path``: the caller verifies it and calls :func:`commit_input_file`, or removes it.
    """
    spec = _spec(kind)
    attrs = _check_attrs(spec, attrs)
    root_len, group_len = _validate(spec, data, attrs, partial, allow_missing_sv)
    resolved_gattrs = _resolve_group_attrs(spec, data, attrs, group_attrs)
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
                gspec = by_path[gpath]
                for gatt, gval in resolved_gattrs.get(gpath, {}).items():
                    grp.setncattr(gatt, gval)
                for dim, n in group_len[gpath].items():
                    grp.createDimension(dim, n)
                known = {v.name: v for v in gspec.vars}
                for name, arr in vs.items():
                    v = known[name]
                    vkwargs = ({"zlib": True, "complevel": 4, "shuffle": True}
                               if (v.zlib and arr.size > 0) else {})
                    var = grp.createVariable(name, v.dtype, v.dims, **vkwargs)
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


def _py(v):
    """A plain Python value for messages (not ``np.float64(...)``)."""
    return v.item() if hasattr(v, "item") else v


def _sig_differences(spec, file_attrs, attrs):
    """Names (with both values) of the ``sig_*`` / component attributes that differ."""
    out = []
    for k in tuple(spec.sig_items) + tuple(a for a in spec.attrs if a == "component_signature_id"):
        have = file_attrs.get(k)
        if have is None or have != attrs[k]:
            out.append(f"{k}: file {_py(have)!r}, new {_py(attrs[k])!r}")
    return out


def update_input_file(path, kind, groups, attrs, group_attrs=None):
    """Replace the given ``groups`` of the ``kind`` file ``path``, keeping all its other groups.

    ``attrs`` are the complete global attributes of the file as it will be (the ``sig_*``
    items and the other attributes ``FILES[kind]`` requires; ``signature_id`` is derived).
    An existing file must be of the same kind and carry the same signature (and, for a
    forcing file, the same ``component_signature_id``); otherwise ``ValueError`` names the
    differing items and says to delete the file or rerun the preprocessing, as the groups
    it keeps would no longer belong to the new signature.  Required groups may be absent
    and ``/init`` may lack ``sv`` (files are filled group by group; the solver checks
    completeness).  The whole file is validated, written to a temporary in the same
    directory, read back and compared (``convert._verify``), then moved into place with
    ``os.replace``; the existing file is never appended to.
    """
    from .convert import _verify   # convert imports this module
    spec = _spec(kind)
    attrs = _check_attrs(spec, attrs)
    merged = dict(groups)
    merged_gattrs = {g: dict(v) for g, v in (group_attrs or {}).items()}
    mode = None
    if os.path.exists(path):
        ekind, edata, eattrs, egattrs = read_input_file(path, return_group_attrs=True)
        if ekind != kind:
            raise ValueError(f"{path}: holds kind {ekind!r}, expected {kind!r}")
        diffs = _sig_differences(spec, eattrs, attrs)
        if diffs:
            raise ValueError(f"{path}: its signature differs from the new one "
                             f"({'; '.join(diffs)}); delete {os.path.basename(path)} or rerun "
                             f"the preprocessing (UDPrep.run_all) to rebuild it")
        merged = {**edata, **groups}
        for gpath, ga in egattrs.items():
            if gpath not in groups and gpath in merged:
                merged_gattrs.setdefault(gpath, dict(ga))
        mode = os.stat(path).st_mode & 0o7777
    tmp = write_input_file(path, kind, merged, attrs, partial=True, commit=False,
                           allow_missing_sv=True, group_attrs=merged_gattrs)
    try:
        if mode is not None:
            os.chmod(tmp, mode)
        bad = _verify(tmp, kind, merged, attrs, group_attrs=merged_gattrs)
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


def _walk(grp, path, out, group_attrs_out=None):
    vars_ = {}
    for name, var in grp.variables.items():
        var.set_auto_maskandscale(False)
        if hasattr(var, "set_auto_chartostring"):
            var.set_auto_chartostring(False)
        vars_[name] = np.array(var[...]) if var.size else np.zeros(var.shape, var.dtype)
    if vars_:
        out[path] = vars_
        if group_attrs_out is not None and path != "/":
            group_attrs_out[path] = {k: grp.getncattr(k) for k in grp.ncattrs()}
    for name, sub in grp.groups.items():
        _walk(sub, path.rstrip("/") + "/" + name, out, group_attrs_out)


def read_group_attrs(path):
    """Return ``{group_path: {attr_name: value}}`` for every non-root group in ``path``."""
    out = {}
    with netCDF4.Dataset(path, "r") as ds:
        def _visit(grp, gpath):
            if gpath != "/":
                out[gpath] = {k: grp.getncattr(k) for k in grp.ncattrs()}
            for name, sub in grp.groups.items():
                _visit(sub, gpath.rstrip("/") + "/" + name)
        _visit(ds, "/")
    return out


def read_input_file(path, validate=True, return_group_attrs=False):
    """Return ``(kind, data, attrs)``; data arrays keep their stored f8/i4/S1 dtype.

    ``validate`` applies the writer's checks to the ``sig_*``, ``signature_id``,
    ``component_signature_id``, and required group attributes (e.g.
    ``geometry_signature_id``) found on disk and raises ``ValueError`` naming the file
    and attribute.  ``signature_id`` (and, for a forcing file,
    ``component_signature_id``) must be present.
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
            required = ("signature_id",) + (
                ("component_signature_id",) if "component_signature_id" in FILES[kind].attrs
                else ())
            for name in required:
                if name not in attrs:
                    raise ValueError(f"{path}: required attribute {name!r} is missing "
                                     f"(the file was not written by udprep / udbase)")
            for name in sorted(k for k in attrs
                               if (k.startswith("sig_") or k in ids) and k in ATTR_TYPES):
                try:
                    _coerce_attr(name, attrs[name])
                except ValueError as e:
                    raise ValueError(f"{path}: {e}") from e
        data = {}
        gattrs = {}
        _walk(ds, "/", data, gattrs)
        if validate:
            by_path = {g.path: g for g in FILES[kind].groups}
            for gpath in data:
                gspec = by_path.get(gpath)
                if gspec is None or not gspec.group_attrs:
                    continue
                present = gattrs.get(gpath, {})
                for gatt in gspec.group_attrs:
                    if gatt not in present:
                        raise ValueError(
                            f"{path}: group {gpath!r} is missing required attribute {gatt!r}")
                    try:
                        _coerce_attr(gatt, present[gatt])
                    except ValueError as e:
                        raise ValueError(f"{path}: group {gpath!r}: {e}") from e
                    if gatt == "geometry_signature_id" and present[gatt] != attrs["signature_id"]:
                        raise ValueError(
                            f"{path}: group {gpath!r} attribute {gatt!r} = {present[gatt]!r} "
                            f"differs from file signature_id {attrs['signature_id']!r}")
    if return_group_attrs:
        return kind, data, attrs, gattrs
    return kind, data, attrs


def check_nfcts(n_a, name_a, n_b, name_b):
    """Raise ``ValueError`` naming both files when their facet counts differ."""
    if n_a is not None and n_b is not None and int(n_a) != int(n_b):
        raise ValueError(f"nfcts differs: {name_a} has nfcts = {n_a}, "
                         f"{name_b} has nfcts = {n_b}")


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


def check_zt(forcing_n, forcing_name, component_n, component_name):
    """Raise ``ValueError`` naming both files when their ``zt`` dimensions differ."""
    if forcing_n is not None and component_n is not None and int(forcing_n) != int(component_n):
        raise ValueError(f"zt differs: {forcing_name} has zt = {forcing_n}, "
                         f"{component_name} has zt = {component_n}")
