import os
import tempfile
import unittest
from unittest import mock

import numpy as np

from udbase_inputs.ncio import pack_names, read_input_file, unpack_names, write_input_file
from udbase_inputs.schema import (
    ATTR_TYPES,
    FILES,
    FORMAT_VERSION,
    file_name,
    group_path,
    schema_fortran_module,
    schema_markdown,
    var_name,
)

NZ = 4


def _attrs(kind="udales", **extra):
    a = {"sig_itot": 8, "sig_jtot": 8, "sig_ktot": NZ, "sig_xlen": 8.0, "sig_ylen": 8.0,
         "source_files": "[]", "created_by": "test"}
    if kind == "udales":
        a.update(sig_nsv=2, sig_libm=1, sig_geometry_file="", sig_geometry_sha256="")
    if kind in ("geometry", "seb"):
        a.update(sig_geometry_file="", sig_geometry_sha256="")
    if kind == "veg":
        a.update(sig_tree_source="", sig_tree_source_sha256="", grid_itot=8, grid_jtot=8,
                 grid_ktot=NZ, grid_dx=1.0, grid_dy=1.0)
    if kind in ("udales_forcing", "veg_forcing", "seb_forcing"):
        a["component_signature_id"] = "0" * 64
    a.update(extra)
    return a


def _zt(seed=0.0):
    return np.arange(NZ, dtype="f8") + seed


def _udales():
    prof = {n: _zt(i) for i, n in enumerate(["zt", "thl", "qt", "u", "v", "tke"])}
    prof["sv"] = np.arange(2 * NZ, dtype="f8").reshape(2, NZ) * 0.1
    ibm = {"solid": np.zeros((0, 3), "i4"),
           "boundary": np.array([[1, 2, 3], [4, 5, 6]], "i4"),
           "sections": np.array([[1, 0.1, 1, 0.01], [2, 0.2, 1, 0.02], [3, 0.3, 2, 0.03]])}
    return {"/init": prof, "/ibm/u": ibm}


def _forcing():
    ls = {n: (_zt(i))[None, :] for i, n in enumerate(
        ["ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar"])}
    ls["time_largescale"] = np.zeros(1)
    return {"/largescale": ls,
            "/surf": {n: np.zeros(2) for n in ("time_surf", "bctfxm", "bctfxp", "bctfym",
                                                "bctfyp", "bctfz")},
            "/nudge": {"time_nudge": np.zeros(3),
                       **{n: np.zeros((3, NZ)) for n in ("thl", "qt", "u", "v")}}}


def _vegd(n):
    d = {"i": np.ones(n, "i4"), "j": np.ones(n, "i4"), "k": np.ones(n, "i4"),
         "id": np.arange(n, dtype="i4"), "zt": _zt(0.5)}
    d.update({x: np.full(n, 0.5) for x in ("lad", "cd", "ud", "dec", "lsize", "r_s")})
    return {"/": d}


def _geometry(nfcts=3, nnz=2):
    g_fac = group_path("geometry", "facets")
    g_vf = group_path("geometry", "viewfactors")
    fac = {
        var_name("geometry", "facets", "facets"): np.arange(1, nfcts + 1, dtype="i4"),
        var_name("geometry", "facets", "facnorm"): np.tile([0.0, 0.0, 1.0], (nfcts, 1)),
        var_name("geometry", "facets", "faca"): np.full(nfcts, 2.5, dtype="f8"),
        var_name("geometry", "facets", "svf"): np.full(nfcts, 0.8, dtype="f8"),
    }
    vf = {
        var_name("geometry", "viewfactors", "vf_row"): np.arange(1, nnz + 1, dtype="i4"),
        var_name("geometry", "viewfactors", "vf_col"): np.arange(1, nnz + 1, dtype="i4"),
        var_name("geometry", "viewfactors", "vf"): np.full(nnz, 0.25, dtype="f8"),
    }
    return {g_fac: fac, g_vf: vf}


def _seb(nfcts=3):
    g_mat = group_path("seb", "materials")
    g_init = group_path("seb", "init")
    v = lambda vid: var_name("seb", "materials", vid)  # noqa: E731
    nlayers = np.array([2, 3], dtype="i4")
    mat = {
        v("material_id"): np.array([-1, 1], dtype="i4"),
        v("material_name"): pack_names(["asphalt", "concrete"]),
        v("faclGR"): np.array([0, 1], dtype="i4"),
        v("facz0"): np.array([0.05, 0.05], dtype="f8"),
        v("facz0h"): np.array([0.00035, 0.00035], dtype="f8"),
        v("facalb"): np.array([0.5, 0.3], dtype="f8"),
        v("facem"): np.array([0.85, 0.90], dtype="f8"),
        v("nlayers"): nlayers,
        v("matlyr_offset"): np.array([0, 2, 5], dtype="i4"),
        v("matnode_offset"): np.array([0, 3, 7], dtype="i4"),
        v("facd"): np.array([0.1, 0.2, 0.1, 0.1, 0.1], dtype="f8"),
        v("faccp"): np.full(5, 2.0e6, dtype="f8"),
        v("faclam"): np.full(5, 0.8, dtype="f8"),
        v("fackappa"): np.full(7, 0.4e-6, dtype="f8"),
    }
    init = {
        var_name("seb", "init", "facnode_offset"): np.arange(nfcts + 1, dtype="i4") * np.int32(3),
        var_name("seb", "init", "facT"): np.full(nfcts * 3, 290.0, dtype="f8"),
    }
    return {g_mat: mat, g_init: init}


def _seb_forcing(nfcts=3, nt_sw=2, nt_lw=3):
    g_sw = group_path("seb_forcing", "sw")
    g_lw = group_path("seb_forcing", "lw")
    return {
        g_sw: {
            var_name("seb_forcing", "sw", "time_sw"): np.arange(nt_sw, dtype="f8") * 60.0,
            var_name("seb_forcing", "sw", "netsw"): np.arange(nt_sw * nfcts, dtype="f8").reshape(nt_sw, nfcts),
        },
        g_lw: {
            var_name("seb_forcing", "lw", "time_lw"): np.arange(nt_lw, dtype="f8") * 3600.0,
            var_name("seb_forcing", "lw", "skyLW"): np.full(nt_lw, 310.0, dtype="f8"),
        },
    }


class TestNcio(unittest.TestCase):
    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.addCleanup(self._td.cleanup)
        self.dir = self._td.name
        self.path = os.path.join(self.dir, "x.nc.inp.001")

    def _bytes(self):
        with open(self.path, "rb") as f:
            return f.read()

    def assertRoundTrip(self, kind, data):
        write_input_file(self.path, kind, data, _attrs(kind))
        k, got, attrs = read_input_file(self.path)
        self.assertEqual(k, kind)
        self.assertEqual(set(got), set(data))
        for g, vs in data.items():
            self.assertEqual(set(got[g]), set(vs))
            for n, a in vs.items():
                self.assertEqual(got[g][n].dtype, a.dtype, n)
                self.assertEqual(got[g][n].shape, a.shape, n)
                np.testing.assert_array_equal(got[g][n], a)
        return attrs

    def test_file_name(self):
        self.assertEqual(file_name("udales", "101"), "udales.nc.inp.101")
        self.assertEqual(file_name("udales_forcing", "7"), "udales_forcing.nc.inp.7")

    def test_udales_roundtrip_with_zero_length(self):
        attrs = self.assertRoundTrip("udales", _udales())
        self.assertEqual(attrs["sig_ktot"], NZ)
        self.assertEqual(attrs["sig_xlen"], 8.0)
        self.assertEqual(attrs["udales_input_kind"], "udales")
        k, got, _ = read_input_file(self.path)
        self.assertEqual(got["/ibm/u"]["solid"].shape, (0, 3))

    def test_exact_doubles(self):
        d = _udales()
        d["/init"]["thl"] = np.array([0.1, 1 / 3, 1e-300, 1.7976931348623157e308])
        write_input_file(self.path, "udales", d, _attrs())
        got = read_input_file(self.path)[1]
        self.assertEqual(got["/init"]["thl"].tolist(), d["/init"]["thl"].tolist())

    def test_forcing_roundtrip(self):
        self.assertRoundTrip("udales_forcing", _forcing())

    def test_veg_roundtrip(self):
        self.assertRoundTrip("veg", _vegd(3))

    def test_profiles_without_sv_and_without_ibm(self):
        d = _udales()
        del d["/init"]["sv"], d["/ibm/u"]
        a = _attrs()
        a["sig_nsv"] = 0
        write_input_file(self.path, "udales", d, a)
        self.assertNotIn("sv", read_input_file(self.path)[1]["/init"])

    def test_ibm_without_sections(self):
        d = _udales()
        d["/ibm/c"] = {"solid": np.zeros((0, 3), "i4")}
        self.assertRoundTrip("udales", d)

    def _fails(self, kind, data, attrs, text):
        with self.assertRaises(ValueError) as cm:
            write_input_file(self.path, kind, data, attrs)
        self.assertIn(text, str(cm.exception))
        self.assertEqual(os.listdir(self.dir), [])

    def test_missing_required_var(self):
        d = _udales()
        del d["/init"]["tke"]
        self._fails("udales", d, _attrs(), "tke")

    def test_missing_required_group(self):
        d = _udales()
        del d["/init"]
        self._fails("udales", d, _attrs(), "/init")

    def test_float32_rejected(self):
        d = _udales()
        d["/init"]["thl"] = d["/init"]["thl"].astype("f4")
        self._fails("udales", d, _attrs(), "thl")

    def test_int64_rejected(self):
        d = _udales()
        d["/ibm/u"]["solid"] = d["/ibm/u"]["solid"].astype("i8")
        self._fails("udales", d, _attrs(), "solid")

    def test_mismatched_shared_dim(self):
        d = _udales()
        d["/init"]["thl"] = np.zeros(NZ + 1)
        self._fails("udales", d, _attrs(), "thl")

    def test_mismatched_dim_within_group(self):
        d = _udales()
        d["/ibm/u"]["sections"] = np.zeros((2, 3))
        self._fails("udales", d, _attrs(), "nsec")

    def test_wrong_ijk_length(self):
        d = _udales()
        d["/ibm/u"]["solid"] = np.zeros((2, 4), "i4")
        self._fails("udales", d, _attrs(), "solid")

    def test_unknown_var_and_group(self):
        d = _udales()
        d["/init"]["bogus"] = np.zeros(NZ)
        self._fails("udales", d, _attrs(), "bogus")
        d = _udales()
        d["/nope"] = {}
        self._fails("udales", d, _attrs(), "/nope")

    def test_partial_optional_vars(self):
        d = _udales()
        del d["/ibm/u"]["sections"]
        self._fails("udales", d, _attrs(), "sections")

    def test_forcing_needs_a_group(self):
        self._fails("udales_forcing", {}, _attrs("udales_forcing"), "udales_forcing")

    def test_unknown_kind(self):
        self._fails("nope", {}, {}, "nope")

    def test_attrs_checked(self):
        a = _attrs()
        del a["sig_libm"]
        self._fails("udales", _udales(), a, "sig_libm")
        a = _attrs()
        del a["created_by"]
        self._fails("udales", _udales(), a, "created_by")
        a = _attrs()
        a["extra"] = 1
        self._fails("udales", _udales(), a, "extra")

    def test_failed_write_keeps_existing_file(self):
        write_input_file(self.path, "udales", _udales(), _attrs())
        before = self._bytes()
        d = _udales()
        d["/init"]["thl"] = d["/init"]["thl"].astype("f4")
        with self.assertRaises(ValueError):
            write_input_file(self.path, "udales", d, _attrs())
        self.assertEqual(self._bytes(), before)
        self.assertEqual(os.listdir(self.dir), ["x.nc.inp.001"])

    def test_temp_removed_on_late_error(self):
        with mock.patch("udbase_inputs.ncio.os.replace", side_effect=OSError("boom")):
            with self.assertRaises(OSError):
                write_input_file(self.path, "udales", _udales(), _attrs())
        self.assertEqual(os.listdir(self.dir), [])

    def test_file_mode_follows_umask(self):
        plain = os.path.join(self.dir, "plain")
        with open(plain, "w"):
            pass
        write_input_file(self.path, "udales", _udales(), _attrs())
        self.assertEqual(os.stat(self.path).st_mode & 0o777, os.stat(plain).st_mode & 0o777)

    def test_attribute_types_on_readback(self):
        a = _attrs()
        a["sig_xlen"] = 8  # int coerced to double
        write_input_file(self.path, "udales", _udales(), a)
        import netCDF4
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(ds.getncattr("sig_xlen").dtype, np.float64)
            self.assertEqual(ds.getncattr("sig_ktot").dtype, np.int32)
            self.assertEqual(ds.getncattr("udales_input_format").dtype, np.int32)
            self.assertIsInstance(ds.getncattr("created_by"), str)

    def test_attribute_type_rejections(self):
        for name, val in [("created_by", 5), ("created_by", "caf\u00e9"),
                          ("sig_itot", 1.5), ("sig_itot", "8"), ("sig_xlen", "8")]:
            a = _attrs()
            a[name] = val
            self._fails("udales", _udales(), a, name)

    def test_zt_must_match_sig_ktot(self):
        a = _attrs()
        a["sig_ktot"] = NZ + 1
        self._fails("udales", _udales(), a, "sig_ktot")

    def test_nsv_must_match_sig_nsv(self):
        a = _attrs()
        a["sig_nsv"] = 3
        self._fails("udales", _udales(), a, "sig_nsv")

    def test_sv_required_iff_nsv_positive(self):
        d = _udales()
        del d["/init"]["sv"]
        self._fails("udales", d, _attrs(), "sv")  # sig_nsv=2, no sv
        a = _attrs()
        a["sig_nsv"] = 0
        d = _udales()
        d["/init"]["sv"] = np.zeros((0, NZ))
        self._fails("udales", d, a, "sig_nsv")

    def test_bad_attribute_values(self):
        for name, val in [("sig_itot", True), ("sig_xlen", True), ("sig_itot", 2**40),
                          ("sig_ktot", -2**40), ("sig_xlen", float("nan")),
                          ("sig_ylen", float("inf"))]:
            a = _attrs()
            a[name] = val
            self._fails("udales", _udales(), a, name)

    def test_read_missing_and_text_file(self):
        with self.assertRaises(FileNotFoundError):
            read_input_file(os.path.join(self.dir, "nope"))
        with open(self.path, "w") as f:
            f.write("plain text")
        with self.assertRaises(ValueError) as cm:
            read_input_file(self.path)
        self.assertIn("not a uDALES input file", str(cm.exception))

    def test_count_attribute_ranges(self):
        for name, val in [("sig_nsv", -1), ("sig_itot", 0), ("sig_jtot", -3),
                          ("sig_ktot", 0), ("sig_xlen", 10**400)]:
            a = _attrs()
            a[name] = val
            self._fails("udales", _udales(), a, name)

    def test_negative_nsv_with_and_without_sv(self):
        a = _attrs()
        a["sig_nsv"] = -1
        d = _udales()
        self._fails("udales", d, a, "sig_nsv")
        del d["/init"]["sv"]
        self._fails("udales", d, a, "sig_nsv")

    @unittest.skipIf(hasattr(os, "geteuid") and os.geteuid() == 0, "root ignores modes")
    def test_read_unreadable_file(self):
        write_input_file(self.path, "udales", _udales(), _attrs())
        os.chmod(self.path, 0)
        try:
            with self.assertRaises(PermissionError) as cm:
                read_input_file(self.path)
            self.assertEqual(cm.exception.filename, self.path)
        finally:
            os.chmod(self.path, 0o644)

    def test_root_dims_always_created(self):
        d = _udales()
        del d["/ibm/u"]
        write_input_file(self.path, "udales", d, _attrs())
        import netCDF4
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(len(ds.dimensions["ijk"]), 3)
            self.assertEqual(len(ds.dimensions["zt"]), NZ)

    def test_forcing_zt_dim_from_sig_ktot(self):
        import netCDF4
        write_input_file(self.path, "udales_forcing", _forcing(), _attrs("udales_forcing"))
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(len(ds.dimensions["zt"]), NZ)

    def test_zero_length_root_dim(self):
        d = _vegd(0)
        self.assertRoundTrip("veg", d)

    def test_non_array_values(self):
        for bad in (np.float64(1.0), np.array(1.0), [1.0] * NZ):
            d = _udales()
            d["/init"]["thl"] = bad
            self._fails("udales", d, _attrs(), "thl")

    def test_group_local_dim_not_visible_elsewhere(self):
        d = _udales()
        d["/init"]["thl"] = np.zeros((2, NZ))  # wrong rank
        self._fails("udales", d, _attrs(), "thl")

    def test_read_non_input_file_names_path(self):
        import netCDF4
        with netCDF4.Dataset(self.path, "w") as ds:
            ds.createDimension("x", 1)
        with self.assertRaises(ValueError) as cm:
            read_input_file(self.path)
        self.assertIn(self.path, str(cm.exception))
        self.assertIn("not a uDALES input file", str(cm.exception))
        with open(self.path, "w") as f:
            f.write("plain text")
        with self.assertRaises(ValueError) as cm:
            read_input_file(self.path)
        self.assertIn(self.path, str(cm.exception))

    def test_units_and_long_name_written(self):
        import netCDF4
        write_input_file(self.path, "udales", _udales(), _attrs())
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(ds.data_model, "NETCDF4")
            self.assertEqual(ds["/init/zt"].units, "m")
        self.assertEqual(self._all_vars_have_metadata(), [])

    def _all_vars_have_metadata(self):
        import netCDF4
        bad = []
        full = {"udales": _udales(), "udales_forcing": _forcing(), "veg": _vegd(2),
                "veg_forcing": {"/sw": {"time_sw": np.zeros(1), "sw": np.zeros((1, 2))}},
                "geometry": _geometry(), "seb": _seb(), "seb_forcing": _seb_forcing()}
        full["udales"]["/ibm/v"] = full["udales"]["/ibm/u"]
        for kind, data in full.items():
            ga = (
                {group_path("seb", "init"): {"sig_bldT": 293.0, "sig_flrT": 293.0, "sig_waterT": -1.0}}
                if kind == "seb" else None
            )
            write_input_file(self.path, kind, data, _attrs(kind), group_attrs=ga)
            specs = {(g.path, v.name): v for g in FILES[kind].groups for v in g.vars}
            with netCDF4.Dataset(self.path) as ds:
                for (gp, name), v in specs.items():
                    if gp not in data and gp != "/ibm":
                        continue
                    if name not in data.get(gp, {}):
                        continue
                    var = ds[gp.rstrip("/") + "/" + name] if gp != "/" else ds[name]
                    if var.units != v.units or var.long_name != v.long_name:
                        bad.append((kind, gp, name))
        return bad


class TestSchema(unittest.TestCase):
    def test_self_consistent(self):
        for spec in FILES.values():
            paths = [g.path for g in spec.groups]
            self.assertEqual(len(paths), len(set(paths)))
            for g in spec.groups:
                if g.path != "/":
                    parent = g.path.rsplit("/", 1)[0] or "/"
                    self.assertTrue(parent == "/" or parent in paths, g.path)
                names = [v.name for v in g.vars]
                self.assertEqual(len(names), len(set(names)))
                avail = set(spec.root_dims) | set(g.dims)
                parts = g.path.strip("/").split("/")
                for i in range(1, len(parts)):
                    avail |= set(next(x.dims for x in spec.groups
                                      if x.path == "/" + "/".join(parts[:i])))
                for v in g.vars:
                    self.assertIn(v.dtype, ("f8", "i4", "S1"))
                    self.assertTrue(set(v.dims) <= avail, (g.path, v.name))
                    self.assertTrue(v.units and v.long_name and v.legacy)
            for s in spec.sig_items:
                self.assertIn(s, ATTR_TYPES)


class TestPartialAndReadValidation(unittest.TestCase):
    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.addCleanup(self._td.cleanup)
        self.path = os.path.join(self._td.name, "x.nc.inp.001")

    def test_partial_write_allows_missing_required_group(self):
        d = {"/ibm/u": _udales()["/ibm/u"]}
        with self.assertRaisesRegex(ValueError, "required group '/init'"):
            write_input_file(self.path, "udales", d, _attrs())
        write_input_file(self.path, "udales", d, _attrs(), partial=True)
        self.assertEqual(set(read_input_file(self.path)[1]), {"/ibm/u"})

    def test_partial_still_needs_some_group(self):
        with self.assertRaisesRegex(ValueError, "at least one group"):
            write_input_file(self.path, "udales", {}, _attrs(), partial=True)

    def _corrupt(self, name, value):
        import netCDF4
        write_input_file(self.path, "udales", _udales(), _attrs())
        with netCDF4.Dataset(self.path, "a") as ds:
            ds.setncattr(name, value)

    def test_read_rejects_out_of_range_signature(self):
        for name, value in (("sig_ktot", np.int32(0)), ("sig_nsv", np.int32(-1)),
                            ("sig_itot", np.int32(0)), ("sig_xlen", np.float64("nan")),
                            ("sig_ylen", np.float64("inf"))):
            with self.subTest(name=name):
                self._corrupt(name, value)
                with self.assertRaisesRegex(ValueError, name):
                    read_input_file(self.path)

    def test_read_validation_can_be_skipped(self):
        self._corrupt("sig_ktot", np.int32(0))
        self.assertEqual(read_input_file(self.path, validate=False)[2]["sig_ktot"], 0)

    def test_read_accepts_valid_file(self):
        write_input_file(self.path, "udales", _udales(), _attrs())
        self.assertEqual(read_input_file(self.path)[2]["sig_itot"], 8)


class TestSchemaMarkdown(unittest.TestCase):
    def test_names_every_variable(self):
        md = schema_markdown()
        for spec in FILES.values():
            self.assertIn(file_name(spec.kind, "NNN"), md)
            for g in spec.groups:
                for v in g.vars:
                    self.assertIn(f"`{v.name}`", md)
            for g in spec.groups:
                self.assertIn(f"`{g.path}`", md)
                for dim in g.dims:
                    self.assertIn(f"`{dim}`", md)
            for s in spec.sig_items:
                self.assertIn(s, md)

    def test_docs_block_equals_schema_markdown(self):
        """docs/udales-input-files.md carries the generated tables between the markers."""
        import pathlib
        doc = pathlib.Path(__file__).resolve().parents[3] / "docs" / "udales-input-files.md"
        text = doc.read_text(encoding="utf-8")
        begin, end = "<!-- schema:begin -->\n", "\n<!-- schema:end -->"
        self.assertEqual(text.count(begin), 1)
        self.assertEqual(text.count(end), 1)
        block = text.split(begin)[1].split(end)[0]
        self.assertEqual(block, schema_markdown().rstrip("\n"),
                         "regenerate the block between the markers from schema_markdown()")

    def test_fortran_schema_module_equals_schema_fortran_module(self):
        """src/in_ncschema.f90 must stay in lockstep with docs/schemas/udales_input_schema.json."""
        import pathlib
        f90 = pathlib.Path(__file__).resolve().parents[3] / "src" / "in_ncschema.f90"
        self.assertEqual(
            f90.read_text(encoding="utf-8"),
            schema_fortran_module(),
            "regenerate src/in_ncschema.f90 from schema_fortran_module()",
        )


class TestGeometrySebNcio(unittest.TestCase):
    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.addCleanup(self._td.cleanup)
        self.dir = self._td.name
        self.path = os.path.join(self.dir, "x.nc.inp.001")

    def _seb_gattrs(self):
        return {group_path("seb", "init"): {"sig_bldT": 293.0, "sig_flrT": 293.0, "sig_waterT": -1.0}}

    def assertRoundTrip(self, kind, data, group_attrs=None):
        write_input_file(self.path, kind, data, _attrs(kind), group_attrs=group_attrs)
        k, got, attrs = read_input_file(self.path)
        self.assertEqual(k, kind)
        self.assertEqual(set(got), set(data))
        for g, vs in data.items():
            self.assertEqual(set(got[g]), set(vs))
            for n, a in vs.items():
                self.assertEqual(got[g][n].dtype, a.dtype, n)
                self.assertEqual(got[g][n].shape, a.shape, n)
                np.testing.assert_array_equal(got[g][n], a)
        return attrs

    def test_geometry_seb_seb_forcing_roundtrip(self):
        for kind, data, ga in (
            ("geometry", _geometry(), None),
            ("seb", _seb(), self._seb_gattrs()),
            ("seb_forcing", _seb_forcing(), None),
        ):
            with self.subTest(kind=kind):
                self.assertRoundTrip(kind, data, group_attrs=ga)

    def test_pack_unpack_names_and_non_ascii_rejection(self):
        names = ["asphalt floors", "GR1", "", "type_42"]
        packed = pack_names(names)
        self.assertEqual(packed.dtype, np.dtype("S1"))
        self.assertEqual(packed.shape, (4, len("asphalt floors")))
        self.assertEqual(unpack_names(packed), names)
        self.assertEqual(pack_names([]).shape, (0, 1))
        self.assertEqual(unpack_names(pack_names([])), [])

        with self.assertRaisesRegex(ValueError, "ASCII"):
            pack_names(["caf\u00e9"])
        with self.assertRaisesRegex(ValueError, "ASCII"):
            pack_names([123])

        # Non-ASCII bytes in an S1 array are rejected on write and on unpack
        bad = np.array([[b"\xff", b"a"]], dtype="S1")
        with self.assertRaisesRegex(ValueError, "ASCII"):
            unpack_names(bad)
        seb = _seb()
        g_mat = group_path("seb", "materials")
        v_name = var_name("seb", "materials", "material_name")
        bad_mat_names = seb[g_mat][v_name].copy()
        bad_mat_names[0, 0] = b"\x80"
        seb[g_mat][v_name] = bad_mat_names
        with self.assertRaisesRegex(ValueError, "ASCII"):
            write_input_file(self.path, "seb", seb, _attrs("seb"), group_attrs=self._seb_gattrs())

    def test_viewfactors_zlib_and_zero_length_nnz(self):
        import netCDF4

        g_vf = group_path("geometry", "viewfactors")
        vf_vars = (
            var_name("geometry", "viewfactors", "vf_row"),
            var_name("geometry", "viewfactors", "vf_col"),
            var_name("geometry", "viewfactors", "vf"),
        )
        write_input_file(self.path, "geometry", _geometry(nfcts=3, nnz=2), _attrs("geometry"))
        with netCDF4.Dataset(self.path, "r") as ds:
            grp = ds[g_vf]
            for vname in vf_vars:
                flt = grp.variables[vname].filters()
                self.assertTrue(flt["zlib"], vname)
                self.assertTrue(flt["shuffle"], vname)
                self.assertEqual(flt["complevel"], 4, vname)

        # nnz == 0 writes safely without zlib chunking failure and round-trips cleanly
        self.assertRoundTrip("geometry", _geometry(nfcts=3, nnz=0))

    def test_viewfactors_geometry_signature_id_attr_checked(self):
        import netCDF4

        g_vf = group_path("geometry", "viewfactors")
        write_input_file(self.path, "geometry", _geometry(), _attrs("geometry"))
        _, _, attrs = read_input_file(self.path)
        with netCDF4.Dataset(self.path, "r") as ds:
            self.assertEqual(ds[g_vf].getncattr("geometry_signature_id"), attrs["signature_id"])

        # Mismatched geometry_signature_id is rejected
        with netCDF4.Dataset(self.path, "a") as ds:
            ds[g_vf].setncattr("geometry_signature_id", "f" * 64)
        with self.assertRaisesRegex(ValueError, "geometry_signature_id"):
            read_input_file(self.path)

        # Missing geometry_signature_id is rejected
        with netCDF4.Dataset(self.path, "a") as ds:
            ds[g_vf].delncattr("geometry_signature_id")
        with self.assertRaisesRegex(ValueError, "geometry_signature_id"):
            read_input_file(self.path)
        # Skipping validation still reads it
        read_input_file(self.path, validate=False)

    def test_seb_init_anchor_group_attrs_checked(self):
        import netCDF4

        g_init = group_path("seb", "init")
        ga = self._seb_gattrs()
        with self.assertRaisesRegex(ValueError, "sig_bldT"):
            write_input_file(self.path, "seb", _seb(), _attrs("seb"))

        write_input_file(self.path, "seb", _seb(), _attrs("seb"), group_attrs=ga)
        _, _, _, got_ga = read_input_file(self.path, return_group_attrs=True)
        self.assertEqual(got_ga[g_init]["sig_bldT"], 293.0)
        self.assertEqual(got_ga[g_init]["sig_flrT"], 293.0)
        self.assertEqual(got_ga[g_init]["sig_waterT"], -1.0)

        with netCDF4.Dataset(self.path, "a") as ds:
            ds[g_init].delncattr("sig_flrT")
        with self.assertRaisesRegex(ValueError, "sig_flrT"):
            read_input_file(self.path)

    def test_csr_offset_validation(self):
        g_mat = group_path("seb", "materials")
        g_init = group_path("seb", "init")
        v_matlyr = var_name("seb", "materials", "matlyr_offset")
        v_matnode = var_name("seb", "materials", "matnode_offset")
        v_facnode = var_name("seb", "init", "facnode_offset")
        ga = self._seb_gattrs()

        # matlyr_offset: bad start, non-monotonic, bad end, mismatch with nlayers
        for bad in (
            np.array([1, 2, 5], dtype="i4"),
            np.array([0, 3, 2], dtype="i4"),
            np.array([0, 2, 4], dtype="i4"),
            np.array([0, 3, 5], dtype="i4"),
        ):
            d = _seb()
            d[g_mat][v_matlyr] = bad
            with self.assertRaisesRegex(ValueError, v_matlyr):
                write_input_file(self.path, "seb", d, _attrs("seb"), group_attrs=ga)

        # matnode_offset: bad start, mismatch with nlayers + 1, bad end
        for bad in (
            np.array([1, 3, 7], dtype="i4"),
            np.array([0, 4, 7], dtype="i4"),
            np.array([0, 3, 6], dtype="i4"),
        ):
            d = _seb()
            d[g_mat][v_matnode] = bad
            with self.assertRaisesRegex(ValueError, v_matnode):
                write_input_file(self.path, "seb", d, _attrs("seb"), group_attrs=ga)

        # facnode_offset: bad start, non-monotonic, bad end
        for bad in (
            np.array([1, 3, 6, 9], dtype="i4"),
            np.array([0, 6, 3, 9], dtype="i4"),
            np.array([0, 3, 6, 8], dtype="i4"),
        ):
            d = _seb()
            d[g_init][v_facnode] = bad
            with self.assertRaisesRegex(ValueError, v_facnode):
                write_input_file(self.path, "seb", d, _attrs("seb"), group_attrs=ga)


if __name__ == "__main__":
    unittest.main()


class TestRev3Names(unittest.TestCase):
    """Rev.-3 group/variable/dimension names of the issue #437 update."""

    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.addCleanup(self._td.cleanup)
        self.dir = self._td.name
        self.path = os.path.join(self.dir, "x.nc.inp.001")

    def _fails(self, kind, data, text):
        with self.assertRaises(ValueError) as cm:
            write_input_file(self.path, kind, data, _attrs(kind))
        self.assertIn(text, str(cm.exception))
        self.assertEqual(os.listdir(self.dir), [])

    def _groups(self, kind):
        return {g.path: g for g in FILES[kind].groups}

    def test_schema_names(self):
        ud = self._groups("udales")
        self.assertEqual(set(ud), {"/init", "/ibm", "/ibm/u", "/ibm/v", "/ibm/w", "/ibm/c"})
        self.assertFalse(ud["/init"].optional)
        self.assertEqual(FILES["udales"].root_dims, ("zt", "ijk", "nsec"))
        names = [v.name for v in ud["/init"].vars]
        self.assertEqual(names, ["zt", "thl", "qt", "u", "v", "tke", "sv"])
        self.assertEqual(ud["/init"].dims, ("nsv",))
        for x in "uvwc":
            g = ud["/ibm/" + x]
            self.assertEqual(g.dims, ("nsolpts", "nbndpts", "nfctsecs"))
            self.assertEqual([v.name for v in g.vars], ["solid", "boundary", "sections"])
            sec = g.vars[2]
            self.assertEqual((sec.dtype, sec.dims), ("f8", ("nfctsecs", "nsec")))
            self.assertEqual(dict(sec.attrs),
                             {"columns": "facet_id area boundary_point_id distance",
                              "column_units": "1 m2 1 m"})
            self.assertEqual(sec.units, "1")
        self.assertNotIn("/profiles", ud)
        self.assertNotIn("/lscale", ud)
        self.assertNotIn("/forcing", ud)

    def test_sections_shape_and_columns_attribute(self):
        import netCDF4
        write_input_file(self.path, "udales", _udales(), _attrs())
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(len(ds.dimensions["nsec"]), 4)
            var = ds["/ibm/u/sections"]
            self.assertEqual(var.dimensions, ("nfctsecs", "nsec"))
            self.assertEqual(var.dtype, np.dtype("f8"))
            self.assertEqual(var.columns, "facet_id area boundary_point_id distance")
            self.assertEqual(ds["/ibm/u/boundary"].dimensions, ("nbndpts", "ijk"))
            self.assertEqual(ds["/init/sv"].dimensions, ("nsv", "zt"))

    def test_sections_and_boundary_both_or_neither(self):
        d = _udales()
        del d["/ibm/u"]["boundary"]
        self._fails("udales", d, "boundary")
        d = _udales()
        del d["/ibm/u"]["sections"]
        self._fails("udales", d, "sections")

    def test_sections_id_columns_must_be_exact_integers(self):
        for bad in (1.5, np.nan, np.inf, 2.0 ** 53, -(2.0 ** 53)):
            d = _udales()
            d["/ibm/u"]["sections"][0, 0] = bad
            self._fails("udales", d, "sections")
        d = _udales()
        d["/ibm/u"]["sections"][1, 2] = 0.25
        self._fails("udales", d, "sections")
        d = _udales()
        d["/ibm/u"]["sections"][0, 0] = 2.0 ** 53 - 1  # largest allowed
        write_input_file(self.path, "udales", d, _attrs())
        # area / distance columns are free reals
        d = _udales()
        d["/ibm/u"]["sections"][:, 1] = 0.123456789
        write_input_file(self.path, "udales", d, _attrs())


class TestSchemaMarkdownRev3(unittest.TestCase):
    def test_markdown_shows_new_names(self):
        md = schema_markdown()
        self.assertIn('column_units = "1 m2 1 m"', md)
        for want in ("/init", "/largescale", "boundary", "sections", "nfctsecs", "nsec",
                     "nvegpts", "time_surf", "time_nudge", "time_largescale", "time_sw",
                     "facet_id area boundary_point_id distance"):
            self.assertIn(want, md)
        for gone in ("/profiles", "/lscale", "| `fluid_boundary`", "secfacids", "| `vegpts`",
                     "/sveg", "(time)", "`time`"):
            self.assertNotIn(gone, md)


class TestEmptyGroup(unittest.TestCase):
    def test_empty_group_dict_rejected_naming_group(self):
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "x.nc.inp.001")
            d = _forcing()
            d["/largescale"] = {}
            with self.assertRaisesRegex(ValueError, "/largescale.*(empty|no variables)"):
                write_input_file(p, "udales_forcing", d, _attrs("udales_forcing"))
            self.assertEqual(os.listdir(t), [])
