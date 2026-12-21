import os
import tempfile
import unittest
from unittest import mock

import numpy as np

from udbase_inputs.ncio import read_input_file, write_input_file
from udbase_inputs.schema import ATTR_TYPES, FILES, FORMAT_VERSION, file_name, schema_markdown

NZ = 4


def _attrs(kind="udales"):
    a = {"udales_input_format": FORMAT_VERSION, "udales_input_kind": kind,
         "sig_itot": 8, "sig_jtot": 8, "sig_ktot": NZ, "sig_xlen": 8.0, "sig_ylen": 8.0,
         "sig_geometry_file": "", "sig_geometry_sha256": "",
         "source_files": "[]", "created_by": "test"}
    if kind == "udales":
        a.update(sig_nsv=2, sig_libm=1)
    return a


def _zt(seed=0.0):
    return np.arange(NZ, dtype="f8") + seed


def _udales():
    prof = {n: _zt(i) for i, n in enumerate(["zt", "thl", "qt", "u", "v", "tke"])}
    prof["sv"] = np.arange(2 * NZ, dtype="f8").reshape(2, NZ) * 0.1
    lscale = {n: _zt(i) for i, n in enumerate(
        ["ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar"])}
    ibm = {"solid": np.zeros((0, 3), "i4"),
           "boundary": np.array([[1, 2, 3], [4, 5, 6]], "i4"),
           "sections": np.array([[1, 0.1, 1, 0.01], [2, 0.2, 1, 0.02], [3, 0.3, 2, 0.03]])}
    return {"/init": prof, "/forcing": lscale, "/ibm/u": ibm}


def _timedep():
    return {"/sw": {"time_sw": np.array([0.0, 60.0]),
                    "netsw": np.arange(6, dtype="f8").reshape(3, 2) / 7.0}}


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
        self.assertEqual(file_name("timedep", "7"), "timedep.nc.inp.7")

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

    def test_timedep_roundtrip(self):
        self.assertRoundTrip("timedep", _timedep())

    def test_veg_roundtrip_optional_sveg_absent(self):
        n = 3
        d = {"/": {"i": np.ones(n, "i4"), "j": np.ones(n, "i4"), "k": np.ones(n, "i4"),
                   "id": np.arange(n, dtype="i4")}}
        for name in ("lad", "cd", "ud", "dec", "lsize", "r_s"):
            d["/"][name] = np.full(n, 0.5)
        self.assertRoundTrip("veg", d)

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
        d["/forcing"]["ug"] = np.zeros(NZ + 1)
        self._fails("udales", d, _attrs(), "ug")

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
        d["/forcing"]["bogus"] = np.zeros(NZ)
        self._fails("udales", d, _attrs(), "bogus")
        d = _udales()
        d["/nope"] = {}
        self._fails("udales", d, _attrs(), "/nope")

    def test_partial_optional_vars(self):
        d = _udales()
        del d["/ibm/u"]["sections"]
        self._fails("udales", d, _attrs(), "sections")

    def test_timedep_needs_a_group(self):
        self._fails("timedep", {}, _attrs("timedep"), "timedep")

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

    def test_timedep_zt_dim_from_sig_ktot(self):
        import netCDF4
        write_input_file(self.path, "timedep", _timedep(), _attrs("timedep"))
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(len(ds.dimensions["zt"]), NZ)

    def test_zero_length_root_dim(self):
        d = {"/": {"i": np.zeros(0, "i4"), "j": np.zeros(0, "i4"), "k": np.zeros(0, "i4"),
               "id": np.zeros(0, "i4")}}
        for name in ("lad", "cd", "ud", "dec", "lsize", "r_s"):
            d["/"][name] = np.zeros(0)
        self.assertRoundTrip("veg", d)

    def test_non_array_values(self):
        for bad in (np.float64(1.0), np.array(1.0), [1.0] * NZ):
            d = _udales()
            d["/init"]["thl"] = bad
            self._fails("udales", d, _attrs(), "thl")

    def test_group_local_dim_not_visible_elsewhere(self):
        d = _udales()
        d["/forcing"]["ug"] = np.zeros((2, NZ))  # wrong rank
        self._fails("udales", d, _attrs(), "ug")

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
        full = {"udales": _udales(), "timedep": dict(_timedep(), **{
            "/surf": {n: np.zeros(2) for n in ("time_surf", "bctfxm", "bctfxp", "bctfym",
                                                 "bctfyp", "bctfz")},
            "/nudge": dict({"time_nudge": np.zeros(2)}, **{n: np.zeros((2, NZ))
                                                      for n in ("thl", "qt", "u", "v")}),
            "/lw": {"time_lw": np.zeros(2), "skyLW": np.zeros(2)},
            })}
        full["timedep"]["/sw"]["sveg"] = np.zeros((5, 2))
        full["veg"] = {"/": dict({"i": np.ones(2, "i4"), "j": np.ones(2, "i4"),
                                 "k": np.ones(2, "i4"), "id": np.ones(2, "i4"),
                                 "sveg": np.zeros(2)}, **{n: np.zeros(2) for n in (
                                     "lad", "cd", "ud", "dec", "lsize", "r_s")})}
        full["udales"]["/ibm/v"] = full["udales"]["/ibm/u"]
        for kind, data in full.items():
            write_input_file(self.path, kind, data, _attrs(kind))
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
                    self.assertIn(v.dtype, ("f8", "i4"))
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
        d = {"/forcing": _udales()["/forcing"]}
        with self.assertRaisesRegex(ValueError, "required group '/init'"):
            write_input_file(self.path, "udales", d, _attrs())
        write_input_file(self.path, "udales", d, _attrs(), partial=True)
        self.assertEqual(set(read_input_file(self.path)[1]), {"/forcing"})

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
        self.assertEqual(set(ud), {"/init", "/forcing", "/ibm", "/ibm/u", "/ibm/v",
                                   "/ibm/w", "/ibm/c"})
        self.assertFalse(ud["/init"].optional)
        self.assertTrue(ud["/forcing"].optional)
        self.assertEqual(FILES["udales"].root_dims, ("zt", "ijk", "nsec"))
        names = [v.name for v in ud["/init"].vars]
        self.assertEqual(names, ["zt", "thl", "qt", "u", "v", "tke", "sv"])
        self.assertEqual(ud["/init"].dims, ("nsv",))
        self.assertTrue(all(v.optional for v in ud["/forcing"].vars))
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

    def test_forcing_is_optional_group_and_variables(self):
        d = _udales()
        del d["/forcing"]
        write_input_file(self.path, "udales", d, _attrs())
        self.assertNotIn("/forcing", read_input_file(self.path)[1])
        d = _udales()
        d["/forcing"] = {"ug": np.ones(NZ), "wfls": np.ones(NZ)}
        write_input_file(self.path, "udales", d, _attrs())
        self.assertEqual(set(read_input_file(self.path)[1]["/forcing"]), {"ug", "wfls"})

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

    def test_veg_dims_and_names(self):
        g = self._groups("veg")["/"]
        self.assertEqual(FILES["veg"].root_dims, ("nvegpts",))
        self.assertEqual([v.name for v in g.vars],
                         ["i", "j", "k", "id", "lad", "cd", "ud", "dec", "lsize", "r_s", "sveg"])
        self.assertTrue(all(v.dims == ("nvegpts",) for v in g.vars))
        self.assertEqual(g.vars[-1].long_name, "absorbed shortwave")
        self.assertTrue(g.vars[-1].optional)

    def test_veg_ijk_dimension_absent(self):
        import netCDF4
        n = 3
        d = {"/": {"i": np.ones(n, "i4"), "j": np.ones(n, "i4"), "k": np.ones(n, "i4"),
                   "id": np.arange(n, dtype="i4"),
                   **{x: np.zeros(n) for x in ("lad", "cd", "ud", "dec", "lsize", "r_s")}}}
        write_input_file(self.path, "veg", d, _attrs("veg"))
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(set(ds.dimensions), {"nvegpts"})
        os.remove(self.path)
        d["/"]["j"] = np.ones(n + 1, "i4")
        self._fails("veg", d, "nvegpts")

    def test_timedep_time_axes(self):
        import netCDF4
        gs = self._groups("timedep")
        self.assertEqual(set(gs), {"/surf", "/nudge", "/lw", "/sw"})
        axes = {"/surf": "time_surf", "/nudge": "time_nudge", "/lw": "time_lw", "/sw": "time_sw"}
        for path, ax in axes.items():
            self.assertIn(ax, gs[path].dims)
            self.assertEqual([v for v in gs[path].vars if v.name == ax][0].dims, (ax,))
            self.assertFalse([v for v in gs[path].vars if v.name == "time"])
        data = {"/surf": {n: np.zeros(2) for n in ("time_surf", "bctfxm", "bctfxp", "bctfym",
                                                    "bctfyp", "bctfz")},
                "/nudge": {"time_nudge": np.zeros(3), **{n: np.zeros((3, NZ))
                                                         for n in ("thl", "qt", "u", "v")}},
                "/lw": {"time_lw": np.zeros(4), "skyLW": np.zeros(4)},
                "/sw": {"time_sw": np.zeros(5), "netsw": np.zeros((2, 5))}}
        write_input_file(self.path, "timedep", data, _attrs("timedep"))
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual({p: len(ds[p].dimensions[a]) for p, a in axes.items()},
                             {"/surf": 2, "/nudge": 3, "/lw": 4, "/sw": 5})
            self.assertEqual(ds["/nudge/thl"].dimensions, ("time_nudge", "zt"))
            self.assertEqual(ds["/sw/netsw"].dimensions, ("nfcts", "time_sw"))
        # the time dims are independent per group
        read = read_input_file(self.path)[1]
        self.assertEqual(read["/nudge"]["thl"].shape, (3, NZ))
        self.assertEqual(read["/lw"]["skyLW"].shape, (4,))

    def test_sw_holds_netsw_and_sveg_sharing_time_sw(self):
        import netCDF4
        t = np.array([0.0, 30.0, 60.0])
        both = {"/sw": {"time_sw": t, "netsw": np.ones((4, 3)), "sveg": np.full((5, 3), 2.0)}}
        write_input_file(self.path, "timedep", both, _attrs("timedep"))
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(ds["/sw/sveg"].dimensions, ("nvegpts", "time_sw"))
            self.assertEqual(len(ds["/sw"].dimensions["nvegpts"]), 5)
            self.assertEqual(len(ds["/sw"].dimensions["nfcts"]), 4)
            self.assertEqual(ds["/sw/sveg"].long_name, "absorbed shortwave")
        for only in ("netsw", "sveg"):
            d = {"/sw": {"time_sw": t, only: both["/sw"][only]}}
            write_input_file(self.path, "timedep", d, _attrs("timedep"))
            self.assertEqual(set(read_input_file(self.path)[1]["/sw"]), {"time_sw", only})
        self.assertNotIn("/sveg", self._groups("timedep"))

    def test_sw_needs_one_of_netsw_or_sveg(self):
        self._fails("timedep", {"/sw": {"time_sw": np.zeros(2)}}, "netsw")

    def test_sw_time_length_must_match(self):
        d = {"/sw": {"time_sw": np.zeros(3), "netsw": np.ones((4, 3)),
                     "sveg": np.ones((5, 2))}}
        self._fails("timedep", d, "time_sw")


class TestNvegptsCrossCheck(unittest.TestCase):
    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.addCleanup(self._td.cleanup)
        self.dir = self._td.name

    def _veg(self, n):
        p = os.path.join(self.dir, f"veg.nc.inp.{n}")
        d = {"/": {"i": np.ones(n, "i4"), "j": np.ones(n, "i4"), "k": np.ones(n, "i4"),
                   "id": np.ones(n, "i4"),
                   **{x: np.zeros(n) for x in ("lad", "cd", "ud", "dec", "lsize", "r_s")}}}
        write_input_file(p, "veg", d, _attrs("veg"))
        return p

    def _td_file(self, n, name, sveg=True):
        p = os.path.join(self.dir, name)
        sw = {"time_sw": np.zeros(2), "netsw": np.ones((3, 2))}
        if sveg:
            sw["sveg"] = np.ones((n, 2))
        write_input_file(p, "timedep", {"/sw": sw}, _attrs("timedep"))
        return p

    def test_match_and_mismatch_name_both_files_and_values(self):
        from udbase_inputs.ncio import check_nvegpts_files
        veg, td = self._veg(5), self._td_file(5, "timedep.nc.inp.7")
        check_nvegpts_files(td, veg)  # equal: no error
        td2 = self._td_file(6, "timedep.nc.inp.8")
        with self.assertRaises(ValueError) as cm:
            check_nvegpts_files(td2, veg)
        msg = str(cm.exception)
        for part in (td2, veg, "nvegpts", "6", "5"):
            self.assertIn(part, msg)

    def test_no_sveg_in_sw_nothing_to_check(self):
        from udbase_inputs.ncio import check_nvegpts_files
        check_nvegpts_files(self._td_file(0, "timedep.nc.inp.9", sveg=False), self._veg(5))

    def test_in_memory_form(self):
        from udbase_inputs.ncio import check_nvegpts
        check_nvegpts(4, "timedep.nc.inp.1", 4, "veg.nc.inp.1")
        with self.assertRaisesRegex(ValueError, r"timedep\.nc\.inp\.1.*veg\.nc\.inp\.1"):
            check_nvegpts(4, "timedep.nc.inp.1", 3, "veg.nc.inp.1")


class TestSchemaMarkdownRev3(unittest.TestCase):
    def test_markdown_shows_new_names(self):
        md = schema_markdown()
        self.assertIn('column_units = "1 m2 1 m"', md)
        for want in ("/init", "/forcing", "boundary", "sections", "nfctsecs", "nsec",
                     "nvegpts", "time_surf", "time_nudge", "time_lw", "time_sw",
                     "facet_id area boundary_point_id distance"):
            self.assertIn(want, md)
        for gone in ("/profiles", "/lscale", "| `fluid_boundary`", "secfacids", "| `vegpts`",
                     "/sveg", "(time)", "`time`"):
            self.assertNotIn(gone, md)


class TestEmptyGroup(unittest.TestCase):
    def test_empty_group_dict_rejected_naming_group(self):
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "x.nc.inp.001")
            d = _udales()
            d["/forcing"] = {}
            with self.assertRaisesRegex(ValueError, "/forcing.*(empty|no variables)"):
                write_input_file(p, "udales", d, _attrs())
            self.assertEqual(os.listdir(t), [])
