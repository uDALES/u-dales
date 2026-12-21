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
           "fluid_boundary": np.array([[1, 2, 3], [4, 5, 6]], "i4"),
           "secfacids": np.array([1, 2, 3], "i4"),
           "secareas": np.array([0.1, 0.2, 0.3]),
           "secbndptids": np.array([1, 1, 2], "i4"),
           "bnddst": np.array([0.01, 0.02, 0.03])}
    return {"/profiles": prof, "/lscale": lscale, "/ibm/u": ibm}


def _timedep():
    return {"/sw": {"time": np.array([0.0, 60.0]),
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
        d["/profiles"]["thl"] = np.array([0.1, 1 / 3, 1e-300, 1.7976931348623157e308])
        write_input_file(self.path, "udales", d, _attrs())
        got = read_input_file(self.path)[1]
        self.assertEqual(got["/profiles"]["thl"].tolist(), d["/profiles"]["thl"].tolist())

    def test_timedep_roundtrip(self):
        self.assertRoundTrip("timedep", _timedep())

    def test_veg_roundtrip_optional_sveg_absent(self):
        n = 3
        d = {"/": {"vegpts": np.ones((n, 3), "i4"), "id": np.arange(n, dtype="i4")}}
        for name in ("lad", "cd", "ud", "dec", "lsize", "r_s"):
            d["/"][name] = np.full(n, 0.5)
        self.assertRoundTrip("veg", d)

    def test_profiles_without_sv_and_without_ibm(self):
        d = _udales()
        del d["/profiles"]["sv"], d["/ibm/u"]
        a = _attrs()
        a["sig_nsv"] = 0
        write_input_file(self.path, "udales", d, a)
        self.assertNotIn("sv", read_input_file(self.path)[1]["/profiles"])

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
        del d["/lscale"]["pgx"]
        self._fails("udales", d, _attrs(), "pgx")

    def test_missing_required_group(self):
        d = _udales()
        del d["/lscale"]
        self._fails("udales", d, _attrs(), "/lscale")

    def test_float32_rejected(self):
        d = _udales()
        d["/profiles"]["thl"] = d["/profiles"]["thl"].astype("f4")
        self._fails("udales", d, _attrs(), "thl")

    def test_int64_rejected(self):
        d = _udales()
        d["/ibm/u"]["secfacids"] = d["/ibm/u"]["secfacids"].astype("i8")
        self._fails("udales", d, _attrs(), "secfacids")

    def test_mismatched_shared_dim(self):
        d = _udales()
        d["/lscale"]["ug"] = np.zeros(NZ + 1)
        self._fails("udales", d, _attrs(), "ug")

    def test_mismatched_dim_within_group(self):
        d = _udales()
        d["/ibm/u"]["bnddst"] = np.zeros(2)
        self._fails("udales", d, _attrs(), "bnddst")

    def test_wrong_ijk_length(self):
        d = _udales()
        d["/ibm/u"]["solid"] = np.zeros((2, 4), "i4")
        self._fails("udales", d, _attrs(), "solid")

    def test_unknown_var_and_group(self):
        d = _udales()
        d["/lscale"]["bogus"] = np.zeros(NZ)
        self._fails("udales", d, _attrs(), "bogus")
        d = _udales()
        d["/nope"] = {}
        self._fails("udales", d, _attrs(), "/nope")

    def test_partial_optional_vars(self):
        d = _udales()
        del d["/ibm/u"]["bnddst"]
        self._fails("udales", d, _attrs(), "bnddst")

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
        d["/profiles"]["thl"] = d["/profiles"]["thl"].astype("f4")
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
        del d["/profiles"]["sv"]
        self._fails("udales", d, _attrs(), "sv")  # sig_nsv=2, no sv
        a = _attrs()
        a["sig_nsv"] = 0
        d = _udales()
        d["/profiles"]["sv"] = np.zeros((0, NZ))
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
        del d["/profiles"]["sv"]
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
        d = {"/": {"vegpts": np.zeros((0, 3), "i4"), "id": np.zeros(0, "i4")}}
        for name in ("lad", "cd", "ud", "dec", "lsize", "r_s"):
            d["/"][name] = np.zeros(0)
        self.assertRoundTrip("veg", d)

    def test_non_array_values(self):
        for bad in (np.float64(1.0), np.array(1.0), [1.0] * NZ):
            d = _udales()
            d["/profiles"]["thl"] = bad
            self._fails("udales", d, _attrs(), "thl")

    def test_group_local_dim_not_visible_elsewhere(self):
        d = _udales()
        d["/lscale"]["ug"] = np.zeros((2, NZ))  # wrong rank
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
            self.assertEqual(ds["/profiles/zt"].units, "m")
        self.assertEqual(self._all_vars_have_metadata(), [])

    def _all_vars_have_metadata(self):
        import netCDF4
        bad = []
        full = {"udales": _udales(), "timedep": dict(_timedep(), **{
            "/surf": {n: np.zeros(2) for n in ("time", "bctfxm", "bctfxp", "bctfym",
                                                 "bctfyp", "bctfz")},
            "/nudge": dict({"time": np.zeros(2)}, **{n: np.zeros((2, NZ))
                                                      for n in ("thl", "qt", "u", "v")}),
            "/lw": {"time": np.zeros(2), "skyLW": np.zeros(2)},
            "/sveg": {"time": np.zeros(2), "sveg": np.zeros((3, 2))}})}
        full["veg"] = {"/": dict({"vegpts": np.ones((2, 3), "i4"), "id": np.ones(2, "i4"),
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
        d = {"/lscale": _udales()["/lscale"]}
        with self.assertRaisesRegex(ValueError, "required group '/profiles'"):
            write_input_file(self.path, "udales", d, _attrs())
        write_input_file(self.path, "udales", d, _attrs(), partial=True)
        self.assertEqual(set(read_input_file(self.path)[1]), {"/lscale"})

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
