import os
import tempfile
import unittest

import numpy as np

from udbase_inputs.ncio import read_input_file, write_input_file
from udbase_inputs.schema import FILES, FORMAT_VERSION, file_name, schema_markdown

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
        self.assertRoundTrip("udales", d)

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
        # unsupported attribute value type fails inside netCDF4, after the temp exists
        a = _attrs()
        a["created_by"] = object()
        with self.assertRaises(Exception):
            write_input_file(self.path, "udales", _udales(), a)
        self.assertEqual(os.listdir(self.dir), [])

    def test_units_and_long_name_written(self):
        import netCDF4
        write_input_file(self.path, "udales", _udales(), _attrs())
        with netCDF4.Dataset(self.path) as ds:
            self.assertEqual(ds.data_model, "NETCDF4")
            v = ds["/profiles/zt"]
            self.assertEqual(v.units, "m")
            self.assertTrue(v.long_name)


class TestSchemaMarkdown(unittest.TestCase):
    def test_names_every_variable(self):
        md = schema_markdown()
        for spec in FILES.values():
            self.assertIn(file_name(spec.kind, "NNN"), md)
            for g in spec.groups:
                for v in g.vars:
                    self.assertIn(f"`{v.name}", md)
            for s in spec.sig_items:
                self.assertIn(s, md)


if __name__ == "__main__":
    unittest.main()
