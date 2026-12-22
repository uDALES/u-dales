import hashlib
import os
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np

from _common import REPO_ROOT, LegacyTree, copy_case
from udbase_inputs import legacy
from udbase_inputs.legacy import load_case_config
from udbase_inputs.schema import ATTR_TYPES, FILES
from udbase_inputs.signature import build_signature, compare_signature

CASES = LegacyTree("tests/cases")        # text inputs as of REF (see _common.legacy_case)
_TMP = tempfile.TemporaryDirectory()


def tearDownModule():
    _TMP.cleanup()


def _write(name, text):
    p = Path(_TMP.name) / name
    p.write_text(text)
    return str(p)


class _CaseMixin:
    case = "101"

    def setUp(self):
        tmp, self.dir = copy_case(CASES / self.case)
        self.addCleanup(tmp.cleanup)
        self.cfg = load_case_config(self.dir)

    def f(self, name):
        return self.dir / name


class TestConfig(unittest.TestCase):
    def test_case_101(self):
        tmp, d = copy_case(CASES / "101")
        self.addCleanup(tmp.cleanup)
        c = load_case_config(d)
        self.assertEqual((c.expnr, c.ktot, c.nsv, c.libm, c.nfcts), ("101", 64, 1, True, 320))
        self.assertEqual(c.counts["nsolpts_u"], 34816)
        self.assertEqual(c.stl_file, "geom.101.STL")
        self.assertIsInstance(c.xlen, float)

    def test_case_526_trees(self):
        tmp, d = copy_case(CASES / "526")
        self.addCleanup(tmp.cleanup)
        c = load_case_config(d, "526")
        self.assertTrue(c.ltrees)
        self.assertEqual((c.itree_mode, c.counts["ntrees"]), (99, 1))

    def test_case_300_no_ibm(self):
        tmp, d = copy_case(CASES / "300")
        self.addCleanup(tmp.cleanup)
        c = load_case_config(d)
        self.assertEqual((c.libm, c.ltempeq, c.lmoist, c.ktot, c.nfcts), (False, True, False, 32, 0))

    def test_run_only_namoptions_gives_solver_defaults(self):
        d = Path(_TMP.name) / "runonly"
        d.mkdir()
        (d / "namoptions.007").write_text("&RUN\niexpnr = 7\nruntime = 1.\n/\n")
        c = load_case_config(d)
        self.assertEqual(c.expnr, "007")
        self.assertEqual((c.itot, c.jtot, c.ktot, c.xlen, c.ylen), (96, 96, 96, -1.0, -1.0))
        self.assertEqual((c.nsv, c.libm, c.ltrees, c.itree_mode, c.iwallmom), (0, True, False, 1, 2))
        self.assertEqual((c.ltempeq, c.lmoist, c.lwritefac), (False, False, False))
        self.assertEqual((c.ltimedepsurf, c.ltimedepnudge, c.ltimedeplw, c.ltimedepsw),
                         (False,) * 4)
        self.assertIsNone(c.nfcts)
        self.assertEqual((c.counts, c.stl_file), ({}, ""))

    def test_namelist_is_case_insensitive_and_accepts_fortran_literals(self):
        d = Path(_TMP.name) / "mixed"
        d.mkdir()
        (d / "namoptions.002").write_text("&DOMAIN\nKTOT = 8\nxlen = 1.5d1\n/\n&TREES\nLtrees = .T.\n/\n")
        c = load_case_config(d, "002")
        self.assertEqual((c.ktot, c.xlen, c.ltrees), (8, 15.0, True))

    def test_second_key_on_a_line_raises_naming_file_and_line(self):
        d = Path(_TMP.name) / "twokeys"
        d.mkdir()
        (d / "namoptions.003").write_text("&RUN\nlfoo = .true., libm = .false.\n/\n")
        with self.assertRaisesRegex(ValueError, r"namoptions\.003:2"):
            load_case_config(d)
        (d / "namoptions.003").write_text("&RUN\nlibm = .false.,\n/\n")
        with self.assertRaisesRegex(ValueError, r"namoptions\.003:2"):
            load_case_config(d)

    def test_equals_inside_a_quoted_string_is_fine(self):
        d = Path(_TMP.name) / "quoted"
        d.mkdir()
        (d / "namoptions.004").write_text("&OUTPUT\nfieldvars = 'a=b,c'\n/\n&DOMAIN\nktot = 5\n/\n")
        self.assertEqual(load_case_config(d).ktot, 5)

    def test_integer_expnr_is_zero_padded(self):
        d = Path(_TMP.name) / "intexp"
        d.mkdir()
        (d / "namoptions.005").write_text("&RUN\n/\n")
        self.assertEqual(load_case_config(d, 5).expnr, "005")

    def test_missing_namoptions(self):
        with self.assertRaises(FileNotFoundError):
            load_case_config(_TMP.name, "999")


class TestProfiles(_CaseMixin, unittest.TestCase):
    def test_prof(self):
        ref = np.loadtxt(self.f("prof.inp.101"), skiprows=2, ndmin=2)
        got = legacy.read_prof(self.f("prof.inp.101"), self.cfg.ktot)
        for j, k in enumerate(("zt", "thl", "qt", "u", "v", "tke")):
            self.assertTrue(np.array_equal(got[k], ref[:, j]), k)

    def test_scalar(self):
        ref = np.loadtxt(self.f("scalar.inp.101"), skiprows=2, ndmin=2)
        sv = legacy.read_scalar(self.f("scalar.inp.101"), self.cfg.ktot, 1)
        self.assertEqual(sv.shape, (1, self.cfg.ktot))
        self.assertTrue(np.array_equal(sv[0], ref[:, 1]))
        h, _ = legacy.read_scalar_with_height(self.f("scalar.inp.101"), self.cfg.ktot, 1)
        self.assertTrue(np.array_equal(h, ref[:, 0]))

    def test_lscale(self):
        ref = np.loadtxt(self.f("lscale.inp.101"), skiprows=2, ndmin=2)
        got = legacy.read_lscale(self.f("lscale.inp.101"), self.cfg.ktot)
        names = ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar")
        for j, k in enumerate(names):
            self.assertTrue(np.array_equal(got[k], ref[:, j + 1]), k)
        self.assertTrue(np.array_equal(got["height"], ref[:, 0]))

    def test_ibm_counts_match_namoptions_all_directions(self):
        for x in "uvwc":
            for kind, fn in (("nsolpts", "solid"), ("nbndpts", "fluid_boundary")):
                n = self.cfg.counts[f"{kind}_{x}"]
                self.assertEqual(len(legacy.read_ijk(self.f(f"{fn}_{x}.txt"))), n, (fn, x))
            n = self.cfg.counts[f"nfctsecs_{x}"]
            got = legacy.read_facet_sections(self.f(f"facet_sections_{x}.txt"), n)
            self.assertEqual(len(got["secfacids"]), n, x)

    def test_row_count_ignores_interior_blank_lines(self):
        p = _write("blank.txt", "# h\n1 2 3\n\n4 5 6\n\n")
        self.assertEqual(legacy.read_ijk(p).tolist(), [[1, 2, 3], [4, 5, 6]])

    def test_short_prof_raises_naming_file(self):
        with self.assertRaisesRegex(EOFError, "prof.inp.101"):
            legacy.read_prof(self.f("prof.inp.101"), self.cfg.ktot + 1)


class TestIBM(_CaseMixin, unittest.TestCase):
    def test_ijk_matches_loadtxt_and_namoptions_count(self):
        n = self.cfg.counts["nsolpts_u"]
        got = legacy.read_ijk(self.f("solid_u.txt"), n)
        ref = np.loadtxt(self.f("solid_u.txt"), skiprows=1, dtype=np.int64, ndmin=2)
        self.assertEqual((got.dtype, got.shape), (np.int32, (n, 3)))
        self.assertTrue(np.array_equal(got, ref))
        self.assertTrue(np.array_equal(legacy.read_ijk(self.f("solid_u.txt")), ref))

    def test_facet_sections(self):
        n = self.cfg.counts["nfctsecs_u"]
        got = legacy.read_facet_sections(self.f("facet_sections_u.txt"), n)
        ref = np.loadtxt(self.f("facet_sections_u.txt"), skiprows=1, ndmin=2)
        self.assertEqual(len(got["secfacids"]), n)
        self.assertTrue(np.array_equal(got["secfacids"], ref[:, 0].astype(np.int32)))
        self.assertTrue(np.array_equal(got["secareas"], ref[:, 1]))
        self.assertTrue(np.array_equal(got["secbndptids"], ref[:, 2].astype(np.int32)))
        self.assertTrue(np.array_equal(got["bnddst"], ref[:, 3]))

    def test_truncated_file_raises_naming_file_and_line(self):
        p = self.f("solid_u.txt")
        lines = p.read_text().splitlines(keepends=True)
        p.write_text("".join(lines[:100]))
        with self.assertRaisesRegex(EOFError, r"solid_u\.txt:\d+"):
            legacy.read_ijk(p, self.cfg.counts["nsolpts_u"])

    def test_more_rows_than_count_warns_and_reads_count(self):
        with self.assertWarnsRegex(UserWarning, "solid_u.txt"):
            got = legacy.read_ijk(self.f("solid_u.txt"), 10)
        self.assertEqual(got.shape, (10, 3))

    def test_zero_points(self):
        tmp, d = copy_case(CASES / "526")
        self.addCleanup(tmp.cleanup)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self.assertEqual(legacy.read_ijk(d / "solid_c.txt", 0).shape, (0, 3))
            self.assertEqual(legacy.read_ijk(d / "solid_c.txt").shape, (0, 3))


class TestVegetation(unittest.TestCase):
    def setUp(self):
        tmp, self.dir = copy_case(CASES / "526")
        self.addCleanup(tmp.cleanup)

    def test_veg(self):
        ijk = legacy.read_veg(self.dir / "veg.inp.526")
        ref = np.loadtxt(self.dir / "veg.inp.526", skiprows=1, dtype=np.int64)
        self.assertTrue(np.array_equal(ijk, ref))
        n = len(ref)
        par = legacy.read_veg_params(self.dir / "veg_params.inp.526", n)
        pref = np.loadtxt(self.dir / "veg_params.inp.526", skiprows=1)
        self.assertEqual(par["id"].dtype, np.int32)
        self.assertTrue(np.array_equal(par["id"], pref[:, 0].astype(np.int32)))
        for j, k in enumerate(("lad", "cd", "ud", "dec", "lsize", "r_s")):
            self.assertTrue(np.array_equal(par[k], pref[:, j + 1]), k)
        with self.assertWarns(UserWarning):  # file holds more rows; solver ignores them
            sv = legacy.read_sveg(self.dir / "sveg.inp.526", n)
        self.assertTrue(np.array_equal(sv, np.loadtxt(self.dir / "sveg.inp.526", skiprows=1)[:n]))

    def test_sveg_surplus_rows_warn(self):
        with self.assertWarnsRegex(UserWarning, "sveg.inp.526"):
            legacy.read_sveg(self.dir / "sveg.inp.526", 5)

    def test_veg_with_trailing_garbage_falls_back_to_count(self):
        p = _write("veg.inp.y", "# h\n1 2 3\n4 5 6\n\n")
        self.assertEqual(legacy.read_veg(p).shape, (2, 3))

    def test_veg_count_stops_at_first_failure(self):
        p = _write("veg.inp.x", "# h\n1 2 3\n4 5 6\nend\n7 8 9\n")
        self.assertEqual(legacy.read_veg(p).tolist(), [[1, 2, 3], [4, 5, 6]])

    def test_short_veg_params_raises(self):
        with self.assertRaisesRegex(EOFError, "veg_params.inp.526"):
            legacy.read_veg_params(self.dir / "veg_params.inp.526", 10**6)


class TestTimedep(unittest.TestCase):
    ktot = 3

    def test_surf(self):
        p = _write("surf", "# h1\n# h2\n0 1 2 3 4 5\n60 1.5 2.5 3.5 4.5 5.5\n")
        got = legacy.read_timedepsurf(p, 2)
        self.assertEqual(got["time"].tolist(), [0.0, 60.0])
        self.assertEqual(got["bctfz"].tolist(), [5.0, 5.5])
        self.assertEqual(got["bctfxm"].tolist(), [1.0, 1.5])

    def test_short_surf_and_lw_raise(self):
        p = _write("surf2", "# h1\n# h2\n0 1 2 3 4 5\n")
        with self.assertRaisesRegex(EOFError, "surf2"):
            legacy.read_timedepsurf(p, 2)
        p = _write("lw2", "# h1\n# h2\n0 300\n")
        with self.assertRaisesRegex(EOFError, "lw2"):
            legacy.read_timedeplw(p, 2)

    def test_lw(self):
        got = legacy.read_timedeplw(_write("lw", "# a\n# b\n0 300.5\n3600 310.25d0\n"), 2)
        self.assertEqual((got["time"].tolist(), got["skyLW"].tolist()), ([0.0, 3600.0], [300.5, 310.25]))

    def test_nudge(self):
        txt = "# header\n"
        for t in (0.0, 600.0):
            txt += f"# {t}\n"
            for k in range(self.ktot):
                txt += f"{k + 0.5} {t + k} {t + k + .1} {t + k + .2} {t + k + .3}\n"
        got = legacy.read_timedepnudge(_write("nudge", txt), 2, self.ktot)
        self.assertEqual(got["time"].tolist(), [0.0, 600.0])
        self.assertEqual(got["thl"].shape, (2, self.ktot))
        self.assertEqual(got["v"][1].tolist(), [600.3, 601.3, 602.3])
        self.assertEqual(got["height"][0].tolist(), [0.5, 1.5, 2.5])
        with self.assertWarnsRegex(UserWarning, "ntimedepnudge"):
            again = legacy.read_timedepnudge(_write("nudge", txt), None, self.ktot)
        self.assertTrue(np.array_equal(again["u"], got["u"]))

    def test_sw(self):
        p = _write("sw", "# h\n0 3600 7200\n1 2 3\n4 5 6\n")
        got = legacy.read_timedepsw(p, 3, 2)
        self.assertEqual(got["time"].tolist(), [0.0, 3600.0, 7200.0])
        self.assertEqual(got["netsw"].tolist(), [[1, 2, 3], [4, 5, 6]])
        with self.assertRaises(EOFError):
            legacy.read_timedepsw(p, 3, 3)
        with self.assertWarnsRegex(UserWarning, "sw"):
            legacy.read_timedepsw(p, 3, 1)

    def test_sveg_counts_from_file_when_absent(self):
        p = _write("sveg", "# h\n0 3600\n1 2\n3 4\n5 6\n")
        with self.assertWarnsRegex(UserWarning, "ntimedepsw"):
            got = legacy.read_timedepsveg(p)
        self.assertEqual(got["sveg"].shape, (3, 2))
        self.assertEqual(got["sveg"][2].tolist(), [5.0, 6.0])
        self.assertEqual(legacy.read_timedepsveg(p, 2)["time"].tolist(), [0.0, 3600.0])


class TestSignature(_CaseMixin, unittest.TestCase):
    def test_keys_and_types_follow_schema(self):
        for kind, spec in FILES.items():
            sig = build_signature(self.cfg, self.dir, kind)
            self.assertEqual(tuple(sig), spec.sig_items)
            for k, v in sig.items():
                want = {"int": int, "double": float, "str": str}[ATTR_TYPES[k]]
                self.assertIs(type(v), want, k)

    def test_values_and_geometry_hash(self):
        sig = build_signature(self.cfg, self.dir, "udales")
        self.assertEqual((sig["sig_itot"], sig["sig_ktot"], sig["sig_nsv"], sig["sig_libm"]),
                         (self.cfg.itot, 64, 1, 1))
        self.assertEqual(sig["sig_geometry_file"], "geom.101.STL")
        self.assertEqual(sig["sig_geometry_sha256"],
                         hashlib.sha256(self.f("geom.101.STL").read_bytes()).hexdigest())

    def test_missing_geometry_gives_empty_hash(self):
        self.f("geom.101.STL").unlink()
        sig = build_signature(self.cfg, self.dir, "udales")
        self.assertEqual((sig["sig_geometry_file"], sig["sig_geometry_sha256"]), ("geom.101.STL", ""))

    def test_compare(self):
        sig = build_signature(self.cfg, self.dir, "udales")
        self.assertEqual(compare_signature(dict(sig), sig), [])
        bad = dict(sig, sig_itot=self.cfg.itot + 1, sig_xlen=sig["sig_xlen"] * 2)
        msgs = compare_signature(bad, sig)
        self.assertIn(f"sig_itot: file {self.cfg.itot + 1}, namoptions {self.cfg.itot}", msgs)
        self.assertEqual(len(msgs), 2)
        self.assertTrue(msgs[1].startswith("sig_xlen"))
        self.assertEqual(compare_signature(dict(sig, sig_geometry_sha256=""), sig), [])
        self.assertEqual(len(compare_signature(dict(sig, sig_geometry_sha256="ab"), sig)), 1)
        self.assertEqual(len(compare_signature({}, {"sig_ktot": 4})), 1)
        self.assertEqual(len(compare_signature({"sig_xlen": "256.0"}, {"sig_xlen": 256.0})), 1)


class TestOtherCases(unittest.TestCase):
    def test_300_prof_and_lscale(self):
        tmp, d = copy_case(CASES / "300")
        self.addCleanup(tmp.cleanup)
        k = load_case_config(d).ktot
        ref = np.loadtxt(d / "prof.inp.300", skiprows=2, ndmin=2)
        got = legacy.read_prof(d / "prof.inp.300", k)
        self.assertTrue(np.array_equal(got["tke"], ref[:, 5]))
        ls = np.loadtxt(d / "lscale.inp.300", skiprows=2, ndmin=2)
        self.assertTrue(np.array_equal(legacy.read_lscale(d / "lscale.inp.300", k)["thlpcar"], ls[:, 9]))

    def test_064_ibm_and_config(self):
        tmp, d = copy_case(CASES / "064")
        self.addCleanup(tmp.cleanup)
        c = load_case_config(d)
        for x in "uvwc":
            n = c.counts[f"nsolpts_{x}"]
            ref = np.loadtxt(d / f"solid_{x}.txt", skiprows=1, dtype=np.int64, ndmin=2)
            got = legacy.read_ijk(d / f"solid_{x}.txt", n)
            self.assertTrue(np.array_equal(got, ref.reshape(-1, 3)), x)
        self.assertEqual(c.stl_file, "geom.064.stl")


if __name__ == "__main__":
    unittest.main()
