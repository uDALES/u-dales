"""Rev.-4 four-file layout (issue #437 rewrite): udales, udales_forcing, veg, veg_forcing."""
import hashlib
import json
import logging
import os
import tempfile
import types
import unittest
import warnings
from pathlib import Path

import numpy as np

from _common import REPO_ROOT, LegacyTree, copy_case
from udbase_inputs import convert
from udbase_inputs.convert import ConvertRefused
from udbase_inputs.legacy import load_case_config
from udbase_inputs.ncio import read_input_file, write_input_file
from udbase_inputs.schema import (
    FILES,
    file_name,
    group_path,
    schema_markdown,
    signature_id,
    var_name,
)
from udbase_inputs.signature import build_signature

CASES = LegacyTree("tests/cases")        # text inputs as of REF (see _common.legacy_case)
NZ = 4


def _case(test, source):
    tmp, d = copy_case(source)
    test.addCleanup(tmp.cleanup)
    return d


def _convert(*a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return convert.convert_case(*a, **k)


def _warns(fn, *a, **k):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = fn(*a, **k)
    return out, [str(x.message) for x in w]


def _sig(kind):
    base = {"sig_itot": 8, "sig_jtot": 4, "sig_ktot": NZ, "sig_xlen": 16.0, "sig_ylen": 8.0}
    if kind == "udales":
        base.update(sig_nsv=0, sig_libm=1, sig_geometry_file="", sig_geometry_sha256="")
    if kind == "veg":
        base.update(sig_tree_source="trees.inp.1", sig_tree_source_sha256="")
    return base


def _attrs(kind, **extra):
    a = {"sig_itot": 8, "sig_jtot": 4, "sig_ktot": NZ, "sig_xlen": 16.0, "sig_ylen": 8.0,
         "source_files": "[]", "created_by": "test"}
    a.update(_sig(kind))
    if kind in ("udales_forcing", "veg_forcing"):
        a["component_signature_id"] = "0" * 64
    if kind == "veg":
        a.update(grid_itot=8, grid_jtot=4, grid_ktot=NZ, grid_dx=2.0, grid_dy=2.0)
    a.update(extra)
    return a


def _veg(n):
    d = {"i": np.ones(n, "i4"), "j": np.ones(n, "i4"), "k": np.ones(n, "i4"),
         "id": np.ones(n, "i4"), "zt": np.arange(NZ) + 0.5}
    d.update({x: np.zeros(n) for x in ("lad", "cd", "ud", "dec", "lsize", "r_s")})
    return {"/": d}


class TestSchema(unittest.TestCase):
    def test_kinds_and_file_names(self):
        self.assertEqual(
            set(FILES),
            {"udales", "udales_forcing", "veg", "veg_forcing",
             "geometry", "seb", "seb_forcing"},
        )
        self.assertEqual(file_name("udales_forcing", "101"), "udales_forcing.nc.inp.101")
        self.assertEqual(file_name("veg_forcing", "7"), "veg_forcing.nc.inp.7")
        self.assertEqual(file_name("geometry", "101"), "geometry.nc.inp.101")
        self.assertEqual(file_name("seb", "101"), "seb.nc.inp.101")
        self.assertEqual(file_name("seb_forcing", "101"), "seb_forcing.nc.inp.101")

    def test_geometry_seb_and_seb_forcing(self):
        geom_gs = {g.path: g for g in FILES["geometry"].groups}
        self.assertEqual(
            set(geom_gs),
            {group_path("geometry", "facets"), group_path("geometry", "viewfactors")},
        )
        self.assertFalse(geom_gs[group_path("geometry", "facets")].optional)
        self.assertTrue(geom_gs[group_path("geometry", "viewfactors")].optional)
        self.assertEqual(
            geom_gs[group_path("geometry", "viewfactors")].group_attrs,
            ("geometry_signature_id",),
        )

        seb_gs = {g.path: g for g in FILES["seb"].groups}
        self.assertEqual(
            set(seb_gs),
            {group_path("seb", "materials"), group_path("seb", "init")},
        )
        self.assertFalse(seb_gs[group_path("seb", "materials")].optional)
        self.assertTrue(seb_gs[group_path("seb", "init")].optional)

        sf_gs = {g.path: g for g in FILES["seb_forcing"].groups}
        self.assertEqual(
            set(sf_gs),
            {group_path("seb_forcing", "sw"), group_path("seb_forcing", "lw")},
        )
        self.assertTrue(all(g.optional for g in sf_gs.values()))
        self.assertEqual(FILES["seb_forcing"].component, "seb")

    def test_udales_has_only_init_and_ibm(self):
        paths = {g.path for g in FILES["udales"].groups}
        self.assertEqual(paths, {"/init", "/ibm", "/ibm/u", "/ibm/v", "/ibm/w", "/ibm/c"})

    def test_udales_forcing_groups(self):
        gs = {g.path: g for g in FILES["udales_forcing"].groups}
        self.assertEqual(set(gs), {"/largescale", "/surf", "/nudge"})
        self.assertTrue(all(g.optional for g in gs.values()))
        ls = gs["/largescale"]
        self.assertEqual(ls.dims, ("time_largescale",))
        by = {v.name: v for v in ls.vars}
        self.assertEqual(by["time_largescale"].dims, ("time_largescale",))
        self.assertFalse(by["time_largescale"].optional)
        for n in ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar"):
            self.assertEqual(by[n].dims, ("time_largescale", "zt"))
            self.assertTrue(by[n].optional)
        self.assertEqual(ls.var_rule, "free")
        self.assertEqual(gs["/surf"].dims, ("time_surf",))
        self.assertEqual(gs["/nudge"].dims, ("time_nudge",))
        self.assertEqual(FILES["udales_forcing"].root_dims, ("zt",))

    def test_veg_and_veg_forcing(self):
        v = FILES["veg"]
        self.assertEqual(v.root_dims, ("nvegpts", "zt"))
        names = [x.name for x in v.groups[0].vars]
        self.assertEqual(names, ["i", "j", "k", "id", "lad", "cd", "ud", "dec", "lsize",
                                 "r_s", "zt"])
        self.assertNotIn("sveg", names)
        self.assertEqual(v.sig_items[-2:], ("sig_tree_source", "sig_tree_source_sha256"))
        vf = FILES["veg_forcing"]
        g = vf.groups[0]
        self.assertEqual((g.path, g.dims), ("/sw", ("time_sw",)))
        self.assertEqual([(x.name, x.dims) for x in g.vars],
                         [("time_sw", ("time_sw",)), ("sw", ("time_sw", "nvegpts"))])
        self.assertFalse(g.optional)

    def test_signature_items(self):
        self.assertNotIn("sig_nsv", FILES["udales_forcing"].sig_items)
        self.assertNotIn("sig_geometry_file", FILES["veg"].sig_items)

    def test_markdown(self):
        md = schema_markdown()
        for w in ("udales_forcing.nc.inp.NNN", "veg_forcing.nc.inp.NNN",
                  "geometry.nc.inp.NNN", "seb.nc.inp.NNN", "seb_forcing.nc.inp.NNN",
                  "/largescale", "time_largescale", "time_sw", "`sw`", "sig_tree_source",
                  "/facets", "/viewfactors", "/materials", "/lw", "time_lw", "skyLW", "netsw"):
            self.assertIn(w, md)
        for gone in ("timedep.nc.inp", "/forcing`", "| `sveg`"):
            self.assertNotIn(gone, md)


class TestSignatureId(unittest.TestCase):
    def test_canonical_json_hash(self):
        sig = {"sig_ktot": 4, "sig_itot": 8, "sig_xlen": 16.0, "sig_geometry_file": "g.stl"}
        want = hashlib.sha256(
            b'{"sig_geometry_file":"g.stl","sig_itot":8,"sig_ktot":4,"sig_xlen":16.0}'
        ).hexdigest()
        self.assertEqual(signature_id(sig), want)
        self.assertNotEqual(signature_id({**sig, "sig_itot": 9}), want)
        import numpy
        self.assertEqual(signature_id({**sig, "sig_itot": numpy.int32(8),
                                       "sig_xlen": numpy.float64(16.0)}), want)

    def test_writer_adds_and_checks_signature_id(self):
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "veg.nc.inp.1")
            write_input_file(p, "veg", _veg(2), _attrs("veg"))
            attrs = read_input_file(p)[2]
            sig = {k: attrs[k] for k in FILES["veg"].sig_items}
            self.assertEqual(attrs["signature_id"], signature_id(sig))
            with self.assertRaisesRegex(ValueError, "signature_id"):
                write_input_file(p, "veg", _veg(2), _attrs("veg", signature_id="f" * 64))

    def test_build_signature_tree_source(self):
        d = Path(tempfile.mkdtemp())
        self.addCleanup(lambda: __import__("shutil").rmtree(d))
        (d / "namoptions.001").write_text(
            "&RUN\nitot=8\njtot=4\nktot=4\n/\n&DOMAIN\nxlen=16.\nylen=8.\n/\n"
            "&INPS\nltreesfile = .true.\ntreesfile = trees.inp.001\n/\n")
        cfg = load_case_config(d)
        self.assertEqual(cfg.treesfile, "trees.inp.001")
        sig = build_signature(cfg, d, "veg")
        self.assertEqual(sig["sig_tree_source"], "trees.inp.001")
        self.assertEqual(sig["sig_tree_source_sha256"], "")
        (d / "trees.inp.001").write_text("x\n")
        sig = build_signature(cfg, d, "veg")
        self.assertEqual(sig["sig_tree_source_sha256"],
                         hashlib.sha256(b"x\n").hexdigest())
        self.assertNotIn("sig_nsv", build_signature(cfg, d, "udales_forcing"))


class TestWriter(unittest.TestCase):
    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.addCleanup(self._td.cleanup)
        self.dir = self._td.name

    def p(self, kind):
        return os.path.join(self.dir, file_name(kind, "001"))

    def test_largescale_roundtrip_and_optionality(self):
        ls = {"time_largescale": np.zeros(1), "ug": np.ones((1, NZ))}
        write_input_file(self.p("udales_forcing"), "udales_forcing", {"/largescale": ls},
                         _attrs("udales_forcing"))
        got = read_input_file(self.p("udales_forcing"))[1]["/largescale"]
        self.assertEqual(got["ug"].shape, (1, NZ))
        with self.assertRaisesRegex(ValueError, "time_largescale"):
            write_input_file(self.p("udales_forcing"), "udales_forcing",
                             {"/largescale": {"ug": np.ones((1, NZ))}},
                             _attrs("udales_forcing"))
        with self.assertRaisesRegex(ValueError, "zt"):
            write_input_file(self.p("udales_forcing"), "udales_forcing",
                             {"/largescale": {"time_largescale": np.zeros(1),
                                              "ug": np.ones((1, NZ + 1))}},
                             _attrs("udales_forcing"))

    def test_surf_nudge_in_forcing_file(self):
        data = {"/surf": {n: np.zeros(2) for n in ("time_surf", "bctfxm", "bctfxp", "bctfym",
                                                    "bctfyp", "bctfz")},
                "/nudge": {"time_nudge": np.zeros(3),
                           **{n: np.zeros((3, NZ)) for n in ("thl", "qt", "u", "v")}}}
        write_input_file(self.p("udales_forcing"), "udales_forcing", data,
                         _attrs("udales_forcing"))
        self.assertEqual(set(read_input_file(self.p("udales_forcing"))[1]), set(data))

    def test_veg_roundtrip_with_grid_description(self):
        import netCDF4
        write_input_file(self.p("veg"), "veg", _veg(3), _attrs("veg"))
        with netCDF4.Dataset(self.p("veg")) as ds:
            self.assertEqual({k: ds.getncattr(k) for k in
                              ("grid_itot", "grid_jtot", "grid_ktot", "grid_dx", "grid_dy")},
                             {"grid_itot": 8, "grid_jtot": 4, "grid_ktot": NZ,
                              "grid_dx": 2.0, "grid_dy": 2.0})
            self.assertEqual(ds["zt"].dimensions, ("zt",))
            self.assertEqual(len(ds.dimensions["zt"]), NZ)
            self.assertEqual(len(ds.dimensions["nvegpts"]), 3)

    def test_veg_grid_attrs_required_and_consistent(self):
        a = _attrs("veg")
        del a["grid_dx"]
        with self.assertRaisesRegex(ValueError, "grid_dx"):
            write_input_file(self.p("veg"), "veg", _veg(2), a)
        with self.assertRaisesRegex(ValueError, "grid_itot"):
            write_input_file(self.p("veg"), "veg", _veg(2), _attrs("veg", grid_itot=9))
        with self.assertRaisesRegex(ValueError, "grid_dx"):
            write_input_file(self.p("veg"), "veg", _veg(2), _attrs("veg", grid_dx=2.5))
        bad = _veg(2)
        bad["/"]["zt"] = np.zeros(NZ + 1)
        with self.assertRaisesRegex(ValueError, "zt"):
            write_input_file(self.p("veg"), "veg", bad, _attrs("veg"))
        bad = _veg(2)
        bad["/"]["sveg"] = np.zeros(2)
        with self.assertRaisesRegex(ValueError, "sveg"):
            write_input_file(self.p("veg"), "veg", bad, _attrs("veg"))

    def test_veg_forcing_roundtrip(self):
        import netCDF4
        d = {"/sw": {"time_sw": np.zeros(1), "sw": np.arange(5.0).reshape(1, 5)}}
        write_input_file(self.p("veg_forcing"), "veg_forcing", d, _attrs("veg_forcing"))
        with netCDF4.Dataset(self.p("veg_forcing")) as ds:
            self.assertEqual(ds["/sw/sw"].dimensions, ("time_sw", "nvegpts"))
            self.assertEqual(len(ds.dimensions["nvegpts"]), 5)
            self.assertEqual(ds["/sw/sw"].units, "W m-3")
            self.assertEqual(ds.getncattr("component_signature_id"), "0" * 64)
        a = _attrs("veg_forcing")
        del a["component_signature_id"]
        with self.assertRaisesRegex(ValueError, "component_signature_id"):
            write_input_file(self.p("veg_forcing"), "veg_forcing", d, a)

    def test_component_signature_id_only_on_forcing_kinds(self):
        with self.assertRaisesRegex(ValueError, "component_signature_id"):
            write_input_file(self.p("veg"), "veg", _veg(1),
                             _attrs("veg", component_signature_id="0" * 64))

    def _cfg(self):
        return types.SimpleNamespace(expnr="001")

    def _pairs(self):
        convert._check_pairs(Path(self.dir), self._cfg(), [])

    def test_nvegpts_pair_check_names_both_files(self):
        write_input_file(self.p("veg"), "veg", _veg(5), _attrs("veg"))
        write_input_file(self.p("veg_forcing"), "veg_forcing",
                         {"/sw": {"time_sw": np.zeros(1), "sw": np.ones((1, 5))}},
                         _attrs("veg_forcing"))
        self._pairs()
        write_input_file(self.p("veg_forcing"), "veg_forcing",
                         {"/sw": {"time_sw": np.zeros(1), "sw": np.ones((1, 6))}},
                         _attrs("veg_forcing"))
        with self.assertRaises(ValueError) as cm:
            self._pairs()
        for part in (self.p("veg_forcing"), self.p("veg"), "nvegpts", "5", "6"):
            self.assertIn(part, str(cm.exception))

    def test_zt_pair_check_names_both_files(self):
        ud = {"/init": {n: np.zeros(NZ) for n in ("zt", "thl", "qt", "u", "v", "tke")}}
        write_input_file(self.p("udales"), "udales", ud, _attrs("udales", sig_nsv=0))
        write_input_file(self.p("udales_forcing"), "udales_forcing",
                         {"/largescale": {"time_largescale": np.zeros(1)}},
                         _attrs("udales_forcing"))
        self._pairs()
        write_input_file(self.p("udales_forcing"), "udales_forcing",
                         {"/largescale": {"time_largescale": np.zeros(1)}},
                         _attrs("udales_forcing", sig_ktot=NZ + 1))
        with self.assertRaisesRegex(ValueError, "zt") as cm:
            self._pairs()
        for part in (self.p("udales_forcing"), self.p("udales")):
            self.assertIn(part, str(cm.exception))

    def test_component_signature_check_names_both(self):
        write_input_file(self.p("veg"), "veg", _veg(2), _attrs("veg"))
        vid = read_input_file(self.p("veg"))[2]["signature_id"]
        write_input_file(self.p("veg_forcing"), "veg_forcing",
                         {"/sw": {"time_sw": np.zeros(1), "sw": np.ones((1, 2))}},
                         _attrs("veg_forcing", component_signature_id=vid))
        convert._check_stale_forcing(Path(self.dir), self._cfg(), [])
        write_input_file(self.p("veg_forcing"), "veg_forcing",
                         {"/sw": {"time_sw": np.zeros(1), "sw": np.ones((1, 2))}},
                         _attrs("veg_forcing"))
        with self.assertRaises(ValueError) as cm:
            convert._check_stale_forcing(Path(self.dir), self._cfg(), [])
        for part in (self.p("veg_forcing"), self.p("veg"), "signature_id"):
            self.assertIn(part, str(cm.exception))


class TestConvert(unittest.TestCase):
    def test_101_writes_udales_and_forcing(self):
        d = _case(self, CASES / "101")
        out = _convert(d)
        self.assertEqual(sorted(p.name for p in out),
                         ["geometry.nc.inp.101", "seb.nc.inp.101",
                          "udales.nc.inp.101", "udales_forcing.nc.inp.101"])
        ud = read_input_file(d / "udales.nc.inp.101")
        uf = read_input_file(d / "udales_forcing.nc.inp.101")
        geom = read_input_file(d / "geometry.nc.inp.101")
        seb = read_input_file(d / "seb.nc.inp.101")
        self.assertEqual(set(ud[1]), {"/init", "/ibm/u", "/ibm/v", "/ibm/w", "/ibm/c"})
        self.assertEqual(set(uf[1]), {"/largescale"})
        self.assertEqual(set(geom[1]), {group_path("geometry", "facets")})
        self.assertEqual(set(seb[1]), {group_path("seb", "materials"), group_path("seb", "init")})
        ls = uf[1]["/largescale"]
        self.assertEqual(ls["time_largescale"].tolist(), [0.0])
        cfg = load_case_config(d)
        self.assertEqual(ls["ug"].shape, (1, cfg.ktot))
        from udbase_inputs import legacy
        raw = legacy.read_lscale(d / "lscale.inp.101", cfg.ktot)
        for k in ("ug", "pgx", "thlpcar"):
            np.testing.assert_array_equal(ls[k][0], raw[k])
        self.assertEqual(uf[2]["component_signature_id"], ud[2]["signature_id"])
        self.assertEqual(ud[2]["signature_id"],
                         signature_id({k: ud[2][k] for k in FILES["udales"].sig_items}))
        self.assertEqual(uf[2]["signature_id"],
                         signature_id({k: uf[2][k] for k in FILES["udales_forcing"].sig_items}))

    def test_526_writes_veg_and_veg_forcing(self):
        d = _case(self, CASES / "526")
        out = _convert(d)
        self.assertEqual(sorted(p.name for p in out),
                         ["geometry.nc.inp.526", "seb.nc.inp.526", "seb_forcing.nc.inp.526",
                          "udales.nc.inp.526", "udales_forcing.nc.inp.526", "veg.nc.inp.526",
                          "veg_forcing.nc.inp.526"])
        veg = read_input_file(d / "veg.nc.inp.526")
        vf = read_input_file(d / "veg_forcing.nc.inp.526")
        seb = read_input_file(d / "seb.nc.inp.526")
        sf = read_input_file(d / "seb_forcing.nc.inp.526")
        self.assertEqual(sf[2]["component_signature_id"], seb[2]["signature_id"])
        cfg = load_case_config(d)
        n = veg[1]["/"]["i"].shape[0]
        self.assertNotIn("sveg", veg[1]["/"])
        self.assertEqual(veg[1]["/"]["zt"].shape, (cfg.ktot,))
        prof = np.loadtxt(d / "prof.inp.526", skiprows=2, usecols=0)
        np.testing.assert_array_equal(veg[1]["/"]["zt"], prof)
        a = veg[2]
        self.assertEqual((a["grid_itot"], a["grid_jtot"], a["grid_ktot"]),
                         (cfg.itot, cfg.jtot, cfg.ktot))
        self.assertEqual(a["grid_dx"], cfg.xlen / cfg.itot)
        self.assertEqual(a["grid_dy"], cfg.ylen / cfg.jtot)
        self.assertEqual(a["sig_tree_source"], cfg.treesfile)
        sw = vf[1]["/sw"]
        self.assertEqual(sw["sw"].shape, (1, n))
        self.assertEqual(sw["time_sw"].tolist(), [0.0])
        self.assertEqual(vf[2]["component_signature_id"], a["signature_id"])

    def test_timedep_text_never_converted_or_removed(self):
        d = _case(self, CASES / "101")
        nfcts = load_case_config(d).nfcts
        sw_rows = "".join("10.0 20.0\n" for _ in range(nfcts))
        (d / "timedepsw.inp.101").write_text("# h\n0 60\n" + sw_rows)
        (d / "timedeplw.inp.101").write_text("# a\n# b\n0 300.5\n60 310.25\n")
        (d / "timedepsveg.inp.101").write_text("# h\n0 60\n")
        logger = logging.getLogger("udbase_inputs.convert")
        with self.assertLogs(logger, "INFO") as cm:
            out = _convert(d, remove_text=True)
        self.assertEqual(sorted(p.name for p in out),
                         ["geometry.nc.inp.101", "seb.nc.inp.101", "seb_forcing.nc.inp.101",
                          "udales.nc.inp.101", "udales_forcing.nc.inp.101"])
        # timedepsw and timedeplw are converted to seb_forcing.nc.inp and removed
        self.assertFalse((d / "timedepsw.inp.101").exists())
        self.assertFalse((d / "timedeplw.inp.101").exists())
        sf = read_input_file(d / "seb_forcing.nc.inp.101")[1]
        self.assertEqual(set(sf), {group_path("seb_forcing", "sw"), group_path("seb_forcing", "lw")})
        self.assertEqual(sf[group_path("seb_forcing", "sw")][var_name("seb_forcing", "sw", "netsw")].shape,
                         (2, nfcts))
        self.assertEqual(sf[group_path("seb_forcing", "lw")][var_name("seb_forcing", "lw", "skyLW")].tolist(),
                         [300.5, 310.25])
        # timedepsveg stays text: never converted, never removed
        self.assertTrue((d / "timedepsveg.inp.101").exists())
        info = [m for m in cm.output if "timedepsveg" in m]
        self.assertEqual(len(info), 1, cm.output)
        self.assertFalse((d / "timedep.nc.inp.101").exists())
        self.assertFalse((d / "lscale.inp.101").exists())

    def test_surf_nudge_go_to_forcing_file_with_switch_warnings(self):
        d = _case(self, CASES / "300")
        (d / "timedepsurf.inp.300").write_text("# a\n# b\n0 1 2 3 4 5\n60 6 7 8 9 10\n")
        out, w = _warns(convert.convert_case, d)
        self.assertEqual([p.name for p in out],
                         ["udales.nc.inp.300", "udales_forcing.nc.inp.300"])
        data = read_input_file(d / "udales_forcing.nc.inp.300")[1]
        self.assertIn("/surf", data)
        self.assertEqual(data["/surf"]["time_surf"].tolist(), [0.0, 60.0])
        self.assertTrue(any("udales_forcing.nc.inp.300" in m and "/surf" in m
                            and "ltimedepsurf = .false." in m for m in w), w)

    def test_forcing_only_when_lscale_exists(self):
        d = _case(self, CASES / "101")
        (d / "lscale.inp.101").unlink()
        out = _convert(d)
        self.assertEqual(sorted(p.name for p in out),
                         ["geometry.nc.inp.101", "seb.nc.inp.101", "udales.nc.inp.101"])
        self.assertFalse((d / "udales_forcing.nc.inp.101").exists())

    def test_veg_forcing_needs_n_from_veg_and_checks_component(self):
        d = _case(self, CASES / "526")
        _convert(d, kinds=["veg", "veg_forcing"])
        # a stale veg_forcing built for another veg file is detected on merge
        veg = d / "veg.nc.inp.526"
        data = read_input_file(veg)
        with self.assertRaises(ConvertRefused):
            _convert(d, kinds=["veg_forcing"])
        (d / "veg_forcing.nc.inp.526").unlink()
        out = _convert(d, kinds=["veg_forcing"])
        vf = read_input_file(out[0])
        self.assertEqual(vf[2]["component_signature_id"], data[2]["signature_id"])

    def test_veg_forcing_without_any_veg_points_source(self):
        d = _case(self, CASES / "300")
        (d / "sveg.inp.300").write_text("# h\n1.0\n")
        with self.assertRaisesRegex(ValueError, r"sveg\.inp\.300.*veg\.inp\.300|veg\.nc\.inp\.300"):
            _convert(d, kinds=["veg_forcing"])

    def test_nvegpts_mismatch_between_veg_and_veg_forcing(self):
        d = _case(self, CASES / "300")
        (d / "veg.inp.300").write_text("# h\n1 1 1\n2 1 1\n")
        (d / "veg_params.inp.300").write_text(
            "# h\n1 .1 .2 .3 .4 .5 .6\n2 .1 .2 .3 .4 .5 .6\n")
        (d / "sveg.inp.300").write_text("# h\n1.0\n2.0\n")
        out = _convert(d)
        self.assertIn("veg_forcing.nc.inp.300", [p.name for p in out])
        sw = read_input_file(d / "veg_forcing.nc.inp.300")[1]["/sw"]["sw"]
        self.assertEqual(sw.tolist(), [[1.0, 2.0]])

    def test_ltrees_switch_warning_covers_both_veg_files(self):
        d = _case(self, CASES / "300")  # ltrees = .false.
        (d / "veg.inp.300").write_text("# h\n1 1 1\n")
        (d / "veg_params.inp.300").write_text("# h\n1 .1 .2 .3 .4 .5 .6\n")
        (d / "sveg.inp.300").write_text("# h\n1.0\n")
        _, w = _warns(convert.convert_case, d)
        for f in ("veg.nc.inp.300", "veg_forcing.nc.inp.300"):
            self.assertTrue(any(f in m and "ltrees = .false." in m and "will not read" in m
                                for m in w), (f, w))

    def test_veg_zt_from_existing_udales_file_when_prof_missing(self):
        d = _case(self, CASES / "526")
        _convert(d, kinds=["udales"])
        (d / "prof.inp.526").unlink()
        out = _convert(d, kinds=["veg"])
        ud = read_input_file(d / "udales.nc.inp.526")[1]["/init"]["zt"]
        np.testing.assert_array_equal(read_input_file(out[0])[1]["/"]["zt"], ud)

    def test_veg_without_zt_source_is_an_error(self):
        d = _case(self, CASES / "526")
        (d / "prof.inp.526").unlink()
        with self.assertRaisesRegex(ValueError, r"prof\.inp\.526"):
            _convert(d, kinds=["veg"])


class TestStaleForcing(unittest.TestCase):
    def _edit(self, path, pattern, repl):
        import re
        t = path.read_text()
        t2 = re.sub(pattern, repl, t, flags=re.M)
        self.assertNotEqual(t, t2)
        path.write_text(t2)

    def _assert_stale(self, fn, forcing, comp, d):
        before = {n: (d / n).read_bytes() for n in (forcing, comp)}
        with self.assertRaises(ValueError) as cm:
            fn()
        msg = str(cm.exception)
        self.assertIn(forcing, msg)
        self.assertIn(comp, msg)
        self.assertEqual(len(__import__("re").findall(r"[0-9a-f]{64}", msg)), 2, msg)
        for w in ("delete", "reconvert", "rerun preprocessing"):
            self.assertIn(w, msg)
        for n, b in before.items():
            self.assertEqual((d / n).read_bytes(), b, n)
        self.assertEqual([n for n in os.listdir(d) if n.startswith(".")], [])

    def test_probe_a_component_rewritten_forcing_not(self):
        d = _case(self, CASES / "101")
        _convert(d)
        self._edit(d / "namoptions.101", r"^(\s*xlen\s*=\s*)\S+", r"\g<1>128")
        self._assert_stale(lambda: _convert(d, kinds=["udales"], force=True),
                           "udales_forcing.nc.inp.101", "udales.nc.inp.101", d)

    def test_probe_b_force_all_after_lscale_removed_and_stl_changed(self):
        d = _case(self, CASES / "101")
        _convert(d)
        (d / "lscale.inp.101").unlink()
        with open(d / "geom.101.STL", "ab") as f:
            f.write(b"\n")
        self._assert_stale(lambda: _convert(d, force=True),
                           "udales_forcing.nc.inp.101", "udales.nc.inp.101", d)

    def test_probe_c_veg_rewritten_veg_forcing_not(self):
        d = _case(self, CASES / "526")
        _convert(d)
        (d / "sveg.inp.526").unlink()
        with open(d / "trees.inp.526", "a") as f:
            f.write("\n")
        self._assert_stale(lambda: _convert(d, force=True),
                           "veg_forcing.nc.inp.526", "veg.nc.inp.526", d)

    def test_rewriting_both_is_fine_and_ids_agree(self):
        d = _case(self, CASES / "526")
        _convert(d)
        with open(d / "trees.inp.526", "a") as f:
            f.write("\n")
        _convert(d, force=True)
        vid = read_input_file(d / "veg.nc.inp.526")[2]["signature_id"]
        self.assertEqual(read_input_file(d / "veg_forcing.nc.inp.526")[2]
                         ["component_signature_id"], vid)


class TestHardening(unittest.TestCase):
    def test_signature_id_is_type_insensitive(self):
        a = {"sig_itot": 64, "sig_xlen": 64.0, "sig_geometry_file": ""}
        b = {"sig_itot": 64.0, "sig_xlen": 64, "sig_geometry_file": ""}
        self.assertEqual(signature_id(a), signature_id(b))
        self.assertNotEqual(signature_id(a), signature_id({**a, "sig_xlen": 64.5}))

    def test_component_signature_id_must_be_lowercase_hex64(self):
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "veg_forcing.nc.inp.1")
            d = {"/sw": {"time_sw": np.zeros(1), "sw": np.ones((1, 2))}}
            for bad in ("", "0" * 63, "G" * 64, "A" * 64, 5):
                with self.assertRaisesRegex(ValueError, "component_signature_id"):
                    write_input_file(p, "veg_forcing", d,
                                     _attrs("veg_forcing", component_signature_id=bad))
            write_input_file(p, "veg_forcing", d, _attrs("veg_forcing",
                                                         component_signature_id="ab" * 32))

    def test_reader_validates_signature_ids(self):
        import netCDF4
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "veg_forcing.nc.inp.1")
            d = {"/sw": {"time_sw": np.zeros(1), "sw": np.ones((1, 2))}}
            write_input_file(p, "veg_forcing", d, _attrs("veg_forcing",
                                                         component_signature_id="ab" * 32))
            read_input_file(p)
            for name in ("component_signature_id", "signature_id"):
                with netCDF4.Dataset(p, "a") as ds:
                    good = ds.getncattr(name)
                    ds.setncattr(name, "xyz")
                with self.assertRaisesRegex(ValueError, name):
                    read_input_file(p)
                read_input_file(p, validate=False)
                with netCDF4.Dataset(p, "a") as ds:
                    ds.setncattr(name, good)

    def test_tree_source_falls_back_to_trees_inp_expnr(self):
        d = Path(tempfile.mkdtemp())
        self.addCleanup(lambda: __import__("shutil").rmtree(d))
        (d / "namoptions.001").write_text(
            "&RUN\nitot=8\njtot=4\nktot=4\n/\n&DOMAIN\nxlen=16.\nylen=8.\n/\n")
        cfg = load_case_config(d)
        sig = build_signature(cfg, d, "veg")
        self.assertEqual((sig["sig_tree_source"], sig["sig_tree_source_sha256"]), ("", ""))
        (d / "trees.inp.001").write_text("x\n")
        sig = build_signature(cfg, d, "veg")
        self.assertEqual(sig["sig_tree_source"], "trees.inp.001")
        self.assertEqual(sig["sig_tree_source_sha256"], hashlib.sha256(b"x\n").hexdigest())

    def test_veg_zt_checked_against_disk_udales(self):
        d = _case(self, CASES / "526")
        _convert(d, kinds=["udales"])
        prof = d / "prof.inp.526"
        lines = prof.read_text().splitlines(keepends=True)
        parts = lines[2].split()
        parts[0] = "0.123"
        lines[2] = " ".join(parts) + "\n"
        prof.write_text("".join(lines))
        with self.assertRaises(ValueError) as cm:
            _convert(d, kinds=["veg"])
        for part in ("veg.nc.inp.526", "udales.nc.inp.526", "zt"):
            self.assertIn(part, str(cm.exception))

    def test_veg_index_ranges(self):
        d = _case(self, CASES / "300")
        cfg = load_case_config(d)
        (d / "veg_params.inp.300").write_text("# h\n1 .1 .2 .3 .4 .5 .6\n1 .1 .2 .3 .4 .5 .6\n")
        for pts, var, bad in ((f"{cfg.itot + 1} 1 1", "i", cfg.itot + 1),
                              (f"1 0 1", "j", 0), (f"1 1 {cfg.ktot + 1}", "k", cfg.ktot + 1)):
            (d / "veg.inp.300").write_text(f"# h\n1 1 1\n{pts}\n")
            with self.assertRaises(ValueError) as cm:
                _convert(d, kinds=["veg"])
            msg = str(cm.exception)
            self.assertIn(f"'{var}'", msg)
            self.assertIn(str(bad), msg)
            self.assertIn("veg.inp.300", msg)

    def test_itree_mode_sveg_without_forcing_warns_once(self):
        d = _case(self, CASES / "526")
        self._edit_nm(d)
        (d / "sveg.inp.526").unlink()
        _, w = _warns(convert.convert_case, d)
        hits = [m for m in w if "itree_mode = 2" in m and "veg_forcing.nc.inp" in m]
        self.assertEqual(len(hits), 1, w)
        self.assertIn("the solver will stop", hits[0])

    def _edit_nm(self, d):
        nm = d / "namoptions.526"
        t = nm.read_text()
        if "itree_mode" in t:
            import re
            t = re.sub(r"(?m)^(\s*itree_mode\s*=\s*)\S+", r"\g<1>2", t)
        else:
            t = t.replace("ltrees", "itree_mode = 2\nltrees", 1)
        nm.write_text(t)

    def test_no_warning_when_sveg_present(self):
        d = _case(self, CASES / "526")
        self._edit_nm(d)
        _, w = _warns(convert.convert_case, d)
        self.assertFalse([m for m in w if "itree_mode = 2" in m], w)
