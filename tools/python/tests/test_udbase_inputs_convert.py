import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest import mock

import numpy as np

import udbase
from _common import PYTHON_DIR, REPO_ROOT, LegacyTree, copy_case
from udbase_inputs import convert, legacy
from udbase_inputs.convert import ConvertRefused
from udbase_inputs.legacy import load_case_config
from udbase_inputs.ncio import read_input_file, unpack_names
from udbase_inputs.schema import file_name, group_path, var_name
from udbase_inputs.signature import build_signature

CASES = LegacyTree("tests/cases")        # text inputs as of REF (see _common.legacy_case)
EXAMPLES = LegacyTree("examples")
CLI = REPO_ROOT / "bin" / "ud_inp2nc"
PY = sys.executable


def _case(test, source):
    tmp, d = copy_case(source)
    test.addCleanup(tmp.cleanup)
    return d


def _leftovers(d):
    return sorted(n for n in os.listdir(d) if n.endswith(".tmp"))


def _write_small_veg(d, expnr="300"):
    (d / f"veg.inp.{expnr}").write_text("# h\n1 1 1\n2 1 1\n")
    (d / f"veg_params.inp.{expnr}").write_text("# h\n1 0.1 0.2 0.3 0.4 0.5 0.6\n2 0.1 0.2 0.3 0.4 0.5 0.6\n")


def _scalar(d, ktot, expnr="300"):
    (d / f"scalar.inp.{expnr}").write_text(
        "# h\n# h\n" + "".join(f"{k + 0.5} 1.0\n" for k in range(ktot)))


def _warns(fn, *a, **k):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = fn(*a, **k)
    return out, [str(x.message) for x in w]


def _convert(*a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return convert.convert_case(*a, **k)


class TestLegacySources(unittest.TestCase):
    def test_finds_existing_files_only(self):
        d = CASES / "101"
        src = convert.legacy_sources(d, load_case_config(d))
        self.assertEqual(set(src), {"udales", "udales_forcing", "geometry", "seb"})
        self.assertEqual({p.name for p in src["udales_forcing"]}, {"lscale.inp.101"})
        self.assertEqual({p.name for p in src["geometry"]}, {"facets.inp.101"})
        self.assertEqual({p.name for p in src["seb"]}, {"factypes.inp.101", "Tfacinit.inp.101"})
        names = {p.name for p in src["udales"]}
        self.assertIn("prof.inp.101", names)
        self.assertIn("solid_u.txt", names)
        self.assertNotIn("facets.inp.101", names)
        self.assertNotIn("Tfacinit.inp.101", names)

    def test_runonly_case_has_nothing(self):
        with tempfile.TemporaryDirectory() as t:
            Path(t, "namoptions.007").write_text("&RUN\niexpnr = 7\n/\n")
            self.assertEqual(convert.legacy_sources(t, load_case_config(t)), {})


class TestConvertCase101(unittest.TestCase):
    def setUp(self):
        self.dir = _case(self, CASES / "101")
        self.cfg = load_case_config(self.dir)

    def test_writes_udales_file_matching_text(self):
        out = _convert(self.dir)
        by_name = {p.name: p for p in out}
        self.assertEqual(
            sorted(by_name),
            ["geometry.nc.inp.101", "seb.nc.inp.101",
             "udales.nc.inp.101", "udales_forcing.nc.inp.101"],
        )
        kind, data, attrs = read_input_file(by_name["udales.nc.inp.101"])
        fdata = read_input_file(by_name["udales_forcing.nc.inp.101"])[1]
        gdata = read_input_file(by_name["geometry.nc.inp.101"])[1]
        sdata = read_input_file(by_name["seb.nc.inp.101"])[1]
        self.assertEqual(kind, "udales")
        prof = legacy.read_prof(self.dir / "prof.inp.101", self.cfg.ktot)
        for k, v in prof.items():
            np.testing.assert_array_equal(data["/init"][k], v)
        sv = legacy.read_scalar(self.dir / "scalar.inp.101", self.cfg.ktot, self.cfg.nsv)
        np.testing.assert_array_equal(data["/init"]["sv"], sv)
        ls = legacy.read_lscale(self.dir / "lscale.inp.101", self.cfg.ktot)
        for k in ("ug", "thlpcar"):
            np.testing.assert_array_equal(fdata["/largescale"][k], ls[k][None, :])
        self.assertNotIn("/forcing", data)
        fac = legacy.read_facets(self.dir / "facets.inp.101", self.cfg.nfcts)
        g_fac = group_path("geometry", "facets")
        np.testing.assert_array_equal(gdata[g_fac][var_name("geometry", "facets", "facets")], fac["facets"])
        np.testing.assert_array_equal(gdata[g_fac][var_name("geometry", "facets", "facnorm")], fac["facnorm"])
        self.assertEqual(set(sdata), {group_path("seb", "materials"), group_path("seb", "init")})
        for x in "uvwc":
            g = data[f"/ibm/{x}"]
            solid = legacy.read_ijk(self.dir / f"solid_{x}.txt", self.cfg.counts[f"nsolpts_{x}"])
            np.testing.assert_array_equal(g["solid"], solid)
            self.assertEqual(g["solid"].dtype, np.int32)
            fs = legacy.read_facet_sections(self.dir / f"facet_sections_{x}.txt",
                                            self.cfg.counts[f"nfctsecs_{x}"])
            self.assertEqual(g["sections"].shape, (len(fs["secfacids"]), 4))
            np.testing.assert_array_equal(g["sections"][:, 3], fs["bnddst"])
            self.assertIn("boundary", g)
            self.assertNotIn("fluid_boundary", g)
            self.assertEqual(set(g), {"solid", "boundary", "sections"})
        self.assertFalse((self.dir / "veg.nc.inp.101").exists())
        self.assertFalse((self.dir / "timedep.nc.inp.101").exists())

    def test_signature_and_sources(self):
        out = _convert(self.dir)
        attrs = read_input_file(out[0])[2]
        for k, v in build_signature(self.cfg, self.dir, "udales").items():
            self.assertEqual(attrs[k], v, k)
        srcs = json.loads(attrs["source_files"])
        by = {s["name"]: s["sha256"] for s in srcs}
        self.assertEqual(by["prof.inp.101"],
                         hashlib.sha256((self.dir / "prof.inp.101").read_bytes()).hexdigest())
        self.assertIn("solid_u.txt", by)
        self.assertNotIn("facets.inp.101", by)
        self.assertIn("ud_inp2nc", attrs["created_by"])

    def test_second_run_refuses_and_leaves_file(self):
        p = _convert(self.dir)[0]
        before = p.read_bytes()
        with self.assertRaisesRegex(ConvertRefused, r"udales\.nc\.inp\.101.*/init"):
            _convert(self.dir)
        self.assertEqual(p.read_bytes(), before)

    def test_force_rewrites_from_text(self):
        p = _convert(self.dir)[0]
        prof = self.dir / "prof.inp.101"
        lines = prof.read_text().splitlines(keepends=True)
        lines[2] = lines[2].replace(lines[2].split()[1], "299.123", 1)
        prof.write_text("".join(lines))
        _convert(self.dir, force=True)
        thl = read_input_file(p)[1]["/init"]["thl"]
        self.assertEqual(thl[0], 299.123)

    def test_kinds_filter_and_unknown_kind(self):
        self.assertEqual(_convert(self.dir, kinds=["veg"]), [])
        with self.assertRaisesRegex(ValueError, "unknown kind"):
            _convert(self.dir, kinds=["bogus"])

    def test_stale_signature_aborts_even_with_new_groups(self):
        p = _convert(self.dir)[0]
        nml = self.dir / "namoptions.101"
        text = nml.read_text()
        self.assertIn("itot", text)
        import re
        nml.write_text(re.sub(r"(?m)^itot\s*=\s*\d+", "itot = 7", text))
        with self.assertRaisesRegex(ValueError, r"sig_itot: file \d+, namoptions 7"):
            _convert(self.dir)
        before = p.read_bytes()
        with self.assertRaises(ValueError):
            _convert(self.dir)
        self.assertEqual(p.read_bytes(), before)

    def test_force_ignores_stale_signature(self):
        _convert(self.dir)
        nml = self.dir / "namoptions.101"
        import re
        nml.write_text(re.sub(r"(?m)^itot\s*=\s*\d+", "itot = 7", nml.read_text()))
        out = _convert(self.dir, force=True)
        self.assertEqual(read_input_file(out[0])[2]["sig_itot"], 7)

    def test_corrupt_existing_attributes_are_rejected(self):
        import netCDF4
        p = _convert(self.dir)[0]
        with netCDF4.Dataset(p, "a") as ds:
            ds.setncattr("sig_ktot", np.int32(0))
        with self.assertRaisesRegex(ValueError, "sig_ktot"):
            _convert(self.dir)

    def test_namoptions_never_touched(self):
        nml = self.dir / "namoptions.101"
        before = nml.read_bytes()
        _convert(self.dir)
        _convert(self.dir, force=True)
        self.assertEqual(nml.read_bytes(), before)


class TestGroupMerge(unittest.TestCase):
    def setUp(self):
        self.dir = _case(self, CASES / "300")

    def test_adds_missing_group_keeps_existing(self):
        lscale = self.dir / "lscale.inp.300"
        hidden = self.dir / "lscale.hidden"
        surf = self.dir / "timedepsurf.inp.300"
        lscale.rename(hidden)
        surf.write_text(_TD_SURF)
        p = self.dir / "udales_forcing.nc.inp.300"
        self.assertIn(p, _convert(self.dir))
        self.assertEqual(set(read_input_file(p)[1]), {"/surf"})
        hidden.rename(lscale)
        surf.unlink()
        surf_before = read_input_file(p)[1]["/surf"]["bctfz"].copy()
        (self.dir / "prof.inp.300").unlink()
        out = _convert(self.dir)
        self.assertEqual(out, [p])
        data = read_input_file(p)[1]
        self.assertEqual(set(data), {"/surf", "/largescale"})
        np.testing.assert_array_equal(data["/surf"]["bctfz"], surf_before)
        srcs = {s["name"] for s in json.loads(read_input_file(p)[2]["source_files"])}
        self.assertEqual(srcs, {"timedepsurf.inp.300", "lscale.inp.300"})

    def test_existing_group_refused_names_file_and_group(self):
        _convert(self.dir)
        with self.assertRaises(ConvertRefused) as cm:
            _convert(self.dir)
        msg = str(cm.exception)
        self.assertIn("udales.nc.inp.300", msg)
        self.assertIn("/init", msg)
        self.assertIn("--force", msg)


class TestVegAndSurplus(unittest.TestCase):
    def test_526_converts_with_surplus_warning(self):
        d = _case(self, CASES / "526")
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            out = convert.convert_case(d)
        names = sorted(p.name for p in out)
        self.assertEqual(
            names,
            ["geometry.nc.inp.526", "seb.nc.inp.526", "seb_forcing.nc.inp.526",
             "udales.nc.inp.526", "udales_forcing.nc.inp.526",
             "veg.nc.inp.526", "veg_forcing.nc.inp.526"],
        )
        self.assertTrue(any("sveg.inp.526" in str(x.message) and "more data row" in str(x.message)
                            for x in w), [str(x.message) for x in w])
        _, data, attrs = read_input_file(d / "veg.nc.inp.526")
        g = data["/"]
        n = g["i"].shape[0]
        self.assertNotIn("sveg", g)
        self.assertEqual(g["lad"].shape, (n,))
        for c in "ijk":
            self.assertEqual(g[c].dtype, np.int32)
            self.assertEqual(g[c].shape, (n,))
        self.assertNotIn("vegpts", g)
        _, ud, _ = read_input_file(d / "udales.nc.inp.526")
        self.assertEqual(ud["/ibm/c"]["solid"].shape, (0, 3))
        self.assertEqual(ud["/ibm/u"]["solid"].shape, (0, 3))
        self.assertEqual(ud["/ibm/w"]["sections"].shape, (0, 4))

    def test_veg_force_and_refuse(self):
        d = _case(self, CASES / "526")
        _convert(d, kinds=["veg"])
        with self.assertRaises(ConvertRefused):
            _convert(d, kinds=["veg"])
        _convert(d, kinds=["veg"], force=True)

    def test_missing_veg_params_is_an_error_naming_the_file(self):
        d = _case(self, CASES / "525")
        (d / "veg_params.inp.525").unlink()
        with self.assertRaisesRegex(ValueError, "veg_params.inp.525"):
            _convert(d, kinds=["veg"])


_TD_SURF = "# a\n# b\n0 1 2 3 4 5\n60 6 7 8 9 10\n"
_TD_LW = "# a\n# b\n0 300.5\n60 310.25d0\n"


def _nudge(ktot):
    out = "# header\n"
    for t in (0.0, 60.0):
        out += f"# {t}\n"
        for k in range(ktot):
            out += f"{k + 0.5} {t + k} {k * 0.1} {k * 0.2} {k * 0.3}\n"
    return out


class TestSurfNudge(unittest.TestCase):
    def setUp(self):
        self.dir = _case(self, CASES / "300")
        self.cfg = load_case_config(self.dir)
        (self.dir / "timedepsurf.inp.300").write_text(_TD_SURF)
        (self.dir / "timedeplw.inp.300").write_text(_TD_LW)
        (self.dir / "timedepnudge.inp.300").write_text(_nudge(self.cfg.ktot))

    def test_forcing_groups(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = convert.convert_case(self.dir, kinds=["udales_forcing"])
        self.assertEqual([p.name for p in out], ["udales_forcing.nc.inp.300"])
        kind, data, attrs = read_input_file(out[0])
        self.assertEqual(set(data), {"/largescale", "/surf", "/nudge"})
        self.assertEqual(data["/surf"]["bctfz"].tolist(), [5.0, 10.0])
        self.assertEqual(data["/surf"]["time_surf"].tolist(), [0.0, 60.0])
        self.assertEqual(data["/nudge"]["time_nudge"].tolist(), [0.0, 60.0])
        for g in data.values():
            self.assertNotIn("time", g)
        self.assertEqual(data["/nudge"]["thl"].shape, (2, self.cfg.ktot))
        self.assertEqual(attrs["sig_ktot"], self.cfg.ktot)
        self.assertTrue((self.dir / "timedeplw.inp.300").exists())

    def test_fallback_count_warning_is_a_python_warning(self):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            convert.convert_case(self.dir, kinds=["udales_forcing"])
        self.assertTrue(any("ntimedepsurf" in str(x.message) for x in w))

    def test_height_mismatch_warns(self):
        txt = _nudge(self.cfg.ktot).replace("0.5 ", "99.5 ", 1)
        (self.dir / "timedepnudge.inp.300").write_text(txt)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            convert.convert_case(self.dir, kinds=["udales_forcing"])
        self.assertTrue(any("timedepnudge.inp.300" in str(x.message)
                            and "height" in str(x.message) for x in w))


class TestRemoveText(unittest.TestCase):
    def test_remove_only_converted_files(self):
        d = _case(self, CASES / "101")
        nfcts = load_case_config(d).nfcts
        (d / "facetarea.inp.101").write_text("# area\n" + "1.5\n" * nfcts)
        (d / "svf.inp.101").write_text("# svf\n" + "0.5\n" * nfcts)
        (d / "timedepsveg.inp.101").write_text("# h\n0 60\n1 2\n")
        (d / "vf.nc").write_bytes(b"")
        keep = ["timedepsveg.inp.101", "vf.nc", "namoptions.101",
                "scalarsourcel.inp.1.101", "geom.101.STL"]
        before = {n: (d / n).read_bytes() for n in keep}
        out = udbase.convert_legacy_inputs(d, remove_text=True)
        self.assertEqual(
            sorted(p.name for p in out),
            ["geometry.nc.inp.101", "seb.nc.inp.101",
             "udales.nc.inp.101", "udales_forcing.nc.inp.101"],
        )
        for n in keep:
            self.assertEqual((d / n).read_bytes(), before[n], n)
        for n in ("prof.inp.101", "scalar.inp.101", "lscale.inp.101", "solid_u.txt",
                  "fluid_boundary_c.txt", "facet_sections_w.txt",
                  "facets.inp.101", "facetarea.inp.101", "svf.inp.101",
                  "factypes.inp.101", "Tfacinit.inp.101"):
            self.assertFalse((d / n).exists(), n)

    def test_nothing_removed_when_refused(self):
        d = _case(self, CASES / "300")
        _convert(d)
        with self.assertRaises(ConvertRefused):
            udbase.convert_legacy_inputs(d, remove_text=True)
        self.assertTrue((d / "prof.inp.300").exists())

    def test_remove_text_requires_verify(self):
        d = _case(self, CASES / "300")
        with self.assertRaisesRegex(ValueError, "verify"):
            convert.convert_case(d, verify=False, remove_text=True)
        self.assertFalse((d / "udales.nc.inp.300").exists())


class TestRunOnlyCase(unittest.TestCase):
    def test_noop(self):
        with tempfile.TemporaryDirectory() as t:
            Path(t, "namoptions.007").write_text("&RUN\niexpnr = 7\n/\n")
            self.assertEqual(udbase.convert_legacy_inputs(t), [])
            self.assertEqual(sorted(os.listdir(t)), ["namoptions.007"])


class TestVerify(unittest.TestCase):
    def _tamper(self, real):
        def fake(path, *a, **k):
            kind, data, attrs = real(path, *a, **k)
            data["/init"]["thl"] = np.nextafter(data["/init"]["thl"], np.inf)
            return kind, data, attrs
        return fake

    def test_mismatch_deletes_new_file(self):
        d = _case(self, CASES / "300")
        with mock.patch.object(convert, "read_input_file", self._tamper(convert.read_input_file)):
            with self.assertRaisesRegex(ValueError, "verif.*thl"):
                _convert(d)
        self.assertFalse((d / "udales.nc.inp.300").exists())

    def test_dtype_mismatch_detected(self):
        d = _case(self, CASES / "300")
        real = convert.read_input_file

        def fake(path, *a, **k):
            kind, data, attrs = real(path, *a, **k)
            data["/init"]["thl"] = data["/init"]["thl"].astype("f4")
            return kind, data, attrs
        with mock.patch.object(convert, "read_input_file", fake):
            with self.assertRaisesRegex(ValueError, "dtype"):
                _convert(d)

    def test_attribute_mismatch_detected(self):
        d = _case(self, CASES / "300")
        real = convert.read_input_file

        def fake(path, *a, **k):
            kind, data, attrs = real(path, *a, **k)
            attrs["created_by"] = "someone else"
            return kind, data, attrs
        with mock.patch.object(convert, "read_input_file", fake):
            with self.assertRaisesRegex(ValueError, "created_by"):
                _convert(d)

    def test_update_verify_failure_keeps_original_file(self):
        d = _case(self, CASES / "300")
        (d / "lscale.inp.300").rename(d / "lscale.hidden")
        (d / "timedepsurf.inp.300").write_text(_TD_SURF)
        _convert(d)
        p = d / "udales_forcing.nc.inp.300"
        (d / "lscale.hidden").rename(d / "lscale.inp.300")
        (d / "timedepsurf.inp.300").unlink()
        before = p.read_bytes()
        real = convert.read_input_file
        calls = []

        def fake(path, *a, **k):
            kind, data, attrs = real(path, *a, **k)
            calls.append(1)
            if len(calls) > 1 and "/surf" in data:  # not the pre-write look at the existing file
                data["/surf"]["bctfz"] = data["/surf"]["bctfz"] + 1.0
            return kind, data, attrs
        (d / "prof.inp.300").unlink()
        with mock.patch.object(convert, "read_input_file", fake):
            with self.assertRaisesRegex(ValueError, "verification failed"):
                _convert(d)
        self.assertEqual(p.read_bytes(), before)
        self.assertEqual(_leftovers(d), [])


class TestLeftoverScalar(unittest.TestCase):
    """examples/950 style: scalar.inp present although nsv = 0."""

    def setUp(self):
        self.dir = _case(self, CASES / "300")
        _scalar(self.dir, load_case_config(self.dir).ktot)

    def test_warns_and_is_not_a_source(self):
        out, w = _warns(udbase.convert_legacy_inputs, self.dir, remove_text=True)
        self.assertTrue(any("scalar.inp.300" in m and "nsv = 0" in m for m in w), w)
        self.assertTrue((self.dir / "scalar.inp.300").exists())
        self.assertFalse((self.dir / "prof.inp.300").exists())
        nc = self.dir / "udales.nc.inp.300"
        before = nc.read_bytes()
        out, w = _warns(udbase.convert_legacy_inputs, self.dir)
        self.assertEqual(out, [])
        self.assertTrue(any("scalar.inp.300" in m for m in w), w)
        self.assertEqual(nc.read_bytes(), before)

    def test_only_leftover_scalar_is_nothing_to_convert(self):
        (self.dir / "prof.inp.300").unlink()
        (self.dir / "lscale.inp.300").unlink()
        out, w = _warns(udbase.convert_legacy_inputs, self.dir)
        self.assertEqual(out, [])
        self.assertTrue(any("scalar.inp.300" in m for m in w), w)
        self.assertFalse((self.dir / "udales.nc.inp.300").exists())


class TestForceGuards(unittest.TestCase):
    def setUp(self):
        self.dir = _case(self, CASES / "300")
        (self.dir / "timedepsurf.inp.300").write_text(_TD_SURF)
        _convert(self.dir)
        self.nc = self.dir / "udales_forcing.nc.inp.300"
        (self.dir / "timedepsurf.inp.300").unlink()

    def test_force_warns_about_dropped_groups(self):
        _, w = _warns(convert.convert_case, self.dir, force=True)
        self.assertTrue(any("/surf" in m and "dropp" in m for m in w), w)
        self.assertEqual(set(read_input_file(self.nc)[1]), {"/largescale"})

    def test_force_remove_text_refuses_when_dropping(self):
        before = self.nc.read_bytes()
        with self.assertRaisesRegex(ConvertRefused, r"/surf.*without --remove-text"):
            _convert(self.dir, force=True, remove_text=True)
        self.assertEqual(self.nc.read_bytes(), before)
        self.assertTrue((self.dir / "prof.inp.300").exists())

    def test_force_remove_text_ok_when_nothing_dropped(self):
        (self.dir / "timedepsurf.inp.300").write_text(_TD_SURF)
        _convert(self.dir, force=True, remove_text=True)
        self.assertFalse((self.dir / "prof.inp.300").exists())
        self.assertFalse((self.dir / "timedepsurf.inp.300").exists())

    def test_force_over_unreadable_file_warns_and_replaces(self):
        self.nc.write_bytes(b"not netcdf")
        _, w = _warns(convert.convert_case, self.dir, force=True)
        self.assertFalse(any("dropp" in m for m in w), w)
        self.assertTrue(any("unreadable" in m for m in w), w)
        self.assertEqual(set(read_input_file(self.nc)[1]), {"/largescale"})

    def test_force_keeps_file_mode(self):
        os.chmod(self.nc, 0o640)
        _convert(self.dir, force=True)
        self.assertEqual(self.nc.stat().st_mode & 0o777, 0o640)


class TestTwoPhaseCommit(unittest.TestCase):
    def setUp(self):
        self.dir = _case(self, CASES / "300")
        _write_small_veg(self.dir)
        self.nc = _convert(self.dir, kinds=["udales"])[0]
        self.before = self.nc.read_bytes()
        prof = self.dir / "prof.inp.300"
        prof.write_text(prof.read_text().replace(prof.read_text().split()[-6], "1.25", 1))

    def _assert_untouched(self):
        self.assertEqual(self.nc.read_bytes(), self.before)
        self.assertFalse((self.dir / "veg.nc.inp.300").exists())
        self.assertEqual(_leftovers(self.dir), [])

    def test_later_kind_verify_failure_leaves_earlier_kind_alone(self):
        real = convert._verify
        with mock.patch.object(convert, "_verify",
                               lambda p, kind, *a, **kw: "boom" if kind == "veg" else real(p, kind, *a, **kw)):
            with self.assertRaisesRegex(ValueError, "verification failed.*boom"):
                _convert(self.dir, force=True)
        self._assert_untouched()

    def test_later_kind_write_failure_leaves_earlier_kind_alone(self):
        real = convert.write_input_file

        def fake(path, kind, *a, **k):
            if kind == "veg":
                raise OSError("disk full")
            return real(path, kind, *a, **k)
        with mock.patch.object(convert, "write_input_file", fake):
            with self.assertRaisesRegex(OSError, "disk full"):
                _convert(self.dir, force=True)
        self._assert_untouched()

    def test_invalid_plan_rejected_before_any_write(self):
        (self.dir / "veg_params.inp.300").write_text("# h\n1 0.1 0.2 0.3 0.4 0.5 0.6\n")
        with self.assertRaises((ValueError, EOFError)):
            _convert(self.dir, force=True)
        self._assert_untouched()

    def test_success_commits_both(self):
        out = _convert(self.dir, force=True)
        self.assertEqual(sorted(p.name for p in out),
                         ["udales.nc.inp.300", "udales_forcing.nc.inp.300", "veg.nc.inp.300"])
        self.assertEqual(_leftovers(self.dir), [])


class TestSwitchWarnings(unittest.TestCase):
    def setUp(self):
        self.dir = _case(self, CASES / "300")  # libm = .false., no ltrees, no ltimedep*
        _write_small_veg(self.dir)
        (self.dir / "solid_u.txt").write_text("# h\n1 1 1\n")
        (self.dir / "timedepsurf.inp.300").write_text(_TD_SURF)
        (self.dir / "timedepnudge.inp.300").write_text(_nudge(load_case_config(self.dir).ktot))

    def test_each_switch_off_warns(self):
        _, w = _warns(convert.convert_case, self.dir)
        for key, sw in (("veg.inp", "ltrees"), ("/ibm", "libm"), ("/surf", "ltimedepsurf"),
                        ("/nudge", "ltimedepnudge")):
            self.assertTrue(any(key in m and f"{sw} = .false." in m and "will not read" in m
                                for m in w), (key, w))
        # every switch-off warning starts with the target file path
        off = [m for m in w if "will not read" in m]
        self.assertEqual(len(off), 4)
        for m in off:
            self.assertRegex(m, r"^\S*(veg|udales|udales_forcing)\.nc\.inp\.300: ", m)

    def test_lone_stale_veg_file_names_the_switch(self):
        (self.dir / "veg_params.inp.300").unlink()
        with self.assertRaisesRegex(
                ValueError, r"veg\.inp\.300 exists but veg_params\.inp\.300 is missing; "
                            r"delete veg\.inp\.300 if unused \(namoptions ltrees = \.false\.\)"):
            _convert(self.dir, kinds=["veg"])


class TestCli(unittest.TestCase):
    def run_cli(self, *args):
        env = dict(os.environ)
        if "PYTHONPATH" in env:
            keep = [p for p in env["PYTHONPATH"].split(os.pathsep)
                    if p and Path(p).resolve() != PYTHON_DIR.resolve()]
            if keep:
                env["PYTHONPATH"] = os.pathsep.join(keep)
            else:
                del env["PYTHONPATH"]
        return subprocess.run([PY, "-B", str(CLI), *map(str, args)], capture_output=True,
                              text=True, env=env)

    def test_is_executable(self):
        self.assertTrue(os.access(CLI, os.X_OK))

    def test_exit_codes(self):
        d = _case(self, CASES / "300")
        r = self.run_cli(d)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("udales.nc.inp.300", r.stdout)
        r = self.run_cli(d)
        self.assertEqual(r.returncode, 1)
        self.assertIn("--force", r.stderr)
        self.assertEqual(len(r.stderr.strip().splitlines()), 1)
        r = self.run_cli("--force", d)
        self.assertEqual(r.returncode, 0, r.stderr)

    def test_nothing_to_convert_exits_zero(self):
        with tempfile.TemporaryDirectory() as t:
            Path(t, "namoptions.007").write_text("&RUN\niexpnr = 7\n/\n")
            r = self.run_cli(t)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("nothing to convert", r.stdout)

    def test_error_exit_two_with_file_and_line(self):
        d = _case(self, CASES / "300")
        p = d / "prof.inp.300"
        lines = p.read_text().splitlines(keepends=True)
        lines[4] = "oops 1 2 3 4 5\n"
        p.write_text("".join(lines))
        r = self.run_cli(d)
        self.assertEqual(r.returncode, 2)
        self.assertIn("prof.inp.300", r.stderr)
        self.assertEqual(len(r.stderr.strip().splitlines()), 1)
        self.assertFalse((d / "udales.nc.inp.300").exists())

    def test_force_remove_text_refusal_exits_one(self):
        d = _case(self, CASES / "300")
        (d / "timedepsurf.inp.300").write_text(_TD_SURF)
        self.assertEqual(self.run_cli(d).returncode, 0)
        (d / "timedepsurf.inp.300").unlink()
        r = self.run_cli("--force", "--remove-text", d)
        self.assertEqual(r.returncode, 1, r.stderr)
        self.assertIn("/surf", r.stderr)

    def test_missing_case_dir_exit_two(self):
        self.assertEqual(self.run_cli("/nonexistent/case").returncode, 2)

    def test_warnings_go_to_stderr_and_remove_text(self):
        d = _case(self, CASES / "526")
        (d / "timedepsveg.inp.526").write_text("# h\n0 60\n1 2\n")
        r = self.run_cli("--remove-text", d)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("sveg.inp.526", r.stderr)
        self.assertFalse((d / "sveg.inp.526").exists())
        self.assertFalse((d / "facets.inp.526").exists())
        self.assertFalse((d / "factypes.inp.526").exists())
        self.assertTrue((d / "timedepsveg.inp.526").exists())
        self.assertTrue((d / "namoptions.526").exists())

    def test_expnr_option(self):
        d = _case(self, CASES / "300")
        r = self.run_cli("--expnr", "300", d)
        self.assertEqual(r.returncode, 0, r.stderr)


if __name__ == "__main__":
    unittest.main()


class TestRev3Convert(unittest.TestCase):
    def test_sections_roundtrip_to_int32_and_f8_columns_is_exact(self):
        from udbase_inputs.ncio import unpack_sections
        d = _case(self, CASES / "101")
        out = _convert(d, kinds=["udales"])
        data = read_input_file(out[0])[1]
        cfg = load_case_config(d)
        total = 0
        for x in "uvwc":
            fs = legacy.read_facet_sections(d / f"facet_sections_{x}.txt",
                                            cfg.counts[f"nfctsecs_{x}"])
            sec = data[f"/ibm/{x}"]["sections"]
            self.assertEqual(sec.dtype, np.float64)
            ids, areas, bnd, dst = unpack_sections(sec)
            self.assertEqual((ids.dtype, bnd.dtype), (np.int32, np.int32))
            self.assertEqual((areas.dtype, dst.dtype), (np.float64, np.float64))
            np.testing.assert_array_equal(ids, fs["secfacids"])
            np.testing.assert_array_equal(bnd, fs["secbndptids"])
            np.testing.assert_array_equal(areas.view("u8"), fs["secareas"].view("u8"))
            np.testing.assert_array_equal(dst.view("u8"), fs["bnddst"].view("u8"))
            total += len(ids)
        self.assertGreater(total, 0)

    def test_pack_unpack_extremes(self):
        from udbase_inputs.ncio import pack_sections, unpack_sections
        ids = np.array([1, 2 ** 31 - 1, 0], np.int32)
        bnd = np.array([7, 2 ** 31 - 1, 0], np.int32)
        area = np.array([0.1, 1 / 3, 99999.9999])
        dst = np.array([-0.5, 1e-300, 9999.9999])
        a, b, c, e = unpack_sections(pack_sections(ids, area, bnd, dst))
        np.testing.assert_array_equal(a, ids)
        np.testing.assert_array_equal(c, bnd)
        np.testing.assert_array_equal(b, area)
        np.testing.assert_array_equal(e, dst)

    def test_forcing_file_written_when_lscale_exists_and_absent_otherwise(self):
        d = _case(self, CASES / "101")
        out = _convert(d)
        self.assertEqual(set(read_input_file(d / "udales_forcing.nc.inp.101")[1]),
                         {"/largescale"})
        self.assertNotIn("/forcing", read_input_file(d / "udales.nc.inp.101")[1])
        d2 = _case(self, CASES / "101")
        (d2 / "lscale.inp.101").unlink()
        _convert(d2)
        self.assertFalse((d2 / "udales_forcing.nc.inp.101").exists())
        self.assertIn("/init", read_input_file(d2 / "udales.nc.inp.101")[1])

    def test_init_sv_is_one_array(self):
        d = _case(self, CASES / "101")
        data = read_input_file(_convert(d, kinds=["udales"])[0])[1]
        self.assertEqual(data["/init"]["sv"].shape, (load_case_config(d).nsv,
                                                      load_case_config(d).ktot))
        self.assertFalse([n for n in data["/init"] if n.startswith("sv") and n != "sv"])


def _sw_text(nfcts, times=(0.0, 60.0)):
    txt = "# h\n" + " ".join(str(t) for t in times) + "\n"
    for f in range(nfcts):
        txt += " ".join(str(f + 0.25 * k) for k in range(len(times))) + "\n"
    return txt


class TestForceVariableGuard(unittest.TestCase):
    def _ibm_case(self):
        d = _case(self, CASES / "101")
        _convert(d, kinds=["udales"])
        (d / "fluid_boundary_u.txt").unlink()
        (d / "facet_sections_u.txt").unlink()
        return d

    def test_force_warns_ibm_variables_dropped(self):
        d = self._ibm_case()
        _, w = _warns(convert.convert_case, d, kinds=["udales"], force=True)
        m = " ".join(x for x in w if "dropping" in x)
        self.assertIn("/ibm/u/boundary", m)
        self.assertIn("/ibm/u/sections", m)
        self.assertEqual(set(read_input_file(d / "udales.nc.inp.101")[1]["/ibm/u"]), {"solid"})

    def test_force_remove_text_refuses_ibm_and_keeps_text(self):
        d = self._ibm_case()
        with self.assertRaisesRegex(ConvertRefused, r"/ibm/u/boundary.*without --remove-text"):
            _convert(d, kinds=["udales"], force=True, remove_text=True)
        self.assertTrue((d / "prof.inp.101").exists())
        self.assertTrue((d / "solid_u.txt").exists())
        self.assertIn("boundary", read_input_file(d / "udales.nc.inp.101")[1]["/ibm/u"])

    def test_force_with_same_variables_is_silent(self):
        d = _case(self, CASES / "526")
        _convert(d, kinds=["veg"])
        _, w = _warns(convert.convert_case, d, kinds=["veg"], force=True)
        self.assertFalse([m for m in w if "dropping" in m], w)


class TestHintWording(unittest.TestCase):
    def test_ibm_names_the_existing_file(self):
        d = _case(self, CASES / "300")
        (d / "fluid_boundary_u.txt").write_text("# h\n1 1 1\n")
        with self.assertRaisesRegex(
                ValueError, r"fluid_boundary_u\.txt exists but solid_u\.txt is missing; "
                            r"delete fluid_boundary_u\.txt if unused "
                            r"\(namoptions libm = \.false\.\)"):
            _convert(d, kinds=["udales"])

    def test_veg_params_without_veg(self):
        d = _case(self, CASES / "300")
        _write_small_veg(d)
        (d / "veg.inp.300").unlink()
        with self.assertRaisesRegex(
                ValueError, r"veg_params\.inp\.300 exists but veg\.inp\.300 is missing; "
                            r"delete veg_params\.inp\.300 if unused"):
            _convert(d, kinds=["veg"])


class TestCommitFailure(unittest.TestCase):
    def test_second_commit_failure_names_replaced_targets_and_keeps_text(self):
        d = _case(self, CASES / "525")
        before = {n: (d / n).read_bytes() for n in os.listdir(d)}
        real = convert.commit_input_file
        calls = []

        def flaky(tmp, target):
            calls.append(target)
            if len(calls) == 2:
                raise OSError("disk full")
            return real(tmp, target)

        with mock.patch.object(convert, "commit_input_file", flaky):
            with self.assertRaises(OSError) as cm:
                _convert(d, remove_text=True)
        msg = str(cm.exception)
        self.assertIn("disk full", msg)
        self.assertIn(str(calls[0]), msg)      # already replaced
        self.assertIn(str(calls[1]), msg)      # the one that failed
        self.assertEqual(_leftovers(d), [])
        self.assertEqual([n for n in os.listdir(d) if n.startswith(".")], [])
        for n, b in before.items():            # all text kept, nothing removed
            self.assertEqual((d / n).read_bytes(), b, n)
        self.assertTrue((d / calls[0].name).exists())
        self.assertFalse((d / calls[1].name).exists())


class TestMinorFixes(unittest.TestCase):
    def test_commit_failure_keeps_errno_and_filename(self):
        import errno
        d = _case(self, CASES / "525")
        real, calls = convert.commit_input_file, []

        def flaky(tmp, target):
            calls.append(target)
            if len(calls) == 2:
                raise OSError(errno.ENOSPC, "No space left", str(target))
            return real(tmp, target)

        with mock.patch.object(convert, "commit_input_file", flaky):
            with self.assertRaises(OSError) as cm:
                _convert(d)
        self.assertEqual(cm.exception.errno, errno.ENOSPC)
        self.assertEqual(cm.exception.filename, str(calls[1]))
        self.assertIn(str(calls[0]), str(cm.exception))
        self.assertEqual(_leftovers(d), [])

    def test_force_remove_text_refuses_unreadable_existing_file(self):
        d = _case(self, CASES / "526")
        nc = d / "veg.nc.inp.526"
        nc.write_bytes(b"garbage")
        with self.assertRaisesRegex(ConvertRefused, r"veg\.nc\.inp\.526.*(unreadable|cannot).*"
                                                  r"without --remove-text"):
            _convert(d, kinds=["veg"], force=True, remove_text=True)
        self.assertEqual(nc.read_bytes(), b"garbage")
        self.assertTrue((d / "veg.inp.526").exists())
        _, w = _warns(convert.convert_case, d, kinds=["veg"], force=True)
        self.assertTrue(any("veg.nc.inp.526" in m and "unreadable" in m for m in w), w)
        self.assertIn("/", read_input_file(nc)[1])

    def test_sveg_surplus_wording_names_veg_inp(self):
        d = _case(self, CASES / "526")
        _, w = _warns(convert.convert_case, d, kinds=["veg_forcing"])
        m = [x for x in w if "sveg.inp.526" in x and "more data row" in x]
        self.assertTrue(m, w)
        self.assertIn("veg.inp", m[0])
        self.assertNotIn("namoptions", m[0])


class TestConvertGeometrySeb(unittest.TestCase):
    """Conversion tests for geometry.nc.inp, seb.nc.inp, and seb_forcing.nc.inp."""

    def _make_mini_case(self, **wall_opts):
        td = tempfile.TemporaryDirectory()
        self.addCleanup(td.cleanup)
        d = Path(td.name)
        walls_lines = [
            "libm = .true.",
            "lEB = .true.",
            "nfcts = 3",
            "nfaclyrs = 2",
            "bldT = 296.0",
            "flrT = 284.0",
            "waterT = 289.0",
        ]
        for k, v in wall_opts.items():
            walls_lines.append(f"{k} = {v}")
        (d / "namoptions.001").write_text(
            "&RUN\niexpnr = 1\n/\n"
            "&DOMAIN\nitot = 4\njtot = 4\nktot = 4\nxlen = 16.0\nylen = 16.0\n/\n"
            "&WALLS\n" + "\n".join(walls_lines) + "\n/\n"
        )
        # 3 facets: building (1), floor (-1), water (-21)
        (d / "facets.inp.001").write_text(
            "# type nx ny nz\n"
            "  1  0.0  0.0  1.0\n"
            " -1  0.0  1.0  0.0\n"
            "-21  1.0  0.0  0.0\n"
        )
        # 2-layer factypes with comment names for 1 and -1, fallback for -21
        (d / "factypes.inp.001").write_text(
            "# wall types\n"
            "# 1=concrete, -1=asphalt floor\n"
            "# id lGR z0 z0h al em d1 d2 C1 C2 l1 l2 k1 k2 k3\n"
            "  1 0 0.05 0.00035 0.5 0.85 0.1 0.2 2e6 2e6 1.0 1.0 4e-7 4e-7 4e-7\n"
            " -1 0 0.05 0.00035 0.3 0.90 0.2 0.3 1.8e6 1.8e6 0.8 0.8 3e-7 3e-7 3e-7\n"
            "-21 0 0.01 0.00010 0.1 0.96 0.5 0.5 4.2e6 4.2e6 0.6 0.6 1e-7 1e-7 1e-7\n"
        )
        return d

    def test_factypes_comment_names_and_fallback(self):
        d = self._make_mini_case()
        _convert(d, kinds=["seb"])
        sdata = read_input_file(d / file_name("seb", "001"))[1]
        g_mat = group_path("seb", "materials")
        names = unpack_names(sdata[g_mat][var_name("seb", "materials", "material_name")])
        self.assertEqual(names, ["concrete", "asphalt floor", "type_-21"])
        np.testing.assert_array_equal(
            sdata[g_mat][var_name("seb", "materials", "material_id")],
            np.array([1, -1, -21], dtype=np.int32),
        )
        np.testing.assert_array_equal(
            sdata[g_mat][var_name("seb", "materials", "matlyr_offset")],
            np.array([0, 2, 4, 6], dtype=np.int32),
        )
        np.testing.assert_array_equal(
            sdata[g_mat][var_name("seb", "materials", "matnode_offset")],
            np.array([0, 3, 6, 9], dtype=np.int32),
        )

    def test_tfacinit_scalar_with_water_override(self):
        d = self._make_mini_case(lfacTlyrs=".false.")
        (d / "Tfacinit.inp.001").write_text("# T\n290.0\n292.0\n295.0\n")
        _convert(d, kinds=["geometry", "seb"])
        sdata = read_input_file(d / file_name("seb", "001"))[1]
        g_init = group_path("seb", "init")
        off = sdata[g_init][var_name("seb", "init", "facnode_offset")]
        facT = sdata[g_init][var_name("seb", "init", "facT")].reshape(3, 3)
        np.testing.assert_array_equal(off, np.array([0, 3, 6, 9], dtype=np.int32))
        # Building (type 1): 290 -> 293 -> 296 (bldT)
        np.testing.assert_allclose(facT[0], [290.0, 293.0, 296.0])
        # Floor (type -1): 292 -> 288 -> 284 (flrT)
        np.testing.assert_allclose(facT[1], [292.0, 288.0, 284.0])
        # Water (type -21): uniform waterT = 289.0
        np.testing.assert_allclose(facT[2], [289.0, 289.0, 289.0])

        # Negative waterT falls back to flrT
        d2 = self._make_mini_case(lfacTlyrs=".false.", waterT="-1.0")
        (d2 / "Tfacinit.inp.001").write_text("# T\n290.0\n292.0\n295.0\n")
        _convert(d2, kinds=["geometry", "seb"])
        facT2 = read_input_file(d2 / file_name("seb", "001"))[1][g_init][
            var_name("seb", "init", "facT")
        ].reshape(3, 3)
        np.testing.assert_allclose(facT2[2], [284.0, 284.0, 284.0])

    def test_tfacinit_layers_with_water_override(self):
        d = self._make_mini_case(lfacTlyrs=".true.")
        (d / "Tfacinit_layers.inp.001").write_text(
            "# T layers\n"
            "291.0 294.0\n"
            "287.0 285.5\n"
            "300.0 301.0\n"
        )
        _convert(d, kinds=["geometry", "seb"])
        sdata = read_input_file(d / file_name("seb", "001"))[1]
        g_init = group_path("seb", "init")
        facT = sdata[g_init][var_name("seb", "init", "facT")].reshape(3, 3)
        np.testing.assert_allclose(facT[0], [291.0, 294.0, 296.0])
        np.testing.assert_allclose(facT[1], [287.0, 285.5, 284.0])
        np.testing.assert_allclose(facT[2], [289.0, 289.0, 289.0])

    def test_dense_vf_nc_inp_to_sparse_coo(self):
        import netCDF4

        d = self._make_mini_case(lvfsparse=".false.")
        # Legacy vf.nc.inp stores ('columns', 'rows') in C order so Fortran vf(n, m) = arr.T
        vf_fortran = np.array(
            [[0.0, 0.25, 0.0],
             [0.50, 0.0, 0.10],
             [0.0, 0.0, 0.0]],
            dtype=np.float64,
        )
        with netCDF4.Dataset(d / "vf.nc.inp.001", "w") as ds:
            ds.createDimension("columns", 3)
            ds.createDimension("rows", 3)
            var = ds.createVariable("view factor", "f8", ("columns", "rows"))
            var[:, :] = vf_fortran.T
        _convert(d, kinds=["geometry"], remove_text=True)
        self.assertFalse((d / "vf.nc.inp.001").exists())
        gdata = read_input_file(d / file_name("geometry", "001"))[1]
        g_vf = group_path("geometry", "viewfactors")
        np.testing.assert_array_equal(
            gdata[g_vf][var_name("geometry", "viewfactors", "vf_row")],
            np.array([1, 2, 2], dtype=np.int32),
        )
        np.testing.assert_array_equal(
            gdata[g_vf][var_name("geometry", "viewfactors", "vf_col")],
            np.array([2, 1, 3], dtype=np.int32),
        )
        np.testing.assert_allclose(
            gdata[g_vf][var_name("geometry", "viewfactors", "vf")],
            np.array([0.25, 0.50, 0.10]),
        )

    def test_vfsparse_is_sorted_row_major(self):
        d = self._make_mini_case(lvfsparse=".true.")
        # Deliberately unsorted rows and columns
        (d / "vfsparse.inp.001").write_text(
            "3 2 0.15\n"
            "1 3 0.40\n"
            "2 1 0.50\n"
            "1 2 0.25\n"
        )
        _convert(d, kinds=["geometry"], remove_text=True)
        self.assertFalse((d / "vfsparse.inp.001").exists())
        gdata = read_input_file(d / file_name("geometry", "001"))[1]
        g_vf = group_path("geometry", "viewfactors")
        np.testing.assert_array_equal(
            gdata[g_vf][var_name("geometry", "viewfactors", "vf_row")],
            np.array([1, 1, 2, 3], dtype=np.int32),
        )
        np.testing.assert_array_equal(
            gdata[g_vf][var_name("geometry", "viewfactors", "vf_col")],
            np.array([2, 3, 1, 2], dtype=np.int32),
        )
        np.testing.assert_allclose(
            gdata[g_vf][var_name("geometry", "viewfactors", "vf")],
            np.array([0.25, 0.40, 0.50, 0.15]),
        )

    def test_timedepsw_and_timedeplw_converted_and_timedepsveg_untouched(self):
        d = self._make_mini_case(ltimedepsw=".true.", ltimedeplw=".true.")
        (d / "timedepsw.inp.001").write_text(
            "# sw\n"
            "0.0 60.0\n"
            "10.0 20.0\n"
            "30.0 40.0\n"
            "50.0 60.0\n"
        )
        (d / "timedeplw.inp.001").write_text(
            "# lw\n# time skyLW\n"
            "0.0 300.5\n"
            "60.0 310.25\n"
        )
        (d / "timedepsveg.inp.001").write_text("# sveg\n0.0 60.0\n1.0 2.0\n")
        _convert(d, remove_text=True)
        self.assertFalse((d / "timedepsw.inp.001").exists())
        self.assertFalse((d / "timedeplw.inp.001").exists())
        self.assertTrue((d / "timedepsveg.inp.001").exists())
        sf = read_input_file(d / file_name("seb_forcing", "001"))[1]
        g_sw = group_path("seb_forcing", "sw")
        g_lw = group_path("seb_forcing", "lw")
        np.testing.assert_allclose(sf[g_sw][var_name("seb_forcing", "sw", "time_sw")], [0.0, 60.0])
        np.testing.assert_allclose(
            sf[g_sw][var_name("seb_forcing", "sw", "netsw")],
            [[10.0, 30.0, 50.0], [20.0, 40.0, 60.0]],
        )
        np.testing.assert_allclose(sf[g_lw][var_name("seb_forcing", "lw", "time_lw")], [0.0, 60.0])
        np.testing.assert_allclose(sf[g_lw][var_name("seb_forcing", "lw", "skyLW")], [300.5, 310.25])


