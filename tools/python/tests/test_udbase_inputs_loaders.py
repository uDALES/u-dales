"""UDBase reads the NetCDF input files; the text path stays for old run directories.

For each case a text copy and a NetCDF-only copy (``convert_legacy_inputs(...,
remove_text=True)``) are loaded; every attribute and loader must agree exactly,
since the conversion is bit-exact.  Copies live in temp dirs, never in the repo.
"""
import re
import shutil
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np

from _common import LegacyTree, legacy_case
import udbase as udbase_mod
from udbase import UDBase

ROOT = Path(__file__).resolve().parents[3]
CASES = LegacyTree("tests/cases")        # text inputs as of REF (see _common.legacy_case)
FIXTURES = ROOT / "tests" / "integration" / "netcdf_inputs" / "fixtures"
COUNT_KEYS = re.compile(r"^\s*(nsolpts_[uvwc]|nbndpts_[uvwc]|nfctsecs_[uvwc]|ntrees|"
                        r"ntimedepsurf|ntimedepnudge)\s*=", re.I)


def make_case(name, workdir):
    """Copy a repo case (or fixture overlay on its BASE case) into workdir; return (dir, expnr)."""
    src = FIXTURES / name
    dst = Path(workdir) / name
    if src.is_dir():
        base = (src / "BASE").read_text().strip()
        shutil.copytree(legacy_case(base), dst)
        for f in src.iterdir():
            if f.name not in ("BASE", "harness.json"):
                shutil.copy(f, dst / f.name)
    else:
        shutil.copytree(CASES / name, dst)
    return dst, name.split("_")[-1]


def equal(test, a, b, where):
    if isinstance(a, dict):
        test.assertEqual(set(a), set(b), where)
        for k in a:
            equal(test, a[k], b[k], f"{where}[{k!r}]")
    elif isinstance(a, np.ndarray):
        test.assertIsInstance(b, np.ndarray, where)
        test.assertEqual((a.dtype, a.shape), (b.dtype, b.shape), where)
        test.assertTrue(np.array_equal(a, b), where)
    elif isinstance(a, (list, tuple)):
        test.assertEqual(len(a), len(b), where)
        for i, (x, y) in enumerate(zip(a, b)):
            equal(test, x, y, f"{where}[{i}]")
    elif isinstance(a, (int, float, str, bool, type(None), np.generic, Path)):
        test.assertEqual(type(a), type(b), where)
        test.assertEqual(a, b, where)


def attributes(sim):
    return {k: v for k, v in vars(sim).items()
            if k not in ("geom", "vis", "_inputs", "path") and not k.startswith("_suppress")}


def loaders(sim):
    out = {"load_prof": sim.load_prof()}
    try:
        ls = sim.load_lscale()
        # column 1 (height) is read and discarded by the solver; the NetCDF holds /init/zt
        out["load_lscale"] = ls[:, 1:]
        out["lscale_height_is_zt"] = bool(np.array_equal(ls[:, 0], sim.load_prof()[:, 0])) \
            or "differs"
    except FileNotFoundError:
        pass
    for zb in (True, False):
        try:
            out[f"load_veg_{zb}"] = sim.load_veg(zero_based=zb, cache=False)
        except Exception as exc:
            out[f"load_veg_{zb}"] = type(exc).__name__
    for x in "uvwc":
        if x in sim.facsec:
            out[f"load_facsec_{x}"] = sim.load_facsec(x)
    return out


class LoadersAgree(unittest.TestCase):
    cases = ("101", "526", "timedep_300", "force_300")

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dirs = {}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for name in cls.cases:
                text, nr = make_case(name, Path(cls.tmp.name) / "text")
                nc, _ = make_case(name, Path(cls.tmp.name) / "nc")
                udbase_mod.convert_legacy_inputs(nc, nr, remove_text=True)
                cls.dirs[name] = (text, nc, nr)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def load(self, d, nr):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return UDBase(nr, d, load_geometry=False, suppress_load_warnings=True)

    def test_text_copy_has_no_netcdf_and_vice_versa(self):
        for name, (text, nc, nr) in self.dirs.items():
            self.assertFalse(list(text.glob("*.nc.inp.*")), name)
            self.assertTrue(list(nc.glob("udales*.nc.inp.*")), name)
            self.assertFalse((nc / f"prof.inp.{nr}").exists(), name)

    def test_every_attribute_and_loader_equal(self):
        for name, (text, nc, nr) in self.dirs.items():
            with self.subTest(case=name):
                a, b = self.load(text, nr), self.load(nc, nr)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    la, lb = loaders(a), loaders(b)
                equal(self, attributes(a), attributes(b), "attributes")
                if lb.get("lscale_height_is_zt") is not None:
                    self.assertIs(lb["lscale_height_is_zt"], True)  # NetCDF: column 1 = zt
                la.pop("lscale_height_is_zt", None), lb.pop("lscale_height_is_zt", None)
                equal(self, la, lb, "loaders")
                self.assertEqual(a.load_prof().shape[1], 6)

    def test_ibm_and_veg_present_where_expected(self):
        a = self.load(self.dirs["526"][1], "526")
        self.assertIsNotNone(a.Sc)
        self.assertTrue(a.facsec)
        self.assertGreater(len(a.load_veg()["points"]), 0)
        self.assertEqual(a.load_lscale().shape[1], 10)

    def test_netcdf_prof_helper_for_the_comfort_tools(self):
        from udbase_inputs.reader import netcdf_prof
        text, nc, nr = self.dirs["101"]
        self.assertIsNone(netcdf_prof(text, nr))
        equal(self, netcdf_prof(nc, nr), self.load(text, nr).load_prof(), "prof")

    def _copy(self, name, tag):
        text, nc, nr = self.dirs[name]
        d = Path(self.tmp.name) / tag
        shutil.copytree(nc, d)
        return d, nr

    def test_truncated_timedepnudge_text_does_not_break_construction(self):
        text, _, nr = self.dirs["timedep_300"]
        d = Path(self.tmp.name) / "trunc"
        shutil.copytree(text, d)
        p = d / f"namoptions.{nr}"
        p.write_text("".join(l for l in p.read_text().splitlines(True)
                             if not COUNT_KEYS.match(l)))
        f = d / f"timedepnudge.inp.{nr}"
        f.write_text("".join(f.read_text().splitlines(True)[:6]))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            sim = UDBase(nr, d, load_geometry=False)
        self.assertFalse(hasattr(sim, "ntimedepnudge"))
        self.assertTrue(any("ntimedepnudge" in str(x.message) for x in w))
        self.assertTrue(hasattr(sim, "ntimedepsurf"))

    def test_absent_largescale_group_is_zero(self):
        from udbase_inputs.ncio import read_input_file, write_input_file
        d, nr = self._copy("timedep_300", "nolscale")
        f = d / f"udales_forcing.nc.inp.{nr}"
        kind, data, attrs = read_input_file(f)
        del data["/largescale"]
        f.unlink()
        write_input_file(f, kind, data, attrs, partial=True)
        sim = self.load(d, nr)
        ls = sim.load_lscale()
        self.assertEqual(ls.shape, (int(sim.ktot), 10))
        self.assertTrue(np.array_equal(ls[:, 0], sim.load_prof()[:, 0]))
        self.assertFalse(ls[:, 1:].any())
        (d / f"udales.nc.inp.{nr}").unlink()  # zt then from the text profile
        text_prof = self.dirs["timedep_300"][0] / f"prof.inp.{nr}"
        shutil.copy(text_prof, d / text_prof.name)
        self.assertTrue(np.array_equal(self.load(d, nr).load_lscale()[:, 0],
                                       ls[:, 0]))

    def test_stale_netcdf_warns_once_per_kind(self):
        d, nr = self._copy("force_300", "stale")
        (d / f"lscale.inp.{nr}").write_text("# x\n# y\n")
        import os
        f = d / f"udales_forcing.nc.inp.{nr}"
        os.utime(f, (1, 1))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            sim = UDBase(nr, d, load_geometry=False)
            sim.load_lscale()
        msgs = [str(x.message) for x in w if "older than" in str(x.message)]
        self.assertEqual(len(msgs), 1)
        self.assertIn(f"lscale.inp.{nr}", msgs[0])

    def test_facsec_arrays_are_copies(self):
        sim = self.load(self.dirs["101"][1], "101")
        a = sim.load_facsec("u")
        a["area"][:] = -1.0
        self.assertTrue((sim.load_facsec("u")["area"] > 0).all())

    def test_timedep_text_loaders_untouched(self):
        text, nc, nr = self.dirs["timedep_300"]
        equal(self, self.load(text, nr).load_timedeplw(), self.load(nc, nr).load_timedeplw(), "lw")

    def test_netcdf_wins_when_both_present(self):
        text, nc, nr = self.dirs["force_300"]
        both = Path(self.tmp.name) / "both"
        shutil.copytree(text, both)
        for f in nc.glob("*.nc.inp.*"):
            shutil.copy(f, both / f.name)
        (both / f"prof.inp.{nr}").write_text("# h\n# h\n" + "".join(
            f"{k+1.0} 1 1 1 1 1\n" for k in range(int(self.load(both, nr).ktot))))
        ref = self.load(nc, nr).load_prof()
        equal(self, ref, self.load(both, nr).load_prof(), "prof")

    def test_deprecated_counts_filled_when_namoptions_lacks_them(self):
        seen = 0
        for name, (text, nc, nr) in self.dirs.items():
            ref = self.load(text, nr)
            seen += len([k for k in vars(ref) if COUNT_KEYS.match(k + " =")])
            for d in (text, nc):
                sub = Path(self.tmp.name) / f"strip_{d.parent.name}_{name}"
                shutil.copytree(d, sub)
                p = sub / f"namoptions.{nr}"
                p.write_text("".join(l for l in p.read_text().splitlines(True)
                                     if not COUNT_KEYS.match(l)))
                sim = self.load(sub, nr)
                keys = [k for k in vars(ref) if COUNT_KEYS.match(k + " =")]
                for k in keys:
                    want = getattr(ref, k)
                    if k == "ntrees":  # namoptions holds a tree count; the files hold voxels
                        want = len(ref.load_veg()["points"])
                    with self.subTest(case=name, kind=d.parent.name, key=k):
                        self.assertEqual(getattr(sim, k), want)

        self.assertGreater(seen, 12)  # 101 and 526 both carry the 12 IBM counts


if __name__ == "__main__":
    unittest.main()
