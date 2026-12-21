"""udprep stages write the solver's NetCDF inputs; values are quantised as the old text was.

Each writer is checked against the legacy text parse: the test reimplements the old text
format, writes it, parses it with ``udbase_inputs.legacy`` and compares with the group the
stage wrote (``np.array_equal``).
"""
import logging
import sys
import unittest
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from _common import PYTHON_DIR  # noqa: E402,F401

import udbase  # noqa: E402
from udbase import UDBase  # noqa: E402
from udbase_inputs import legacy  # noqa: E402
from udbase_inputs.ncio import read_input_file, update_input_file  # noqa: E402
from udbase_inputs.quantize import quantize  # noqa: E402
from udbase_inputs.schema import file_name  # noqa: E402
from udprep.udprep import UDPrep  # noqa: E402

NAMOPTIONS = """&RUN
iexpnr = 1
/
&DOMAIN
itot = 4
jtot = 3
ktot = 3
xlen = 40.0
ylen = 30.0
zsize = 6.0
/
&PHYSICS
ltempeq = .true.
/
&WALLS
libm = .false.
/
&INPS
nsv = 2
ltrees = .true.
/
"""

KTOT = 3
RNG = np.random.default_rng(7)
PR = np.column_stack([np.array([0.5000000001234, 2.0000000004321, 4.4999999997777]),
                      290 + RNG.random(KTOT) * 1e3 / 7, RNG.random(KTOT) / 77,
                      RNG.random(KTOT) * 3 - 1, RNG.random(KTOT) * 3 - 1, RNG.random(KTOT)])
LS = np.column_stack([PR[:, 0], RNG.random((KTOT, 9)) / 13])
SC = np.column_stack([PR[:, 0], RNG.random((KTOT, 2)) / 3])


def make_case(root, namoptions=NAMOPTIONS):
    d = Path(root)
    (d / "namoptions.001").write_text(namoptions, encoding="ascii")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sim = UDBase("1", d, load_geometry=False, suppress_load_warnings=True)
    return d, UDPrep(sim)


# ---- the old text writers, reimplemented -------------------------------------------------
def old_prof(path, pr):
    with open(path, "w") as f:
        f.write("# SDBL flow \n# z thl qt u v tke\n")
        for r in pr:
            f.write(f"{r[0]:-20.15f} {r[1]:-12.6f} {r[2]:-12.6f} {r[3]:-12.6f} "
                    f"{r[4]:-12.6f} {r[5]:-12.6f}\n")


def old_lscale(path, ls):
    with open(path, "w") as f:
        f.write("# SDBL flow \n# z\n")
        for r in ls:
            f.write(f"{r[0]:-20.15f} {r[1]:-12.6f} {r[2]:-12.6f} {r[3]:-12.9f} "
                    f"{r[4]:-12.9f} {r[5]:-15.9f} {r[6]:-12.6f} {r[7]:-12.6f} "
                    f"{r[8]:-12.6f} {r[9]:-17.12f}\n")


def old_scalar(path, sc):
    with open(path, "w") as f:
        f.write("# SDBL flow\n# z sca\n")
        for r in sc:
            f.write(" ".join([f"{r[0]:-20.15f}"] + [f"{v:-14.10f}" for v in r[1:]]) + "\n")


def old_veg(dirpath, pts1, ids, params):
    with open(dirpath / "veg.inp.001", "w") as f:
        f.write("# position (i,j,k)\n")
        for i, j, k in pts1:
            f.write(f"{int(i):7d} {int(j):7d} {int(k):7d}\n")
    with open(dirpath / "veg_params.inp.001", "w") as f:
        f.write("# id lad cd ud dec lsize r_s\n")
        for n, b in enumerate(ids):
            f.write(f"{int(b):7d} " + " ".join(f"{p[n]:12.6f}" for p in params) + "\n")


def old_sveg(path, s):
    with open(path, "w") as f:
        f.write("# vegetation absorption on vegetation cells [W/m3]\n")
        np.savetxt(f, s, fmt="%6.4f")


def nc(case, kind):
    return read_input_file(case / file_name(kind, "001"))


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.case, self.prep = make_case(self.tmp.name)
        self.sim = self.prep.sim
        self.sim.pr, self.sim.ls, self.sim.sc = PR.copy(), LS.copy(), SC.copy()

    def veg(self, shift=0, n=3):
        pts = np.array([[1, 1, 1], [2, 1, 1], [2, 2, 2]])[:n] + 0
        pts[:, 0] = np.minimum(pts[:, 0] + shift, 4)
        self.sim.veg = {"points": pts - 1, "params": {
            "id": np.array([1, 1, 2])[:n], "lad": np.array([0.123456789, 0.5, 1.0000004])[:n],
            "cd": np.full(n, 0.2000004), "ud": np.full(n, 0.0002345678), "dec": np.full(n, 0.1),
            "lsize": np.full(n, 0.15), "r_s": np.full(n, 130.1234567)}}
        return pts


class TestQuantize(unittest.TestCase):
    def test_matches_format(self):
        v = np.array([[0.1234565, -3.0000005], [1e-9, 2.5]])
        out = quantize(v, "%12.6f")
        self.assertEqual(out.dtype, np.float64)
        self.assertTrue(np.array_equal(out, np.array([[float(f"{x:12.6f}") for x in r] for r in v])))

    def test_overflow_raises_unless_free_format(self):
        with self.assertRaises(ValueError):
            quantize([1e5], "%10.4f")
        self.assertEqual(quantize([1e5], "%10.4f", fixed_width=False)[0], 1e5)
        with self.assertRaises(ValueError):
            quantize([float("nan")], "%10.4f", fixed_width=False)


class TestWritersMatchLegacyParse(Base):
    def test_prof(self):
        self.prep.forcing.write_prof()
        old_prof(self.case / "p.txt", PR)
        want = legacy.read_prof(self.case / "p.txt", KTOT)
        init = nc(self.case, "udales")[1]["/init"]
        for k, v in want.items():
            self.assertTrue(np.array_equal(init[k], v), k)

    def test_lscale(self):
        self.prep.forcing.write_prof()
        self.prep.forcing.write_lscale()
        old_lscale(self.case / "l.txt", LS)
        want = legacy.read_lscale(self.case / "l.txt", KTOT)
        g = nc(self.case, "udales_forcing")[1]["/largescale"]
        self.assertEqual(g["time_largescale"].tolist(), [0.0])
        for k, v in want.items():
            if k != "height":
                self.assertEqual(g[k].shape, (1, KTOT))
                self.assertTrue(np.array_equal(g[k][0], v), k)

    def test_scalar(self):
        self.prep.forcing.write_prof()
        self.prep.scalars.write_scalar()
        old_scalar(self.case / "s.txt", SC)
        _, sv = legacy.read_scalar_with_height(self.case / "s.txt", KTOT, 2)
        init = nc(self.case, "udales")[1]["/init"]
        self.assertTrue(np.array_equal(init["sv"], sv))
        self.assertTrue(np.array_equal(init["zt"], quantize(PR[:, 0], "%20.15f")))

    def test_veg(self):
        self.prep.forcing.write_prof()
        pts = self.veg()
        self.prep.vegetation.save()
        p = self.sim.veg["params"]
        old_veg(self.case, pts, p["id"], [p[k] for k in ("lad", "cd", "ud", "dec", "lsize", "r_s")])
        i3 = legacy.read_veg(self.case / "veg.inp.001")
        want = legacy.read_veg_params(self.case / "veg_params.inp.001", 3)
        _, data, attrs = nc(self.case, "veg")
        g = data["/"]
        for m, c in enumerate("ijk"):
            self.assertTrue(np.array_equal(g[c], i3[:, m]))
        for k, v in want.items():
            self.assertTrue(np.array_equal(g[k], v), k)
        self.assertTrue(np.array_equal(g["zt"], nc(self.case, "udales")[1]["/init"]["zt"]))
        self.assertEqual(attrs["grid_itot"], 4)

    def test_sveg(self):
        self.prep.forcing.write_prof()
        self.veg()
        self.prep.vegetation.save()
        s = np.array([1.23456789, 12.34567, 0.00004])
        self.prep.radiation.write_netsw(np.zeros(2), s_veg=s)
        old_sveg(self.case / "sv.txt", s)
        want = legacy.read_sveg(self.case / "sv.txt", 3)
        _, data, attrs = nc(self.case, "veg_forcing")
        self.assertTrue(np.array_equal(data["/sw"]["sw"][0], want))
        self.assertEqual(data["/sw"]["time_sw"].tolist(), [0.0])
        self.assertEqual(attrs["component_signature_id"], nc(self.case, "veg")[2]["signature_id"])


class TestGroupsSurvive(Base):
    def test_update_keeps_other_groups(self):
        self.prep.forcing.write_prof()
        self.prep.forcing.write_lscale()
        before = nc(self.case, "udales_forcing")
        extra = {"/surf": {k: np.zeros(2) for k in
                           ("time_surf", "bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz")}}
        update_input_file(self.case / file_name("udales_forcing", "001"), "udales_forcing",
                          extra, before[2])
        self.prep.forcing.write_lscale()
        after = nc(self.case, "udales_forcing")[1]
        self.assertIn("/surf", after)
        self.assertIn("/largescale", after)

    def test_scalar_survives_prof_rewrite_and_prof_survives_scalar(self):
        self.prep.forcing.write_prof()
        self.prep.scalars.write_scalar()
        self.prep.forcing.write_prof(force=True)
        init = nc(self.case, "udales")[1]["/init"]
        self.assertIn("sv", init)
        self.assertIn("thl", init)

    def test_write_input_groups_requires_component(self):
        with self.assertRaisesRegex(ValueError, "udales"):
            self.prep.forcing.write_lscale()

    def test_keep_if_exists_only_with_matching_signature(self):
        self.prep.forcing.write_prof()
        with self.assertWarns(UserWarning):
            self.prep.forcing.write_prof()
        # a file of another grid: not kept, and the write is refused naming the signature
        (self.case / "namoptions.001").write_text(NAMOPTIONS.replace("itot = 4", "itot = 8"))
        with self.assertRaisesRegex(ValueError, "sig_itot"):
            self.prep.forcing.write_prof()


class TestComponentSignature(Base):
    def test_forcing_component_id_equals_udales_signature(self):
        self.prep.forcing.write_prof()
        self.prep.forcing.write_lscale()
        self.assertEqual(nc(self.case, "udales_forcing")[2]["component_signature_id"],
                         nc(self.case, "udales")[2]["signature_id"])

    def test_run_all_always_writes_forcing_file(self):
        self.prep.sim.ltrees = False
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.prep.forcing.run_all()
        self.assertTrue((self.case / file_name("udales_forcing", "001")).is_file())


class TestStale(Base):
    def _full(self):
        for name in ("grid", "forcing", "scalars", "vegetation", "ibm", "radiation"):
            pass
        from udprep import _netcdf_io as n
        return n

    def test_full_run_deletes_stale_and_logs(self):
        self.prep.forcing.write_prof()
        self.prep.forcing.write_lscale()
        (self.case / "namoptions.001").write_text(NAMOPTIONS.replace("itot = 4", "itot = 8"))
        n = self._full()
        with self.assertLogs("udbase_inputs.writer", logging.WARNING) as cm:
            removed = n.begin_full_run(self.sim)
        n.end_full_run(self.sim)
        self.assertEqual(len(removed), 2)
        self.assertIn("stale", cm.output[0])
        self.assertFalse((self.case / file_name("udales", "001")).exists())
        self.assertFalse((self.case / file_name("udales_forcing", "001")).exists())

    def test_single_stage_refuses_changed_component_signature(self):
        self.prep.forcing.write_prof()
        (self.case / "namoptions.001").write_text(NAMOPTIONS.replace("xlen = 40.0", "xlen = 50.0"))
        with self.assertRaisesRegex(ValueError, "sig_xlen.*delete|delete.*rerun"):
            self.prep.forcing.write_prof(force=True)

    def test_changed_voxels_single_stage_refuses_full_run_deletes(self):
        self.prep.forcing.write_prof()
        self.veg()
        self.prep.vegetation.save()
        self.prep.radiation.write_netsw(np.zeros(2), s_veg=np.ones(3))
        fpath = self.case / file_name("veg_forcing", "001")
        self.assertTrue(fpath.is_file())
        self.veg(shift=1)
        with self.assertRaisesRegex(ValueError, "voxels.*delete"):
            self.prep.vegetation.save()
        self.assertTrue(fpath.is_file())
        from udprep import _netcdf_io as n
        self.sim._udprep_full_run = True
        with self.assertLogs("udprep._netcdf_io", logging.WARNING):
            self.prep.vegetation.save()
        self.assertFalse(fpath.exists())

    def test_unchanged_voxels_keep_forcing(self):
        self.prep.forcing.write_prof()
        self.veg()
        self.prep.vegetation.save()
        self.prep.radiation.write_netsw(np.zeros(2), s_veg=np.ones(3))
        self.veg()
        self.prep.vegetation.save()
        self.assertTrue((self.case / file_name("veg_forcing", "001")).is_file())


class TestRunAll(Base):
    def test_run_all_writes_every_nc_input_and_cleans_stale_ones(self):
        (self.case / "trees.inp.001").write_text("1 2 1 1 1 1\n", encoding="ascii")
        # a stale file from another grid is deleted (and logged) at the start of run_all
        self.prep.forcing.write_prof()
        (self.case / "namoptions.001").write_text(NAMOPTIONS.replace("xlen = 40.0", "xlen = 41.0"))
        sim = self.sim
        sim.xlen = 41.0
        with warnings.catch_warnings(), self.assertLogs("udbase_inputs.writer", logging.WARNING):
            warnings.simplefilter("ignore")
            self.prep.run_all()
        ud, fo, veg = (nc(self.case, k) for k in ("udales", "udales_forcing", "veg"))
        self.assertEqual(fo[2]["component_signature_id"], ud[2]["signature_id"])
        self.assertEqual(ud[2]["sig_xlen"], 41.0)
        self.assertIn("sv", ud[1]["/init"])
        self.assertIn("/largescale", fo[1])
        self.assertEqual(len(veg[1]["/"]["i"]), 2)
        self.assertFalse(getattr(sim, "_udprep_full_run"))
        self.assertFalse((self.case / "prof.inp.001").exists())
        self.assertFalse((self.case / "lscale.inp.001").exists())


class TestNoDeprecatedKeys(Base):
    def test_namoptions_gains_no_deprecated_key(self):
        before = (self.case / "namoptions.001").read_text()
        self.prep.forcing.write_prof()
        self.veg()
        self.prep.vegetation.save()
        self.sim.ntrees = 3          # as load_block sets it
        self.prep.vegetation.write_changed_params()
        text = (self.case / "namoptions.001").read_text().lower()
        for key in ("ntrees", "nsolpts", "nbndpts", "nfctsecs", "ntimedepsurf", "ntimedepnudge"):
            self.assertNotIn(key, text)
        self.assertNotIn("ntrees", before)


if __name__ == "__main__":
    unittest.main()
