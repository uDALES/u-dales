"""udprep stages write the solver's NetCDF inputs at full float64 precision.

Each writer is checked against the legacy text parse: the test reimplements the old text
format, writes it, parses it with ``udbase_inputs.legacy`` and compares with the group the
stage wrote.  The text holds the values rounded to its format, so the comparison is to half a
unit in the last printed digit; the NetCDF values themselves are not rounded.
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
                      RNG.random(KTOT) * 3 - 1, np.array([-1e-9, 1e-9, -0.4e-6]), RNG.random(KTOT)])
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


def same(a, b):
    """Bit-identical arrays (dtype, shape and bytes: tells -0.0 from 0.0)."""
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def close(a, b, prec):
    """``a`` (full precision) is ``b`` (the same values printed with ``prec`` decimals)."""
    a, b = np.asarray(a), np.asarray(b)
    tol = 0.5 * 10.0 ** -prec * (1 + 1e-9) + 4 * np.finfo(float).eps * np.abs(b)   # + float noise
    return (a.dtype == b.dtype and a.shape == b.shape and bool(np.all(np.abs(a - b) <= tol)))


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
        self.sim.zt = PR[:, 0].copy()    # the voxels sit on the levels of the profiles in /init
        pts = np.array([[1, 1, 1], [2, 1, 1], [2, 2, 2]])[:n] + 0
        pts[:, 0] = np.minimum(pts[:, 0] + shift, 4)
        self.sim.veg = {"points": pts - 1, "params": {
            "id": np.array([1, 1, 2])[:n], "lad": np.array([0.123456789, 0.5, 1.0000004])[:n],
            "cd": np.full(n, 0.2000004), "ud": np.full(n, 0.0002345678), "dec": np.full(n, 0.1),
            "lsize": np.full(n, 0.15), "r_s": np.full(n, 130.1234567)}}
        return pts


class TestWritersMatchLegacyParse(Base):
    def test_values_are_not_rounded(self):
        self.prep.forcing.write_prof()
        init = nc(self.case, "udales")[1]["/init"]
        self.assertTrue(same(init["zt"], PR[:, 0]))
        self.assertTrue(same(init["thl"], PR[:, 1]))

    def test_prof(self):
        self.prep.forcing.write_prof()
        old_prof(self.case / "p.txt", PR)
        want = legacy.read_prof(self.case / "p.txt", KTOT)
        init = nc(self.case, "udales")[1]["/init"]
        for k, v in want.items():
            self.assertTrue(close(init[k], v, 15 if k == "zt" else 6), k)

    def test_lscale(self):
        self.prep.forcing.write_prof()
        self.prep.forcing.write_lscale()
        old_lscale(self.case / "l.txt", LS)
        want = legacy.read_lscale(self.case / "l.txt", KTOT)
        g = nc(self.case, "udales_forcing")[1]["/largescale"]
        self.assertEqual(g["time_largescale"].tolist(), [0.0])
        prec = dict(ug=6, vg=6, pgx=9, pgy=9, wfls=9, dqtdxls=6, dqtdyls=6, dqtdtls=6, thlpcar=12)
        from udbase_inputs.schema import var_name
        from udprep.udprep_forcing import _LSCALE_IDS
        for col, vid in enumerate(_LSCALE_IDS, start=1):    # stored unrounded
            n = var_name("udales_forcing", "largescale", vid)
            self.assertTrue(same(g[n][0], LS[:, col]), n)
        for k, v in want.items():
            if k != "height":
                self.assertEqual(g[k].shape, (1, KTOT))
                self.assertTrue(close(g[k][0], v, prec[k]), k)

    def test_scalar(self):
        self.prep.forcing.write_prof()
        self.prep.scalars.write_scalar()
        old_scalar(self.case / "s.txt", SC)
        _, sv = legacy.read_scalar_with_height(self.case / "s.txt", KTOT, 2)
        init = nc(self.case, "udales")[1]["/init"]
        self.assertTrue(close(init["sv"], sv, 10))
        self.assertTrue(same(init["sv"], np.ascontiguousarray(SC[:, 1:].T)))    # unrounded
        self.assertTrue(same(init["zt"], PR[:, 0]))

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
            self.assertTrue(same(g[c], i3[:, m]))
        for k, v in want.items():
            self.assertTrue(close(g[k], v, 6), k)
        for k in ("lad", "cd", "ud", "dec", "lsize", "r_s"):    # stored unrounded
            self.assertTrue(same(g[k], np.asarray(p[k], dtype=float)), k)
        self.assertTrue(same(g["zt"], nc(self.case, "udales")[1]["/init"]["zt"]))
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
        self.assertTrue(close(data["/sw"]["sw"][0], want, 4))
        self.assertTrue(same(data["/sw"]["sw"][0], s))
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
        self.sim.itot = 8
        with self.assertRaisesRegex(ValueError, r"sig_itot: file 4, namoptions 8"):
            self.prep.forcing.write_prof()

    def test_text_prof_without_init_warns(self):
        old_prof(self.case / "prof.inp.001", PR)
        with self.assertWarnsRegex(UserWarning, "prof.inp.001 exists but is ignored"):
            self.prep.forcing.write_prof()

    def test_scalar_messages_separate_missing_from_mismatch(self):
        with self.assertRaisesRegex(ValueError, "does not exist"):
            self.prep.scalars.write_scalar()
        self.prep.forcing.write_prof()
        self.sim.xlen = 50.0
        with self.assertRaisesRegex(ValueError, "signature of udales.nc.inp.001 does not match.*sig_xlen"):
            self.prep.scalars.write_scalar()

    def test_converter_still_requires_sv(self):
        """Only ``update_input_file`` may leave ``/init/sv`` out."""
        from udbase_inputs.ncio import write_input_file
        from udbase_inputs.legacy import load_case_config
        from udbase_inputs.signature import build_signature
        cfg = load_case_config(self.case, "001")
        attrs = {**build_signature(cfg, self.case, "udales"), "source_files": "[]",
                 "created_by": "t"}
        init = {k: np.zeros(KTOT) for k in ("zt", "thl", "qt", "u", "v", "tke")}
        with self.assertRaisesRegex(ValueError, "sv"):
            write_input_file(self.case / "x.nc.inp", "udales", {"/init": init}, attrs, partial=True)
        self.assertFalse((self.case / "x.nc.inp").exists())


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
    def test_full_run_deletes_stale_and_logs(self):
        from udprep import _netcdf_io as n
        self.prep.forcing.write_prof()
        self.prep.forcing.write_lscale()
        self.sim.itot = 8        # the run now describes another grid
        with self.assertLogs("udbase_inputs.writer", logging.WARNING) as cm:
            removed = n.begin_full_run(self.sim)
        n.end_full_run(self.sim)
        self.assertEqual(len(removed), 2)
        self.assertIn("stale", cm.output[0])
        self.assertIn("sig_itot", cm.output[0])
        self.assertFalse((self.case / file_name("udales", "001")).exists())
        self.assertFalse((self.case / file_name("udales_forcing", "001")).exists())

    def test_single_stage_refuses_changed_component_signature(self):
        self.prep.forcing.write_prof()
        self.sim.xlen = 50.0
        with self.assertRaises(ValueError) as cm:
            self.prep.forcing.write_prof(force=True)
        msg = str(cm.exception)
        self.assertIn("sig_xlen", msg)
        self.assertIn("40.0", msg)
        self.assertNotIn("np.float64", msg)
        self.assertRegex(msg, "delete .*rerun")

    def test_changed_voxels_or_lad_single_stage_refuses_full_run_deletes(self):
        self.prep.forcing.write_prof()
        self.veg()
        self.prep.vegetation.save()
        self.prep.radiation.write_netsw(np.zeros(2), s_veg=np.ones(3))
        fpath = self.case / file_name("veg_forcing", "001")
        self.assertTrue(fpath.is_file())
        for change in ("voxels", "lad"):
            with self.subTest(change):
                if change == "voxels":
                    self.veg(shift=1)
                else:
                    self.veg()
                    self.sim.veg["params"]["lad"] = self.sim.veg["params"]["lad"] * 2
                with self.assertRaisesRegex(ValueError, "voxels.*lad.*delete"):
                    self.prep.vegetation.save()
                self.assertTrue(fpath.is_file())
                self.sim._udprep_full_run = True
                with self.assertLogs("udprep._netcdf_io", logging.WARNING):
                    self.prep.vegetation.save()
                self.sim._udprep_full_run = False
                self.assertFalse(fpath.exists())
                self.prep.radiation.write_netsw(np.zeros(2), s_veg=np.ones(3))

    def test_unchanged_voxels_keep_forcing(self):
        self.prep.forcing.write_prof()
        self.veg()
        self.prep.vegetation.save()
        self.prep.radiation.write_netsw(np.zeros(2), s_veg=np.ones(3))
        self.veg()
        self.prep.vegetation.save()
        self.assertTrue((self.case / file_name("veg_forcing", "001")).is_file())

    def test_writing_udales_warns_when_forcing_drives_another_signature(self):
        self.prep.forcing.write_prof()
        self.prep.forcing.write_lscale()
        (self.case / file_name("udales", "001")).unlink()
        self.sim.xlen = 50.0     # the new udales has another signature_id
        with self.assertWarnsRegex(UserWarning, "udales_forcing.nc.inp.001 drives a different udales"):
            self.prep.forcing.write_prof()


class TestUnknownDigestIsNotStale(Base):
    """An absent STL / trees file gives digest "": unknown, not different (as in the converter)."""

    def test_removed_inputs_delete_nothing_and_keep_the_stored_digest(self):
        from udprep import _netcdf_io as n
        namoptions = NAMOPTIONS.replace("ltrees = .true.", "ltrees = .true.\ntreesfile = 'trees.inp.001'\n"
                                        "stl_file = 'geom.001.stl'")
        (self.case / "namoptions.001").write_text(namoptions)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.sim = UDBase("1", self.case, load_geometry=False, suppress_load_warnings=True)
            self.prep = UDPrep(self.sim)
        self.sim.pr, self.sim.ls, self.sim.sc = PR.copy(), LS.copy(), SC.copy()
        (self.case / "geom.001.stl").write_text("solid x\nendsolid x\n")
        (self.case / "trees.inp.001").write_text("1 2 1 1 1 1\n")
        self.prep.forcing.write_prof()
        self.prep.forcing.write_lscale()
        self.sim.zt = PR[:, 0].copy()    # the voxels sit on the levels of the profiles in /init
        self.prep.vegetation.run_all()
        self.prep.radiation.write_netsw(np.zeros(2), s_veg=np.ones(2))
        before = {k: nc(self.case, k)[2]["signature_id"] for k in
                  ("udales", "udales_forcing", "veg", "veg_forcing")}
        self.assertNotEqual(nc(self.case, "udales")[2]["sig_geometry_sha256"], "")
        (self.case / "geom.001.stl").unlink()
        (self.case / "trees.inp.001").unlink()
        self.assertEqual(n.begin_full_run(self.sim), [])
        n.end_full_run(self.sim)
        self.prep.forcing.write_prof(force=True)     # single stages still accept the files
        self.prep.forcing.write_lscale()
        after = {k: nc(self.case, k)[2]["signature_id"] for k in before}
        self.assertEqual(before, after)
        self.assertNotEqual(nc(self.case, "udales")[2]["sig_geometry_sha256"], "")


class TestRunAll(Base):
    def test_tutorial_workflow_python_override_run_all_then_write_changed_params(self):
        """Parameters set in Python, run_all, then write_changed_params (udprep_tutorial.py)."""
        (self.case / "trees.inp.001").write_text("1 2 1 1 1 1\n")
        # a file from an earlier run of another grid is replaced (deleted and logged) ...
        self.prep.forcing.write_prof()
        # ... for parameters that exist only in the Python session, namoptions still the old
        self.sim.xlen = 41.0
        self.sim.nsv = 2
        with warnings.catch_warnings(), self.assertLogs("udbase_inputs.writer", logging.WARNING):
            warnings.simplefilter("ignore")
            self.prep.run_all()
            self.prep.write_changed_params()
        ud, fo, veg = (nc(self.case, k) for k in ("udales", "udales_forcing", "veg"))
        self.assertEqual(ud[2]["sig_xlen"], 41.0)
        self.assertEqual(veg[2]["sig_xlen"], 41.0)
        self.assertEqual(fo[2]["component_signature_id"], ud[2]["signature_id"])
        self.assertIn("sv", ud[1]["/init"])
        self.assertIn("/largescale", fo[1])
        self.assertEqual(len(veg[1]["/"]["i"]), 2)
        self.assertFalse(getattr(self.sim, "_udprep_full_run"))
        self.assertFalse((self.case / "prof.inp.001").exists())
        self.assertFalse((self.case / "lscale.inp.001").exists())
        # write_changed_params brought namoptions in line: the next single stage is accepted
        self.assertIn("41", (self.case / "namoptions.001").read_text())
        prep2 = UDPrep(UDBase("1", self.case, load_geometry=False, suppress_load_warnings=True))
        prep2.sim.ls = LS.copy()
        prep2.forcing.write_lscale()

    def test_python_ktot_override_is_stamped_in_the_signature(self):
        self.sim.ktot = 3
        self.sim.nsv = 3
        self.sim.sc = np.column_stack([SC, SC[:, 1]])
        self.prep.forcing.write_prof()
        self.prep.scalars.write_scalar()
        self.assertEqual(nc(self.case, "udales")[2]["sig_nsv"], 3)
        self.assertEqual(nc(self.case, "udales")[1]["/init"]["sv"].shape, (3, 3))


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


class TestNonFinite(Base):
    def test_inf_and_nan_are_refused_naming_the_variable(self):
        for bad in (np.inf, -np.inf, np.nan):
            with self.subTest(bad):
                pr = PR.copy()
                pr[1, 1] = bad
                self.sim.pr = pr
                with self.assertRaisesRegex(ValueError, r"cannot write non-finite value .* to /init/thl"):
                    self.prep.forcing.write_prof()
                self.assertFalse((self.case / file_name("udales", "001")).exists())

    def test_inf_lad(self):
        self.prep.forcing.write_prof()
        self.veg()
        self.sim.veg["params"]["lad"] = np.array([0.1, np.inf, 1.0])
        with self.assertRaisesRegex(ValueError, "non-finite value .* to /lad"):
            self.prep.vegetation.save()


class TestVegStaleness(Base):
    def test_converted_lad_is_not_stale_but_a_different_lad_is(self):
        self.prep.forcing.write_prof()
        self.veg()
        self.prep.vegetation.save()
        self.prep.radiation.write_netsw(np.zeros(2), s_veg=np.ones(3))
        fpath = self.case / file_name("veg_forcing", "001")
        # as a converted case holds it: lad printed with %12.6f
        lad = self.sim.veg["params"]["lad"]
        _, data, attrs = nc(self.case, "veg")
        data["/"]["lad"] = np.array([float(f"{x:12.6f}") for x in lad])
        update_input_file(self.case / file_name("veg", "001"), "veg", {"/": data["/"]}, attrs)
        self.prep.vegetation.save()          # full-precision lad of the same leaf area: not stale
        self.assertTrue(fpath.is_file())
        self.sim.veg["params"]["lad"] = lad + 1e-4
        with self.assertRaisesRegex(ValueError, "voxels.*lad.*delete"):
            self.prep.vegetation.save()
