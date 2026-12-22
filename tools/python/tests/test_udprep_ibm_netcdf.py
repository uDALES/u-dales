"""IBM preprocessing returns its point lists and udprep writes /ibm of udales.nc.inp (issue #437).

A small box STL case is run through the real f2py module.  The groups written directly are
compared with the groups the converter builds from the text the same Fortran run writes with
``write_text=True``: bit for bit (dtype, shape, ``tobytes``) except the section areas and boundary
distances, which udprep keeps at full precision and the text holds to ``f10.4`` / ``f9.4`` (half a
unit in the last digit).
"""
import shutil
import unittest
import warnings
from unittest import mock
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import trimesh

from _common import PYTHON_DIR  # noqa: F401

import udbase
from udbase import UDBase
from udbase_inputs import legacy
from udbase_inputs.ncio import read_input_file
from udbase_inputs.schema import file_name
from udprep.udprep import UDPrep

BUILD = ("module load CMake/3.24.3-GCCcore-11.3.0 && env -u PYTHONPATH bash "
         "tools/build_preprocessing.sh common preprocessing_tools")
try:
    from udprep import ibm_preproc_f2py
    HAVE_F2PY = True
except ImportError:
    HAVE_F2PY = False
STALE_BUILD = HAVE_F2PY and not hasattr(ibm_preproc_f2py, "ibm_preproc_mod")

DEPRECATED = ["nfcts"] + [f"{k}_{x}" for k in ("nsolpts", "nbndpts", "nfctsecs") for x in "uvwc"]
NAMOPTIONS = """&RUN
iexpnr = 1
/
&DOMAIN
itot = 8
jtot = 8
ktot = 8
xlen = 80.0
ylen = 80.0
zsize = 80.0
/
&WALLS
libm = .true.
iwallmom = 2
/
&INPS
stl_file = 'box.stl'
/
&PHYSICS
ltempeq = .true.
/
"""


def box_stl(path):
    lo, hi = np.array([13.0, 13.0, 0.0]), np.array([47.0, 47.0, 33.0])
    mesh = trimesh.creation.box(bounds=np.array([lo, hi]))
    mesh.export(str(path))


def make_case(root):
    d = Path(root)
    (d / "namoptions.001").write_text(NAMOPTIONS, encoding="ascii")
    box_stl(d / "box.stl")
    return d


def open_prep(d, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sim = UDBase("1", d, load_geometry=True, suppress_load_warnings=True)
    prep = UDPrep(sim)
    return prep


def ibm_groups(d):
    return {g: v for g, v in read_input_file(Path(d) / file_name("udales", "001"))[1].items()
            if g.startswith("/ibm/")}


SECTION_TEXT_ATOL = 0.5e-4 * (1 + 1e-9)    # f10.4 areas, f9.4 distances: half a unit of the last digit


def assert_same_groups(tc, a, b):
    tc.assertEqual(sorted(a), sorted(b))
    for g in a:
        tc.assertEqual(sorted(a[g]), sorted(b[g]))
        for name in a[g]:
            x, y = a[g][name], b[g][name]
            tc.assertEqual((g, name, x.dtype, x.shape), (g, name, y.dtype, y.shape))
            if name == "sections":
                # columns: facet id, area, boundary point id, distance
                for col in (0, 2):
                    tc.assertEqual(x[:, col].tobytes(), y[:, col].tobytes(), f"{g}/{name}[{col}]")
                for col in (1, 3):
                    err = np.abs(x[:, col] - y[:, col])
                    tc.assertTrue(bool(np.all(err <= SECTION_TEXT_ATOL)),
                                  f"{g}/{name}[{col}] max diff {err.max() if err.size else 0}")
            else:
                tc.assertEqual(x.tobytes(), y.tobytes(), f"{g}/{name}")


@unittest.skipUnless(HAVE_F2PY, "ibm_preproc_f2py is not built")
class TestIbmNetcdf(unittest.TestCase):
    def setUp(self):
        if STALE_BUILD:
            self.fail(f"the ibm_preproc_f2py module is stale (no ibm_preproc_mod result arrays): "
                      f"rebuild the preprocessing tools: {BUILD}")
        self._tmp = TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.root = Path(self._tmp.name)

    def case(self, name):
        d = self.root / name
        d.mkdir()
        make_case(d)
        return d

    def test_direct_equals_converted_text(self):
        a, b = self.case("direct"), self.case("text")
        prep_a = open_prep(a)
        prep_a.ibm.run_ibm()
        prep_b = open_prep(b)
        prep_b.ibm._run_ibm_via_f2py(write_text=True)
        for x in "uvwc":
            for n in ("solid", "fluid_boundary", "facet_sections"):
                self.assertTrue((b / f"{n}_{x}.txt").is_file(), f"{n}_{x}.txt")
        self.assertFalse((a / "solid_u.txt").exists())
        self.assertFalse((a / "fluid_boundary_c.txt").exists())
        self.assertFalse((a / "facet_sections_c.txt").exists())
        (b / file_name("udales", "001")).unlink()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            udbase.convert_legacy_inputs(b, kinds=["udales"])
        ga, gb = ibm_groups(a), ibm_groups(b)
        self.assertEqual(sorted(ga), ["/ibm/c", "/ibm/u", "/ibm/v", "/ibm/w"])
        self.assertGreater(len(ga["/ibm/c"]["solid"]), 0)
        self.assertGreater(len(ga["/ibm/c"]["sections"]), 0)
        assert_same_groups(self, ga, gb)
        # kept at full precision: some area / distance is not a multiple of 1e-4
        for col in (1, 3):
            v = np.concatenate([ga[g]["sections"][:, col] for g in ga])
            self.assertTrue(np.any(np.abs(v * 1e4 - np.round(v * 1e4)) > 1e-6), col)

    def test_namoptions_gains_no_deprecated_count(self):
        d = self.case("nml")
        prep = open_prep(d)
        prep.ibm.run_ibm()
        text = (d / "namoptions.001").read_text().lower()
        for key in DEPRECATED:
            self.assertNotIn(key, text)
        self.assertGreater(prep.sim.nsolpts_c, 0)    # sim still carries the counts

    def test_legacy_backend_updates_only_ibm(self):
        d, ref = self.case("legacy"), self.case("ref")
        prep_ref = open_prep(ref)
        prep_ref.ibm.run_ibm()
        prep = open_prep(d)
        # a udales.nc.inp that already holds /init (and a marker of what the backend must keep)
        zt = np.asarray(prep.sim.zt, dtype=np.float64)[:8]
        init = {"/init": {"zt": zt, **{k: np.full(8, i + 1.0) for i, k in
                                       enumerate(("thl", "qt", "u", "v", "tke"))}}}
        udbase.write_input_groups(d, "udales", init, expnr="001")
        before = read_input_file(d / file_name("udales", "001"))[1]["/init"]
        prep.ibm.run_ibm(backend="legacy")
        after = read_input_file(d / file_name("udales", "001"))[1]
        assert_same_groups(self, {"/init": before}, {"/init": after["/init"]})
        assert_same_groups(self, ibm_groups(ref), ibm_groups(d))
        self.assertEqual(sorted(p.name for p in d.glob("*.txt")), [])    # no legacy text left behind

    def _copy_case(self, name, source):
        d = self.case(name)
        (d / "namoptions.001").write_text(
            NAMOPTIONS.replace("&WALLS\n", "&WALLS\ngen_geom = .false.\n"), encoding="ascii")
        prep = open_prep(d)
        prep.ibm.gen_geom = False
        prep.ibm.geom_path = str(source)
        return d, prep

    def _write_netcdf_geom(self, prep_src):
        prep_src.ibm.write_facets()
        prep_src.ibm.write_facetarea()
        prep_src.ibm.write_factypes()

    def _write_legacy_geom_files(self, src):
        # Valid legacy text files (1 facet, k=3 thermal layers) for the text fallback test.
        (src / "facets.inp.001").write_text(
            "# type nx ny nz\n1 0.0 0.0 1.0\n", encoding="ascii"
        )
        (src / "facetarea.inp.001").write_text(
            "# area of facets\n1.000000\n", encoding="ascii"
        )
        (src / "factypes.inp.001").write_text(
            "# walltype, 3 layers\n"
            "# 1=concrete\n"
            "# wallid lGR z0 z0h al em d1 d2 d3 C1 C2 C3 l1 l2 l3 k1 k2 k3 k4\n"
            "1 0 0.05 0.00035 0.50 0.85 0.12 0.12 0.12 "
            "2500000 2500000 2500000 1.0000 1.0000 1.0000 "
            "0.00000040 0.00000040 0.00000040 0.00000040\n",
            encoding="ascii",
        )

    def test_copy_geom_outputs_from_netcdf_source(self):
        src = self.case("src_nc")
        prep_src = open_prep(src)
        prep_src.ibm.run_ibm()
        self._write_netcdf_geom(prep_src)
        d, prep = self._copy_case("copy_nc", src)
        prep.ibm.calculate_facet_sections_uvw = True
        prep.ibm.calculate_facet_sections_c = True
        prep.ibm.copy_geom_outputs()
        assert_same_groups(self, ibm_groups(src), ibm_groups(d))
        assert_same_groups(
            self,
            {"/facets": read_input_file(src / file_name("geometry", "001"))[1]["/facets"]},
            {"/facets": read_input_file(d / file_name("geometry", "001"))[1]["/facets"]},
        )
        assert_same_groups(
            self,
            {"/materials": read_input_file(src / file_name("seb", "001"))[1]["/materials"]},
            {"/materials": read_input_file(d / file_name("seb", "001"))[1]["/materials"]},
        )
        self.assertEqual(prep.sim.nsolpts_c, len(ibm_groups(src)["/ibm/c"]["solid"]))
        text = (d / "namoptions.001").read_text().lower()
        for key in DEPRECATED:
            self.assertNotIn(key, text)

    def test_copy_geom_outputs_from_text_source(self):
        src = self.case("src_txt")
        open_prep(src).ibm._run_ibm_via_f2py(write_text=True)
        (src / file_name("udales", "001")).unlink()
        self._write_legacy_geom_files(src)
        d, prep = self._copy_case("copy_txt", src)
        prep.ibm.calculate_facet_sections_uvw = True
        prep.ibm.calculate_facet_sections_c = True
        prep.ibm.copy_geom_outputs()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            udbase.convert_legacy_inputs(src, kinds=["udales"])
        assert_same_groups(self, ibm_groups(src), ibm_groups(d))
        self.assertFalse((d / "solid_u.txt").exists())
        self.assertFalse((d / "facets.inp.001").exists())
        self.assertFalse((d / "factypes.inp.001").exists())
        self.assertFalse((d / "facetarea.inp.001").exists())
        self.assertIn("/facets", read_input_file(d / file_name("geometry", "001"))[1])
        self.assertIn("/materials", read_input_file(d / file_name("seb", "001"))[1])

    def test_copy_geom_outputs_reloads_sim(self):
        src = self.case("src_reload")
        prep_src = open_prep(src)
        prep_src.ibm.run_ibm()
        self._write_netcdf_geom(prep_src)
        d, prep = self._copy_case("copy_reload", src)
        prep.ibm.calculate_facet_sections_uvw = prep.ibm.calculate_facet_sections_c = True
        self.assertIsNone(prep.sim.Sc)
        prep.ibm.copy_geom_outputs()
        self.assertTrue(prep.sim.Sc.any())
        self.assertIn("c", prep.sim.facsec)

    def test_run_ibm_refuses_stale_file_before_running(self):
        d = self.case("stale")
        prep = open_prep(d)
        prep.ibm.run_ibm()
        prep2 = open_prep(d)
        prep2.sim.itot = 16
        for backend in ("f2py", "legacy"):
            with mock.patch.object(prep2.ibm, "_run_ibm_via_f2py") as f2, \
                    mock.patch.object(prep2.ibm, "_run_ibm_via_legacy") as lg, \
                    mock.patch.object(prep2.ibm, "_write_ibm_input_files") as wr:
                with self.assertRaisesRegex(ValueError, "sig_itot"):
                    prep2.ibm.run_ibm(backend=backend)
                f2.assert_not_called(); lg.assert_not_called(); wr.assert_not_called()

    def test_copy_geom_outputs_refuses_other_grid(self):
        src = self.case("src_other")
        prep_src = open_prep(src)
        prep_src.ibm.run_ibm()
        self._write_netcdf_geom(prep_src)
        d, prep = self._copy_case("copy_other", src)
        prep.sim.itot = 16
        prep.ibm.calculate_facet_sections_uvw = prep.ibm.calculate_facet_sections_c = True
        with self.assertRaisesRegex(ValueError, "sig_itot"):
            prep.ibm.copy_geom_outputs()


if __name__ == "__main__":
    unittest.main()
