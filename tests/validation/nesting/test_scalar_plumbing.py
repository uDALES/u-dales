#!/usr/bin/env python3
"""The harness's scalar plumbing (nesting v2 WP7), on synthetic data -- no solver.

* ``caselib.FieldDump`` finds the scalars in a field dump (``thl``, ``s1``),
  reads them, and :meth:`~caselib.FieldDump.child_scalar_block` cuts them with
  ``u``'s vertical rules: full height, a lower child (``nk``), and a nested top
  (``nk + 1`` levels, the last the parent's centre above the child lid);
* those blocks go through ``udprep.nesting.slabs_from_fields(scalars=)`` into
  the slabs the solver reads: ``thl_west`` m = 1 is the parent's first interior
  cell, ``thl_top``'s last level the parent above the lid;
* ``caselib.heated_facets`` picks exactly the ground and roof facets of a cube
  array, and ``write_facet_temperatures`` writes them hot, the walls not;
* a velocity-only preset writes no scalar key anywhere (``scalar_names`` empty,
  ``fieldvars = 'u0,v0,w0'``, the same namelist keys as before WP7) and
  ``write_prof`` formats a scalar ``thl`` exactly as before.

Run directly:

    python tests/validation/nesting/test_scalar_plumbing.py
"""

from __future__ import annotations

import shutil
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import numpy as np

import caselib
import make_child_case
import make_parent_case
from config import FacetHeating, get_preset

NI, NJ, NK, DX = 10, 8, 6, 2.0


def _write_dump(path: Path, fields, times) -> None:
    """One ``ins_field.000.<nr>.nc`` (a single x-processor column) of ``fields``,
    each ``(time, x, y, z)``, stored ``(time, z, y, x)`` as out_instants does."""
    from netCDF4 import Dataset

    with Dataset(path, "w") as ds:
        for name, n in (("time", None), ("xm", NI), ("ym", NJ), ("zm", NK),
                        ("xt", NI), ("yt", NJ), ("zt", NK)):
            ds.createDimension(name, n)
        ds.createVariable("time", "f4", ("time",))[:] = times
        for name, n in (("xm", NI), ("ym", NJ), ("zm", NK)):
            ds.createVariable(name, "f4", (name,))[:] = np.arange(n) * DX
        for name, a in fields.items():
            ds.createVariable(name, "f4", ("time", "zt", "yt", "xt"))[:] = \
                np.transpose(a, (0, 3, 2, 1))


class TestFieldDumpScalars(unittest.TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        cls.tmp = Path(tempfile.mkdtemp(prefix="udales-scalar-plumbing-"))
        cls.addClassCleanup(shutil.rmtree, cls.tmp, ignore_errors=True)
        rng = np.random.default_rng(7)
        cls.fields = {n: rng.standard_normal((3, NI, NJ, NK)).astype(np.float32)
                      for n in ("u", "v", "w")}
        z = (np.arange(NK) + 0.5) * DX
        cls.fields["thl"] = (288.0 + 0.1 * z[None, None, None, :]
                             + rng.standard_normal((3, NI, NJ, NK))).astype(np.float32)
        cls.fields["s1"] = rng.random((3, NI, NJ, NK)).astype(np.float32)
        _write_dump(cls.tmp / "ins_field.000.999.nc", cls.fields, [0.0, 3.0, 6.0])

    def test_scalars_found_and_read(self):
        with caselib.FieldDump(self.tmp, "999", DX) as d:
            self.assertEqual(d.scalars, ("thl", "s1"))
            sc = d.read_scalars(1)
            for n in ("thl", "s1"):
                self.assertTrue(np.array_equal(sc[n], self.fields[n][1].astype(np.float64)))
            with self.assertRaisesRegex(KeyError, "carries no qt"):
                d.read_scalars(0, ("qt",))

    def test_cut_follows_u(self):
        with caselib.FieldDump(self.tmp, "999", DX) as d:
            sc = d.read_scalars(0)
            u, v, w = d.read_level(0)
            i0, j0, ni, nj = 2, 1, 6, 5
            full = d.child_scalar_block(sc, i0, j0, ni, nj)
            self.assertEqual(full["thl"].shape, (ni, nj, NK))
            low = d.child_scalar_block(sc, i0, j0, ni, nj, nk=4)
            self.assertEqual(low["thl"].shape, (ni, nj, 4))
            top = d.child_scalar_block(sc, i0, j0, ni, nj, nk=4, top=True)
            cu, _, _ = d.child_block(u, v, w, i0, j0, ni, nj, nk=4, top=True)
            self.assertEqual(top["thl"].shape[2], cu.shape[2])   # same levels as u
            self.assertTrue(np.array_equal(top["thl"][:, :, 4], sc["thl"][i0:i0 + ni,
                                                                         j0:j0 + nj, 4]))
            with self.assertRaises(ValueError):
                d.child_scalar_block(sc, i0, j0, ni, nj, nk=NK, top=True)

    def test_slabs_carry_the_parent(self):
        from udprep.nesting import NestGrid, slabs_from_fields

        i0, j0, ni, nj, nk, nzone, ntop = 2, 1, 6, 5, 4, 2, 1
        with caselib.FieldDump(self.tmp, "999", DX) as d:
            sc = d.read_scalars(2)
            u, v, w = d.read_level(2)
            cu, cv, cw = d.child_block(u, v, w, i0, j0, ni, nj, nk=nk, top=True)
            cs = d.child_scalar_block(sc, i0, j0, ni, nj, nk=nk, top=True)
        grid = NestGrid.uniform(ni, nj, nk, ni * DX, nj * DX, nk * DX)
        slabs = slabs_from_fields(grid, nzone, cu, cv, cw, nzone_top=ntop, scalars=cs)
        par = sc["thl"][i0:i0 + ni, j0:j0 + nj]
        # west slab (yf, zf, nz): m = 1 is the first interior cell i = 1
        self.assertTrue(np.array_equal(slabs["thl_west"][:, :, 0], par[0, :, :nk]))
        # east slab: m = nzone is the last interior cell i = ni
        self.assertTrue(np.array_equal(slabs["thl_east"][:, :, -1], par[-1, :, :nk]))
        # top slab (yf, xf, nzt): the ghost centre is the parent above the lid
        self.assertTrue(np.array_equal(slabs["thl_top"][:, :, -1], par[:, :, nk].T))
        self.assertIn("s1_north", slabs)


class TestFacetHeatingAndPresets(unittest.TestCase):

    def test_heated_facets_are_ground_and_roofs(self):
        import trimesh

        p = get_preset("tiny")
        root = Path(tempfile.mkdtemp(prefix="udales-heated-facets-"))
        self.addCleanup(shutil.rmtree, root, ignore_errors=True)
        tmp = root / "999"
        tmp.mkdir()
        centres = np.array([[16.0, 16.0], [48.0, 16.0]])
        caselib.cube_mesh(p, centres, 64.0, 32.0).stl.export(str(tmp / "geom.999.stl"))
        mesh = trimesh.load_mesh(str(tmp / "geom.999.stl"))
        with (tmp / "facets.inp.999").open("w") as fh:
            fh.write("# type nx ny nz\n")
            for n in mesh.face_normals:
                fh.write(f"1 {n[0]:.6f} {n[1]:.6f} {n[2]:.6f}\n")
        cls = caselib.classify_facets(tmp, p.building_height)
        # the unit-cube tessellation: the same count on the roof and on each
        # of the four walls of every cube
        nroof = int((cls == caselib.FACET_ROOF).sum())
        self.assertGreater(nroof, 0)
        self.assertEqual(nroof % len(centres), 0)
        self.assertEqual(int((cls == caselib.FACET_WALL).sum()), 4 * nroof)
        self.assertGreater(int((cls == caselib.FACET_GROUND).sum()), 0)
        counts = caselib.write_facet_temperatures(tmp, FacetHeating(288.0, 298.0),
                                                  p.building_height)
        temps = np.loadtxt(tmp / "Tfacinit.inp.999", skiprows=1)
        hot = caselib.heated_facets(tmp, p.building_height)
        self.assertTrue(np.all(temps[hot] == 298.0) and np.all(temps[~hot] == 288.0))
        self.assertEqual(int(hot.sum()), counts["ground"] + counts["roof"])
        self.assertTrue(np.array_equal(hot, np.isclose(mesh.face_normals[:, 2], 1.0)))

    def test_velocity_only_presets_are_unchanged(self):
        for name in ("tiny", "v8", "v8-rigid"):
            p = get_preset(name)
            self.assertEqual(p.scalar_names, ())
            self.assertEqual(p.fieldvars, "u0,v0,w0")
            for sections in (make_parent_case.parent_sections(p, warmstart=True,
                                                              startfile="x"),
                             make_child_case.child_sections(p, 100.0)):
                self.assertNotIn("SCALARS", sections)
                self.assertNotIn("ENERGYBALANCE", sections)
                self.assertNotIn("BCxT", sections["BC"])
                self.assertEqual(sections["WALLS"]["iwalltemp"], 1)
                self.assertFalse(sections["PHYSICS"]["ltempeq"])

    def test_v9_presets(self):
        a, b = get_preset("v9"), get_preset("v9-noscalars")
        self.assertEqual(a.scalar_names, ("thl", "s1"))
        self.assertEqual(a.nested_scalar_names, ("thl", "s1"))
        self.assertEqual(b.nested_scalar_names, ())
        self.assertEqual(a.fieldvars, "u0,v0,w0,th,s1")
        self.assertEqual(replace(a, nest_scalars=True).parent_expnr, b.parent_expnr)
        s = make_child_case.child_sections(a, 100.0)
        self.assertEqual(s["WALLS"]["iwalltemp"], 2)
        self.assertEqual(s["SCALARS"]["nsv"], 1)
        self.assertEqual((s["BC"]["BCxT"], s["BC"]["BCxs"]), (2, 2))

    def test_write_prof_float_thl_unchanged(self):
        tmp = Path(tempfile.mkdtemp(prefix="udales-prof-"))
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        caselib.write_prof(tmp / "a", np.array([1.0, 3.0]), u=2.0, v=0.0, e12=0.1)
        lines = (tmp / "a").read_text().splitlines()
        self.assertEqual(lines[2], f"{1.0:20.12f} {288.0:16.9f} {0.0:16.9f} "
                                   f"{2.0:16.9f} {0.0:16.9f} {0.1:16.9f}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
