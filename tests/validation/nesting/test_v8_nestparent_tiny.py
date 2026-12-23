#!/usr/bin/env python3
"""The running parent's top band (``&NESTPARENT nestparent_ztop``, nesting v2
WP6) drives a nested-top child exactly as the full field dumps do.

Runs the V8 parent once with **both** ``lfielddump`` and ``lnestparent`` at the
same cadence -- the band now including the top block for V8's child lid at
32 m, half the parent's height -- builds the nested-top child's ``nesting.inp``
from each source and requires the two files to be bit-identical, the top slabs
(``u_top``, ``v_top``, ``w_top``) and the five-face flux bookkeeping included.
That is the same standard ``test_nestparent_tiny`` holds the lateral band to.
It also checks what a child built from a band WITHOUT a matching top block
does: it must refuse, not fall back to a rigid lid.

Run directly, or through ``tests/run_tests.py nesting-validation``:

    module purge && module load tools/prod && module load Python/3.9.6-GCCcore-11.2.0
    /rds/general/user/mvr/home/udales/.venv/bin/python tests/validation/nesting/test_v8_nestparent_tiny.py

Environment: ``UDALES_BUILD`` (solver binary), ``VIEW3D_EXE``,
``UDALES_V8NP_RUNDIR`` (where to work; kept if set), ``UDALES_V8NP_KEEP=1``.
Cost: the V8 parent (~18 min on the login node, 2x2 ranks); no child is run.
"""

from __future__ import annotations

import json
import os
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
import run_v1
from caselib import NestParent, run_solver
from config import get_preset
from make_child_case import DrivingParent

FACES = ("west", "east", "south", "north")


class TestV8NestParentTopBand(unittest.TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        binary = caselib.solver_binary()
        if not binary.exists():
            raise unittest.SkipTest(f"solver binary not found at {binary}")
        cls.preset = replace(get_preset("v8"), name="v8-nestparent", parent_output="both")
        cls.preset.validate()
        override = os.environ.get("UDALES_V8NP_RUNDIR")
        if override:
            cls.rundir = Path(override)
            cls.rundir.mkdir(parents=True, exist_ok=True)
            cls._temp = None
        else:
            cls._temp = tempfile.mkdtemp(prefix="udales-v8-nestparent-")
            cls.rundir = Path(cls._temp)

        p, nr = cls.preset, cls.preset.parent_expnr
        cls.parent_dir = cls.rundir / nr
        if not (cls.parent_dir / "production.done").exists():
            make_parent_case.build(cls.rundir, p)
            run_solver(cls.parent_dir, f"namoptions_spinup.{nr}", p.nprocx * p.nprocy,
                       cls.parent_dir / "spinup.log")
            run_v1._set_startfile(cls.parent_dir / f"namoptions.{nr}",
                                  run_v1._restart_file(cls.parent_dir, nr))
            run_solver(cls.parent_dir, f"namoptions.{nr}", p.nprocx * p.nprocy,
                       cls.parent_dir / "production.log")
            (cls.parent_dir / "production.done").write_text("", encoding="utf-8")
        cls.production_log = (cls.parent_dir / "production.log").read_text(errors="replace")

        cls.child_dirs, cls.manifests = {}, {}
        for source in ("fielddump", "nestparent"):
            outdir = cls.rundir / f"from_{source}"
            if outdir.exists():
                shutil.rmtree(outdir)
            driving = DrivingParent.matched(cls.parent_dir, p, source=source)
            try:
                casedir = make_child_case.build(cls.parent_dir, outdir, p, driving=driving)
            finally:
                driving.dump.close()
            cls.child_dirs[source] = casedir
            cls.manifests[source] = json.loads((casedir / "manifest.json").read_text())

    @classmethod
    def tearDownClass(cls) -> None:
        if cls._temp and not os.environ.get("UDALES_V8NP_KEEP"):
            shutil.rmtree(cls._temp, ignore_errors=True)
        elif cls._temp:
            print(f"run directory kept at {cls._temp}")

    def test_the_parent_wrote_a_top_band(self):
        self.assertIn("top band: child lid at z = ", self.production_log)
        with NestParent(self.parent_dir, self.preset.parent_expnr, self.preset.dx) as np_:
            self.assertEqual(np_.schema, 2)
            self.assertTrue(np_.has_top)
            # the band's ghost cell is the child's own ghost cell
            self.assertEqual(np_.top_k2, self.preset.child_ktot)
            u, v, w = np_.read_level(0)
            k1, k2 = np_.top_k1, np_.top_k2
            # the top block covers the whole box at its levels
            for name, a, kk in (("u", u, slice(k1, k2 + 1)), ("v", v, slice(k1, k2 + 1)),
                                ("w", w, slice(k1, k2 + 2))):
                self.assertTrue(np.isfinite(a[:, :, kk]).all(), f"{name} top block has gaps")

    def test_the_two_sources_give_bit_identical_nesting_files(self):
        from netCDF4 import Dataset

        nr = self.preset.child_expnr
        a = self.child_dirs["fielddump"] / f"nesting.inp.{nr}.nc"
        b = self.child_dirs["nestparent"] / f"nesting.inp.{nr}.nc"
        names = ["time", "net_volume_flux", "flux_residual", "u_init", "v_init", "w_init",
                 "zt_top", "zm_top", "u_top", "v_top", "w_top"]
        names += [f"{c}_{f}" for f in FACES for c in "uvw"]
        with Dataset(a, "r") as da, Dataset(b, "r") as db:
            self.assertEqual(int(da.has_top), 1)
            self.assertEqual(len(da.dimensions["time"]), len(db.dimensions["time"]))
            self.assertGreaterEqual(len(da.dimensions["time"]), 4)
            for name in names:
                x = np.asarray(da.variables[name][:])
                y = np.asarray(db.variables[name][:])
                self.assertEqual(x.shape, y.shape, name)
                self.assertTrue(np.array_equal(x, y),
                                f"{name} differs between the fielddump and nestparent builds "
                                f"(max |diff| = {np.max(np.abs(x - y)):.3e})")
            for key in ("itot", "jtot", "ktot", "nzone", "has_top", "nzone_top",
                        "fluid_top_area", "fluid_lateral_area", "has_initial_condition"):
                self.assertEqual(da.getncattr(key), db.getncattr(key), key)
        print(f"\n[V8 nestparent] {len(names)} variables bit-identical between the two sources",
              flush=True)

    def test_a_band_for_another_lid_is_refused(self):
        """A child whose lid is not the band's must not be built from it."""
        q = replace(self.preset, child_nz=self.preset.child_ktot - 2)
        driving = DrivingParent.matched(self.parent_dir, q, source="nestparent")
        try:
            with self.assertRaisesRegex(ValueError, "top band is for a child lid"):
                make_child_case.build(self.parent_dir, self.rundir / "wrong_lid", q,
                                      driving=driving)
        finally:
            driving.dump.close()


if __name__ == "__main__":
    unittest.main(verbosity=2)
