#!/usr/bin/env python3
"""V8 tiny: a child whose lid sits **inside** the parent, driven by the nested top.

Nesting v2, design case C.  Every V0-V6 child shares its parent's height, so
its lid is the parent's rigid lid and nothing crosses it.  A child cut lower
than its parent has real parent air above it: the parent's ``w`` through the
child-lid height is not zero, and its shear stress there is what carries the
momentum the forcing above has been putting in.  The nested top (``nest_top``)
imposes the parent's ``w`` on the lid and its ``u, v`` on the ghost centre
above it, and relaxes a band under the lid towards the parent.

The pipeline is V1 tiny's, at the ``v8`` preset (``config.V8``): TINY's
periodic neutral parent (96 x 96 x 32 at 2 m), a 64 x 64 child at the **same**
resolution (r = 1, slabs cut, so the solver alone is on trial) but only 16
cells tall -- lid at 32 m inside the 64 m parent -- with a 4 m guard + 8 m ramp
under the lid.  Two children are cut from one parent run:

* ``956`` -- nested top (case C);
* ``957`` -- the same child under a **rigid** lid (case A, ``config.V8_RIGID``):
  ``w = 0`` at 32 m, the parent's flux through that height absorbed by the
  writer's lateral divergence correction.

Asserted: both runs complete with ``nest_lfluxassert = .true.``, ``Phi`` and
``divmax`` at round-off; the nested child's lid ``w`` is the imposed target
(the file's ``w_top`` at the lid, interpolated to the restart time) to
round-off, and the parent's own ``w`` there to the single-precision dump plus
the writer's correction; the nested child's mean ``u`` in the top band tracks
the parent's within the parent's own sampling variability; and the rigid-lid
child departs from the parent near the lid by clearly more.  The numbers are
printed with a ``[V8]`` prefix.

Run directly, or through ``tests/run_tests.py nesting-validation``:

    module purge && module load tools/prod Python/3.9.6-GCCcore-11.2.0
    /rds/general/user/mvr/home/udales/.venv/bin/python tests/validation/nesting/test_v8_tiny.py

Environment: ``UDALES_BUILD`` (solver binary), ``UDALES_RUNTIME_MODULES``,
``MPIEXEC``, ``VIEW3D_EXE``, ``UDALES_V8_RUNDIR`` (where to work; kept if set),
``UDALES_V8_KEEP=1`` (keep a temporary run directory too).
"""

from __future__ import annotations

import json
import os
import re
import shutil
import struct
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Dict, List, Tuple

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import numpy as np

import caselib
import make_child_case
import make_parent_case
import run_v1
from caselib import FieldDump, run_solver, set_namoption
from config import get_preset

#: Restart interval of the children [s]: the lid check runs on every restart,
#: the only double-precision view of the solver's fields.
RESTART_INTERVAL = 30.0
#: The flux and divergence bounds of test_v1_tiny.
PHI_TOL, DIV_TOL = 1.0e-9, 1.0e-10
#: Lid w against the imposed target: a few ulps of an O(0.1) m/s field.
LID_ROUNDOFF = 1.0e-12

_PHI = re.compile(r"Phi \(norm\) =\s*(\S+)")
_PHILID = re.compile(r"Phi lid\s*=\s*(\S+)")
_DIV = re.compile(r"divmax, divtot\s*=\s*(\S+)")
# modsave.f90 record order, as tests/integration/nesting/test_nesting_cases.py
_REC = {"u0": 2, "v0": 3, "w0": 4}
_REC_TIME = 12


def _fortran_records(path: Path) -> List[bytes]:
    data = path.read_bytes()
    out, off = [], 0
    while off < len(data):
        (n,) = struct.unpack("<i", data[off:off + 4])
        out.append(data[off + 4:off + 4 + n])
        off += 8 + n
    return out


def read_restarts(casedir: Path, expnr: str, itot: int, jtot: int, ktot: int,
                  npx: int, npy: int) -> List[Dict[str, np.ndarray]]:
    """Every restart the child wrote, stitched; arrays ``(ktot + 1, jtot, itot)``.

    Index ``k = ktot`` is the solver's ``ke + 1``: the lid for ``w``, the ghost
    centre for ``u``/``v``.
    """
    pat = re.compile(rf"^initd(\d{{8}})_000_000\.{re.escape(expnr)}$")
    steps = sorted(m.group(1) for p in casedir.iterdir() if (m := pat.match(p.name)))
    imax, jmax = itot // npx, jtot // npy
    out = []
    for step in steps:
        rec = {name: np.full((ktot + 1, jtot, itot), np.nan) for name in _REC}
        times = []
        for px in range(npx):
            for py in range(npy):
                r = _fortran_records(casedir / f"initd{step}_{px:03d}_{py:03d}.{expnr}")
                times.append(float(np.frombuffer(r[_REC_TIME], dtype="<f8")[0]))
                for name, idx in _REC.items():
                    blk = np.frombuffer(r[idx], dtype="<f8").reshape(
                        (ktot + 1, jmax + 2, imax + 2))
                    rec[name][:, py * jmax:(py + 1) * jmax,
                              px * imax:(px + 1) * imax] = blk[:, 1:-1, 1:-1]
        rec["time"] = times[0]
        out.append(rec)
    return out


def _interp_level(times: np.ndarray, data, t: float) -> np.ndarray:
    """Linear interpolation in time of a stored slab (``nest_timeinterp = 1``)."""
    n = int(np.searchsorted(times, t, side="right")) - 1
    n = max(0, min(n, times.size - 2))
    a = (t - times[n]) / (times[n + 1] - times[n])
    return (1.0 - a) * np.asarray(data[n], dtype=np.float64) \
        + a * np.asarray(data[n + 1], dtype=np.float64)


class TestV8TinyNestedTop(unittest.TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        cls.nested = get_preset("v8")
        cls.rigid = get_preset("v8-rigid")
        override = os.environ.get("UDALES_V8_RUNDIR")
        if override:
            cls.rundir = Path(override)
            cls.rundir.mkdir(parents=True, exist_ok=True)
            cls._temp = None
        else:
            cls._temp = tempfile.mkdtemp(prefix="udales-v8-tiny-")
            cls.rundir = Path(cls._temp)
        binary = caselib.solver_binary()
        if not binary.exists():
            raise unittest.SkipTest(f"solver binary not found at {binary}")

        p = cls.nested
        cls.parent_dir = cls.rundir / p.parent_expnr
        # the parent, exactly as test_v1_tiny runs TINY's
        if not (cls.parent_dir / "production.done").exists():
            make_parent_case.build(cls.rundir, p)
            run_solver(cls.parent_dir, f"namoptions_spinup.{p.parent_expnr}",
                       p.nprocx * p.nprocy, cls.parent_dir / "spinup.log")
            run_v1._set_startfile(cls.parent_dir / f"namoptions.{p.parent_expnr}",
                                  run_v1._restart_file(cls.parent_dir, p.parent_expnr))
            run_solver(cls.parent_dir, f"namoptions.{p.parent_expnr}",
                       p.nprocx * p.nprocy, cls.parent_dir / "production.log")
            (cls.parent_dir / "production.done").write_text("", encoding="utf-8")

        cls.child_dir, cls.manifest, cls.log = {}, {}, {}
        for label, q in (("nested", cls.nested), ("rigid", cls.rigid)):
            d = cls.rundir / q.child_expnr
            if d.exists():
                shutil.rmtree(d)
            make_child_case.build(cls.parent_dir, cls.rundir, q)
            set_namoption(d / f"namoptions.{q.child_expnr}", "trestart", RESTART_INTERVAL)
            run_solver(d, f"namoptions.{q.child_expnr}",
                       q.child_nprocx * q.child_nprocy, d / "child.log")
            cls.child_dir[label] = d
            cls.manifest[label] = json.loads((d / "manifest.json").read_text(encoding="utf-8"))
            cls.log[label] = (d / "child.log").read_text(encoding="utf-8", errors="replace")
        cls.profiles = cls._profiles()

    @classmethod
    def tearDownClass(cls) -> None:
        if cls._temp and not os.environ.get("UDALES_V8_KEEP"):
            shutil.rmtree(cls._temp, ignore_errors=True)
        elif cls._temp:
            print(f"run directory kept at {cls._temp}")

    # -- the mean-u comparison, computed once ---------------------------------- #

    @classmethod
    def _profiles(cls) -> Dict[str, np.ndarray]:
        """Plane-mean ``u(z)`` and rms ``w(z)`` over the child's interior columns.

        One series per run, over that run's own dumps in ``[child_spinup,
        runtime]`` on the child's clock (the parent's minus ``t_offset``).  The
        three runs dump every 3 s but under adaptive stepping not on the same
        instants (they differ by up to ~0.5 s), so the comparison is between
        window means, as in ``analyse.run``.  ``u`` is taken at its own stagger
        (``xh``, ``zf``) -- identical grids, so no averaging is needed.
        """
        p = cls.nested
        nzc, nk = p.zone_cells, p.child_ktot
        ii = slice(nzc, p.child_itot - nzc)
        jj = slice(nzc, p.child_jtot - nzc)
        t_off = cls.manifest["nested"]["t_offset"]
        t0, t1 = p.child_spinup, cls.manifest["nested"]["runtime"]
        sources = {
            "parent": (FieldDump(cls.parent_dir, p.parent_expnr, p.dx), t_off,
                       (slice(p.child_i0, p.child_i0 + p.child_itot),
                        slice(p.child_j0, p.child_j0 + p.child_jtot))),
            "nested": (FieldDump(cls.child_dir["nested"], cls.nested.child_expnr, p.dx),
                       0.0, (slice(None), slice(None))),
            "rigid": (FieldDump(cls.child_dir["rigid"], cls.rigid.child_expnr, p.dx),
                      0.0, (slice(None), slice(None))),
        }
        out: Dict[str, np.ndarray] = {}
        try:
            for label, (dump, off, (si, sj)) in sources.items():
                us, ws, ts = [], [], []
                for n, t in enumerate(dump.times):
                    tc = float(t) - off
                    if not (t0 - 1e-6 <= tc <= t1 + 1e-6):
                        continue
                    u, _, w = dump.read_level(n)
                    u, w = u[si, sj, :nk][ii, jj], w[si, sj, :nk][ii, jj]
                    us.append(u.mean(axis=(0, 1)))
                    ws.append(np.sqrt((w ** 2).mean(axis=(0, 1))))
                    ts.append(tc)
                out[f"u_{label}"] = np.array(us)
                out[f"wrms_{label}"] = np.array(ws)
                out[f"times_{label}"] = np.array(ts)
        finally:
            for dump, _, _ in sources.values():
                dump.close()
        out["zf"] = (np.arange(nk) + 0.5) * p.dz
        return out

    def _band(self) -> np.ndarray:
        """Child levels of the top zone: guard + ramp under the lid."""
        p = self.nested
        return np.arange(p.child_ktot - p.top_zone_cells, p.child_ktot)

    # -- the runs ------------------------------------------------------------- #

    def test_namelists_and_files(self):
        from netCDF4 import Dataset

        nl = (self.child_dir["nested"] / "namoptions.956").read_text(encoding="utf-8")
        for key in ("nest_top", "nest_topguardwidth", "nest_topzonewidth"):
            self.assertIn(key, nl)
        self.assertRegex(nl, r"(?m)^\s*nest_top\s*=\s*\.true\.")
        self.assertRegex(nl, r"(?m)^\s*BCtopm\s*=\s*1\b")
        self.assertRegex(nl, r"(?m)^\s*igrw_damp\s*=\s*0\b")
        self.assertRegex(nl, r"(?m)^\s*ktot\s*=\s*16\b")
        self.assertNotIn("nest_top", (self.child_dir["rigid"] / "namoptions.957")
                         .read_text(encoding="utf-8"))
        with Dataset(self.child_dir["nested"] / "nesting.inp.956.nc") as ds:
            self.assertEqual(int(ds.getncattr("has_top")), 1)
            self.assertEqual(len(ds.dimensions["nzt"]), self.nested.nzone_top + 1)
        self.assertIn("nested", self.manifest["nested"]["vertical"]["lid"])
        self.assertIn("rigid", self.manifest["rigid"]["vertical"]["lid"])

    def test_flux_and_divergence_at_roundoff(self):
        for label, log in self.log.items():
            phi = [abs(float(x)) for x in _PHI.findall(log)]
            div = [float(x) for x in _DIV.findall(log)]
            self.assertTrue(phi and div, f"{label}: no nesting/divergence diagnostics")
            lid = [abs(float(x)) for x in _PHILID.findall(log)]
            print(f"\n[V8 {label}] max|Phi| = {max(phi):.3e}  max divmax = {max(div):.3e}"
                  + (f"  max|Phi lid| = {max(lid):.3e}" if lid else ""), flush=True)
            self.assertLess(max(phi), PHI_TOL, f"{label}: boundary flux not at round-off")
            self.assertLess(max(div), DIV_TOL, f"{label}: divergence not at round-off")
        # the assertion was on: the namelist says so
        for label, q in (("nested", self.nested), ("rigid", self.rigid)):
            nl = (self.child_dir[label] / f"namoptions.{q.child_expnr}").read_text(
                encoding="utf-8")
            self.assertRegex(nl, r"(?m)^\s*nest_lfluxassert\s*=\s*\.true\.")

    def test_writer_correction(self):
        """Both files are balanced; the rigid lid needed the larger correction."""
        b = {k: m["flux_residual_before_correction"]["max_abs_normalised"]
             for k, m in self.manifest.items()}
        a = {k: m["flux_residual_after_correction"]["max_abs_normalised"]
             for k, m in self.manifest.items()}
        print(f"\n[V8] writer correction |Phi|/A before -> after: nested "
              f"{b['nested']:.3e} -> {a['nested']:.3e}, rigid {b['rigid']:.3e} -> "
              f"{a['rigid']:.3e} m/s", flush=True)
        for k in a:
            self.assertLess(a[k], 1.0e-12, k)
        # the parent's flux through z = 32 m is real, and only the rigid lid has
        # to push it out through the lateral faces
        self.assertGreater(b["rigid"], 10.0 * b["nested"])

    def test_lid_w_is_the_imposed_parent(self):
        from netCDF4 import Dataset

        p = self.nested
        d = self.child_dir["nested"]
        rs = read_restarts(d, p.child_expnr, p.child_itot, p.child_jtot, p.child_ktot,
                           p.child_nprocx, p.child_nprocy)
        self.assertGreaterEqual(len(rs), 2, "the child wrote fewer than two restarts")
        with Dataset(d / f"nesting.inp.{p.child_expnr}.nc") as ds:
            times = np.asarray(ds.variables["time"][:], dtype=np.float64)
            w_top = ds.variables["w_top"]   # (time, yf, xf, nzt)
            u_top = ds.variables["u_top"]   # (time, yf, xh, nzt)
            parent = FieldDump(self.parent_dir, p.parent_expnr, p.dx)
            ptimes = parent.times - self.manifest["nested"]["t_offset"]
            try:
                worst_t = worst_p = worst_g = 0.0
                wscale = 0.0
                for r in rs:
                    t = r["time"]
                    tgt = _interp_level(times, w_top[:, :, :, -1], t)      # (yf, xf)
                    lid = r["w0"][p.child_ktot]                             # (j, i)
                    worst_t = max(worst_t, float(np.max(np.abs(lid - tgt))))
                    wscale = max(wscale, float(np.max(np.abs(tgt))))
                    gu = _interp_level(times, u_top[:, :, :, -1], t)       # (yf, xh)
                    worst_g = max(worst_g, float(np.max(np.abs(
                        r["u0"][p.child_ktot] - gu[:, :p.child_itot]))))
                    # the parent's own w at z = 32 m, linearly in time between dumps
                    n = int(np.searchsorted(ptimes, t, side="right")) - 1
                    a = (t - ptimes[n]) / (ptimes[n + 1] - ptimes[n])
                    pw = [parent.read_level(n + s)[2][
                        p.child_i0:p.child_i0 + p.child_itot,
                        p.child_j0:p.child_j0 + p.child_jtot, p.child_ktot] for s in (0, 1)]
                    pw = ((1 - a) * pw[0] + a * pw[1]).T
                    worst_p = max(worst_p, float(np.max(np.abs(lid - pw))))
            finally:
                parent.close()
        print(f"\n[V8 nested] {len(rs)} restarts: max|w_lid - w_top| = {worst_t:.3e}, "
              f"max|u_ghost - u_top| = {worst_g:.3e}, max|w_lid - w_parent| = {worst_p:.3e}"
              f" (max|w_top| = {wscale:.3e} m/s)", flush=True)
        self.assertGreater(wscale, 1.0e-2, "the parent carries no flow through the lid")
        self.assertLess(worst_t, LID_ROUNDOFF, "lid w is not the imposed target")
        self.assertLess(worst_g, LID_ROUNDOFF, "ghost u is not the imposed target")
        # parent dumps are float32 (~1e-7 relative) and the writer's five-face
        # correction moves every face by the (tiny) delta it reports
        self.assertLess(worst_p, 1.0e-5, "lid w is not the parent's")

    def _misfit(self, label: str, levels: np.ndarray) -> float:
        """RMS over ``levels`` of the time-mean plane-mean ``u`` difference [m/s]."""
        pr = self.profiles
        d = pr[f"u_{label}"].mean(axis=0) - pr["u_parent"].mean(axis=0)
        return float(np.sqrt(np.mean(d[levels] ** 2)))

    def test_top_band_tracks_the_parent(self):
        """Nested top: <u> in the band within the parent's own sampling spread.

        The tolerance is the parent's own variability over the same window and
        columns: the RMS over the band of the difference between the means of
        its two half-windows, i.e. how far the parent's own <u>(z) moves when
        the sample changes.  A paired child (same initial field, same boundary)
        should not depart from the parent by more than that.
        """
        pr = self.profiles
        band = self._band()
        n = pr["u_parent"].shape[0]
        self.assertGreaterEqual(n, 8, "too few matched dumps")
        h = n // 2
        halves = pr["u_parent"][:h].mean(axis=0) - pr["u_parent"][h:].mean(axis=0)
        noise = float(np.sqrt(np.mean(halves[band] ** 2)))
        nested, rigid = self._misfit("nested", band), self._misfit("rigid", band)
        ubar = float(pr["u_parent"].mean(axis=0)[band].mean())
        print(f"\n[V8] top band z = {pr['zf'][band[0]]:g}-{pr['zf'][band[-1]]:g} m, "
              f"{n} dumps, <u>_parent = {ubar:.3f} m/s: rms <u> misfit nested = "
              f"{nested:.3e}, rigid = {rigid:.3e}; parent half-window spread = {noise:.3e}",
              flush=True)
        self.assertLess(nested, noise, "the nested top does not track the parent's <u>")

    def test_rigid_lid_departs_more(self):
        """Case A against case C, near the lid: the physical point of the nested top."""
        p = self.nested
        pr = self.profiles
        near = np.arange(p.child_ktot - 3, p.child_ktot)   # the top three cells
        nested, rigid = self._misfit("nested", near), self._misfit("rigid", near)
        dwn = pr["wrms_nested"].mean(0) - pr["wrms_parent"].mean(0)
        dwr = pr["wrms_rigid"].mean(0) - pr["wrms_parent"].mean(0)
        wn3, wr3 = (float(np.sqrt(np.mean(d[near] ** 2))) for d in (dwn, dwr))
        # w is dumped on zh(1..ktot): the last level is the face one cell under
        # the lid, where the rigid lid's w = 0 is felt most directly
        wn, wr = abs(float(dwn[-1])), abs(float(dwr[-1]))
        print(f"\n[V8] top 3 cells: rms <u> misfit nested = {nested:.3e}, rigid = "
              f"{rigid:.3e} (ratio {rigid / max(nested, 1e-30):.1f}); w_rms misfit "
              f"nested = {wn3:.3e}, rigid = {wr3:.3e}; at z = {(p.child_ktot - 1) * p.dz:g} m "
              f"nested = {wn:.3e}, rigid = {wr:.3e} (parent w_rms "
              f"{float(pr['wrms_parent'].mean(0)[-1]):.3e})", flush=True)
        self.assertGreater(rigid, 3.0 * nested,
                           "the rigid lid does not depart from the parent clearly more "
                           "than the nested top")
        self.assertGreater(wr, 3.0 * wn, "the rigid lid's w = 0 is not felt under it")


if __name__ == "__main__":
    unittest.main(verbosity=2)
