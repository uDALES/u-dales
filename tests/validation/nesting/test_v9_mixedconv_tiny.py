#!/usr/bin/env python3
"""V9 tiny: a nested **mixed-convection** case -- scalar nesting (nesting v2 WP7).

The pipeline is V8's (``config.V8``: TINY's 96 x 96 x 32 parent at 2 m, a
64 x 64 x 16 child at r = 1 with a nested top at 32 m), now with buoyancy:

* the parent (``932``) carries ``thl`` (``ltempeq``, ``lbuoyancy``) and one
  passive tracer ``s1`` (started as ``z / zsize``, no source); its **ground and
  roof facets** are held 10 K above the air, the walls at the air temperature
  (``config.FacetHeating``, ``caselib.heated_facets``: wall function against
  prescribed facet temperatures, ``iwalltemp = 2``, ``lEB = .false.``).  It
  writes the full field dumps (the reference) and the ``&NESTPARENT`` band with
  the top block and the scalars (nestparent schema 3);
* ``933`` (``v9``) -- the child driven from the band, with **every scalar
  nested** (schema 4, ``scalars = "thl s1"``): the same zone, weights and
  ``nest_tau`` as the velocity, lateral ghosts = the parent's first interior
  cell, top ghost = the parent above the lid, ``<s>_init`` from the parent;
* ``934`` (``v9-noscalars``) -- the **control**: the same child from a file with
  ``scalars = ""``.  The velocity is nested exactly as in 933; ``thl``/``s1``
  run as before WP7 (profile inlet from the parent's initial plane mean,
  convective outlet, the child's own zero-flux lid).

Both children heat their own facets (the same rule, applied to the child's
geometry): facet fluxes are never nested.

Asserted (thresholds fixed before the first run, 2026-12-23):

* the case is in the mixed-convection regime: bulk Richardson number
  ``Ri_b = g H (T_hot - thl_ref) / (thl_ref U_ref^2)`` (H the building height,
  ``U_ref``/``thl_ref`` the parent's plane- and window-mean values over the
  analysis interior in the child's top cell, z = 31 m, just under the lid at
  2H) between 0.1 and 10 -- the conventional band between
  forced (Ri << 1) and natural (Ri >> 1) convection;
* both children run with ``nest_lfluxassert``, ``Phi`` and ``divmax`` at
  round-off; the solver reports two nested scalars in 933 and the not-nested
  WARNING in 934;
* in 933 the scalar ghosts are the imposed parent values (restart files): the
  top ghost ``thl0(ke+1)`` = ``thl_top`` at the ghost level and the west ghost
  ``thl0(ib-1)`` = ``thl_west`` at m = 1, time-interpolated, to round-off;
* the scalar slabs and init blocks built from the band are bit-identical to the
  ones built from the full field dumps (the scalar plumbing end to end);
* against the parent over the analysis interior, the window-mean ``thl``
  profile of 933 misfits by **less than half** that of 934 near the lid (top 3
  cells) and in the near-face columns (the first 8 m inside the zone), and the
  resolved ``w'thl'`` near the lid misfits less than 934's; the nested child's
  top-band ``<u>`` stays inside the parent's own half-window spread (V8's
  criterion).

Every number is printed with a ``[V9]`` prefix.  Run directly, or through
``tests/run_tests.py nesting-validation``:

    module purge && module load tools/prod Python/3.9.6-GCCcore-11.2.0
    /rds/general/user/mvr/home/udales/.venv/bin/python tests/validation/nesting/test_v9_mixedconv_tiny.py

Environment: ``UDALES_BUILD``, ``UDALES_RUNTIME_MODULES``, ``MPIEXEC``,
``VIEW3D_EXE``, ``UDALES_V9_RUNDIR`` (where to work; kept if set),
``UDALES_V9_KEEP=1``.  Cost: about 45 min on a CX3 login node with the debug
build (the parent's 240 s is most of it).
"""

from __future__ import annotations

import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Dict, Tuple

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import numpy as np

import caselib
import make_child_case
import make_parent_case
import run_v1
from caselib import FieldDump, load_solid_mask, run_solver, set_namoption
from config import get_preset
from make_child_case import DrivingParent
from test_v8_tiny import _fortran_records, _interp_level

RESTART_INTERVAL = 30.0
PHI_TOL, DIV_TOL = 1.0e-9, 1.0e-10
GHOST_ROUNDOFF = 1.0e-9      # K: a few ulps of 300 K
GRAVITY = 9.81
#: near-face band: the first NEAR_FACE_M metres of the analysis interior
NEAR_FACE_M = 8.0
_PHI = re.compile(r"Phi \(norm\) =\s*(\S+)")
_DIV = re.compile(r"divmax, divtot\s*=\s*(\S+)")
_REC_THL, _REC_TIME = 6, 12


def _thl_restarts(casedir: Path, expnr: str, itot: int, jtot: int, ktot: int,
                  npx: int, npy: int):
    """``(time, thl0)`` of every restart, ``thl0`` with its one-cell halo:
    ``(ktot + 1, jtot + 2, itot + 2)``, index 0 in i/j the west/south ghost."""
    pat = re.compile(rf"^initd(\d{{8}})_000_000\.{re.escape(expnr)}$")
    steps = sorted(m.group(1) for p in casedir.iterdir() if (m := pat.match(p.name)))
    imax, jmax = itot // npx, jtot // npy
    out = []
    for step in steps:
        thl = np.full((ktot + 1, jtot + 2, itot + 2), np.nan)
        t = None
        for px in range(npx):
            for py in range(npy):
                r = _fortran_records(casedir / f"initd{step}_{px:03d}_{py:03d}.{expnr}")
                t = float(np.frombuffer(r[_REC_TIME], dtype="<f8")[0])
                blk = np.frombuffer(r[_REC_THL], dtype="<f8").reshape(
                    (ktot + 1, jmax + 2, imax + 2))
                thl[:, py * jmax:py * jmax + jmax + 2, px * imax:px * imax + imax + 2] = blk
        out.append((t, thl))
    return out


class TestV9MixedConvection(unittest.TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        cls.nested = get_preset("v9")
        cls.control = get_preset("v9-noscalars")
        override = os.environ.get("UDALES_V9_RUNDIR")
        if override:
            cls.rundir = Path(override)
            cls.rundir.mkdir(parents=True, exist_ok=True)
            cls._temp = None
        else:
            cls._temp = tempfile.mkdtemp(prefix="udales-v9-tiny-")
            cls.rundir = Path(cls._temp)
        binary = caselib.solver_binary()
        if not binary.exists():
            raise unittest.SkipTest(f"solver binary not found at {binary}")

        p, nr = cls.nested, cls.nested.parent_expnr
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

        # the scalar-nested child from the full dumps too: built, not run
        cls.fd_dir = cls.rundir / "from_fielddump"
        if cls.fd_dir.exists():
            shutil.rmtree(cls.fd_dir)
        driving = DrivingParent.matched(cls.parent_dir, p, source="fielddump")
        try:
            make_child_case.build(cls.parent_dir, cls.fd_dir, p, driving=driving)
        finally:
            driving.dump.close()

        cls.child_dir, cls.manifest, cls.log = {}, {}, {}
        for label, q in (("nested", cls.nested), ("control", cls.control)):
            d = cls.rundir / q.child_expnr
            done = d / "child.done"
            if not done.exists():
                if d.exists():
                    shutil.rmtree(d)
                driving = DrivingParent.matched(cls.parent_dir, q, source="nestparent")
                try:
                    make_child_case.build(cls.parent_dir, cls.rundir, q, driving=driving)
                finally:
                    driving.dump.close()
                set_namoption(d / f"namoptions.{q.child_expnr}", "trestart", RESTART_INTERVAL)
                run_solver(d, f"namoptions.{q.child_expnr}",
                           q.child_nprocx * q.child_nprocy, d / "child.log")
                done.write_text("", encoding="utf-8")
            cls.child_dir[label] = d
            cls.manifest[label] = json.loads((d / "manifest.json").read_text(encoding="utf-8"))
            cls.log[label] = (d / "child.log").read_text(encoding="utf-8", errors="replace")
        cls.stats = cls._statistics()

    @classmethod
    def tearDownClass(cls) -> None:
        if cls._temp and not os.environ.get("UDALES_V9_KEEP"):
            shutil.rmtree(cls._temp, ignore_errors=True)
        elif cls._temp:
            print(f"run directory kept at {cls._temp}")

    # -- the statistics, computed once ---------------------------------------- #

    @classmethod
    def _regions(cls) -> Dict[str, np.ndarray]:
        """Column masks on the child grid: the analysis interior (outside the
        guard + ramp) and its near-face band (the first NEAR_FACE_M metres)."""
        p = cls.nested
        nzc = p.zone_cells
        i = np.arange(p.child_itot)
        j = np.arange(p.child_jtot)
        di = np.minimum(i, p.child_itot - 1 - i)[:, None]
        dj = np.minimum(j, p.child_jtot - 1 - j)[None, :]
        d = np.minimum(di, dj)                     # cells to the nearest lateral face
        interior = d >= nzc
        near = interior & (d < nzc + int(round(NEAR_FACE_M / p.dx)))
        return {"interior": interior, "near_face": near}

    @classmethod
    def _statistics(cls) -> Dict[str, Dict[str, np.ndarray]]:
        """Window-mean profiles per run and region.

        Per dump, over the fluid cells of a region: plane means of ``thl``,
        ``s1``, ``u`` (at its own stagger), rms ``w`` and the resolved heat flux
        ``w'thl'`` at the faces ``zh(1..nk-1)`` (``thl`` averaged to the face,
        deviations from that dump's plane mean), then the mean over the dumps in
        ``[child_spinup, runtime]`` on the child clock.  The parent is the same
        window of its own dumps, cut to the child's columns and levels.  Parent
        and children dump every 3 s but not on the same instants under adaptive
        stepping, so window means are compared (as in V8 and ``analyse.run``).
        """
        p = cls.nested
        nk = p.child_ktot
        t_off = cls.manifest["nested"]["t_offset"]
        t0, t1 = p.child_spinup, cls.manifest["nested"]["runtime"]
        fluid = load_solid_mask(cls.child_dir["nested"], (p.child_itot, p.child_jtot, nk))
        regions = cls._regions()
        win = (slice(p.child_i0, p.child_i0 + p.child_itot),
               slice(p.child_j0, p.child_j0 + p.child_jtot))
        sources = {
            "parent": (FieldDump(cls.parent_dir, p.parent_expnr, p.dx), t_off, win),
            "nested": (FieldDump(cls.child_dir["nested"], p.child_expnr, p.dx), 0.0,
                       (slice(None), slice(None))),
            "control": (FieldDump(cls.child_dir["control"], cls.control.child_expnr, p.dx),
                        0.0, (slice(None), slice(None))),
        }
        out: Dict[str, Dict[str, np.ndarray]] = {}
        try:
            for label, (dump, off, (si, sj)) in sources.items():
                acc: Dict[str, list] = {}
                for n, t in enumerate(dump.times):
                    tc = float(t) - off
                    if not (t0 - 1e-6 <= tc <= t1 + 1e-6):
                        continue
                    u, _, w = dump.read_level(n)
                    sc = dump.read_scalars(n, ("thl", "s1"))
                    u, w = u[si, sj, :nk], w[si, sj, :nk]
                    thl, s1 = sc["thl"][si, sj, :nk], sc["s1"][si, sj, :nk]
                    for rname, cols in regions.items():
                        m = fluid & cols[:, :, None]
                        cnt = m.sum(axis=(0, 1)).astype(float)
                        mean = lambda a: np.where(m, a, 0.0).sum(axis=(0, 1)) / cnt
                        acc.setdefault(f"thl_{rname}", []).append(mean(thl))
                        acc.setdefault(f"s1_{rname}", []).append(mean(s1))
                        acc.setdefault(f"u_{rname}", []).append(mean(u))
                        acc.setdefault(f"wrms_{rname}", []).append(np.sqrt(mean(w ** 2)))
                        # faces k = 1..nk-1 (0-based zh index), both neighbours fluid
                        mf = m[:, :, 1:] & m[:, :, :-1]
                        cf = mf.sum(axis=(0, 1)).astype(float)
                        thf = 0.5 * (thl[:, :, 1:] + thl[:, :, :-1])
                        wf = w[:, :, 1:]
                        fm = lambda a: np.where(mf, a, 0.0).sum(axis=(0, 1)) / cf
                        acc.setdefault(f"wthl_{rname}", []).append(
                            fm(wf * thf) - fm(wf) * fm(thf))
                    acc.setdefault("times", []).append(tc)
                out[label] = {k: np.array(v) for k, v in acc.items()}
        finally:
            for dump, _, _ in sources.values():
                dump.close()
        out["zf"] = {"zf": (np.arange(nk) + 0.5) * p.dz, "zh": np.arange(1, nk) * p.dz}
        return out

    def _misfit(self, label: str, key: str, levels: np.ndarray) -> float:
        s = self.stats
        d = s[label][key].mean(axis=0) - s["parent"][key].mean(axis=0)
        return float(np.sqrt(np.mean(d[levels] ** 2)))

    @property
    def _lid(self) -> np.ndarray:
        return np.arange(self.nested.child_ktot - 3, self.nested.child_ktot)

    @property
    def _below_top_zone(self) -> np.ndarray:
        return np.arange(0, self.nested.child_ktot - self.nested.top_zone_cells)

    # -- the case ------------------------------------------------------------- #

    def test_heated_facets_are_ground_and_roofs(self):
        p = self.nested
        for d in (self.parent_dir, self.child_dir["nested"], self.child_dir["control"]):
            cls_ = caselib.classify_facets(d, p.building_height)
            hot = caselib.heated_facets(d, p.building_height)
            temps = np.loadtxt(d / f"Tfacinit.inp.{d.name}", skiprows=1)
            normals = np.loadtxt(d / f"facets.inp.{d.name}", skiprows=1, ndmin=2)[:, 1:4]
            self.assertTrue(np.all(temps[hot] == p.facet_heating.t_hot), d)
            self.assertTrue(np.all(temps[~hot] == p.facet_heating.t_air), d)
            # heated = exactly the upward-facing facets; no wall is heated
            self.assertTrue(np.array_equal(hot, np.isclose(normals[:, 2], 1.0)), d)
            self.assertFalse(np.any(hot & (cls_ == caselib.FACET_WALL)))
            self.assertGreater(int((cls_ == caselib.FACET_ROOF).sum()), 0, d)
            print(f"\n[V9] {d.name}: {int((cls_ == 'ground').sum())} ground + "
                  f"{int((cls_ == 'roof').sum())} roof facets at {p.facet_heating.t_hot:g} K, "
                  f"{int((cls_ == 'wall').sum())} walls at {p.facet_heating.t_air:g} K",
                  flush=True)

    def test_mixed_convection_regime(self):
        """Ri_b from the parent's own window means just under the child lid (z = 31 m)."""
        p = self.nested
        s = self.stats["parent"]
        nk = p.child_ktot
        # the parent over the analysis interior columns, in the child's top
        # cell (z = 31 m): the lid itself (32 m = 2H) is a face, not a centre
        u_ref = float(s["u_interior"].mean(0)[nk - 1])
        th_ref = float(s["thl_interior"].mean(0)[nk - 1])
        dT = p.facet_heating.t_hot - th_ref
        ri = GRAVITY * p.building_height * dT / (th_ref * u_ref ** 2)
        th_bot = float(s["thl_interior"].mean(0)[0])
        flux_h = float(s["wthl_interior"].mean(0)[int(p.building_height / p.dz) - 1])
        print(f"\n[V9] Ri_b = g H dT / (T U^2) = {ri:.3f} (H = {p.building_height:g} m, "
              f"U(31 m) = {u_ref:.3f} m/s, thl(31 m) = {th_ref:.3f} K, T_hot - thl = "
              f"{dT:.2f} K); thl(1 m) = {th_bot:.3f} K; resolved w'thl'(z = H) = "
              f"{flux_h:.3e} K m/s", flush=True)
        self.assertTrue(0.1 <= ri <= 10.0, f"Ri_b = {ri:.3f} is not mixed convection")

    # -- the runs ------------------------------------------------------------- #

    def test_files_and_namelists(self):
        from netCDF4 import Dataset

        with Dataset(self.child_dir["nested"] / "nesting.inp.933.nc") as ds:
            self.assertEqual(int(ds.getncattr("udales_nesting_schema")), 4)
            self.assertEqual(str(ds.getncattr("scalars")), "thl s1")
            self.assertEqual(int(ds.getncattr("nscalar")), 2)
            for name in ("thl_west", "thl_top", "thl_init", "s1_north", "s1_top", "s1_init"):
                self.assertIn(name, ds.variables)
        with Dataset(self.child_dir["control"] / "nesting.inp.934.nc") as ds:
            self.assertEqual(str(ds.getncattr("scalars")), "")
            self.assertNotIn("thl_west", ds.variables)
        for label, q in (("nested", self.nested), ("control", self.control)):
            d = self.child_dir[label]
            nl = (d / f"namoptions.{q.child_expnr}").read_text(encoding="utf-8")
            for pat in (r"ltempeq\s*=\s*\.true\.", r"lbuoyancy\s*=\s*\.true\.",
                        r"nsv\s*=\s*1\b", r"iwalltemp\s*=\s*2\b", r"nest_top\s*=\s*\.true\.",
                        r"fieldvars\s*=\s*'u0,v0,w0,th,s1'"):
                self.assertRegex(nl, r"(?m)^\s*" + pat, f"{label}: {pat}")
            self.assertTrue((d / f"scalar.inp.{q.child_expnr}").exists())
        self.assertRegex(self.log["nested"], r"nesting: 2 scalar\(s\) nested: thl s1")
        self.assertRegex(self.log["control"], r"WARNING the input file.*carries no scalars")

    def test_flux_and_divergence_at_roundoff(self):
        for label, log in self.log.items():
            phi = [abs(float(x)) for x in _PHI.findall(log)]
            div = [float(x) for x in _DIV.findall(log)]
            self.assertTrue(phi and div, f"{label}: no nesting/divergence diagnostics")
            print(f"\n[V9 {label}] max|Phi| = {max(phi):.3e}  max divmax = {max(div):.3e}",
                  flush=True)
            self.assertLess(max(phi), PHI_TOL, label)
            self.assertLess(max(div), DIV_TOL, label)

    def test_band_and_fielddump_give_identical_scalars(self):
        """The scalar plumbing end to end: band (nestparent schema 3) == full dumps."""
        from netCDF4 import Dataset

        a = self.fd_dir / "933" / "nesting.inp.933.nc"
        b = self.child_dir["nested"] / "nesting.inp.933.nc"
        names = [f"{s}_{f}" for s in ("thl", "s1")
                 for f in ("west", "east", "south", "north", "top", "init")]
        worst = {}
        with Dataset(a) as da, Dataset(b) as db:
            for n in names:
                x, y = np.asarray(da.variables[n][:]), np.asarray(db.variables[n][:])
                self.assertEqual(x.shape, y.shape, n)
                worst[n] = float(np.max(np.abs(x - y)))
        print(f"\n[V9] scalar slabs fielddump vs nestparent: max |diff| = "
              f"{max(worst.values()):.3e} over {len(names)} variables", flush=True)
        for n, v in worst.items():
            self.assertEqual(v, 0.0, f"{n} differs between the two sources ({v:.3e})")

    def test_scalar_ghosts_are_the_imposed_parent(self):
        from netCDF4 import Dataset

        p = self.nested
        d = self.child_dir["nested"]
        rs = _thl_restarts(d, p.child_expnr, p.child_itot, p.child_jtot, p.child_ktot,
                           p.child_nprocx, p.child_nprocy)
        self.assertGreaterEqual(len(rs), 2, "the child wrote fewer than two restarts")
        nk = p.child_ktot
        with Dataset(d / f"nesting.inp.{p.child_expnr}.nc") as ds:
            times = np.asarray(ds.variables["time"][:], dtype=np.float64)
            top, west = ds.variables["thl_top"], ds.variables["thl_west"]
            wt = wwst = 0.0
            for t, thl in rs:
                tgt = _interp_level(times, top[:, :, :, -1], t)          # (yf, xf)
                wt = max(wt, float(np.max(np.abs(thl[nk, 1:-1, 1:-1] - tgt))))
                tw = _interp_level(times, west[:, :, :, 0], t)           # (yf, zf)
                wwst = max(wwst, float(np.max(np.abs(thl[:nk, 1:-1, 0] - tw.T))))
        print(f"\n[V9 nested] {len(rs)} restarts: max|thl(ke+1) - thl_top| = {wt:.3e}, "
              f"max|thl(ib-1) - thl_west(m=1)| = {wwst:.3e} K", flush=True)
        self.assertLess(wt, GHOST_ROUNDOFF, "top scalar ghost is not the parent's")
        self.assertLess(wwst, GHOST_ROUNDOFF, "west scalar ghost is not the parent's")

    def test_scalar_nesting_tracks_the_parent(self):
        """(a) nested scalars against (b) the control, both against the parent."""
        s = self.stats
        lid, low = self._lid, self._below_top_zone
        allk = np.arange(self.nested.child_ktot)
        # w'thl' lives on faces zh(1..nk-1): the top three are zh(nk-3..nk-1)
        nf = self.nested.child_ktot - 1
        lid_f, low_f = np.arange(nf - 3, nf), np.arange(0, low[-1])
        rows = []
        m = {}
        for key, reg, lev, tag in (
                ("thl", "interior", lid, "thl lid (top 3 cells), interior [K]"),
                ("thl", "interior", low, "thl below the top zone, interior [K]"),
                ("thl", "near_face", allk, "thl all levels, near-face [K]"),
                ("wthl", "interior", lid_f, "w'thl' lid (top 3 faces), interior [K m/s]"),
                ("wthl", "interior", low_f, "w'thl' below the top zone, interior [K m/s]"),
                ("wthl", "near_face", np.arange(nf), "w'thl' all faces, near-face [K m/s]"),
                ("s1", "interior", lid, "s1 lid, interior [-]"),
                ("s1", "near_face", allk, "s1 all levels, near-face [-]"),
                ("u", "interior", lid, "<u> lid, interior [m/s]"),
                ("u", "interior", low, "<u> below the top zone, interior [m/s]"),
                ("wrms", "interior", lid, "w_rms lid, interior [m/s]")):
            a = self._misfit("nested", f"{key}_{reg}", lev)
            b = self._misfit("control", f"{key}_{reg}", lev)
            m[(key, reg, tuple(lev))] = (a, b)
            rows.append(f"  {tag:46s} (a) {a:.3e}   (b) {b:.3e}   b/a {b / max(a, 1e-30):6.1f}")
        par = s["parent"]
        print("\n[V9] rms misfit of the window-mean profile against the parent "
              f"({par['thl_interior'].shape[0]} parent dumps):\n" + "\n".join(rows)
              + f"\n  parent interior thl: {par['thl_interior'].mean(0)[0]:.3f} K at 1 m, "
              f"{par['thl_interior'].mean(0)[-1]:.3f} K at 31 m; window warming "
              f"{par['thl_interior'][-1].mean() - par['thl_interior'][0].mean():.3f} K",
              flush=True)
        a, b = m[("thl", "interior", tuple(lid))]
        self.assertLess(a, 0.5 * b, "near the lid the nested thl is not much closer to the parent")
        a, b = m[("thl", "near_face", tuple(allk))]
        self.assertLess(a, 0.5 * b, "near the faces the nested thl is not much closer")
        a, b = m[("wthl", "interior", tuple(lid_f))]
        self.assertLess(a, b, "near the lid the nested w'thl' is not closer to the parent")

    def test_velocity_top_band_tracks_the_parent(self):
        """V8's criterion, now with buoyancy: <u> in the top band within the
        parent's own half-window spread."""
        p = self.nested
        band = np.arange(p.child_ktot - p.top_zone_cells, p.child_ktot)
        up = self.stats["parent"]["u_interior"]
        h = up.shape[0] // 2
        halves = up[:h].mean(0) - up[h:].mean(0)
        noise = float(np.sqrt(np.mean(halves[band] ** 2)))
        a = self._misfit("nested", "u_interior", band)
        b = self._misfit("control", "u_interior", band)
        print(f"\n[V9] top band <u>: rms misfit (a) {a:.3e}, (b) {b:.3e}; parent "
              f"half-window spread {noise:.3e} m/s", flush=True)
        self.assertLess(a, noise)


if __name__ == "__main__":
    unittest.main(verbosity=2)
