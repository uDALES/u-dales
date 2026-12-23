#!/usr/bin/env python3
"""Shared machinery for the V1 Big Brother nesting validation.

Nothing here is specific to one preset: everything takes a
:class:`config.Preset` and does the same thing at either size, which is what
makes the tiny smoke test an actual test of the production pipeline.

Contents
--------
``write_namoptions``      render a namelist file from an ordered dict of dicts
``cube_geometry``         the aligned cube array, via ``udgeom.create_cubes``
``write_prof``/``_lscale``  the 1-D input profiles (prof.inp defines the z grid)
``run_preprocessing``     the repo's standard ``UDPrep`` path for the IBM inputs
``FieldDump``             reader for the per-rank ``fielddump.XXX.YYY.<nr>.nc``
``NestParent``              reader for the per-rank ``nesting.out[.init].XXX.YYY.<nr>.nc``
``load_solid_mask``       the IBM solid cell-centre mask, from ``solid_c.txt``
``cell_centred``          face-staggered (u, v, w) -> co-located cell centres
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
PYTOOLS = REPO_ROOT / "tools" / "python"
if str(PYTOOLS) not in sys.path:
    sys.path.insert(0, str(PYTOOLS))


# --------------------------------------------------------------------------- #
# Namelists
# --------------------------------------------------------------------------- #


def _fmt(value) -> str:
    if isinstance(value, bool):
        return ".true." if value else ".false."
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)):
        return f"{float(value):.10g}"
    if isinstance(value, str):
        return value if value.startswith("'") else f"'{value}'"
    raise TypeError(f"cannot render {value!r} into a namelist")


def write_namoptions(path: Path, sections: "OrderedDict[str, Dict[str, object]]",
                     header: Sequence[str] = ()) -> Path:
    """Write ``namoptions.<expnr>`` from ``{section: {key: value}}``."""
    lines: List[str] = [f"! {line}" for line in header]
    for name, entries in sections.items():
        lines.append("")
        lines.append(f"&{name}")
        width = max((len(k) for k in entries), default=1)
        for key, value in entries.items():
            lines.append(f"{key:<{width}} = {_fmt(value)}")
        lines.append("/")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path


def read_namoption(path: Path, key: str) -> Optional[str]:
    """Return the raw text of ``key`` in a namelist file, or None."""
    pattern = re.compile(rf"(?im)^\s*{re.escape(key)}\s*=\s*(.*?)\s*$")
    match = pattern.search(path.read_text(encoding="ascii", errors="ignore"))
    return match.group(1) if match else None


def set_namoption(path: Path, key: str, value) -> None:
    """Overwrite one already-present ``key = ...`` line in a namelist file.

    For patching a single value after ``write_namoptions`` has already built
    the case -- ``run_v6.py`` uses this to push ``RUN.runtime``,
    ``NESTING.dt_nest_stats`` and ``NAMCHECKSIM.tcheck`` out to values that
    depend on a measured step rate, which is not known when the case is first
    built.  ``run_v1.py``'s ``_set_startfile`` did this ad hoc for one key;
    this is the same regex substitution, generalised and shared.  Raises if
    ``key`` is not found -- the line has to already exist (``write_namoptions``
    always writes it), because this does not know which ``&SECTION`` to add a
    new line under.
    """
    text = path.read_text(encoding="ascii")
    pattern = re.compile(rf"(?m)^(\s*{re.escape(key)}\s*=\s*).*$")
    new_text, n = pattern.subn(lambda m: m.group(1) + _fmt(value), text)
    if n != 1:
        raise RuntimeError(f"expected exactly one {key!r} line in {path}, found {n}")
    path.write_text(new_text, encoding="ascii")


# --------------------------------------------------------------------------- #
# Geometry and 1-D inputs
# --------------------------------------------------------------------------- #


def cube_mesh(preset, centres: np.ndarray, xsize: float, ysize: float):
    """Build a cube array with an **arbitrary** layout, plus the ground.

    ``udgeom.create_cubes`` only generates the unbroken regular array, and V1's
    default geometry is that array with the cubes over the child's relaxation
    zone removed (a plaza), so the two private helpers ``create_cubes`` itself
    uses are called directly with an explicit list of centres.  This is
    deliberately the *same* pair of calls in the *same* order that
    ``create_cubes(..., 'AC')`` makes, so the tessellation is identical; the
    coupling is turned into a checked invariant by
    ``test_v1_tiny.test_uniform_layout_reproduces_create_cubes``, which requires
    the mesh built here from the full layout to match ``create_cubes`` vertex
    for vertex.
    """
    from udgeom.geometry_generation import (
        _generate_ground_matlab_style,
        _operate_unit_cube,
    )
    from udgeom.udgeom import UDGeom

    centres = np.asarray(centres, dtype=float).reshape(-1, 2)
    if centres.size == 0:
        raise ValueError("a cube layout with no cubes at all is not a useful case")
    divisions = int(round(preset.building_width / preset.edgelength))
    shifts = np.column_stack(
        [centres[:, 0], centres[:, 1],
         np.full(len(centres), 0.5 * preset.building_height)]
    )
    cubes = _operate_unit_cube(
        [preset.building_width, preset.building_width, preset.building_height],
        shifts, divisions,
    )
    ground, _ = _generate_ground_matlab_style(cubes, xsize, ysize, preset.edgelength)
    return UDGeom(stl=ground)


def cube_geometry(preset, x0: float, y0: float, xsize: float, ysize: float,
                  out_stl: Path, centres: Optional[np.ndarray] = None) -> Path:
    """Write the STL for the window ``[x0, x0+xsize] x [y0, y0+ysize]``.

    Parent and child go through this same call with different windows.  The
    default layout is :meth:`config.Preset.cube_centres_in`, the parent's array
    restricted to the window, so there is no second independent description of
    the geometry that could drift.

    ``centres`` overrides it, in **window** coordinates.  The child uses that,
    passing :meth:`config.Preset.child_cube_centres`, because the child's layout
    is allowed to differ from the parent's restriction: with
    ``clear_child_zone`` it drops the cubes that would fall in its guard + ramp
    band, so the zone sits over open ground while the parent keeps them and goes
    on imprinting them through the imposed velocity field (design section 9.4).

    Nothing is committed: the STL is regenerated on every run.
    """
    if centres is None:
        centres = preset.cube_centres_in(x0, y0, xsize, ysize)
    geom = cube_mesh(preset, centres, xsize, ysize)
    out_stl.parent.mkdir(parents=True, exist_ok=True)
    geom.save(str(out_stl))
    return out_stl


def write_prof(path: Path, zf: np.ndarray, u: np.ndarray, v: np.ndarray,
               e12: np.ndarray, thl: float = 288.0, qt: float = 0.0,
               comment: str = "") -> Path:
    """``prof.inp.<expnr>``.  This file also *defines* the vertical grid.

    Column order is the one ``modstartup::readinitfiles`` reads:
    ``z thl qt u v e12``.
    """
    zf = np.asarray(zf, dtype=float)
    u = np.broadcast_to(np.asarray(u, dtype=float), zf.shape)
    v = np.broadcast_to(np.asarray(v, dtype=float), zf.shape)
    e12 = np.broadcast_to(np.asarray(e12, dtype=float), zf.shape)
    # ``thl`` may be a profile (V9 seeds the child with the parent's); a float
    # is formatted exactly as before, so every earlier prof.inp is unchanged.
    thl = np.broadcast_to(np.asarray(thl, dtype=float), zf.shape)
    with path.open("w", encoding="ascii", newline="\n") as fh:
        fh.write(f"# {comment}\n")
        fh.write("# z thl qt u v e12\n")
        for k, z in enumerate(zf):
            fh.write(f"{z:20.12f} {thl[k]:16.9f} {qt:16.9f} "
                     f"{u[k]:16.9f} {v[k]:16.9f} {e12[k]:16.9f}\n")
    return path


def write_scalar_inp(path: Path, zf: np.ndarray, profiles: np.ndarray,
                     comment: str = "") -> Path:
    """``scalar.inp.<expnr>``: ``z s1 .. sN``, one row per level.

    The layout ``modstartup::readinitfiles`` reads for ``nsv > 0``: two header
    lines, then ``height(k), svprof(k, 1:nsv)``.
    """
    zf = np.asarray(zf, dtype=float)
    profiles = np.asarray(profiles, dtype=float).reshape(zf.size, -1)
    with path.open("w", encoding="ascii", newline="\n") as fh:
        fh.write(f"# {comment}\n")
        fh.write("# z " + " ".join(f"s{n + 1}" for n in range(profiles.shape[1])) + "\n")
        for k, z in enumerate(zf):
            fh.write(f"{z:20.12f}" + "".join(f" {x:16.9f}" for x in profiles[k]) + "\n")
    return path


def write_lscale(path: Path, zf: np.ndarray, comment: str = "") -> Path:
    """``lscale.inp.<expnr>``, all zeros.

    **DO NOT "simplify" this to ``UDPrep.forcing.run_all()``.**  The mean
    pressure gradient is supplied through ``dpdx`` in ``&PHYSICS`` and the
    ``pgx`` column here is deliberately zero, because ``modstartup`` forms

        dpdxl(k) = om23_gs*vg(k) - pgx(k) - dpdx        (src/modstartup.f90:2231)

    from the ``lscale.inp`` column **and** the namelist value.
    ``UDPrep.forcing.generate_lscale`` writes ``ls[:, 3] = dpdx`` into that
    column when no forcing switch is set
    (``tools/python/udprep/udprep_forcing.py``), so a case that also sets
    ``dpdx`` in ``namoptions`` and runs the standard forcing preprocessing is
    forced **twice**.  That is a real bug in the preprocessing, tracked
    separately from the nesting work (see README.md, "Finding N3"); this harness
    writes its own ``prof.inp``/``lscale.inp`` to stay out of its way, and uses
    ``UDPrep`` only for the IBM/geometry section.  Whoever fixes the doubling
    should delete this note, not this function.
    """
    zf = np.asarray(zf, dtype=float)
    with path.open("w", encoding="ascii", newline="\n") as fh:
        fh.write(f"# {comment}\n")
        fh.write("# z ug vg pgx pgy wfls dqtdxls dqtdyls dqtdtls dthlrad\n")
        for z in zf:
            fh.write(f"{z:20.12f}" + "".join(f" {0.0:16.9f}" for _ in range(9)) + "\n")
    return path


# --------------------------------------------------------------------------- #
# Preprocessing
# --------------------------------------------------------------------------- #


def run_preprocessing(casedir: Path, ibm_backend: str = "auto") -> None:
    """Run the repo's standard preprocessing chain on ``casedir``.

    Only the IBM section is exercised: ``prof.inp``/``lscale.inp`` are written
    by :func:`write_prof`/:func:`write_lscale` above rather than by
    ``UDPrep.forcing``, for the ``pgx``/``dpdx`` reason documented there.

    ``ibm_backend='auto'`` prefers the f2py extension and falls back to the
    prebuilt ``IBM_preproc`` executable, so the harness runs on a checkout where
    ``tools/build_preprocessing.sh`` has produced only one of the two.
    """
    from udprep import UDPrep

    prep = UDPrep(str(casedir))
    if ibm_backend != "auto":
        prep.ibm.run_all(backend=ibm_backend)
        return
    try:
        prep.ibm.run_all(backend="f2py")
    except RuntimeError as exc:
        if "ibm_preproc_f2py" not in str(exc):
            raise
        print(f"[caselib] {exc}\n[caselib] falling back to the IBM_preproc executable")
        prep.ibm.run_all(backend="legacy")


# --------------------------------------------------------------------------- #
# Facet heating (V9, mixed convection)
# --------------------------------------------------------------------------- #

#: Facet classes :func:`heated_facets` assigns, by outward normal and height.
FACET_GROUND, FACET_ROOF, FACET_WALL = "ground", "roof", "wall"


def classify_facets(casedir: Path, building_height: float,
                    tol: float = 1.0e-6) -> np.ndarray:
    """Class of every facet of ``casedir`` (in facet order): ground, roof or wall.

    ``ground``: outward normal ``+z`` at ``z = 0``; ``roof``: normal ``+z`` at
    ``z = building_height``; ``wall``: every other facet (normal in the
    horizontal plane -- the cube array has nothing else).  The normals are the
    ones the solver reads, ``facets.inp.<nr>``; the heights are the facet
    centroids of the case STL, which must hold exactly ``nfcts`` faces in the
    same order (checked: the STL's own normals must agree with ``facets.inp``).
    A ``+z`` facet at any other height, or a facet with a downward or sloped
    normal, is refused rather than guessed at.
    """
    import trimesh

    casedir = Path(casedir)
    nr = casedir.name
    rows = np.loadtxt(casedir / f"facets.inp.{nr}", skiprows=1, ndmin=2)
    normals = rows[:, 1:4]
    mesh = trimesh.load_mesh(str(casedir / f"geom.{nr}.stl"))
    if len(mesh.faces) != normals.shape[0]:
        raise ValueError(f"{casedir}: geom.{nr}.stl has {len(mesh.faces)} faces but "
                         f"facets.inp.{nr} {normals.shape[0]}; was the geometry uniformised?")
    if not np.allclose(mesh.face_normals, normals, atol=1.0e-4):
        raise ValueError(f"{casedir}: the STL normals do not match facets.inp.{nr}")
    zc = mesh.triangles_center[:, 2]
    up = np.abs(normals[:, 2] - 1.0) < tol
    horizontal = np.abs(normals[:, 2]) < tol
    out = np.full(normals.shape[0], FACET_WALL, dtype=object)
    out[up & (np.abs(zc) < 1.0e-6)] = FACET_GROUND
    out[up & (np.abs(zc - building_height) < 1.0e-6)] = FACET_ROOF
    odd = ~(horizontal | up) | (up & (out == FACET_WALL))
    if odd.any():
        raise ValueError(f"{casedir}: {int(odd.sum())} facets are neither ground, roof nor "
                         f"vertical wall (first: normal {normals[odd][0]}, z = {zc[odd][0]:g})")
    return out


def heated_facets(casedir: Path, building_height: float) -> np.ndarray:
    """**Which facets are heated** in a mixed-convection case: the ground and the roofs.

    Boolean mask in facet order.  This is the one definition of the heated set
    (``config.FacetHeating``): facets with outward normal ``+z`` at the ground
    (``z = 0``) or on a roof (``z = building_height``), as classified by
    :func:`classify_facets`.  Walls are not heated -- the configuration the
    uDALES mixed-convection cases use.  Applied to the parent and the child
    alike, so a child facet is heated exactly when the parent facet it
    restricts is.
    """
    cls = classify_facets(casedir, building_height)
    return (cls == FACET_GROUND) | (cls == FACET_ROOF)


def write_facet_temperatures(casedir: Path, heating, building_height: float) -> Dict[str, int]:
    """Overwrite ``Tfacinit.inp.<nr>``: ``heating.t_hot`` on :func:`heated_facets`,
    ``heating.t_air`` on every other facet.  Returns the facet counts per class.

    ``UDPrep`` writes a uniform ``Tfacinit`` (``seb.facT``) for ``iwalltemp =
    2``; this replaces it after preprocessing, in the format
    ``initfac::readfacetfiles`` reads (one header line, one temperature per
    facet).  With ``lEB = .false.`` the facet temperatures never change.
    """
    casedir = Path(casedir)
    nr = casedir.name
    cls = classify_facets(casedir, building_height)
    hot = (cls == FACET_GROUND) | (cls == FACET_ROOF)
    temps = np.where(hot, float(heating.t_hot), float(heating.t_air))
    with (casedir / f"Tfacinit.inp.{nr}").open("w", encoding="ascii", newline="\n") as fh:
        fh.write(f"# heated ground and roof facets at {heating.t_hot:g} K, walls at "
                 f"{heating.t_air:g} K (caselib.heated_facets)\n")
        for t in temps:
            fh.write(f"{t:.4f}\n")
    return {c: int((cls == c).sum()) for c in (FACET_GROUND, FACET_ROOF, FACET_WALL)}


# --------------------------------------------------------------------------- #
# Reading uDALES field dumps
# --------------------------------------------------------------------------- #


def _scalars_in(names) -> Tuple[str, ...]:
    """The nestable scalars (``thl``, ``qt``, ``s<n>``) among ``names``, file-ordered."""
    from udprep.nesting import is_scalar_name, order_scalar_names

    return order_scalar_names([name for name in names if is_scalar_name(name)])


def field_dump_files(rundir: Path, expnr: Any) -> List[Path]:
    """The field dump files of run ``expnr`` under ``rundir``: master's
    ``ins_field.XXX.<expnr>.nc`` (one per x-processor column), else the legacy
    per-rank ``fielddump.XXX.YYY.<expnr>.nc``."""
    rundir = Path(rundir)
    files = sorted(rundir.glob(f"ins_field.???.{expnr}.nc"))
    return files or sorted(rundir.glob(f"fielddump.???.???.{expnr}.nc"))


class FieldDump:
    """Assemble the field dumps (``ins_field.XXX.<expnr>.nc``, or the legacy
    per-rank ``fielddump.XXX.YYY.<expnr>.nc``) into global fields.

    The instant output (like ``modfielddump`` before it) writes ``u0(ib:ie, jb:je, kb:ke)``, so the returned arrays
    carry ``u`` at ``xh(1..itot)``, ``v`` at ``yh(1..jtot)`` and ``w`` at
    ``zh(1..ktot)``: the upper face of each direction (``u(itot+1)``,
    ``v(jtot+1)``, ``w(ktot+1)``) is **not** in the file.  For a periodic parent
    the first two are the periodic images of index 1 and the third is zero at
    the rigid lid; :meth:`child_block` uses that, and :func:`cell_centred`
    simply drops the last cell in each direction so that parent and child are
    reduced identically.
    """

    def __init__(self, rundir: Path, expnr: str, dx: float):
        self.rundir = Path(rundir)
        self.expnr = str(expnr)
        self.dx = float(dx)
        # master's instant output (out_instants.f90, Statsout #275) writes one
        # ``ins_field.XXX.<expnr>.nc`` per x-processor column carrying the full
        # y extent; the retired modfielddump wrote one ``fielddump.XXX.YYY.<expnr>.nc``
        # per rank.  Both carry the block's own xm/ym/zm and (time, z, y, x)
        # variables, so the offset-based assembly below reads either.
        self.files = field_dump_files(self.rundir, self.expnr)
        if not self.files:
            raise FileNotFoundError(
                f"no ins_field.???.{self.expnr}.nc (or legacy "
                f"fielddump.???.???.{self.expnr}.nc) under {self.rundir}"
            )
        self._offsets: Dict[Path, Tuple[int, int]] = {}
        self._shapes: Dict[Path, Tuple[int, int, int]] = {}
        self._open: Dict[Path, Any] = {}
        self.times: np.ndarray = np.zeros(0)
        #: the scalars the dump carries (``thl`` from ``fieldvars`` ``th``,
        #: ``qt``, ``s1``..), in nesting-file order; ``()`` for a velocity dump
        self.scalars: Tuple[str, ...] = ()
        self._probe()

    # The production parent writes ~600 levels across 64 rank files and the
    # pipeline walks the record three times (slab cut, parent statistics, child
    # statistics).  Re-opening every file for every level would be ~10^5 opens on
    # a shared Lustre filesystem, which AGENTS.md warns about specifically, so
    # the handles are kept.
    def _dataset(self, path: Path):
        from netCDF4 import Dataset

        ds = self._open.get(path)
        if ds is None:
            ds = Dataset(path, "r")
            self._open[path] = ds
        return ds

    def close(self) -> None:
        for ds in self._open.values():
            try:
                ds.close()
            except Exception:
                pass
        self._open.clear()

    def __enter__(self) -> "FieldDump":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def __del__(self) -> None:  # pragma: no cover - best effort
        self.close()

    def _probe(self) -> None:
        from netCDF4 import Dataset

        itot = jtot = ktot = 0
        times = None
        for path in self.files:
            with Dataset(path, "r") as ds:
                xm = np.asarray(ds.variables["xm"][:], dtype=float)
                ym = np.asarray(ds.variables["ym"][:], dtype=float)
                zm = np.asarray(ds.variables["zm"][:], dtype=float)
                t = np.asarray(ds.variables["time"][:], dtype=float)
            i0 = int(round(xm[0] / self.dx))
            j0 = int(round(ym[0] / self.dx))
            if abs(zm[0]) > 1.0e-9:
                raise ValueError(f"{path}: zm does not start at 0")
            if path == self.files[0]:
                with Dataset(path, "r") as ds:
                    self.scalars = _scalars_in(ds.variables)
            self._offsets[path] = (i0, j0)
            self._shapes[path] = (xm.size, ym.size, zm.size)
            itot = max(itot, i0 + xm.size)
            jtot = max(jtot, j0 + ym.size)
            ktot = max(ktot, zm.size)
            if times is None or t.size < times.size:
                times = t
        self.itot, self.jtot, self.ktot = itot, jtot, ktot
        self.times = times if times is not None else np.zeros(0)

    @property
    def ntime(self) -> int:
        return int(self.times.size)

    def read_level(self, n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Global ``(u, v, w)`` at time level ``n``, shape ``(itot, jtot, ktot)``."""
        u = np.empty((self.itot, self.jtot, self.ktot), dtype=np.float64)
        v = np.empty_like(u)
        w = np.empty_like(u)
        for path in self.files:
            i0, j0 = self._offsets[path]
            ni, nj, nk = self._shapes[path]
            ds = self._dataset(path)
            for name, out in (("u", u), ("v", v), ("w", w)):
                # stored (time, z, y, x); transpose to (x, y, z)
                block = np.asarray(ds.variables[name][n, :, :, :], dtype=np.float64)
                out[i0:i0 + ni, j0:j0 + nj, 0:nk] = block.transpose(2, 1, 0)
        return u, v, w

    def read_scalars(self, n: int, names: Optional[Sequence[str]] = None
                     ) -> Dict[str, np.ndarray]:
        """Global scalars at time level ``n``, each ``(itot, jtot, ktot)`` at the
        cell centres; ``names`` (default: all of :attr:`scalars`) must be present.

        The field dump writes the scalars' ``m`` fields (``thlm``, ``qtm``,
        ``svm``) over ``ib:ie, jb:je, kb:ke`` -- the cell-centre counterpart of
        :meth:`read_level`'s ``um``/``vm``/``wm``, at the same instant.
        """
        names = self.scalars if names is None else tuple(names)
        missing = [s for s in names if s not in self.scalars]
        if missing:
            raise KeyError(f"{self.rundir}: the field dump carries no {', '.join(missing)} "
                           f"(it has {list(self.scalars) or 'no scalars'}); add them to "
                           "&OUTPUT fieldvars ('th', 'qt', 's1'..)")
        out = {s: np.empty((self.itot, self.jtot, self.ktot), dtype=np.float64)
               for s in names}
        for path in self.files:
            i0, j0 = self._offsets[path]
            ni, nj, nk = self._shapes[path]
            ds = self._dataset(path)
            for s in names:
                block = np.asarray(ds.variables[s][n, :, :, :], dtype=np.float64)
                out[s][i0:i0 + ni, j0:j0 + nj, 0:nk] = block.transpose(2, 1, 0)
        return out

    def child_scalar_block(self, scalars: Dict[str, np.ndarray],
                           i0: int, j0: int, ni: int, nj: int,
                           nk: Optional[int] = None, top: bool = False
                           ) -> Dict[str, np.ndarray]:
        """The scalar counterpart of :meth:`child_block`: ``(ni, nj, K)`` cell centres.

        Same vertical rules as ``u``: ``K = ktot`` for the full-height cut,
        ``nk`` for a lower child, ``nk + 1`` with a nested ``top`` (the last
        level is the ghost centre above the child lid, the parent's own centre
        ``nk + 1`` at r = 1).  A cell-centre cut needs no extra face, so the
        east/north edge is no restriction here.
        """
        nk = self.ktot if nk is None else int(nk)
        nc = nk + 1 if top else nk
        if nk < 1 or nc > self.ktot:
            raise ValueError(f"a child of {nk} cells{' with a nested top' if top else ''} "
                             f"needs {nc} parent scalar levels; the parent has {self.ktot}")
        return {s: a[i0:i0 + ni, j0:j0 + nj, :nc].copy() for s, a in scalars.items()}

    def child_block(self, u: np.ndarray, v: np.ndarray, w: np.ndarray,
                    i0: int, j0: int, ni: int, nj: int,
                    nk: Optional[int] = None, top: bool = False
                    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Cut a child-sized staggered block out of global parent fields.

        Returns ``u`` of shape ``(ni + 1, nj, ktot)``, ``v`` of ``(ni, nj + 1,
        ktot)`` and ``w`` of ``(ni, nj, ktot + 1)`` -- the full staggered set the
        nesting writer wants.  ``w`` at the lid is zero (``BCtopm_freeslip``);
        the extra ``u``/``v`` faces come from inside the parent, so no periodic
        wrap is involved as long as the window is not flush with the parent's
        east/north edge.

        ``nk`` (V8) cuts a child **lower** than the parent: ``nk`` cells, the
        child lid at the parent's face ``zh(nk + 1)``, which is *inside* the
        parent, so ``w`` there is the parent's own interior value, not zero.
        With ``top`` (a nested top, design case C) the columns reach one level
        further, as :func:`udprep.nesting.slabs_from_fields` wants them with
        ``nzone_top > 0``: ``u``/``v`` to ``nk + 1`` levels (the last is the
        ghost centre above the child lid -- the parent's own centre ``nk + 1``
        at r = 1) and ``w`` to ``nk + 2`` (the level above the ghost, which the
        writer ignores; the parent's zero lid if the child reaches that high).
        ``nk = None`` (or the parent's ``ktot``) without ``top`` is the original
        full-height cut, bit for bit.
        """
        if i0 + ni + 1 > self.itot or j0 + nj + 1 > self.jtot:
            raise ValueError(
                "the child window touches the parent's east/north face; the extra "
                "staggered face would need the periodic image, which this cut does "
                "not do"
            )
        if (nk is None or nk == self.ktot) and not top:
            uc = u[i0:i0 + ni + 1, j0:j0 + nj, :].copy()
            vc = v[i0:i0 + ni, j0:j0 + nj + 1, :].copy()
            wc = np.zeros((ni, nj, self.ktot + 1), dtype=np.float64)
            wc[:, :, :self.ktot] = w[i0:i0 + ni, j0:j0 + nj, :]
            return uc, vc, wc
        nk = self.ktot if nk is None else int(nk)
        nuv = nk + 1 if top else nk
        if nk < 1 or nuv > self.ktot:
            raise ValueError(
                f"a child of {nk} cells{' with a nested top' if top else ''} needs "
                f"{nuv} parent u/v levels; the parent has {self.ktot}"
                + (" -- a nested top needs parent air above the child lid" if top else ""))
        # the parent's whole w column, with its zero lid zh(ktot + 1) appended
        wfull = np.zeros((ni, nj, self.ktot + 1), dtype=np.float64)
        wfull[:, :, :self.ktot] = w[i0:i0 + ni, j0:j0 + nj, :]
        uc = u[i0:i0 + ni + 1, j0:j0 + nj, :nuv].copy()
        vc = v[i0:i0 + ni, j0:j0 + nj + 1, :nuv].copy()
        wc = wfull[:, :, :nuv + 1].copy()
        return uc, vc, wc


def cell_centred(u: np.ndarray, v: np.ndarray, w: np.ndarray
                 ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Co-locate face-staggered velocities at cell centres.

    ``u``, ``v``, ``w`` come in as the raw :meth:`FieldDump.read_level` blocks,
    i.e. shape ``(N, M, K)`` with the *upper* face of each direction missing.
    The result therefore has shape ``(N-1, M-1, K-1)``: the last cell in each
    direction is dropped rather than closed with a boundary value, so that the
    parent sub-region and the child are reduced by exactly the same rule.  The
    cells lost sit on the domain faces, deep inside the guard strip, and are
    excluded from every comparison anyway.
    """
    uc = 0.5 * (u[:-1, :-1, :-1] + u[1:, :-1, :-1])
    vc = 0.5 * (v[:-1, :-1, :-1] + v[:-1, 1:, :-1])
    wc = 0.5 * (w[:-1, :-1, :-1] + w[:-1, :-1, 1:])
    return uc, vc, wc


def load_solid_mask(casedir: Path, shape: Tuple[int, int, int]) -> np.ndarray:
    """Boolean *fluid* mask at cell centres, from ``solid_c.txt``.

    ``True`` where the cell is fluid.  ``solid_c.txt`` holds 1-based ``i j k``
    triples of solid cell centres.
    """
    path = Path(casedir) / "solid_c.txt"
    fluid = np.ones(shape, dtype=bool)
    if not path.exists():
        return fluid
    idx = np.loadtxt(path, comments="#", dtype=int, ndmin=2)
    if idx.size == 0:
        return fluid
    i, j, k = idx[:, 0] - 1, idx[:, 1] - 1, idx[:, 2] - 1
    keep = (i < shape[0]) & (j < shape[1]) & (k < shape[2])
    fluid[i[keep], j[keep], k[keep]] = False
    return fluid


# --------------------------------------------------------------------------- #
# Coarsening a field dump (V0, refinement)
# --------------------------------------------------------------------------- #


def coarsen_staggered(u: np.ndarray, v: np.ndarray, w: np.ndarray, factor: int
                      ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Flux-conservative coarsening of one raw :meth:`FieldDump.read_level` set.

    Each coarse face is *co-planar with* a fine face -- every ``factor``-th one
    -- and takes the area-weighted mean of the ``factor x factor`` fine faces it
    contains.  With uniform spacing that is the plain mean, so the coarse face
    flux is exactly the sum of the fine face fluxes it replaces.  Two things
    follow, and both are what make this the right filter for V0 rather than a
    convenience:

    * the coarse field is discretely solenoidal wherever the fine one is (a
      coarse cell's net flux is the sum of the net fluxes of the ``factor**3``
      fine cells inside it), so the coarse parent hands the prolongation of
      design section 1.3 exactly the input it assumes;
    * it is the *exact left inverse* of that prolongation's tangential half --
      piecewise-constant distribution followed by block averaging is the
      identity -- so a round trip through coarsening and interpolation changes
      only what the normal-direction linear interpolation changes.  Any
      difference V0 measures between a filtered-parent child and V1 is therefore
      attributable to the parent's filter scale, not to a mismatch between the
      two operators.

    Inputs are in the raw dump convention (the upper face of each direction is
    missing), and so is the output.  ``factor`` must divide every dimension.
    """
    factor = int(factor)
    if factor < 1:
        raise ValueError(f"coarsening factor must be >= 1, got {factor}")
    if factor == 1:
        return u, v, w
    n = np.asarray(u).shape
    for size in n:
        if size % factor:
            raise ValueError(
                f"field dump shape {n} is not divisible by the coarsening factor {factor}"
            )
    ni, nj, nk = (s // factor for s in n)
    f = factor
    # u sits on xh: keep every f-th x-face, average over the y and z blocks.
    uc = np.asarray(u)[::f].reshape(ni, nj, f, nk, f).mean(axis=(2, 4))
    vc = np.asarray(v)[:, ::f].reshape(ni, f, nj, nk, f).mean(axis=(1, 4))
    wc = np.asarray(w)[:, :, ::f].reshape(ni, f, nj, f, nk).mean(axis=(1, 3))
    return uc, vc, wc


def coarsen_fluid_mask(fluid: np.ndarray, factor: int) -> np.ndarray:
    """Block-AND a cell-centred fluid mask: a coarse cell is fluid iff all of its is.

    Exact for the cube arrays used here, whose faces are aligned to every grid
    in the suite; conservative (it never calls a partly solid coarse cell fluid)
    for anything else.
    """
    factor = int(factor)
    if factor == 1:
        return fluid
    ni, nj, nk = (s // factor for s in fluid.shape)
    f = factor
    return fluid[:ni * f, :nj * f, :nk * f].reshape(ni, f, nj, f, nk, f).all(axis=(1, 3, 5))


class CoarsenedFieldDump:
    """A :class:`FieldDump` presented on a grid ``factor`` times coarser.

    Same interface as ``FieldDump`` for everything the child builder uses --
    ``times``, ``itot``/``jtot``/``ktot``, ``read_level``, ``child_block``,
    ``close`` -- so a coarse view and a genuinely coarse run are interchangeable
    at the call site.  That is what lets V0's two arms differ only in which
    object is constructed.
    """

    def __init__(self, dump: FieldDump, factor: int):
        self.dump = dump
        self.factor = int(factor)
        if self.factor < 1:
            raise ValueError(f"coarsening factor must be >= 1, got {factor}")
        for label, size in (("itot", dump.itot), ("jtot", dump.jtot),
                            ("ktot", dump.ktot)):
            if size % self.factor:
                raise ValueError(
                    f"{label} = {size} is not divisible by the coarsening factor "
                    f"{self.factor}"
                )
        self.itot = dump.itot // self.factor
        self.jtot = dump.jtot // self.factor
        self.ktot = dump.ktot // self.factor
        self.dx = dump.dx * self.factor
        self.times = dump.times
        self.rundir = dump.rundir
        self.expnr = dump.expnr
        #: the coarse view carries no scalars (the refined path does not nest them)
        self.scalars: Tuple[str, ...] = ()

    @property
    def ntime(self) -> int:
        return int(self.times.size)

    def read_level(self, n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        return coarsen_staggered(*self.dump.read_level(n), factor=self.factor)

    def child_block(self, u, v, w, i0: int, j0: int, ni: int, nj: int,
                    nk: Optional[int] = None, top: bool = False):
        return FieldDump.child_block(self, u, v, w, i0, j0, ni, nj, nk=nk, top=top)

    def close(self) -> None:
        self.dump.close()

    def __enter__(self) -> "CoarsenedFieldDump":
        return self

    def __exit__(self, *exc) -> None:
        self.close()


# --------------------------------------------------------------------------- #
# Reading the parent-side zone dump (&NESTPARENT, src/nesting_parent.f90)
# --------------------------------------------------------------------------- #


class NestParent:
    """Assemble the per-rank ``nesting.out.XXX.YYY.<expnr>.nc`` into the child box.

    The parent wrote, per rank, the intersection of its subdomain with each of
    the four strips of the band (``nest_parent_nzone`` parent cells inside each
    lateral face of the child box) and, once, its part of the whole box
    (``nesting.out.init.XXX.YYY.<expnr>.nc``).  Every block carries its global
    index range as attributes, so the box is assembled here without knowing the
    decomposition; overlapping blocks (the strips meet at the corners, ranks
    share their upper face through the halo) carry identical values.

    Same interface as :class:`FieldDump` for what the child builder uses --
    ``times``, ``itot``/``jtot``/``ktot`` (of the **parent**), ``dx``,
    ``read_level``, ``child_block``, ``close`` -- with one difference:
    :meth:`read_level` returns the **box**, already staggered the way
    ``child_block`` would cut it, and ``NaN`` wherever the parent did not write
    (the interior).  A slab cut or prolongation that reaches outside the band
    therefore comes out non-finite, which ``make_child_case`` checks for, rather
    than silently taking zeros.  :meth:`read_init` returns the whole box.

    ``u`` is at ``xh(i0..i0+ni)`` (``ni + 1`` faces), ``v`` at ``yh(j0..j0+nj)``,
    ``w`` at ``zh(1..ktot+1)`` with the lid value included -- the complete
    staggered set the nesting writer wants.
    """

    def __init__(self, rundir: Path, expnr: str, dx: float):
        self.rundir = Path(rundir)
        self.expnr = str(expnr)
        self.dx = float(dx)
        self.files = sorted(self.rundir.glob(f"nesting.out.???.???.{self.expnr}.nc"))
        self.init_files = sorted(self.rundir.glob(f"nesting.out.init.???.???.{self.expnr}.nc"))
        if not self.files:
            raise FileNotFoundError(
                f"no nesting.out.???.???.{self.expnr}.nc under {self.rundir}"
            )
        self._open: Dict[Path, Any] = {}
        #: per band file: list of (suffix, i1, i2, j1, j2), 0-based inclusive cells
        self._pieces: Dict[Path, List[Tuple[str, int, int, int, int]]] = {}
        #: per band file holding a top block: (i1, i2, j1, j2), 0-based inclusive
        self._top: Dict[Path, Tuple[int, int, int, int]] = {}
        self.times: np.ndarray = np.zeros(0)
        self._probe()

    def _dataset(self, path: Path):
        from netCDF4 import Dataset

        ds = self._open.get(path)
        if ds is None:
            ds = Dataset(path, "r")
            self._open[path] = ds
        return ds

    def close(self) -> None:
        for ds in self._open.values():
            try:
                ds.close()
            except Exception:
                pass
        self._open.clear()

    def __enter__(self) -> "NestParent":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def __del__(self) -> None:  # pragma: no cover - best effort
        self.close()

    @staticmethod
    def _block_range(var) -> Tuple[int, int, int, int]:
        """0-based inclusive cell range of one block, from its attributes."""
        return (int(var.i_start) - 1, int(var.i_end) - 1,
                int(var.j_start) - 1, int(var.j_end) - 1)

    def _probe(self) -> None:
        from netCDF4 import Dataset

        times = None
        header = None
        for path in self.files:
            with Dataset(path, "r") as ds:
                attrs = {k: ds.getncattr(k) for k in ds.ncattrs()}
                if header is None:
                    header = attrs
                    if abs(float(attrs["dx"]) - self.dx) > 1.0e-9 * self.dx:
                        raise ValueError(
                            f"{path}: parent dx = {attrs['dx']} but {self.dx} was expected")
                else:
                    for key in ("itot", "jtot", "ktot", "box_i_start", "box_i_end",
                                "box_j_start", "box_j_end", "nzone"):
                        if attrs[key] != header[key]:
                            raise ValueError(f"{path}: {key} differs between rank files")
                pieces = []
                for face in ("west", "east", "south", "north"):
                    name = f"u_{face}"
                    if name in ds.variables:
                        pieces.append((f"_{face}",) + self._block_range(ds.variables[name]))
                self._pieces[path] = pieces
                # nestparent schema 2 (v2): the optional top block over the whole
                # box, cells top_k_start..top_k_end (the last is the child's ghost)
                if "u_top" in ds.variables:
                    self._top[path] = self._block_range(ds.variables["u_top"])
                t = np.asarray(ds.variables["time"][:], dtype=float)
            if times is None or t.size < times.size:
                times = t
        assert header is not None
        self.itot = int(header["itot"])
        self.jtot = int(header["jtot"])
        self.ktot = int(header["ktot"])
        self.i0 = int(header["box_i_start"]) - 1
        self.j0 = int(header["box_j_start"]) - 1
        self.ni = int(header["box_i_end"]) - self.i0
        self.nj = int(header["box_j_end"]) - self.j0
        self.nzone = int(header["nzone"])
        self.dt_nest_parent = float(header["tnestparent"])
        self.schema = int(header.get("udales_nestparent_schema", 1))
        self.has_top = bool(int(header.get("has_top", 0)))
        #: 0-based: u/v top cells k1..k2 (k2 is the child's ghost cell), w faces k1..k2+1
        self.top_k1 = int(header.get("top_k_start", 0)) - 1
        self.top_k2 = int(header.get("top_k_end", 0)) - 1
        if self.has_top and not self._top:
            raise ValueError("has_top = 1 but no band file carries a top block")
        #: nestparent schema 3 (v2 WP7): the scalars every block carries, in
        #: nesting-file order (``thl``, ``qt``, ``s1``..); ``()`` before schema 3
        #: or for a parent without scalars
        from udprep.nesting import order_scalar_names

        self.scalars: Tuple[str, ...] = order_scalar_names(str(header.get("scalars", "")))
        if int(header.get("nscalar", len(self.scalars))) != len(self.scalars):
            raise ValueError(f"nscalar = {header.get('nscalar')} but scalars = "
                             f"{header.get('scalars')!r}")
        self.times = times if times is not None else np.zeros(0)

    @property
    def ntime(self) -> int:
        return int(self.times.size)

    @property
    def has_init(self) -> bool:
        return bool(self.init_files)

    def _empty_box(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        ni, nj, nk = self.ni, self.nj, self.ktot
        u = np.full((ni + 1, nj, nk), np.nan, dtype=np.float64)
        v = np.full((ni, nj + 1, nk), np.nan, dtype=np.float64)
        w = np.full((ni, nj, nk + 1), np.nan, dtype=np.float64)
        return u, v, w

    def _place(self, out, ds, name: str, i1: int, i2: int, j1: int, j2: int,
               n: Optional[int], k1: int = 0) -> None:
        """Copy block ``name`` of ``ds`` into the box arrays ``out = (u, v, w)``.

        ``k1`` is the block's first level (0-based); the lateral strips and the
        initial block start at the ground, the top block at ``top_k1``.
        """
        u, v, w = out
        ia, ja = i1 - self.i0, j1 - self.j0
        ni, nj = i2 - i1 + 1, j2 - j1 + 1
        for comp, arr, di, dj in (("u", u, 1, 0), ("v", v, 0, 1), ("w", w, 0, 0)):
            var = ds.variables[f"{comp}{name}"]
            # stored (time, z, y, x) or (z, y, x); to (x, y, z)
            block = np.asarray(var[n, :, :, :] if n is not None else var[:, :, :],
                               dtype=np.float64).transpose(2, 1, 0)
            if ia < 0 or ja < 0 or ia + ni + di > arr.shape[0] or ja + nj + dj > arr.shape[1]:
                raise ValueError(f"block {comp}{name} at cells {i1}..{i2} x {j1}..{j2} "
                                 f"falls outside the box")
            nk = block.shape[2]
            if k1 + nk > arr.shape[2]:
                raise ValueError(f"block {comp}{name} levels {k1}..{k1 + nk - 1} fall "
                                 f"outside the box")
            arr[ia:ia + ni + di, ja:ja + nj + dj, k1:k1 + nk] = block

    # -- scalars (nestparent schema 3) --------------------------------------- #

    def _scalar_names(self, names: Optional[Sequence[str]]) -> Tuple[str, ...]:
        names = self.scalars if names is None else tuple(names)
        missing = [s for s in names if s not in self.scalars]
        if missing:
            raise KeyError(f"{self.rundir}: the nestparent files carry no {', '.join(missing)} "
                           f"(they have {list(self.scalars) or 'no scalars'})")
        return names

    def _place_scalars(self, out: Dict[str, np.ndarray], ds, name: str, i1: int, i2: int,
                       j1: int, j2: int, n: Optional[int], k1: int = 0) -> None:
        """Copy the scalar blocks ``<s><name>`` of ``ds`` into the box arrays ``out``."""
        ia, ja = i1 - self.i0, j1 - self.j0
        ni, nj = i2 - i1 + 1, j2 - j1 + 1
        for sname, arr in out.items():
            var = ds.variables[f"{sname}{name}"]
            block = np.asarray(var[n, :, :, :] if n is not None else var[:, :, :],
                               dtype=np.float64).transpose(2, 1, 0)
            nk = block.shape[2]
            if ia < 0 or ja < 0 or ia + ni > arr.shape[0] or ja + nj > arr.shape[1] \
                    or k1 + nk > arr.shape[2]:
                raise ValueError(f"block {sname}{name} at cells {i1}..{i2} x {j1}..{j2}, "
                                 f"levels {k1}..{k1 + nk - 1} falls outside the box")
            arr[ia:ia + ni, ja:ja + nj, k1:k1 + nk] = block

    def _empty_scalars(self, names: Sequence[str]) -> Dict[str, np.ndarray]:
        return {s: np.full((self.ni, self.nj, self.ktot), np.nan, dtype=np.float64)
                for s in names}

    def read_scalars(self, n: int, names: Optional[Sequence[str]] = None
                     ) -> Dict[str, np.ndarray]:
        """Box scalars at time level ``n``, each ``(ni, nj, ktot)``; ``NaN`` outside the band.

        The scalar counterpart of :meth:`read_level`: the four strips and the
        top block (``<s>_west`` .. ``<s>_top``), at the cell centres.
        """
        out = self._empty_scalars(self._scalar_names(names))
        for path in self.files:
            ds = self._dataset(path)
            for suffix, i1, i2, j1, j2 in self._pieces[path]:
                self._place_scalars(out, ds, suffix, i1, i2, j1, j2, n)
            if path in self._top:
                self._place_scalars(out, ds, "_top", *self._top[path], n, k1=self.top_k1)
        return out

    def read_init_scalars(self, names: Optional[Sequence[str]] = None
                          ) -> Dict[str, np.ndarray]:
        """The whole box of every scalar from the ``nestparent_init`` files."""
        from netCDF4 import Dataset

        if not self.init_files:
            raise FileNotFoundError(
                f"no nesting.out.init.???.???.{self.expnr}.nc under {self.rundir}")
        out = self._empty_scalars(self._scalar_names(names))
        for path in self.init_files:
            with Dataset(path, "r") as ds:
                i1, i2, j1, j2 = self._block_range(ds.variables["u"])
                self._place_scalars(out, ds, "", i1, i2, j1, j2, None)
        if not all(np.isfinite(a).all() for a in out.values()):
            raise ValueError("the nestparent_init files do not cover the whole box")
        return out

    def child_scalar_block(self, scalars: Dict[str, np.ndarray],
                           i0: int, j0: int, ni: int, nj: int,
                           nk: Optional[int] = None, top: bool = False
                           ) -> Dict[str, np.ndarray]:
        """The scalar counterpart of :meth:`child_block`, same checks, same vertical cut
        (``nk`` levels, ``nk + 1`` with a nested ``top``)."""
        u = np.zeros((self.ni + 1, self.nj, self.ktot))
        v = np.zeros((self.ni, self.nj + 1, self.ktot))
        w = np.zeros((self.ni, self.nj, self.ktot + 1))
        cu, _, _ = self.child_block(u, v, w, i0, j0, ni, nj, nk=nk, top=top)  # the checks
        nc = cu.shape[2]
        return {s: a[:, :, :nc].copy() for s, a in scalars.items()}

    def read_level(self, n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Box ``(u, v, w)`` at time level ``n``; ``NaN`` outside the band."""
        out = self._empty_box()
        for path in self.files:
            ds = self._dataset(path)
            for suffix, i1, i2, j1, j2 in self._pieces[path]:
                self._place(out, ds, suffix, i1, i2, j1, j2, n)
            if path in self._top:
                self._place(out, ds, "_top", *self._top[path], n,
                            k1=self.top_k1)
        return out

    def read_init(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The whole box from the ``nestparent_init`` files, and its time stamp."""
        from netCDF4 import Dataset

        if not self.init_files:
            raise FileNotFoundError(
                f"no nesting.out.init.???.???.{self.expnr}.nc under {self.rundir}; "
                "the parent ran with l_nest_parent_init = .false.")
        out = self._empty_box()
        stamp = None
        for path in self.init_files:
            with Dataset(path, "r") as ds:
                i1, i2, j1, j2 = self._block_range(ds.variables["u"])
                self._place(out, ds, "", i1, i2, j1, j2, None)
                t = float(ds.variables["time"][...])
                if stamp is None:
                    stamp = t
                elif t != stamp:
                    raise ValueError(f"{path}: init block time {t} != {stamp}")
        if not all(np.isfinite(a).all() for a in out):
            raise ValueError("the nestparent_init files do not cover the whole box")
        self.init_time = stamp
        return out

    def child_block(self, u: np.ndarray, v: np.ndarray, w: np.ndarray,
                    i0: int, j0: int, ni: int, nj: int,
                    nk: Optional[int] = None, top: bool = False
                    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The box *is* the child block; only check that it is the one asked for.

        A child lower than the parent (``nk`` cells, v2) is cut vertically like
        :meth:`FieldDump.child_block`. With ``top`` (a nested top) the parent must
        have written a top band for exactly that lid -- ``nest_parent_ztop`` at the
        parent face ``zh(nk + 1)``, i.e. the band's ghost cell is ``nk`` (0-based)
        -- and the columns reach the ghost centre (``u``, ``v``: ``nk + 1`` levels)
        and the face above it (``w``: ``nk + 2``).
        """
        full = nk is None or nk == self.ktot
        if top or not full:
            nk = self.ktot if nk is None else int(nk)
            if top:
                if not self.has_top:
                    raise ValueError(
                        "a nested-top child needs a parent run with nest_parent_ztop set; "
                        "these band files carry no top block")
                if self.top_k2 != nk:
                    raise ValueError(
                        f"the parent's top band is for a child lid at parent face "
                        f"{self.top_k2 + 1} (1-based), but this child has {nk} cells: "
                        "rebuild the parent with nest_parent_ztop at the child's lid")
            nuv = nk + 1 if top else nk
            u, v, w = u[:, :, :nuv], v[:, :, :nuv], w[:, :, :nuv + 1]
        if (i0, j0, ni, nj) != (self.i0, self.j0, self.ni, self.nj):
            raise ValueError(
                f"the child window (cells {i0}..{i0 + ni - 1} x {j0}..{j0 + nj - 1}) is "
                f"not the box the parent dumped ({self.i0}..{self.i0 + self.ni - 1} x "
                f"{self.j0}..{self.j0 + self.nj - 1}); rebuild the parent with the "
                "matching &NESTPARENT box"
            )
        return u, v, w


def check_finite_slabs(slabs: Dict[str, np.ndarray], band_cells: int, dx: float) -> None:
    """Refuse a slab set with non-finite entries -- the band was too thin.

    With :class:`NestParent` the parent's interior is ``NaN``, so a zone slab (or
    a prolongation stencil) that reached past the band shows up here, naming
    the slab, rather than as zeros in the nesting file.
    """
    bad = {name: int((~np.isfinite(arr)).sum()) for name, arr in slabs.items()
           if not np.isfinite(arr).all()}
    if bad:
        raise ValueError(
            f"non-finite values in slabs {sorted(bad)} ({bad}): the parent's nestparent "
            f"band ({band_cells} cells of {dx:g} m) is too thin for this child's zone "
            "and prolongation stencil; increase nest_parent_nzone in the parent"
        )


# --------------------------------------------------------------------------- #
# Running the solver
# --------------------------------------------------------------------------- #

def _on_cx3() -> bool:
    """CX3 detection, shared with the integration launcher (tests/integration/nesting)."""
    sys.path.insert(0, str(REPO_ROOT / "tests" / "integration" / "nesting"))
    try:
        from _launch import on_cx3
    finally:
        sys.path.pop(0)
    return on_cx3()


#: The CX3 Intel 2021a stack, loaded only on CX3 (elsewhere the caller's
#: environment is used as is). Override with UDALES_RUNTIME_MODULES.
DEFAULT_RUNTIME_MODULES = (
    "tools/prod intel/2021a netCDF/4.8.0-iimpi-2021a "
    "netCDF-Fortran/4.5.3-iimpi-2021a FFTW/3.3.9-intel-2021a"
) if _on_cx3() else ""


def solver_binary() -> Path:
    build = os.environ.get("UDALES_BUILD")
    if build:
        return Path(build)
    return REPO_ROOT / "build" / "release" / "u-dales"


def run_solver(casedir: Path, namelist: str, nprocs: int, logfile: Path,
               timeout: Optional[float] = None) -> None:
    """Run uDALES in ``casedir`` under ``mpiexec``, streaming stdout to ``logfile``.

    ``namelist`` is the file name passed as ``argv[1]`` -- the solver takes the
    namelist path from the command line, so a directory can hold several
    (``namoptions.<nr>`` and ``namoptions_spinup.<nr>``) and the experiment
    number comes from ``iexpnr`` inside the file.

    The module stack has to be loaded in the *same* shell as the launch (module
    state does not survive between commands on CX3), so the run goes through
    ``bash -lc`` with an explicit ``module load``.  Override the stack with
    ``UDALES_RUNTIME_MODULES`` and the launcher with ``MPIEXEC``.
    """
    binary = solver_binary()
    if not binary.exists():
        raise FileNotFoundError(f"solver binary not found at {binary}")
    modules = os.environ.get("UDALES_RUNTIME_MODULES", DEFAULT_RUNTIME_MODULES)
    mpiexec = os.environ.get("MPIEXEC", "mpiexec")
    script = (
        "set -e\n"
        + (f"module purge && module load {modules}\n" if modules else "")
        + "export HDF5_USE_FILE_LOCKING=FALSE\n"
        + f"cd {casedir}\n"
        + f"{mpiexec} -n {nprocs} {binary} {namelist}\n"
    )
    with logfile.open("w", encoding="utf-8", errors="replace") as fh:
        completed = subprocess.run(
            ["bash", "-lc", script], stdout=fh, stderr=subprocess.STDOUT,
            timeout=timeout,
        )
    if completed.returncode != 0:
        tail = "\n".join(logfile.read_text(errors="replace").splitlines()[-40:])
        raise RuntimeError(
            f"uDALES failed in {casedir} (exit {completed.returncode}); last lines:\n{tail}"
        )
