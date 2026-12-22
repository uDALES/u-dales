"""Immersed boundary method (IBM) preprocessing for uDALES.

Generates facet geometry files, runs the IBM preprocessor (Fortran
executable or f2py module) to compute solid/fluid boundary masks and
facet-section mappings, and writes the resulting sparse input files.
"""
from __future__ import annotations

import hashlib
import json
import logging
import os
from contextlib import contextmanager
from pathlib import Path
import shutil
import subprocess
from typing import Any, Dict, List
import warnings

import numpy as np

from udbase_inputs import legacy, writer
from udbase_inputs.convert import _build_ibm, ibm_group
from udbase_inputs.ncio import pack_names, read_input_file
from udbase_inputs.schema import FILES, file_name, group_path, var_name
from udbase_inputs.signature import build_signature, compare_signature

from . import _netcdf_io
from ._section import Section, SectionSpec

IBM_FORTRAN_DIR = Path(__file__).resolve().parents[1] / "fortran" / "ibm_preproc"
PREBUILT_IBM_EXE = Path(__file__).resolve().parents[2] / "preprocessing" / "build" / "bin" / "IBM_preproc"

logger = logging.getLogger(__name__)

DEFAULTS: Dict[str, Any] = Section.load_defaults_json().get("ibm", {})
FIELDS: List[str] = list(DEFAULTS.keys())

_DEFAULT_MATERIAL_NAMES: Dict[int, str] = {
    -101: "concrete bounding walls",
    -1: "asphalt floors",
    0: "default dummy",
    1: "concrete",
    2: "bricks",
    3: "stone",
    4: "painted wood",
    11: "GR1",
    12: "GR2",
}


class IBMSection(Section):
    def run_all(self, backend: str = "f2py") -> None:
        """Run IBM preprocessing steps in the standard order."""
        sim = self._require_sim()
        self.sim.calculate_facet_sections_uvw = self.iwallmom > 1
        self.sim.calculate_facet_sections_c = self.ltempeq or self.lmoist or self.lwritefac
        steps = []

        if self.libm:
            if self.gen_geom:
                if self.lfacetuniform:
                    steps.append(("uniformize_facets", self.uniformize_facets))
                steps.extend(
                    [
                        ("run_ibm", lambda: self.run_ibm(backend=backend)),
                        ("write_facets", self.write_facets),
                        ("write_facetarea", self.write_facetarea),
                    ]
                )
                if self.calculate_facet_sections_c:
                    steps.extend([
                        ("write_facets_unused", self.write_facets_unused),
                    ])

                seb_path = Path(sim.path) / file_name("seb", sim.expnr)
                g_materials = group_path("seb", "materials")
                has_materials = False
                if seb_path.is_file():
                    seb_existing, seb_why = _netcdf_io.existing(sim, "seb")
                    if seb_existing is None:
                        raise ValueError(
                            f"{seb_path.name}: {seb_why}; delete {seb_path.name} or rerun the "
                            f"preprocessing (UDPrep.run_all) to rebuild it"
                        )
                    has_materials = g_materials in seb_existing
                if not has_materials:
                    steps.extend([
                        ("generate_factypes", self.generate_factypes),
                        ("write_factypes", self.write_factypes),
                    ])
                else:
                    self._warn_not_overwriting(seb_path)
            else:
                steps.extend(
                    [
                        ("copy_geom_outputs", self.copy_geom_outputs),
                    ]
                )
        self.run_steps("ibm", steps)

    @staticmethod
    def _warn_not_overwriting(path: Path) -> None:
        _orig_formatwarning = warnings.formatwarning
        warnings.formatwarning = lambda msg, cat, *_a, **_kw: f"{cat.__name__}: {msg}\n"
        try:
            warnings.warn(f"{path} already exists; NOT overwriting.", stacklevel=1)
        finally:
            warnings.formatwarning = _orig_formatwarning

    def generate_factypes(self) -> None:
        """Construct default factypes array (generate_factypes in MATLAB)."""
        sim = self._require_sim()
        k = int(getattr(sim, "nfaclyrs", 3))
        if k <= 0:
            k = 3
        factypes = []

        def add(row_id, lgr, z0, z0h, al, em, d_vals, c_val, l_val, k_val):
            row = [row_id, lgr, z0, z0h, al, em]
            row.extend(d_vals)
            row.extend([c_val] * k)
            row.extend([l_val] * k)
            row.extend([k_val] * (k + 1))
            factypes.append(row)

        add(-101, 0, 0.0, 0.0, 0.5, 0.85, [0.0] * k, 0.0, 0.0, 0.0)
        add(-1, 0, 0.05, 0.00035, 0.5, 0.85, [0.1, 0.2, 0.2] if k == 3 else [0.5 / k] * k, 1.875e6, 0.75, 0.4e-6)
        add(0, 0, 0.0, 0.0, 0.0, 0.0, [0.3 / k] * k, 1.875e6, 0.75, 0.4e-6)
        add(1, 0, 0.05, 0.00035, 0.5, 0.85, [0.36 / k] * k, 2.5e6, 1.0, 0.4e-6)
        add(2, 0, 0.05, 0.00035, 0.5, 0.85, [0.36 / k] * k, 2.766667e6, 0.83, 0.3e-6)
        add(3, 0, 0.05, 0.00035, 0.5, 0.85, [0.36 / k] * k, 2.19e6, 2.19, 1e-6)
        add(4, 0, 0.05, 0.00035, 0.5, 0.85, [0.36 / k] * k, 1e6, 0.1, 0.1e-6)
        add(11, 1, 0.05, 0.00035, 0.25, 0.95, [0.6 / k] * k, 5e6, 2.0, 0.4e-6)
        add(12, 1, 0.05, 0.00035, 0.35, 0.90, [0.6 / k] * k, 2e6, 0.8, 0.4e-6)
        sim.factypes = np.asarray(factypes, dtype=float)

    @staticmethod
    def _build_materials_group(rows: np.ndarray, k: int) -> Dict[str, np.ndarray]:
        """Pack a 2-D factypes table into the ragged ``/materials`` group of ``seb.nc.inp``."""
        rows = np.atleast_2d(np.asarray(rows, dtype=np.float64))
        expected_cols = 6 + 4 * k + 1
        if rows.shape[1] != expected_cols:
            raise ValueError(
                f"factypes array has {rows.shape[1]} columns, expected {expected_cols} "
                f"for {k} thermal layers"
            )
        nmat = rows.shape[0]
        mat_ids = np.ascontiguousarray(np.rint(rows[:, 0]), dtype=np.int32)
        names = [_DEFAULT_MATERIAL_NAMES.get(int(mid), f"type_{int(mid)}") for mid in mat_ids]
        nlayers = np.full(nmat, k, dtype=np.int32)
        matlyr_offset = np.arange(nmat + 1, dtype=np.int32) * np.int32(k)
        matnode_offset = np.arange(nmat + 1, dtype=np.int32) * np.int32(k + 1)

        v = lambda vid: var_name("seb", "materials", vid)  # noqa: E731
        return {
            v("material_id"): mat_ids,
            v("material_name"): pack_names(names),
            v("faclGR"): np.ascontiguousarray(np.rint(rows[:, 1]), dtype=np.int32),
            v("facz0"): np.ascontiguousarray(rows[:, 2], dtype=np.float64),
            v("facz0h"): np.ascontiguousarray(rows[:, 3], dtype=np.float64),
            v("facalb"): np.ascontiguousarray(rows[:, 4], dtype=np.float64),
            v("facem"): np.ascontiguousarray(rows[:, 5], dtype=np.float64),
            v("nlayers"): nlayers,
            v("matlyr_offset"): matlyr_offset,
            v("matnode_offset"): matnode_offset,
            v("facd"): np.ascontiguousarray(rows[:, 6:6 + k].reshape(-1), dtype=np.float64),
            v("faccp"): np.ascontiguousarray(rows[:, 6 + k:6 + 2 * k].reshape(-1), dtype=np.float64),
            v("faclam"): np.ascontiguousarray(rows[:, 6 + 2 * k:6 + 3 * k].reshape(-1), dtype=np.float64),
            v("fackappa"): np.ascontiguousarray(rows[:, 6 + 3 * k:6 + 4 * k + 1].reshape(-1), dtype=np.float64),
        }

    def write_factypes(self) -> None:
        """Write material definitions into ``/materials`` of ``seb.nc.inp`` at full precision."""
        sim = self._require_sim()
        if not hasattr(sim, "factypes") or (isinstance(sim.factypes, dict) and not sim.factypes):
            self.generate_factypes()
        rows = np.atleast_2d(np.asarray(sim.factypes, dtype=np.float64))
        if rows.shape[1] >= 11 and (rows.shape[1] - 7) % 4 == 0:
            k = (rows.shape[1] - 7) // 4
        else:
            k = int(getattr(sim, "nfaclyrs", 3))
        materials = self._build_materials_group(rows, k)
        _netcdf_io.write(sim, "seb", {group_path("seb", "materials"): materials})
        sim._lffactypes = False

    # ------------------------------------------------------------------ #
    # Facet-size uniformisation
    # ------------------------------------------------------------------ #

    @staticmethod
    def _uniform_names(stl_file: str, types_path: str | None) -> Dict[str, str]:
        """Output file names derived from the input STL (and types file) names."""
        stl = Path(stl_file)
        stem = f"{stl.stem}_uniform"
        names = {
            "stl": f"{stem}{stl.suffix or '.stl'}",
            "sidecar": f"{stem}.json",
            "facemap": f"{stem}_facemap.txt",
        }
        if types_path:
            tp = Path(types_path)
            names["types"] = f"{tp.stem}_uniform{tp.suffix or '.txt'}"
        return names

    @staticmethod
    def _file_digest(path: Path) -> str:
        digest = hashlib.sha256()
        with path.open("rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                digest.update(chunk)
        return digest.hexdigest()

    def _uniform_settings(self) -> Dict[str, Any]:
        return {
            "facet_target_edge": float(self.facet_target_edge),
            "facet_size_band": float(self.facet_size_band),
            "facet_allow_split": bool(self.facet_allow_split),
            "facet_allow_merge": bool(self.facet_allow_merge),
        }

    def _resolve_types_path(self, sim) -> Path | None:
        if not self.read_types:
            return None
        if not str(self.types_path).strip():
            raise ValueError("types_path must be specified if read_types is true in namoptions")
        types_path = Path(self.types_path)
        if not types_path.is_absolute():
            types_path = Path(sim.path) / types_path
        if not types_path.is_file():
            raise FileNotFoundError(f"Missing types file: {types_path}")
        return types_path

    def uniformize_facets(self) -> None:
        """Make the STL facet sizes uniform and continue from the new STL.

        Runs :func:`udgeom.uniformize_facets` on ``stl_file`` (splitting facets
        above the accepted size band and merging coplanar facets of the same
        type below it), writes ``<stem>_uniform.stl``, the matching facet-type
        file when ``read_types`` is set, an old-to-new face map and a JSON
        sidecar recording the source and the settings. ``stl_file`` (and
        ``types_path``) are then pointed at the new files, in memory and in
        ``namoptions``, and the geometry is reloaded, so every later step (IBM,
        facets.inp, view factors, shortwave, SEB) works on the uniform mesh.
        The original STL is never modified.

        Reruns are safe: a ``stl_file`` that is itself a uniformised geometry
        made with the current settings is accepted as is; an existing
        ``<stem>_uniform.stl`` is reused when its sidecar matches the source
        file and the settings, and refused otherwise (uDALES never overwrites
        existing inputs; delete or rename the file to regenerate it).
        """
        from udgeom import FacetCountError, uniformize_facets

        sim = self._require_sim()
        case = Path(sim.path)
        stl_name = str(sim.stl_file)
        stl_path = case / stl_name
        if not stl_path.is_file():
            raise FileNotFoundError(f"STL file not found: {stl_path}")
        settings = self._uniform_settings()
        types_path = self._resolve_types_path(sim)

        # Is stl_file already a product of this step?
        own_sidecar = case / f"{Path(stl_name).stem}.json"
        if own_sidecar.is_file():
            meta = json.loads(own_sidecar.read_text(encoding="ascii"))
            if meta.get("tool") == "udgeom.uniformize_facets" and meta.get("outputs", {}).get("stl") == stl_name:
                if meta.get("settings") == settings:
                    logger.info(
                        "[ibm] %s is already a uniformised geometry (made from %s); nothing to do",
                        stl_name, meta.get("source", {}).get("stl"),
                    )
                    return
                raise ValueError(
                    f"{stl_name} is a uniformised geometry made from {meta.get('source', {}).get('stl')} "
                    f"with settings {meta.get('settings')}, but the current settings are {settings}. "
                    f"Set stl_file back to the source STL and delete {stl_name} (and {own_sidecar.name}) "
                    "to regenerate it with the new settings."
                )

        names = self._uniform_names(stl_name, str(types_path.name) if types_path is not None else None)
        out_stl = case / names["stl"]
        sidecar = case / names["sidecar"]
        source_meta = {"stl": stl_name, "sha256": self._file_digest(stl_path)}
        if types_path is not None:
            source_meta["types"] = str(self.types_path)
            source_meta["types_sha256"] = self._file_digest(types_path)

        if out_stl.exists():
            meta = json.loads(sidecar.read_text(encoding="ascii")) if sidecar.is_file() else None
            reusable = (
                meta is not None
                and meta.get("source") == source_meta
                and meta.get("settings") == settings
                and ("types" not in names or (case / names["types"]).is_file())
            )
            if not reusable:
                raise FileExistsError(
                    f"{out_stl} already exists but was not made from {stl_name} with the current "
                    f"settings (or its sidecar {sidecar.name} is missing). uDALES does not overwrite "
                    "existing inputs: delete or rename it to regenerate."
                )
            logger.info("[ibm] reusing existing uniformised geometry %s", out_stl.name)
        else:
            face_types = None
            if types_path is not None:
                face_types = self._load_facet_types(types_path, len(sim.geom.stl.faces))
            n_in = len(sim.geom.stl.faces)
            max_faces = int(self.facet_count_max) if int(self.facet_count_max) > 0 else 4 * n_in
            try:
                result = uniformize_facets(
                    sim.geom.stl,
                    face_types=face_types,
                    target_edge=float(self.facet_target_edge) if float(self.facet_target_edge) > 0 else None,
                    size_band=float(self.facet_size_band),
                    allow_split=bool(self.facet_allow_split),
                    allow_merge=bool(self.facet_allow_merge),
                    max_faces=max_faces,
                    workers=int(self.nompthreads),
                )
            except FacetCountError as exc:
                raise FacetCountError(
                    f"{exc} (namoptions: facet_target_edge, facet_count_max)"
                ) from exc
            logger.info("[ibm] %s", result.summary())
            result.mesh.export(str(out_stl))
            if face_types is not None:
                with (case / names["types"]).open("w", encoding="ascii", newline="\n") as f:
                    f.write("# facet types of %s, in face order\n" % names["stl"])
                    for value in result.face_types:
                        f.write(f"{int(value)}\n")
            with (case / names["facemap"]).open("w", encoding="ascii", newline="\n") as f:
                f.write(f"# source face index (1-based, in {stl_name}) of every face of {names['stl']}\n")
                for value in result.face_map:
                    f.write(f"{int(value) + 1}\n")
            meta = {
                "tool": "udgeom.uniformize_facets",
                "source": source_meta,
                "settings": settings,
                "outputs": {k: v for k, v in names.items() if k != "sidecar"},
                "report": {k: v for k, v in result.report.items() if not isinstance(v, list)},
            }
            sidecar.write_text(json.dumps(meta, indent=2) + "\n", encoding="ascii")

        # Continue from the uniform geometry: in memory, in namoptions, and reload.
        self.stl_file = names["stl"]
        self.save_param("stl_file", names["stl"])
        if types_path is not None:
            self.types_path = names["types"]
            self.save_param("types_path", names["types"])
        sim._load_geometry()

    def write_facets(self) -> None:
        """Write facet types and outward normals into ``/facets`` of ``geometry.nc.inp``.

        An existing ``/facets`` group in a current ``geometry.nc.inp`` is treated as
        authored input and is NOT overwritten (mirrors ``seb.nc.inp /materials``
        protection), so hand-assigned materials are never destroyed by a re-run. Its
        facet types are loaded so downstream steps still see the correct state. Delete
        ``geometry.nc.inp`` to force regeneration.
        """
        sim = self._require_sim()
        stl = sim.geom.stl
        geom_path = Path(sim.path) / file_name("geometry", sim.expnr)
        g_facets = group_path("geometry", "facets")
        v_facets = var_name("geometry", "facets", "facets")
        v_facnorm = var_name("geometry", "facets", "facnorm")

        if geom_path.is_file():
            geom_existing, why = _netcdf_io.existing(sim, "geometry")
            if geom_existing is None:
                raise ValueError(
                    f"{geom_path.name}: {why}; delete {geom_path.name} or rerun the "
                    f"preprocessing (UDPrep.run_all) to rebuild it"
                )
            if g_facets in geom_existing:
                self._warn_not_overwriting(geom_path)
                sim.facet_types = np.atleast_1d(
                    np.asarray(geom_existing[g_facets][v_facets], dtype=int)
                ).reshape(-1)
                if len(sim.facet_types) != len(stl.faces):
                    raise ValueError(
                        f"{geom_path} has {len(sim.facet_types)} facets but the geometry "
                        f"{sim.stl_file} has {len(stl.faces)} faces; it was written for a "
                        f"different STL. Delete {geom_path.name} to regenerate it."
                    )
                sim.nfcts = len(stl.faces)
                return

        if self.read_types:
            if not str(self.types_path).strip():
                raise ValueError("types_path must be specified if read_types is true in namoptions")
            types_path = Path(self.types_path)
            if not types_path.is_absolute():
                types_path = Path(sim.path) / types_path
            if not types_path.is_file():
                raise FileNotFoundError(f"Missing types file: {types_path}")
            facet_types = self._load_facet_types(types_path, len(stl.faces))
        else:
            facet_types = np.ones(len(stl.faces), dtype=int)

        facets_arr = np.ascontiguousarray(facet_types, dtype=np.int32).reshape(-1)
        facnorm_arr = np.ascontiguousarray(stl.face_normals, dtype=np.float64)
        _netcdf_io.merge_group_vars(
            sim,
            "geometry",
            g_facets,
            {v_facets: facets_arr, v_facnorm: facnorm_arr},
        )
        sim.nfcts = len(stl.faces)
        sim.facet_types = facets_arr.astype(int)
        sim._lffacets = False

    @staticmethod
    def _load_facet_types(types_path: Path, expected_count: int) -> np.ndarray:
        attempts: list[str] = []
        for skiprows in (0, 1):
            try:
                loaded = np.loadtxt(types_path, skiprows=skiprows)
            except ValueError as exc:
                attempts.append(f"skiprows={skiprows}: {exc}")
                continue
            values = np.atleast_1d(np.asarray(loaded, dtype=int)).reshape(-1)
            if len(values) == expected_count:
                return values
            attempts.append(f"skiprows={skiprows}: found {len(values)} value(s)")
        detail = "; ".join(attempts)
        raise ValueError(
            f"Facet type file {types_path} does not contain the expected "
            f"{expected_count} facet type value(s). Tried headerless and one-line-header reads: {detail}"
        )

    def write_facets_unused(self) -> None:
        """Write facets_unused.<expnr> for facets without c-grid facet sections."""
        sim = self._require_sim()
        if not self.calculate_facet_sections_c:
            return

        if self.nfcts < 1:
            raise ValueError("Cannot write facets_unused without a positive facet count")

        # udales.nc.inp /ibm/c when it holds the sections, else facet_sections_c.txt
        try:
            facet_sections = np.asarray(sim._facsec_arrays("c")[0], dtype=float)
        except (FileNotFoundError, OSError) as exc:
            raise FileNotFoundError(
                f"Missing facet sections of the c grid: neither {file_name('udales', sim.expnr)} "
                f"{group_path('udales', 'ibm_c')} nor facet_sections_c.txt in {sim.path}") from exc

        if facet_sections.size == 0:
            facets_used = np.array([], dtype=int)
        else:
            facet_sections = np.atleast_2d(facet_sections)
            facets_used = np.unique(facet_sections[:, 0].astype(int))

        facets_unused = np.setdiff1d(np.arange(1, self.nfcts + 1, dtype=int), facets_used)
        out_path = Path(sim.path) / f"facets_unused.{sim.expnr}"
        with out_path.open("w", encoding="ascii", newline="\n") as f:
            if facets_unused.size:
                for facet in facets_unused:
                    f.write(f"{int(facet)}\n")

    def write_facetarea(self) -> None:
        """Write facet areas into ``/facets/faca`` of ``geometry.nc.inp`` at full precision."""
        sim = self._require_sim()
        areas = np.ascontiguousarray(sim.geom.stl.area_faces, dtype=np.float64).reshape(-1)
        _netcdf_io.merge_group_vars(
            sim,
            "geometry",
            group_path("geometry", "facets"),
            {var_name("geometry", "facets", "faca"): areas},
        )
        sim._lffacetarea = False

    # def compute_boundary_cells(self) -> None:
    #     """Compute fluid/solid boundary points (IBM getBoundaryCells)."""

    # def match_facets_to_cells(self) -> None:
    #     """Match facets to fluid cells (IBM matchFacetsToCells)."""

    # def classify_solid_points(self) -> None:
    #     """Classify solid points using inpolyhedron/in_mypoly methods."""

    # def compute_facet_sections(self) -> None:
    #     """Compute facet sections for u/v/w/c grids."""

    # def compute_fluid_boundary(self) -> None:
    #     """Compute fluid boundary locations for IBM grids."""

    def _check_source_grid(self, path: Path, attrs: Dict[str, Any], kind: str) -> None:
        """Verify that a source NetCDF file's grid signature matches the target case."""
        sim = self._require_sim()
        cfg = writer.config_from_sim(sim)
        want = build_signature(cfg, sim.path, kind)
        grid = {k: v for k, v in want.items()
                if k in ("sig_itot", "sig_jtot", "sig_ktot", "sig_xlen", "sig_ylen")}
        bad = compare_signature(attrs, grid)
        if bad:
            raise ValueError(f"{path}: its grid does not match the case ({'; '.join(bad)}); "
                             f"geom_path must hold the IBM outputs of the same grid")

    def _source_ibm_groups(self, geom_path: Path):
        """The ``/ibm/<x>`` groups of the source case: its NetCDF file, else its legacy text."""
        sim = self._require_sim()
        stem = FILES["udales"].stem
        ibm_paths = {group_path("udales", f"ibm_{x}") for x in "uvwc"}
        candidates = sorted(geom_path.glob(f"{stem}.nc.inp.*"))
        own = geom_path / file_name("udales", sim.expnr)
        if own in candidates:
            candidates = [own]
        for path in candidates:
            _, data, attrs = read_input_file(path)
            groups = {g: v for g, v in data.items() if g in ibm_paths}
            if not groups:
                continue
            # the grid must be the target's; a geometry file renamed in the copy or an unknown
            # digest is not a difference (compare_signature is lenient about the digests)
            self._check_source_grid(path, attrs, "udales")
            return groups
        # legacy text
        dims = (int(sim.itot), int(sim.jtot), int(sim.ktot))
        found = [x for x in "uvwc" if (geom_path / f"solid_{x}.txt").is_file()]
        if not found:
            raise FileNotFoundError(
                f"No files matching 'solid_*' or {stem}.nc.inp.* with "
                f"{group_path('udales', 'ibm')} found in {geom_path}"
            )
        groups = {}
        for x in found:
            g_ibm = group_path("udales", f"ibm_{x}")
            fb, fs = geom_path / f"fluid_boundary_{x}.txt", geom_path / f"facet_sections_{x}.txt"
            if not fb.is_file():
                raise FileNotFoundError(f"No files matching 'fluid_boundary_{x}.txt' found in {geom_path}")
            solid, bnd = legacy.read_ijk(geom_path / f"solid_{x}.txt"), legacy.read_ijk(fb)
            for name, pts in (("solid", solid), ("fluid_boundary", bnd)):
                if pts.size and (pts.min() < 1 or any(pts[:, m].max() > dims[m] for m in range(3))):
                    raise ValueError(f"{geom_path}/{name}_{x}.txt: indices outside the grid "
                                     f"{dims} of the case")
            if fs.is_file():
                fsec = legacy.read_facet_sections(fs)
                groups[g_ibm] = ibm_group(solid, bnd, (
                    fsec["secfacids"], fsec["secareas"], fsec["secbndptids"], fsec["bnddst"]))
            else:
                logger.info("%s has no facet_sections_%s.txt: copying only solid_%s.txt; "
                            "fluid_boundary_%s.txt is dropped (the NetCDF %s holds the "
                            "boundary points only together with the sections)", geom_path, x, x, x, g_ibm)
                groups[g_ibm] = ibm_group(solid)
        return groups

    def _source_geometry_facets(self, geom_path: Path) -> Dict[str, np.ndarray]:
        """The ``/facets`` group of the source case: its ``geometry.nc.inp``, else legacy text."""
        sim = self._require_sim()
        stem = FILES["geometry"].stem
        g_facets = group_path("geometry", "facets")
        v_facets = var_name("geometry", "facets", "facets")
        v_facnorm = var_name("geometry", "facets", "facnorm")
        v_faca = var_name("geometry", "facets", "faca")

        candidates = sorted(geom_path.glob(f"{stem}.nc.inp.*"))
        own = geom_path / file_name("geometry", sim.expnr)
        if own in candidates:
            candidates = [own]
        for path in candidates:
            _, data, attrs = read_input_file(path)
            if g_facets not in data:
                continue
            self._check_source_grid(path, attrs, "geometry")
            return dict(data[g_facets])

        # legacy text fallback
        facets_sources = sorted(geom_path.glob("facets.inp.*"))
        area_sources = sorted(geom_path.glob("facetarea.inp.*"))
        if not facets_sources:
            raise FileNotFoundError(
                f"No files matching '{stem}.nc.inp.*' or 'facets.inp.*' found in {geom_path}"
            )
        raw = np.loadtxt(facets_sources[0], skiprows=1, ndmin=2)
        if raw.shape[1] < 4:
            raise ValueError(f"Unexpected column count {raw.shape[1]} in {facets_sources[0]}")
        group = {
            v_facets: np.ascontiguousarray(np.rint(raw[:, 0]), dtype=np.int32),
            v_facnorm: np.ascontiguousarray(raw[:, 1:4], dtype=np.float64),
        }
        if area_sources:
            group[v_faca] = np.ascontiguousarray(
                np.loadtxt(area_sources[0], skiprows=1, ndmin=1), dtype=np.float64
            )
        return group

    def _source_seb_materials(self, geom_path: Path) -> Dict[str, np.ndarray]:
        """The ``/materials`` group of the source case: its ``seb.nc.inp``, else legacy text."""
        sim = self._require_sim()
        stem = FILES["seb"].stem
        g_materials = group_path("seb", "materials")

        candidates = sorted(geom_path.glob(f"{stem}.nc.inp.*"))
        own = geom_path / file_name("seb", sim.expnr)
        if own in candidates:
            candidates = [own]
        for path in candidates:
            _, data, attrs = read_input_file(path)
            if g_materials not in data:
                continue
            self._check_source_grid(path, attrs, "seb")
            return dict(data[g_materials])

        # legacy text fallback
        factypes_sources = sorted(geom_path.glob("factypes.inp.*"))
        if not factypes_sources:
            raise FileNotFoundError(
                f"No files matching '{stem}.nc.inp.*' or 'factypes.inp.*' found in {geom_path}"
            )
        raw = np.loadtxt(factypes_sources[0], skiprows=3, ndmin=2)
        if raw.shape[1] < 11 or (raw.shape[1] - 7) % 4 != 0:
            raise ValueError(f"Unexpected column count {raw.shape[1]} in {factypes_sources[0]}")
        k = (raw.shape[1] - 7) // 4
        return self._build_materials_group(raw, k)

    def copy_geom_outputs(self) -> None:
        sim = self._require_sim()
        if not self.geom_path:
            raise ValueError("Need to specify geom_path when gen_geom is false")
        geom_path = Path(self.geom_path)
        if not geom_path.is_absolute():
            geom_path = Path(sim.path) / geom_path
        groups = self._source_ibm_groups(geom_path)
        needed = []
        if self.calculate_facet_sections_uvw:
            needed += ["u", "v", "w"]
        if self.calculate_facet_sections_c:
            needed.append("c")
        for x in needed:
            g_ibm = group_path("udales", f"ibm_{x}")
            v_sec = var_name("udales", f"ibm_{x}", "sections")
            if v_sec not in groups.get(g_ibm, {}):
                raise FileNotFoundError(f"No facet sections of the {x} grid found in {geom_path}")
        _netcdf_io.write(sim, "udales", groups)
        if self.calculate_facet_sections_c:
            unused_sources = sorted(geom_path.glob("facets_unused.*"))
            if unused_sources:
                shutil.copy2(unused_sources[0], Path(sim.path) / f"facets_unused.{sim.expnr}")

        g_facets = group_path("geometry", "facets")
        v_facets = var_name("geometry", "facets", "facets")
        facets_group = self._source_geometry_facets(geom_path)
        _netcdf_io.write(sim, "geometry", {g_facets: facets_group})
        sim.facet_types = np.asarray(facets_group[v_facets], dtype=int).reshape(-1)
        sim.nfcts = len(sim.facet_types)
        sim._lffacets = False
        sim._lffacetarea = False

        g_materials = group_path("seb", "materials")
        materials_group = self._source_seb_materials(geom_path)
        _netcdf_io.write(sim, "seb", {g_materials: materials_group})
        sim._lffactypes = False

        self._update_counts_from_existing_outputs()
        self._reload_ibm_outputs()   # later stages (radiation) read sim.S* / sim.facsec

    def _refuse_stale_file(self) -> None:
        """Raise before the (long) Fortran run when udales/geometry/seb NetCDF inputs are stale."""
        sim = self._require_sim()
        for kind in ("udales", "geometry", "seb"):
            path = Path(sim.path) / file_name(kind, sim.expnr)
            if path.is_file():
                groups, why = _netcdf_io.existing(sim, kind)
                if groups is None:
                    raise ValueError(f"{path.name}: {why}; delete {path.name} or rerun the "
                                     f"preprocessing (UDPrep.run_all) to rebuild it")

    def run_ibm(self, backend: str = "f2py") -> None:
        sim = self._require_sim()
        self._refuse_stale_file()
        backend_key = backend.strip().lower()
        if backend_key == "f2py":
            counts = self._run_ibm_via_f2py()
            self._update_counts(counts)
        elif backend_key in {"legacy", "exe", "fortran_exe"}:
            self._write_ibm_input_files()
            self._run_ibm_via_legacy()
            self._update_counts_from_info_fort()
            self._write_ibm_from_text()
            # These generically-named intermediates are produced only by the
            # legacy path (_write_ibm_input_files / the legacy executable), so
            # only clean them up there. Deleting them unconditionally would
            # clobber unrelated user files of the same name on the f2py path,
            # which never creates them (P23).
            # The 12 solid_/fluid_boundary_/facet_sections_ text files hold what
            # _write_ibm_from_text has just put into /ibm of udales.nc.inp; left behind
            # they would be a second, stale-prone copy next to it.
            for name in (
                "inmypoly_inp_info.txt",
                "faces.txt",
                "vertices.txt",
                "zfgrid.txt",
                "zhgrid.txt",
                "info_fort.txt",
                *(f"{stem}_{x}.txt" for stem in ("solid", "fluid_boundary", "facet_sections")
                  for x in "uvwc"),
            ):
                path = Path(sim.path) / name
                if path.exists():
                    path.unlink()
        else:
            raise ValueError(f"Unknown IBM backend: {backend}")
        self._reload_ibm_outputs()

    def _reload_ibm_outputs(self) -> None:
        """Reload the solid masks and facet sections just written by ``run_ibm``.

        ``UDBase`` loads ``S{u,v,w,c}`` and ``facsec`` once at construction. On a
        first-ever preprocessing run those files do not yet exist, so ``sim``
        holds empty masks/sections. ``run_ibm`` writes the real ``solid_*.txt``
        and ``facet_sections_*.txt`` files but does not refresh ``sim``; the
        downstream radiation step would then trace an empty solid volume or raise
        "Facet sections not available". Re-invoke the existing UDBase loaders so
        the fresh outputs are in memory, for both backends and for callers that
        invoke ``prep.ibm.run_ibm()`` directly.
        """
        sim = self._require_sim()
        sim._load_solid_masks()
        sim._load_facet_sections()

    def _run_ibm_via_f2py(self, write_text: bool = False) -> np.ndarray:
        """Run the f2py IBM module; write ``/ibm/{u,v,w,c}`` of udales.nc.inp; return the counts.

        ``write_text`` also makes the Fortran write the legacy solid_/fluid_boundary_/
        facet_sections_ text files (for comparison; the stages never need them).
        """
        try:
            from . import ibm_preproc_f2py as _ibm_mod
        except ImportError as exc:
            raise RuntimeError(
                "ibm_preproc_f2py module not available; build it with "
                "tools/build_preprocessing.sh."
            ) from exc

        self._require_current_f2py(_ibm_mod)
        sim = self._require_sim()
        stl = sim.geom.stl
        vertices = self._as_fortran_real_input(stl.vertices)
        facets = np.asfortranarray(np.asarray(stl.faces, dtype=np.int32) + 1)
        incenters = self._as_fortran_real_input(sim.geom.face_incenters)
        facenormals = self._as_fortran_real_input(sim.geom.face_normals)
        zt = self._as_fortran_real_input(np.asarray(sim.zt).reshape(-1)[: int(sim.ktot)])
        zm = self._as_fortran_real_input(np.asarray(sim.zm).reshape(-1)[: int(sim.ktot)])
        ray_dir_u = self._as_fortran_real_input(self._ray_direction("ray_dir_u"))
        ray_dir_v = self._as_fortran_real_input(self._ray_direction("ray_dir_v"))
        ray_dir_w = self._as_fortran_real_input(self._ray_direction("ray_dir_w"))
        ray_dir_c = self._as_fortran_real_input(self._ray_direction("ray_dir_c"))

        with self._pushd(Path(sim.path)):
            counts = _ibm_mod.run_ibm_preproc_f2py(
                vertices,
                facets,
                incenters,
                facenormals,
                self._as_fortran_real_scalar(sim.dx),
                self._as_fortran_real_scalar(sim.dy),
                sim.itot,
                sim.jtot,
                zt,
                zm,
                ray_dir_u,
                ray_dir_v,
                ray_dir_w,
                ray_dir_c,
                self.stl_ground,
                self.diag_neighbs,
                sim.BCxm == 1,
                sim.BCym == 1,
                self.nompthreads,
                self._as_fortran_real_scalar(self.ibmtol),
                write_text=bool(write_text),
            )
        counts = np.asarray(counts, dtype=int).reshape(-1)
        groups = self._collect_f2py_groups(_ibm_mod)
        _netcdf_io.write(sim, "udales", groups)
        return counts

    _REBUILD = "rebuild the preprocessing extension with tools/build_preprocessing.sh"

    @classmethod
    def _require_current_f2py(cls, mod) -> None:
        """Raise ``RuntimeError`` telling the user to rebuild when ``mod`` predates #437.

        An old ``ibm_preproc_f2py`` .so has no ``ibm_preproc_mod`` (the result arrays) and its
        ``run_ibm_preproc_f2py`` lacks the ``write_text`` keyword; calling it would end in an
        opaque f2py ``TypeError`` or ``AttributeError``.
        """
        func = getattr(mod, "run_ibm_preproc_f2py", None)
        if (not hasattr(mod, "ibm_preproc_mod") or func is None
                or "write_text" not in (getattr(func, "__doc__", None) or "")):
            raise RuntimeError(f"the compiled ibm_preproc_f2py module is stale (it predates the "
                               f"NetCDF inputs: no ibm_preproc_mod result arrays / write_text "
                               f"keyword); {cls._REBUILD}")

    @staticmethod
    def _collect_f2py_groups(mod) -> Dict[str, Dict[str, np.ndarray]]:
        """Copy the module's result arrays into ``/ibm/<x>`` groups, then free them.

        The arrays are views of Fortran module memory; an unallocated one arrives as ``None``.
        Areas and distances are kept at full float64 precision.
        """
        m = mod.ibm_preproc_mod

        def ints(name, cols):
            a = getattr(m, name)
            shape = (0, cols) if cols else (0,)
            return np.zeros(shape, np.int32) if a is None else np.array(a, dtype=np.int32, order="C")

        def reals(name):
            a = getattr(m, name)
            return np.zeros(0) if a is None else np.array(a, dtype=np.float64)

        try:
            groups = {}
            for x in "uvwc":
                areas = reals(f"out_secareas_{x}")
                dist = reals(f"out_bnddst_{x}")
                groups[group_path("udales", f"ibm_{x}")] = ibm_group(
                    ints(f"out_solid_{x}", 3), ints(f"out_fluid_boundary_{x}", 3),
                    (ints(f"out_secfacids_{x}", 0), areas, ints(f"out_secbndptids_{x}", 0), dist))
        finally:
            m.free_ibm_outputs()
        return groups

    def _write_ibm_from_text(self) -> None:
        """Legacy executable backend: read the text it wrote; update only ``/ibm/*`` of the file."""
        sim = self._require_sim()
        cfg = writer.config_from_sim(sim)
        groups, _ = _build_ibm(Path(sim.path), cfg, use_counts=False)
        if not groups:
            raise FileNotFoundError(f"The legacy IBM preprocessor wrote no solid_*.txt in {sim.path}")
        _netcdf_io.write(sim, "udales", groups)

    @staticmethod
    def _as_fortran_real_input(values: Any) -> np.ndarray:
        # The f2py module is built with -fdefault-real-8 (see tools/preprocessing),
        # so Fortran "real" is float64. Values are rounded to 10 decimals as the
        # old text-file path did (Python wrote %.10f).
        return np.asfortranarray(np.round(np.asarray(values, dtype=np.float64), 10))

    @staticmethod
    def _as_fortran_real_scalar(value: Any) -> float:
        return float(round(float(value), 10))

    def _ray_direction(self, name: str) -> np.ndarray:
        value = getattr(self, name)
        if isinstance(value, str):
            text = value.strip().strip("[]()")
            parts = [part.strip() for part in text.split(",") if part.strip()]
            if len(parts) == 1:
                parts = [part for part in text.split() if part]
            try:
                ray = np.asarray([float(part) for part in parts], dtype=np.float64)
            except ValueError as exc:
                raise ValueError(f"{name} must contain three numeric values") from exc
        else:
            ray = np.asarray(value, dtype=np.float64).reshape(-1)

        if ray.size != 3:
            raise ValueError(f"{name} must contain exactly three values, got {ray.size}")
        if not np.all(np.isfinite(ray)):
            raise ValueError(f"{name} must contain finite numeric values")
        if np.linalg.norm(ray) == 0.0:
            raise ValueError(f"{name} must be a non-zero vector")
        return ray

    def _run_ibm_via_legacy(self) -> None:
        sim = self._require_sim()
        exe = self._resolve_ibm_preprocessor()
        subprocess.run(
            [str(exe)],
            check=True,
            cwd=Path(sim.path),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )

    def _resolve_ibm_preprocessor(self) -> Path:
        if PREBUILT_IBM_EXE.exists():
            return PREBUILT_IBM_EXE

        compiler = shutil.which("gfortran")
        if compiler is None:
            raise RuntimeError(
                "gfortran is required for the legacy IBM preprocessor, or build "
                "tools/preprocessing/build/bin/IBM_preproc with tools/build_preprocessing.sh."
            )

        build_dir = Path(self._require_sim().path) / ".ibm_build"
        build_dir.mkdir(parents=True, exist_ok=True)
        exe = build_dir / "IBM_preproc.exe"
        sources = [
            "in_mypoly_functions.f90",
            "boundaryMasking.f90",
            "matchFacetsCells.f90",
            "IBM_preproc_io.f90",
            "IBM_preproc_module.f90",
            "IBM_preproc_main.f90",
        ]
        cmd = [compiler, "-O3", "-fopenmp", "-fdefault-real-8", "-fdefault-double-8"]
        cmd.extend(str(IBM_FORTRAN_DIR / src) for src in sources)
        cmd.extend(["-o", str(exe)])
        subprocess.run(
            cmd,
            check=True,
            cwd=build_dir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        return exe

    @staticmethod
    @contextmanager
    def _pushd(path: Path):
        previous = Path.cwd()
        os.chdir(path)
        try:
            yield
        finally:
            os.chdir(previous)

    def _write_ibm_input_files(self) -> None:
        sim = self._require_sim()
        stl = sim.geom.stl
        path = Path(sim.path)
        with (path / "inmypoly_inp_info.txt").open("w", encoding="ascii", newline="\n") as f:
            f.write(f"{sim.dx:15.10f} {sim.dy:15.10f}\n")
            f.write(f"{sim.itot:5d} {sim.jtot:5d} {sim.ktot:5d}\n")
            f.write(f"{self.ibmtol:15.10f}\n")
            for name in ("ray_dir_u", "ray_dir_v", "ray_dir_w", "ray_dir_c"):
                ray = self._ray_direction(name)
                f.write(f"{ray[0]:15.10f} {ray[1]:15.10f} {ray[2]:15.10f}\n")
            f.write(f"{len(stl.vertices):8d} {len(stl.faces):8d}\n")
            f.write(f"{self.nompthreads:4d}\n")
            f.write(
                f"{int(self.stl_ground):d} "
                f"{int(self.diag_neighbs):d} "
                f"{int(sim.BCxm == 1):d} "
                f"{int(sim.BCym == 1):d}\n"
            )
        np.savetxt(path / "zhgrid.txt", sim.zm, fmt="%15.10f")
        np.savetxt(path / "zfgrid.txt", sim.zt, fmt="%15.10f")
        np.savetxt(path / "vertices.txt", np.asarray(stl.vertices, dtype=float), fmt="%15.10f %15.10f %15.10f")
        faces = np.asarray(stl.faces, dtype=int) + 1 # convert to 1-based indexing for Fortran
        incenters = np.asarray(sim.geom.face_incenters, dtype=float)
        facenormals = np.asarray(sim.geom.face_normals, dtype=float)
        face_rows = np.hstack(
            [faces, incenters, facenormals]
        )
        np.savetxt(
            path / "faces.txt",
            face_rows,
            fmt="%8d %8d %8d %15.10f %15.10f %15.10f %15.10f %15.10f %15.10f",
        )

    def _update_counts_from_info_fort(self) -> None:
        sim = self._require_sim()
        info = np.loadtxt(Path(sim.path) / "info_fort.txt", skiprows=1, dtype=int).reshape(-1)
        self._update_counts(info)

    def _update_counts(self, counts: np.ndarray) -> None:
        sim = self._require_sim()
        info = np.asarray(counts, dtype=int).reshape(-1)
        names = [
            "nfcts",
            "nsolpts_u",
            "nsolpts_v",
            "nsolpts_w",
            "nsolpts_c",
            "nbndpts_u",
            "nbndpts_v",
            "nbndpts_w",
            "nbndpts_c",
            "nfctsecs_u",
            "nfctsecs_v",
            "nfctsecs_w",
            "nfctsecs_c",
        ]
        if info.size != len(names):
            raise ValueError(f"Expected {len(names)} IBM counts, got {info.size}")
        for name, value in zip(names, info):
            # nfcts and the point/section counts are NetCDF dimensions (deprecated namelist keys)
            setattr(sim, name, int(value))

    def _update_counts_from_existing_outputs(self) -> None:
        """Set ``sim.nfcts`` and ``sim.n{solpts,bndpts,fctsecs}_<x>`` from the NetCDF dimensions."""
        sim = self._require_sim()
        geom_groups = _netcdf_io.existing(sim, "geometry")[0] or {}
        g_facets = group_path("geometry", "facets")
        v_facets = var_name("geometry", "facets", "facets")
        if g_facets in geom_groups and v_facets in geom_groups[g_facets]:
            setattr(sim, "nfcts", int(len(geom_groups[g_facets][v_facets])))
        elif sim.geom is not None and getattr(sim.geom, "stl", None) is not None:
            setattr(sim, "nfcts", int(len(sim.geom.stl.faces)))
        groups = _netcdf_io.existing(sim, "udales")[0] or {}
        for x in "uvwc":
            gid = f"ibm_{x}"
            g = groups.get(group_path("udales", gid), {})
            for key, vid in (("nsolpts", "solid"), ("nbndpts", "boundary"), ("nfctsecs", "sections")):
                vname = var_name("udales", gid, vid)
                setattr(sim, f"{key}_{x}", int(len(g[vname])) if vname in g else 0)

    def _require_sim(self):
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        if self.geom is None and self.libm:
            raise ValueError("Geometry must be loaded for IBM preprocessing")
        return self.sim


SPEC = SectionSpec(name="ibm", fields=FIELDS, defaults=DEFAULTS, section_cls=IBMSection)
