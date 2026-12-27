"""Export uDALES STL geometry and time-averaged facet fields for Blender."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np
import trimesh
from netCDF4 import Dataset


def load_facet_pressure(
    fac_nc_path: Path,
    *,
    time_slice: slice | int | None = None,
    variable: str = "pres",
) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    """Read time-averaged facet pressure (and optional pressure fluctuation) from fac.<expnr>.nc.

    Returns (pres, pres_flc) as 1D float32 arrays of length nfcts. If multiple
    averaging windows exist and time_slice is None, averages across all records.
    """
    with Dataset(fac_nc_path, "r") as ds:
        ds.set_auto_mask(False)
        if variable not in ds.variables:
            raise KeyError(
                f"Variable {variable!r} not found in {fac_nc_path} "
                f"(available: {sorted(ds.variables.keys())})"
            )
        raw = np.asarray(ds.variables[variable][:], dtype=np.float64)
        # NetCDF layout is typically (time, nfcts) or (nfcts, time)
        if raw.ndim == 2:
            if time_slice is None:
                pres = np.nanmean(raw, axis=0)
            elif isinstance(time_slice, int):
                pres = raw[time_slice]
            else:
                pres = np.nanmean(raw[time_slice], axis=0)
        elif raw.ndim == 1:
            pres = raw
        else:
            raise ValueError(f"Unexpected shape {raw.shape} for {variable} in {fac_nc_path}")

        pres_flc = None
        if "pres_flc" in ds.variables:
            flc_raw = np.asarray(ds.variables["pres_flc"][:], dtype=np.float64)
            if flc_raw.ndim == 2:
                pres_flc = (
                    flc_raw[time_slice]
                    if isinstance(time_slice, int)
                    else np.nanmean(flc_raw if time_slice is None else flc_raw[time_slice], axis=0)
                )
            elif flc_raw.ndim == 1:
                pres_flc = flc_raw

    return np.nan_to_num(pres, nan=0.0).astype(np.float32), (
        np.nan_to_num(pres_flc, nan=0.0).astype(np.float32) if pres_flc is not None else None
    )


def load_facet_types(facets_inp_path: Path) -> np.ndarray:
    """Read wall type IDs (column 0) from facets.inp.<expnr>."""
    types = []
    with facets_inp_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            types.append(int(float(s.split()[0])))
    return np.asarray(types, dtype=np.int32)


def _compute_corner_smooth_pressure(
    mesh: trimesh.Trimesh,
    face_vals: np.ndarray,
    max_angle_deg: float = 40.0,
) -> np.ndarray:
    """Interpolate per-face pressure to face-corners (Blender CORNER domain).

    Welds coincident vertices (1e-4 m) and computes an area-weighted average over
    incident faces whose normal is within `max_angle_deg` of the target face normal.
    This eliminates visible triangulation on walls and roofs while keeping sharp 90 deg
    architectural edges crisp (no pressure bleeding across corners).
    """
    V = np.asarray(mesh.vertices, dtype=np.float64)
    F = np.asarray(mesh.faces, dtype=np.int64)
    n_faces = len(F)
    if n_faces == 0:
        return np.zeros(0, dtype=np.float32)

    # Compute face normals and areas
    v0, v1, v2 = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    cross = np.cross(v1 - v0, v2 - v0)
    norms = np.linalg.norm(cross, axis=1)
    areas = np.maximum(0.5 * norms, 1e-12)
    normals = cross / np.maximum(norms[:, None], 1e-12)

    # Weld coincident vertices via quantized integer keys
    q = np.round(V * 1e4).astype(np.int64)
    _, inv = np.unique(q, axis=0, return_inverse=True)
    # Corner vertex IDs of shape (n_faces, 3)
    c_vid = inv[F]
    flat_vid = c_vid.ravel()
    flat_fid = np.repeat(np.arange(n_faces, dtype=np.int64), 3)

    # Group incident faces per welded vertex using argsort
    order = np.argsort(flat_vid, kind="mergesort")
    sorted_vid = flat_vid[order]
    sorted_fid = flat_fid[order]
    # Find run boundaries
    changes = np.flatnonzero(np.diff(sorted_vid)) + 1
    starts = np.concatenate(([0], changes))
    ends = np.concatenate((changes, [len(sorted_vid)]))

    cos_thresh = float(np.cos(np.radians(max_angle_deg)))
    out_corners = np.empty(len(flat_vid), dtype=np.float32)

    for s, e in zip(starts, ends):
        fids = sorted_fid[s:e]
        if len(fids) == 1:
            out_corners[order[s:e]] = face_vals[fids[0]]
            continue
        ns = normals[fids]          # (k, 3)
        ws = areas[fids]            # (k,)
        vs = face_vals[fids]        # (k,)
        # Pairwise normal dot product (k, k)
        dots = ns @ ns.T
        mask = (dots >= cos_thresh).astype(np.float64)
        w_mat = mask * ws[None, :]
        denom = np.maximum(w_mat.sum(axis=1), 1e-12)
        avg = (w_mat @ vs) / denom
        out_corners[order[s:e]] = avg.astype(np.float32)

    return out_corners


def _write_ply_with_face_color(mesh: trimesh.Trimesh, norm_vals: np.ndarray, out_path: Path) -> None:
    """Write a binary PLY with unshared triangle vertices carrying pressure_norm in RGB."""
    V = np.asarray(mesh.vertices, dtype=np.float32)
    F = np.asarray(mesh.faces, dtype=np.int32)
    # Build an unshared-vertex mesh so each face has crisp, unblended attribute color
    tri_verts = V[F].reshape(-1, 3)
    tri_faces = np.arange(len(tri_verts), dtype=np.int32).reshape(-1, 3)
    v_norm = np.repeat(np.clip(norm_vals, 0.0, 1.0), 3)
    # Grayscale encode pressure_norm in vertex color for standalone PLY previewers
    gray = np.round(v_norm * 255.0).astype(np.uint8)
    colors = np.stack([gray, gray, gray, np.full_like(gray, 255)], axis=-1)
    out = trimesh.Trimesh(vertices=tri_verts, faces=tri_faces, vertex_colors=colors, process=False)
    out.export(out_path, file_type="ply")


def export_geometry(
    stl_path: Path,
    out_dir: Path,
    *,
    fac_nc_path: Optional[Path] = None,
    facets_inp_path: Optional[Path] = None,
    ground_z_tol: float = 1e-3,
    pressure_percentile: float = 98.0,
    pressure_time_slice: slice | int | None = None,
) -> Dict[str, Any]:
    """Split STL into buildings and ground PLY files and map facet pressure onto building faces.

    Preserves exact 1-to-1 STL triangle order (`process=False`) so facet indices
    from `facets.inp` and `fac.<expnr>.nc` align exactly with mesh faces.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    mesh = trimesh.load(stl_path, process=False)
    if not isinstance(mesh, trimesh.Trimesh):
        raise TypeError(f"Expected a single Trimesh from {stl_path}, got {type(mesh).__name__}")

    V = np.asarray(mesh.vertices, dtype=np.float64)
    F = np.asarray(mesh.faces, dtype=np.int64)
    n_facets = len(F)

    # Identify ground triangles (all 3 vertices at z <= ground_z_tol)
    is_ground = V[F, 2].max(axis=1) <= ground_z_tol
    is_building = ~is_ground

    pres_all = np.zeros(n_facets, dtype=np.float32)
    pres_flc_all = np.zeros(n_facets, dtype=np.float32)
    has_pressure = False
    if fac_nc_path is not None and fac_nc_path.is_file():
        pres_loaded, flc_loaded = load_facet_pressure(fac_nc_path, time_slice=pressure_time_slice)
        if len(pres_loaded) != n_facets:
            raise ValueError(
                f"Facet count mismatch: STL {stl_path.name} has {n_facets} faces "
                f"but {fac_nc_path.name} has {len(pres_loaded)} facets."
            )
        pres_all = pres_loaded
        if flc_loaded is not None and len(flc_loaded) == n_facets:
            pres_flc_all = flc_loaded
        has_pressure = True

    wall_types = np.ones(n_facets, dtype=np.int32)
    if facets_inp_path is not None and facets_inp_path.is_file():
        loaded_types = load_facet_types(facets_inp_path)
        if len(loaded_types) == n_facets:
            wall_types = loaded_types

    # Compute centered & robustly normalized pressure on building faces:
    # 0.5 = median/neutral, 1.0 = +p_scale (windward stagnation), 0.0 = -p_scale (suction)
    bld_pres = pres_all[is_building].astype(np.float64)
    if has_pressure and bld_pres.size > 0:
        # Weight median/mean by building face area (or unweighted median for robustness)
        p_ref = float(np.median(bld_pres))
        p_rel = bld_pres - p_ref
        p_scale = float(np.percentile(np.abs(p_rel), pressure_percentile))
        if p_scale < 1e-12:
            p_scale = float(np.max(np.abs(p_rel))) or 1.0
        bld_pres_norm = np.clip(0.5 + 0.5 * (p_rel / p_scale), 0.0, 1.0).astype(np.float32)
    else:
        p_ref = 0.0
        p_scale = 1.0
        bld_pres_norm = np.full(int(is_building.sum()), 0.5, dtype=np.float32)

    # Build submeshes with exact preserved face ordering within each subset
    bld_mesh = trimesh.Trimesh(vertices=V, faces=F[is_building], process=False)
    bld_mesh.remove_unreferenced_vertices()
    gnd_mesh = trimesh.Trimesh(vertices=V, faces=F[is_ground], process=False)
    gnd_mesh.remove_unreferenced_vertices()

    bld_ply = out_dir / "buildings.ply"
    gnd_ply = out_dir / "ground.ply"
    attrs_npz = out_dir / "buildings_attrs.npz"

    corner_pres_norm = _compute_corner_smooth_pressure(bld_mesh, bld_pres_norm, max_angle_deg=40.0)

    _write_ply_with_face_color(bld_mesh, bld_pres_norm, bld_ply)
    if len(gnd_mesh.faces) > 0:
        gnd_mesh.export(gnd_ply, file_type="ply")
    else:
        gnd_ply = None

    np.savez_compressed(
        attrs_npz,
        pressure=(pres_all[is_building] - p_ref).astype(np.float32),
        pressure_raw=pres_all[is_building].astype(np.float32),
        pressure_norm=bld_pres_norm,
        pressure_norm_corner=corner_pres_norm,
        pressure_flc=pres_flc_all[is_building].astype(np.float32),
        wall_type=wall_types[is_building].astype(np.int32),
        facet_indices=np.flatnonzero(is_building).astype(np.int32),
    )

    bounds = mesh.bounds.tolist()
    bld_bounds = bld_mesh.bounds.tolist() if len(bld_mesh.faces) > 0 else bounds
    return {
        "buildings_ply": bld_ply.name,
        "ground_ply": gnd_ply.name if gnd_ply is not None else None,
        "buildings_attrs_npz": attrs_npz.name,
        "total_facets": n_facets,
        "building_facets": int(is_building.sum()),
        "ground_facets": int(is_ground.sum()),
        "has_pressure": has_pressure,
        "pressure_ref": p_ref,
        "pressure_scale": p_scale,
        "pressure_percentile": pressure_percentile,
        "domain_bounds": bounds,
        "building_bounds": bld_bounds,
    }
