"""Export time-evolving LES flow-visualisation assets from uDALES k-slices & facets.

Produces 100% LES-driven assets for Blender:
  1. Time-evolving running-mean building Cp UV-atlas PNG sequence (zero per-frame BVH rebuild)
  2. Time-evolving running-mean ground Cp texture sequence (k=1 p0 slice, PNG sequence)
  3. Seamless periodic sea-surface near-ground wind-speed "cat's paws" texture sequence
  4. Per-tree local LES wind sway timeseries (tree_wind.json)
  5. Gust-thresholded LES-advected blowing-sand streaks in lowest ~1 m (sand_streaks.npz)
  6. Curved pedestrian-height LES flow-particle comet tails (flow_particles.npz)
  7. Unsteady time-integrated 3D twisting flow ribbons (flow_ribbons.npz)
  8. Feature-window Q-criterion translucent vortex isosurface meshes (q_iso/q_XXXX.npz)
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from netCDF4 import Dataset
from PIL import Image
from scipy import ndimage, sparse
import trimesh


def discover_kslice_files(case_dir: Path, expnr: int) -> List[Path]:
    exp = f"{expnr:03d}"
    return sorted(case_dir.glob(f"ins_kslice.*.{exp}.nc"))


def load_kslices(case_dir: Path, expnr: int) -> Dict[str, Any]:
    """Assemble ins_kslice.<rank>.<expnr>.nc across x-ranks into global arrays.

    Returns dict with keys: time (T,), xt (X,), yt (Y,), zt (K,),
    and optional arrays u, v, w, p of shape (T, K, Y, X) in float32.
    """
    files = discover_kslice_files(case_dir, expnr)
    if not files:
        raise FileNotFoundError(f"No ins_kslice.*.{expnr:03d}.nc found in {case_dir}")

    # Load coordinates and concatenate along x (last axis in NetCDF: time, zt, yt, xt)
    rank_chunks: List[Tuple[float, Path]] = []
    for fp in files:
        with Dataset(fp, "r") as ds:
            xt = np.asarray(ds.variables["xt"][:], dtype=np.float64)
            rank_chunks.append((float(xt[0]), fp))
    rank_chunks.sort(key=lambda pair: pair[0])

    xt_parts, u_parts, v_parts, w_parts, p_parts = [], [], [], [], []
    times = yt = zt = None

    for _, fp in rank_chunks:
        with Dataset(fp, "r") as ds:
            ds.set_auto_mask(False)
            if times is None:
                times = np.asarray(ds.variables["time"][:], dtype=np.float64)
                yt = np.asarray(ds.variables["yt"][:], dtype=np.float64)
                zt = np.asarray(ds.variables["zt"][:], dtype=np.float64)
            xt_parts.append(np.asarray(ds.variables["xt"][:], dtype=np.float64))
            for name, bucket in (("u", u_parts), ("v", v_parts), ("w", w_parts), ("p", p_parts)):
                if name in ds.variables:
                    arr = np.asarray(ds.variables[name][:], dtype=np.float32)
                    arr = np.nan_to_num(arr, nan=0.0, posinf=0.0, neginf=0.0)
                    bucket.append(arr)

    out: Dict[str, Any] = {
        "time": times,
        "xt": np.concatenate(xt_parts, axis=0),
        "yt": yt,
        "zt": zt,
    }
    for name, bucket in (("u", u_parts), ("v", v_parts), ("w", w_parts), ("p", p_parts)):
        if bucket:
            out[name] = np.concatenate(bucket, axis=-1)  # (T, K, Y, X)
    return out


def _running_mean_1d(arr: np.ndarray, half_win: int) -> np.ndarray:
    """Centered edge-replicated running mean along axis 0 (zero flicker)."""
    if half_win <= 0 or arr.shape[0] <= 1:
        return arr.astype(np.float32, copy=True)
    # Fast cumulative sum with edge padding along axis 0
    pad_spec = [(half_win, half_win)] + [(0, 0)] * (arr.ndim - 1)
    padded = np.pad(arr.astype(np.float64), pad_spec, mode="edge")
    cs = np.cumsum(padded, axis=0)
    win = 2 * half_win + 1
    out = np.empty_like(arr, dtype=np.float32)
    out[0] = (cs[win - 1] / win).astype(np.float32)
    out[1:] = ((cs[win:] - cs[:-win]) / win).astype(np.float32)
    return out


def _inpaint_solid_2d(field: np.ndarray, solid_mask: np.ndarray, iters: int = 16) -> np.ndarray:
    """Smoothly fill solid interior pixels from neighboring fluid values (2D diffusion)."""
    if not np.any(solid_mask):
        return field
    out = field.copy()
    fluid = ~solid_mask
    # Initialize solid cells to nearest fluid value via distance transform
    _, nearest_idx = ndimage.distance_transform_edt(solid_mask, return_indices=True)
    out[solid_mask] = field[nearest_idx[0][solid_mask], nearest_idx[1][solid_mask]]
    # Light Laplacian smoothing inside solid cells only so contours stay smooth at walls
    for _ in range(iters):
        avg = 0.25 * (
            np.roll(out, 1, axis=0)
            + np.roll(out, -1, axis=0)
            + np.roll(out, 1, axis=1)
            + np.roll(out, -1, axis=1)
        )
        out[solid_mask] = avg[solid_mask]
        out[fluid] = field[fluid]
    return out


def build_corner_smoothing_matrix(
    mesh: trimesh.Trimesh,
    max_angle_deg: float = 40.0,
) -> sparse.csr_matrix:
    """Precompute sparse (3*F, F) matrix mapping per-face values to smooth face-corners."""
    V = np.asarray(mesh.vertices, dtype=np.float64)
    F = np.asarray(mesh.faces, dtype=np.int64)
    n_faces = len(F)
    if n_faces == 0:
        return sparse.csr_matrix((0, 0), dtype=np.float32)

    v0, v1, v2 = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    cross = np.cross(v1 - v0, v2 - v0)
    norms = np.linalg.norm(cross, axis=1)
    areas = np.maximum(0.5 * norms, 1e-12)
    normals = cross / np.maximum(norms[:, None], 1e-12)

    q = np.round(V * 1e4).astype(np.int64)
    _, inv = np.unique(q, axis=0, return_inverse=True)
    flat_vid = inv[F].ravel()
    flat_fid = np.repeat(np.arange(n_faces, dtype=np.int64), 3)

    order = np.argsort(flat_vid, kind="mergesort")
    sorted_vid = flat_vid[order]
    sorted_fid = flat_fid[order]
    changes = np.flatnonzero(np.diff(sorted_vid)) + 1
    starts = np.concatenate(([0], changes))
    ends = np.concatenate((changes, [len(sorted_vid)]))

    cos_thresh = float(np.cos(np.radians(max_angle_deg)))
    rows_list: List[np.ndarray] = []
    cols_list: List[np.ndarray] = []
    vals_list: List[np.ndarray] = []

    for s, e in zip(starts, ends):
        c_idxs = order[s:e]
        fids = sorted_fid[s:e]
        k = len(fids)
        if k == 1:
            rows_list.append(c_idxs)
            cols_list.append(fids)
            vals_list.append(np.ones(1, dtype=np.float32))
            continue
        ns = normals[fids]
        ws = areas[fids]
        mask = (ns @ ns.T) >= cos_thresh
        w_mat = mask * ws[None, :]
        denom = np.maximum(w_mat.sum(axis=1, keepdims=True), 1e-12)
        w_norm = (w_mat / denom).astype(np.float32)
        rr, cc = np.nonzero(mask)
        rows_list.append(c_idxs[rr])
        cols_list.append(fids[cc])
        vals_list.append(w_norm[rr, cc])

    rows = np.concatenate(rows_list)
    cols = np.concatenate(cols_list)
    vals = np.concatenate(vals_list)
    return sparse.csr_matrix((vals, (rows, cols)), shape=(3 * n_faces, n_faces), dtype=np.float32)


def _interp_time_axis(arr: np.ndarray, substeps: int) -> np.ndarray:
    """Linearly subdivide axis 0 by `substeps` (T snapshots -> (T-1)*substeps + 1 frames)."""
    if substeps <= 1 or arr.shape[0] <= 1:
        return arr
    T = arr.shape[0]
    n_out = (T - 1) * substeps + 1
    out = np.empty((n_out,) + arr.shape[1:], dtype=arr.dtype)
    for t in range(T - 1):
        a = arr[t].astype(np.float32)
        b = arr[t + 1].astype(np.float32)
        for s in range(substeps):
            w = s / float(substeps)
            out[t * substeps + s] = ((1.0 - w) * a + w * b).astype(arr.dtype)
    out[-1] = arr[-1]
    return out


def export_evolving_pressure(
    kslices: Dict[str, Any],
    fac_nc_path: Optional[Path],
    stl_path: Path,
    out_dir: Path,
    *,
    u_ref: float = 5.0,
    cp_range: float = 0.35,
    running_mean_s: float = 1.5,
    substeps: int = 2,
    upscale_ground: int = 2,
    atlas_width: int = 768,
) -> Dict[str, Any]:
    """Export time-evolving running-mean Cp for BOTH building facets and k=1 ground slice.

    Both share the exact same per-snapshot domain-mean reference pressure p_ref(t)
    and dynamic pressure q_ref = 0.5 * u_ref^2 so building bases match ground Cp seamlessly.
    """
    times = kslices["time"]
    T = len(times)
    dt_snap = float(np.median(np.diff(times))) if T > 1 else 0.1
    q_ref = 0.5 * (u_ref ** 2)
    half_win = max(0, int(round(0.5 * running_mean_s / max(dt_snap, 1e-6))))

    # 1. Ground pressure slice at k=0 (lowest grid level)
    p_ground = kslices["p"][:, 0, :, :]  # (T, Y, X)
    # Identify solid building footprint from near-zero speed in k=0 across time
    u0 = kslices["u"][:, 0, :, :]
    v0 = kslices["v"][:, 0, :, :]
    mean_spd = np.mean(np.hypot(u0, v0), axis=0)
    solid_mask = mean_spd < 1e-4
    fluid_mask = ~solid_mask

    # Per-snapshot domain-mean reference pressure over fluid cells
    p_ref = np.array(
        [float(np.mean(p_ground[t][fluid_mask])) if np.any(fluid_mask) else 0.0 for t in range(T)],
        dtype=np.float64,
    )

    cp_gnd = np.empty_like(p_ground, dtype=np.float32)
    for t in range(T):
        c = ((p_ground[t] - p_ref[t]) / q_ref).astype(np.float32)
        cp_gnd[t] = _inpaint_solid_2d(c, solid_mask, iters=16)

    cp_gnd_smooth = _running_mean_1d(cp_gnd, half_win)
    # Normalize [-cp_range, +cp_range] -> [0, 1]
    norm_gnd = np.clip(0.5 + 0.5 * (cp_gnd_smooth / cp_range), 0.0, 1.0).astype(np.float32)
    norm_gnd_frames = _interp_time_axis(norm_gnd, substeps)

    # Save ground Cp PNG sequence (smoothly upscaled, Y flipped for standard UV bottom=0 -> top=1)
    gnd_dir = out_dir / "ground_cp"
    gnd_dir.mkdir(parents=True, exist_ok=True)
    n_frames = len(norm_gnd_frames)
    H, W = norm_gnd_frames.shape[1], norm_gnd_frames.shape[2]
    out_w, out_h = W * upscale_ground, H * upscale_ground

    for fidx in range(n_frames):
        # Minimal spatial smoothing (sigma=0.30) + crisp bilinear upscale (NOT over-smoothed/blotchy)
        img_f = ndimage.gaussian_filter(norm_gnd_frames[fidx], sigma=0.30)
        img_u8 = np.clip(np.round(img_f * 255.0), 0, 255).astype(np.uint8)
        # Flip vertically so Blender UV v=0 maps to y=0 (south) and v=1 maps to y=ylen (north)
        im = Image.fromarray(img_u8[::-1, :], mode="L")
        if upscale_ground > 1:
            im = im.resize((out_w, out_h), resample=Image.BILINEAR)
        im.save(gnd_dir / f"ground_cp_{fidx + 1:04d}.png")

    info: Dict[str, Any] = {
        "u_ref": u_ref,
        "q_ref": q_ref,
        "cp_range": cp_range,
        "running_mean_s": running_mean_s,
        "half_win_snaps": half_win,
        "n_snapshots": T,
        "n_frames": n_frames,
        "dt_snap": round(dt_snap, 6),
        "ground_cp_dir": str(gnd_dir),
        "ground_cp_first": str(gnd_dir / "ground_cp_0001.png"),
        "ground_cp_resolution": [out_w, out_h],
        "ground_cp_min_max": [
            round(float(np.percentile(cp_gnd_smooth[:, fluid_mask], 1)), 4),
            round(float(np.percentile(cp_gnd_smooth[:, fluid_mask], 99)), 4),
        ],
        "ground_cp_p05_p95": [
            round(float(np.percentile(cp_gnd_smooth[:, fluid_mask], 5)), 4),
            round(float(np.percentile(cp_gnd_smooth[:, fluid_mask], 95)), 4),
        ],
    }

    # 2. Building evolving corner Cp from fac.<expnr>.nc (aligned via buildings_attrs.npz facet_indices)
    attrs_path = out_dir / "buildings_attrs.npz"
    if fac_nc_path is not None and fac_nc_path.is_file() and stl_path.is_file() and attrs_path.is_file():
        full_mesh = trimesh.load(stl_path, process=False)
        existing = dict(np.load(attrs_path))
        facet_indices = existing["facet_indices"].astype(np.int64)
        V_all = np.asarray(full_mesh.vertices, dtype=np.float64)
        F_all = np.asarray(full_mesh.faces, dtype=np.int64)
        mesh = trimesh.Trimesh(vertices=V_all, faces=F_all[facet_indices], process=False)
        n_faces = len(mesh.faces)

        with Dataset(fac_nc_path, "r") as ds:
            ds.set_auto_mask(False)
            t_fac = np.asarray(ds.variables["t"][:], dtype=np.float64)
            p_fac_raw = np.asarray(ds.variables["pres"][:], dtype=np.float32)  # (Tf, Nf_total)
            p_fac_raw = np.nan_to_num(p_fac_raw, nan=0.0)
        p_fac_all = p_fac_raw[:, facet_indices]

        # Align fac snapshots to kslice timestamps via nearest/linear time interpolation
        Tf = len(t_fac)
        if Tf == T:
            p_fac = p_fac_all
        else:
            p_fac = np.empty((T, n_faces), dtype=np.float32)
            idx_hi = np.clip(np.searchsorted(t_fac, times), 1, max(Tf - 1, 1))
            idx_lo = np.clip(idx_hi - 1, 0, max(Tf - 1, 0))
            for t in range(T):
                lo, hi = int(idx_lo[t]), int(idx_hi[t])
                if lo == hi or abs(t_fac[hi] - t_fac[lo]) < 1e-9:
                    p_fac[t] = p_fac_all[lo]
                else:
                    w = float(np.clip((times[t] - t_fac[lo]) / (t_fac[hi] - t_fac[lo]), 0.0, 1.0))
                    p_fac[t] = (1.0 - w) * p_fac_all[lo] + w * p_fac_all[hi]

        # Subtract shared per-snapshot domain reference pressure and normalize by q_ref
        cp_fac = (p_fac - p_ref[:, None].astype(np.float32)) / float(q_ref)
        cp_fac_smooth = _running_mean_1d(cp_fac, half_win)
        norm_fac = np.clip(0.5 + 0.5 * (cp_fac_smooth / cp_range), 0.0, 1.0).astype(np.float32)

        # Precompute sparse corner-smoothing matrix W (3*F, F) and apply to all snapshots!
        W_mat = build_corner_smoothing_matrix(mesh, max_angle_deg=40.0)
        n_corners = W_mat.shape[0]
        corners_snaps = np.empty((T, n_corners), dtype=np.float32)
        for t in range(T):
            corners_snaps[t] = W_mat.dot(norm_fac[t])

        # Temporal subdivision -> pack into compact UV-mapped grayscale PNG atlas sequence
        # so Blender updates evolving building Cp via GPU texture sampling with ZERO BVH rebuild!
        atlas_dir = out_dir / "building_cp_atlas"
        atlas_dir.mkdir(parents=True, exist_ok=True)
        atlas_w = int(atlas_width)
        atlas_h = max(1, int(math.ceil(n_corners / float(atlas_w))))
        pad_buf = np.full(atlas_w * atlas_h, 128, dtype=np.uint8)

        def _save_atlas_frame(f_idx: int, vals_f32: np.ndarray) -> None:
            pad_buf[:n_corners] = np.clip(np.round(vals_f32 * 255.0), 0, 255).astype(np.uint8)
            Image.fromarray(pad_buf.reshape((atlas_h, atlas_w)), mode="L").save(
                atlas_dir / f"bcp_{f_idx + 1:04d}.png", compress_level=3
            )

        if T == 1:
            _save_atlas_frame(0, corners_snaps[0])
        else:
            for t in range(T - 1):
                a = corners_snaps[t]
                b = corners_snaps[t + 1]
                for s in range(substeps):
                    w = s / float(substeps)
                    val = (1.0 - w) * a + w * b
                    _save_atlas_frame(t * substeps + s, val)
            _save_atlas_frame(n_frames - 1, corners_snaps[-1])

        # Also update static mean corner Cp in buildings_attrs.npz for scriptless fallback
        mean_corner = corners_snaps.mean(axis=0).astype(np.float32)
        existing["pressure_norm_corner"] = mean_corner
        existing["pressure_norm"] = norm_fac.mean(axis=0).astype(np.float32)
        np.savez_compressed(attrs_path, **existing)

        info.update({
            "building_cp_atlas_dir": str(atlas_dir),
            "building_cp_atlas_first": str(atlas_dir / "bcp_0001.png"),
            "building_cp_atlas_size": [atlas_w, atlas_h],
            "building_cp_n_frames": int(n_frames),
            "n_corners": int(n_corners),
            "building_cp_p02_p98": [
                round(float(np.percentile(cp_fac_smooth, 2)), 4),
                round(float(np.percentile(cp_fac_smooth, 98)), 4),
            ],
            "building_cp_p05_p95": [
                round(float(np.percentile(cp_fac_smooth, 5)), 4),
                round(float(np.percentile(cp_fac_smooth, 95)), 4),
            ],
        })

    return info


def export_sea_gust_sequence(
    kslices: Dict[str, Any],
    out_dir: Path,
    *,
    y_max_sea_strip: float = 34.0,
    u_min: Optional[float] = None,
    u_max: Optional[float] = None,
    substeps: int = 2,
) -> Dict[str, Any]:
    """Export LES near-surface wind speed strip as animated PNG sequence for sea cat's paws."""
    yt = kslices["yt"]
    j_mask = yt <= y_max_sea_strip
    if not np.any(j_mask):
        j_mask = np.arange(len(yt)) < max(16, len(yt) // 4)

    u0 = kslices["u"][:, 0, j_mask, :]  # (T, Ys, X)
    v0 = kslices["v"][:, 0, j_mask, :]
    spd = np.hypot(u0, v0).astype(np.float32)
    # Auto-span [p05, p99] of actual near-surface fluid speed so SmoothStep(0.42, 0.85) isolates real gusts
    fluid_spd = spd[spd > 0.05]
    if u_min is None:
        u_min = float(np.percentile(fluid_spd, 5)) if fluid_spd.size > 0 else 0.5
    if u_max is None:
        u_max = float(np.percentile(fluid_spd, 99)) if fluid_spd.size > 0 else 3.5
    # Normalize to [0, 1]
    norm = np.clip((spd - u_min) / max(u_max - u_min, 1e-6), 0.0, 1.0)
    norm_frames = _interp_time_axis(norm, substeps)

    gust_dir = out_dir / "sea_gusts"
    gust_dir.mkdir(parents=True, exist_ok=True)
    n_frames = len(norm_frames)
    H, W = norm_frames.shape[1], norm_frames.shape[2]
    out_w, out_h = W * 2, H * 4

    # Raised-cosine cross-blend in Y with half-domain X shift yields a C^1 periodic tile
    # in BOTH X and Y with ZERO horizontal seam and ZERO mirror-reflection ridge!
    wy = (0.5 * (1.0 - np.cos(2.0 * np.pi * np.arange(H, dtype=np.float32) / float(max(H, 1)))))[:, None]
    shift_y = H // 2
    shift_x = W // 2

    for fidx in range(n_frames):
        raw = norm_frames[fidx]
        shifted = np.roll(np.roll(raw, shift_y, axis=0), shift_x, axis=1)
        periodic = wy * raw + (1.0 - wy) * shifted
        # Periodic-wrap Gaussian smooth so REPEAT tiling across sea has zero seam anywhere
        img_f = ndimage.gaussian_filter(periodic, sigma=(1.25, 1.45), mode="wrap")
        img_u8 = np.clip(np.round(img_f * 255.0), 0, 255).astype(np.uint8)
        im = Image.fromarray(img_u8[::-1, :], mode="L").resize((out_w, out_h), resample=Image.BICUBIC)
        im.save(gust_dir / f"gust_{fidx + 1:04d}.png")

    return {
        "sea_gusts_dir": str(gust_dir),
        "sea_gusts_first": str(gust_dir / "gust_0001.png"),
        "n_frames": n_frames,
        "resolution": [out_w, out_h],
        "periodic_y_blended": True,
        "speed_range_ms": [round(float(u_min), 3), round(float(u_max), 3)],
        "les_speed_p10_p90": [
            round(float(np.percentile(spd, 10)), 3),
            round(float(np.percentile(spd, 90)), 3),
        ],
    }


def export_tree_wind_sway(
    kslices: Dict[str, Any],
    trees: Sequence[Dict[str, Any]],
    out_dir: Path,
    *,
    substeps: int = 2,
) -> Dict[str, Any]:
    """Sample local LES (u, v) at each tree crown every frame for palm frond sway."""
    xt = kslices["xt"]
    yt = kslices["yt"]
    zt = kslices["zt"]
    u = kslices["u"]  # (T, K, Y, X)
    v = kslices["v"]
    T = u.shape[0]
    dx = float(xt[1] - xt[0]) if len(xt) > 1 else 1.0
    dy = float(yt[1] - yt[0]) if len(yt) > 1 else 1.0
    x0, y0 = float(xt[0]), float(yt[0])

    tree_tracks: List[Dict[str, Any]] = []
    for tr in trees:
        tx, ty = float(tr["x"]), float(tr["y"])
        z_crown = 0.85 * float(tr.get("height", 6.0))
        k_idx = int(np.argmin(np.abs(zt - z_crown)))
        # Bilinear sample indices
        fx = np.clip((tx - x0) / dx, 0.0, len(xt) - 1.001)
        fy = np.clip((ty - y0) / dy, 0.0, len(yt) - 1.001)
        ix, iy = int(fx), int(fy)
        wx, wy = fx - ix, fy - iy

        u_ts = (
            (1 - wx) * (1 - wy) * u[:, k_idx, iy, ix]
            + wx * (1 - wy) * u[:, k_idx, iy, ix + 1]
            + (1 - wx) * wy * u[:, k_idx, iy + 1, ix]
            + wx * wy * u[:, k_idx, iy + 1, ix + 1]
        )
        v_ts = (
            (1 - wx) * (1 - wy) * v[:, k_idx, iy, ix]
            + wx * (1 - wy) * v[:, k_idx, iy, ix + 1]
            + (1 - wx) * wy * v[:, k_idx, iy + 1, ix]
            + wx * wy * v[:, k_idx, iy + 1, ix + 1]
        )
        # Light inertia filter (~3 snapshots) + temporal subdivision
        uv = np.stack([u_ts, v_ts], axis=-1).astype(np.float32)
        uv_s = _running_mean_1d(uv, half_win=1)
        uv_f = _interp_time_axis(uv_s, substeps)

        tree_tracks.append({
            "tree_id": int(tr["tree_id"]),
            "species": tr.get("species", "palm"),
            "z_sample_m": round(float(zt[k_idx]), 2),
            "u": np.round(uv_f[:, 0], 3).tolist(),
            "v": np.round(uv_f[:, 1], 3).tolist(),
        })

    out_path = out_dir / "tree_wind.json"
    out_path.write_text(json.dumps({
        "n_frames": int((T - 1) * substeps + 1),
        "n_trees": len(tree_tracks),
        "trees": tree_tracks,
    }), encoding="utf-8")
    return {"tree_wind_json": str(out_path), "n_trees": len(tree_tracks)}


def export_blowing_sand_streaks(
    kslices: Dict[str, Any],
    out_dir: Path,
    *,
    n_particles: int = 6500,
    x_bounds: Tuple[float, float] = (18.0, 248.0),
    y_bounds: Tuple[float, float] = (17.0, 52.0),
    z_min: float = 0.04,
    z_max: float = 1.05,
    gust_percentile: float = 52.0,
    substeps: int = 2,
    shutter_s: float = 0.22,
    seed: int = 2026,
) -> Dict[str, Any]:
    """Advect gust-thresholded blowing-sand particles in the lowest ~1 m above beach & promenade.

    Particles are ONLY visible where local near-ground (k=0) LES wind speed exceeds the
    `gust_percentile` threshold (~28% active in gust patches); sub-threshold particles
    collapse to degenerate below-ground points (z = -5.0) so sand visibly lifts in moving LES gusts!
    """
    xt = kslices["xt"]
    yt = kslices["yt"]
    zt = kslices["zt"]
    times = kslices["time"]
    T = len(times)
    dt_snap = float(np.median(np.diff(times))) if T > 1 else 1.0 / 12.0
    dt_frame = dt_snap / float(max(substeps, 1))
    n_frames = (T - 1) * substeps + 1

    # Use lowest k-slices covering z <= z_max + 2.0 m
    k_sel = np.where(zt <= z_max + 2.0)[0]
    if len(k_sel) < 2:
        k_sel = np.arange(min(3, len(zt)))
    z_sub = zt[k_sel]
    u_sub = kslices["u"][:, k_sel, :, :]  # (T, Ks, Y, X)
    v_sub = kslices["v"][:, k_sel, :, :]
    w_sub = kslices["w"][:, k_sel, :, :]

    # Compute near-ground (k=0) LES speed field & beach gust threshold (68th percentile)
    spd_k0 = np.hypot(kslices["u"][:, 0, :, :], kslices["v"][:, 0, :, :]).astype(np.float32)  # (T, Y, X)
    j_beach = (yt >= y_bounds[0]) & (yt <= y_bounds[1])
    i_beach = (xt >= x_bounds[0]) & (xt <= x_bounds[1])
    if np.any(j_beach) and np.any(i_beach):
        beach_spd = spd_k0[:, j_beach, :][:, :, i_beach]
        fluid_spd = beach_spd[beach_spd > 0.05]
        gust_threshold = float(np.percentile(fluid_spd, gust_percentile)) if fluid_spd.size > 0 else 3.2
    else:
        gust_threshold = float(np.percentile(spd_k0, gust_percentile))

    dx = float(xt[1] - xt[0]) if len(xt) > 1 else 1.0
    dy = float(yt[1] - yt[0]) if len(yt) > 1 else 1.0
    x0_g, y0_g = float(xt[0]), float(yt[0])
    nx, ny, nk = len(xt), len(yt), len(z_sub)

    rng = np.random.default_rng(seed)
    px = rng.uniform(x_bounds[0], x_bounds[1], size=n_particles).astype(np.float32)
    py = rng.uniform(y_bounds[0], y_bounds[1], size=n_particles).astype(np.float32)
    # Concentrated strictly in the lowest ~1 m saltation layer [z_min, z_max]
    pz = np.clip(z_min + rng.exponential(scale=0.22, size=n_particles), z_min, z_max).astype(np.float32)

    heads = np.empty((n_frames, n_particles, 3), dtype=np.float16)
    tails = np.empty((n_frames, n_particles, 3), dtype=np.float16)

    def _sample_uvw_and_k0spd(t_float: float, x: np.ndarray, y: np.ndarray, z: np.ndarray):
        ti = min(int(t_float), T - 2) if T > 1 else 0
        wt = float(t_float - ti) if T > 1 else 0.0
        ix = np.clip(np.round((x - x0_g) / dx).astype(np.int32), 0, nx - 1)
        iy = np.clip(np.round((y - y0_g) / dy).astype(np.int32), 0, ny - 1)
        ik = np.clip(np.searchsorted(z_sub, z) - 1, 0, max(nk - 2, 0))
        if nk > 1:
            z0k = z_sub[ik]
            z1k = z_sub[ik + 1]
            wz = np.clip((z - z0k) / np.maximum(z1k - z0k, 1e-6), 0.0, 1.0).astype(np.float32)
        else:
            wz = np.zeros_like(z)

        def _interp_field(fld):
            v0 = fld[ti, ik, iy, ix] * (1.0 - wz) + (fld[ti, np.minimum(ik + 1, nk - 1), iy, ix] * wz)
            if T > 1 and wt > 1e-6:
                v1 = fld[ti + 1, ik, iy, ix] * (1.0 - wz) + (fld[ti + 1, np.minimum(ik + 1, nk - 1), iy, ix] * wz)
                return (1.0 - wt) * v0 + wt * v1
            return v0

        s0 = spd_k0[ti, iy, ix]
        if T > 1 and wt > 1e-6:
            s_k0 = (1.0 - wt) * s0 + wt * spd_k0[ti + 1, iy, ix]
        else:
            s_k0 = s0
        return _interp_field(u_sub), _interp_field(v_sub), _interp_field(w_sub), s_k0

    # Pre-warm particle trajectories for 15 frames so saltation distribution matches gusts from frame 0
    for _ in range(15):
        ux, uy, uz, _ = _sample_uvw_and_k0spd(0.0, px, py, pz)
        px += ux * dt_frame
        py += uy * dt_frame
        pz += (uz - 0.16) * dt_frame
        hit_gnd = pz < z_min
        if np.any(hit_gnd):
            spd_g = np.hypot(ux[hit_gnd], uy[hit_gnd])
            pz[hit_gnd] = z_min + rng.uniform(0.02, 0.18, size=int(hit_gnd.sum())) * np.clip(spd_g / 3.5, 0.2, 1.3)
        out = (px > x_bounds[1]) | (px < x_bounds[0]) | (py > y_bounds[1]) | (py < y_bounds[0]) | (pz > z_max)
        if np.any(out):
            n_o = int(out.sum())
            from_w = rng.random(n_o) < 0.6
            new_x = np.where(from_w, rng.uniform(x_bounds[0], x_bounds[0] + 15.0, n_o), rng.uniform(x_bounds[0], x_bounds[1], n_o))
            new_y = np.where(from_w, rng.uniform(y_bounds[0], y_bounds[1], n_o), rng.uniform(y_bounds[0], y_bounds[0] + 6.0, n_o))
            px[out] = new_x.astype(np.float32)
            py[out] = new_y.astype(np.float32)
            pz[out] = np.clip(z_min + rng.exponential(scale=0.22, size=n_o), z_min, z_max).astype(np.float32)

    active_total = 0
    for fidx in range(n_frames):
        t_float = fidx / float(max(substeps, 1))
        ux, uy, uz, s_k0 = _sample_uvw_and_k0spd(t_float, px, py, pz)
        active = s_k0 > gust_threshold
        active_total += int(active.sum())

        # Record head & motion-blurred tail ONLY where local near-ground speed > gust_threshold;
        # collapse sub-threshold particles below ground (z = -5.0) as zero-area degenerate points!
        hx = px
        hy = py
        hz = np.where(active, np.clip(pz, z_min, z_max), -5.0).astype(np.float32)
        tx = np.where(active, px - ux * shutter_s, px).astype(np.float32)
        ty = np.where(active, py - uy * shutter_s, py).astype(np.float32)
        tz = np.where(active, np.clip(pz - uz * shutter_s, 0.025, z_max), -5.0).astype(np.float32)

        heads[fidx, :, 0] = hx.astype(np.float16)
        heads[fidx, :, 1] = hy.astype(np.float16)
        heads[fidx, :, 2] = hz.astype(np.float16)
        tails[fidx, :, 0] = tx.astype(np.float16)
        tails[fidx, :, 1] = ty.astype(np.float16)
        tails[fidx, :, 2] = tz.astype(np.float16)

        # Advance one frame
        px += ux * dt_frame
        py += uy * dt_frame
        pz += (uz - 0.16) * dt_frame
        hit_gnd = pz < z_min
        if np.any(hit_gnd):
            spd_g = np.hypot(ux[hit_gnd], uy[hit_gnd])
            pz[hit_gnd] = z_min + rng.uniform(0.02, 0.18, size=int(hit_gnd.sum())) * np.clip(spd_g / 3.5, 0.2, 1.3)
        out = (px > x_bounds[1]) | (px < x_bounds[0]) | (py > y_bounds[1]) | (py < y_bounds[0]) | (pz > z_max)
        if np.any(out):
            n_o = int(out.sum())
            from_w = rng.random(n_o) < 0.6
            new_x = np.where(from_w, rng.uniform(x_bounds[0], x_bounds[0] + 15.0, n_o), rng.uniform(x_bounds[0], x_bounds[1], n_o))
            new_y = np.where(from_w, rng.uniform(y_bounds[0], y_bounds[1], n_o), rng.uniform(y_bounds[0], y_bounds[0] + 6.0, n_o))
            px[out] = new_x.astype(np.float32)
            py[out] = new_y.astype(np.float32)
            pz[out] = np.clip(z_min + rng.exponential(scale=0.22, size=n_o), z_min, z_max).astype(np.float32)

    npz_path = out_dir / "sand_streaks.npz"
    np.savez(npz_path, heads=heads, tails=tails)
    return {
        "sand_streaks_npz": str(npz_path),
        "n_particles": int(n_particles),
        "n_frames": int(n_frames),
        "shutter_s": shutter_s,
        "y_bounds": list(y_bounds),
        "z_range": [z_min, z_max],
        "gust_percentile": gust_percentile,
        "gust_threshold_ms": round(gust_threshold, 3),
        "active_frac": round(active_total / float(max(n_frames * n_particles, 1)), 3),
    }


def _build_footprint_sdf_2d(
    kslices: Dict[str, Any],
    stl_path: Optional[Path] = None,
    solid_3d: Optional[np.ndarray] = None,
    k_ped: int = 1,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact 2D building footprint mask, signed distance field `sdf_2d` (m),
    and smooth outward unit wall normals `(nx_wall, ny_wall)` on `(Ny, Nx)` k-slice grid.

    `sdf_2d > 0` in fluid, `sdf_2d <= 0` inside solid buildings.
    """
    xt = kslices["xt"]
    yt = kslices["yt"]
    nx, ny = len(xt), len(yt)
    dx = float(xt[1] - xt[0]) if nx > 1 else 1.0
    dy = float(yt[1] - yt[0]) if ny > 1 else 1.0

    footprint = np.zeros((ny, nx), dtype=bool)
    if stl_path is not None and Path(stl_path).is_file():
        from .volumes import rasterize_roof_heightmap

        _, has_roof = rasterize_roof_heightmap(Path(stl_path), xt, yt)
        footprint |= has_roof.T

    if solid_3d is not None and solid_3d.shape[1:] == (ny, nx):
        k_top = min(solid_3d.shape[0], 10)
        footprint |= np.any(solid_3d[:k_top], axis=0)
    elif "u" in kslices and "v" in kslices:
        k_idx = min(max(k_ped, 0), kslices["u"].shape[1] - 1)
        stride_t = max(1, kslices["u"].shape[0] // 16)
        mean_spd = np.mean(
            np.hypot(kslices["u"][::stride_t, k_idx], kslices["v"][::stride_t, k_idx]),
            axis=0,
        )
        footprint |= mean_spd < 1e-4

    if not np.any(footprint):
        sdf = np.full((ny, nx), 100.0, dtype=np.float32)
        return footprint, sdf, np.zeros((ny, nx), dtype=np.float32), np.zeros((ny, nx), dtype=np.float32)

    d_out = ndimage.distance_transform_edt(~footprint, sampling=(dy, dx))
    d_in = ndimage.distance_transform_edt(footprint, sampling=(dy, dx))
    sdf = (d_out - d_in).astype(np.float32)
    sdf_sm = ndimage.gaussian_filter(sdf, sigma=0.7).astype(np.float32)
    grad_y, grad_x = np.gradient(sdf_sm, dy, dx)
    gn = np.maximum(np.hypot(grad_x, grad_y), 1e-6)
    nx_wall = (grad_x / gn).astype(np.float32)
    ny_wall = (grad_y / gn).astype(np.float32)
    return footprint, sdf, nx_wall, ny_wall


def _bilinear_2d(
    fld_yx: np.ndarray,
    x: np.ndarray,
    y: np.ndarray,
    x0: float,
    y0: float,
    dx: float,
    dy: float,
) -> np.ndarray:
    """Vectorized bilinear interpolation on a 2D `(Ny, Nx)` grid."""
    ny, nx = fld_yx.shape
    fx = np.clip((x - x0) / max(dx, 1e-6), 0.0, max(nx - 1.0001, 0.0))
    fy = np.clip((y - y0) / max(dy, 1e-6), 0.0, max(ny - 1.0001, 0.0))
    ix0 = fx.astype(np.int32)
    iy0 = fy.astype(np.int32)
    ix1 = np.minimum(ix0 + 1, nx - 1)
    iy1 = np.minimum(iy0 + 1, ny - 1)
    wx = (fx - ix0).astype(np.float32)
    wy = (fy - iy0).astype(np.float32)
    c0 = fld_yx[iy0, ix0] * (1.0 - wx) + fld_yx[iy0, ix1] * wx
    c1 = fld_yx[iy1, ix0] * (1.0 - wx) + fld_yx[iy1, ix1] * wx
    return (c0 * (1.0 - wy) + c1 * wy).astype(np.float32)


def export_flow_particles(
    kslices: Dict[str, Any],
    out_dir: Path,
    *,
    stl_path: Optional[Path] = None,
    n_particles: int = 3200,
    n_trail_pts: int = 11,
    trail_duration_s: float = 1.35,
    x_bounds: Optional[Tuple[float, float]] = None,
    y_bounds: Optional[Tuple[float, float]] = None,
    z_init_range: Tuple[float, float] = (1.6, 2.4),
    z_clamp_range: Tuple[float, float] = (1.3, 2.8),
    substeps: int = 2,
    seed: int = 2027,
) -> Dict[str, Any]:
    """Advect pedestrian-height LES tracer particles via RK4 and store curved N-point trajectory tails.

    Particles advect strictly using the real LES (u, v, w) k-slices across the urban &
    promenade domain, strictly respect exact 2D building SDF boundaries (zero particles
    inside or on top of letters!), accelerate through inter-letter gaps, swirl into leeward
    wakes, and re-seed cleanly at upwind West/South inflow edges when exiting or stagnating.

    Writes `flow_particles.npz` with `trails` of shape `(n_frames, n_particles, n_trail_pts, 3)`
    in `float16`, ordered from oldest tail point (index 0) to current head (index -1).
    """
    xt = kslices["xt"]
    yt = kslices["yt"]
    zt = kslices["zt"]
    times = kslices["time"]
    T = len(times)
    dt_snap = float(np.median(np.diff(times))) if T > 1 else 1.0 / 12.0
    dt_frame = dt_snap / float(max(substeps, 1))
    n_frames = (T - 1) * substeps + 1

    dx = float(xt[1] - xt[0]) if len(xt) > 1 else 1.0
    dy = float(yt[1] - yt[0]) if len(yt) > 1 else 1.0
    x0_g, y0_g = float(xt[0]), float(yt[0])
    nx, ny = len(xt), len(yt)

    if x_bounds is None:
        if float(xt[-1]) - float(xt[0]) > 40.0:
            x_min_d = max(float(xt[0]), 10.0)
            x_max_d = min(float(xt[-1]), 250.0)
            x_bounds = (x_min_d, x_max_d)
        else:
            x_bounds = (float(xt[0]), float(xt[-1]))
    if y_bounds is None:
        if float(yt[-1]) - float(yt[0]) > 40.0:
            y_min_d = max(float(yt[0]), 36.0)
            y_max_d = min(float(yt[-1]), 120.0)
            y_bounds = (y_min_d, y_max_d)
        else:
            y_bounds = (float(yt[0]), float(yt[-1]))

    # Select lowest k-slices spanning pedestrian height [0..5 m]
    k_sel = np.where(zt <= max(z_clamp_range[1] + 2.0, 5.0))[0]
    if len(k_sel) < 2:
        k_sel = np.arange(min(3, len(zt)))
    z_sub = zt[k_sel]
    nk = len(z_sub)
    u_sub = kslices["u"][:, k_sel, :, :]  # (T, Ks, Y, X)
    v_sub = kslices["v"][:, k_sel, :, :]
    w_sub = kslices["w"][:, k_sel, :, :]

    # Exact building SDF + outward wall normal so ZERO particles enter or draw over buildings
    k_ped = int(np.argmin(np.abs(z_sub - 1.8)))
    _, sdf_2d, nx_wall, ny_wall = _build_footprint_sdf_2d(
        kslices, stl_path=stl_path, k_ped=int(k_sel[k_ped])
    )
    wall_clear = 0.55

    def _is_solid(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        return _bilinear_2d(sdf_2d, x, y, x0_g, y0_g, dx, dy) < wall_clear

    def _sample_uvw_bilinear(t_float: float, x: np.ndarray, y: np.ndarray, z: np.ndarray):
        ti = min(int(t_float), T - 2) if T > 1 else 0
        wt = float(t_float - ti) if T > 1 else 0.0

        fx = np.clip((x - x0_g) / dx, 0.0, nx - 1.001)
        fy = np.clip((y - y0_g) / dy, 0.0, ny - 1.001)
        ix0 = fx.astype(np.int32)
        iy0 = fy.astype(np.int32)
        ix1 = np.minimum(ix0 + 1, nx - 1)
        iy1 = np.minimum(iy0 + 1, ny - 1)
        wx = (fx - ix0).astype(np.float32)
        wy = (fy - iy0).astype(np.float32)

        ik0 = np.clip(np.searchsorted(z_sub, z) - 1, 0, max(nk - 2, 0))
        ik1 = np.minimum(ik0 + 1, nk - 1)
        if nk > 1:
            z0k = z_sub[ik0]
            z1k = z_sub[ik1]
            wz = np.clip((z - z0k) / np.maximum(z1k - z0k, 1e-6), 0.0, 1.0).astype(np.float32)
        else:
            wz = np.zeros_like(z, dtype=np.float32)

        w00 = (1.0 - wx) * (1.0 - wy)
        w10 = wx * (1.0 - wy)
        w01 = (1.0 - wx) * wy
        w11 = wx * wy

        def _interp(fld):
            def _at_t(t_idx: int):
                a0 = (
                    w00 * fld[t_idx, ik0, iy0, ix0]
                    + w10 * fld[t_idx, ik0, iy0, ix1]
                    + w01 * fld[t_idx, ik0, iy1, ix0]
                    + w11 * fld[t_idx, ik0, iy1, ix1]
                )
                a1 = (
                    w00 * fld[t_idx, ik1, iy0, ix0]
                    + w10 * fld[t_idx, ik1, iy0, ix1]
                    + w01 * fld[t_idx, ik1, iy1, ix0]
                    + w11 * fld[t_idx, ik1, iy1, ix1]
                )
                return (1.0 - wz) * a0 + wz * a1

            val0 = _at_t(ti)
            if T > 1 and wt > 1e-6:
                return (1.0 - wt) * val0 + wt * _at_t(ti + 1)
            return val0

        ux = _interp(u_sub)
        uy = _interp(v_sub)
        uz = _interp(w_sub)
        # Project out inward normal velocity near solid walls for smooth tangential glide
        d_w = _bilinear_2d(sdf_2d, x, y, x0_g, y0_g, dx, dy)
        near = d_w < 1.25
        if np.any(near):
            wnx = _bilinear_2d(nx_wall, x[near], y[near], x0_g, y0_g, dx, dy)
            wny = _bilinear_2d(ny_wall, x[near], y[near], x0_g, y0_g, dx, dy)
            vn = ux[near] * wnx + uy[near] * wny
            inward = np.minimum(vn, 0.0)
            w_p = np.clip((1.25 - d_w[near]) / 0.70, 0.0, 1.0)
            ux[near] -= w_p * inward * wnx
            uy[near] -= w_p * inward * wny
        return ux, uy, uz

    rng = np.random.default_rng(seed)

    def _seed_fluid_positions(n: int, inflow_only: bool = False) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        sx = np.empty(n, dtype=np.float32)
        sy = np.empty(n, dtype=np.float32)
        todo = np.ones(n, dtype=bool)
        for _attempt in range(12):
            m = int(todo.sum())
            if m == 0:
                break
            if inflow_only:
                # Re-seed across West inflow (45%), South promenade inflow (25%), AND
                # interior urban canyons/wakes (30%) so gaps & leeward eddies stay richly populated!
                u_pick = rng.random(m)
                from_w = u_pick < 0.45
                from_s = (u_pick >= 0.45) & (u_pick < 0.70)
                cand_x = np.where(
                    from_w,
                    rng.uniform(x_bounds[0], min(x_bounds[0] + 22.0, x_bounds[1]), m),
                    rng.uniform(x_bounds[0], x_bounds[1], m),
                )
                cand_y = np.where(
                    from_s,
                    rng.uniform(y_bounds[0], min(y_bounds[0] + 14.0, y_bounds[1]), m),
                    rng.uniform(y_bounds[0], y_bounds[1], m),
                )
            else:
                cand_x = rng.uniform(x_bounds[0], x_bounds[1], m)
                cand_y = rng.uniform(y_bounds[0], y_bounds[1], m)
            idx_todo = np.flatnonzero(todo)
            ok = ~_is_solid(cand_x, cand_y)
            sx[idx_todo[ok]] = cand_x[ok].astype(np.float32)
            sy[idx_todo[ok]] = cand_y[ok].astype(np.float32)
            todo[idx_todo[ok]] = False
        if np.any(todo):
            m = int(todo.sum())
            sx[todo] = rng.uniform(x_bounds[0], min(x_bounds[0] + 8.0, x_bounds[1]), m).astype(np.float32)
            sy[todo] = rng.uniform(y_bounds[0], min(y_bounds[0] + 8.0, y_bounds[1]), m).astype(np.float32)
        sz = rng.uniform(z_init_range[0], z_init_range[1], n).astype(np.float32)
        return sx, sy, sz

    px, py, pz = _seed_fluid_positions(n_particles, inflow_only=False)
    z_target = pz.copy()
    age = rng.integers(0, 180, size=n_particles, dtype=np.int32)
    max_age = rng.integers(140, 280, size=n_particles, dtype=np.int32)
    stagnant_steps = np.zeros(n_particles, dtype=np.int32)

    # Frame history ring buffer spanning exact ~trail_duration_s across n_trail_pts samples
    hist_len = max(n_trail_pts, int(round(trail_duration_s / max(dt_frame, 1e-6))) + 1)
    hist = np.empty((hist_len, n_particles, 3), dtype=np.float32)
    hist[:, :, 0] = px[None, :]
    hist[:, :, 1] = py[None, :]
    hist[:, :, 2] = pz[None, :]
    hist_spd = np.full((hist_len, n_particles), 0.5, dtype=np.float32)
    sample_offsets = [int(round(v)) for v in np.linspace(0, hist_len - 1, n_trail_pts)]

    def _vel_p(tf: float, x: np.ndarray, y: np.ndarray, z: np.ndarray):
        ux, uy, uz = _sample_uvw_bilinear(tf, x, y, z)
        vz = 0.35 * uz + 0.45 * (z_target - z)
        return ux, uy, vz

    def _advance_step(t_float: float) -> None:
        nonlocal px, py, pz, z_target, age, stagnant_steps, hist, hist_spd
        # 2-substep RK4 advection for buttery smooth curved trajectories around corners & wakes
        n_rk = 2
        h = dt_frame / float(n_rk)
        dt_t = (1.0 / float(max(substeps, 1))) / float(n_rk)
        cx, cy, cz = px, py, pz
        last_spd = np.zeros_like(px)
        for si in range(n_rk):
            ts = t_float + si * dt_t
            k1x, k1y, k1z = _vel_p(ts, cx, cy, cz)
            k2x, k2y, k2z = _vel_p(
                ts + 0.5 * dt_t,
                np.clip(cx + 0.5 * h * k1x, x_bounds[0], x_bounds[1]),
                np.clip(cy + 0.5 * h * k1y, y_bounds[0], y_bounds[1]),
                np.clip(cz + 0.5 * h * k1z, z_clamp_range[0], z_clamp_range[1]),
            )
            k3x, k3y, k3z = _vel_p(
                ts + 0.5 * dt_t,
                np.clip(cx + 0.5 * h * k2x, x_bounds[0], x_bounds[1]),
                np.clip(cy + 0.5 * h * k2y, y_bounds[0], y_bounds[1]),
                np.clip(cz + 0.5 * h * k2z, z_clamp_range[0], z_clamp_range[1]),
            )
            k4x, k4y, k4z = _vel_p(
                ts + dt_t,
                np.clip(cx + h * k3x, x_bounds[0], x_bounds[1]),
                np.clip(cy + h * k3y, y_bounds[0], y_bounds[1]),
                np.clip(cz + h * k3z, z_clamp_range[0], z_clamp_range[1]),
            )
            vx = (k1x + 2.0 * k2x + 2.0 * k3x + k4x) / 6.0
            vy = (k1y + 2.0 * k2y + 2.0 * k3y + k4y) / 6.0
            vz = (k1z + 2.0 * k2z + 2.0 * k3z + k4z) / 6.0
            cx = (cx + h * vx).astype(np.float32)
            cy = (cy + h * vy).astype(np.float32)
            cz = np.clip(cz + h * vz, z_clamp_range[0], z_clamp_range[1]).astype(np.float32)
            last_spd = np.hypot(vx, vy)

        nx_p, ny_p, nz_p = cx, cy, cz
        spd = last_spd
        stagnant_steps = np.where((spd < 0.08) | _is_solid(nx_p, ny_p), stagnant_steps + 1, 0)
        age += 1

        px, py, pz = nx_p, ny_p, nz_p

        # Shift history buffer left by 1 and write current head at -1
        hist[:-1] = hist[1:]
        hist[-1, :, 0] = px
        hist[-1, :, 1] = py
        hist[-1, :, 2] = pz
        hist_spd[:-1] = hist_spd[1:]
        # Map actual pedestrian-height LES speed range [0.5..4.2 m/s] -> [0..1] for vivid wake vs jet contrast
        hist_spd[-1] = np.clip((spd - 0.5) / 3.7, 0.0, 1.0).astype(np.float32)

        # Re-seed exited, trapped, solid-hitting, or aged-out particles cleanly (reset entire trail!)
        reseed = (
            (px < x_bounds[0])
            | (px > x_bounds[1])
            | (py < y_bounds[0])
            | (py > y_bounds[1])
            | (stagnant_steps >= 40)
            | (age >= max_age)
            | _is_solid(px, py)
        )
        if np.any(reseed):
            n_r = int(reseed.sum())
            rx, ry, rz = _seed_fluid_positions(n_r, inflow_only=True)
            px[reseed] = rx
            py[reseed] = ry
            pz[reseed] = rz
            z_target[reseed] = rz
            age[reseed] = 0
            stagnant_steps[reseed] = 0
            hist[:, reseed, 0] = rx[None, :]
            hist[:, reseed, 1] = ry[None, :]
            hist[:, reseed, 2] = rz[None, :]
            hist_spd[:, reseed] = 0.5

    # Pre-warm so curved trails are fully populated around buildings & wakes at frame 1
    prewarm_steps = max(hist_len + 24, 60)
    for _ in range(prewarm_steps):
        _advance_step(0.0)

    trails = np.empty((n_frames, n_particles, n_trail_pts, 3), dtype=np.float16)
    speeds = np.empty((n_frames, n_particles, n_trail_pts), dtype=np.float16)
    for fidx in range(n_frames):
        # Record curved trail: oldest (0) -> newest head (n_trail_pts - 1)
        for p_i, h_i in enumerate(sample_offsets):
            trails[fidx, :, p_i, :] = hist[h_i].astype(np.float16)
            speeds[fidx, :, p_i] = hist_spd[h_i].astype(np.float16)
        t_float = fidx / float(max(substeps, 1))
        _advance_step(t_float)

    npz_path = out_dir / "flow_particles.npz"
    np.savez(npz_path, trails=trails, speeds=speeds)
    return {
        "flow_particles_npz": str(npz_path),
        "n_particles": int(n_particles),
        "n_trail_pts": int(n_trail_pts),
        "n_frames": int(n_frames),
        "trail_duration_s": round(float((hist_len - 1) * dt_frame), 3),
        "x_bounds": [round(float(x_bounds[0]), 2), round(float(x_bounds[1]), 2)],
        "y_bounds": [round(float(y_bounds[0]), 2), round(float(y_bounds[1]), 2)],
        "z_clamp_range": list(z_clamp_range),
    }


def _infer_uniform_z_cap(zt: np.ndarray, stretch_tol: float = 1.05) -> float:
    """Return the top elevation of the uniform-dz portion of `zt` (or `zt[-1]` if uniform)."""
    if len(zt) <= 2:
        return float(zt[-1])
    diffs = np.diff(zt.astype(np.float64))
    dz0 = float(diffs[0])
    if dz0 <= 0.0:
        return float(zt[-1])
    stretched = np.where(diffs > dz0 * stretch_tol)[0]
    if stretched.size > 0:
        return float(zt[int(stretched[0])])
    return float(zt[-1])


def _build_uniform_z_interp(zt: np.ndarray, dz: float = 1.0, z_max_cap: Optional[float] = None):
    """Precompute linear interpolation weights mapping k-slice `zt` to a uniform `dz` grid.

    When `z_max_cap` is None, the upper bound is derived automatically from the
    uniform-spacing region of `zt` (where consecutive `dz` stays within 5% of `dz[0]`).
    """
    z0 = float(zt[0])
    cap = _infer_uniform_z_cap(zt) if z_max_cap is None else float(z_max_cap)
    z1 = min(float(zt[-1]), cap)
    if z1 <= z0 + 1e-6 or len(zt) <= 1:
        z_uni = np.array([z0], dtype=np.float64)
        ik0 = np.zeros(1, dtype=np.int32)
        ik1 = np.zeros(1, dtype=np.int32)
        wz = np.zeros(1, dtype=np.float32)
        return z_uni, ik0, ik1, wz

    n_z = max(2, int(round((z1 - z0) / dz)) + 1)
    z_uni = np.linspace(z0, z0 + (n_z - 1) * dz, n_z, dtype=np.float64)
    z_uni = np.minimum(z_uni, float(zt[-1]))
    ik1 = np.clip(np.searchsorted(zt, z_uni), 1, len(zt) - 1).astype(np.int32)
    ik0 = (ik1 - 1).astype(np.int32)
    denom = np.maximum(zt[ik1] - zt[ik0], 1e-6)
    wz = np.clip((z_uni - zt[ik0]) / denom, 0.0, 1.0).astype(np.float32)
    return z_uni, ik0, ik1, wz


def _eval_uniform_z(arr_kyx: np.ndarray, ik0: np.ndarray, ik1: np.ndarray, wz: np.ndarray) -> np.ndarray:
    """Linearly interpolate a `(K, Y, X)` k-slice field onto the uniform `(Nz, Y, X)` grid."""
    w3 = wz[:, None, None]
    return ((1.0 - w3) * arr_kyx[ik0] + w3 * arr_kyx[ik1]).astype(np.float32)


def _load_solid_3d(
    case_dir: Optional[Path],
    kslices: Dict[str, Any],
    z_uni: np.ndarray,
    ik0: np.ndarray,
    ik1: np.ndarray,
    wz: np.ndarray,
) -> np.ndarray:
    """Build exact 3D solid building mask `(Nz, Ny, Nx)` from `solid_c.txt` + k-slice speed."""
    nz = len(z_uni)
    ny = len(kslices["yt"])
    nx = len(kslices["xt"])
    solid_3d = np.zeros((nz, ny, nx), dtype=bool)

    if case_dir is not None:
        solid_txt = Path(case_dir) / "solid_c.txt"
        if solid_txt.is_file():
            pts = np.loadtxt(solid_txt, comments="#", dtype=np.int32)
            if pts.ndim == 2 and pts.shape[1] >= 3:
                ii = pts[:, 0] - 1
                jj = pts[:, 1] - 1
                kk = pts[:, 2] - 1
                # Map native simulation k-index to physical height z when prof.inp.* exists,
                # so high-res grids (e.g. dz=0.25 m) map accurately onto uniform z_uni (dz=1.0 m).
                zt_sim: Optional[np.ndarray] = None
                prof_files = sorted(Path(case_dir).glob("prof.inp.*"))
                if prof_files:
                    try:
                        z_list = []
                        for ln in prof_files[0].read_text(encoding="utf-8").splitlines():
                            s = ln.strip()
                            if not s or s.startswith("#"):
                                continue
                            z_list.append(float(s.split()[0]))
                        if z_list:
                            zt_sim = np.asarray(z_list, dtype=np.float64)
                    except Exception:
                        zt_sim = None
                if zt_sim is not None and len(z_uni) > 1:
                    dz_u = float(z_uni[1] - z_uni[0])
                    z0_u = float(z_uni[0])
                    valid_k = (kk >= 0) & (kk < len(zt_sim))
                    ii = ii[valid_k]
                    jj = jj[valid_k]
                    z_vals = zt_sim[kk[valid_k]]
                    iz = np.rint((z_vals - z0_u) / max(dz_u, 1e-6)).astype(np.int32)
                    valid = (ii >= 0) & (ii < nx) & (jj >= 0) & (jj < ny) & (iz >= 0) & (iz < nz)
                    solid_3d[iz[valid], jj[valid], ii[valid]] = True
                else:
                    valid = (ii >= 0) & (ii < nx) & (jj >= 0) & (jj < ny) & (kk >= 0) & (kk < nz)
                    solid_3d[kk[valid], jj[valid], ii[valid]] = True

    # Union with near-zero mean speed directly from k-slices
    stride_t = max(1, len(kslices["time"]) // 24)
    u_sub = kslices["u"][::stride_t]
    v_sub = kslices["v"][::stride_t]
    w_sub = kslices["w"][::stride_t]
    mean_spd_k = np.mean(np.sqrt(u_sub * u_sub + v_sub * v_sub + w_sub * w_sub), axis=0)
    mean_spd_z = _eval_uniform_z(mean_spd_k, ik0, ik1, wz)
    solid_3d |= (mean_spd_z < 1e-4)
    return solid_3d


def _trilinear_vec_grid(
    fld: np.ndarray,
    x: np.ndarray,
    y: np.ndarray,
    z: np.ndarray,
    x0: float,
    y0: float,
    z0: float,
    dx: float,
    dy: float,
    dz: float,
) -> np.ndarray:
    """Vectorized trilinear interpolation on uniform 3D `(Nz, Ny, Nx)` grid."""
    nz, ny, nx = fld.shape
    fx = np.clip((x - x0) / max(dx, 1e-6), 0.0, max(nx - 1.0001, 0.0))
    fy = np.clip((y - y0) / max(dy, 1e-6), 0.0, max(ny - 1.0001, 0.0))
    fz = np.clip((z - z0) / max(dz, 1e-6), 0.0, max(nz - 1.0001, 0.0))

    ix0 = fx.astype(np.int32); iy0 = fy.astype(np.int32); iz0 = fz.astype(np.int32)
    ix1 = np.minimum(ix0 + 1, nx - 1)
    iy1 = np.minimum(iy0 + 1, ny - 1)
    iz1 = np.minimum(iz0 + 1, nz - 1)
    wx = (fx - ix0).astype(np.float32)
    wy = (fy - iy0).astype(np.float32)
    wz = (fz - iz0).astype(np.float32)

    c000 = fld[iz0, iy0, ix0]; c100 = fld[iz0, iy0, ix1]
    c010 = fld[iz0, iy1, ix0]; c110 = fld[iz0, iy1, ix1]
    c001 = fld[iz1, iy0, ix0]; c101 = fld[iz1, iy0, ix1]
    c011 = fld[iz1, iy1, ix0]; c111 = fld[iz1, iy1, ix1]

    c00 = c000 * (1.0 - wx) + c100 * wx
    c10 = c010 * (1.0 - wx) + c110 * wx
    c01 = c001 * (1.0 - wx) + c101 * wx
    c11 = c011 * (1.0 - wx) + c111 * wx
    c0 = c00 * (1.0 - wy) + c10 * wy
    c1 = c01 * (1.0 - wy) + c11 * wy
    return (c0 * (1.0 - wz) + c1 * wz).astype(np.float32)


def export_flow_ribbons(
    kslices: Dict[str, Any],
    out_dir: Path,
    *,
    case_dir: Optional[Path] = None,
    stl_path: Optional[Path] = None,
    emitters: Optional[Sequence[Tuple[float, float, float]]] = None,
    n_spine_nodes: int = 56,
    ribbon_duration_s: float = 7.2,
    travel_cycle_s: float = 26.0,
    n_pulses_per_lane: Optional[int] = None,
    twist_gain: float = 2.2,
    substeps: int = 2,
) -> Dict[str, Any]:
    """Export rake-seeded, finite-lifetime, RK4-integrated 3D twisting LES flow ribbons.

    Seeds 2 parallel upwind rakes (z = 2.6 m and z = 6.2 m, strictly below building roofs
    and strictly inland behind the palm belt) and releases periodic discrete finite-length
    strokes (~7.2 s / ~25-35 m long) that march in parallel formation from WSW, glide
    smoothly around building corners (strictly respecting exact 2D building SDF boundaries
    — ZERO ribbons entering or passing over buildings!), accelerate through every
    inter-letter gap, and twist via Lagrangian streamwise vorticity into leeward wakes
    (order -> turbulence).
    """
    xt = kslices["xt"]
    yt = kslices["yt"]
    zt = kslices["zt"]
    times = kslices["time"]
    T = len(times)
    dt_snap = float(np.median(np.diff(times))) if T > 1 else 1.0 / 12.0
    dt_frame = dt_snap / float(max(substeps, 1))
    n_frames = (T - 1) * substeps + 1

    dx = float(xt[1] - xt[0]) if len(xt) > 1 else 1.0
    dy = float(yt[1] - yt[0]) if len(yt) > 1 else 1.0
    x0_g, y0_g = float(xt[0]), float(yt[0])
    nx, ny = len(xt), len(yt)

    z_uni, ik0, ik1, wz_z = _build_uniform_z_interp(zt, dz=1.0, z_max_cap=24.5)
    dz = float(z_uni[1] - z_uni[0]) if len(z_uni) > 1 else 1.0
    z0_g = float(z_uni[0])
    nz = len(z_uni)

    solid_3d = _load_solid_3d(case_dir, kslices, z_uni, ik0, ik1, wz_z)
    footprint_2d, sdf_2d, nx_wall, ny_wall = _build_footprint_sdf_2d(
        kslices, stl_path=stl_path, solid_3d=solid_3d
    )

    x_span = float(xt[-1] - xt[0])
    y_span = float(yt[-1] - yt[0])
    z_span = float(z_uni[-1] - z_uni[0])
    is_full_city = (x_span >= 120.0 and y_span >= 80.0 and z_span >= 8.0)

    if emitters is None:
        if is_full_city:
            # 3 parallel upwind rakes strictly inland behind the north palm row (y >= 43 m)
            # and strictly SDF-occluded around ALL building footprints (ZERO ribbons over/inside letters!).
            # West rake (x=42) + South promenade rake (y=43) feed laminar bands through every gap & wake!
            lanes: List[List[float]] = []
            # Lower rake (z = 2.6 m): 8 West + 9 South = 17 lanes
            for yy in np.linspace(43.0, 85.0, 8):
                lanes.append([42.0, float(yy), 2.6])
            for xx in np.linspace(58.0, 198.0, 9):
                lanes.append([float(xx), 43.0, 2.6])
            # Mid-canyon rake (z = 6.2 m): 6 West + 7 South = 13 lanes
            for yy in np.linspace(46.0, 82.0, 6):
                lanes.append([42.0, float(yy), 6.2])
            for xx in np.linspace(66.0, 190.0, 7):
                lanes.append([float(xx), 43.0, 6.2])
            # Upper-canyon rake (z = 10.5 m, visible above 22-34 deg sightline in wakes, SDF-occluded around all letters!):
            for yy in np.linspace(48.0, 84.0, 5):
                lanes.append([42.0, float(yy), 10.5])
            for xx in np.linspace(78.0, 194.0, 6):
                lanes.append([float(xx), 43.0, 10.5])
            lanes_arr = np.asarray(lanes, dtype=np.float32)
        else:
            # Generic domain scaling for unit tests / smaller runs
            xs_e = np.linspace(x0_g + 0.10 * x_span, x0_g + 0.25 * x_span, 3)
            ys_e = np.linspace(y0_g + 0.22 * y_span, y0_g + 0.78 * y_span, 3)
            zs_e = np.linspace(z0_g + 0.25 * z_span, z0_g + 0.65 * z_span, 2)
            lanes_arr = np.array(
                [[float(xe), float(ye), float(ze)] for ze in zs_e for xe, ye in zip(xs_e, ys_e)],
                dtype=np.float32,
            )
    else:
        lanes_arr = np.asarray(emitters, dtype=np.float32)

    n_lanes = len(lanes_arr)
    n_pulses = int(n_pulses_per_lane) if n_pulses_per_lane is not None else (2 if is_full_city else 1)
    n_ribbons = n_lanes * n_pulses

    # Expand per-stroke emitter origins & staggered launch phases (coherent parallel wavefronts!)
    stroke_origin = np.repeat(lanes_arr, n_pulses, axis=0).astype(np.float32)  # (M, 3)
    stroke_z0 = stroke_origin[:, 2].copy()
    K = int(n_spine_nodes)
    L_buf = max(K, int(round(ribbon_duration_s / max(dt_frame, 1e-6))) + 1)
    sample_idx = np.round(np.linspace(0, L_buf - 1, K)).astype(np.int32)

    cycle_s = float(travel_cycle_s) if is_full_city else max(2.2 * float(ribbon_duration_s), 1.5)
    n_cycle = max(L_buf + 8, int(round(cycle_s / max(dt_frame, 1e-6))))

    age_f = np.zeros(n_ribbons, dtype=np.int32)
    for li in range(n_lanes):
        lane_ripple = int(round(0.45 * math.sin(li * 0.85) / max(dt_frame, 1e-6)))
        for pi in range(n_pulses):
            m = li * n_pulses + pi
            age_f[m] = (int(round(pi * n_cycle / float(n_pulses))) + lane_ripple) % n_cycle

    x_lo, x_hi = float(xt[0]) + 1.0, float(xt[-1]) - 1.5
    y_lo, y_hi = float(yt[0]) + 1.0, float(yt[-1]) - 1.5
    z_lo = max(float(z_uni[0]) + 0.35, 1.10)
    z_hi = min(float(z_uni[-1]) - 0.5, 13.5 if is_full_city else float(z_uni[-1]) - 0.3)
    z_hi = max(z_hi, z_lo + 0.4)

    snap_cache: Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}

    def _get_snap(ti: int):
        ti = max(0, min(T - 1, ti))
        if ti in snap_cache:
            return snap_cache[ti]
        for old_k in list(snap_cache.keys()):
            if abs(old_k - ti) > 1:
                del snap_cache[old_k]
        u3 = _eval_uniform_z(kslices["u"][ti], ik0, ik1, wz_z)
        v3 = _eval_uniform_z(kslices["v"][ti], ik0, ik1, wz_z)
        w3 = _eval_uniform_z(kslices["w"][ti], ik0, ik1, wz_z)
        u3[solid_3d] = 0.0
        v3[solid_3d] = 0.0
        w3[solid_3d] = 0.0
        if nz >= 2 and ny >= 2 and nx >= 2:
            du_dz, du_dy, du_dx = np.gradient(u3, dz, dy, dx)
            dv_dz, dv_dy, dv_dx = np.gradient(v3, dz, dy, dx)
            dw_dz, dw_dy, dw_dx = np.gradient(w3, dz, dy, dx)
            ox = ndimage.gaussian_filter((dw_dy - dv_dz).astype(np.float32), sigma=0.7)
            oy = ndimage.gaussian_filter((du_dz - dw_dx).astype(np.float32), sigma=0.7)
            oz = ndimage.gaussian_filter((dv_dx - du_dy).astype(np.float32), sigma=0.7)
        else:
            ox = np.zeros_like(u3)
            oy = np.zeros_like(u3)
            oz = np.zeros_like(u3)
        tup = (u3, v3, w3, ox, oy, oz)
        snap_cache[ti] = tup
        return tup

    def _sample_vel_wall_safe(t_float: float, px: np.ndarray, py: np.ndarray, pz: np.ndarray):
        ti = min(int(t_float), T - 2) if T > 1 else 0
        wt = float(t_float - ti) if T > 1 else 0.0
        u0, v0, w0, _, _, _ = _get_snap(ti)
        ux = _trilinear_vec_grid(u0, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
        uy = _trilinear_vec_grid(v0, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
        uz = _trilinear_vec_grid(w0, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
        if T > 1 and wt > 1e-6:
            u1, v1, w1, _, _, _ = _get_snap(ti + 1)
            ux = (1.0 - wt) * ux + wt * _trilinear_vec_grid(u1, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
            uy = (1.0 - wt) * uy + wt * _trilinear_vec_grid(v1, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
            uz = (1.0 - wt) * uz + wt * _trilinear_vec_grid(w1, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)

        # Gentle vertical restoring toward canyon stratum + smooth SDF tangential wall-glide
        uz = 0.50 * uz + 0.14 * (stroke_z0 - pz)
        d_w = _bilinear_2d(sdf_2d, px, py, x0_g, y0_g, dx, dy)
        near = d_w < 2.25
        if np.any(near):
            wnx = _bilinear_2d(nx_wall, px[near], py[near], x0_g, y0_g, dx, dy)
            wny = _bilinear_2d(ny_wall, px[near], py[near], x0_g, y0_g, dx, dy)
            vn = ux[near] * wnx + uy[near] * wny
            inward = np.minimum(vn, 0.0)
            w_p = np.clip((2.25 - d_w[near]) / 1.15, 0.0, 1.0)
            ux[near] -= w_p * inward * wnx
            uy[near] -= w_p * inward * wny
            # Smooth outward glide cushion inside 1.15 m so ribbons wrap cleanly around corners into gaps!
            push = np.maximum(0.0, 1.15 - d_w[near]) * 3.0
            ux[near] += push * wnx
            uy[near] += push * wny
            # Gentle tangential slip at dead-center windward stagnation points so bands split cleanly into gaps
            tx = -wny
            ty = wnx
            t_align = np.where((tx * 0.9239 + ty * 0.3827) >= 0.0, 1.0, -1.0)
            vt = (ux[near] * tx + uy[near] * ty) * t_align
            need_slip = (d_w[near] < 1.65) & (np.abs(vt) < 0.75)
            if np.any(need_slip):
                slip = np.where(need_slip, 0.75 * t_align * w_p, 0.0)
                ux[near] += slip * tx
                uy[near] += slip * ty
            # Prevent ribbons from climbing up over letter roofs at walls
            uz[near] = np.minimum(uz[near], 0.08)
        return ux, uy, uz

    def _sample_vort(t_float: float, px: np.ndarray, py: np.ndarray, pz: np.ndarray):
        ti = min(int(t_float), T - 2) if T > 1 else 0
        wt = float(t_float - ti) if T > 1 else 0.0
        _, _, _, ox0, oy0, oz0 = _get_snap(ti)
        omx = _trilinear_vec_grid(ox0, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
        omy = _trilinear_vec_grid(oy0, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
        omz = _trilinear_vec_grid(oz0, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
        if T > 1 and wt > 1e-6:
            _, _, _, ox1, oy1, oz1 = _get_snap(ti + 1)
            omx = (1.0 - wt) * omx + wt * _trilinear_vec_grid(ox1, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
            omy = (1.0 - wt) * omy + wt * _trilinear_vec_grid(oy1, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
            omz = (1.0 - wt) * omz + wt * _trilinear_vec_grid(oz1, px, py, pz, x0_g, y0_g, z0_g, dx, dy, dz)
        return omx, omy, omz

    buf_x = np.repeat(stroke_origin[:, 0:1], L_buf, axis=1).astype(np.float32)
    buf_y = np.repeat(stroke_origin[:, 1:2], L_buf, axis=1).astype(np.float32)
    buf_z = np.repeat(stroke_origin[:, 2:3], L_buf, axis=1).astype(np.float32)
    buf_th = np.zeros((n_ribbons, L_buf), dtype=np.float32)
    buf_spd = np.full((n_ribbons, L_buf), 0.5, dtype=np.float32)
    buf_ok = np.zeros((n_ribbons, L_buf), dtype=np.float32)
    buf_ok[:, 0] = 1.0

    head_x = stroke_origin[:, 0].copy()
    head_y = stroke_origin[:, 1].copy()
    head_z = stroke_origin[:, 2].copy()
    head_th = np.zeros(n_ribbons, dtype=np.float32)
    stalled = np.zeros(n_ribbons, dtype=bool)
    stall_age = np.zeros(n_ribbons, dtype=np.int32)
    slow_streak = np.zeros(n_ribbons, dtype=np.int32)
    fade_frames = max(4, int(round(0.95 / max(dt_frame, 1e-6))))
    birth_frames = max(4, int(round(0.80 / max(dt_frame, 1e-6))))

    def _reset_strokes(mask: np.ndarray) -> None:
        if not np.any(mask):
            return
        ox = stroke_origin[mask, 0]
        oy = stroke_origin[mask, 1]
        oz = stroke_origin[mask, 2]
        head_x[mask] = ox
        head_y[mask] = oy
        head_z[mask] = oz
        head_th[mask] = 0.0
        stalled[mask] = False
        stall_age[mask] = 0
        slow_streak[mask] = 0
        buf_x[mask] = ox[:, None]
        buf_y[mask] = oy[:, None]
        buf_z[mask] = oz[:, None]
        buf_th[mask] = 0.0
        buf_spd[mask] = 0.5
        buf_ok[mask] = 0.0
        buf_ok[mask, 0] = 1.0

    def _step_strokes(t_float: float) -> None:
        nonlocal head_x, head_y, head_z, head_th, age_f, stalled, stall_age, slow_streak
        age_f = (age_f + 1) % n_cycle
        relaunch = (age_f == 0)
        _reset_strokes(relaunch)

        n_rk = 4
        h = dt_frame / float(n_rk)
        dt_t = (1.0 / float(max(substeps, 1))) / float(n_rk)
        cx, cy, cz = head_x.copy(), head_y.copy(), head_z.copy()
        vx_last = np.zeros_like(cx)
        vy_last = np.zeros_like(cy)
        vz_last = np.zeros_like(cz)

        for si in range(n_rk):
            ts = t_float + si * dt_t
            k1x, k1y, k1z = _sample_vel_wall_safe(ts, cx, cy, cz)
            k2x, k2y, k2z = _sample_vel_wall_safe(
                ts + 0.5 * dt_t,
                np.clip(cx + 0.5 * h * k1x, x_lo, x_hi),
                np.clip(cy + 0.5 * h * k1y, y_lo, y_hi),
                np.clip(cz + 0.5 * h * k1z, z_lo, z_hi),
            )
            k3x, k3y, k3z = _sample_vel_wall_safe(
                ts + 0.5 * dt_t,
                np.clip(cx + 0.5 * h * k2x, x_lo, x_hi),
                np.clip(cy + 0.5 * h * k2y, y_lo, y_hi),
                np.clip(cz + 0.5 * h * k2z, z_lo, z_hi),
            )
            k4x, k4y, k4z = _sample_vel_wall_safe(
                ts + dt_t,
                np.clip(cx + h * k3x, x_lo, x_hi),
                np.clip(cy + h * k3y, y_lo, y_hi),
                np.clip(cz + h * k3z, z_lo, z_hi),
            )
            vx = (k1x + 2.0 * k2x + 2.0 * k3x + k4x) / 6.0
            vy = (k1y + 2.0 * k2y + 2.0 * k3y + k4y) / 6.0
            vz = (k1z + 2.0 * k2z + 2.0 * k3z + k4z) / 6.0
            cand_x = (cx + h * vx).astype(np.float32)
            cand_y = (cy + h * vy).astype(np.float32)
            cand_z = np.clip(cz + h * vz, z_lo, z_hi).astype(np.float32)

            # Enforce hard minimum clearance 0.78 m from any building footprint via outward projection!
            d_cand = _bilinear_2d(sdf_2d, cand_x, cand_y, x0_g, y0_g, dx, dy)
            too_close = (~stalled) & (d_cand < 0.78)
            if np.any(too_close):
                wnx = _bilinear_2d(nx_wall, cand_x[too_close], cand_y[too_close], x0_g, y0_g, dx, dy)
                wny = _bilinear_2d(ny_wall, cand_x[too_close], cand_y[too_close], x0_g, y0_g, dx, dy)
                need_out = (0.82 - d_cand[too_close])
                cand_x[too_close] += need_out * wnx
                cand_y[too_close] += need_out * wny
                d_cand = _bilinear_2d(sdf_2d, cand_x, cand_y, x0_g, y0_g, dx, dy)

            exited = (cand_x < x_lo) | (cand_x > x_hi) | (cand_y < y_lo) | (cand_y > y_hi)
            still_inside = d_cand < 0.55
            stalled |= (~stalled) & (exited | still_inside)

            move_ok = ~stalled
            cx = np.where(move_ok, cand_x, cx)
            cy = np.where(move_ok, cand_y, cy)
            cz = np.where(move_ok, cand_z, cz)
            vx_last = vx
            vy_last = vy
            vz_last = vz

        head_x = cx
        head_y = cy
        head_z = cz

        spd_h = np.hypot(vx_last, vy_last)
        slow_streak = np.where((~stalled) & (spd_h < 0.14), slow_streak + 1, 0)
        stalled |= (slow_streak >= 18)

        omx, omy, omz = _sample_vort(t_float, head_x, head_y, head_z)
        spd = np.sqrt(vx_last * vx_last + vy_last * vy_last + vz_last * vz_last)
        omega_s = (omx * vx_last + omy * vy_last + omz * vz_last) / np.maximum(spd, 0.35)
        dth = np.clip(twist_gain * 0.5 * omega_s * dt_frame, -0.25, 0.25)
        head_th = np.where(~stalled, head_th + dth, head_th).astype(np.float32)
        spd_norm = np.clip((spd - 0.6) / 4.0, 0.0, 1.0).astype(np.float32)

        stall_age = np.where(stalled, stall_age + 1, 0)

        buf_x[:, 1:] = buf_x[:, :-1]
        buf_y[:, 1:] = buf_y[:, :-1]
        buf_z[:, 1:] = buf_z[:, :-1]
        buf_th[:, 1:] = buf_th[:, :-1]
        buf_spd[:, 1:] = buf_spd[:, :-1]
        buf_ok[:, 1:] = buf_ok[:, :-1]

        buf_x[:, 0] = head_x
        buf_y[:, 0] = head_y
        buf_z[:, 0] = head_z
        buf_th[:, 0] = head_th
        buf_spd[:, 0] = np.where(~stalled, spd_norm, buf_spd[:, 1])
        buf_ok[:, 0] = np.where(~stalled, 1.0, 0.0).astype(np.float32)

    # Pre-warm for a full cycle so staggered rake strokes populate promenade, gaps, and wakes from frame 1
    for _ in range(n_cycle):
        _step_strokes(0.0)

    def _compute_bishop_binormals(P: np.ndarray, th_arr: np.ndarray) -> np.ndarray:
        """Vectorized Bishop parallel-transport + streamwise-twist unit width vectors `(M, K, 3)`."""
        M_r, K_r, _ = P.shape
        T_v = np.empty((M_r, K_r, 3), dtype=np.float64)
        T_v[:, 0, :] = P[:, 0, :] - P[:, 1, :]
        T_v[:, -1, :] = P[:, -2, :] - P[:, -1, :]
        T_v[:, 1:-1, :] = P[:, :-2, :] - P[:, 2:, :]
        t_norm = np.linalg.norm(T_v, axis=-1, keepdims=True)
        valid_t = t_norm[:, :, 0] > 1e-4
        T_v = np.where(valid_t[:, :, None], T_v / np.maximum(t_norm, 1e-8), 0.0)
        last_t = np.broadcast_to(np.array([0.9239, 0.3827, 0.0], dtype=np.float64), (M_r, 3)).copy()
        for k in range(K_r):
            vk = valid_t[:, k]
            last_t = np.where(vk[:, None], T_v[:, k, :], last_t)
            T_v[:, k, :] = last_t

        t0 = T_v[:, 0, :]
        up = np.where(
            (np.abs(t0[:, 2]) > 0.92)[:, None],
            np.array([0.0, 1.0, 0.0], dtype=np.float64),
            np.array([0.0, 0.0, 1.0], dtype=np.float64),
        )
        n_ref = np.cross(up, t0)
        n_ref /= np.maximum(np.linalg.norm(n_ref, axis=-1, keepdims=True), 1e-8)
        b_ref = np.cross(t0, n_ref)
        b_ref /= np.maximum(np.linalg.norm(b_ref, axis=-1, keepdims=True), 1e-8)

        binorm = np.empty((M_r, K_r, 3), dtype=np.float32)
        for k in range(K_r):
            if k > 0:
                t_prev = T_v[:, k - 1, :]
                t_curr = T_v[:, k, :]
                rot_ax = np.cross(t_prev, t_curr)
                sin_a = np.linalg.norm(rot_ax, axis=-1, keepdims=True)
                do_rot = sin_a[:, 0] > 1e-7
                if np.any(do_rot):
                    ax = rot_ax[do_rot] / sin_a[do_rot]
                    cos_a = np.clip(np.sum(t_prev[do_rot] * t_curr[do_rot], axis=-1, keepdims=True), -1.0, 1.0)
                    ang = np.arctan2(sin_a[do_rot], cos_a)
                    ca, sa = np.cos(ang), np.sin(ang)
                    nr = n_ref[do_rot]
                    n_ref[do_rot] = (
                        nr * ca
                        + np.cross(ax, nr) * sa
                        + ax * np.sum(ax * nr, axis=-1, keepdims=True) * (1.0 - ca)
                    )
                n_ref = n_ref - np.sum(n_ref * t_curr, axis=-1, keepdims=True) * t_curr
                n_ref /= np.maximum(np.linalg.norm(n_ref, axis=-1, keepdims=True), 1e-8)
                b_ref = np.cross(t_curr, n_ref)
                b_ref /= np.maximum(np.linalg.norm(b_ref, axis=-1, keepdims=True), 1e-8)

            th_k = th_arr[:, k].astype(np.float64)[:, None]
            w_dir = np.cos(th_k) * n_ref + np.sin(th_k) * b_ref
            binorm[:, k, :] = w_dir.astype(np.float32)
        return binorm

    # Precompute smooth longitudinal head/tail fade envelope over u in [0..1]
    u_nodes = np.linspace(0.0, 1.0, K, dtype=np.float32)
    end_env = (
        0.5 * (1.0 - np.cos(np.pi * np.minimum(u_nodes / 0.18, 1.0)))
        * 0.5 * (1.0 - np.cos(np.pi * np.minimum((1.0 - u_nodes) / 0.22, 1.0)))
    ).astype(np.float32)  # (K,)

    pos_out = np.empty((n_frames, n_ribbons, K, 3), dtype=np.float16)
    binorm_out = np.empty((n_frames, n_ribbons, K, 3), dtype=np.float16)
    twist_out = np.empty((n_frames, n_ribbons, K), dtype=np.float16)
    speed_out = np.empty((n_frames, n_ribbons, K), dtype=np.float16)
    alpha_out = np.empty((n_frames, n_ribbons, K), dtype=np.float16)
    n_inside_verts = 0

    for fidx in range(n_frames):
        P = np.stack([buf_x[:, sample_idx], buf_y[:, sample_idx], buf_z[:, sample_idx]], axis=-1)
        th_s = buf_th[:, sample_idx].copy()
        sp_s = buf_spd[:, sample_idx].copy()
        ok_s = buf_ok[:, sample_idx].copy()

        # Collision-safe Laplacian smoothing (only moves points that stay strictly in fluid > 0.70 m!)
        for _ in range(3):
            P_cand = 0.25 * P[:, :-2, :] + 0.5 * P[:, 1:-1, :] + 0.25 * P[:, 2:, :]
            d_cand = _bilinear_2d(
                sdf_2d, P_cand[:, :, 0].ravel(), P_cand[:, :, 1].ravel(), x0_g, y0_g, dx, dy
            ).reshape(n_ribbons, K - 2)
            safe = (d_cand > 0.70) & (ok_s[:, 1:-1] > 0.5)
            P[:, 1:-1, :] = np.where(safe[:, :, None], P_cand, P[:, 1:-1, :])
            th_s[:, 1:-1] = 0.25 * th_s[:, :-2] + 0.5 * th_s[:, 1:-1] + 0.25 * th_s[:, 2:]
            sp_s[:, 1:-1] = 0.25 * sp_s[:, :-2] + 0.5 * sp_s[:, 1:-1] + 0.25 * sp_s[:, 2:]

        # Lifecycle & strict building-clearance alpha envelope
        birth_a = np.clip(age_f / float(birth_frames), 0.0, 1.0).astype(np.float32)
        cycle_a = np.clip((n_cycle - 1 - age_f) / float(fade_frames), 0.0, 1.0).astype(np.float32)
        stall_a = np.where(stalled, np.clip(1.0 - stall_age / float(fade_frames), 0.0, 1.0), 1.0).astype(np.float32)
        stroke_a = (birth_a * cycle_a * stall_a)[:, None]  # (M, 1)

        d_nodes = _bilinear_2d(
            sdf_2d, P[:, :, 0].ravel(), P[:, :, 1].ravel(), x0_g, y0_g, dx, dy
        ).reshape(n_ribbons, K)
        clear_a = np.clip((d_nodes - 0.45) / 0.35, 0.0, 1.0).astype(np.float32)
        a_final = (stroke_a * end_env[None, :] * ok_s * clear_a).astype(np.float32)

        # Verify ZERO active nodes inside building footprint
        if np.any(footprint_2d):
            ix_c = np.clip(np.round((P[:, :, 0] - x0_g) / max(dx, 1e-6)).astype(np.int32), 0, nx - 1)
            iy_c = np.clip(np.round((P[:, :, 1] - y0_g) / max(dy, 1e-6)).astype(np.int32), 0, ny - 1)
            n_inside_verts += int(np.sum((a_final > 0.01) & footprint_2d[iy_c, ix_c]))

        bn = _compute_bishop_binormals(P, th_s)
        pos_out[fidx] = P.astype(np.float16)
        binorm_out[fidx] = bn.astype(np.float16)
        twist_out[fidx] = th_s.astype(np.float16)
        speed_out[fidx] = sp_s.astype(np.float16)
        alpha_out[fidx] = a_final.astype(np.float16)

        t_float = fidx / float(max(substeps, 1))
        _step_strokes(t_float)

    npz_path = out_dir / "flow_ribbons.npz"
    np.savez(npz_path, pos=pos_out, binorm=binorm_out, twist=twist_out, speeds=speed_out, alpha=alpha_out)
    return {
        "flow_ribbons_npz": str(npz_path),
        "n_ribbons": int(n_ribbons),
        "n_lanes": int(n_lanes),
        "n_pulses_per_lane": int(n_pulses),
        "n_spine_nodes": int(K),
        "n_frames": int(n_frames),
        "ribbon_duration_s": round(float((L_buf - 1) * dt_frame), 2),
        "travel_cycle_s": round(float(n_cycle * dt_frame), 2),
        "n_inside_building_verts": int(n_inside_verts),
        "mean_abs_twist_deg": round(float(np.degrees(np.mean(np.abs(twist_out.astype(np.float32))))), 1),
    }


def _extract_isosurface_mesh(
    field_zyx: np.ndarray,
    level: float,
    x0: float,
    y0: float,
    z0: float,
    dx: float,
    dy: float,
    dz: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Extract a clean triangulated isosurface mesh `(verts_xyz, faces_tri)` from `(Nz, Ny, Nx)` grid.

    Uses PyVista/VTK FlyingEdges3D (ultra-fast C++ multi-threaded, with light Taubin smooth),
    falling back to `skimage.measure.marching_cubes`, then pure-numpy voxel-surface extraction.
    """
    nz, ny, nx = field_zyx.shape
    if float(field_zyx.max()) <= level or nz < 2 or ny < 2 or nx < 2:
        return np.zeros((0, 3), dtype=np.float32), np.zeros((0, 3), dtype=np.int32)

    # 1. Preferred: PyVista / VTK FlyingEdges3D (already core dependency of uDALES venv!)
    try:
        import pyvista as pv

        grid = pv.ImageData(dimensions=(nx, ny, nz), spacing=(dx, dy, dz), origin=(x0, y0, z0))
        # C-order ravel of (Nz, Ny, Nx) maps index k*(Ny*Nx) + j*Nx + i == VTK (i, j, k) order
        grid.point_data["Q"] = np.ascontiguousarray(field_zyx, dtype=np.float32).ravel(order="C")
        surf = grid.contour(isosurfaces=[float(level)], scalars="Q", method="flying_edges")
        if surf.n_points > 0 and surf.n_cells > 0:
            surf = surf.triangulate()
            try:
                surf = surf.smooth_taubin(n_iter=6, pass_band=0.12)
            except Exception:
                pass
            verts = np.asarray(surf.points, dtype=np.float32)
            faces = np.asarray(surf.faces, dtype=np.int32).reshape(-1, 4)[:, 1:4].copy()
            return verts, faces
        return np.zeros((0, 3), dtype=np.float32), np.zeros((0, 3), dtype=np.int32)
    except Exception:
        pass

    # 2. Fallback: scikit-image marching_cubes
    try:
        from skimage.measure import marching_cubes

        verts_zyx, faces, _, _ = marching_cubes(field_zyx, level=float(level), spacing=(dz, dy, dx))
        verts_xyz = np.empty_like(verts_zyx, dtype=np.float32)
        verts_xyz[:, 0] = x0 + verts_zyx[:, 2]
        verts_xyz[:, 1] = y0 + verts_zyx[:, 1]
        verts_xyz[:, 2] = z0 + verts_zyx[:, 0]
        return verts_xyz, faces.astype(np.int32)
    except Exception:
        pass

    # 3. Last-resort pure-numpy exposed-face voxel hull (zero extra deps)
    mask = field_zyx > level
    ks, js, is_ = np.nonzero(mask)
    if len(ks) == 0:
        return np.zeros((0, 3), dtype=np.float32), np.zeros((0, 3), dtype=np.int32)
    verts_list: List[List[float]] = []
    faces_list: List[List[int]] = []
    # Minimal box faces for exposed voxels
    for k, j, i in zip(ks.tolist(), js.tolist(), is_.tolist()):
        cx, cy, cz = x0 + i * dx, y0 + j * dy, z0 + k * dz
        for axis, d_dir in ((0, -1), (0, 1), (1, -1), (1, 1), (2, -1), (2, 1)):
            nk, nj, ni = k + (d_dir if axis == 2 else 0), j + (d_dir if axis == 1 else 0), i + (d_dir if axis == 0 else 0)
            if 0 <= nk < nz and 0 <= nj < ny and 0 <= ni < nx and mask[nk, nj, ni]:
                continue
            v0 = len(verts_list)
            hx, hy, hz = 0.5 * dx, 0.5 * dy, 0.5 * dz
            if axis == 0:
                px_v = cx + d_dir * hx
                quad = [[px_v, cy - hy, cz - hz], [px_v, cy + hy, cz - hz], [px_v, cy + hy, cz + hz], [px_v, cy - hy, cz + hz]]
            elif axis == 1:
                py_v = cy + d_dir * hy
                quad = [[cx - hx, py_v, cz - hz], [cx + hx, py_v, cz - hz], [cx + hx, py_v, cz + hz], [cx - hx, py_v, cz + hz]]
            else:
                pz_v = cz + d_dir * hz
                quad = [[cx - hx, cy - hy, pz_v], [cx + hx, cy - hy, pz_v], [cx + hx, cy + hy, pz_v], [cx - hx, cy + hy, pz_v]]
            verts_list.extend(quad)
            faces_list.append([v0, v0 + 1, v0 + 2])
            faces_list.append([v0, v0 + 2, v0 + 3])
    return np.asarray(verts_list, dtype=np.float32), np.asarray(faces_list, dtype=np.int32)


def export_q_criterion_meshes(
    kslices: Dict[str, Any],
    out_dir: Path,
    *,
    case_dir: Optional[Path] = None,
    frame_start: int = 155,
    frame_end: int = 275,
    extra_frames: Optional[Sequence[int]] = None,
    q_percentile: float = 97.8,
    smooth_sigma: float = 0.80,
    min_component_voxels: int = 16,
    substeps: int = 2,
) -> Dict[str, Any]:
    """Export Q-criterion translucent vortex isosurface meshes ONLY for the feature window.

    Computes exact Q = 0.5 * (||Omega||^2 - ||S||^2) on a uniform 1 m grid over z = 0.5..35.5 m,
    masks solid buildings + 1-cell wall skin so wall shear never obscures the letters, applies
    light Gaussian smoothing + small-fleck removal, and saves compact per-frame meshes
    `q_iso/q_XXXX.npz` (`verts`, `faces`, `scalar`).
    """
    xt = kslices["xt"]
    yt = kslices["yt"]
    zt = kslices["zt"]
    T = len(kslices["time"])
    n_total_frames = (T - 1) * substeps + 1

    f0 = max(1, min(int(frame_start), n_total_frames))
    f1 = max(f0, min(int(frame_end), n_total_frames))

    dx = float(xt[1] - xt[0]) if len(xt) > 1 else 1.0
    dy = float(yt[1] - yt[0]) if len(yt) > 1 else 1.0
    x0_g, y0_g = float(xt[0]), float(yt[0])

    z_uni, ik0, ik1, wz_z = _build_uniform_z_interp(zt, dz=1.0, z_max_cap=None)
    dz = float(z_uni[1] - z_uni[0]) if len(z_uni) > 1 else 1.0
    z0_g = float(z_uni[0])

    solid_3d = _load_solid_3d(case_dir, kslices, z_uni, ik0, ik1, wz_z)
    wall_skin_3d = ndimage.binary_dilation(solid_3d, iterations=1)

    # Fluid mask excluding buildings + 1-cell wall skin, lowest ground shear, top rim, sea & far dunes
    fluid_mask = ~wall_skin_3d
    if float(z_uni[-1] - z_uni[0]) > 6.0:
        fluid_mask[z_uni <= 2.5, :, :] = False
        fluid_mask[z_uni >= min(float(z_uni[-1]) - 2.0, 29.5), :, :] = False
    if float(xt[-1] - xt[0]) > 40.0:
        fluid_mask[:, :, xt < 14.0] = False
        fluid_mask[:, :, xt > float(xt[-1]) - 10.0] = False
    if float(yt[-1] - yt[0]) > 40.0:
        fluid_mask[:, yt < 40.0, :] = False
        fluid_mask[:, yt > min(float(yt[-1]) - 5.0, 108.0), :] = False

    # Snapshot range needed for frames [f0..f1] + any optional extra_frames (e.g. f=455 tryout comparison)
    target_frames = list(range(f0, f1 + 1))
    if extra_frames:
        for ef in extra_frames:
            efi = int(ef)
            if 1 <= efi <= n_total_frames and efi not in target_frames:
                target_frames.append(efi)
        target_frames.sort()

    needed_tis = set()
    for fnum in target_frames:
        tf = (fnum - 1) / float(max(substeps, 1))
        ti = min(int(tf), T - 2) if T > 1 else 0
        needed_tis.add(ti)
        if T > 1 and (tf - ti) > 1e-6:
            needed_tis.add(min(T - 1, ti + 1))

    q_snaps: Dict[int, np.ndarray] = {}
    spd_snaps: Dict[int, np.ndarray] = {}
    pos_samples: List[np.ndarray] = []
    window_ti_min = max(0, int((f0 - 1) // max(substeps, 1)))
    window_ti_max = min(T - 1, int(math.ceil((f1 - 1) / float(max(substeps, 1)))))

    for ti in sorted(needed_tis):
        u3 = _eval_uniform_z(kslices["u"][ti], ik0, ik1, wz_z)
        v3 = _eval_uniform_z(kslices["v"][ti], ik0, ik1, wz_z)
        w3 = _eval_uniform_z(kslices["w"][ti], ik0, ik1, wz_z)
        u3[solid_3d] = 0.0
        v3[solid_3d] = 0.0
        w3[solid_3d] = 0.0

        du_dz, du_dy, du_dx = np.gradient(u3, dz, dy, dx)
        dv_dz, dv_dy, dv_dx = np.gradient(v3, dz, dy, dx)
        dw_dz, dw_dy, dw_dx = np.gradient(w3, dz, dy, dx)

        s_sq = (
            du_dx * du_dx + dv_dy * dv_dy + dw_dz * dw_dz
            + 0.5 * ((du_dy + dv_dx) ** 2 + (du_dz + dw_dx) ** 2 + (dv_dz + dw_dy) ** 2)
        )
        o_sq = 0.5 * ((du_dy - dv_dx) ** 2 + (du_dz - dw_dx) ** 2 + (dv_dz - dw_dy) ** 2)
        q_raw = (0.5 * (o_sq - s_sq)).astype(np.float32)
        q_m = np.where(fluid_mask, q_raw, 0.0).astype(np.float32)
        if smooth_sigma > 0.0:
            q_m = ndimage.gaussian_filter(q_m, sigma=smooth_sigma).astype(np.float32)
            q_m[~fluid_mask] = 0.0

        q_snaps[ti] = q_m
        spd_snaps[ti] = np.sqrt(u3 * u3 + v3 * v3 + w3 * w3).astype(np.float32)
        if window_ti_min <= ti <= window_ti_max and (ti - window_ti_min) % max(1, (window_ti_max - window_ti_min + 1) // 8) == 0:
            qp = q_m[q_m > 0.0]
            if qp.size > 0:
                pos_samples.append(qp)

    if pos_samples:
        all_pos = np.concatenate(pos_samples)
        q_thresh = float(np.percentile(all_pos, q_percentile))
    else:
        q_thresh = 0.05

    q_dir = out_dir / "q_iso"
    q_dir.mkdir(parents=True, exist_ok=True)
    vert_counts: List[int] = []
    face_counts: List[int] = []
    z_span_norm = max(float(z_uni[-1] - z_uni[0]), 1.0)

    for fnum in target_frames:
        t_float = (fnum - 1) / float(max(substeps, 1))
        ti = min(int(t_float), T - 2) if T > 1 else 0
        wt = float(t_float - ti) if T > 1 else 0.0
        if T > 1 and wt > 1e-6 and (ti + 1) in q_snaps:
            q_f = (1.0 - wt) * q_snaps[ti] + wt * q_snaps[ti + 1]
            spd_f = (1.0 - wt) * spd_snaps[ti] + wt * spd_snaps[ti + 1]
        else:
            q_f = q_snaps[ti]
            spd_f = spd_snaps[ti]

        # Remove tiny disconnected single-voxel speckles so vortex tubes read cleanly
        if min_component_voxels > 1:
            above = q_f > q_thresh
            if np.any(above):
                lbl, n_lbl = ndimage.label(above)
                if n_lbl > 0:
                    counts = np.bincount(lbl.ravel())
                    keep = counts >= min_component_voxels
                    keep[0] = False
                    if np.any(keep):
                        keep_mask = keep[lbl]
                        # Dilate keep_mask by 1 cell so boundary interpolation across q_thresh stays smooth
                        keep_halo = ndimage.binary_dilation(keep_mask, iterations=1)
                        q_clean = np.where(keep_halo, q_f, 0.0).astype(np.float32)
                    else:
                        q_clean = q_f
                else:
                    q_clean = q_f
            else:
                q_clean = q_f
        else:
            q_clean = q_f

        verts, faces = _extract_isosurface_mesh(q_clean, q_thresh, x0_g, y0_g, z0_g, dx, dy, dz)
        if len(verts) > 0:
            v_spd = _trilinear_vec_grid(
                spd_f, verts[:, 0], verts[:, 1], verts[:, 2], x0_g, y0_g, z0_g, dx, dy, dz
            )
            z_norm = np.clip((verts[:, 2] - z0_g) / z_span_norm, 0.0, 1.0)
            s_norm = np.clip(v_spd / 7.5, 0.0, 1.0)
            scalar = (0.55 * z_norm + 0.45 * s_norm).astype(np.float16)
        else:
            scalar = np.zeros((0,), dtype=np.float16)

        np.savez_compressed(
            q_dir / f"q_{fnum:04d}.npz",
            verts=verts.astype(np.float32),
            faces=faces.astype(np.int32),
            scalar=scalar,
        )
        vert_counts.append(int(len(verts)))
        face_counts.append(int(len(faces)))

    return {
        "q_iso_dir": str(q_dir),
        "frame_start": int(f0),
        "frame_end": int(f1),
        "n_frames": int(f1 - f0 + 1),
        "q_percentile": float(q_percentile),
        "q_threshold": round(float(q_thresh), 5),
        "smooth_sigma": float(smooth_sigma),
        "mean_verts": int(round(float(np.mean(vert_counts)))) if vert_counts else 0,
        "mean_faces": int(round(float(np.mean(face_counts)))) if face_counts else 0,
    }


def export_all_flow_vis(
    case_dir: Path,
    expnr: int,
    out_dir: Path,
    stl_path: Path,
    *,
    u_ref: float = 5.0,
    cp_range: float = 0.35,
    running_mean_s: float = 1.5,
    substeps: int = 2,
    n_sand_particles: int = 6500,
    n_flow_particles: int = 3200,
    q_frame_range: Optional[Tuple[int, int]] = None,
    q_extra_frames: Optional[Sequence[int]] = None,
    skip_pressure: bool = False,
    enable_sea_gusts: bool = False,
    enable_blowing_sand: bool = False,
) -> Optional[Dict[str, Any]]:
    """Export k-slice-driven flow visualization assets if ins_kslice files exist.

    Coastal-specific helpers (`sea_gusts`, `sand_streaks`) are disabled by default
    so plain urban cases export only generic pressure, wind ribbons, particles,
    and optional Q-criterion fields.
    """
    if not discover_kslice_files(case_dir, expnr):
        return None
    kslices = load_kslices(case_dir, expnr)
    exp = f"{expnr:03d}"
    fac_nc = case_dir / f"fac.{exp}.nc"

    result: Dict[str, Any] = {}
    if "p" in kslices and not skip_pressure:
        result["pressure"] = export_evolving_pressure(
            kslices,
            fac_nc if fac_nc.is_file() else None,
            stl_path,
            out_dir,
            u_ref=u_ref,
            cp_range=cp_range,
            running_mean_s=running_mean_s,
            substeps=substeps,
        )
    if "u" in kslices and "v" in kslices:
        if enable_sea_gusts:
            result["sea_gusts"] = export_sea_gust_sequence(kslices, out_dir, substeps=substeps)
        city_meta_path = case_dir / "city_meta.json"
        if city_meta_path.is_file():
            cmeta = json.loads(city_meta_path.read_text(encoding="utf-8"))
            if cmeta.get("trees"):
                result["tree_wind"] = export_tree_wind_sway(kslices, cmeta["trees"], out_dir, substeps=substeps)
        if "w" in kslices:
            if enable_blowing_sand:
                result["sand_streaks"] = export_blowing_sand_streaks(
                    kslices, out_dir, n_particles=n_sand_particles, substeps=substeps
                )
            result["flow_particles"] = export_flow_particles(
                kslices, out_dir, stl_path=stl_path, n_particles=n_flow_particles, substeps=substeps
            )
            result["flow_ribbons"] = export_flow_ribbons(
                kslices, out_dir, case_dir=case_dir, stl_path=stl_path, substeps=substeps
            )
            if q_frame_range is not None:
                result["q_criterion"] = export_q_criterion_meshes(
                    kslices,
                    out_dir,
                    case_dir=case_dir,
                    frame_start=q_frame_range[0],
                    frame_end=q_frame_range[1],
                    extra_frames=q_extra_frames,
                    substeps=substeps,
                )
    return result
