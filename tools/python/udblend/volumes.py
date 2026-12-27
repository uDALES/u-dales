"""Export uDALES 3D instantaneous fields (ins_field.*.nc) to OpenVDB sequences."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from netCDF4 import Dataset


def discover_field_files(case_dir: Path, expnr: int) -> List[Path]:
    """Find sorted per-X-rank ins_field.<rx>.<expnr>.nc (or legacy fielddump) files."""
    exp = f"{expnr:03d}"
    files = sorted(case_dir.glob(f"ins_field.*.{exp}.nc"))
    if files:
        return files
    legacy = sorted(case_dir.glob(f"fielddump.*.{exp}.nc"))
    if legacy:
        return legacy
    single = case_dir / f"fielddump.{exp}.nc"
    return [single] if single.is_file() else []


def _read_coord_axis(ds: Dataset, names: Sequence[str], fallback_len: int) -> np.ndarray:
    for name in names:
        if name in ds.variables:
            return np.asarray(ds.variables[name][:], dtype=np.float64)
    return np.arange(fallback_len, dtype=np.float64) + 0.5


def load_field_metadata(nc_files: Sequence[Path], var_name: str) -> Dict[str, Any]:
    """Read time axis and assembled global (x, y, z) coordinates across X-rank NetCDF tiles."""
    if not nc_files:
        raise FileNotFoundError("No instantaneous field NetCDF files supplied.")

    xs: List[np.ndarray] = []
    ys: Optional[np.ndarray] = None
    zs: Optional[np.ndarray] = None
    times: Optional[np.ndarray] = None
    x_counts: List[int] = []
    dim_order: Optional[Tuple[str, ...]] = None

    for path in nc_files:
        with Dataset(path, "r") as ds:
            ds.set_auto_mask(False)
            if var_name not in ds.variables:
                raise KeyError(f"Variable {var_name!r} missing in {path.name} (has {sorted(ds.variables.keys())})")
            var = ds.variables[var_name]
            dim_order = tuple(var.dimensions)
            t_arr = np.asarray(ds.variables["time"][:], dtype=np.float64)
            if times is None:
                times = t_arr
            elif len(t_arr) != len(times):
                raise ValueError(f"Time length mismatch in {path.name}: {len(t_arr)} vs {len(times)}")

            x_len = var.shape[dim_order.index("xt")] if "xt" in dim_order else var.shape[-1]
            y_len = var.shape[dim_order.index("yt")] if "yt" in dim_order else var.shape[-2]
            z_len = var.shape[dim_order.index("zt")] if "zt" in dim_order else var.shape[-3]
            x_axis = _read_coord_axis(ds, ("xt", "xm", "x"), x_len)
            xs.append(x_axis)
            x_counts.append(len(x_axis))
            if ys is None:
                ys = _read_coord_axis(ds, ("yt", "ym", "y"), y_len)
            if zs is None:
                zs = _read_coord_axis(ds, ("zt", "zm", "z"), z_len)

    x_all = np.concatenate(xs)
    assert ys is not None and zs is not None and times is not None and dim_order is not None
    dx = float(np.median(np.diff(x_all))) if len(x_all) > 1 else 1.0
    dy = float(np.median(np.diff(ys))) if len(ys) > 1 else 1.0
    if len(zs) > 1:
        dz_diffs = np.diff(zs)
        dz_min = float(np.min(dz_diffs))
        z_stretched = bool(np.max(np.abs(dz_diffs - dz_min)) > 1e-3 * max(dz_min, 1e-6))
        dz = dz_min
    else:
        dz = 1.0
        z_stretched = False

    # Voxel origin (corner of voxel (0,0,0) in world space)
    origin = [
        float(x_all[0] - 0.5 * dx),
        float(ys[0] - 0.5 * dy),
        float(max(0.0, zs[0] - 0.5 * dz)) if z_stretched else float(zs[0] - 0.5 * dz),
    ]
    return {
        "times": times,
        "x": x_all,
        "y": ys,
        "z": zs,
        "dx": dx,
        "dy": dy,
        "dz": dz,
        "z_stretched": z_stretched,
        "origin": origin,
        "shape_xyz": (len(x_all), len(ys), len(zs)),
        "x_counts": x_counts,
        "dim_order": dim_order,
    }


def read_snapshot_xyz(
    nc_files: Sequence[Path],
    var_name: str,
    time_index: int,
    meta: Dict[str, Any],
) -> np.ndarray:
    """Read a single time slice across X-rank tiles and return a float32 array in (nx, ny, nz) order."""
    nx, ny, nz = meta["shape_xyz"]
    out = np.empty((nx, ny, nz), dtype=np.float32)
    x_offset = 0
    for path, x_count in zip(nc_files, meta["x_counts"]):
        with Dataset(path, "r") as ds:
            ds.set_auto_mask(False)
            var = ds.variables[var_name]
            dims = list(var.dimensions)
            if "time" in dims:
                t_axis = dims.index("time")
                slc = [slice(None)] * var.ndim
                slc[t_axis] = time_index
                slab = np.asarray(var[tuple(slc)], dtype=np.float32)
                dims.pop(t_axis)
            else:
                slab = np.asarray(var[:], dtype=np.float32)

            # Transpose slab to (x, y, z)
            def _axis_idx(candidates: Sequence[str], default: int) -> int:
                for c in candidates:
                    if c in dims:
                        return dims.index(c)
                return default

            ix = _axis_idx(("xt", "xm", "x"), 2)
            iy = _axis_idx(("yt", "ym", "y"), 1)
            iz = _axis_idx(("zt", "zm", "z"), 0)
            slab_xyz = np.transpose(slab, (ix, iy, iz))
            out[x_offset : x_offset + x_count, :, :] = slab_xyz
            x_offset += x_count
    return np.nan_to_num(out, nan=0.0, posinf=0.0, neginf=0.0)


def _find_blender_python(blender_exe: Optional[Path] = None) -> Optional[Path]:
    """Locate Blender's bundled Python executable (which includes openvdb)."""
    candidates: List[Path] = []
    if blender_exe is not None:
        bdir = blender_exe.parent if blender_exe.is_file() else blender_exe
        candidates.extend(sorted(bdir.glob("*/python/bin/python3*")))
    env_b = os.environ.get("UDBLEND_BLENDER") or os.environ.get("BLENDER_EXE")
    if env_b:
        bdir = Path(env_b).parent if Path(env_b).is_file() else Path(env_b)
        candidates.extend(sorted(bdir.glob("*/python/bin/python3*")))
    for c in candidates:
        if c.is_file() and os.access(c, os.X_OK):
            return c
    return None


def _write_vdb_direct(
    grids_dict: Dict[str, np.ndarray],
    vdb_path: Path,
    voxel_size: Tuple[float, float, float],
    origin: Tuple[float, float, float],
    background_threshold: float,
) -> int:
    """Write grids_dict ({name: (nx,ny,nz) float32}) directly using openvdb."""
    import openvdb  # type: ignore[import-not-found]

    dx, dy, dz = voxel_size
    ox, oy, oz = origin
    # Build linear affine transform: index (i,j,k) -> world (ox + (i+0.5)*dx, ...)
    # OpenVDB copyFromArray places voxel (i,j,k) at index (i,j,k); Blender aligns
    # voxel centers at (i+0.5)*voxel_size when transformed with matrix below.
    mat = [
        [dx, 0.0, 0.0, 0.0],
        [0.0, dy, 0.0, 0.0],
        [0.0, 0.0, dz, 0.0],
        [ox + 0.5 * dx, oy + 0.5 * dy, oz + 0.5 * dz, 1.0],
    ]
    xform = openvdb.createLinearTransform(mat)
    vdb_grids = []
    active_total = 0
    for name, arr in grids_dict.items():
        data = np.ascontiguousarray(arr, dtype=np.float32)
        if background_threshold > 0.0:
            data = np.where(data > background_threshold, data, 0.0).astype(np.float32)
        g = openvdb.FloatGrid()
        g.name = name
        g.transform = xform
        g.copyFromArray(data, tolerance=0.0)
        g.prune()
        active_total += int(g.activeVoxelCount())
        vdb_grids.append(g)

    openvdb.write(str(vdb_path), grids=vdb_grids)
    return active_total


_SUBPROCESS_VDB_STREAM_SCRIPT = r"""
import json, os, sys
import numpy as np
import openvdb

header = json.loads(sys.stdin.readline())
dx, dy, dz = header["voxel_size"]
ox, oy, oz = header["origin"]
thresh = float(header["background_threshold"])
mat = [
    [dx, 0.0, 0.0, 0.0],
    [0.0, dy, 0.0, 0.0],
    [0.0, 0.0, dz, 0.0],
    [ox + 0.5 * dx, oy + 0.5 * dy, oz + 0.5 * dz, 1.0],
]
xform = openvdb.createLinearTransform(mat)

for line in sys.stdin:
    line = line.strip()
    if not line:
        continue
    task = json.loads(line)
    if task.get("cmd") == "quit":
        break
    data = np.load(task["npy_path"])
    if data.dtype != np.float32 or not data.flags["C_CONTIGUOUS"]:
        data = np.ascontiguousarray(data, dtype=np.float32)
    if thresh > 0.0:
        data = np.where(data > thresh, data, 0.0).astype(np.float32)
    g = openvdb.FloatGrid()
    g.name = task["grid_name"]
    g.transform = xform
    g.copyFromArray(data, tolerance=0.0)
    g.prune()
    active = int(g.activeVoxelCount())
    openvdb.write(task["vdb_path"], grids=[g])
    try:
        os.unlink(task["npy_path"])
    except OSError:
        pass
    print(f"OK {active}", flush=True)
"""


def _can_import_openvdb() -> bool:
    try:
        import openvdb  # noqa: F401
        return True
    except ImportError:
        return False


def _read_snapshot_xyz_kslice(
    nc_files: Sequence[Path],
    var_name: str,
    time_index: int,
    meta: Dict[str, Any],
    k_limit: Optional[int] = None,
) -> np.ndarray:
    """Read a single time slice across X-rank tiles (optionally capped at k < k_limit)."""
    nx, ny, nz_full = meta["shape_xyz"]
    nz = min(nz_full, int(k_limit)) if k_limit is not None else nz_full
    out = np.empty((nx, ny, nz), dtype=np.float32)
    x_offset = 0
    for path, x_count in zip(nc_files, meta["x_counts"]):
        with Dataset(path, "r") as ds:
            ds.set_auto_mask(False)
            var = ds.variables[var_name]
            dims = list(var.dimensions)
            slc: List[Any] = [slice(None)] * var.ndim
            if "time" in dims:
                t_axis = dims.index("time")
                slc[t_axis] = time_index
            z_dim_idx = None
            for cand in ("zt", "zm", "z"):
                if cand in dims:
                    z_dim_idx = dims.index(cand)
                    break
            if k_limit is not None and z_dim_idx is not None:
                slc[z_dim_idx] = slice(0, nz)
            slab = np.asarray(var[tuple(slc)], dtype=np.float32)
            rem_dims = [d for d in dims if d != "time"]

            def _axis_idx(candidates: Sequence[str], default: int) -> int:
                for c in candidates:
                    if c in rem_dims:
                        return rem_dims.index(c)
                return default

            ix = _axis_idx(("xt", "xm", "x"), 2)
            iy = _axis_idx(("yt", "ym", "y"), 1)
            iz = _axis_idx(("zt", "zm", "z"), 0)
            slab_xyz = np.transpose(slab, (ix, iy, iz))
            out[x_offset : x_offset + x_count, :, :] = slab_xyz
            x_offset += x_count
    return np.nan_to_num(out, nan=0.0, posinf=0.0, neginf=0.0)


def rasterize_roof_heightmap(
    stl_path: Path,
    x_axis: np.ndarray,
    y_axis: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Rasterize exact per-column building roof elevation `z_roof(x, y)` from an STL mesh.

    Returns `(z_roof, has_roof)` of shape `(len(x_axis), len(y_axis))`.
    Non-vertical triangles above `z = 0.25 m` are rasterized via exact 2D barycentric
    interpolation so sloped roofs (e.g. lowercase `u` at 7-12.5 m) and stepped terraces
    receive their exact local roof elevation.
    """
    import trimesh

    mesh = trimesh.load(stl_path, process=False)
    if isinstance(mesh, trimesh.Scene):
        mesh = trimesh.util.concatenate(list(mesh.geometry.values()))

    nx, ny = len(x_axis), len(y_axis)
    z_roof = np.zeros((nx, ny), dtype=np.float32)
    has_roof = np.zeros((nx, ny), dtype=bool)
    if len(mesh.faces) == 0:
        return z_roof, has_roof

    V = np.asarray(mesh.vertices, dtype=np.float64)
    F = np.asarray(mesh.faces, dtype=np.int64)
    v0 = V[F[:, 0]]
    v1 = V[F[:, 1]]
    v2 = V[F[:, 2]]

    cross = np.cross(v1 - v0, v2 - v0)
    norms = np.linalg.norm(cross, axis=1)
    nz_abs = np.abs(cross[:, 2]) / np.maximum(norms, 1e-12)
    fz_max = np.maximum(np.maximum(v0[:, 2], v1[:, 2]), v2[:, 2])
    keep = (nz_abs > 0.05) & (fz_max > 0.25)
    if not np.any(keep):
        return z_roof, has_roof

    v0 = v0[keep]
    v1 = v1[keep]
    v2 = v2[keep]

    xmin = np.minimum(np.minimum(v0[:, 0], v1[:, 0]), v2[:, 0])
    xmax = np.maximum(np.maximum(v0[:, 0], v1[:, 0]), v2[:, 0])
    ymin = np.minimum(np.minimum(v0[:, 1], v1[:, 1]), v2[:, 1])
    ymax = np.maximum(np.maximum(v0[:, 1], v1[:, 1]), v2[:, 1])

    ix0_all = np.searchsorted(x_axis, xmin - 1e-4, side="left")
    ix1_all = np.searchsorted(x_axis, xmax + 1e-4, side="right")
    iy0_all = np.searchsorted(y_axis, ymin - 1e-4, side="left")
    iy1_all = np.searchsorted(y_axis, ymax + 1e-4, side="right")

    active = np.flatnonzero((ix1_all > ix0_all) & (iy1_all > iy0_all))
    eps = 1e-4
    for idx in active:
        a = v0[idx]
        b = v1[idx]
        c = v2[idx]
        ax, ay, az = a[0], a[1], a[2]
        bx, by, bz = b[0], b[1], b[2]
        cx, cy, cz = c[0], c[1], c[2]
        denom = (by - cy) * (ax - cx) + (cx - bx) * (ay - cy)
        if abs(denom) < 1e-12:
            continue
        inv_d = 1.0 / denom
        ix0, ix1 = int(ix0_all[idx]), int(ix1_all[idx])
        iy0, iy1 = int(iy0_all[idx]), int(iy1_all[idx])
        gx = x_axis[ix0:ix1, None]
        gy = y_axis[None, iy0:iy1]
        w0 = ((by - cy) * (gx - cx) + (cx - bx) * (gy - cy)) * inv_d
        w1 = ((cy - ay) * (gx - cx) + (ax - cx) * (gy - cy)) * inv_d
        w2 = 1.0 - w0 - w1
        inside = (w0 >= -eps) & (w1 >= -eps) & (w2 >= -eps)
        if np.any(inside):
            z_hit = (w0 * az + w1 * bz + w2 * cz).astype(np.float32)
            sub_z = z_roof[ix0:ix1, iy0:iy1]
            sub_h = has_roof[ix0:ix1, iy0:iy1]
            better = inside & ((~sub_h) | (z_hit > sub_z))
            if np.any(better):
                sub_z[better] = z_hit[better]
                sub_h[better] = True

    # Close any isolated 1-cell pinhole along shared mesh seams
    if np.any(has_roof) and nx >= 3 and ny >= 3:
        nb_count = (
            has_roof[:-2, 1:-1].astype(np.int32)
            + has_roof[2:, 1:-1].astype(np.int32)
            + has_roof[1:-1, :-2].astype(np.int32)
            + has_roof[1:-1, 2:].astype(np.int32)
        )
        pinhole = (~has_roof[1:-1, 1:-1]) & (nb_count == 4)
        if np.any(pinhole):
            z_avg = 0.25 * (
                z_roof[:-2, 1:-1] + z_roof[2:, 1:-1] + z_roof[1:-1, :-2] + z_roof[1:-1, 2:]
            )
            z_roof[1:-1, 1:-1][pinhole] = z_avg[pinhole]
            has_roof[1:-1, 1:-1][pinhole] = True

    return z_roof, has_roof


def build_roof_smoke_mask_3d(
    stl_path: Path,
    x_axis: np.ndarray,
    y_axis: np.ndarray,
    z_axis: np.ndarray,
    *,
    roof_fade_m: float = 3.5,
    margin_m: float = 1.5,
) -> np.ndarray:
    """Build smooth `(nx, ny, nz)` roof-height multiplier eliminating smoke above building roofs.

    For every `(x, y)` inside a building footprint:
      - `1.0` for `z <= z_roof(x, y) - roof_fade_m`
      - smooth cosine fade `1.0 -> 0.0` over `[z_roof - roof_fade_m, z_roof]`
      - strictly `0.0` for `z >= z_roof(x, y)`
    Expanded horizontally by a soft `margin_m` cosine blend via Euclidean distance transform
    so letter silhouettes stay razor-crisp from straight top-down with zero hard voxel edge.
    """
    from scipy import ndimage

    z_roof, has_roof = rasterize_roof_heightmap(stl_path, x_axis, y_axis)
    nx, ny, nz = len(x_axis), len(y_axis), len(z_axis)
    if not np.any(has_roof):
        return np.ones((nx, ny, nz), dtype=np.float32)

    dx = float(np.median(np.diff(x_axis))) if nx > 1 else 1.0
    dy = float(np.median(np.diff(y_axis))) if ny > 1 else 1.0
    dist, nearest = ndimage.distance_transform_edt(
        ~has_roof, sampling=(dx, dy), return_indices=True
    )
    z_roof_ext = z_roof[nearest[0], nearest[1]]

    if margin_m > 1e-4:
        w_h = np.where(
            dist <= margin_m,
            0.5 * (1.0 + np.cos(np.pi * np.clip(dist / float(margin_m), 0.0, 1.0))),
            0.0,
        ).astype(np.float32)
    else:
        w_h = has_roof.astype(np.float32)

    fade = max(float(roof_fade_m), 1e-4)
    z3 = np.asarray(z_axis, dtype=np.float32)[None, None, :]
    z_top3 = z_roof_ext[:, :, None]
    z_start3 = z_top3 - fade
    t = np.clip((z3 - z_start3) / fade, 0.0, 1.0)
    m_v = (0.5 * (1.0 + np.cos(np.pi * t))).astype(np.float32)
    m_v = np.where(z3 >= z_top3, 0.0, m_v).astype(np.float32)

    mask_3d = ((1.0 - w_h[:, :, None]) + w_h[:, :, None] * m_v).astype(np.float32)
    return mask_3d


def export_vdb_sequence(
    case_dir: Path,
    expnr: int,
    out_dir: Path,
    *,
    var_name: str = "s1",
    grid_name: str = "density",
    frame_prefix: str = "smoke_",
    substeps: int = 1,
    time_indices: Optional[Sequence[int]] = None,
    clip_min: float = 0.0,
    scale_factor: Optional[float] = None,
    normalize_percentile: float = 99.5,
    z_max: Optional[float] = None,
    roof_mask_stl: Optional[Path] = None,
    roof_fade_m: float = 3.5,
    roof_margin_m: float = 1.5,
    blender_exe: Optional[Path] = None,
    dry_run_npz_only: bool = False,
) -> Dict[str, Any]:
    """Export a 3D uDALES scalar field sequence to OpenVDB (.vdb) files.

    Uses two-pass streaming so even large 1024x512x192 grids use O(1) RAM
    (at most two snapshots resident at a time).

    Parameters
    ----------
    substeps:
        Number of output frames per snapshot interval (1 = exact snapshots only;
        N > 1 linearly interpolates N-1 intermediate frames between consecutive
        snapshots).
    clip_min:
        Values <= clip_min (after scaling) are zeroed out so OpenVDB prunes empty
        background voxels cleanly.
    scale_factor:
        Optional fixed multiplier applied to raw scalar values. When None, a
        single global multiplier is computed from `normalize_percentile` across
        all non-zero values in the exported snapshots so peak smoke density is
        ~1.0 without per-frame flickering.
    z_max:
        Optional vertical ceiling (m) when resampling stretched vertical grids,
        avoiding allocating uniform voxels in empty upper air.
    dry_run_npz_only:
        Write `.npz` grids instead of `.vdb` (used for unit tests without OpenVDB).
    """
    if substeps < 1:
        raise ValueError(f"substeps must be >= 1, got {substeps}")

    nc_files = discover_field_files(case_dir, expnr)
    if not nc_files:
        raise FileNotFoundError(f"No ins_field/fielddump files found for expnr {expnr:03d} in {case_dir}")

    meta = load_field_metadata(nc_files, var_name)
    times = meta["times"]
    n_times = len(times)
    if time_indices is None:
        indices = list(range(n_times))
    else:
        indices = [int(i) for i in time_indices]

    vdb_dir = out_dir / "vdb"
    vdb_dir.mkdir(parents=True, exist_ok=True)

    z_raw = np.asarray(meta["z"], dtype=np.float64)
    z_stretched = bool(meta.get("z_stretched", False))
    k_read_limit: Optional[int] = None
    if z_max is not None and len(z_raw) > 1:
        # Read up to 2 cells past z_max so linear interpolation at z_max is exact
        above = np.flatnonzero(z_raw > float(z_max))
        if above.size > 0:
            k_read_limit = min(len(z_raw), int(above[0]) + 2)

    z_sub_raw = z_raw[:k_read_limit] if k_read_limit is not None else z_raw
    roof_mask_raw: Optional[np.ndarray] = None
    if roof_mask_stl is not None and Path(roof_mask_stl).is_file():
        roof_mask_raw = build_roof_smoke_mask_3d(
            Path(roof_mask_stl),
            meta["x"],
            meta["y"],
            z_sub_raw,
            roof_fade_m=roof_fade_m,
            margin_m=roof_margin_m,
        )

    # Pass 1 (streaming): compute global normalization factor & highest active k
    # without holding all snapshots in memory.
    nonzero_samples: List[np.ndarray] = []
    raw_max = 0.0
    k_top = 1
    for idx in indices:
        arr = np.maximum(_read_snapshot_xyz_kslice(nc_files, var_name, idx, meta, k_limit=k_read_limit), 0.0)
        if roof_mask_raw is not None:
            arr *= roof_mask_raw
        amax = float(arr.max())
        if amax > raw_max:
            raw_max = amax
        if z_stretched and amax > 1e-12:
            nz_k = np.flatnonzero(arr.max(axis=(0, 1)) > 1e-12)
            if nz_k.size > 0:
                k_top = max(k_top, int(nz_k[-1]))
        if scale_factor is None and amax > 1e-12:
            nz = arr[arr > 1e-12]
            if nz.size > 0:
                step = max(1, nz.size // 50000)
                nonzero_samples.append(nz[::step].copy())

    # Precompute uniform-z resampling weights if stretched
    shape_xyz_out = list(meta["shape_xyz"])
    z_interp_params: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = None
    z_axis_out = z_sub_raw
    if z_stretched and indices:
        z_sub = z_sub_raw
        dz_u = float(meta["dz"])
        k_top = min(len(z_sub) - 1, k_top + 2)
        z_top = float(z_sub[k_top])
        if z_max is not None:
            z_top = min(z_top, float(z_max))
        z_u = np.arange(0.5 * dz_u, z_top + 0.5 * dz_u, dz_u, dtype=np.float64)
        idx_hi = np.clip(np.searchsorted(z_sub, z_u, side="right"), 1, len(z_sub) - 1)
        idx_lo = idx_hi - 1
        denom = np.maximum(z_sub[idx_hi] - z_sub[idx_lo], 1e-12)
        w_hi = np.clip((z_u - z_sub[idx_lo]) / denom, 0.0, 1.0).astype(np.float32)
        w_lo = (1.0 - w_hi).astype(np.float32)
        z_interp_params = (idx_lo, idx_hi, w_lo, w_hi)
        shape_xyz_out[2] = len(z_u)
        z_axis_out = z_u
    elif k_read_limit is not None:
        shape_xyz_out[2] = int(k_read_limit)

    roof_mask_out: Optional[np.ndarray] = None
    if roof_mask_stl is not None and Path(roof_mask_stl).is_file():
        if z_interp_params is not None:
            roof_mask_out = build_roof_smoke_mask_3d(
                Path(roof_mask_stl),
                meta["x"],
                meta["y"],
                z_axis_out,
                roof_fade_m=roof_fade_m,
                margin_m=roof_margin_m,
            )
        else:
            roof_mask_out = roof_mask_raw

    def _load_resampled(idx: int) -> np.ndarray:
        arr = np.maximum(_read_snapshot_xyz_kslice(nc_files, var_name, idx, meta, k_limit=k_read_limit), 0.0)
        if z_interp_params is not None:
            idx_lo, idx_hi, w_lo, w_hi = z_interp_params
            arr = (arr[:, :, idx_lo] * w_lo[None, None, :] + arr[:, :, idx_hi] * w_hi[None, None, :]).astype(np.float32)
        if roof_mask_out is not None:
            arr = (arr * roof_mask_out).astype(np.float32, copy=False)
        return arr

    if scale_factor is None:
        if nonzero_samples:
            pooled = np.concatenate(nonzero_samples)
            ref_val = float(np.percentile(pooled, normalize_percentile))
            scale = 1.0 / ref_val if ref_val > 1e-12 else 1.0
        else:
            scale = 1.0
    else:
        scale = float(scale_factor)

    use_direct = (not dry_run_npz_only) and _can_import_openvdb()
    blender_py = None if (use_direct or dry_run_npz_only) else _find_blender_python(blender_exe)
    if (not dry_run_npz_only) and (not use_direct) and (blender_py is None):
        raise RuntimeError(
            "Neither `openvdb` Python module nor Blender's bundled Python was found. "
            "Pass --blender /path/to/blender or install openvdb."
        )

    voxel_size = (meta["dx"], meta["dy"], meta["dz"])
    origin = tuple(meta["origin"])
    written_files: List[str] = []
    frame_times: List[float] = []

    # Pass 2 (streaming): load one interval (snap_k, snap_k+1) at a time
    proc: Optional[subprocess.Popen[str]] = None
    tmp_ctx: Optional[tempfile.TemporaryDirectory[str]] = None
    tmp_path: Optional[Path] = None

    try:
        if (not dry_run_npz_only) and (not use_direct):
            assert blender_py is not None
            tmp_ctx = tempfile.TemporaryDirectory(prefix="udblend_vdb_")
            tmp_path = Path(tmp_ctx.name)
            worker_path = tmp_path / "stream_vdb.py"
            worker_path.write_text(_SUBPROCESS_VDB_STREAM_SCRIPT, encoding="utf-8")
            proc = subprocess.Popen(
                [str(blender_py), str(worker_path)],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            assert proc.stdin is not None
            proc.stdin.write(
                json.dumps(
                    {
                        "voxel_size": list(voxel_size),
                        "origin": list(origin),
                        "background_threshold": clip_min,
                    }
                )
                + "\n"
            )
            proc.stdin.flush()

        def _emit_frame(fnum: int, ftime: float, data_raw: np.ndarray) -> None:
            data = (data_raw * np.float32(scale)).astype(np.float32, copy=False)
            if dry_run_npz_only:
                if clip_min > 0.0:
                    data = np.where(data > clip_min, data, 0.0).astype(np.float32)
                fname = f"{frame_prefix}{fnum:04d}.npz"
                np.savez_compressed(vdb_dir / fname, **{grid_name: data})
            elif use_direct:
                fname = f"{frame_prefix}{fnum:04d}.vdb"
                _write_vdb_direct({grid_name: data}, vdb_dir / fname, voxel_size, origin, clip_min)
            else:
                assert proc is not None and proc.stdin is not None and proc.stdout is not None and tmp_path is not None
                fname = f"{frame_prefix}{fnum:04d}.vdb"
                npy_p = tmp_path / f"f{fnum:04d}.npy"
                np.save(npy_p, data)
                proc.stdin.write(
                    json.dumps(
                        {
                            "npy_path": str(npy_p),
                            "vdb_path": str(vdb_dir / fname),
                            "grid_name": grid_name,
                        }
                    )
                    + "\n"
                )
                proc.stdin.flush()
                ack = proc.stdout.readline().strip()
                if not ack.startswith("OK"):
                    err = proc.stderr.read() if proc.stderr is not None else ""
                    raise RuntimeError(f"Blender openvdb stream worker failed on {fname}: {ack!r}\n{err}")
            written_files.append(fname)
            frame_times.append(ftime)

        if indices:
            frame_num = 1
            snap_curr = _load_resampled(indices[0])
            for k in range(len(indices)):
                t_k = float(times[indices[k]])
                _emit_frame(frame_num, t_k, snap_curr)
                frame_num += 1
                if k + 1 < len(indices):
                    snap_next = _load_resampled(indices[k + 1])
                    if substeps > 1:
                        t_next = float(times[indices[k + 1]])
                        for s in range(1, substeps):
                            alpha = np.float32(s / float(substeps))
                            interp = (np.float32(1.0) - alpha) * snap_curr + alpha * snap_next
                            _emit_frame(frame_num, (1.0 - float(alpha)) * t_k + float(alpha) * t_next, interp)
                            frame_num += 1
                    snap_curr = snap_next

        if proc is not None and proc.stdin is not None:
            proc.stdin.write(json.dumps({"cmd": "quit"}) + "\n")
            proc.stdin.flush()
            proc.wait(timeout=30)
    finally:
        if proc is not None and proc.poll() is None:
            proc.kill()
        if tmp_ctx is not None:
            tmp_ctx.cleanup()

    return {
        "vdb_dir": "vdb",
        "frame_prefix": frame_prefix,
        "grid_name": grid_name,
        "source_variable": var_name,
        "n_snapshots": len(indices),
        "substeps": substeps,
        "n_frames": len(written_files),
        "first_frame": written_files[0] if written_files else None,
        "last_frame": written_files[-1] if written_files else None,
        "frame_times": frame_times,
        "voxel_size": list(voxel_size),
        "origin": list(origin),
        "shape_xyz": shape_xyz_out,
        "z_stretched_resampled": z_stretched,
        "z_max_m": z_max,
        "raw_max": raw_max,
        "scale_factor": scale,
        "clip_min": clip_min,
        "roof_mask_applied": roof_mask_out is not None,
        "roof_fade_m": float(roof_fade_m) if roof_mask_out is not None else None,
        "roof_margin_m": float(roof_margin_m) if roof_mask_out is not None else None,
    }
