"""Export uDALES tree / vegetation instances for Blender instancing."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np


def extract_trees_from_veg_files(
    veg_inp_path: Path,
    veg_params_path: Optional[Path] = None,
    *,
    dx: float = 1.0,
    dy: float = 1.0,
    dz: float = 1.0,
) -> List[Dict[str, Any]]:
    """Derive per-tree positions, heights, and crown radii from veg.inp + veg_params.inp.

    Groups cells by tree ID (column 0 of veg_params.inp) when available; otherwise
    falls back to 3D 6-connected component clustering of veg.inp cells.
    """
    ijk_list: List[Tuple[int, int, int]] = []
    with veg_inp_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 3:
                ijk_list.append((int(parts[0]), int(parts[1]), int(parts[2])))

    if not ijk_list:
        return []

    ijk = np.asarray(ijk_list, dtype=np.int32)
    ids: Optional[np.ndarray] = None
    lads: Optional[np.ndarray] = None

    if veg_params_path is not None and veg_params_path.is_file():
        id_list: List[int] = []
        lad_list: List[float] = []
        with veg_params_path.open("r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split()
                if len(parts) >= 2:
                    id_list.append(int(float(parts[0])))
                    lad_list.append(float(parts[1]))
        if len(id_list) == len(ijk):
            ids = np.asarray(id_list, dtype=np.int32)
            lads = np.asarray(lad_list, dtype=np.float64)

    if ids is None:
        # 6-connected component clustering on integer grid
        cell_map = {tuple(c): idx for idx, c in enumerate(ijk_list)}
        visited = np.zeros(len(ijk_list), dtype=bool)
        ids = np.zeros(len(ijk_list), dtype=np.int32)
        cid = 0
        nbrs = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
        for start in range(len(ijk_list)):
            if visited[start]:
                continue
            cid += 1
            stack = [start]
            visited[start] = True
            while stack:
                cur = stack.pop()
                ids[cur] = cid
                ci, cj, ck = ijk_list[cur]
                for di, dj, dk in nbrs:
                    nxt = cell_map.get((ci + di, cj + dj, ck + dk))
                    if nxt is not None and not visited[nxt]:
                        visited[nxt] = True
                        stack.append(nxt)

    rng = np.random.default_rng(12345)
    trees: List[Dict[str, Any]] = []
    for tid in np.unique(ids):
        mask = ids == tid
        pts = ijk[mask]
        xs = (pts[:, 0] - 0.5) * dx
        ys = (pts[:, 1] - 0.5) * dy
        zs = (pts[:, 2] - 0.5) * dz
        cx = float(xs.mean())
        cy = float(ys.mean())
        z_top = float(zs.max() + 0.5 * dz)
        z_bot = float(zs.min() - 0.5 * dz)
        rx = 0.5 * (float(xs.max() - xs.min()) + dx)
        ry = 0.5 * (float(ys.max() - ys.min()) + dy)
        radius = 0.5 * (rx + ry)
        trees.append(
            {
                "tree_id": int(tid),
                "x": round(cx, 3),
                "y": round(cy, 3),
                "z_base": 0.0,
                "height": round(z_top, 3),
                "crown_radius": round(radius, 3),
                "crown_base_frac": round(max(0.0, z_bot / max(z_top, 1e-6)), 3),
                "lad": round(float(lads[mask].mean()), 4) if lads is not None else 1.0,
                "species_idx": int(tid - 1) % 3,
                "yaw_deg": round(float(rng.uniform(0.0, 360.0)), 1),
            }
        )
    return trees


def export_trees(
    case_dir: Path,
    expnr: int,
    out_dir: Path,
    *,
    meta_json_path: Optional[Path] = None,
    dx: float = 1.0,
    dy: float = 1.0,
    dz: float = 1.0,
) -> Dict[str, Any]:
    """Export tree positions and sizes as trees.json for Blender instancing.

    Prefers explicit tree metadata (`city_meta.json` or `trees_meta.json`) when
    present; otherwise reconstructs tree positions and dimensions directly from
    `veg.inp.<expnr>` and `veg_params.inp.<expnr>`.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    trees: List[Dict[str, Any]] = []
    source = "none"

    if meta_json_path is None:
        for candidate in (case_dir / "city_meta.json", case_dir / "trees_meta.json"):
            if candidate.is_file():
                meta_json_path = candidate
                break

    if meta_json_path is not None and meta_json_path.is_file():
        raw = json.loads(meta_json_path.read_text(encoding="utf-8"))
        trees = list(raw["trees"] if isinstance(raw, dict) and "trees" in raw else raw)
        source = meta_json_path.name
    else:
        exp = f"{expnr:03d}"
        veg_path = case_dir / f"veg.inp.{exp}"
        params_path = case_dir / f"veg_params.inp.{exp}"
        if veg_path.is_file():
            trees = extract_trees_from_veg_files(veg_path, params_path, dx=dx, dy=dy, dz=dz)
            source = veg_path.name

    out_path = out_dir / "trees.json"
    out_path.write_text(json.dumps({"trees": trees}, indent=2) + "\n", encoding="utf-8")
    return {
        "trees_json": out_path.name,
        "n_trees": len(trees),
        "source": source,
    }
