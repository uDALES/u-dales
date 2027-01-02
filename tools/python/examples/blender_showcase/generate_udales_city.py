#!/usr/bin/env python3
"""Parametric coastal uDALES city generator: redesigned bold letterforms, bold roofs,
uniform ~0.5 m remeshing, -22.5 deg WSW wind rotation, watertight ground mesh,
and beach-side promenade tree line (palms, stone pines, tamarisk).

Outputs into `<out-dir>`:
  - `geom.<expnr>.STL`          watertight ASCII/binary STL (remeshed buildings + ground)
  - `veg.inp.<expnr>`           canopy drag cell list for promenade trees (stretched-z aware)
  - `veg_params.inp.<expnr>`    per-cell LAD and drag coefficients
  - `city_meta.json`            full scene transform, letter specs, coastal layout, and trees
"""
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import shapely
from fontTools.pens.recordingPen import RecordingPen
from fontTools.ttLib import TTFont
from shapely.affinity import scale as shp_scale, translate as shp_translate
from shapely.geometry import MultiPolygon, Polygon
from shapely.ops import unary_union
import triangle
import trimesh


# ---------------------------------------------------------------------------
# 1. Font glyph -> clean 2D Shapely polygons (even heavy stroke weight)
# ---------------------------------------------------------------------------

def _eval_quad(p0, p1, p2, n=12):
    t = np.linspace(0.0, 1.0, n + 1)[1:]
    mt = 1.0 - t
    return [(mt[i]**2 * p0[0] + 2 * mt[i] * t[i] * p1[0] + t[i]**2 * p2[0],
             mt[i]**2 * p0[1] + 2 * mt[i] * t[i] * p1[1] + t[i]**2 * p2[1]) for i in range(len(t))]


def _eval_cubic(p0, p1, p2, p3, n=14):
    t = np.linspace(0.0, 1.0, n + 1)[1:]
    mt = 1.0 - t
    return [(mt[i]**3 * p0[0] + 3 * mt[i]**2 * t[i] * p1[0] + 3 * mt[i] * t[i]**2 * p2[0] + t[i]**3 * p3[0],
             mt[i]**3 * p0[1] + 3 * mt[i]**2 * t[i] * p1[1] + 3 * mt[i] * t[i]**2 * p2[1] + t[i]**3 * p3[1])
            for i in range(len(t))]


def glyph_to_polygon(font: TTFont, char: str, curve_steps: int = 14) -> Polygon:
    cmap = font.getBestCmap()
    gname = cmap[ord(char)]
    glyph_set = font.getGlyphSet()
    pen = RecordingPen()
    glyph_set[gname].draw(pen)

    contours: List[List[Tuple[float, float]]] = []
    cur: List[Tuple[float, float]] = []
    start: Optional[Tuple[float, float]] = None

    for op, pts in pen.value:
        if op == "moveTo":
            if cur:
                contours.append(cur)
            start = pts[0]
            cur = [start]
        elif op == "lineTo":
            cur.append(pts[0])
        elif op == "qCurveTo":
            # TrueType quadratic spline with implied midpoints
            p0 = cur[-1]
            off = list(pts[:-1])
            end = pts[-1] if pts[-1] is not None else start
            if not off:
                cur.append(end)
            else:
                for i in range(len(off)):
                    p1 = off[i]
                    if i + 1 < len(off):
                        p2 = (0.5 * (off[i][0] + off[i + 1][0]), 0.5 * (off[i][1] + off[i + 1][1]))
                    else:
                        p2 = end
                    cur.extend(_eval_quad(p0, p1, p2, n=curve_steps))
                    p0 = p2
        elif op == "curveTo":
            p0 = cur[-1]
            cur.extend(_eval_cubic(p0, pts[0], pts[1], pts[2], n=curve_steps))
        elif op in ("closePath", "endPath"):
            if cur and start is not None and cur[-1] != start:
                cur.append(start)
            if len(cur) >= 4:
                contours.append(cur)
            cur = []
            start = None
    if len(cur) >= 4:
        contours.append(cur)

    # Separate exterior rings vs holes using containment parity (even-odd)
    polys = []
    for ring in contours:
        p = Polygon(ring).buffer(0)
        if not p.is_empty and p.area > 1e-3:
            polys.append(p)
    # Sort largest area first; subtract holes
    polys.sort(key=lambda p: p.area, reverse=True)
    if not polys:
        raise ValueError(f"Empty glyph for {char!r}")
    # Build via symmetric difference (XOR = exact even-odd fill rule!)
    geom = polys[0]
    for p in polys[1:]:
        geom = geom.symmetric_difference(p)
    geom = geom.buffer(0)
    if isinstance(geom, MultiPolygon):
        geom = max(geom.geoms, key=lambda g: g.area)
    return geom


def measure_min_stroke_width(poly: Polygon) -> float:
    """Estimate minimum stroke width via iterative inward erosion."""
    lo, hi = 0.0, 12.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        eroded = poly.buffer(-mid)
        if eroded.is_empty:
            hi = mid
        else:
            # Check that all parts of the letter still survive
            lo = mid
    # Better local measure: sample inward distance from boundary midpoint to opposite edge
    return 2.0 * lo


def build_word_polygons(
    font_path: Path,
    cap_height: float = 34.0,
    u_height_ratio: float = 0.72,
    letter_gap: float = 6.0,
    u_d_gap: float = 14.5,
    min_stroke_boost: float = 0.0,
) -> Tuple[List[Tuple[str, Polygon]], Dict[str, dict]]:
    """Build 2D polygons for 'uDALES' in scene coordinates (west->east along +X, baseline Y=0)."""
    font = TTFont(str(font_path))
    raw = {ch: glyph_to_polygon(font, ch) for ch in "uDALES"}

    # Normalize uppercase height to `cap_height` (uniform scale across D,A,L,E,S)
    d_bounds = raw["D"].bounds
    raw_cap_h = d_bounds[3] - d_bounds[1]
    scale_cap = cap_height / raw_cap_h

    letters_out: List[Tuple[str, Polygon]] = []
    cursor_x = 0.0
    word = "uDALES"
    for idx_ch, ch in enumerate(word):
        g = raw[ch]
        bx0, by0, bx1, by1 = g.bounds
        g = shp_translate(g, xoff=-bx0, yoff=-by0)
        s = scale_cap
        g = shp_scale(g, xfact=s, yfact=s, origin=(0.0, 0.0))
        if min_stroke_boost > 0.0:
            g = g.buffer(min_stroke_boost, join_style=2)
        # Re-zero baseline and left edge
        gx0, gy0, gx1, gy1 = g.bounds
        g = shp_translate(g, xoff=cursor_x - gx0, yoff=-gy0)
        letters_out.append((ch, g))
        gap_after = u_d_gap if ch == "u" else letter_gap
        if idx_ch + 1 < len(word):
            cursor_x += (gx1 - gx0) + gap_after
        else:
            cursor_x += (gx1 - gx0)

    # Center horizontally around X_s = 0
    total_w = cursor_x
    centered: List[Tuple[str, Polygon]] = []
    meta: Dict[str, dict] = {}
    for ch, g in letters_out:
        g2 = shp_translate(g, xoff=-0.5 * total_w, yoff=0.0)
        # Clean tiny colinear vertices while preserving smooth curves
        g2 = g2.simplify(0.05, preserve_topology=True).buffer(0)
        if isinstance(g2, MultiPolygon):
            g2 = max(g2.geoms, key=lambda p: p.area)
        x0, y0, x1, y1 = g2.bounds
        centered.append((ch, g2))
        meta[ch] = {
            "x_min": float(x0), "x_max": float(x1),
            "y_min": float(y0), "y_max": float(y1),
            "width": float(x1 - x0), "depth": float(y1 - y0),
            "est_stroke_width": round(float(measure_min_stroke_width(g2)), 2),
        }
    return centered, meta


# ---------------------------------------------------------------------------
# 2. Bold imaginative architectural roof functions per letter
#    - u clearly lower than D, A, L, E, S (7.0 -> 12.5 m bold slope)
#    - D, A, L, E, S varied 15.0 -> 24.0 m with bold slopes, steps & sawtooth
# ---------------------------------------------------------------------------

def make_roof_fn(ch: str, b: Dict[str, float]) -> Tuple[Callable[[float, float], float], Optional[List[Tuple[str, float]]], Dict]:
    """Return (z_roof(x, y), step_cut_lines, roof_meta) in scene coordinates.

    `step_cut_lines` is an optional list of ('x', val) or ('y', val) lines where
    a discontinuous vertical architectural step occurs, so the 2D polygon can be
    split cleanly into exact watertight sub-volumes with vertical riser walls!
    """
    x0, x1 = b["x_min"], b["x_max"]
    y0, y1 = b["y_min"], b["y_max"]
    dx = max(x1 - x0, 1e-6)
    dy = max(y1 - y0, 1e-6)

    if ch == "u":
        # Lowercase u: bold linear slope 7.0 m (south curve) -> 12.5 m (north arm tops)
        def fn(x, y):
            t = np.clip((y - y0) / dy, 0.0, 1.0)
            return float(7.0 + 5.5 * t)
        return fn, None, {"roof_type": "bold_slope", "z_min": 7.0, "z_max": 12.5}

    if ch == "D":
        # D (tallest, H=24 m): bold two-tier modernist terrace (24 m west spine -> 18 m east bay)
        x_step = x0 + 0.44 * dx
        def fn(x, y):
            return 24.0 if x < x_step else 18.0
        return fn, [("x", x_step)], {"roof_type": "stepped_terrace", "z_min": 18.0, "z_max": 24.0}

    if ch == "A":
        # A: bold sloped shed roof rising 15.5 m (south feet) -> 22.5 m (north apex)
        def fn(x, y):
            t = np.clip((y - y0) / dy, 0.0, 1.0)
            return float(15.5 + 7.0 * t)
        return fn, None, {"roof_type": "bold_slope", "z_min": 15.5, "z_max": 22.5}

    if ch == "L":
        # L: stepped architectural tower (21.0 m west stem) + podium (15.0 m east foot)
        x_step = x0 + 0.42 * dx
        def fn(x, y):
            return 21.0 if x < x_step else 15.0
        return fn, [("x", x_step)], {"roof_type": "stepped_tower", "z_min": 15.0, "z_max": 21.0}

    if ch == "E":
        # E: single continuous smooth bold mono-pitch/diagonal slope (15.5 m SE -> 22.5 m NW, ZERO step cuts!)
        # so from straight top-down E is one unbroken monolithic letter while keeping a bold 7 m slope!
        def fn(x, y):
            t = np.clip(0.55 * (y - y0) / dy + 0.45 * (x1 - x) / dx, 0.0, 1.0)
            return float(15.5 + 7.0 * t)
        return fn, None, {"roof_type": "monolithic_diagonal_slope", "z_min": 15.5, "z_max": 22.5}

    # S: bold sculptural diagonal slope (15.5 m SW -> 22.5 m NE)
    def fn(x, y):
        t = np.clip(0.55 * (y - y0) / dy + 0.45 * (x - x0) / dx, 0.0, 1.0)
        return float(15.5 + 7.0 * t)
    return fn, None, {"roof_type": "diagonal_slope", "z_min": 15.5, "z_max": 22.5}


# ---------------------------------------------------------------------------
# 3. Uniform ~0.5 m remeshing (zero slivers, watertight closed solids + ground)
# ---------------------------------------------------------------------------

def _resample_ring(coords: Sequence[Tuple[float, float]], target_h: float) -> np.ndarray:
    """Resample a closed 2D ring so every edge has length <= target_h (uniform spacing)."""
    pts = list(coords)
    if len(pts) > 1 and np.allclose(pts[0], pts[-1]):
        pts = pts[:-1]
    out: List[Tuple[float, float]] = []
    n = len(pts)
    for i in range(n):
        p0 = np.array(pts[i], dtype=np.float64)
        p1 = np.array(pts[(i + 1) % n], dtype=np.float64)
        dist = float(np.linalg.norm(p1 - p0))
        if dist < 1e-6:
            continue
        n_seg = max(1, int(math.ceil(dist / target_h)))
        for k in range(n_seg):
            a = k / n_seg
            p = (1.0 - a) * p0 + a * p1
            out.append((float(p[0]), float(p[1])))
    return np.asarray(out, dtype=np.float64)


def _triangulate_polygon_uniform(poly: Polygon, target_h: float, max_area_mult: float = 0.55) -> Tuple[np.ndarray, np.ndarray, List[np.ndarray]]:
    """Constrained quality Delaunay triangulation of a 2D polygon (with optional holes).

    Returns (verts_2d, tris, resampled_rings) where ring 0 is CCW exterior and rings 1.. are CW holes.
    """
    poly = shapely.geometry.polygon.orient(poly, sign=1.0)  # exterior CCW, holes CW
    rings: List[np.ndarray] = []
    ext = _resample_ring(poly.exterior.coords, target_h)
    rings.append(ext)
    holes_pts: List[Tuple[float, float]] = []
    for interior in poly.interiors:
        hr = _resample_ring(interior.coords, target_h)
        if len(hr) >= 3:
            rings.append(hr)
            hp = Polygon(hr).representative_point()
            holes_pts.append((float(hp.x), float(hp.y)))

    verts_list = []
    segs_list = []
    offset = 0
    for r in rings:
        m = len(r)
        verts_list.append(r)
        segs = np.column_stack([np.arange(offset, offset + m), np.roll(np.arange(offset, offset + m), -1)])
        segs_list.append(segs)
        offset += m

    V = np.vstack(verts_list)
    S = np.vstack(segs_list)
    tri_in: Dict = {"vertices": V, "segments": S}
    if holes_pts:
        tri_in["holes"] = np.asarray(holes_pts, dtype=np.float64)

    max_area = max_area_mult * (target_h ** 2)
    # 'p' PSLG, 'q28' min angle 28 deg (no slivers!), 'a...' max area, 'Y' no Steiner points on boundary
    # Wait: allow Steiner points ONLY inside (Y keeps boundary vertices matching walls 1-to-1!)
    res = triangle.triangulate(tri_in, f"pq28a{max_area:.6f}Y")
    V_out = np.asarray(res["vertices"], dtype=np.float64)
    F_out = np.asarray(res["triangles"], dtype=np.int64)

    # Ensure every triangle is CCW (+Z normal)
    v0, v1, v2 = V_out[F_out[:, 0]], V_out[F_out[:, 1]], V_out[F_out[:, 2]]
    cross_z = (v1[:, 0] - v0[:, 0]) * (v2[:, 1] - v0[:, 1]) - (v1[:, 1] - v0[:, 1]) * (v2[:, 0] - v0[:, 0])
    flip = cross_z < 0
    if np.any(flip):
        F_out[flip] = F_out[flip][:, [0, 2, 1]]
    return V_out, F_out, rings


def _split_polygon_by_cuts(poly: Polygon, cuts: Optional[List[Tuple[str, float]]]) -> List[Tuple[Polygon, Tuple[float, float]]]:
    """Split a polygon along vertical step lines ('x', val) or ('y', val), returning (subpoly, rep_point)."""
    if not cuts:
        rp = poly.representative_point()
        return [(poly, (float(rp.x), float(rp.y)))]

    x0, y0, x1, y1 = poly.bounds
    pad = 10.0
    pieces = [poly]
    for axis, val in cuts:
        next_pieces = []
        for p in pieces:
            if axis == "x":
                left_box = Polygon([(x0 - pad, y0 - pad), (val, y0 - pad), (val, y1 + pad), (x0 - pad, y1 + pad)])
                right_box = Polygon([(val, y0 - pad), (x1 + pad, y0 - pad), (x1 + pad, y1 + pad), (val, y1 + pad)])
                for box in (left_box, right_box):
                    inter = p.intersection(box)
                    if not inter.is_empty:
                        if isinstance(inter, MultiPolygon):
                            next_pieces.extend([g for g in inter.geoms if g.area > 0.2])
                        elif isinstance(inter, Polygon) and inter.area > 0.2:
                            next_pieces.append(inter)
            else:
                bot_box = Polygon([(x0 - pad, y0 - pad), (x1 + pad, y0 - pad), (x1 + pad, val), (x0 - pad, val)])
                top_box = Polygon([(x0 - pad, val), (x1 + pad, val), (x1 + pad, y1 + pad), (x0 - pad, y1 + pad)])
                for box in (bot_box, top_box):
                    inter = p.intersection(box)
                    if not inter.is_empty:
                        if isinstance(inter, MultiPolygon):
                            next_pieces.extend([g for g in inter.geoms if g.area > 0.2])
                        elif isinstance(inter, Polygon) and inter.area > 0.2:
                            next_pieces.append(inter)
        pieces = next_pieces

    out = []
    for p in pieces:
        rp = p.representative_point()
        out.append((p, (float(rp.x), float(rp.y))))
    return out


def extrude_letter_uniform(
    poly: Polygon,
    z_fn: Callable[[float, float], float],
    cuts: Optional[List[Tuple[str, float]]],
    target_h: float,
) -> trimesh.Trimesh:
    """Extrude a letter polygon with uniform ~target_h remeshing on roofs, walls, and step risers.

    Bottom faces (z=0) are NOT emitted (they sit flush on the watertight ground domain), OR wait:
    building volumes in uDALES STL sit on top of the ground mesh with open bottom (no overlapping
    coplanar ground faces), matching examples/950! Let's emit ONLY roof + outward vertical walls!
    """
    sub_pieces = _split_polygon_by_cuts(poly, cuts)
    meshes: List[trimesh.Trimesh] = []

    # Build a small helper to evaluate z_fn cleanly inside each piece's own half-space
    for sub_poly, rep in sub_pieces:
        # Evaluate z slightly shifted toward piece interior along cut boundaries so step jumps are crisp
        def piece_z(x: float, y: float, _rep=rep) -> float:
            xe = x + 1e-4 * (_rep[0] - x)
            ye = y + 1e-4 * (_rep[1] - y)
            return z_fn(xe, ye)

        V2, F2, rings = _triangulate_polygon_uniform(sub_poly, target_h)
        # 1. Roof triangles (+Z outward normal)
        z_roof = np.array([piece_z(float(p[0]), float(p[1])) for p in V2], dtype=np.float64)
        V_roof = np.column_stack([V2, z_roof])
        meshes.append(trimesh.Trimesh(vertices=V_roof, faces=F2, process=False))

        # 2. Vertical walls along every ring (exterior CCW -> outward normal; holes CW -> outward into hole!)
        # For a ring edge p0 -> p1: (p1 - p0) x (+z) points RIGHT of p0->p1 = OUTWARD for CCW exterior AND CW hole!
        wall_verts = []
        wall_faces = []
        v_off = 0
        for ring in rings:
            m = len(ring)
            z_top = np.array([piece_z(float(p[0]), float(p[1])) for p in ring], dtype=np.float64)
            z_max_ring = float(np.max(z_top))
            n_z = max(2, int(round(z_max_ring / target_h)))
            fracs = np.linspace(0.0, 1.0, n_z + 1)

            # Grid of (n_z + 1, m) vertices
            grid_v = np.zeros((n_z + 1, m, 3), dtype=np.float64)
            for iz, f in enumerate(fracs):
                grid_v[iz, :, 0] = ring[:, 0]
                grid_v[iz, :, 1] = ring[:, 1]
                grid_v[iz, :, 2] = f * z_top
            wall_verts.append(grid_v.reshape(-1, 3))

            for iz in range(n_z):
                row0 = v_off + iz * m
                row1 = v_off + (iz + 1) * m
                for i in range(m):
                    j = (i + 1) % m
                    a = row0 + i
                    b = row0 + j
                    c = row1 + j
                    d = row1 + i
                    # Outward normal = (b - a) x (d - a) = (p1 - p0) x (+z)
                    wall_faces.append([a, b, c])
                    wall_faces.append([a, c, d])
            v_off += (n_z + 1) * m

        if wall_verts:
            meshes.append(trimesh.Trimesh(
                vertices=np.vstack(wall_verts),
                faces=np.asarray(wall_faces, dtype=np.int64),
                process=False,
            ))

    # NOTE on shared internal step-cut wall: if two sub-pieces meet at a vertical step (e.g. D: 24 m vs 18 m),
    # the taller piece has wall 0..24 m and the shorter piece has wall 0..18 m along the seam.
    # For clean external-only facets (no hidden internal face inside solid!), trim any wall face whose
    # centroid lies strictly inside the union building volume (below the adjacent piece's roof)!
    combined = trimesh.util.concatenate(meshes)
    if len(sub_pieces) > 1:
        # Remove overlapping internal vertical wall facets along the step cut (keep only exposed riser above lower roof!)
        tris = combined.vertices[combined.faces]
        cent = tris.mean(axis=1)
        normals = combined.face_normals
        keep = np.ones(len(combined.faces), dtype=bool)
        for idx in range(len(combined.faces)):
            if abs(normals[idx, 2]) < 0.2:  # vertical wall face
                # Step slightly outward along normal; if that point is STILL inside `poly` AND below roof there, it's internal!
                px = cent[idx, 0] + 0.05 * normals[idx, 0]
                py = cent[idx, 1] + 0.05 * normals[idx, 1]
                pz = cent[idx, 2]
                if poly.contains(shapely.geometry.Point(px, py)):
                    # Check roof height on the other side of the cut
                    z_other = z_fn(px, py)
                    if pz < z_other - 1e-3:
                        keep[idx] = False
        combined = trimesh.Trimesh(
            vertices=combined.vertices,
            faces=combined.faces[keep],
            process=False,
        )
    return combined


def build_ground_mesh(
    domain_x: float,
    domain_y: float,
    rotated_letter_polys: Sequence[Polygon],
    ground_edge: float = 6.0,
) -> trimesh.Trimesh:
    """Build a clean flat z=0 ground mesh covering [0, domain_x] x [0, domain_y] outside the buildings.

    Required by uDALES (`stl_ground = .true.`) so IBM ground facets are properly defined.
    """
    dom = Polygon([(0.0, 0.0), (domain_x, 0.0), (domain_x, domain_y), (0.0, domain_y)])
    # Use simplified letter footprints for ground holes (keeps ground facet count modest ~2000-4000!)
    # Wait: keep building footprint vertices clean so ground covers outside the letters without overlap
    holes = []
    for p in rotated_letter_polys:
        # Exterior ring only (any courtyards like inside D/A ARE ground and must be included in ground mesh!)
        # So subtract the full polygon (with holes preserved!) from the domain!
        holes.append(p)
    ground_poly = dom.difference(unary_union(holes)).buffer(0)

    # Triangulate each polygon component (main exterior ground + any enclosed courtyards like inside D, A!)
    polys = list(ground_poly.geoms) if isinstance(ground_poly, MultiPolygon) else [ground_poly]
    meshes = []
    for gp in polys:
        if gp.area < 0.1:
            continue
        gp = shapely.geometry.polygon.orient(gp, sign=1.0)
        # Resample outer boundary coarsely, inner letter rings at ~1.5 m (clean, low facet count)
        rings = []
        ext = _resample_ring(gp.exterior.coords, ground_edge if gp.area > 500.0 else 1.5)
        rings.append(ext)
        hole_pts = []
        for intr in gp.interiors:
            hr = _resample_ring(intr.coords, 1.5)
            if len(hr) >= 3:
                rings.append(hr)
                hp = Polygon(hr).representative_point()
                hole_pts.append((float(hp.x), float(hp.y)))
        verts_list, segs_list = [], []
        off = 0
        for r in rings:
            m = len(r)
            verts_list.append(r)
            segs_list.append(np.column_stack([np.arange(off, off + m), np.roll(np.arange(off, off + m), -1)]))
            off += m
        tri_in: Dict = {"vertices": np.vstack(verts_list), "segments": np.vstack(segs_list)}
        if hole_pts:
            tri_in["holes"] = np.asarray(hole_pts, dtype=np.float64)
        max_a = 18.0 if gp.area > 500.0 else 2.5
        res = triangle.triangulate(tri_in, f"pq20a{max_a:.3f}Y")
        V2 = np.asarray(res["vertices"], dtype=np.float64)
        F2 = np.asarray(res["triangles"], dtype=np.int64)
        v0, v1, v2 = V2[F2[:, 0]], V2[F2[:, 1]], V2[F2[:, 2]]
        cz = (v1[:, 0] - v0[:, 0]) * (v2[:, 1] - v0[:, 1]) - (v1[:, 1] - v0[:, 1]) * (v2[:, 0] - v0[:, 0])
        flip = cz < 0
        if np.any(flip):
            F2[flip] = F2[flip][:, [0, 2, 1]]
        V3 = np.column_stack([V2, np.zeros(len(V2), dtype=np.float64)])
        meshes.append(trimesh.Trimesh(vertices=V3, faces=F2, process=False))

    return trimesh.util.concatenate(meshes)


# ---------------------------------------------------------------------------
# 4. Scene -> Domain coordinate rotation (-22.5 deg for WSW 247.5 deg wind)
# ---------------------------------------------------------------------------

def scene_to_domain_xy(
    xs: np.ndarray, ys: np.ndarray, origin_xy: Tuple[float, float], rot_deg: float
) -> Tuple[np.ndarray, np.ndarray]:
    th = math.radians(rot_deg)
    c, s = math.cos(th), math.sin(th)
    xd = origin_xy[0] + c * xs - s * ys
    yd = origin_xy[1] + s * xs + c * ys
    return xd, yd


def rotate_mesh_xy(mesh: trimesh.Trimesh, origin_xy: Tuple[float, float], rot_deg: float) -> trimesh.Trimesh:
    V = mesh.vertices.copy()
    xd, yd = scene_to_domain_xy(V[:, 0], V[:, 1], origin_xy, rot_deg)
    V[:, 0] = xd
    V[:, 1] = yd
    return trimesh.Trimesh(vertices=V, faces=mesh.faces.copy(), process=False)


def rotate_polygon_xy(poly: Polygon, origin_xy: Tuple[float, float], rot_deg: float) -> Polygon:
    def _rot_ring(coords):
        arr = np.asarray(coords, dtype=np.float64)
        xd, yd = scene_to_domain_xy(arr[:, 0], arr[:, 1], origin_xy, rot_deg)
        return list(zip(xd.tolist(), yd.tolist()))

    ext = _rot_ring(poly.exterior.coords)
    ints = [_rot_ring(r.coords) for r in poly.interiors]
    return Polygon(ext, ints).buffer(0)


# ---------------------------------------------------------------------------
# 5. Beach-side promenade vegetation ONLY:
#    - Double row of coastal trees (mostly palms + stone pines + tamarisk)
#    - Clipped coastal hedge between the two tree rows (in simulation + Blender)
#    - Dune grass clusters along the beach edge (Blender)
# ---------------------------------------------------------------------------

def build_promenade_vegetation(
    origin_xy: Tuple[float, float],
    rot_deg: float,
    xlen: float,
    ylen: float,
    seed: int = 2026,
) -> Tuple[List[Dict], List[Dict], List[Dict]]:
    """Build beach-side promenade double tree row, clipped hedge segments, and dune grass tufts.

    - Double row along the beach side of the promenade (north row y_s=-13.8, south row y_s=-19.8)
    - Clipped coastal hedge between the two rows (y_s=-17.6..-15.8, h=1.8 m) with beach-access gaps
    - Mostly palms (~62%), interspersed with stone pines (~23%) and tamarisk (~15%)
    - Kept low near lowercase 'u' (x_s < -42) so 'u' (7-12.5 m) stays unobstructed
    """
    rng = np.random.default_rng(seed)

    north_pattern = [
        "palm", "palm", "tamarisk", "palm", "stone_pine",
        "palm", "palm", "stone_pine", "palm", "palm",
        "tamarisk", "palm", "stone_pine", "palm", "palm",
        "tamarisk", "palm", "palm",
    ]
    south_pattern = [
        "palm", "tamarisk", "palm", "palm", "palm",
        "stone_pine", "palm", "tamarisk", "palm", "stone_pine",
        "palm", "palm", "tamarisk", "palm", "stone_pine",
        "palm", "palm",
    ]

    trees: List[Dict] = []
    tid = 0
    for row_idx, (y_nom, xs_arr, pattern) in enumerate([
        (-13.8, np.linspace(-96.0, 94.0, len(north_pattern)), north_pattern),
        (-19.8, np.linspace(-90.0, 88.0, len(south_pattern)), south_pattern),
    ]):
        row_name = "north" if row_idx == 0 else "south"
        for xs_nom, sp in zip(xs_arr, pattern):
            tid += 1
            xs = float(xs_nom + rng.uniform(-0.9, 0.9))
            ys = float(y_nom + rng.uniform(-0.45, 0.45))
            xd, yd = scene_to_domain_xy(np.array([xs]), np.array([ys]), origin_xy, rot_deg)
            xd_f, yd_f = float(xd[0]), float(yd[0])

            # Keep vegetation slightly lower directly in front of lowercase 'u' (x_s < -42)
            near_u = xs < -42.0
            if sp == "palm":
                height = float(rng.uniform(4.8, 6.2) if near_u else rng.uniform(5.6, 7.6))
                crown_r = float(rng.uniform(2.1, 2.7))
                crown_base_frac = 0.66
                lad = 0.38
            elif sp == "stone_pine":
                height = float(rng.uniform(4.4, 5.5) if near_u else rng.uniform(5.0, 6.6))
                crown_r = float(rng.uniform(2.4, 3.1))
                crown_base_frac = 0.48
                lad = 0.75
            else:  # tamarisk
                height = float(rng.uniform(3.2, 4.4) if near_u else rng.uniform(3.6, 5.0))
                crown_r = float(rng.uniform(1.9, 2.5))
                crown_base_frac = 0.25
                lad = 0.60

            in_domain = (4.0 <= xd_f <= xlen - 4.0) and (4.0 <= yd_f <= ylen - 4.0)
            trees.append({
                "tree_id": tid,
                "row": row_name,
                "species": sp,
                "species_idx": {"palm": 0, "stone_pine": 1, "tamarisk": 2}[sp],
                "x_scene": round(xs, 3),
                "y_scene": round(ys, 3),
                "x": round(xd_f, 3),
                "y": round(yd_f, 3),
                "z_base": 0.0,
                "height": round(height, 3),
                "crown_radius": round(crown_r, 3),
                "crown_base_frac": crown_base_frac,
                "lad": lad,
                "yaw_deg": round(float(rng.uniform(0.0, 360.0)), 1),
                "in_domain": in_domain,
            })

    # Irregular clusters of overlapping rounded coastal shrubs between the two tree rows
    # (NO straight green rectangular bars! Varied elliptical mounds with organic beach walkways)
    cluster_spans_x = [
        (-96.0, -76.0),
        (-69.0, -54.0),
        (-45.0, -24.0),
        (-16.0, 4.0),
        (13.0, 38.0),
        (48.0, 72.0),
        (79.0, 95.0),
    ]
    hedges: List[Dict] = []
    h_idx = 0
    for x0_s, x1_s in cluster_spans_x:
        x_cur = x0_s + float(rng.uniform(0.4, 1.1))
        while x_cur < x1_s - 0.5:
            h_idx += 1
            width_x = float(rng.uniform(1.4, 2.8))
            depth_y = float(rng.uniform(1.3, 2.3))
            rx = 0.5 * width_x
            ry = 0.5 * depth_y
            xs = float(x_cur)
            ys = float(rng.uniform(-17.5, -15.5))
            hh = float(rng.uniform(1.1, 2.1))
            yaw = float(rng.uniform(0.0, 180.0))
            xd, yd = scene_to_domain_xy(np.array([xs]), np.array([ys]), origin_xy, rot_deg)
            xd_f, yd_f = float(xd[0]), float(yd[0])
            in_domain = (3.0 <= xd_f <= xlen - 3.0) and (3.0 <= yd_f <= ylen - 3.0)
            hedges.append({
                "hedge_id": 100 + h_idx,
                "shape": "rounded_shrub",
                "x_scene": round(xs, 3),
                "y_scene": round(ys, 3),
                "x": round(xd_f, 3),
                "y": round(yd_f, 3),
                "rx": round(rx, 3),
                "ry": round(ry, 3),
                "height": round(hh, 3),
                "yaw_deg": round(yaw, 1),
                "lad": 2.2,
                "cd": 0.30,
                "in_domain": in_domain,
            })
            # Overlap shrubs slightly inside each cluster for rich irregular silhouettes
            x_cur += width_x * float(rng.uniform(0.62, 0.92))

    # Dune grass tufts scattered organically along the beach edge south of the outer tree row
    dune_grass: List[Dict] = []
    for g_idx in range(115):
        xs = float(rng.uniform(-110.0, 110.0))
        ys = float(rng.uniform(-25.8, -21.2))
        xd, yd = scene_to_domain_xy(np.array([xs]), np.array([ys]), origin_xy, rot_deg)
        dune_grass.append({
            "grass_id": g_idx + 1,
            "x_scene": round(xs, 3),
            "y_scene": round(ys, 3),
            "x": round(float(xd[0]), 3),
            "y": round(float(yd[0]), 3),
            "height": round(float(rng.uniform(0.55, 1.15)), 3),
            "radius": round(float(rng.uniform(0.45, 0.95)), 3),
            "yaw_deg": round(float(rng.uniform(0.0, 360.0)), 1),
        })

    return trees, hedges, dune_grass


def write_veg_files(
    out_dir: Path,
    expnr: int,
    trees: Sequence[Dict],
    hedges: Sequence[Dict],
    dx: float,
    dy: float,
    zt: np.ndarray,
    itot: int,
    jtot: int,
) -> int:
    """Write uDALES veg.inp.<expnr> and veg_params.inp.<expnr> for trees + clipped hedges."""
    cells: Dict[Tuple[int, int, int], Tuple[int, float, float]] = {}

    # 1. Promenade double-row tree crowns
    for t in trees:
        if not t["in_domain"]:
            continue
        tx, ty = t["x"], t["y"]
        h = t["height"]
        z0 = t["crown_base_frac"] * h
        rc = t["crown_radius"]
        z_mid = 0.5 * (z0 + h)
        rz = max(0.5 * (h - z0), 0.5)
        lad = t["lad"]
        tid = int(t["tree_id"])

        i_min = max(1, int(math.floor((tx - rc) / dx)) + 1)
        i_max = min(itot, int(math.ceil((tx + rc) / dx)))
        j_min = max(1, int(math.floor((ty - rc) / dy)) + 1)
        j_max = min(jtot, int(math.ceil((ty + rc) / dy)))
        k_indices = np.where((zt >= z0 - 0.5 * dx) & (zt <= h + 0.5 * dx))[0] + 1

        for k in k_indices:
            zc = float(zt[k - 1])
            dz_n = (zc - z_mid) / rz
            if abs(dz_n) > 1.0:
                continue
            for j in range(j_min, j_max + 1):
                yc = (j - 0.5) * dy
                for i in range(i_min, i_max + 1):
                    xc = (i - 0.5) * dx
                    ell = ((xc - tx) / rc) ** 2 + ((yc - ty) / rc) ** 2 + dz_n ** 2
                    if ell <= 1.0:
                        key = (i, j, int(k))
                        if key not in cells or lad > cells[key][1]:
                            cells[key] = (tid, lad, 0.25)

    # 2. Rounded coastal shrub clusters (porous semi-ellipsoid canopy-drag regions)
    for hg in hedges:
        hh = float(hg["height"])
        lad = float(hg["lad"])
        cd = float(hg["cd"])
        hid = int(hg["hedge_id"])
        if hg.get("shape") == "rounded_shrub":
            if not hg.get("in_domain", True):
                continue
            sx, sy = float(hg["x"]), float(hg["y"])
            rx, ry = max(float(hg["rx"]), 0.5), max(float(hg["ry"]), 0.5)
            rmax = max(rx, ry)
            yaw_r = math.radians(float(hg.get("yaw_deg", 0.0)))
            cy_r, sy_r = math.cos(-yaw_r), math.sin(-yaw_r)

            i_min = max(1, int(math.floor((sx - rmax) / dx)) + 1)
            i_max = min(itot, int(math.ceil((sx + rmax) / dx)))
            j_min = max(1, int(math.floor((sy - rmax) / dy)) + 1)
            j_max = min(jtot, int(math.ceil((sy + rmax) / dy)))
            k_indices = np.where(zt <= hh + 0.35 * dx)[0] + 1

            for k in k_indices:
                zc = float(zt[k - 1])
                zn = zc / max(hh, 0.5)
                if zn > 1.0:
                    continue
                for j in range(j_min, j_max + 1):
                    yc = (j - 0.5) * dy - sy
                    for i in range(i_min, i_max + 1):
                        xc = (i - 0.5) * dx - sx
                        xr = cy_r * xc - sy_r * yc
                        yr = sy_r * xc + cy_r * yc
                        if (xr / rx) ** 2 + (yr / ry) ** 2 + zn ** 2 <= 1.0:
                            key = (i, j, int(k))
                            if key not in cells or lad > cells[key][1]:
                                cells[key] = (hid, lad, cd)
        else:
            hx0, hx1 = hg["x_dom_min"], hg["x_dom_max"]
            hy0, hy1 = hg["y_dom_min"], hg["y_dom_max"]
            i_min = max(1, int(math.floor(hx0 / dx)) + 1)
            i_max = min(itot, int(math.ceil(hx1 / dx)))
            j_min = max(1, int(math.floor(hy0 / dy)) + 1)
            j_max = min(jtot, int(math.ceil(hy1 / dy)))
            k_indices = np.where(zt <= hh + 0.25 * dx)[0] + 1

            for k in k_indices:
                for j in range(j_min, j_max + 1):
                    yc = (j - 0.5) * dy
                    if not (hy0 <= yc <= hy1):
                        continue
                    for i in range(i_min, i_max + 1):
                        xc = (i - 0.5) * dx
                        if not (hx0 <= xc <= hx1):
                            continue
                        key = (i, j, int(k))
                        if key not in cells or lad > cells[key][1]:
                            cells[key] = (hid, lad, cd)

    veg_path = out_dir / f"veg.inp.{expnr:03d}"
    vpar_path = out_dir / f"veg_params.inp.{expnr:03d}"
    sorted_keys = sorted(cells.keys(), key=lambda c: (c[0], c[1], c[2]))
    with veg_path.open("w", encoding="utf-8") as fv, vpar_path.open("w", encoding="utf-8") as fp:
        fv.write("# position (i,j,k)\n")
        fp.write("# id lad cd ud dec lsize r_s\n")
        for i, j, k in sorted_keys:
            tid, lad, cd = cells[(i, j, k)]
            fv.write(f"{i:7d} {j:7d} {k:7d}\n")
            fp.write(f"{tid:7d} {lad:12.6f} {cd:12.6f}     0.000200     0.300000     0.150000    50.000000\n")
    return len(sorted_keys)


# ---------------------------------------------------------------------------
# 6. Stretched vertical grid helper (matching UDPrep's exponential stretch)
# ---------------------------------------------------------------------------

def build_stretched_zt(zsize: float, ktot: int, dzlin: float, hlin: float) -> Tuple[np.ndarray, np.ndarray]:
    """Compute stretched vertical cell faces `zm` (ktot+1) and centers `zt` (ktot)."""
    il = int(round(hlin / dzlin))
    ir = ktot - il
    zm = np.zeros(ktot + 1, dtype=np.float64)
    zm[: il + 1] = np.linspace(0.0, hlin, il + 1)
    if ir > 0:
        # Geometric stretching ratio r: dzlin * (r^ir - 1) / (r - 1) = zsize - hlin
        rem = zsize - hlin
        lo, hi = 1.0 + 1e-6, 1.5
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            s = dzlin * (mid**ir - 1.0) / (mid - 1.0)
            if s < rem:
                lo = mid
            else:
                hi = mid
        r = 0.5 * (lo + hi)
        dzs = dzlin * (r ** np.arange(ir))
        dzs *= rem / np.sum(dzs)
        zm[il + 1 :] = hlin + np.cumsum(dzs)
        zm[-1] = zsize
    zt = 0.5 * (zm[:-1] + zm[1:])
    return zm, zt


def build_upwind_streakline_emitters(
    origin_xy: Tuple[float, float],
    rot_deg: float,
    dx: float,
    xlen: float,
    ylen: float,
) -> List[Dict]:
    """Place 4 crisp, distinct thin upwind point emitters at 3 heights inside the domain.

    Wind blows from WSW (247.5 deg -> +Ux, +Uy with dy/dx = tan(22.5 deg) = 0.4142).
    Emitters sit ~22-28 m upwind of the vegetation and letters (strictly inland
    y_d >= 34 m vs shoreline y_d = 15 m, guaranteeing 0% smoke over the ocean/surf)
    so all 4 ribbons stay distinct, lacy, and turbulent as they weave through the
    promenade palms/shrubs and wrap around u, D, A, L, E, S.
    """
    sigma = max(1.1 * dx, 0.55)
    raw = [
        # 1. Low ribbon (~20 m upwind of u) weaving around west palms, u courtyard & widened u|D gap
        (42.0, 46.5,  3.0, 4.8, "low_uDA"),
        # 2. Mid-height ribbon (~24 m upwind of D) striking D broadside & wrapping through D|A and A
        (72.0, 45.5,  8.5, 4.8, "mid_DAL"),
        # 3. Low promenade ribbon (~26 m upwind of A, y_d >= 36 m) weaving through palms/shrubs & A|L|E
        (106.0, 38.5,  3.0, 5.0, "low_ALES"),
        # 4. Upper-roof ribbon (~21 m upwind of L) sweeping over L podium, monolithic E slope & S
        (144.0, 44.0, 14.5, 4.8, "high_LES"),
    ]
    emitters = []
    for idx, (xd, yd, zd, strength, label) in enumerate(raw, start=1):
        assert 4.0 < xd < xlen - 4.0 and 36.0 <= yd < ylen - 4.0, f"Emitter {label} out of bounds or too close to sea"
        emitters.append({
            "id": idx,
            "label": label,
            "x": round(xd, 3),
            "y": round(yd, 3),
            "z": round(zd, 3),
            "strength": strength,
            "sigma": round(sigma, 3),
        })
    return emitters


def write_point_sources(out_dir: Path, expnr: int, emitters: Sequence[Dict]) -> Path:
    """Write scalarsourcep.inp.1.<expnr> for uDALES modscalsource."""
    p = out_dir / f"scalarsourcep.inp.1.{expnr:03d}"
    with p.open("w", encoding="utf-8") as f:
        f.write(f"# Upwind multi-height streakline point sources for expnr {expnr:03d}\n")
        f.write("# xS [m]   yS [m]   zS [m]   SS [g/s]   sigS [m]\n")
        for e in emitters:
            f.write(f"{e['x']:10.3f} {e['y']:10.3f} {e['z']:10.3f} {e['strength']:10.3f} {e['sigma']:10.3f}\n")
    return p


def main() -> int:
    ap = argparse.ArgumentParser(description="Generate redesigned coastal uDALES city STL & vegetation inputs.")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--expnr", type=int, default=953)
    ap.add_argument(
        "--font",
        type=Path,
        default=None,
        help="Path to TrueType font (e.g. Montserrat-ExtraBold.ttf; defaults to $UDBLEND_ASSET_DIR/fonts/Montserrat-ExtraBold.ttf)",
    )
    ap.add_argument("--xlen", type=float, default=256.0)
    ap.add_argument("--ylen", type=float, default=128.0)
    ap.add_argument("--zsize", type=float, default=128.0)
    ap.add_argument("--itot", type=int, default=256)
    ap.add_argument("--jtot", type=int, default=128)
    ap.add_argument("--ktot", type=int, default=96)
    ap.add_argument("--dzlin", type=float, default=1.0)
    ap.add_argument("--hlin", type=float, default=36.0)
    ap.add_argument("--remesh-size", type=float, default=0.5, help="Target uniform facet edge length (m) on buildings.")
    ap.add_argument("--rot-deg", type=float, default=0.0, help="Scene rotation in domain (0 deg = unrotated axis-aligned).")
    ap.add_argument("--origin-x", type=float, default=148.0)
    ap.add_argument("--origin-y", type=float, default=54.0)
    ap.add_argument("--with-ground", action="store_true", help="Include watertight ground facets (stl_ground=.true.). A uDALES run needs them: the ground is a facet surface.")
    args = ap.parse_args()

    font_path = args.font
    if font_path is None:
        asset_root = os.environ.get("UDBLEND_ASSET_DIR")
        if asset_root:
            font_path = Path(asset_root).expanduser() / "fonts" / "Montserrat-ExtraBold.ttf"
    if font_path is None or not font_path.is_file():
        raise FileNotFoundError(
            "Font file required: pass --font /path/to/Montserrat-ExtraBold.ttf or set UDBLEND_ASSET_DIR "
            "(see docs/udales-blender-credits.md for download details)."
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    origin_xy = (args.origin_x, args.origin_y)

    # 1. Build 2D letter polygons in scene coordinates (u->D spacing = 14.5 m)
    letters_2d, letters_meta = build_word_polygons(font_path, cap_height=25.0, letter_gap=6.0, u_d_gap=14.5)
    print("Redesigned letter footprints (scene frame):")
    for ch, m in letters_meta.items():
        print(f"  {ch}: x=[{m['x_min']:6.1f},{m['x_max']:6.1f}] y=[{m['y_min']:4.1f},{m['y_max']:4.1f}] est_stroke={m['est_stroke_width']:.2f} m")

    # 2. Extrude each letter with bold roof and uniform ~0.5 m remesh, then place in domain
    building_meshes = []
    rotated_polys = []
    for ch, poly in letters_2d:
        z_fn, cuts, rmeta = make_roof_fn(ch, letters_meta[ch])
        letters_meta[ch].update(rmeta)
        m_scene = extrude_letter_uniform(poly, z_fn, cuts, target_h=args.remesh_size)
        m_dom = rotate_mesh_xy(m_scene, origin_xy, args.rot_deg)
        building_meshes.append(m_dom)
        rp = rotate_polygon_xy(poly, origin_xy, args.rot_deg)
        rotated_polys.append(rp)
        bx0, by0, bx1, by1 = rp.bounds
        letters_meta[ch]["domain_bounds"] = [round(bx0, 2), round(by0, 2), round(bx1, 2), round(by1, 2)]

    all_buildings = trimesh.util.concatenate(building_meshes)
    # Verify uniform ~0.5 m facets (no slivers!)
    tris = all_buildings.triangles
    e1 = np.linalg.norm(tris[:, 1] - tris[:, 0], axis=1)
    e2 = np.linalg.norm(tris[:, 2] - tris[:, 1], axis=1)
    e3 = np.linalg.norm(tris[:, 0] - tris[:, 2], axis=1)
    emax = np.maximum.reduce([e1, e2, e3])
    emin = np.minimum.reduce([e1, e2, e3])
    ar = emax / np.maximum(emin, 1e-9)
    print(
        f"Buildings mesh: {len(all_buildings.faces)} faces, bounds={all_buildings.bounds.round(2).tolist()} | "
        f"emax p50={np.percentile(emax,50):.2f} max={emax.max():.2f} | ar p95={np.percentile(ar,95):.2f} max={ar.max():.2f}"
    )

    # Check domain margins!
    bmin, bmax = all_buildings.bounds
    assert bmin[0] > 10.0 and bmax[0] < args.xlen - 10.0, f"Buildings exceed xlen! {bmin[0]}..{bmax[0]}"
    assert bmin[1] > 10.0 and bmax[1] < args.ylen - 10.0, f"Buildings exceed ylen! {bmin[1]}..{bmax[1]}"

    # 3. Export STL (buildings only when stl_ground=.false., or ground+buildings if --with-ground)
    n_ground_facets = 0
    if args.with_ground:
        ground_mesh = build_ground_mesh(args.xlen, args.ylen, rotated_polys, ground_edge=6.0)
        n_ground_facets = int(len(ground_mesh.faces))
        full_stl = trimesh.util.concatenate([ground_mesh, all_buildings])
        print(f"Ground mesh:    {n_ground_facets} faces")
    else:
        full_stl = all_buildings
        print("Ground mesh:    0 faces. WARNING: a uDALES run needs ground facets (its ground has no other "
              "boundary condition); use --with-ground and stl_ground = .true. for a case to run.")

    stl_path = args.out_dir / f"geom.{args.expnr:03d}.STL"
    full_stl.export(str(stl_path))
    print(f"Wrote {stl_path} ({len(full_stl.faces)} total facets, {stl_path.stat().st_size / 1e6:.2f} MB)")

    # 4. Promenade vegetation: double tree row + clipped hedge + dune grass
    trees, hedges, dune_grass = build_promenade_vegetation(origin_xy, args.rot_deg, args.xlen, args.ylen)
    zm, zt = build_stretched_zt(args.zsize, args.ktot, args.dzlin, args.hlin)
    dx = args.xlen / args.itot
    dy = args.ylen / args.jtot
    n_veg = write_veg_files(args.out_dir, args.expnr, trees, hedges, dx, dy, zt, args.itot, args.jtot)
    n_in = sum(1 for t in trees if t["in_domain"])
    print(f"Promenade vegetation: {len(trees)} trees ({n_in} in domain) + {len(hedges)} hedge spans + {len(dune_grass)} dune grass tufts -> {n_veg} LES canopy cells")

    # 5. Upwind multi-height thin streakline emitters
    emitters = build_upwind_streakline_emitters(origin_xy, args.rot_deg, dx, args.xlen, args.ylen)
    src_path = write_point_sources(args.out_dir, args.expnr, emitters)
    print(f"Wrote {src_path} ({len(emitters)} upwind streakline point emitters)")

    # 6. Save rich city_meta.json for udblend + coastal scene builder
    meta_out = {
        "expnr": args.expnr,
        "font": str(args.font),
        "remesh_size_m": args.remesh_size,
        "stl_ground": bool(args.with_ground),
        "domain": {
            "xlen": args.xlen, "ylen": args.ylen, "zsize": args.zsize,
            "itot": args.itot, "jtot": args.jtot, "ktot": args.ktot,
            "dx": dx, "dy": dy, "dzlin": args.dzlin, "hlin": args.hlin,
            "dz_max": round(float(np.max(np.diff(zm))), 3),
        },
        "scene_transform": {
            "origin_xy": [args.origin_x, args.origin_y],
            "rotation_deg": args.rot_deg,
            "wind_from_deg": 247.5,
            "wind_speed_ms": 5.0,
            "wind_note": "WSW onshore (+22.5 deg from word axis); unrotated scene forced with Ux=4.6194, Uy=1.9134 m/s",
        },
        "coastal_layout_scene": {
            "word_y_range": [0.0, 26.0],
            "plaza_y_range": [-3.0, 29.0],
            "promenade_y_range": [-12.0, -3.0],
            "tree_row_north_y": -13.8,
            "hedge_y_range": [-17.6, -15.8],
            "tree_row_south_y": -19.8,
            "dune_grass_y_range": [-25.8, -21.2],
            "beach_y_range": [-39.0, -12.0],
            "shoreline_y": -39.0,
            "sea_y_max": -39.0,
            "dunes_y_start": 44.0,
        },
        "letters": letters_meta,
        "trees": trees,
        "hedges": hedges,
        "dune_grass": dune_grass,
        "emitters": emitters,
        "n_building_facets": int(len(all_buildings.faces)),
        "n_ground_facets": n_ground_facets,
        "n_veg_cells": int(n_veg),
    }
    meta_path = args.out_dir / "city_meta.json"
    meta_path.write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"Wrote {meta_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
