#!/usr/bin/env python3
"""Generate Stage 4 Production (30.0 s = 720 frames @ 24 fps) Blender configs:
  1. 16:9 30.0 s 4-chapter continuous sweep landing on near-orthographic straight top-down (89.6 deg, 850 mm):
       - Chapter A (0.0-9.5 s, f 1..228):     Wind (pedestrian opening f=1..132 -> unhurried crane-up f=132..228, NO smoke)
       - Chapter B (9.5-15.5 s, f 228..372):  Wind-induced pressure (unlit ground + unified facade Cp, NO smoke)
       - Chapter C (15.5-23.5 s, f 372..564): Pollutant transport (REAL simulation-timed smoke turns on at f=372, roof-masked)
       - Chapter D (23.5-30.0 s, f 564..720): End card (locked straight top-down, NE streaming roof-masked smoke, zero ribbons)
  2. 9:16 30.0 s portrait social cut with matching 4-chapter choreography
  3. 5 s seamless straight top-down near-orthographic loop
"""
from __future__ import annotations

import argparse
import copy
import json
import math
import os
from pathlib import Path
from typing import Optional

from udblend.styles import get_style_preset


def _orbit_pt(tgt, dist: float, elev_deg: float, azim_deg: float):
    el = math.radians(elev_deg)
    az = math.radians(azim_deg)
    return [
        round(tgt[0] + dist * math.cos(el) * math.sin(az), 3),
        round(tgt[1] - dist * math.cos(el) * math.cos(az), 3),
        round(tgt[2] + dist * math.sin(el), 3),
    ]


def _build_dolly_keyframes(
    *,
    f_start: int,
    f_end: int,
    steps: int,
    start_tgt,
    end_tgt,
    start_elev_deg: float,
    end_elev_deg: float,
    start_azim_deg: float,
    end_azim_deg: float,
    start_lens: float,
    end_lens: float,
    start_fov_w: float,
    end_fov_w: float,
    horiz_sensor_mm: float = 36.0,
    dof_fstop: float = 11.0,
    include_first: bool = False,
    easing: str = "smootherstep",
) -> list[dict]:
    """Generate dense analytical orbital/dolly-zoom keyframes so apparent scale & rise stay rock-steady."""
    kfs = []
    i0 = 0 if include_first else 1
    for i in range(i0, steps + 1):
        s = i / float(steps)
        if easing == "linear":
            e = s
        elif easing == "smoothstep":
            e = s * s * (3.0 - 2.0 * s)
        else:
            e = s * s * s * (s * (6.0 * s - 15.0) + 10.0)
        f = int(round(f_start + (f_end - f_start) * s))
        lens = start_lens * ((end_lens / start_lens) ** e)
        fw = start_fov_w + (end_fov_w - start_fov_w) * e
        dist = fw * lens / horiz_sensor_mm
        el = start_elev_deg + (end_elev_deg - start_elev_deg) * e
        az = start_azim_deg + (end_azim_deg - start_azim_deg) * e
        tgt = [
            round(start_tgt[k] + (end_tgt[k] - start_tgt[k]) * e, 3)
            for k in range(3)
        ]
        kfs.append({
            "frame": f,
            "location": _orbit_pt(tgt, dist, el, az),
            "target": tgt,
            "lens": round(lens, 3),
            "dof_fstop": dof_fstop,
            "dof_distance": round(dist, 1),
        })
    return kfs


def build_configs(
    base_look_path: Optional[Path],
    out_dir: Path,
    *,
    asset_dir: Optional[Path] = None,
    mode: str = "production",
    smoke_frame_start: int = 372,
    smoke_density_scale: float = 0.18,
    smoke_density_max: float = 0.22,
    smoke_emission_strength: float = 3.8,
) -> None:
    if base_look_path is not None and base_look_path.is_file():
        base = json.loads(base_look_path.read_text(encoding="utf-8"))
    else:
        base = get_style_preset("udales-photoreal")
        base.setdefault("coastal", {})
    base.setdefault("coastal", {})
    base["coastal"]["enabled"] = True
    if asset_dir is not None:
        base["asset_dir"] = str(asset_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    is_prod = (mode == "production")
    spp_16 = 96 if is_prod else 24
    spp_soc = 96 if is_prod else 24
    spp_loop = 96 if is_prod else 24
    res_16 = [3840, 2160] if is_prod else [960, 540]
    res_soc = [1080, 1920] if is_prod else [540, 960]
    res_loop = [1920, 1080] if is_prod else [960, 540]

    # Golden-hour Nishita sun raking across south/west building facades, palms & rolling dunes
    base["world"]["sun_elevation_deg"] = 18.0
    base["world"]["sun_rotation_deg"] = 140.0

    # Far extent = 120 km closes the Nishita lower-hemisphere dark gap completely
    base["coastal"]["far_extent"] = 120000.0
    base["coastal"]["horizon_fade"] = {
        "enabled": True,
        "fade_start": 1200.0,
        "fade_end": 18000.0,
        "fade_power": 0.85,
        "color": [1.0, 0.94, 0.78, 1.0],
        "strength": 2.25,
    }
    # Relative Poly Haven CC0 shrub and dune grass paths (resolved under asset_dir / UDBLEND_ASSET_DIR)
    base["coastal"]["shrub_blends"] = [
        "shrubs/searsia_lucida/searsia_lucida_2k.blend",
        "shrubs/shrub_02/shrub_02_2k.blend",
        "shrubs/shrub_01/shrub_01_2k.blend",
        "shrubs/shrub_03/shrub_03_2k.blend",
        "shrubs/shrub_04/shrub_04_2k.blend",
    ]
    base["coastal"]["grass_blends"] = [
        "grass/grass_medium_02/grass_medium_02_2k.blend",
        "grass/grass_bermuda_01/grass_bermuda_01_2k.blend",
    ]

    # Thin, airy, pure sunlit white smoke (ZERO tan/brown tint; roof-height masked in VDB export!)
    # Lower density_floor (0.015) + scale_factor=2.4 reveals full downwind canyons & NE wake plumes
    # while density_max=0.22 keeps emitter cores delicate and airy!
    base["smoke"] = {
        "color": [0.96, 0.985, 1.0, 1.0],
        "absorption_color": [0.98, 0.992, 1.0, 1.0],
        "density_floor": 0.015,
        "density_scale": float(smoke_density_scale),
        "density_gamma": 1.0,
        "density_max": float(smoke_density_max),
        "anisotropy": 0.72,
        "emission_color": [0.95, 0.98, 1.0, 1.0],
        "emission_strength": float(smoke_emission_strength),
        "emission_max": 0.56,
    }

    # Unified fixed Cp colormap (cp_range=0.35): unlit ground Cp + 35% unlit facade Cp
    unified_cp_stops = [
        [0.05, 0.04, 0.20, 0.60, 1.0],
        [0.27, 0.22, 0.50, 0.84, 1.0],
        [0.50, 0.84, 0.81, 0.76, 1.0],
        [0.73, 0.93, 0.35, 0.19, 1.0],
        [0.95, 0.74, 0.09, 0.05, 1.0],
    ]
    base["pressure"] = {
        "smooth": True,
        "attribute": "pressure_norm_smooth",
        "mix": 0.0,
        "blend_type": "MIX",
        "ground_emission_strength": 4.2,
        "wall_emission_mix": 0.35,
        "wall_emission_strength": 4.2,
        "wall_specular_level": 0.12,
        "colormap": unified_cp_stops,
        "ground_colormap": unified_cp_stops,
    }

    # Clearly visible opening backlit gust-thresholded blowing sand streaks (z < 1 m)
    base["blowing_sand"] = {
        "half_width": 0.012,
        "alpha": 0.58,
        "color": [0.97, 0.88, 0.68, 1.0],
        "emission_color": [1.0, 0.91, 0.72, 1.0],
        "emission_strength": 1.6,
    }

    # Strictly MONOCHROME WHITE speed-encoded comet-tail particles (ZERO teal hue!):
    # Speed |U| encoded purely via width (0.14 -> 0.44 m head) & brightness (0.45 -> 2.40 x base)!
    base["flow_particles"] = {
        "head_width_min": 0.14,
        "head_width": 0.44,
        "tail_width": 0.03,
        "color": [0.98, 0.99, 1.0, 1.0],
        "emission_strength": 6.0,
        "speed_brightness_min": 0.45,
        "speed_brightness_max": 2.40,
        "max_alpha": 0.94,
        "opacity": 1.0,
    }

    # Strictly MONOCHROME WHITE rake-seeded flat twisting architectural bands (ZERO teal hue!):
    # Refined sleek width (0.30 -> 0.66 m) & brightness (0.60 -> 2.25 x base) so both fast gap jets
    # and shadowed leeward wake curls read crisply; 3D twist via lit top vs cool-shaded underside!
    base["flow_ribbons"] = {
        "width_min": 0.30,
        "width": 0.66,
        "tail_width": 0.04,
        "alpha": 0.72,
        "roughness": 0.28,
        "color": [0.99, 0.995, 1.0, 1.0],
        "back_color": [0.56, 0.60, 0.66, 1.0],
        "edge_color": [0.76, 0.78, 0.81, 1.0],
        "emission_strength": 3.8,
        "speed_brightness_min": 0.60,
        "speed_brightness_max": 2.25,
        "opacity": 1.0,
    }

    # --- Exact 30.0 s Stage 4 Production 4-Chapter Timeline (720 frames @ 24 fps) ---
    # (+2.0 s longer Wind chapter -> Ch A 0.0-9.5 s [f 1..228], Ch B 9.5-15.5 s [f 228..372],
    #  Ch C 15.5-23.5 s [f 372..564], Ch D End card 23.5-30.0 s [f 564..720])
    sf0 = int(smoke_frame_start)
    sd_val = float(smoke_density_scale)
    timeline_v7 = {
        "frame_start": 1,
        "frame_end": 720,
        "smoke_frame_start": sf0,
        "smoke_frame_offset": 0,
        "sand_max_frame": 195,  # Blowing sand active throughout extended Chapter A pedestrian opening
        # Literally ZERO smoke in Chapters A & B; real simulation smoke turns ON at f=sf0 (~372)
        # and streams cleanly NE through Chapter C & Chapter D end card!
        "smoke_density_keyframes": [
            [1, 0.0],
            [max(1, sf0 - 1), 0.0],
            [sf0 + 2, sd_val],
            [720, sd_val],
        ],
        # Chapter B (Wind-induced pressure): fade in f=233..263 -> 0.92, hold to 372, fade out f=372..408
        "pressure_mix_keyframes": [
            [1, 0.0],
            [233, 0.0],
            [263, 0.92],
            [372, 0.92],
            [408, 0.0],
            [720, 0.0],
        ],
        # Chapter A full white particles (1.0) -> Chapter B faint (0.35) -> Chapter C (0.20) -> Chapter D (0.08)
        "flow_particles_opacity_keyframes": [
            [1, 1.0],
            [223, 1.0],
            [258, 0.35],
            [372, 0.35],
            [408, 0.20],
            [564, 0.20],
            [588, 0.08],
            [720, 0.08],
        ],
        # Chapter A full parallel rake ribbons (1.0) -> fade cleanly OUT f=223..258 -> STRICTLY OFF through B, C, D!
        "flow_ribbons_opacity_keyframes": [
            [1, 1.0],
            [223, 1.0],
            [258, 0.0],
            [720, 0.0],
        ],
    }

    # --- 1. Full Film 16:9 (30.0 s = 720 frames @ 24 fps) ---
    c16 = copy.deepcopy(base)
    c16["render"]["resolution"] = res_16
    c16["render"]["samples"] = spp_16
    c16["render"]["fps"] = 24
    c16["render"]["volume_bounces"] = 4
    c16["render"]["volume_step_rate"] = 0.5 if is_prod else 1.0
    c16["timeline"] = copy.deepcopy(timeline_v7)

    t_228_16 = [0.0, 4.0, 7.0]
    t_372_16 = [0.0, -2.0, 5.0]
    t_564_16 = [0.0, -17.0, 2.0]

    kfs_16 = [
        # Chapter A Opening (f 1..132, 5.5 s): Low sunlit pedestrian beach view (z ~ 3.8..5.2 m, f/2.8 DOF), word unreadable
        {"frame": 1,   "location": [54.0, -30.5, 3.8], "target": [-6.0, 10.0, 10.5], "lens": 42.0, "dof_fstop": 2.8,  "dof_distance": 38.0},
        {"frame": 66,  "location": [46.0, -31.5, 4.3], "target": [-4.0, 10.5, 10.5], "lens": 42.0, "dof_fstop": 2.8,  "dof_distance": 40.0},
        {"frame": 132, "location": [36.0, -34.5, 5.2], "target": [-2.0, 10.0, 10.0], "lens": 40.0, "dof_fstop": 3.4,  "dof_distance": 48.0},
        # Chapter A Crane-up (f 132..228, 4.0 s): Unhurried rise (elev 8 deg -> 34 deg, DOF -> f/11), order -> turbulence!
        {"frame": 180, "location": _orbit_pt([0.0, 8.0, 8.0], 184.0, 22.0, 8.0),  "target": [0.0, 8.0, 8.0], "lens": 33.0, "dof_fstop": 8.0,  "dof_distance": 182.0},
        {"frame": 228, "location": _orbit_pt(t_228_16, 206.0, 34.0, 4.0),         "target": t_228_16,        "lens": 36.0, "dof_fstop": 11.0, "dof_distance": 206.0},
    ]
    # Chapter B (f 228..372, 6.0 s): Continuous rise (elev 34 deg -> 56 deg) over Wind-induced pressure
    kfs_16.extend(_build_dolly_keyframes(
        f_start=228, f_end=372, steps=8,
        start_tgt=t_228_16, end_tgt=t_372_16,
        start_elev_deg=34.0, end_elev_deg=56.0,
        start_azim_deg=4.0, end_azim_deg=1.5,
        start_lens=36.0, end_lens=44.0,
        start_fov_w=206.0, end_fov_w=206.0,
        horiz_sensor_mm=36.0, dof_fstop=11.0, include_first=False, easing="linear",
    ))
    # Chapter C (f 372..564, 8.0 s): Continuous rise + dolly zoom (elev 56 deg -> 89.6 deg, lens 44 -> 850 mm)
    kfs_16.extend(_build_dolly_keyframes(
        f_start=372, f_end=564, steps=28,
        start_tgt=t_372_16, end_tgt=t_564_16,
        start_elev_deg=56.0, end_elev_deg=89.6,
        start_azim_deg=1.5, end_azim_deg=0.0,
        start_lens=44.0, end_lens=850.0,
        start_fov_w=204.0, end_fov_w=236.0,
        horiz_sensor_mm=36.0, dof_fstop=11.0, include_first=False, easing="smootherstep",
    ))
    # Chapter D End Card Hold (f 564..720, 6.5 s): Locked straight top-down (89.6 deg, 850 mm)
    end_kf_16 = copy.deepcopy(kfs_16[-1])
    end_kf_16["frame"] = 720
    kfs_16.append(end_kf_16)

    c16["cameras"] = {
        "film_16x9": {
            "space": "scene",
            "clip_end": 150000.0,
            "keyframes": kfs_16,
        }
    }
    c16["active_camera"] = "film_16x9"
    (out_dir / "config_16x9.json").write_text(json.dumps(c16, indent=2) + "\n", encoding="utf-8")

    # --- 2. Social Cut 9:16 (30.0 s = 720 frames @ 24 fps) ---
    cs = copy.deepcopy(base)
    cs["render"]["resolution"] = res_soc
    cs["render"]["samples"] = spp_soc
    cs["render"]["fps"] = 24
    cs["render"]["volume_bounces"] = 4
    cs["render"]["volume_step_rate"] = 0.5 if is_prod else 1.0
    cs["timeline"] = copy.deepcopy(timeline_v7)

    t_228_9 = [0.0, 4.0, 7.0]
    t_372_9 = [0.0, -4.0, 5.0]
    t_564_9 = [0.0, -24.0, 2.0]

    kfs_9 = [
        {"frame": 1,   "location": [52.0, -30.5, 3.8], "target": [-6.0, 10.0, 10.5], "lens": 35.0, "dof_fstop": 2.8,  "dof_distance": 38.0},
        {"frame": 66,  "location": [44.0, -31.5, 4.3], "target": [-4.0, 10.5, 10.5], "lens": 35.0, "dof_fstop": 2.8,  "dof_distance": 40.0},
        {"frame": 132, "location": [34.0, -34.5, 5.2], "target": [-2.0, 10.0, 10.0], "lens": 33.0, "dof_fstop": 3.4,  "dof_distance": 48.0},
        {"frame": 180, "location": _orbit_pt([0.0, 8.0, 8.5], 190.0, 21.0, 9.0),  "target": [0.0, 8.0, 8.5], "lens": 30.0, "dof_fstop": 8.0,  "dof_distance": 186.0},
        {"frame": 228, "location": _orbit_pt(t_228_9, 255.0, 34.0, 4.0),          "target": t_228_9,         "lens": 34.0, "dof_fstop": 11.0, "dof_distance": 255.0},
    ]
    fov_w_228_9 = 255.0 * 20.25 / 34.0
    kfs_9.extend(_build_dolly_keyframes(
        f_start=228, f_end=372, steps=8,
        start_tgt=t_228_9, end_tgt=t_372_9,
        start_elev_deg=34.0, end_elev_deg=56.0,
        start_azim_deg=4.0, end_azim_deg=1.5,
        start_lens=34.0, end_lens=40.0,
        start_fov_w=fov_w_228_9, end_fov_w=172.0,
        horiz_sensor_mm=20.25, dof_fstop=11.0, include_first=False, easing="linear",
    ))
    kfs_9.extend(_build_dolly_keyframes(
        f_start=372, f_end=564, steps=28,
        start_tgt=t_372_9, end_tgt=t_564_9,
        start_elev_deg=56.0, end_elev_deg=89.6,
        start_azim_deg=1.5, end_azim_deg=0.0,
        start_lens=40.0, end_lens=850.0,
        start_fov_w=172.0, end_fov_w=214.0,
        horiz_sensor_mm=20.25, dof_fstop=11.0, include_first=False, easing="smootherstep",
    ))
    end_kf_9 = copy.deepcopy(kfs_9[-1])
    end_kf_9["frame"] = 720
    kfs_9.append(end_kf_9)

    cs["cameras"] = {
        "social_9x16": {
            "space": "scene",
            "clip_end": 150000.0,
            "keyframes": kfs_9,
        }
    }
    cs["active_camera"] = "social_9x16"
    (out_dir / "config_9x16.json").write_text(json.dumps(cs, indent=2) + "\n", encoding="utf-8")

    # --- 3. Seamless 5 s Straight Top-Down Near-Orthographic Loop (144 f -> 120 f = 5.0 s crossfade) ---
    cl = copy.deepcopy(base)
    cl["render"]["resolution"] = res_loop
    cl["render"]["samples"] = spp_loop
    cl["render"]["fps"] = 24
    cl["render"]["volume_bounces"] = 4
    cl["render"]["volume_step_rate"] = 0.5 if is_prod else 1.0
    cl["timeline"] = {
        "frame_start": 1,
        "frame_end": 144,
        "smoke_frame_start": 1,
        "smoke_frame_offset": 210,  # Fully developed NE streaming roof-masked 0.25 m smoke (VDB f=211..354)
        "flow_particles_frame_offset": 564,
        "flow_ribbons_frame_offset": 564,
        "sand_max_frame": 1,
        "smoke_density_keyframes": [[1, sd_val], [144, sd_val]],
        "pressure_mix_keyframes": [[1, 0.0], [144, 0.0]],
        "flow_particles_opacity_keyframes": [[1, 0.12], [144, 0.12]],
        "flow_ribbons_opacity_keyframes": [[1, 0.0], [144, 0.0]],
    }
    t_loop = [0.0, 2.0, 0.0]
    loop_dist = 232.0 * 850.0 / 36.0
    cl["cameras"] = {
        "loop_topdown": {
            "space": "scene",
            "location": [0.0, 2.0, round(loop_dist, 2)],
            "target": t_loop,
            "lens": 850.0,
            "clip_end": 150000.0,
        }
    }
    cl["active_camera"] = "loop_topdown"
    (out_dir / "config_loop.json").write_text(json.dumps(cl, indent=2) + "\n", encoding="utf-8")

    print(f"Wrote 3 Stage 4 {mode} configs (30.0 s / 720 f, smoke_frame_start={sf0}) -> {out_dir}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--base",
        type=Path,
        default=None,
        help="Optional base look JSON (defaults to udblend.styles 'udales-photoreal' preset)",
    )
    ap.add_argument(
        "--asset-dir",
        type=Path,
        default=Path(os.environ["UDBLEND_ASSET_DIR"]) if os.environ.get("UDBLEND_ASSET_DIR") else None,
        help="Root directory for external assets (or set UDBLEND_ASSET_DIR)",
    )
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--mode", choices=["animatic", "production"], default="production")
    ap.add_argument("--smoke-frame-start", type=int, default=372)
    ap.add_argument("--smoke-density-scale", type=float, default=0.18)
    ap.add_argument("--smoke-density-max", type=float, default=0.22)
    ap.add_argument("--smoke-emission-strength", type=float, default=3.8)
    args = ap.parse_args()
    build_configs(
        args.base,
        args.out_dir,
        asset_dir=args.asset_dir,
        mode=args.mode,
        smoke_frame_start=args.smoke_frame_start,
        smoke_density_scale=args.smoke_density_scale,
        smoke_density_max=args.smoke_density_max,
        smoke_emission_strength=args.smoke_emission_strength,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
