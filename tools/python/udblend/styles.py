"""Reusable uDALES visual style presets and colour-vision-deficiency-safe colour maps.

Encapsulates the calibrated "uDALES house look" developed during the 0.25 m
showcase film so scripted pipelines, interactive users, and future papers or
films can apply a consistent photoreal, architectural-model, or dark-glow look
with a single preset name (`--style udales-photoreal`).

This module has no Blender (`bpy`) dependency and can be imported offline in
export scripts, config builders, and unit tests.
"""
from __future__ import annotations

import copy
from typing import Any, Dict, List, Optional


# ---------------------------------------------------------------------------
# CVD-safe colour ramps: list of [position, r, g, b, a] linear RGBA stops
# ---------------------------------------------------------------------------

COLORMAPS: Dict[str, List[List[float]]] = {
    # Diverging surface/ground Cp ramp: deep slate-blue (suction) -> pale sky ->
    # neutral concrete off-white midpoint -> coral -> crimson-coral (stagnation).
    "cp_coral_blue": [
        [0.05, 0.04, 0.20, 0.60, 1.0],
        [0.27, 0.22, 0.50, 0.84, 1.0],
        [0.50, 0.84, 0.81, 0.76, 1.0],
        [0.73, 0.93, 0.35, 0.19, 1.0],
        [0.95, 0.74, 0.09, 0.05, 1.0],
    ],
    # Companion diverging temperature-anomaly ramp for SEB / urban heat visuals:
    # cool teal-slate -> neutral concrete off-white -> warm ochre -> terracotta.
    "temp_thermal": [
        [0.05, 0.05, 0.26, 0.42, 1.0],
        [0.28, 0.24, 0.56, 0.66, 1.0],
        [0.50, 0.84, 0.81, 0.76, 1.0],
        [0.72, 0.94, 0.54, 0.16, 1.0],
        [0.95, 0.72, 0.12, 0.08, 1.0],
    ],
    # Monochrome white ramp for wind speed (brightness/width carry magnitude,
    # avoiding any hue clash with pressure or thermal overlays).
    "speed_mono_white": [
        [0.00, 0.56, 0.60, 0.66, 1.0],
        [0.50, 0.88, 0.90, 0.94, 1.0],
        [1.00, 1.00, 1.00, 1.00, 1.0],
    ],
    # Luminous cyan-to-amber diverging ramp for dark/keynote renders.
    "dark_glow_cp": [
        [0.05, 0.04, 0.38, 0.85, 1.0],
        [0.28, 0.10, 0.72, 0.95, 1.0],
        [0.50, 0.22, 0.24, 0.28, 1.0],
        [0.72, 0.98, 0.52, 0.12, 1.0],
        [0.95, 1.00, 0.22, 0.08, 1.0],
    ],
}


# ---------------------------------------------------------------------------
# Named look presets
# ---------------------------------------------------------------------------

STYLE_PRESETS: Dict[str, Dict[str, Any]] = {
    # Canonical uDALES photoreal house look: golden-hour Nishita sky, warm
    # poured concrete, thin sunlit pure-white smoke (density_gamma=1.0),
    # unified coral/blue Cp with unlit ground overlay, and monochrome-white
    # speed-encoded flat twisting wind ribbons & comet-tail particles.
    "udales-photoreal": {
        "render": {
            "samples": 96,
            "adaptive_sampling": True,
            "adaptive_threshold": 0.015,
            "denoising": True,
            "denoiser": "OPENIMAGEDENOISE",
            "persistent_data": True,
            "backend": "OPTIX",
            "fps": 24,
            "max_bounces": 8,
            "diffuse_bounces": 4,
            "glossy_bounces": 4,
            "transmission_bounces": 6,
            "volume_bounces": 4,
            "transparent_max_bounces": 12,
            "volume_step_rate": 0.5,
            "volume_max_steps": 256,
        },
        "color_management": {
            "view_transform": "AgX",
            "look": "AgX - Medium High Contrast",
            "exposure": 0.0,
            "gamma": 1.0,
        },
        "world": {
            "mode": "sky",
            "sun_disc": True,
            "sun_elevation_deg": 18.0,
            "sun_rotation_deg": 140.0,
            "sun_intensity": 1.0,
            "air_density": 1.2,
            "dust_density": 1.5,
            "ozone_density": 1.2,
            "strength": 1.0,
        },
        "buildings": {
            "base_color": [0.76, 0.72, 0.66, 1.0],
            "roughness": 0.72,
            "specular_ior_level": 0.35,
        },
        "smoke": {
            "color": [0.96, 0.985, 1.0, 1.0],
            "absorption_color": [0.98, 0.992, 1.0, 1.0],
            "density_floor": 0.015,
            "density_scale": 0.18,
            "density_gamma": 1.0,
            "density_max": 0.22,
            "anisotropy": 0.72,
            "emission_color": [0.95, 0.98, 1.0, 1.0],
            "emission_strength": 3.8,
            "emission_max": 0.56,
        },
        "pressure": {
            "smooth": True,
            "attribute": "pressure_norm_smooth",
            "mix": 0.0,
            "blend_type": "MIX",
            "ground_emission_strength": 4.2,
            "wall_emission_mix": 0.35,
            "wall_emission_strength": 4.2,
            "wall_specular_level": 0.12,
            "colormap": COLORMAPS["cp_coral_blue"],
            "ground_colormap": COLORMAPS["cp_coral_blue"],
        },
        "blowing_sand": {
            "half_width": 0.012,
            "alpha": 0.58,
            "color": [0.97, 0.88, 0.68, 1.0],
            "emission_color": [1.0, 0.91, 0.72, 1.0],
            "emission_strength": 1.6,
        },
        "flow_particles": {
            "head_width_min": 0.14,
            "head_width": 0.44,
            "tail_width": 0.03,
            "color": [0.98, 0.99, 1.0, 1.0],
            "emission_strength": 6.0,
            "speed_brightness_min": 0.45,
            "speed_brightness_max": 2.40,
            "max_alpha": 0.94,
            "opacity": 1.0,
        },
        "flow_ribbons": {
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
        },
    },
    # Clean matte architectural scale-model look for publication figures:
    # light neutral plaster buildings, soft high daylight, restrained smoke,
    # and the same CVD-safe coral/blue Cp ramp.
    "udales-architectural": {
        "render": {
            "samples": 64,
            "adaptive_sampling": True,
            "adaptive_threshold": 0.015,
            "denoising": True,
            "denoiser": "OPENIMAGEDENOISE",
            "persistent_data": True,
            "backend": "OPTIX",
            "fps": 24,
        },
        "color_management": {
            "view_transform": "AgX",
            "look": "AgX - Base Contrast",
            "exposure": 0.15,
            "gamma": 1.0,
        },
        "world": {
            "mode": "sky",
            "sun_disc": True,
            "sun_elevation_deg": 32.0,
            "sun_rotation_deg": 135.0,
            "sun_intensity": 0.75,
            "air_density": 1.0,
            "dust_density": 0.8,
            "ozone_density": 1.0,
            "strength": 0.9,
        },
        "buildings": {
            "base_color": [0.86, 0.85, 0.83, 1.0],
            "roughness": 0.85,
            "specular_ior_level": 0.20,
        },
        "smoke": {
            "color": [0.82, 0.84, 0.87, 1.0],
            "absorption_color": [0.85, 0.87, 0.90, 1.0],
            "density_floor": 0.015,
            "density_scale": 0.20,
            "density_gamma": 1.0,
            "density_max": 0.25,
            "anisotropy": 0.55,
            "emission_color": [0.90, 0.92, 0.95, 1.0],
            "emission_strength": 1.2,
            "emission_max": 0.30,
        },
        "pressure": {
            "smooth": True,
            "attribute": "pressure_norm_smooth",
            "mix": 0.0,
            "blend_type": "MIX",
            "ground_emission_strength": 3.5,
            "wall_emission_mix": 0.30,
            "wall_emission_strength": 3.5,
            "wall_specular_level": 0.10,
            "colormap": COLORMAPS["cp_coral_blue"],
            "ground_colormap": COLORMAPS["cp_coral_blue"],
        },
        "flow_particles": {
            "head_width_min": 0.12,
            "head_width": 0.38,
            "tail_width": 0.03,
            "color": [0.98, 0.99, 1.0, 1.0],
            "emission_strength": 4.0,
            "speed_brightness_min": 0.50,
            "speed_brightness_max": 2.00,
            "max_alpha": 0.90,
            "opacity": 1.0,
        },
        "flow_ribbons": {
            "width_min": 0.28,
            "width": 0.58,
            "tail_width": 0.04,
            "alpha": 0.70,
            "roughness": 0.35,
            "color": [0.96, 0.97, 0.99, 1.0],
            "back_color": [0.58, 0.62, 0.68, 1.0],
            "edge_color": [0.74, 0.76, 0.80, 1.0],
            "emission_strength": 2.6,
            "speed_brightness_min": 0.60,
            "speed_brightness_max": 2.00,
            "opacity": 1.0,
        },
    },
    # Dark studio / keynote look: dark graphite ground & sky, rim-lit
    # silhouettes, and luminous flow ribbons, smoke, and pressure overlays.
    "udales-dark": {
        "render": {
            "samples": 96,
            "adaptive_sampling": True,
            "adaptive_threshold": 0.015,
            "denoising": True,
            "denoiser": "OPENIMAGEDENOISE",
            "persistent_data": True,
            "backend": "OPTIX",
            "fps": 24,
        },
        "color_management": {
            "view_transform": "AgX",
            "look": "AgX - High Contrast",
            "exposure": 0.0,
            "gamma": 1.0,
        },
        "world": {
            "mode": "solid",
            "color": [0.015, 0.020, 0.032, 1.0],
            "strength": 0.6,
        },
        "buildings": {
            "base_color": [0.14, 0.16, 0.20, 1.0],
            "roughness": 0.55,
            "specular_ior_level": 0.45,
        },
        "smoke": {
            "color": [0.72, 0.86, 1.0, 1.0],
            "absorption_color": [0.78, 0.90, 1.0, 1.0],
            "density_floor": 0.015,
            "density_scale": 0.18,
            "density_gamma": 1.0,
            "density_max": 0.22,
            "anisotropy": 0.65,
            "emission_color": [0.58, 0.82, 1.0, 1.0],
            "emission_strength": 5.0,
            "emission_max": 0.75,
        },
        "pressure": {
            "smooth": True,
            "attribute": "pressure_norm_smooth",
            "mix": 0.0,
            "blend_type": "MIX",
            "ground_emission_strength": 5.0,
            "wall_emission_mix": 0.65,
            "wall_emission_strength": 5.0,
            "wall_specular_level": 0.18,
            "colormap": COLORMAPS["dark_glow_cp"],
            "ground_colormap": COLORMAPS["dark_glow_cp"],
        },
        "flow_particles": {
            "head_width_min": 0.14,
            "head_width": 0.42,
            "tail_width": 0.03,
            "color": [0.92, 0.97, 1.0, 1.0],
            "emission_strength": 8.0,
            "speed_brightness_min": 0.50,
            "speed_brightness_max": 2.60,
            "max_alpha": 0.95,
            "opacity": 1.0,
        },
        "flow_ribbons": {
            "width_min": 0.28,
            "width": 0.62,
            "tail_width": 0.04,
            "alpha": 0.78,
            "roughness": 0.22,
            "color": [0.92, 0.97, 1.0, 1.0],
            "back_color": [0.28, 0.44, 0.62, 1.0],
            "edge_color": [0.60, 0.78, 0.96, 1.0],
            "emission_strength": 5.5,
            "speed_brightness_min": 0.60,
            "speed_brightness_max": 2.40,
            "opacity": 1.0,
        },
    },
}


def list_styles() -> List[str]:
    """Return available named uDALES look presets."""
    return sorted(STYLE_PRESETS.keys())


def list_colormaps() -> List[str]:
    """Return available named CVD-safe colour ramps."""
    return sorted(COLORMAPS.keys())


def get_colormap(name: str) -> List[List[float]]:
    """Return a deep copy of a named colour ramp."""
    if name not in COLORMAPS:
        raise KeyError(f"Unknown udblend colormap {name!r}; available: {list_colormaps()}")
    return copy.deepcopy(COLORMAPS[name])


def get_style_preset(name: str, *, colormap: Optional[str] = None) -> Dict[str, Any]:
    """Return a fresh deep copy of a named look preset, optionally overriding its pressure ramp."""
    if name not in STYLE_PRESETS:
        raise KeyError(f"Unknown udblend style {name!r}; available: {list_styles()}")
    preset = copy.deepcopy(STYLE_PRESETS[name])
    if colormap is not None:
        stops = get_colormap(colormap)
        preset.setdefault("pressure", {})
        preset["pressure"]["colormap"] = stops
        preset["pressure"]["ground_colormap"] = copy.deepcopy(stops)
    return preset


def _deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    """Recursively merge `override` on top of `base` without mutating either input."""
    merged = copy.deepcopy(base)
    for key, val in override.items():
        if isinstance(val, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_merge(merged[key], val)
        else:
            merged[key] = copy.deepcopy(val)
    return merged


def apply_style_to_config(
    cfg: Dict[str, Any],
    style_name: str,
    *,
    colormap: Optional[str] = None,
) -> Dict[str, Any]:
    """Apply a named style preset as defaults underneath an explicit scene config.

    Explicit values present in `cfg` always take precedence over preset defaults.
    If `colormap` is provided explicitly (e.g. via CLI `--colormap`), it overrides
    both `pressure.colormap` and `pressure.ground_colormap` in the result.
    """
    preset = get_style_preset(style_name)
    merged = _deep_merge(preset, cfg)
    if colormap is not None:
        stops = get_colormap(colormap)
        merged.setdefault("pressure", {})
        merged["pressure"]["colormap"] = stops
        merged["pressure"]["ground_colormap"] = copy.deepcopy(stops)
    return merged
