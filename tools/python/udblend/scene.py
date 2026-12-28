#!/usr/bin/env python3
"""Generic headless Blender scene builder for exported uDALES simulations.

Run via Blender:
    blender -b -P tools/python/udblend/scene.py -- \\
        --manifest /path/to/export/manifest.json \\
        --config /path/to/look_config.json \\
        --out-blend /path/to/scene.blend \\
        [--render-still /path/to/still.png --camera oblique --frame 40] \\
        [--render-anim /path/to/frames/frame_ --frame-start 1 --frame-end 100]

This script knows nothing about any specific film: all look, lighting, material,
camera, and timeline settings come from `--config`.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np


def _parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    if argv is None:
        raw = sys.argv
        argv = raw[raw.index("--") + 1 :] if "--" in raw else []
    parser = argparse.ArgumentParser(description="Build and render a Blender scene from a uDALES export manifest.")
    parser.add_argument("--manifest", type=Path, required=True, help="Path to export manifest.json")
    parser.add_argument("--config", type=Path, required=True, help="Path to look/scene JSON configuration")
    parser.add_argument("--out-blend", type=Path, default=None, help="Output .blend path to save")
    parser.add_argument("--render-still", type=Path, default=None, help="Render a single still PNG to this path")
    parser.add_argument("--render-frames", type=str, default=None, help="Comma-separated frame list to render with --render-still prefix")
    parser.add_argument("--render-anim", type=Path, default=None, help="Render animation frames to this prefix")
    parser.add_argument("--camera", type=str, default=None, help="Named camera from config to activate")
    parser.add_argument("--frame", type=int, default=None, help="Frame number to render for --render-still")
    parser.add_argument("--frame-start", type=int, default=None, help="Override animation start frame")
    parser.add_argument("--frame-end", type=int, default=None, help="Override animation end frame")
    parser.add_argument("--samples", type=int, default=None, help="Override Cycles samples")
    parser.add_argument("--res", type=str, default=None, help="Override resolution as WxH (e.g. 1920x1080)")
    parser.add_argument("--backend", type=str, default=None, help="Cycles GPU backend: OPTIX, CUDA, or CPU")
    parser.add_argument("--style", type=str, default=None, help="Named uDALES style preset (e.g. udales-photoreal, udales-architectural, udales-dark)")
    parser.add_argument("--colormap", type=str, default=None, help="Named CVD-safe colour ramp override (e.g. cp_coral_blue, temp_thermal, dark_glow_cp)")
    parser.add_argument("--asset-dir", type=Path, default=None, help="Root directory for optional external assets (or set UDBLEND_ASSET_DIR)")
    parser.add_argument("--smoke-density", type=float, default=None, help="Override smoke density multiplier")
    parser.add_argument("--pressure-mix", type=float, default=None, help="Override building pressure mix [0..1]")
    parser.add_argument("--pack-resources", action="store_true", help="Pack external textures into saved .blend")
    return parser.parse_args(argv)


def _configure_cycles(scene: Any, cfg: Dict[str, Any], backend_override: Optional[str]) -> str:
    import bpy

    rcfg = cfg.get("render", {})
    scene.render.engine = "CYCLES"
    scene.cycles.samples = int(rcfg.get("samples", 128))
    scene.cycles.use_adaptive_sampling = bool(rcfg.get("adaptive_sampling", True))
    scene.cycles.adaptive_threshold = float(rcfg.get("adaptive_threshold", 0.015))
    scene.cycles.use_denoising = bool(rcfg.get("denoising", True))
    scene.cycles.denoiser = rcfg.get("denoiser", "OPENIMAGEDENOISE")
    if hasattr(scene.cycles, "denoising_use_gpu"):
        scene.cycles.denoising_use_gpu = True
    scene.render.use_persistent_data = bool(rcfg.get("persistent_data", True))
    scene.cycles.max_bounces = int(rcfg.get("max_bounces", 8))
    scene.cycles.diffuse_bounces = int(rcfg.get("diffuse_bounces", 4))
    scene.cycles.glossy_bounces = int(rcfg.get("glossy_bounces", 4))
    scene.cycles.transmission_bounces = int(rcfg.get("transmission_bounces", 6))
    scene.cycles.volume_bounces = int(rcfg.get("volume_bounces", 4))
    scene.cycles.transparent_max_bounces = int(rcfg.get("transparent_max_bounces", 12))
    scene.cycles.volume_step_rate = float(rcfg.get("volume_step_rate", 0.5))
    scene.cycles.volume_preview_step_rate = float(rcfg.get("volume_step_rate", 0.5))
    scene.cycles.volume_max_steps = int(rcfg.get("volume_max_steps", 256))

    res = rcfg.get("resolution", [1920, 1080])
    scene.render.resolution_x = int(res[0])
    scene.render.resolution_y = int(res[1])
    scene.render.resolution_percentage = 100
    scene.render.fps = int(rcfg.get("fps", 24))
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_mode = "RGBA"

    # Color management (AgX)
    cm = cfg.get("color_management", {})
    scene.view_settings.view_transform = cm.get("view_transform", "AgX")
    try:
        scene.view_settings.look = cm.get("look", "AgX - Medium High Contrast")
    except TypeError:
        scene.view_settings.look = "None"
    scene.view_settings.exposure = float(cm.get("exposure", 0.0))
    scene.view_settings.gamma = float(cm.get("gamma", 1.0))

    preferred = (backend_override or rcfg.get("backend", "OPTIX")).upper()
    prefs = bpy.context.preferences.addons["cycles"].preferences
    order = [preferred] + [b for b in ("OPTIX", "CUDA") if b != preferred]
    if preferred != "CPU":
        for backend in order:
            try:
                prefs.compute_device_type = backend
                prefs.get_devices()
                gpu_devs = [d for d in prefs.devices if d.type == backend]
                if gpu_devs:
                    for d in prefs.devices:
                        d.use = (d.type == backend)
                    scene.cycles.device = "GPU"
                    print(f"[udblend] Cycles GPU backend: {backend} ({[d.name for d in gpu_devs]})", flush=True)
                    return backend
            except Exception as exc:
                print(f"[udblend] Backend {backend} unavailable: {exc}", flush=True)

    scene.cycles.device = "CPU"
    print("[udblend] Cycles falling back to CPU", flush=True)
    return "CPU"


def _set_color_ramp(ramp_node: Any, stops: Sequence[Sequence[float]]) -> None:
    cr = ramp_node.color_ramp
    cr.interpolation = "LINEAR"
    while len(cr.elements) > 2:
        cr.elements.remove(cr.elements[-1])
    cr.elements[0].position = float(stops[0][0])
    cr.elements[0].color = tuple(float(c) for c in stops[0][1:])
    cr.elements[1].position = float(stops[-1][0])
    cr.elements[1].color = tuple(float(c) for c in stops[-1][1:])
    for stop in stops[1:-1]:
        el = cr.elements.new(float(stop[0]))
        el.color = tuple(float(c) for c in stop[1:])


def _build_world(scene: Any, cfg: Dict[str, Any]) -> None:
    import bpy

    wcfg = cfg.get("world", {})
    world = bpy.data.worlds.new("uDALES_World")
    scene.world = world
    world.use_nodes = True
    nt = world.node_tree
    nt.nodes.clear()

    out = nt.nodes.new("ShaderNodeOutputWorld")
    bg = nt.nodes.new("ShaderNodeBackground")
    bg.inputs["Strength"].default_value = float(wcfg.get("strength", 1.0))
    nt.links.new(bg.outputs["Background"], out.inputs["Surface"])

    mode = wcfg.get("mode", "sky")
    if mode == "hdri" and wcfg.get("hdri_path"):
        tex_coord = nt.nodes.new("ShaderNodeTexCoord")
        mapping = nt.nodes.new("ShaderNodeMapping")
        mapping.inputs["Rotation"].default_value = (
            0.0,
            0.0,
            math.radians(float(wcfg.get("hdri_rotation_deg", 0.0))),
        )
        env = nt.nodes.new("ShaderNodeTexEnvironment")
        env.image = bpy.data.images.load(str(wcfg["hdri_path"]), check_existing=True)
        nt.links.new(tex_coord.outputs["Generated"], mapping.inputs["Vector"])
        nt.links.new(mapping.outputs["Vector"], env.inputs["Vector"])
        if "saturation" in wcfg or "value" in wcfg:
            hsv = nt.nodes.new("ShaderNodeHueSaturation")
            hsv.inputs["Saturation"].default_value = float(wcfg.get("saturation", 1.0))
            hsv.inputs["Value"].default_value = float(wcfg.get("value", 1.0))
            nt.links.new(env.outputs["Color"], hsv.inputs["Color"])
            nt.links.new(hsv.outputs["Color"], bg.inputs["Color"])
        else:
            nt.links.new(env.outputs["Color"], bg.inputs["Color"])
    elif mode == "sky":
        sky = nt.nodes.new("ShaderNodeTexSky")
        sky.sky_type = "NISHITA"
        sky.sun_disc = bool(wcfg.get("sun_disc", True))
        sky.sun_elevation = math.radians(float(wcfg.get("sun_elevation_deg", 16.0)))
        sky.sun_rotation = math.radians(float(wcfg.get("sun_rotation_deg", 135.0)))
        sky.sun_intensity = float(wcfg.get("sun_intensity", 1.0))
        sky.air_density = float(wcfg.get("air_density", 1.2))
        sky.dust_density = float(wcfg.get("dust_density", 1.5))
        sky.ozone_density = float(wcfg.get("ozone_density", 1.2))
        nt.links.new(sky.outputs["Color"], bg.inputs["Color"])
    else:
        col = wcfg.get("color", [0.02, 0.025, 0.04, 1.0])
        bg.inputs["Color"].default_value = tuple(float(c) for c in col)

    # Optional directional sun lamp (useful on top of overcast HDRI or dark looks)
    sun_cfg = wcfg.get("sun_lamp")
    if sun_cfg:
        ldata = bpy.data.lights.new("uDALES_Sun", type="SUN")
        ldata.energy = float(sun_cfg.get("energy", 3.0))
        ldata.angle = math.radians(float(sun_cfg.get("angle_deg", 1.5)))
        ldata.color = tuple(float(c) for c in sun_cfg.get("color", [1.0, 0.96, 0.90]))
        lobj = bpy.data.objects.new("uDALES_Sun", ldata)
        scene.collection.objects.link(lobj)
        elev = math.radians(float(sun_cfg.get("elevation_deg", 18.0)))
        azim = math.radians(float(sun_cfg.get("azimuth_deg", 135.0)))
        # Sun shines along -Z of its local transform; rotate from zenith (0,0,1)
        lobj.rotation_euler = (math.pi / 2.0 - elev, 0.0, azim)

    # Optional subtle rim/fill area light (great for dark & glowing or architectural looks)
    for idx, light_cfg in enumerate(wcfg.get("extra_lights", [])):
        ltype = light_cfg.get("type", "AREA")
        ldata = bpy.data.lights.new(f"uDALES_Light_{idx}", type=ltype)
        ldata.energy = float(light_cfg.get("energy", 5000.0))
        ldata.color = tuple(float(c) for c in light_cfg.get("color", [0.7, 0.85, 1.0]))
        if ltype == "AREA":
            ldata.size = float(light_cfg.get("size", 80.0))
        lobj = bpy.data.objects.new(f"uDALES_Light_{idx}", ldata)
        scene.collection.objects.link(lobj)
        lobj.location = tuple(float(v) for v in light_cfg.get("location", [128.0, 64.0, 80.0]))
        if "target" in light_cfg:
            from mathutils import Vector
            direction = Vector(light_cfg["target"]) - Vector(lobj.location)
            lobj.rotation_euler = direction.to_track_quat("-Z", "Y").to_euler()


    # Optional atmospheric horizon haze via Mist Pass compositing (eliminates hard horizon edges
    # without darkening or tinting the sky itself).
    haze = wcfg.get("mist_haze")
    if haze:
        vl = scene.view_layers[0]
        vl.use_pass_mist = True
        vl.use_pass_z = True
        world.mist_settings.start = float(haze.get("start", 260.0))
        world.mist_settings.depth = float(haze.get("depth", 1600.0))
        world.mist_settings.falloff = haze.get("falloff", "QUADRATIC")
        scene.use_nodes = True
        cnt = scene.node_tree
        cnt.nodes.clear()
        rl = cnt.nodes.new("CompositorNodeRLayers")
        comp = cnt.nodes.new("CompositorNodeComposite")

        # Mask Mist strictly to scene geometry (Depth < 9000) so the background sky stays untouched
        geom_mask = cnt.nodes.new("CompositorNodeMath")
        geom_mask.operation = "LESS_THAN"
        geom_mask.inputs[1].default_value = float(haze.get("max_geom_depth", 9000.0))
        cnt.links.new(rl.outputs["Depth"], geom_mask.inputs[0])

        masked_mist = cnt.nodes.new("CompositorNodeMath")
        masked_mist.operation = "MULTIPLY"
        cnt.links.new(rl.outputs["Mist"], masked_mist.inputs[0])
        cnt.links.new(geom_mask.outputs["Value"], masked_mist.inputs[1])

        mul = cnt.nodes.new("CompositorNodeMath")
        mul.operation = "MULTIPLY"
        mul.inputs[1].default_value = float(haze.get("strength", 0.90))
        cnt.links.new(masked_mist.outputs["Value"], mul.inputs[0])

        mix = cnt.nodes.new("CompositorNodeMixRGB")
        mix.blend_type = "MIX"
        mix.inputs[2].default_value = tuple(float(c) for c in haze.get("color", [0.80, 0.83, 0.87, 1.0]))
        cnt.links.new(mul.outputs["Value"], mix.inputs["Fac"])
        cnt.links.new(rl.outputs["Image"], mix.inputs[1])
        cnt.links.new(mix.outputs["Image"], comp.inputs["Image"])


def _load_pbr_tex(nt: Any, img_path: str, colorspace: str, mapping_out: Any) -> Any:
    import bpy

    tex = nt.nodes.new("ShaderNodeTexImage")
    img = bpy.data.images.load(img_path, check_existing=True)
    img.colorspace_settings.name = colorspace
    tex.image = img
    tex.projection = "BOX"
    tex.projection_blend = 0.2
    nt.links.new(mapping_out, tex.inputs["Vector"])
    return tex


def _build_building_material(
    cfg: Dict[str, Any],
    cp_atlas_info: Optional[Dict[str, Any]] = None,
) -> Tuple[Any, Any]:
    """Create the building material with base look + facet-pressure color overlay.

    When `cp_atlas_info` provides a UV-mapped grayscale PNG atlas sequence
    (`building_cp_atlas_first`), building Cp evolves natively via GPU image
    sampling (`UVMap_Cp`, `Closest` interpolation), avoiding per-frame mesh/BVH
    rebuild. Otherwise falls back to the static mesh attribute.

    Returns (material, pressure_mix_value_node).
    """
    import bpy

    bcfg = cfg.get("buildings", {})
    pcfg = cfg.get("pressure", {})

    mat = bpy.data.materials.new("uDALES_Buildings")
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()

    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])

    # Base color & roughness (either PBR textures or clean architectural color)
    tex_coord = nt.nodes.new("ShaderNodeTexCoord")
    mapping = nt.nodes.new("ShaderNodeMapping")
    tile_scale = float(bcfg.get("texture_scale", 0.08))
    mapping.inputs["Scale"].default_value = (tile_scale, tile_scale, tile_scale)
    nt.links.new(tex_coord.outputs["Object"], mapping.inputs["Vector"])

    if bcfg.get("diffuse_tex"):
        diff_tex = _load_pbr_tex(nt, str(bcfg["diffuse_tex"]), "sRGB", mapping.outputs["Vector"])
        if "tint" in bcfg:
            tint_mix = nt.nodes.new("ShaderNodeMix")
            tint_mix.data_type = "RGBA"
            tint_mix.blend_type = "MULTIPLY"
            tint_mix.inputs["Factor"].default_value = float(bcfg.get("tint_factor", 0.5))
            tint_mix.inputs["B"].default_value = tuple(float(c) for c in bcfg["tint"])
            nt.links.new(diff_tex.outputs["Color"], tint_mix.inputs["A"])
            base_color_socket = tint_mix.outputs["Result"]
        else:
            base_color_socket = diff_tex.outputs["Color"]
    else:
        col_node = nt.nodes.new("ShaderNodeRGB")
        col_node.outputs["Color"].default_value = tuple(
            float(c) for c in bcfg.get("base_color", [0.86, 0.85, 0.82, 1.0])
        )
        base_color_socket = col_node.outputs["Color"]

    if bcfg.get("roughness_tex"):
        r_tex = _load_pbr_tex(nt, str(bcfg["roughness_tex"]), "Non-Color", mapping.outputs["Vector"])
        r_map = nt.nodes.new("ShaderNodeMapRange")
        r_map.inputs["To Min"].default_value = float(bcfg.get("roughness_min", 0.45))
        r_map.inputs["To Max"].default_value = float(bcfg.get("roughness_max", 0.90))
        nt.links.new(r_tex.outputs["Color"], r_map.inputs["Value"])
        nt.links.new(r_map.outputs["Result"], bsdf.inputs["Roughness"])
    else:
        bsdf.inputs["Roughness"].default_value = float(bcfg.get("roughness", 0.65))

    if bcfg.get("normal_tex"):
        n_tex = _load_pbr_tex(nt, str(bcfg["normal_tex"]), "Non-Color", mapping.outputs["Vector"])
        nmap = nt.nodes.new("ShaderNodeNormalMap")
        nmap.inputs["Strength"].default_value = float(bcfg.get("normal_strength", 0.35))
        nt.links.new(n_tex.outputs["Color"], nmap.inputs["Color"])
        nt.links.new(nmap.outputs["Normal"], bsdf.inputs["Normal"])

    # Subtle ambient occlusion multiplied into base color for architectural depth
    ao_strength = float(bcfg.get("ao_strength", 0.35))
    if ao_strength > 0.0:
        ao = nt.nodes.new("ShaderNodeAmbientOcclusion")
        ao.samples = 8
        ao.inputs["Distance"].default_value = float(bcfg.get("ao_distance", 6.0))
        ao_mix = nt.nodes.new("ShaderNodeMix")
        ao_mix.data_type = "RGBA"
        ao_mix.blend_type = "MULTIPLY"
        ao_mix.inputs["Factor"].default_value = ao_strength
        nt.links.new(base_color_socket, ao_mix.inputs["A"])
        nt.links.new(ao.outputs["Color"], ao_mix.inputs["B"])
        base_color_socket = ao_mix.outputs["Result"]

    # Pressure ColorRamp (CVD-safe diverging warm-to-cool palette)
    # Prefer zero-BVH-rebuild UV-mapped PNG atlas sequence when available!
    atlas_first = (cp_atlas_info or {}).get("building_cp_atlas_first")
    if atlas_first and Path(atlas_first).is_file():
        uv_cp = nt.nodes.new("ShaderNodeUVMap")
        uv_cp.uv_map = "UVMap_Cp"
        cp_img = bpy.data.images.load(str(atlas_first), check_existing=True)
        cp_img.source = "SEQUENCE"
        cp_img.colorspace_settings.name = "Non-Color"
        cp_tex = nt.nodes.new("ShaderNodeTexImage")
        cp_tex.image = cp_img
        cp_tex.interpolation = "Closest"
        cp_tex.extension = "EXTEND"
        cp_tex.image_user.frame_duration = max(
            1,
            int(cp_atlas_info.get("building_cp_n_frames", cp_atlas_info.get("n_frames", 1))),
        )
        cp_tex.image_user.frame_start = 1
        cp_tex.image_user.frame_offset = 0
        cp_tex.image_user.use_auto_refresh = True
        cp_tex.image_user.use_cyclic = False
        nt.links.new(uv_cp.outputs["UV"], cp_tex.inputs["Vector"])
        p_fac_socket = cp_tex.outputs["Color"]
    else:
        attr = nt.nodes.new("ShaderNodeAttribute")
        attr.attribute_name = str(
            pcfg.get("attribute", "pressure_norm_smooth" if pcfg.get("smooth", True) else "pressure_norm")
        )
        p_fac_socket = attr.outputs["Fac"]

    ramp = nt.nodes.new("ShaderNodeValToRGB")
    default_stops = [
        [0.00, 0.05, 0.22, 0.62, 1.0],  # strong leeward/roof suction (rich deep coastal blue)
        [0.25, 0.24, 0.52, 0.84, 1.0],  # mild suction (clear sky-suction blue)
        [0.50, 0.82, 0.79, 0.74, 1.0],  # neutral (concrete off-white)
        [0.75, 0.92, 0.36, 0.20, 1.0],  # mild windward (rich warm coral)
        [1.00, 0.74, 0.10, 0.05, 1.0],  # strong windward stagnation (deep terracotta coral)
    ]
    _set_color_ramp(ramp, pcfg.get("colormap", default_stops))
    nt.links.new(p_fac_socket, ramp.inputs["Fac"])

    pmix_val = nt.nodes.new("ShaderNodeValue")
    pmix_val.name = "udblend_pressure_mix"
    pmix_val.outputs[0].default_value = float(pcfg.get("mix", 0.0))

    # Mix base material color with pressure color
    p_mix = nt.nodes.new("ShaderNodeMix")
    p_mix.data_type = "RGBA"
    p_mix.blend_type = pcfg.get("blend_type", "MIX")
    nt.links.new(pmix_val.outputs[0], p_mix.inputs["Factor"])
    nt.links.new(base_color_socket, p_mix.inputs["A"])
    nt.links.new(ramp.outputs["Color"], p_mix.inputs["B"])
    nt.links.new(p_mix.outputs["Result"], bsdf.inputs["Base Color"])

    # Lower wall specular reflection slightly during Cp so grazing sunlight never washes out coral/blue
    if "Specular IOR Level" in bsdf.inputs:
        spec_mix = nt.nodes.new("ShaderNodeMix")
        spec_mix.data_type = "FLOAT"
        spec_mix.inputs["A"].default_value = float(bcfg.get("specular_level", 0.45))
        spec_mix.inputs["B"].default_value = float(pcfg.get("wall_specular_level", 0.12))
        nt.links.new(pmix_val.outputs[0], spec_mix.inputs["Factor"])
        nt.links.new(spec_mix.outputs["Result"], bsdf.inputs["Specular IOR Level"])

    # Balanced self-lit Cp emission mix (65% physical 3D diffuse BSDF + 35% pure unlit Cp emission)
    # so 3D building form reads crisply while matching the unlit ground Cp color saturation!
    wall_em_mix = float(pcfg.get("wall_emission_mix", 0.0))
    wall_em_str = float(pcfg.get("wall_emission_strength", 1.0))
    self_emit = float(pcfg.get("self_emission", 0.0))
    em_strength = float(pcfg.get("emission_strength", 0.0))
    edge_glow = float(bcfg.get("edge_glow_strength", 0.0))
    if wall_em_mix > 0.0 and em_strength <= 0.0 and edge_glow <= 0.0:
        w_emit = nt.nodes.new("ShaderNodeEmission")
        w_emit.inputs["Strength"].default_value = wall_em_str
        nt.links.new(ramp.outputs["Color"], w_emit.inputs["Color"])
        w_fac = nt.nodes.new("ShaderNodeMath")
        w_fac.operation = "MULTIPLY"
        w_fac.use_clamp = True
        w_fac.inputs[1].default_value = wall_em_mix
        nt.links.new(pmix_val.outputs[0], w_fac.inputs[0])
        w_mix_sh = nt.nodes.new("ShaderNodeMixShader")
        nt.links.new(w_fac.outputs["Value"], w_mix_sh.inputs["Fac"])
        nt.links.new(bsdf.outputs["BSDF"], w_mix_sh.inputs[1])
        nt.links.new(w_emit.outputs["Emission"], w_mix_sh.inputs[2])
        nt.links.new(w_mix_sh.outputs["Shader"], out.inputs["Surface"])
    elif self_emit > 0.0 and em_strength <= 0.0 and edge_glow <= 0.0:
        se_mul = nt.nodes.new("ShaderNodeMath")
        se_mul.operation = "MULTIPLY"
        se_mul.inputs[1].default_value = self_emit
        nt.links.new(pmix_val.outputs[0], se_mul.inputs[0])
        nt.links.new(ramp.outputs["Color"], bsdf.inputs["Emission Color"])
        nt.links.new(se_mul.outputs["Value"], bsdf.inputs["Emission Strength"])
    elif em_strength > 0.0 or edge_glow > 0.0:
        # Pressure emission magnitude scales with |pressure_norm - 0.5| * 2 * pressure_mix
        p_emit_col = ramp.outputs["Color"]
        sub = nt.nodes.new("ShaderNodeMath")
        sub.operation = "SUBTRACT"
        sub.inputs[1].default_value = 0.5
        nt.links.new(p_fac_socket, sub.inputs[0])
        ab = nt.nodes.new("ShaderNodeMath")
        ab.operation = "ABSOLUTE"
        nt.links.new(sub.outputs["Value"], ab.inputs[0])
        pow_n = nt.nodes.new("ShaderNodeMath")
        pow_n.operation = "POWER"
        pow_n.inputs[1].default_value = float(pcfg.get("emission_gamma", 1.1))
        nt.links.new(ab.outputs["Value"], pow_n.inputs[0])
        mul_mix = nt.nodes.new("ShaderNodeMath")
        mul_mix.operation = "MULTIPLY"
        nt.links.new(pow_n.outputs["Value"], mul_mix.inputs[0])
        nt.links.new(pmix_val.outputs[0], mul_mix.inputs[1])
        mul_s = nt.nodes.new("ShaderNodeMath")
        mul_s.operation = "MULTIPLY"
        mul_s.inputs[1].default_value = em_strength * 2.0
        nt.links.new(mul_mix.outputs["Value"], mul_s.inputs[0])

        if edge_glow > 0.0:
            lw = nt.nodes.new("ShaderNodeLayerWeight")
            lw.inputs["Blend"].default_value = float(bcfg.get("edge_glow_blend", 0.25))
            eg_col = nt.nodes.new("ShaderNodeRGB")
            eg_col.outputs["Color"].default_value = tuple(
                float(c) for c in bcfg.get("edge_glow_color", [0.18, 0.42, 0.72, 1.0])
            )
            # Combine edge rim + pressure emission
            em_mix = nt.nodes.new("ShaderNodeMix")
            em_mix.data_type = "RGBA"
            nt.links.new(pmix_val.outputs[0], em_mix.inputs["Factor"])
            nt.links.new(eg_col.outputs["Color"], em_mix.inputs["A"])
            nt.links.new(p_emit_col, em_mix.inputs["B"])
            nt.links.new(em_mix.outputs["Result"], bsdf.inputs["Emission Color"])

            eg_mul = nt.nodes.new("ShaderNodeMath")
            eg_mul.operation = "MULTIPLY"
            eg_mul.inputs[1].default_value = edge_glow
            nt.links.new(lw.outputs["Facing"], eg_mul.inputs[0])
            em_add = nt.nodes.new("ShaderNodeMath")
            em_add.operation = "ADD"
            nt.links.new(eg_mul.outputs["Value"], em_add.inputs[0])
            nt.links.new(mul_s.outputs["Value"], em_add.inputs[1])
            nt.links.new(em_add.outputs["Value"], bsdf.inputs["Emission Strength"])
        else:
            nt.links.new(p_emit_col, bsdf.inputs["Emission Color"])
            nt.links.new(mul_s.outputs["Value"], bsdf.inputs["Emission Strength"])

    return mat, pmix_val


def _build_ground_material(cfg: Dict[str, Any]) -> Any:
    import bpy

    gcfg = cfg.get("ground", {})
    mat = bpy.data.materials.new("uDALES_Ground")
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()

    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])

    tex_coord = nt.nodes.new("ShaderNodeTexCoord")
    mapping = nt.nodes.new("ShaderNodeMapping")
    tile_scale = float(gcfg.get("texture_scale", 0.04))
    mapping.inputs["Scale"].default_value = (tile_scale, tile_scale, tile_scale)
    nt.links.new(tex_coord.outputs["Object"], mapping.inputs["Vector"])

    # Anti-tiling procedural coordinate breakup on large open ground surfaces
    if gcfg.get("diffuse_tex") and float(gcfg.get("noise_breakup", 0.35)) > 0.0:
        noise = nt.nodes.new("ShaderNodeTexNoise")
        noise.inputs["Scale"].default_value = float(gcfg.get("noise_scale", 0.015))
        noise.inputs["Detail"].default_value = 3.0
        v_mix = nt.nodes.new("ShaderNodeMix")
        v_mix.data_type = "VECTOR"
        v_mix.inputs["Factor"].default_value = float(gcfg.get("noise_breakup", 0.35))
        nt.links.new(mapping.outputs["Vector"], v_mix.inputs["A"])
        nt.links.new(noise.outputs["Color"], v_mix.inputs["B"])
        tex_vec_out = v_mix.outputs["Result"]
    else:
        tex_vec_out = mapping.outputs["Vector"]

    if gcfg.get("diffuse_tex"):
        diff_tex = _load_pbr_tex(nt, str(gcfg["diffuse_tex"]), "sRGB", tex_vec_out)
        if "tint" in gcfg:
            mix = nt.nodes.new("ShaderNodeMix")
            mix.data_type = "RGBA"
            mix.blend_type = "MIX"
            mix.inputs["Factor"].default_value = float(gcfg.get("tint_factor", 0.35))
            mix.inputs["B"].default_value = tuple(float(c) for c in gcfg["tint"])
            nt.links.new(diff_tex.outputs["Color"], mix.inputs["A"])
            col_socket = mix.outputs["Result"]
        else:
            col_socket = diff_tex.outputs["Color"]
    else:
        col_node = nt.nodes.new("ShaderNodeRGB")
        col_node.outputs["Color"].default_value = tuple(
            float(c) for c in gcfg.get("base_color", [0.76, 0.75, 0.72, 1.0])
        )
        col_socket = col_node.outputs["Color"]

    # Subtle radial fade into horizon haze color far from the city center
    if gcfg.get("horizon_fade_color"):
        center = gcfg.get("center", [128.0, 64.0, 0.0])
        sub = nt.nodes.new("ShaderNodeVectorMath")
        sub.operation = "DISTANCE"
        sub.inputs[1].default_value = tuple(float(v) for v in center)
        nt.links.new(tex_coord.outputs["Object"], sub.inputs[0])
        mr = nt.nodes.new("ShaderNodeMapRange")
        mr.clamp = True
        mr.inputs["From Min"].default_value = float(gcfg.get("fade_start", 140.0))
        mr.inputs["From Max"].default_value = float(gcfg.get("fade_end", 480.0))
        nt.links.new(sub.outputs["Value"], mr.inputs["Value"])
        fmix = nt.nodes.new("ShaderNodeMix")
        fmix.data_type = "RGBA"
        fmix.inputs["B"].default_value = tuple(float(c) for c in gcfg["horizon_fade_color"])
        nt.links.new(mr.outputs["Result"], fmix.inputs["Factor"])
        nt.links.new(col_socket, fmix.inputs["A"])
        col_socket = fmix.outputs["Result"]

    nt.links.new(col_socket, bsdf.inputs["Base Color"])

    if gcfg.get("roughness_tex"):
        r_tex = _load_pbr_tex(nt, str(gcfg["roughness_tex"]), "Non-Color", tex_vec_out)
        r_map = nt.nodes.new("ShaderNodeMapRange")
        r_map.inputs["To Min"].default_value = float(gcfg.get("roughness_min", 0.55))
        r_map.inputs["To Max"].default_value = float(gcfg.get("roughness_max", 0.92))
        nt.links.new(r_tex.outputs["Color"], r_map.inputs["Value"])
        nt.links.new(r_map.outputs["Result"], bsdf.inputs["Roughness"])
    else:
        bsdf.inputs["Roughness"].default_value = float(gcfg.get("roughness", 0.85))

    if gcfg.get("normal_tex"):
        n_tex = _load_pbr_tex(nt, str(gcfg["normal_tex"]), "Non-Color", tex_vec_out)
        nmap = nt.nodes.new("ShaderNodeNormalMap")
        nmap.inputs["Strength"].default_value = float(gcfg.get("normal_strength", 0.25))
        nt.links.new(n_tex.outputs["Color"], nmap.inputs["Color"])
        nt.links.new(nmap.outputs["Normal"], bsdf.inputs["Normal"])

    return mat


def _build_smoke_material(cfg: Dict[str, Any], grid_name: str) -> Tuple[Any, Any]:
    """Create volumetric smoke material driven by OpenVDB `grid_name`."""
    import bpy

    scfg = cfg.get("smoke", {})
    mat = bpy.data.materials.new("uDALES_Smoke")
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()

    out = nt.nodes.new("ShaderNodeOutputMaterial")
    pv = nt.nodes.new("ShaderNodeVolumePrincipled")
    nt.links.new(pv.outputs["Volume"], out.inputs["Volume"])

    attr = nt.nodes.new("ShaderNodeAttribute")
    attr.attribute_name = grid_name

    # Optional density floor subtraction (strictly <= d, preserves OpenVDB Woodcock majorant bound!)
    dens_floor = float(scfg.get("density_floor", 0.0))
    if dens_floor > 0.0:
        sub_f = nt.nodes.new("ShaderNodeMath")
        sub_f.operation = "SUBTRACT"
        sub_f.use_clamp = True
        sub_f.inputs[1].default_value = dens_floor
        nt.links.new(attr.outputs["Fac"], sub_f.inputs[0])
        raw_dens_out = sub_f.outputs["Value"]
    else:
        raw_dens_out = attr.outputs["Fac"]

    # Keep volume density strictly <= linear multiple of the VDB grid by default (gamma=1.0)
    # so Cycles' OpenVDB unbiased Woodcock majorant bound is never violated (zero speckles).
    gamma_exp = float(scfg.get("density_gamma", 1.0))
    if abs(gamma_exp - 1.0) > 1e-4:
        gamma = nt.nodes.new("ShaderNodeMath")
        gamma.operation = "POWER"
        gamma.use_clamp = False
        gamma.inputs[1].default_value = gamma_exp
        nt.links.new(raw_dens_out, gamma.inputs[0])
        base_dens_out = gamma.outputs["Value"]
    else:
        base_dens_out = raw_dens_out

    dens_val = nt.nodes.new("ShaderNodeValue")
    dens_val.name = "udblend_smoke_density"
    dens_val.outputs[0].default_value = float(scfg.get("density_scale", 1.0))

    mul = nt.nodes.new("ShaderNodeMath")
    mul.operation = "MULTIPLY"
    nt.links.new(base_dens_out, mul.inputs[0])
    nt.links.new(dens_val.outputs[0], mul.inputs[1])
    final_dens_out = mul.outputs["Value"]

    if "density_max" in scfg:
        clamp_max = nt.nodes.new("ShaderNodeMath")
        clamp_max.operation = "MINIMUM"
        clamp_max.inputs[1].default_value = float(scfg["density_max"])
        nt.links.new(final_dens_out, clamp_max.inputs[0])
        final_dens_out = clamp_max.outputs["Value"]

    nt.links.new(final_dens_out, pv.inputs["Density"])

    pv.inputs["Color"].default_value = tuple(float(c) for c in scfg.get("color", [0.88, 0.89, 0.91, 1.0]))
    if "absorption_color" in scfg and "Absorption Color" in pv.inputs:
        pv.inputs["Absorption Color"].default_value = tuple(float(c) for c in scfg["absorption_color"])
    pv.inputs["Anisotropy"].default_value = float(scfg.get("anisotropy", 0.35))

    # Optional emission (delicate sunlit cool-white scatter lift OR Dark & Glowing look)
    em_strength = float(scfg.get("emission_strength", 0.0))
    if em_strength > 0.0:
        em_mul = nt.nodes.new("ShaderNodeMath")
        em_mul.operation = "MULTIPLY"
        em_mul.inputs[1].default_value = em_strength
        nt.links.new(final_dens_out, em_mul.inputs[0])
        em_out = em_mul.outputs["Value"]
        if "emission_max" in scfg:
            em_clamp = nt.nodes.new("ShaderNodeMath")
            em_clamp.operation = "MINIMUM"
            em_clamp.inputs[1].default_value = float(scfg["emission_max"])
            nt.links.new(em_out, em_clamp.inputs[0])
            em_out = em_clamp.outputs["Value"]
        nt.links.new(em_out, pv.inputs["Emission Strength"])

        if "emission_colormap" in scfg:
            eramp = nt.nodes.new("ShaderNodeValToRGB")
            _set_color_ramp(eramp, scfg["emission_colormap"])
            nt.links.new(final_dens_out, eramp.inputs["Fac"])
            nt.links.new(eramp.outputs["Color"], pv.inputs["Emission Color"])
        else:
            pv.inputs["Emission Color"].default_value = tuple(
                float(c) for c in scfg.get("emission_color", [0.92, 0.95, 1.0, 1.0])
            )

    return mat, dens_val


def _import_buildings_and_ground(
    scene: Any,
    export_dir: Path,
    manifest: Dict[str, Any],
    cfg: Dict[str, Any],
) -> Tuple[Any, Any, List[Any]]:
    import bpy

    geom = manifest["geometry"]
    bld_ply = export_dir / geom["buildings_ply"]
    attrs_npz = export_dir / geom["buildings_attrs_npz"]

    bpy.ops.wm.ply_import(filepath=str(bld_ply))
    bld_obj = bpy.context.active_object
    bld_obj.name = "uDALES_Buildings"
    mesh = bld_obj.data

    # Attach exact per-face pressure attributes from buildings_attrs.npz
    attrs = np.load(attrs_npz)
    n_polys = len(mesh.polygons)
    for key in ("pressure", "pressure_norm", "pressure_flc"):
        if key in attrs and len(attrs[key]) == n_polys:
            att = mesh.attributes.new(name=key, type="FLOAT", domain="FACE")
            att.data.foreach_set("value", np.asarray(attrs[key], dtype=np.float32))

    # Attach smooth corner-interpolated pressure (preserves sharp 90 deg edges)
    n_loops = len(mesh.loops)
    if "pressure_norm_corner" in attrs and len(attrs["pressure_norm_corner"]) == n_loops:
        att_s = mesh.attributes.new(name="pressure_norm_smooth", type="FLOAT", domain="CORNER")
        att_s.data.foreach_set("value", np.asarray(attrs["pressure_norm_corner"], dtype=np.float32))
    elif "pressure_norm" in attrs and len(attrs["pressure_norm"]) == n_polys:
        att_s = mesh.attributes.new(name="pressure_norm_smooth", type="FLOAT", domain="FACE")
        att_s.data.foreach_set("value", np.asarray(attrs["pressure_norm"], dtype=np.float32))

    # Attach UVMap_Cp mapping each face-corner loop i -> pixel center in building_cp_atlas PNG sequence
    # (created BEFORE bmesh remove_doubles/split_edges so Blender preserves loop UVs 1-to-1!)
    cp_atlas_info = (manifest.get("flow_vis") or {}).get("pressure") or {}
    if (
        cp_atlas_info.get("building_cp_atlas_first")
        and Path(cp_atlas_info["building_cp_atlas_first"]).is_file()
        and cp_atlas_info.get("building_cp_atlas_size")
    ):
        atlas_w, atlas_h = (int(cp_atlas_info["building_cp_atlas_size"][0]), int(cp_atlas_info["building_cp_atlas_size"][1]))
        uv_layer = mesh.uv_layers.new(name="UVMap_Cp")
        l_idx = np.arange(n_loops, dtype=np.int64)
        u_coords = ((l_idx % atlas_w) + 0.5) / float(atlas_w)
        v_coords = 1.0 - ((l_idx // atlas_w) + 0.5) / float(atlas_h)
        uv_flat = np.empty(2 * n_loops, dtype=np.float32)
        uv_flat[0::2] = u_coords
        uv_flat[1::2] = v_coords
        uv_layer.data.foreach_set("uv", uv_flat)

    # Weld coincident triangle vertices so curved building walls (u, D, S) shade
    # smoothly while keeping sharp architectural edges (>= 35 deg) razor-crisp.
    import bmesh
    bm = bmesh.new()
    bm.from_mesh(mesh)
    bmesh.ops.remove_doubles(bm, verts=bm.verts, dist=1e-4)
    bm.to_mesh(mesh)
    bm.free()
    mesh.update()

    smooth_angle_deg = float(cfg.get("buildings", {}).get("smooth_angle_deg", 35.0))
    if smooth_angle_deg > 0.0:
        mesh.polygons.foreach_set("use_smooth", [True] * len(mesh.polygons))
        # Bake sharp-edge split ONCE into bmesh (no live EdgeSplit modifier rebuilding 144k faces/frame!)
        bm_s = bmesh.new()
        bm_s.from_mesh(mesh)
        thresh_rad = math.radians(smooth_angle_deg)
        sharp_edges = [
            e for e in bm_s.edges
            if len(e.link_faces) == 2 and e.calc_face_angle(0.0) >= thresh_rad
        ]
        if sharp_edges:
            bmesh.ops.split_edges(bm_s, edges=sharp_edges)
        bm_s.to_mesh(mesh)
        bm_s.free()
        mesh.update()
        mesh.polygons.foreach_set("use_smooth", [True] * len(mesh.polygons))
    else:
        mesh.polygons.foreach_set("use_smooth", [False] * len(mesh.polygons))

    bld_mat, pmix_node = _build_building_material(cfg, cp_atlas_info=cp_atlas_info)
    mesh.materials.clear()
    mesh.materials.append(bld_mat)
    pmix_nodes: List[Any] = [pmix_node]

    # Ground: coastal setting only when explicitly enabled via coastal.enabled = true;
    # otherwise build a plain urban ground plane extending to the horizon.
    coastal_cfg = cfg.get("coastal")
    if isinstance(coastal_cfg, dict) and bool(coastal_cfg.get("enabled", False)):
        gnd_obj = _build_coastal_environment(scene, export_dir, manifest, cfg, pmix_nodes)
    else:
        bounds = geom.get("domain_bounds", [[0, 0, 0], [256, 128, 128]])
        cx = 0.5 * (bounds[0][0] + bounds[1][0])
        cy = 0.5 * (bounds[0][1] + bounds[1][1])
        g_radius = float(cfg.get("ground", {}).get("plane_radius", 8000.0))
        bpy.ops.mesh.primitive_circle_add(
            vertices=128, radius=g_radius, fill_type="NGON", location=(cx, cy, 0.0)
        )
        gnd_obj = bpy.context.active_object
        gnd_obj.name = "uDALES_Ground"
        gnd_mat = _build_ground_material(cfg)
        gnd_obj.data.materials.append(gnd_mat)

    return bld_obj, gnd_obj, pmix_nodes


def _add_horizon_sky_fade(
    nt: Any,
    bsdf_socket: Any,
    out_surface_socket: Any,
    horizon_cfg: Dict[str, Any],
) -> None:
    """Blend far surface geometry smoothly into golden-hour horizon sky emission.

    Runs strictly inside ground/sea surface shaders so it never affects the
    Nishita sky dome or volumetric smoke (zero grey band, zero volume speckles).
    """
    if not horizon_cfg or not horizon_cfg.get("enabled", True):
        nt.links.new(bsdf_socket, out_surface_socket)
        return

    geom_n = nt.nodes.new("ShaderNodeNewGeometry")
    dist = nt.nodes.new("ShaderNodeVectorMath")
    dist.operation = "DISTANCE"
    dist.inputs[1].default_value = tuple(float(v) for v in horizon_cfg.get("center", [126.0, 100.0, 0.0]))
    nt.links.new(geom_n.outputs["Position"], dist.inputs[0])

    mr = nt.nodes.new("ShaderNodeMapRange")
    mr.interpolation_type = "SMOOTHERSTEP"
    mr.clamp = True
    mr.inputs["From Min"].default_value = float(horizon_cfg.get("fade_start", 550.0))
    mr.inputs["From Max"].default_value = float(horizon_cfg.get("fade_end", 9000.0))
    nt.links.new(dist.outputs["Value"], mr.inputs["Value"])

    # Gentle power curve so haze rises softly near the horizon
    pw = nt.nodes.new("ShaderNodeMath")
    pw.operation = "POWER"
    pw.inputs[1].default_value = float(horizon_cfg.get("fade_power", 0.72))
    nt.links.new(mr.outputs["Result"], pw.inputs[0])

    em = nt.nodes.new("ShaderNodeEmission")
    em.inputs["Color"].default_value = tuple(float(c) for c in horizon_cfg.get("color", [1.0, 0.90, 0.78, 1.0]))
    em.inputs["Strength"].default_value = float(horizon_cfg.get("strength", 3.6))

    mix_s = nt.nodes.new("ShaderNodeMixShader")
    nt.links.new(pw.outputs["Value"], mix_s.inputs["Fac"])
    nt.links.new(bsdf_socket, mix_s.inputs[1])
    nt.links.new(em.outputs["Emission"], mix_s.inputs[2])
    nt.links.new(mix_s.outputs["Shader"], out_surface_socket)


def _make_strip_mesh(
    name: str,
    x0: float, x1: float,
    y0: float, y1: float,
    nx: int, ny: int,
    z_fn: Any,
    parent: Any,
    mat: Any,
    collection: Any,
) -> Any:
    import bpy
    import bmesh

    mesh = bpy.data.meshes.new(name)
    bm = bmesh.new()
    xs = np.linspace(x0, x1, nx + 1)
    ys = np.linspace(y0, y1, ny + 1)
    grid = []
    for iy, y in enumerate(ys):
        row = []
        for ix, x in enumerate(xs):
            z = float(z_fn(float(x), float(y)))
            row.append(bm.verts.new((float(x), float(y), z)))
        grid.append(row)
    for iy in range(ny):
        for ix in range(nx):
            f = bm.faces.new((grid[iy][ix], grid[iy][ix + 1], grid[iy + 1][ix + 1], grid[iy + 1][ix]))
            f.smooth = True
    bm.to_mesh(mesh)
    bm.free()
    mesh.materials.append(mat)
    obj = bpy.data.objects.new(name, mesh)
    obj.parent = parent
    collection.objects.link(obj)
    return obj


def _add_ground_cp_overlay(
    nt: Any,
    base_col_socket: Any,
    bsdf: Any,
    manifest: Dict[str, Any],
    cfg: Dict[str, Any],
    pmix_nodes: List[Any],
    cp_img: Optional[Any],
    cp_n_frames: int,
    blend_strength: float = 0.88,
) -> Any:
    """Project evolving k=1 ground Cp image sequence as an UNLIT emission overlay on ground.

    Blends the shaded ground BSDF output directly into an unlit `ShaderNodeEmission` carrying
    the exact diverging Cp ramp via `ShaderNodeMixShader` driven by `pmix * box_mask * blend_strength`,
    eliminating shadow-as-suction muddying completely. Returns the resulting Shader socket.
    """
    bsdf_base_input = bsdf.inputs["Base Color"]
    nt.links.new(base_col_socket, bsdf_base_input)
    if cp_img is None:
        return bsdf.outputs["BSDF"]

    dom = manifest.get("domain") or {}
    xlen = float(dom.get("xlen", 256.0))
    ylen = float(dom.get("ylen", 128.0))

    geom_n = nt.nodes.new("ShaderNodeNewGeometry")
    sep = nt.nodes.new("ShaderNodeSeparateXYZ")
    nt.links.new(geom_n.outputs["Position"], sep.inputs["Vector"])

    # Domain UV: u = x / xlen, v = y / ylen
    u_div = nt.nodes.new("ShaderNodeMath")
    u_div.operation = "DIVIDE"
    u_div.inputs[1].default_value = xlen
    nt.links.new(sep.outputs["X"], u_div.inputs[0])

    v_div = nt.nodes.new("ShaderNodeMath")
    v_div.operation = "DIVIDE"
    v_div.inputs[1].default_value = ylen
    nt.links.new(sep.outputs["Y"], v_div.inputs[0])

    comb = nt.nodes.new("ShaderNodeCombineXYZ")
    nt.links.new(u_div.outputs["Value"], comb.inputs["X"])
    nt.links.new(v_div.outputs["Value"], comb.inputs["Y"])

    tex = nt.nodes.new("ShaderNodeTexImage")
    tex.image = cp_img
    tex.extension = "CLIP"
    tex.interpolation = "Linear"
    tex.image_user.frame_duration = max(1, cp_n_frames)
    tex.image_user.frame_start = 1
    tex.image_user.frame_offset = 0
    tex.image_user.use_auto_refresh = True
    tex.image_user.use_cyclic = False
    nt.links.new(comb.outputs["Vector"], tex.inputs["Vector"])

    # Soft rectangular edge feather inside [0, xlen] x [0, ylen]
    mx0 = nt.nodes.new("ShaderNodeMapRange"); mx0.clamp = True
    mx0.inputs["From Min"].default_value = 2.0; mx0.inputs["From Max"].default_value = 14.0
    nt.links.new(sep.outputs["X"], mx0.inputs["Value"])
    mx1 = nt.nodes.new("ShaderNodeMapRange"); mx1.clamp = True
    mx1.inputs["From Min"].default_value = xlen - 2.0; mx1.inputs["From Max"].default_value = xlen - 14.0
    nt.links.new(sep.outputs["X"], mx1.inputs["Value"])
    my0 = nt.nodes.new("ShaderNodeMapRange"); my0.clamp = True
    my0.inputs["From Min"].default_value = 16.0; my0.inputs["From Max"].default_value = 26.0
    nt.links.new(sep.outputs["Y"], my0.inputs["Value"])
    my1 = nt.nodes.new("ShaderNodeMapRange"); my1.clamp = True
    my1.inputs["From Min"].default_value = ylen - 2.0; my1.inputs["From Max"].default_value = ylen - 16.0
    nt.links.new(sep.outputs["Y"], my1.inputs["Value"])

    m_x = nt.nodes.new("ShaderNodeMath"); m_x.operation = "MULTIPLY"
    nt.links.new(mx0.outputs["Result"], m_x.inputs[0]); nt.links.new(mx1.outputs["Result"], m_x.inputs[1])
    m_y = nt.nodes.new("ShaderNodeMath"); m_y.operation = "MULTIPLY"
    nt.links.new(my0.outputs["Result"], m_y.inputs[0]); nt.links.new(my1.outputs["Result"], m_y.inputs[1])
    m_box = nt.nodes.new("ShaderNodeMath"); m_box.operation = "MULTIPLY"
    nt.links.new(m_x.outputs["Value"], m_box.inputs[0]); nt.links.new(m_y.outputs["Value"], m_box.inputs[1])

    # Unified diverging coral / off-white / coastal-blue ramp matching buildings 1-to-1
    pcfg = cfg.get("pressure", {})
    ramp = nt.nodes.new("ShaderNodeValToRGB")
    default_stops = [
        [0.00, 0.05, 0.22, 0.62, 1.0],
        [0.25, 0.24, 0.52, 0.84, 1.0],
        [0.50, 0.82, 0.79, 0.74, 1.0],
        [0.75, 0.92, 0.36, 0.20, 1.0],
        [1.00, 0.74, 0.10, 0.05, 1.0],
    ]
    _set_color_ramp(
        ramp,
        pcfg.get(
            "ground_colormap",
            pcfg.get(
                "colormap", cfg.get("buildings", {}).get("pressure_stops", default_stops)
            ),
        ),
    )
    nt.links.new(tex.outputs["Color"], ramp.inputs["Fac"])

    pmix = nt.nodes.new("ShaderNodeValue")
    pmix.label = "ground_pressure_mix"
    pmix.outputs[0].default_value = float(
        pcfg.get("mix", cfg.get("buildings", {}).get("pressure_mix", 0.0))
    )
    pmix_nodes.append(pmix)

    # Combine pmix * blend_strength * box_mask via unlit Emission MixShader to prevent shadow tinting.
    fac_a = nt.nodes.new("ShaderNodeMath"); fac_a.operation = "MULTIPLY"
    fac_a.inputs[1].default_value = blend_strength
    nt.links.new(pmix.outputs[0], fac_a.inputs[0])
    fac_b = nt.nodes.new("ShaderNodeMath"); fac_b.operation = "MULTIPLY"; fac_b.use_clamp = True
    nt.links.new(fac_a.outputs["Value"], fac_b.inputs[0])
    nt.links.new(m_box.outputs["Value"], fac_b.inputs[1])

    emit_cp = nt.nodes.new("ShaderNodeEmission")
    emit_cp.inputs["Strength"].default_value = float(pcfg.get("ground_emission_strength", 1.0))
    nt.links.new(ramp.outputs["Color"], emit_cp.inputs["Color"])

    mix_sh = nt.nodes.new("ShaderNodeMixShader")
    nt.links.new(fac_b.outputs["Value"], mix_sh.inputs["Fac"])
    nt.links.new(bsdf.outputs["BSDF"], mix_sh.inputs[1])
    nt.links.new(emit_cp.outputs["Emission"], mix_sh.inputs[2])
    return mix_sh.outputs["Shader"]


def _build_coastal_environment(
    scene: Any,
    export_dir: Path,
    manifest: Dict[str, Any],
    cfg: Dict[str, Any],
    pmix_nodes: List[Any],
) -> Any:
    """Build photoreal coastal setting aligned to manifest['scene_transform']:

    South -> North (in Scene Coordinates):
      Animated Sea + WSW Breakers + LES Cat's Paws (Y_s < -36)
      | Golden Beach + Dune Grass (-42..-12)
      | Double Tree Row + Clipped Coastal Hedge (-20..-13)
      | Promenade + Curbs (-12..-3)
      | Architectural Plaza (-3..29)
      | Sunlit Low Coastal Dunes + Distant Hazy Ridge (Y_s > 44)
    """
    import bpy

    ccfg = cfg["coastal"]
    st = manifest.get("scene_transform") or ccfg.get("scene_transform") or {}
    ox, oy = st.get("origin_xy", [148.0, 54.0])
    rot_deg = float(st.get("rotation_deg", 0.0))
    f_end = int(cfg.get("timeline", {}).get("frame_end", 600))
    fps = float(cfg.get("render", {}).get("fps", 24))
    dur_s = max(1.0, (f_end - 1) / max(fps, 1.0))

    # Load evolving ground Cp image sequence if present
    fvis = manifest.get("flow_vis") or {}
    cp_img = None
    cp_n_frames = 1
    p_info = fvis.get("pressure") or {}
    if p_info.get("ground_cp_first") and Path(p_info["ground_cp_first"]).is_file():
        cp_img = bpy.data.images.load(str(p_info["ground_cp_first"]), check_existing=True)
        cp_img.source = "SEQUENCE"
        cp_img.colorspace_settings.name = "Non-Color"
        cp_n_frames = int(p_info.get("n_frames", 1))

    # Load LES sea cat's-paws wind speed sequence if present
    gust_img = None
    gust_n_frames = 1
    g_info = fvis.get("sea_gusts") or {}
    if g_info.get("sea_gusts_first") and Path(g_info["sea_gusts_first"]).is_file():
        gust_img = bpy.data.images.load(str(g_info["sea_gusts_first"]), check_existing=True)
        gust_img.source = "SEQUENCE"
        gust_img.colorspace_settings.name = "Non-Color"
        gust_n_frames = int(g_info.get("n_frames", 1))

    col = bpy.data.collections.new("uDALES_CoastalEnv")
    scene.collection.children.link(col)

    frame = bpy.data.objects.new("uDALES_CoastalFrame", None)
    frame.location = (float(ox), float(oy), 0.0)
    frame.rotation_euler = (0.0, 0.0, math.radians(rot_deg))
    col.objects.link(frame)

    horizon_cfg = dict(ccfg.get("horizon_fade", {}))
    horizon_cfg.setdefault("center", [float(ox), float(oy), 0.0])
    far = float(ccfg.get("far_extent", 22000.0))

    # --- 1. Coastal Promenade Road (Y_s = -13..-3) + crisp concrete curbs ---
    # (Hard-bounded Coastal_Plaza rectangle removed; seamless ground north of curb Y_s=-3
    # extends continuously to +-far via Coastal_North_Seamless without a seam.)
    mat_prom = bpy.data.materials.new("uDALES_Promenade")
    mat_prom.use_nodes = True
    nt = mat_prom.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    tc = nt.nodes.new("ShaderNodeTexCoord")
    mp = nt.nodes.new("ShaderNodeMapping")
    mp.inputs["Scale"].default_value = (0.14, 0.14, 0.14)
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
    prcfg = ccfg.get("promenade", {})
    if prcfg.get("diffuse_tex"):
        dt = _load_pbr_tex(nt, prcfg["diffuse_tex"], "sRGB", mp.outputs["Vector"])
        tm = nt.nodes.new("ShaderNodeMix")
        tm.data_type = "RGBA"
        tm.inputs["Factor"].default_value = float(prcfg.get("tint_factor", 0.38))
        tm.inputs["B"].default_value = tuple(float(c) for c in prcfg.get("tint", [0.46, 0.45, 0.43, 1.0]))
        nt.links.new(dt.outputs["Color"], tm.inputs["A"])
        prom_shader = _add_ground_cp_overlay(nt, tm.outputs["Result"], bsdf, manifest, cfg, pmix_nodes, cp_img, cp_n_frames, 0.88)
    else:
        rgb_pr = nt.nodes.new("ShaderNodeRGB")
        rgb_pr.outputs["Color"].default_value = (0.45, 0.44, 0.42, 1.0)
        prom_shader = _add_ground_cp_overlay(nt, rgb_pr.outputs["Color"], bsdf, manifest, cfg, pmix_nodes, cp_img, cp_n_frames, 0.88)
    if prcfg.get("roughness_tex"):
        rt = _load_pbr_tex(nt, prcfg["roughness_tex"], "Non-Color", mp.outputs["Vector"])
        rm = nt.nodes.new("ShaderNodeMapRange")
        rm.inputs["To Min"].default_value = 0.62
        rm.inputs["To Max"].default_value = 0.90
        nt.links.new(rt.outputs["Color"], rm.inputs["Value"])
        nt.links.new(rm.outputs["Result"], bsdf.inputs["Roughness"])
    else:
        bsdf.inputs["Roughness"].default_value = 0.78
    if prcfg.get("normal_tex"):
        ntex = _load_pbr_tex(nt, prcfg["normal_tex"], "Non-Color", mp.outputs["Vector"])
        nm = nt.nodes.new("ShaderNodeNormalMap")
        nm.inputs["Strength"].default_value = 0.35
        nt.links.new(ntex.outputs["Color"], nm.inputs["Color"])
        nt.links.new(nm.outputs["Normal"], bsdf.inputs["Normal"])
    _add_horizon_sky_fade(nt, prom_shader, out.inputs["Surface"], horizon_cfg)

    _make_strip_mesh("Coastal_Promenade", -far, far, -13.0, -3.0, 24, 2, lambda x, y: 0.02, frame, mat_prom, col)

    # Subtle pale concrete curbs bordering the promenade
    mat_curb = bpy.data.materials.new("uDALES_PromenadeCurb")
    mat_curb.use_nodes = True
    nt_c = mat_curb.node_tree
    bsdf_c = nt_c.nodes["Principled BSDF"]
    bsdf_c.inputs["Base Color"].default_value = (0.80, 0.78, 0.74, 1.0)
    bsdf_c.inputs["Roughness"].default_value = 0.72
    for cname, cy in (("Promenade_Curb_N", -3.0), ("Promenade_Curb_S", -13.0)):
        bpy.ops.mesh.primitive_cube_add(size=1.0, location=(0.0, cy, 0.09))
        cobj = bpy.context.active_object
        cobj.name = cname
        cobj.scale = (2400.0, 0.55, 0.18)
        cobj.data.materials.append(mat_curb)
        cobj.parent = frame
        scene.collection.objects.unlink(cobj)
        col.objects.link(cobj)

    # --- 3. Golden Sandy Beach (Y_s = -44..-13, sloping gently into water) ---
    mat_sand = bpy.data.materials.new("uDALES_CoastalSand")
    mat_sand.use_nodes = True
    nt = mat_sand.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    tc = nt.nodes.new("ShaderNodeTexCoord")
    mp = nt.nodes.new("ShaderNodeMapping")
    mp.inputs["Scale"].default_value = (0.045, 0.045, 0.045)
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
    ns = nt.nodes.new("ShaderNodeTexNoise")
    ns.inputs["Scale"].default_value = 0.018
    ns.inputs["Detail"].default_value = 4.0
    vm = nt.nodes.new("ShaderNodeMix")
    vm.data_type = "VECTOR"
    vm.inputs["Factor"].default_value = 0.50
    nt.links.new(mp.outputs["Vector"], vm.inputs["A"])
    nt.links.new(ns.outputs["Color"], vm.inputs["B"])

    bcfg = ccfg.get("beach", {})
    if bcfg.get("diffuse_tex"):
        dt = _load_pbr_tex(nt, bcfg["diffuse_tex"], "sRGB", vm.outputs["Result"])
        sand_col = dt.outputs["Color"]
    else:
        sc_node = nt.nodes.new("ShaderNodeRGB")
        sc_node.outputs["Color"].default_value = (0.76, 0.68, 0.54, 1.0)
        sand_col = sc_node.outputs["Color"]

    # Wet sand darkening & specular sheen near the shoreline (Y_s < -33.5 in object coords)
    sep = nt.nodes.new("ShaderNodeSeparateXYZ")
    nt.links.new(tc.outputs["Object"], sep.inputs["Vector"])
    wet_noise = nt.nodes.new("ShaderNodeTexNoise")
    wet_noise.inputs["Scale"].default_value = 0.025
    wet_noise.inputs["Detail"].default_value = 3.0
    nt.links.new(tc.outputs["Object"], wet_noise.inputs["Vector"])
    wn_mul = nt.nodes.new("ShaderNodeMath")
    wn_mul.operation = "MULTIPLY"
    wn_mul.inputs[1].default_value = 3.0
    nt.links.new(wet_noise.outputs["Fac"], wn_mul.inputs[0])
    y_pert = nt.nodes.new("ShaderNodeMath")
    y_pert.operation = "ADD"
    nt.links.new(sep.outputs["Y"], y_pert.inputs[0])
    nt.links.new(wn_mul.outputs["Value"], y_pert.inputs[1])
    wet_mr = nt.nodes.new("ShaderNodeMapRange")
    wet_mr.clamp = True
    wet_mr.inputs["From Min"].default_value = -32.0
    wet_mr.inputs["From Max"].default_value = -39.0
    nt.links.new(y_pert.outputs["Value"], wet_mr.inputs["Value"])

    dry_tint = nt.nodes.new("ShaderNodeMix")
    dry_tint.data_type = "RGBA"
    dry_tint.inputs["Factor"].default_value = 0.35
    dry_tint.inputs["B"].default_value = (0.80, 0.72, 0.58, 1.0)
    nt.links.new(sand_col, dry_tint.inputs["A"])

    wet_dark = nt.nodes.new("ShaderNodeMix")
    wet_dark.data_type = "RGBA"
    wet_dark.blend_type = "MULTIPLY"
    wet_dark.inputs["B"].default_value = (0.46, 0.44, 0.40, 1.0)
    nt.links.new(wet_mr.outputs["Result"], wet_dark.inputs["Factor"])
    nt.links.new(dry_tint.outputs["Result"], wet_dark.inputs["A"])
    sand_shader = _add_ground_cp_overlay(nt, wet_dark.outputs["Result"], bsdf, manifest, cfg, pmix_nodes, cp_img, cp_n_frames, 0.88)

    # Roughness drops from 0.88 (dry sand) -> 0.16 (wet shoreline sand)
    wet_r = nt.nodes.new("ShaderNodeMapRange")
    wet_r.clamp = True
    wet_r.inputs["To Min"].default_value = 0.88
    wet_r.inputs["To Max"].default_value = 0.18
    nt.links.new(wet_mr.outputs["Result"], wet_r.inputs["Value"])
    nt.links.new(wet_r.outputs["Result"], bsdf.inputs["Roughness"])

    if bcfg.get("normal_tex"):
        ntex = _load_pbr_tex(nt, bcfg["normal_tex"], "Non-Color", vm.outputs["Result"])
        nm = nt.nodes.new("ShaderNodeNormalMap")
        nm.inputs["Strength"].default_value = 0.28
        nt.links.new(ntex.outputs["Color"], nm.inputs["Color"])
        nt.links.new(nm.outputs["Normal"], bsdf.inputs["Normal"])
    _add_horizon_sky_fade(nt, sand_shader, out.inputs["Surface"], horizon_cfg)

    def _beach_z(x: float, y: float) -> float:
        # Smooth natural coastal slope: z=0 at promenade (-13) -> -1.15 m at y=-48,
        # with gentle organic shoreline undulation so the sea plane emerges naturally.
        t = max(0.0, min(1.0, (-13.0 - y) / 35.0))
        wave_curve = 0.09 * math.sin(x * 0.024) + 0.05 * math.cos(x * 0.051)
        return -1.15 * (t ** 1.12) + wave_curve * t

    _make_strip_mesh("Coastal_Beach", -far, far, -50.0, -13.0, 128, 28, _beach_z, frame, mat_sand, col)

    # --- 4. Flat Coastal Sea + Thin Clean Shoreline Foam + Soft-Edged LES Gust Patches ---
    # Flat water surface without geometric wave displacement.
    mat_sea = bpy.data.materials.new("uDALES_CoastalSea")
    mat_sea.use_nodes = True
    nt = mat_sea.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    tc = nt.nodes.new("ShaderNodeTexCoord")

    # Whisper-fine high-frequency micro-capillary shimmer (aligned gently to WSW wind)
    micro_map = nt.nodes.new("ShaderNodeMapping")
    micro_map.inputs["Rotation"].default_value = (0.0, 0.0, math.radians(-22.5))
    micro_map.inputs["Scale"].default_value = (1.6, 2.8, 1.0)
    nt.links.new(tc.outputs["Object"], micro_map.inputs["Vector"])
    micro_map.inputs["Location"].default_value = (0.0, 0.0, 0.0)
    micro_map.inputs["Location"].keyframe_insert(data_path="default_value", frame=1)
    micro_map.inputs["Location"].default_value = (-1.2 * dur_s, -1.8 * dur_s, 0.15 * dur_s)
    micro_map.inputs["Location"].keyframe_insert(data_path="default_value", frame=f_end)

    micro_n = nt.nodes.new("ShaderNodeTexNoise")
    micro_n.inputs["Scale"].default_value = 3.2
    micro_n.inputs["Detail"].default_value = 6.0
    micro_n.inputs["Roughness"].default_value = 0.55
    nt.links.new(micro_map.outputs["Vector"], micro_n.inputs["Vector"])

    # Soft-edged LES wind-gust roughness patches (C^1 periodic in X and Y).
    gust_val_socket = None
    if gust_img is not None:
        g_map = nt.nodes.new("ShaderNodeMapping")
        g_map.inputs["Scale"].default_value = (1.0 / 256.0, 1.0 / 180.0, 1.0)
        g_map.inputs["Location"].default_value = (0.5, 0.95, 0.0)
        nt.links.new(tc.outputs["Object"], g_map.inputs["Vector"])

        # Subtle organic wind-aligned UV warp so gust patches have natural wispy soft edges
        g_warp_n = nt.nodes.new("ShaderNodeTexNoise")
        g_warp_n.inputs["Scale"].default_value = 0.022
        g_warp_n.inputs["Detail"].default_value = 3.0
        nt.links.new(tc.outputs["Object"], g_warp_n.inputs["Vector"])
        g_warp_mix = nt.nodes.new("ShaderNodeMix")
        g_warp_mix.data_type = "VECTOR"
        g_warp_mix.inputs["Factor"].default_value = 0.045
        nt.links.new(g_map.outputs["Vector"], g_warp_mix.inputs["A"])
        nt.links.new(g_warp_n.outputs["Color"], g_warp_mix.inputs["B"])

        g_tex = nt.nodes.new("ShaderNodeTexImage")
        g_tex.image = gust_img
        g_tex.extension = "REPEAT"
        g_tex.interpolation = "Cubic"
        g_tex.image_user.frame_duration = max(1, gust_n_frames)
        g_tex.image_user.frame_start = 1
        g_tex.image_user.use_auto_refresh = True
        g_tex.image_user.use_cyclic = True
        nt.links.new(g_warp_mix.outputs["Result"], g_tex.inputs["Vector"])

        g_smooth = nt.nodes.new("ShaderNodeMapRange")
        g_smooth.interpolation_type = "SMOOTHSTEP"
        g_smooth.clamp = True
        g_smooth.inputs["From Min"].default_value = 0.42
        g_smooth.inputs["From Max"].default_value = 0.85
        nt.links.new(g_tex.outputs["Color"], g_smooth.inputs["Value"])
        gust_val_socket = g_smooth.outputs["Result"]

    # Faint micro-capillary bump ONLY (0.010 calm -> 0.055 inside gust patches)
    bump = nt.nodes.new("ShaderNodeBump")
    bump.inputs["Distance"].default_value = 0.04
    nt.links.new(micro_n.outputs["Fac"], bump.inputs["Height"])
    if gust_val_socket is not None:
        g_bump = nt.nodes.new("ShaderNodeMapRange"); g_bump.clamp = True
        g_bump.inputs["To Min"].default_value = 0.010
        g_bump.inputs["To Max"].default_value = 0.055
        nt.links.new(gust_val_socket, g_bump.inputs["Value"])
        nt.links.new(g_bump.outputs["Result"], bump.inputs["Strength"])
    else:
        bump.inputs["Strength"].default_value = 0.015
    nt.links.new(bump.outputs["Normal"], bsdf.inputs["Normal"])

    # Rich Mediterranean turquoise near shore -> deep turquoise-blue offshore (clean from straight top-down!)
    sep_s = nt.nodes.new("ShaderNodeSeparateXYZ")
    nt.links.new(tc.outputs["Object"], sep_s.inputs["Vector"])
    depth_mr = nt.nodes.new("ShaderNodeMapRange")
    depth_mr.interpolation_type = "SMOOTHSTEP"
    depth_mr.clamp = True
    depth_mr.inputs["From Min"].default_value = -32.0
    depth_mr.inputs["From Max"].default_value = -135.0
    nt.links.new(sep_s.outputs["Y"], depth_mr.inputs["Value"])
    sea_col = nt.nodes.new("ShaderNodeMix"); sea_col.data_type = "RGBA"
    sea_col.inputs["A"].default_value = (0.036, 0.190, 0.215, 1.0)
    sea_col.inputs["B"].default_value = (0.012, 0.068, 0.118, 1.0)
    nt.links.new(depth_mr.outputs["Result"], sea_col.inputs["Factor"])

    # Exact geometric shoreline distance via `shore_depth` vertex attribute (0 at waterline, ~0.075 at ~2.2 m offshore)
    shore_attr = nt.nodes.new("ShaderNodeAttribute")
    shore_attr.attribute_name = "shore_depth"

    # Very gentle, slow ~6 s shoreline pulse (tiny amplitude ~0.012 m depth = ~0.35 m width)
    pulse_val = nt.nodes.new("ShaderNodeValue")
    pulse_val.name = "udblend_shore_pulse"
    pulse_period_f = max(24, int(round(6.0 * fps)))
    for pf in range(1, f_end + pulse_period_f // 4 + 1, max(1, pulse_period_f // 8)):
        ff = min(pf, f_end)
        pulse_val.outputs[0].default_value = 0.011 * math.sin(2.0 * math.pi * (ff - 1) / float(pulse_period_f))
        pulse_val.outputs[0].keyframe_insert(data_path="default_value", frame=ff)
        if ff >= f_end:
            break

    # Subtle lacy organic edge modulation along the thin shoreline foam ribbon
    foam_n = nt.nodes.new("ShaderNodeTexNoise")
    foam_n.inputs["Scale"].default_value = 0.35
    foam_n.inputs["Detail"].default_value = 5.0
    foam_n.inputs["Roughness"].default_value = 0.58
    nt.links.new(tc.outputs["Object"], foam_n.inputs["Vector"])
    fn_amp = nt.nodes.new("ShaderNodeMath"); fn_amp.operation = "MULTIPLY"
    fn_amp.inputs[1].default_value = 0.018
    nt.links.new(foam_n.outputs["Fac"], fn_amp.inputs[0])

    sd_p1 = nt.nodes.new("ShaderNodeMath"); sd_p1.operation = "ADD"
    nt.links.new(shore_attr.outputs["Fac"], sd_p1.inputs[0])
    nt.links.new(pulse_val.outputs[0], sd_p1.inputs[1])
    sd_pert = nt.nodes.new("ShaderNodeMath"); sd_pert.operation = "ADD"
    nt.links.new(sd_p1.outputs["Value"], sd_pert.inputs[0])
    nt.links.new(fn_amp.outputs["Value"], sd_pert.inputs[1])

    # Consistent thin clean shoreline foam line (~2.0-2.6 m wide edge-to-edge, zero offshore breakers!)
    foam_ramp = nt.nodes.new("ShaderNodeMapRange")
    foam_ramp.interpolation_type = "SMOOTHSTEP"
    foam_ramp.clamp = True
    foam_ramp.inputs["From Min"].default_value = 0.115
    foam_ramp.inputs["From Max"].default_value = 0.025
    nt.links.new(sd_pert.outputs["Value"], foam_ramp.inputs["Value"])

    # Soft-edged subtle darkening inside LES gust cat's-paws patches
    if gust_val_socket is not None:
        g_dark = nt.nodes.new("ShaderNodeMix"); g_dark.data_type = "RGBA"
        g_dark.blend_type = "MULTIPLY"
        g_dark.inputs["B"].default_value = (0.66, 0.73, 0.80, 1.0)
        g_fac = nt.nodes.new("ShaderNodeMath"); g_fac.operation = "MULTIPLY"
        g_fac.inputs[1].default_value = 0.60
        nt.links.new(gust_val_socket, g_fac.inputs[0])
        nt.links.new(g_fac.outputs["Value"], g_dark.inputs["Factor"])
        nt.links.new(sea_col.outputs["Result"], g_dark.inputs["A"])
        sea_base_col = g_dark.outputs["Result"]
    else:
        sea_base_col = sea_col.outputs["Result"]

    final_sea_col = nt.nodes.new("ShaderNodeMix"); final_sea_col.data_type = "RGBA"
    final_sea_col.inputs["B"].default_value = (0.94, 0.96, 0.97, 1.0)
    nt.links.new(foam_ramp.outputs["Result"], final_sea_col.inputs["Factor"])
    nt.links.new(sea_base_col, final_sea_col.inputs["A"])
    nt.links.new(final_sea_col.outputs["Result"], bsdf.inputs["Base Color"])

    # Roughness: glassy calm 0.03 -> subtle gust patch 0.16, foam 0.65
    if gust_val_socket is not None:
        g_rough = nt.nodes.new("ShaderNodeMapRange"); g_rough.clamp = True
        g_rough.inputs["To Min"].default_value = 0.03
        g_rough.inputs["To Max"].default_value = 0.16
        nt.links.new(gust_val_socket, g_rough.inputs["Value"])
        sea_r_mix = nt.nodes.new("ShaderNodeMix"); sea_r_mix.data_type = "FLOAT"
        sea_r_mix.inputs["B"].default_value = 0.65
        nt.links.new(foam_ramp.outputs["Result"], sea_r_mix.inputs["Factor"])
        nt.links.new(g_rough.outputs["Result"], sea_r_mix.inputs["A"])
        nt.links.new(sea_r_mix.outputs["Result"], bsdf.inputs["Roughness"])
    else:
        sea_r = nt.nodes.new("ShaderNodeMapRange"); sea_r.clamp = True
        sea_r.inputs["To Min"].default_value = 0.03
        sea_r.inputs["To Max"].default_value = 0.65
        nt.links.new(foam_ramp.outputs["Result"], sea_r.inputs["Value"])
        nt.links.new(sea_r.outputs["Result"], bsdf.inputs["Roughness"])

    bsdf.inputs["IOR"].default_value = 1.333
    # Slight drop in specular & coat reflectivity inside gust patches for authentic cat's-paw sheen!
    if "Specular IOR Level" in bsdf.inputs:
        if gust_val_socket is not None:
            g_spec = nt.nodes.new("ShaderNodeMapRange"); g_spec.clamp = True
            g_spec.inputs["To Min"].default_value = 0.52
            g_spec.inputs["To Max"].default_value = 0.34
            nt.links.new(gust_val_socket, g_spec.inputs["Value"])
            nt.links.new(g_spec.outputs["Result"], bsdf.inputs["Specular IOR Level"])
        else:
            bsdf.inputs["Specular IOR Level"].default_value = 0.50
    if "Coat Weight" in bsdf.inputs:
        if gust_val_socket is not None:
            g_coat = nt.nodes.new("ShaderNodeMapRange"); g_coat.clamp = True
            g_coat.inputs["To Min"].default_value = 0.38
            g_coat.inputs["To Max"].default_value = 0.14
            nt.links.new(gust_val_socket, g_coat.inputs["Value"])
            nt.links.new(g_coat.outputs["Result"], bsdf.inputs["Coat Weight"])
        else:
            bsdf.inputs["Coat Weight"].default_value = 0.35
        bsdf.inputs["Coat Roughness"].default_value = 0.04

    if mat_sea.node_tree.animation_data and mat_sea.node_tree.animation_data.action:
        for fc in mat_sea.node_tree.animation_data.action.fcurves:
            if "micro_map" in fc.data_path or "Location" in fc.data_path:
                for kp in fc.keyframe_points:
                    kp.interpolation = "LINEAR"

    _add_horizon_sky_fade(nt, bsdf.outputs["BSDF"], out.inputs["Surface"], horizon_cfg)

    # Build graded flat sea mesh with fine Y spacing near shoreline & exact `shore_depth` attribute!
    import bmesh
    sea_z_level = -0.52
    xs_sea = np.concatenate([
        -np.geomspace(far, 260.0, 10),
        np.linspace(-240.0, 240.0, 96),
        np.geomspace(260.0, far, 10),
    ])
    ys_sea = np.concatenate([
        -np.geomspace(far, 80.0, 14),
        np.linspace(-76.0, -40.0, 14),
        np.linspace(-39.0, -24.0, 32),  # ~0.48 m spacing right across the shoreline!
    ])
    mesh_sea = bpy.data.meshes.new("Coastal_Sea")
    bm_sea = bmesh.new()
    grid_sea = []
    depth_vals = []
    for y in ys_sea:
        row = []
        for x in xs_sea:
            row.append(bm_sea.verts.new((float(x), float(y), sea_z_level)))
            # Water depth below sea plane relative to beach surface (0 at waterline, >0 seaward)
            bz = _beach_z(float(x), float(y)) if y >= -52.0 else -1.5
            depth_vals.append(max(0.0, sea_z_level - bz))
        grid_sea.append(row)
    for iy in range(len(ys_sea) - 1):
        for ix in range(len(xs_sea) - 1):
            f = bm_sea.faces.new((grid_sea[iy][ix], grid_sea[iy][ix + 1], grid_sea[iy + 1][ix + 1], grid_sea[iy + 1][ix]))
            f.smooth = True
    bm_sea.to_mesh(mesh_sea)
    bm_sea.free()
    att_sd = mesh_sea.attributes.new(name="shore_depth", type="FLOAT", domain="POINT")
    att_sd.data.foreach_set("value", np.asarray(depth_vals, dtype=np.float32))
    mesh_sea.materials.append(mat_sea)
    obj_sea = bpy.data.objects.new("Coastal_Sea", mesh_sea)
    obj_sea.parent = frame
    col.objects.link(obj_sea)

    # --- 5. Open Coastal Flat + Sculpted Low Sunlit Dunes Behind the Word (Y_s = -3..+far) ---
    mat_flat = bpy.data.materials.new("uDALES_CoastalFlat")
    mat_flat.use_nodes = True
    nt = mat_flat.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    tc = nt.nodes.new("ShaderNodeTexCoord")
    mp = nt.nodes.new("ShaderNodeMapping")
    mp.inputs["Scale"].default_value = (0.032, 0.032, 0.032)
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
    ns2 = nt.nodes.new("ShaderNodeTexNoise")
    ns2.inputs["Scale"].default_value = 0.012
    ns2.inputs["Detail"].default_value = 3.0
    vm2 = nt.nodes.new("ShaderNodeMix")
    vm2.data_type = "VECTOR"
    vm2.inputs["Factor"].default_value = 0.55
    nt.links.new(mp.outputs["Vector"], vm2.inputs["A"])
    nt.links.new(ns2.outputs["Color"], vm2.inputs["B"])
    dcfg = ccfg.get("dunes", bcfg)
    if dcfg.get("diffuse_tex"):
        dt = _load_pbr_tex(nt, dcfg["diffuse_tex"], "sRGB", vm2.outputs["Result"])
        tm = nt.nodes.new("ShaderNodeMix")
        tm.data_type = "RGBA"
        tm.inputs["Factor"].default_value = 0.42
        tm.inputs["B"].default_value = (0.76, 0.69, 0.58, 1.0)
        nt.links.new(dt.outputs["Color"], tm.inputs["A"])
        flat_shader = _add_ground_cp_overlay(nt, tm.outputs["Result"], bsdf, manifest, cfg, pmix_nodes, cp_img, cp_n_frames, 0.88)
    else:
        rgb_d = nt.nodes.new("ShaderNodeRGB")
        rgb_d.outputs["Color"].default_value = (0.76, 0.69, 0.58, 1.0)
        flat_shader = _add_ground_cp_overlay(nt, rgb_d.outputs["Color"], bsdf, manifest, cfg, pmix_nodes, cp_img, cp_n_frames, 0.88)
    bsdf.inputs["Roughness"].default_value = 0.88
    if dcfg.get("normal_tex"):
        ntex = _load_pbr_tex(nt, dcfg["normal_tex"], "Non-Color", vm2.outputs["Result"])
        nm = nt.nodes.new("ShaderNodeNormalMap")
        nm.inputs["Strength"].default_value = 0.28
        nt.links.new(ntex.outputs["Color"], nm.inputs["Color"])
        nt.links.new(nm.outputs["Normal"], bsdf.inputs["Normal"])
    _add_horizon_sky_fade(nt, flat_shader, out.inputs["Surface"], horizon_cfg)

    def _north_dune_z(x: float, y: float) -> float:
        # Flat across the plaza & simulation domain (Y_s <= 62), then wind-swept rolling
        # coastal sand dunes (4..12 m high ridges) filling the backdrop behind the letters,
        # plus a soft, low, hazy distant coastal ridge/headland (Y_s ~ 500..1100 m).
        if y <= 62.0:
            return -0.015
        ramp_in = min(1.0, (y - 62.0) / 56.0)
        s_in = ramp_in * ramp_in * (3.0 - 2.0 * ramp_in)
        ramp_out = max(0.0, min(1.0, (2200.0 - y) / 950.0))
        s_out = ramp_out * ramp_out * (3.0 - 2.0 * ramp_out)
        # Wind-swept asymmetric coastal dune ridges (oblique to WSW wind)
        p1 = x * 0.014 + y * 0.021
        p2 = x * 0.028 - y * 0.019
        ridge_wave = (
            2.8 * math.sin(p1 + 0.35 * math.sin(p1))
            + 1.85 * math.cos(p2 + 0.25 * math.sin(y * 0.031))
            + 1.35 * math.sin(y * 0.036 + 0.75 * math.cos(x * 0.019))
        )
        # Taller rolling coastal dunes (4..12 m)
        dune_h = max(0.0, 5.8 + 1.10 * ridge_wave)
        # Distant soft coastal headland ridge around y ~ 500..1100 m (hazy golden silhouette)
        ridge_env = math.exp(-((y - 780.0) / 260.0) ** 2)
        ridge_h = ridge_env * (
            30.0
            + 10.5 * math.sin(x * 0.0038 + 0.5)
            + 6.2 * math.cos(x * 0.0092)
            + 3.5 * math.sin(x * 0.017)
        )
        return -0.015 + s_in * s_out * dune_h + ridge_h

    # Single seamless non-uniformly graded mesh from Y_s=-3 to +far.
    import bmesh
    xs_n = np.concatenate([
        -np.geomspace(far, 450.0, 14),
        np.linspace(-420.0, 420.0, 80),
        np.geomspace(450.0, far, 14),
    ])
    ys_n = np.concatenate([
        np.linspace(-3.0, 62.0, 14),
        np.linspace(66.0, 320.0, 40),
        np.linspace(340.0, 1050.0, 22),
        np.geomspace(1120.0, far, 14),
    ])
    mesh_n = bpy.data.meshes.new("Coastal_North_Seamless")
    bm_n = bmesh.new()
    grid_n = []
    for y in ys_n:
        row = []
        for x in xs_n:
            row.append(bm_n.verts.new((float(x), float(y), _north_dune_z(float(x), float(y)))))
        grid_n.append(row)
    for iy in range(len(ys_n) - 1):
        for ix in range(len(xs_n) - 1):
            f = bm_n.faces.new((grid_n[iy][ix], grid_n[iy][ix + 1], grid_n[iy + 1][ix + 1], grid_n[iy + 1][ix]))
            f.smooth = True
    bm_n.to_mesh(mesh_n)
    bm_n.free()
    mesh_n.materials.append(mat_flat)
    obj_n = bpy.data.objects.new("Coastal_North_Seamless", mesh_n)
    obj_n.parent = frame
    col.objects.link(obj_n)

    # --- 6. Optional Poly Haven CC0 shrub clusters ---
    hedges = manifest.get("hedges") or []
    asset_root = _get_asset_root(cfg)
    if hedges:
        default_shrub_blends = [
            "shrubs/searsia_lucida/searsia_lucida_2k.blend",
            "shrubs/shrub_02/shrub_02_2k.blend",
            "shrubs/shrub_01/shrub_01_2k.blend",
            "shrubs/shrub_03/shrub_03_2k.blend",
            "shrubs/shrub_04/shrub_04_2k.blend",
        ]
        shrub_blends = ccfg.get("shrub_blends", default_shrub_blends)
        shrub_variants = _load_scatter_asset_variants(
            shrub_blends, asset_root=asset_root, preferred_lods=("LOD1", "LOD2", "LOD0", ""), min_verts=400, max_variants_per_file=6
        )
        print(f"[udblend] Loaded {len(shrub_variants)} shrub scatter variants", flush=True)

        if shrub_variants:
            rng_h = np.random.default_rng(707)
            inst_counter = 0

            def _place_shrub_cluster(xs_c: float, ys_c: float, rx_c: float, ry_c: float, hh_c: float, yaw_c: float, z_base: float, prefix: str, n_companions: int = 1) -> None:
                nonlocal inst_counter
                # Place main shrub + overlapping companion Poly Haven shrubs for dense, natural Mediterranean foliage
                offsets = [(0.0, 0.0, 1.0)]
                for ci in range(n_companions):
                    ang = yaw_c + (ci + 0.5) * math.pi + float(rng_h.uniform(-0.6, 0.6))
                    rad = 0.42 * max(rx_c, ry_c) * float(rng_h.uniform(0.55, 1.05))
                    offsets.append((rad * math.cos(ang), rad * math.sin(ang), float(rng_h.uniform(0.68, 0.92))))
                for ox_s, oy_s, h_mult in offsets:
                    inst_counter += 1
                    mesh_v, nw_x, nw_y, nh = shrub_variants[int(rng_h.integers(0, len(shrub_variants)))]
                    target_h = max(0.70, hh_c * h_mult * float(rng_h.uniform(1.05, 1.32)))
                    sz = target_h / max(nh, 0.1)
                    nat_w = max(0.5 * (nw_x + nw_y), 0.1)
                    target_w = 1.95 * max(rx_c, ry_c) * h_mult
                    sxy = max(0.80 * sz, min(1.38 * sz, target_w / nat_w))
                    obj_h = bpy.data.objects.new(f"{prefix}_{inst_counter:04d}", mesh_v)
                    obj_h.location = (xs_c + ox_s, ys_c + oy_s, z_base - 0.05)
                    obj_h.rotation_euler = (
                        float(rng_h.uniform(-0.06, 0.06)),
                        float(rng_h.uniform(-0.06, 0.06)),
                        float(rng_h.uniform(0.0, 2.0 * math.pi)),
                    )
                    obj_h.scale = (sxy, sxy * float(rng_h.uniform(0.90, 1.12)), sz)
                    obj_h.parent = frame
                    col.objects.link(obj_h)

            for h_i, hg in enumerate(hedges):
                if hg.get("shape") == "rounded_shrub":
                    xs_h = float(hg["x_scene"])
                    ys_h = float(hg["y_scene"])
                    rx_h = float(hg.get("rx", 1.0))
                    ry_h = float(hg.get("ry", 0.9))
                    hh = float(hg.get("height", 1.5))
                    yaw_h = math.radians(float(hg.get("yaw_deg", 0.0)))
                    zh = _beach_z(xs_h, ys_h)
                    _place_shrub_cluster(xs_h, ys_h, rx_h, ry_h, hh, yaw_h, zh, "Coastal_Shrub", n_companions=1)
                else:
                    x0_s, x1_s = float(hg["x_scene_min"]), float(hg["x_scene_max"])
                    y0_s, y1_s = float(hg["y_scene_min"]), float(hg["y_scene_max"])
                    hh = float(hg.get("height", 1.8))
                    x_cur = x0_s + 0.8
                    while x_cur < x1_s - 0.5:
                        rx_s = float(rng_h.uniform(0.85, 1.35))
                        ry_s = float(rng_h.uniform(0.75, 1.15))
                        ym = 0.5 * (y0_s + y1_s) + float(rng_h.uniform(-0.35, 0.35))
                        zh = _beach_z(x_cur, ym)
                        _place_shrub_cluster(x_cur, ym, rx_s, ry_s, hh, float(rng_h.uniform(0.0, math.pi)), zh, "Coastal_Shrub", n_companions=1)
                        x_cur += rx_s * 1.45

            # Organic wind-streaked Poly Haven coastal scrub clusters further back on the dunes (y_s > 105 m)
            rng_ds = np.random.default_rng(1337)
            cluster_centers = [
                (-195.0, 130.0), (-140.0, 175.0), (-88.0, 145.0), (-32.0, 205.0),
                (25.0, 155.0), (84.0, 190.0), (142.0, 140.0), (195.0, 185.0),
                (-115.0, 245.0), (55.0, 255.0),
            ]
            for cx_c, cy_c in cluster_centers:
                n_in_cl = int(rng_ds.integers(5, 9))
                for _ in range(n_in_cl):
                    along = float(rng_ds.normal(0.0, 7.5))
                    across = float(rng_ds.normal(0.0, 3.2))
                    xs_d = cx_c + along * 0.92 - across * 0.38
                    ys_d = max(105.0, cy_c + along * 0.38 + across * 0.92)
                    zd = _north_dune_z(xs_d, ys_d)
                    _place_shrub_cluster(
                        xs_d, ys_d,
                        float(rng_ds.uniform(1.1, 2.2)),
                        float(rng_ds.uniform(0.9, 1.9)),
                        float(rng_ds.uniform(0.85, 1.65)),
                        float(rng_ds.uniform(0.0, 2.0 * math.pi)),
                        zd, "Dune_Scrub", n_companions=0,
                    )

    # --- 7. Photoreal Poly Haven CC0 Dune Grass (beach edge + background dune ridges) ---
    dune_grass = list(manifest.get("dune_grass") or [])
    rng_dg = np.random.default_rng(909)
    for cx_c, cy_c in [
        (-195.0, 130.0), (-140.0, 175.0), (-88.0, 145.0), (-32.0, 205.0),
        (25.0, 155.0), (84.0, 190.0), (142.0, 140.0), (195.0, 185.0),
        (-115.0, 245.0), (55.0, 255.0), (-165.0, 115.0), (165.0, 118.0),
    ]:
        for _ in range(24):
            xs_g = cx_c + float(rng_dg.normal(0.0, 12.0))
            ys_g = max(98.0, cy_c + float(rng_dg.normal(0.0, 7.5)))
            dune_grass.append({
                "x_scene": xs_g,
                "y_scene": ys_g,
                "z_scene": _north_dune_z(xs_g, ys_g),
                "height": float(rng_dg.uniform(0.65, 1.30)),
                "radius": float(rng_dg.uniform(0.65, 1.45)),
                "yaw_deg": float(rng_dg.uniform(0.0, 360.0)),
            })
    if dune_grass:
        default_grass_blends = [
            "grass/grass_medium_02/grass_medium_02_2k.blend",
            "grass/grass_bermuda_01/grass_bermuda_01_2k.blend",
        ]
        grass_blends = ccfg.get("grass_blends", default_grass_blends)
        grass_variants = _load_scatter_asset_variants(
            grass_blends, asset_root=asset_root, preferred_lods=("LOD0", "LOD1", ""), min_verts=100, max_variants_per_file=6
        )
        print(f"[udblend] Loaded {len(grass_variants)} dune grass scatter variants", flush=True)

        if grass_variants:
            for gi, g in enumerate(dune_grass):
                xs_g = float(g["x_scene"])
                ys_g = float(g["y_scene"])
                zg = float(g["z_scene"]) if "z_scene" in g else _beach_z(xs_g, ys_g)
                mesh_g, nw_x, nw_y, nh = grass_variants[gi % len(grass_variants)]
                target_h = float(g["height"])
                sz = target_h / max(nh, 0.08)
                nat_w = max(0.5 * (nw_x + nw_y), 0.08)
                sxy = max(0.75 * sz, min(1.35 * sz, (1.6 * float(g["radius"])) / nat_w))
                gobj = bpy.data.objects.new(f"DuneGrass_{gi + 1:04d}", mesh_g)
                gobj.location = (xs_g, ys_g, zg - 0.04)
                gobj.rotation_euler = (0.0, 0.0, math.radians(float(g.get("yaw_deg", 0.0))))
                gobj.scale = (sxy, sxy, sz)
                gobj.parent = frame
                col.objects.link(gobj)

    return frame


def _get_asset_root(cfg: Dict[str, Any]) -> Optional[Path]:
    """Resolve optional external asset root from config `asset_dir` or `UDBLEND_ASSET_DIR`."""
    raw = cfg.get("asset_dir") or os.environ.get("UDBLEND_ASSET_DIR")
    return Path(str(raw)).expanduser() if raw else None


def _resolve_asset_path(raw_path: str, asset_root: Optional[Path]) -> Optional[Path]:
    p = Path(raw_path).expanduser()
    if p.is_absolute():
        return p if p.is_file() else None
    if asset_root is not None:
        cand = asset_root / p
        return cand if cand.is_file() else None
    return p if p.is_file() else None


def _load_scatter_asset_variants(
    asset_paths: Sequence[str],
    *,
    asset_root: Optional[Path] = None,
    preferred_lods: Sequence[str] = ("LOD1", "LOD2", "LOD0", ""),
    min_verts: int = 150,
    max_variants_per_file: int = 6,
) -> List[Tuple[Any, float, float, float]]:
    """Load individual botanical variants from multi-variant/multi-LOD .blend files.

    Picks strictly one LOD per variant, skips `_geo`/`geometry_nodes` duplicates and
    tiny stray blades, bakes world transform, centers each variant at (0, 0, z_min=0),
    and returns `(mesh, native_wx, native_wy, native_h)` for lightweight GPU instancing.
    Missing optional files are skipped with a warning.
    """
    import re
    import bpy
    from mathutils import Matrix, Vector

    lod_rank = {tag: idx for idx, tag in enumerate(preferred_lods)}
    out: List[Tuple[Any, float, float, float]] = []

    for bpath in asset_paths:
        p = _resolve_asset_path(str(bpath), asset_root)
        if p is None:
            print(
                f"[udblend] WARNING: optional scatter asset not found, skipping: {bpath} "
                f"(set asset_dir or UDBLEND_ASSET_DIR)",
                flush=True,
            )
            continue
        with bpy.data.libraries.load(str(p), link=False) as (df, dt):
            dt.objects = list(df.objects)

        meshes = [o for o in dt.objects if o is not None and o.type == "MESH"]
        # Group by base variant name (strip _LOD0..3 suffix)
        groups: Dict[str, List[Tuple[int, Any]]] = {}
        for o in meshes:
            name = o.name
            low = name.lower()
            if "geometry_nodes" in low or low.endswith("_geo") or "cube" in low or "plane" in low:
                continue
            if len(o.data.vertices) < min_verts:
                continue
            m_lod = re.search(r"_(LOD\d+)$", name)
            lod_tag = m_lod.group(1) if m_lod else ""
            base_name = re.sub(r"_LOD\d+$", "", name)
            rank = lod_rank.get(lod_tag, 99)
            groups.setdefault(base_name, []).append((rank, o))

        # Keep largest/fullest variants up to max_variants_per_file
        chosen_objs: List[Tuple[float, Any]] = []
        for base_name, cands in groups.items():
            cands.sort(key=lambda pair: pair[0])
            best_obj = cands[0][1]
            ws = [best_obj.matrix_world @ Vector(c) for c in best_obj.bound_box]
            h_est = max(v.z for v in ws) - min(v.z for v in ws)
            chosen_objs.append((h_est, best_obj))
        chosen_objs.sort(key=lambda pair: pair[0], reverse=True)

        for _, obj in chosen_objs[:max_variants_per_file]:
            m_copy = obj.data.copy()
            m_copy.name = f"uDALES_Asset_{p.stem}_{obj.name}"
            # Bake world rotation & scale (ignore offset location since we re-center cleanly!)
            mw = obj.matrix_world.copy()
            mw.translation = (0.0, 0.0, 0.0)
            m_copy.transform(mw)

            # Center XY at 0 and ground base cleanly at z = 0
            n_v = len(m_copy.vertices)
            if n_v == 0:
                continue
            coords = np.empty(3 * n_v, dtype=np.float32)
            m_copy.vertices.foreach_get("co", coords)
            pts = coords.reshape(n_v, 3)
            min_xyz = pts.min(axis=0)
            max_xyz = pts.max(axis=0)
            cx = float(0.5 * (min_xyz[0] + max_xyz[0]))
            cy = float(0.5 * (min_xyz[1] + max_xyz[1]))
            min_z = float(min_xyz[2])
            pts[:, 0] -= cx
            pts[:, 1] -= cy
            pts[:, 2] -= min_z
            m_copy.vertices.foreach_set("co", pts.ravel())
            m_copy.update()

            wx = max(float(max_xyz[0] - min_xyz[0]), 0.05)
            wy = max(float(max_xyz[1] - min_xyz[1]), 0.05)
            hz = max(float(max_xyz[2] - min_xyz[2]), 0.05)
            out.append((m_copy, wx, wy, hz))

        # Remove unlinked temporary imported objects so the .blend stays clean
        for o in dt.objects:
            if o is not None and o.users == 0:
                bpy.data.objects.remove(o)

    return out


def _create_stylised_tree_prototypes(cfg: Dict[str, Any]) -> List[Any]:
    """Create 3 clean architectural-maquette tree prototypes (normalized height = 1.0, base at z=0)."""
    import bpy
    import bmesh

    tcfg = cfg.get("trees", {})
    trunk_mat = bpy.data.materials.new("uDALES_TreeTrunk_Stylised")
    trunk_mat.use_nodes = True
    bsdf_t = trunk_mat.node_tree.nodes["Principled BSDF"]
    bsdf_t.inputs["Base Color"].default_value = tuple(
        float(c) for c in tcfg.get("trunk_color", [0.48, 0.44, 0.40, 1.0])
    )
    bsdf_t.inputs["Roughness"].default_value = 0.85

    canopy_mat = bpy.data.materials.new("uDALES_TreeCanopy_Stylised")
    canopy_mat.use_nodes = True
    bsdf_c = canopy_mat.node_tree.nodes["Principled BSDF"]
    bsdf_c.inputs["Base Color"].default_value = tuple(
        float(c) for c in tcfg.get("canopy_color", [0.78, 0.80, 0.77, 1.0])
    )
    bsdf_c.inputs["Roughness"].default_value = float(tcfg.get("canopy_roughness", 0.72))
    if "Subsurface Weight" in bsdf_c.inputs:
        bsdf_c.inputs["Subsurface Weight"].default_value = float(tcfg.get("subsurface", 0.15))

    variants = [
        # (lobes: list of (dx, dy, dz, r_xy, r_z))
        [(0.0, 0.0, 0.66, 0.34, 0.32), (0.14, 0.08, 0.56, 0.24, 0.22), (-0.13, -0.07, 0.60, 0.25, 0.23)],
        [(0.0, 0.0, 0.64, 0.36, 0.34), (-0.12, 0.12, 0.54, 0.22, 0.20), (0.12, -0.10, 0.72, 0.22, 0.22)],
        [(0.0, 0.0, 0.68, 0.32, 0.30), (0.10, -0.12, 0.55, 0.24, 0.22), (-0.10, 0.10, 0.74, 0.20, 0.20)],
    ]
    proto_meshes = []
    for idx, lobes in enumerate(variants):
        mesh = bpy.data.meshes.new(f"uDALES_StylisedTree_{idx}")
        mesh.materials.append(trunk_mat)
        mesh.materials.append(canopy_mat)
        bm = bmesh.new()
        # Tapered trunk from z=0 to z=0.45
        bmesh.ops.create_cone(
            bm, cap_ends=True, cap_tris=False, segments=8,
            radius1=0.045, radius2=0.025, depth=0.45,
            matrix=__import__("mathutils").Matrix.Translation((0.0, 0.0, 0.225)),
        )
        for f in bm.faces:
            f.material_index = 0
            f.smooth = True
        # Multi-lobe organic canopy
        for dx, dy, dz, rxy, rz in lobes:
            ret = bmesh.ops.create_icosphere(bm, subdivisions=3, radius=1.0)
            verts = ret["verts"]
            for v in verts:
                v.co.x = v.co.x * rxy + dx
                v.co.y = v.co.y * rxy + dy
                v.co.z = v.co.z * rz + dz
            for f in bm.faces:
                if any(v in verts for v in f.verts):
                    f.material_index = 1
                    f.smooth = True
        bm.to_mesh(mesh)
        bm.free()
        proto_meshes.append(mesh)
    return proto_meshes


def _load_blend_tree_prototypes(asset_paths: Sequence[str], cfg: Dict[str, Any]) -> List[Tuple[List[Any], float]]:
    """Load tree meshes from Poly Haven .blend files into a hidden prototype collection.

    Returns a list of (objects_in_prototype, native_height) tuples.
    """
    import bpy
    from mathutils import Vector

    tcfg = cfg.get("trees", {})
    override_mat = None
    if tcfg.get("override_color"):
        override_mat = bpy.data.materials.new("uDALES_TreeOverride")
        override_mat.use_nodes = True
        bsdf = override_mat.node_tree.nodes["Principled BSDF"]
        bsdf.inputs["Base Color"].default_value = tuple(float(c) for c in tcfg["override_color"])
        bsdf.inputs["Roughness"].default_value = float(tcfg.get("override_roughness", 0.78))
        if tcfg.get("override_emission_strength", 0.0) > 0.0:
            bsdf.inputs["Emission Color"].default_value = tuple(
                float(c) for c in tcfg.get("override_emission_color", [0.1, 0.25, 0.35, 1.0])
            )
            bsdf.inputs["Emission Strength"].default_value = float(tcfg["override_emission_strength"])

    protos: List[Tuple[List[Any], float]] = []
    for idx, bpath in enumerate(asset_paths):
        p = Path(bpath)
        if not p.is_file():
            continue
        with bpy.data.libraries.load(str(p), link=False) as (data_from, data_to):
            data_to.objects = list(data_from.objects)

        meshes = [o for o in data_to.objects if o is not None and o.type == "MESH"]
        if not meshes:
            continue

        # Compute combined world bounding box of the imported tree asset
        min_z = float("inf")
        max_z = float("-inf")
        xs, ys = [], []
        for o in meshes:
            for corner in o.bound_box:
                wc = o.matrix_world @ Vector(corner)
                xs.append(wc.x)
                ys.append(wc.y)
                min_z = min(min_z, wc.z)
                max_z = max(max_z, wc.z)
        native_h = max(max_z - min_z, 0.1)
        cx = 0.5 * (min(xs) + max(xs))
        cy = 0.5 * (min(ys) + max(ys))

        # Join all mesh parts of the tree into one single clean mesh normalized to base z=0
        temp_col = bpy.data.collections.new(f"uDALES_TreeProto_{idx}")
        bpy.context.scene.collection.children.link(temp_col)
        for o in meshes:
            temp_col.objects.link(o)
            o.location.x -= cx
            o.location.y -= cy
            o.location.z -= min_z
            if override_mat is not None:
                o.data.materials.clear()
                o.data.materials.append(override_mat)

        # Hide prototype collection from viewport & render; we instance its mesh data
        temp_col.hide_render = True
        temp_col.hide_viewport = True
        protos.append((meshes, native_h))
    return protos


def _create_coastal_palm_prototypes(cfg: Dict[str, Any]) -> List[Any]:
    """Build 3 photoreal botanical coastal palm prototypes (normalized height=1.0, base z=0).

    Unified with Poly Haven pines/shrubs:
      - Dark rough fibrous ringed bark trunk (Poly Haven bark PBR + procedural leaf-scar rings)
      - Dark weathered brown dead-frond petiole skirt (beard) under the live crown
      - 28-32 tall, gracefully sweeping 4-tier arching pinnate fronds (NOT short horizontal ferns!)
      - Deep Mediterranean olive-green fronds matching pine_tree_01/searsia_burchellii with
        subtle warm sunlit tip gradient (zero pastel mint washout!)
      - Separate crown mesh driven by local LES wind sway (`tree_wind.json`).
    """
    import bpy
    import bmesh
    from mathutils import Vector

    tcfg = cfg.get("trees", {})

    # 1. Dark rough fibrous ringed bark trunk material
    trunk_mat = bpy.data.materials.new("uDALES_PalmTrunk")
    trunk_mat.use_nodes = True
    nt_t = trunk_mat.node_tree
    nt_t.nodes.clear()
    out_t = nt_t.nodes.new("ShaderNodeOutputMaterial")
    bsdf_t = nt_t.nodes.new("ShaderNodeBsdfPrincipled")
    nt_t.links.new(bsdf_t.outputs["BSDF"], out_t.inputs["Surface"])
    tc_t = nt_t.nodes.new("ShaderNodeTexCoord")
    mp_t = nt_t.nodes.new("ShaderNodeMapping")
    mp_t.inputs["Scale"].default_value = (6.0, 6.0, 4.5)
    nt_t.links.new(tc_t.outputs["Object"], mp_t.inputs["Vector"])
    if tcfg.get("palm_bark_diff"):
        dt = _load_pbr_tex(nt_t, str(tcfg["palm_bark_diff"]), "sRGB", mp_t.outputs["Vector"])
        # Darken & warm bark to authentic weathered coastal palm fibrous brown
        tm = nt_t.nodes.new("ShaderNodeMix")
        tm.data_type = "RGBA"
        tm.blend_type = "MULTIPLY"
        tm.inputs["Factor"].default_value = 0.85
        tm.inputs["B"].default_value = (0.38, 0.30, 0.22, 1.0)
        nt_t.links.new(dt.outputs["Color"], tm.inputs["A"])
        nt_t.links.new(tm.outputs["Result"], bsdf_t.inputs["Base Color"])
    else:
        bsdf_t.inputs["Base Color"].default_value = (0.14, 0.10, 0.068, 1.0)
    bsdf_t.inputs["Roughness"].default_value = 0.92

    # Combine Poly Haven bark normal with crisp horizontal palm leaf-scar ring ridges + cross-hatch fiber
    ring_wave = nt_t.nodes.new("ShaderNodeTexWave")
    ring_wave.wave_type = "BANDS"
    ring_wave.bands_direction = "Z"
    ring_wave.wave_profile = "SAW"
    ring_wave.inputs["Scale"].default_value = 34.0
    ring_wave.inputs["Distortion"].default_value = 4.5
    ring_wave.inputs["Detail"].default_value = 8.0
    nt_t.links.new(tc_t.outputs["Object"], ring_wave.inputs["Vector"])
    ring_bump = nt_t.nodes.new("ShaderNodeBump")
    ring_bump.inputs["Strength"].default_value = 0.95
    ring_bump.inputs["Distance"].default_value = 0.08
    nt_t.links.new(ring_wave.outputs["Fac"], ring_bump.inputs["Height"])
    if tcfg.get("palm_bark_nor"):
        ntex = _load_pbr_tex(nt_t, str(tcfg["palm_bark_nor"]), "Non-Color", mp_t.outputs["Vector"])
        nm = nt_t.nodes.new("ShaderNodeNormalMap")
        nm.inputs["Strength"].default_value = 1.15
        nt_t.links.new(ntex.outputs["Color"], nm.inputs["Color"])
        nt_t.links.new(nm.outputs["Normal"], ring_bump.inputs["Normal"])
    nt_t.links.new(ring_bump.outputs["Normal"], bsdf_t.inputs["Normal"])

    # 2. Dark brown weathered dead-frond petiole skirt material (under the crown)
    skirt_mat = bpy.data.materials.new("uDALES_PalmDeadSkirt")
    skirt_mat.use_nodes = True
    nt_s = skirt_mat.node_tree
    nt_s.nodes.clear()
    out_s = nt_s.nodes.new("ShaderNodeOutputMaterial")
    bsdf_s = nt_s.nodes.new("ShaderNodeBsdfPrincipled")
    nt_s.links.new(bsdf_s.outputs["BSDF"], out_s.inputs["Surface"])
    tc_s = nt_s.nodes.new("ShaderNodeTexCoord")
    ns_s = nt_s.nodes.new("ShaderNodeTexNoise")
    ns_s.inputs["Scale"].default_value = 28.0
    ns_s.inputs["Detail"].default_value = 8.0
    ns_s.inputs["Roughness"].default_value = 0.75
    nt_s.links.new(tc_s.outputs["Object"], ns_s.inputs["Vector"])
    sramp = nt_s.nodes.new("ShaderNodeValToRGB")
    _set_color_ramp(sramp, [
        [0.25, 0.055, 0.036, 0.020, 1.0],
        [0.60, 0.110, 0.072, 0.038, 1.0],
        [0.88, 0.165, 0.115, 0.062, 1.0],
    ])
    nt_s.links.new(ns_s.outputs["Fac"], sramp.inputs["Fac"])
    nt_s.links.new(sramp.outputs["Color"], bsdf_s.inputs["Base Color"])
    bsdf_s.inputs["Roughness"].default_value = 0.92
    sbump = nt_s.nodes.new("ShaderNodeBump")
    sbump.inputs["Strength"].default_value = 0.65
    sbump.inputs["Distance"].default_value = 0.03
    nt_s.links.new(ns_s.outputs["Fac"], sbump.inputs["Height"])
    nt_s.links.new(sbump.outputs["Normal"], bsdf_s.inputs["Normal"])

    # 3. Rich deep Mediterranean olive-green palm frond material (matching pine_tree_01 / searsia_burchellii)
    #    with warm sunlit tip gradient along UV u (0 = inner rachis, 1 = outer tip).
    frond_mat = bpy.data.materials.new("uDALES_PalmFrond")
    frond_mat.use_nodes = True
    nt_f = frond_mat.node_tree
    nt_f.nodes.clear()
    out_f = nt_f.nodes.new("ShaderNodeOutputMaterial")
    bsdf_f = nt_f.nodes.new("ShaderNodeBsdfPrincipled")
    nt_f.links.new(bsdf_f.outputs["BSDF"], out_f.inputs["Surface"])

    uv_f = nt_f.nodes.new("ShaderNodeUVMap")
    uv_f.uv_map = "UVMap_Frond"
    sep_f = nt_f.nodes.new("ShaderNodeSeparateXYZ")
    nt_f.links.new(uv_f.outputs["UV"], sep_f.inputs["Vector"])

    tc_f = nt_f.nodes.new("ShaderNodeTexCoord")
    nf_var = nt_f.nodes.new("ShaderNodeTexNoise")
    nf_var.inputs["Scale"].default_value = 10.0
    nf_var.inputs["Detail"].default_value = 5.0
    nt_f.links.new(tc_f.outputs["Object"], nf_var.inputs["Vector"])
    nf_off = nt_f.nodes.new("ShaderNodeMath"); nf_off.operation = "MULTIPLY_ADD"
    nf_off.inputs[1].default_value = 0.20
    nf_off.inputs[2].default_value = -0.10
    nt_f.links.new(nf_var.outputs["Fac"], nf_off.inputs[0])
    f_grad = nt_f.nodes.new("ShaderNodeMath"); f_grad.operation = "ADD"; f_grad.use_clamp = True
    nt_f.links.new(sep_f.outputs["X"], f_grad.inputs[0])
    nt_f.links.new(nf_off.outputs["Value"], f_grad.inputs[1])

    framp = nt_f.nodes.new("ShaderNodeValToRGB")
    _set_color_ramp(framp, [
        [0.05, 0.022, 0.050, 0.014, 1.0],  # deep shaded crown core olive
        [0.45, 0.044, 0.092, 0.024, 1.0],  # rich Mediterranean olive-green matching Poly Haven pines
        [0.82, 0.078, 0.128, 0.032, 1.0],  # sunlit olive frond body
        [1.00, 0.122, 0.148, 0.038, 1.0],  # subtle warm sunlit tip gradient
    ])
    nt_f.links.new(f_grad.outputs["Value"], framp.inputs["Fac"])
    nt_f.links.new(framp.outputs["Color"], bsdf_f.inputs["Base Color"])
    bsdf_f.inputs["Roughness"].default_value = 0.40
    if "Specular IOR Level" in bsdf_f.inputs:
        bsdf_f.inputs["Specular IOR Level"].default_value = 0.44
    if "Subsurface Weight" in bsdf_f.inputs:
        bsdf_f.inputs["Subsurface Weight"].default_value = 0.12
    fbump = nt_f.nodes.new("ShaderNodeBump")
    fbump.inputs["Strength"].default_value = 0.25
    fbump.inputs["Distance"].default_value = 0.015
    nt_f.links.new(nf_var.outputs["Fac"], fbump.inputs["Height"])
    nt_f.links.new(fbump.outputs["Normal"], bsdf_f.inputs["Normal"])

    # 3 organic lean/crown variants; each returns (trunk_mesh, crown_mesh, crown_center_xyz)
    specs = [
        {"lean_x": 0.062, "lean_y": 0.018, "n_fronds": 30, "seed": 11},
        {"lean_x": -0.048, "lean_y": 0.040, "n_fronds": 28, "seed": 23},
        {"lean_x": 0.030, "lean_y": -0.056, "n_fronds": 32, "seed": 37},
    ]

    proto_parts = []
    for idx, sp in enumerate(specs):
        rng = np.random.default_rng(sp["seed"])
        trunk_mesh = bpy.data.meshes.new(f"uDALES_CoastalPalmTrunk_{idx}")
        trunk_mesh.materials.append(trunk_mat)
        trunk_mesh.materials.append(skirt_mat)
        crown_mesh = bpy.data.meshes.new(f"uDALES_CoastalPalmCrown_{idx}")
        crown_mesh.materials.append(frond_mat)
        bm_t = bmesh.new()
        bm_c = bmesh.new()
        uv_layer_c = bm_c.loops.layers.uv.new("UVMap_Frond")

        # 1. Slender cylindrical ringed palm trunk.
        n_rings = 44
        n_seg = 12
        trunk_h = 0.72
        ring_verts = []
        crown_center = Vector((0.0, 0.0, trunk_h))
        for ir in range(n_rings + 1):
            t = ir / float(n_rings)
            z = t * trunk_h
            cx = sp["lean_x"] * (t ** 1.60)
            cy = sp["lean_y"] * (t ** 1.60)
            # Authentic slender cylindrical palm stem with subtle root collar & crisp leaf-scar steps
            base_r = 0.012 * ((1.0 - t) ** 5.0) + 0.032 * (1.0 - 0.16 * t) + 0.008 * (t ** 7.0)
            ridge = 1.0 + 0.105 * (1.0 if (ir % 2 == 0) else -0.45)
            r = base_r * ridge
            rv = []
            for iseg in range(n_seg):
                ang = 2.0 * math.pi * iseg / n_seg
                rv.append(bm_t.verts.new((cx + r * math.cos(ang), cy + r * math.sin(ang), z)))
            ring_verts.append(rv)
            if ir == n_rings:
                crown_center = Vector((cx, cy, z))

        for ir in range(n_rings):
            for iseg in range(n_seg):
                jn = (iseg + 1) % n_seg
                f = bm_t.faces.new((
                    ring_verts[ir][iseg], ring_verts[ir][jn],
                    ring_verts[ir + 1][jn], ring_verts[ir + 1][iseg],
                ))
                f.material_index = 0
                f.smooth = True

        # 1b. Fuller dark brown dead-frond petiole skirt wrapping right beneath the live green crown
        n_skirt = 32
        golden = 2.39996323
        for si in range(n_skirt):
            su = si / max(n_skirt - 1, 1)
            az = si * golden + float(rng.uniform(-0.18, 0.18))
            ca, sa = math.cos(az), math.sin(az)
            rdir = Vector((ca, sa, 0.0))
            tdir = Vector((-sa, ca, 0.0))
            z_att = trunk_h - 0.125 + 0.115 * su
            t_att = z_att / trunk_h
            cx_a = sp["lean_x"] * (t_att ** 1.60)
            cy_a = sp["lean_y"] * (t_att ** 1.60)
            p_base = Vector((cx_a, cy_a, z_att)) + rdir * 0.030
            slen = float(rng.uniform(0.115, 0.185))
            swid = float(rng.uniform(0.018, 0.028))
            p_mid = p_base + rdir * (0.45 * slen) + Vector((0.0, 0.0, -0.55 * slen))
            p_tip = p_base + rdir * (0.68 * slen) + Vector((0.0, 0.0, -1.12 * slen))
            v0 = bm_t.verts.new(p_base - tdir * swid)
            v1 = bm_t.verts.new(p_base + tdir * swid)
            v2 = bm_t.verts.new(p_mid + tdir * (0.78 * swid))
            v3 = bm_t.verts.new(p_mid - tdir * (0.78 * swid))
            vt = bm_t.verts.new(p_tip)
            for face_v in ((v0, v1, v2, v3), (v3, v2, vt)):
                f = bm_t.faces.new(face_v)
                f.material_index = 1
                f.smooth = True

        # 2. Sweeping pinnate fronds with finely packed palm leaflets.
        n_fronds = sp["n_fronds"]
        for fi in range(n_fronds):
            tier_u = fi / max(n_fronds - 1, 1)
            az = fi * golden + float(rng.uniform(-0.14, 0.14))
            ca, sa = math.cos(az), math.sin(az)
            rad_dir = Vector((ca, sa, 0.0))
            tan_dir = Vector((-sa, ca, 0.0))

            flen = float(rng.uniform(0.46, 0.58)) * (1.0 - 0.22 * (tier_u ** 1.4))
            launch_z = 0.08 + 0.52 * (tier_u ** 0.95)
            droop_z = 0.45 - 0.25 * tier_u
            z_off = -0.025 + 0.055 * tier_u
            base_pt = Vector((0.0, 0.0, z_off))

            n_stems = 30  # Closely packed leaflets (zero wide comb gaps!)
            stem_pts = []
            for k in range(n_stems + 1):
                s = k / float(n_stems)
                r_dist = flen * (s ** 0.94) * (1.0 - 0.18 * tier_u)
                z_arch = launch_z * s - droop_z * (s ** 2.15)
                stem_pts.append(base_pt + rad_dir * r_dist + Vector((0.0, 0.0, z_arch)))

            # Rachis spine
            for k in range(0, n_stems, 2):
                s0 = k / float(n_stems)
                k1 = min(n_stems, k + 2)
                s1 = k1 / float(n_stems)
                w0 = 0.009 * (1.0 - 0.75 * s0)
                w1 = 0.009 * (1.0 - 0.75 * s1)
                p0, p1 = stem_pts[k], stem_pts[k1]
                v0 = bm_c.verts.new(p0 - tan_dir * w0)
                v1 = bm_c.verts.new(p0 + tan_dir * w0)
                v2 = bm_c.verts.new(p1 + tan_dir * w1)
                v3 = bm_c.verts.new(p1 - tan_dir * w1)
                f = bm_c.faces.new((v0, v1, v2, v3))
                f.material_index = 0
                f.smooth = True
                for lp, uu in zip(f.loops, (s0, s0, s1, s1)):
                    lp[uv_layer_c].uv = (uu, 0.5)

            # Dense, slender V-folded drooping pinnate leaflets (~26 closely packed pairs per frond!)
            for k in range(4, n_stems):
                s = k / float(n_stems)
                p_root = stem_pts[k]
                p_next = stem_pts[k + 1]
                fwd = (p_next - p_root).normalized()
                env = math.sin(math.pi * (s - 0.08) / 0.94)
                llen = max(0.032, 0.150 * max(env, 0.16)) * float(rng.uniform(0.90, 1.10))
                lwid = 0.0095 * max(env, 0.35)
                for side in (-1.0, 1.0):
                    # Subtle organic variation in leaflet droop so frond looks feathery & alive!
                    jitter_z = float(rng.uniform(-0.07, 0.06))
                    l_dir = (tan_dir * (0.76 * side) + fwd * 0.50 + Vector((0.0, 0.0, 0.14 - 0.38 * s + jitter_z))).normalized()
                    p_mid = p_root + l_dir * (0.50 * llen) + Vector((0.0, 0.0, 0.012))
                    p_tip = p_root + l_dir * llen + Vector((0.0, 0.0, -0.068 * (0.45 + s)))
                    va = bm_c.verts.new(p_root - fwd * lwid)
                    vb = bm_c.verts.new(p_root + fwd * lwid)
                    vc = bm_c.verts.new(p_mid + fwd * (0.58 * lwid))
                    vd = bm_c.verts.new(p_mid - fwd * (0.58 * lwid))
                    vt = bm_c.verts.new(p_tip)
                    u_mid = min(1.0, 0.35 * s + 0.45)
                    u_tip = min(1.0, 0.45 * s + 0.55)
                    f1 = bm_c.faces.new((va, vb, vc, vd))
                    f1.material_index = 0
                    f1.smooth = True
                    for lp, uu in zip(f1.loops, (s * 0.6, s * 0.6, u_mid, u_mid)):
                        lp[uv_layer_c].uv = (uu, 0.25 if side < 0 else 0.75)
                    f2 = bm_c.faces.new((vd, vc, vt))
                    f2.material_index = 0
                    f2.smooth = True
                    for lp, uu in zip(f2.loops, (u_mid, u_mid, u_tip)):
                        lp[uv_layer_c].uv = (uu, 0.25 if side < 0 else 0.75)

        bm_t.to_mesh(trunk_mesh)
        bm_t.free()
        bm_c.to_mesh(crown_mesh)
        bm_c.free()
        proto_parts.append((trunk_mesh, crown_mesh, (float(crown_center.x), float(crown_center.y), float(crown_center.z))))
    return proto_parts


def _populate_trees(scene: Any, export_dir: Path, manifest: Dict[str, Any], cfg: Dict[str, Any]) -> int:
    import bpy

    trees_info = manifest.get("trees", {})
    trees_json = export_dir / trees_info.get("trees_json", "trees.json")
    if not trees_json.is_file():
        return 0
    trees = json.loads(trees_json.read_text(encoding="utf-8")).get("trees", [])
    if not trees:
        return 0

    tcfg = cfg.get("trees", {})
    mode = tcfg.get("mode", "stylised")
    tree_col = bpy.data.collections.new("uDALES_Trees")
    scene.collection.children.link(tree_col)

    # Load per-tree local LES wind timeseries for palm frond sway if exported
    tree_wind_map: Dict[int, Dict[str, Any]] = {}
    tw_info = (manifest.get("flow_vis") or {}).get("tree_wind") or {}
    if tw_info.get("tree_wind_json") and Path(tw_info["tree_wind_json"]).is_file():
        tw_data = json.loads(Path(tw_info["tree_wind_json"]).read_text(encoding="utf-8"))
        for tr_w in tw_data.get("trees", []):
            tree_wind_map[int(tr_w["tree_id"])] = tr_w

    # Species-mapped coastal tree mode (palms + stone pines + tamarisk)
    if mode == "species_map" and tcfg.get("species_map"):
        smap = tcfg["species_map"]
        palm_parts = _create_coastal_palm_prototypes(cfg)
        loaded_blends: Dict[str, List[Tuple[List[Any], float]]] = {}
        for sp_name, spec in smap.items():
            if spec.get("type") == "blend_assets" and spec.get("asset_blends"):
                loaded_blends[sp_name] = _load_blend_tree_prototypes(spec["asset_blends"], cfg)

        for idx, t in enumerate(trees):
            sp_name = str(t.get("species", "palm"))
            spec = smap.get(sp_name) or next(iter(smap.values()))
            h = float(t["height"])
            yaw = math.radians(float(t.get("yaw_deg", 0.0)))
            loc = (float(t["x"]), float(t["y"]), float(t.get("z_base", 0.0)))
            xy_mult = float(spec.get("xy_scale", 1.0))
            tid = int(t["tree_id"])

            if spec.get("type") == "procedural_palm" or sp_name not in loaded_blends or not loaded_blends.get(sp_name):
                trunk_m, crown_m, c_pos = palm_parts[idx % len(palm_parts)]
                trunk_obj = bpy.data.objects.new(f"Tree_{tid:03d}_{sp_name}_Trunk", trunk_m)
                trunk_obj.location = loc
                trunk_obj.rotation_euler = (0.0, 0.0, yaw)
                trunk_obj.scale = (h * xy_mult, h * xy_mult, h)
                tree_col.objects.link(trunk_obj)

                crown_obj = bpy.data.objects.new(f"Tree_{tid:03d}_{sp_name}_Crown", crown_m)
                crown_obj.parent = trunk_obj
                crown_obj.location = c_pos
                tree_col.objects.link(crown_obj)

                # Animate palm crown & trunk sway directly from local LES wind (u, v)!
                tw = tree_wind_map.get(tid)
                if tw and tw.get("u") and tw.get("v"):
                    u_arr = tw["u"]
                    v_arr = tw["v"]
                    n_f = len(u_arr)
                    cy, sy = math.cos(-yaw), math.sin(-yaw)
                    # Keyframe every 2nd frame (12 Hz LES cadence) for lively visible frond sway + gust flutter
                    step = 2
                    for fi in range(0, n_f, step):
                        ux = float(u_arr[fi])
                        vy = float(v_arr[fi])
                        spd = math.hypot(ux, vy)
                        # Rotate world wind vector into trunk's local frame
                        ul = cy * ux - sy * vy
                        vl = sy * ux + cy * vy
                        # Stronger ~2x aerodynamic bend + dual-harmonic gust flutter visible in opening close-up!
                        flutter = (
                            0.052 * math.sin(0.68 * fi + tid * 1.7) * min(spd / 3.8, 1.45)
                            + 0.022 * math.sin(1.35 * fi + tid * 3.1) * min(spd / 4.2, 1.30)
                        )
                        bend_scale = 0.019 * min(spd, 9.0)
                        ry_c = max(-0.52, min(0.52, bend_scale * ul + flutter))
                        rx_c = max(-0.52, min(0.52, -bend_scale * vl + 0.72 * flutter))
                        rz_c = 0.095 * math.sin(0.48 * fi + tid * 2.3) * min(spd / 4.0, 1.35)
                        crown_obj.rotation_euler = (rx_c, ry_c, rz_c)
                        crown_obj.keyframe_insert(data_path="rotation_euler", frame=fi + 1)
                        # Responsive ~30% trunk sway in world frame
                        trunk_obj.rotation_euler = (
                            max(-0.14, min(0.14, -0.30 * bend_scale * vy)),
                            max(-0.14, min(0.14, 0.30 * bend_scale * ux)),
                            yaw,
                        )
                        trunk_obj.keyframe_insert(data_path="rotation_euler", frame=fi + 1)
            else:
                protos = loaded_blends[sp_name]
                proto_objs, native_h = protos[idx % len(protos)]
                s_z = h / native_h
                parent = bpy.data.objects.new(f"Tree_{tid:03d}_{sp_name}", None)
                parent.location = loc
                parent.rotation_euler = (0.0, 0.0, yaw)
                parent.scale = (s_z * xy_mult, s_z * xy_mult, s_z)
                tree_col.objects.link(parent)
                for p_idx, pobj in enumerate(proto_objs):
                    inst = bpy.data.objects.new(f"Tree_{tid:03d}_p{p_idx}", pobj.data)
                    inst.matrix_local = pobj.matrix_world.copy()
                    inst.parent = parent
                    tree_col.objects.link(inst)
                # Subtle LES wind sway on stone pines / tamarisks too so the whole coastal belt breathes
                tw = tree_wind_map.get(tid)
                if tw and tw.get("u") and tw.get("v"):
                    u_arr = tw["u"]
                    v_arr = tw["v"]
                    for fi in range(0, len(u_arr), 4):
                        ux, vy = float(u_arr[fi]), float(v_arr[fi])
                        spd = math.hypot(ux, vy)
                        bs = 0.0055 * min(spd, 8.5)
                        fl = 0.014 * math.sin(0.52 * fi + tid * 1.3) * min(spd / 4.0, 1.2)
                        parent.rotation_euler = (
                            max(-0.10, min(0.10, -bs * vy + 0.6 * fl)),
                            max(-0.10, min(0.10, bs * ux + fl)),
                            yaw,
                        )
                        parent.keyframe_insert(data_path="rotation_euler", frame=fi + 1)
        return len(trees)

    if mode == "blend_assets" and tcfg.get("asset_blends"):
        protos = _load_blend_tree_prototypes(tcfg["asset_blends"], cfg)
        if protos:
            for t in trees:
                sp = int(t.get("species_idx", 0)) % len(protos)
                proto_objs, native_h = protos[sp]
                s_z = float(t["height"]) / native_h
                yaw = math.radians(float(t.get("yaw_deg", 0.0)))
                parent = bpy.data.objects.new(f"Tree_{t['tree_id']:03d}", None)
                parent.location = (float(t["x"]), float(t["y"]), float(t.get("z_base", 0.0)))
                parent.rotation_euler = (0.0, 0.0, yaw)
                parent.scale = (s_z, s_z, s_z)
                tree_col.objects.link(parent)
                for p_idx, pobj in enumerate(proto_objs):
                    inst = bpy.data.objects.new(f"Tree_{t['tree_id']:03d}_p{p_idx}", pobj.data)
                    inst.matrix_local = pobj.matrix_world.copy()
                    inst.parent = parent
                    tree_col.objects.link(inst)
            return len(trees)

    # Fallback / explicit stylised architectural trees
    proto_meshes = _create_stylised_tree_prototypes(cfg)
    for t in trees:
        sp = int(t.get("species_idx", 0)) % len(proto_meshes)
        obj = bpy.data.objects.new(f"Tree_{t['tree_id']:03d}", proto_meshes[sp])
        obj.location = (float(t["x"]), float(t["y"]), float(t.get("z_base", 0.0)))
        obj.rotation_euler = (0.0, 0.0, math.radians(float(t.get("yaw_deg", 0.0))))
        h = float(t["height"])
        # Prototype canopy radius is ~0.35 * height; scale xy to match simulated crown_radius
        r_scale = float(t.get("crown_radius", 0.35 * h)) / 0.35
        obj.scale = (r_scale, r_scale, h)
        tree_col.objects.link(obj)
    return len(trees)


def _import_smoke_volume(
    scene: Any,
    export_dir: Path,
    manifest: Dict[str, Any],
    cfg: Dict[str, Any],
) -> Tuple[Optional[Any], Optional[Any]]:
    import bpy

    vol_info = manifest.get("volumes")
    if not vol_info or not vol_info.get("first_frame"):
        return None, None

    vdb_dir = export_dir / vol_info["vdb_dir"]
    first_vdb = vdb_dir / vol_info["first_frame"]
    if not first_vdb.is_file():
        return None, None

    bpy.ops.object.volume_import(filepath=str(first_vdb))
    vol_obj = bpy.context.active_object
    vol_obj.name = "uDALES_Smoke"
    vol_data = vol_obj.data
    n_frames = int(vol_info["n_frames"])
    if n_frames > 1:
        vol_data.is_sequence = True
        vol_data.frame_duration = n_frames
        smoke_f0 = int(cfg.get("timeline", {}).get("smoke_frame_start", 1))
        vol_data.frame_start = smoke_f0
        vol_data.frame_offset = int(cfg.get("timeline", {}).get("smoke_frame_offset", 0))
        vol_data.sequence_mode = "EXTEND"
        if smoke_f0 > 1:
            vol_obj.hide_render = True
            vol_obj.keyframe_insert(data_path="hide_render", frame=1)
            vol_obj.keyframe_insert(data_path="hide_render", frame=smoke_f0 - 1)
            vol_obj.hide_render = False
            vol_obj.keyframe_insert(data_path="hide_render", frame=smoke_f0)

    # Match world units exactly (OpenVDB already carries world transform)
    vol_obj.location = (0.0, 0.0, 0.0)
    vol_obj.rotation_euler = (0.0, 0.0, 0.0)
    vol_obj.scale = (1.0, 1.0, 1.0)

    smoke_mat, dens_node = _build_smoke_material(cfg, vol_info.get("grid_name", "density"))
    vol_data.materials.clear()
    vol_data.materials.append(smoke_mat)
    return vol_obj, dens_node


def _scene_to_domain_vec(pt: Sequence[float], manifest: Dict[str, Any]) -> Tuple[float, float, float]:
    st = manifest.get("scene_transform") or {}
    ox, oy = st.get("origin_xy", [0.0, 0.0])
    th = math.radians(float(st.get("rotation_deg", 0.0)))
    c, s = math.cos(th), math.sin(th)
    x, y, z = float(pt[0]), float(pt[1]), float(pt[2])
    return (float(ox) + c * x - s * y, float(oy) + s * x + c * y, z)


def _setup_cameras(
    scene: Any,
    cfg: Dict[str, Any],
    active_camera_name: Optional[str],
    manifest: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    import bpy
    from mathutils import Vector

    m = manifest or {}
    rot_deg = float((m.get("scene_transform") or {}).get("rotation_deg", 0.0))

    def _xform_pt(pt: Sequence[float], in_scene_space: bool) -> Tuple[float, float, float]:
        if in_scene_space:
            return _scene_to_domain_vec(pt, m)
        return (float(pt[0]), float(pt[1]), float(pt[2]))

    cameras: Dict[str, Any] = {}
    for name, ccfg in cfg.get("cameras", {}).items():
        in_scene = ccfg.get("space", "domain") == "scene"
        cdata = bpy.data.cameras.new(f"Cam_{name}")
        cdata.lens = float(ccfg.get("lens", 35.0))
        cdata.clip_start = float(ccfg.get("clip_start", 0.5))
        cdata.clip_end = float(ccfg.get("clip_end", 35000.0))
        if ccfg.get("type") == "ORTHO":
            cdata.type = "ORTHO"
            cdata.ortho_scale = float(ccfg.get("ortho_scale", 240.0))
        if ccfg.get("dof_fstop"):
            cdata.dof.use_dof = True
            cdata.dof.focus_distance = float(ccfg.get("dof_distance", 120.0))
            cdata.dof.aperture_fstop = float(ccfg["dof_fstop"])

        cobj = bpy.data.objects.new(f"Cam_{name}", cdata)
        scene.collection.objects.link(cobj)

        # Expand analytical dolly_zoom block into smooth dense keyframes if present
        kf_list = list(ccfg.get("keyframes", []))
        if "dolly_zoom" in ccfg:
            dz = ccfg["dolly_zoom"]
            f0 = int(dz["frame_start"])
            f1 = int(dz["frame_end"])
            steps = int(dz.get("steps", 36))
            el0 = float(dz.get("start_elev_deg", 89.8))
            el1 = float(dz.get("end_elev_deg", 18.0))
            az0 = float(dz.get("start_azim_deg", 0.0))
            az1 = float(dz.get("end_azim_deg", -34.0))
            l0 = float(dz.get("start_lens", 850.0))
            l1 = float(dz.get("end_lens", 35.0))
            fw0 = float(dz.get("fov_width_start", 205.0))
            fw1 = float(dz.get("fov_width_end", 218.0))
            t0 = np.asarray(dz.get("start_target", [0.0, 2.0, 0.0]), dtype=np.float64)
            t1 = np.asarray(dz.get("end_target", [0.0, 10.0, 8.0]), dtype=np.float64)
            sensor_w = float(cdata.sensor_width)
            for i in range(steps + 1):
                s = i / float(steps)
                # Quintic smootherstep for buttery acceleration & settle
                e = s * s * s * (s * (6.0 * s - 15.0) + 10.0)
                f = int(round(f0 + (f1 - f0) * s))
                lens = l0 * ((l1 / l0) ** e)
                fw = fw0 + (fw1 - fw0) * e
                dist = fw * lens / sensor_w
                el = math.radians(el0 + (el1 - el0) * e)
                az = math.radians(az0 + (az1 - az0) * e)
                tgt_s = t0 + (t1 - t0) * e
                # az=0 sits due south (-Y_s), az<0 swings west (-X_s, SW beach hero side)
                dx = dist * math.cos(el) * math.sin(az)
                dy = -dist * math.cos(el) * math.cos(az)
                dz_h = dist * math.sin(el)
                loc_s = [float(tgt_s[0] + dx), float(tgt_s[1] + dy), float(tgt_s[2] + dz_h)]
                kf_list.append({
                    "frame": f,
                    "location": loc_s,
                    "target": [float(tgt_s[0]), float(tgt_s[1]), float(tgt_s[2])],
                    "lens": float(lens),
                })
            # Append any post-dolly keyframes and sort by frame
            kf_list.sort(key=lambda k: int(k["frame"]))

        if kf_list:
            # Animated camera path with target tracking empty
            tgt = bpy.data.objects.new(f"Target_{name}", None)
            scene.collection.objects.link(tgt)
            cns = cobj.constraints.new(type="TRACK_TO")
            cns.target = tgt
            cns.track_axis = "TRACK_NEGATIVE_Z"
            cns.up_axis = "UP_Y"
            for kf in kf_list:
                f = int(kf["frame"])
                cobj.location = _xform_pt(kf["location"], in_scene)
                cobj.keyframe_insert(data_path="location", frame=f)
                tgt.location = _xform_pt(kf["target"], in_scene)
                tgt.keyframe_insert(data_path="location", frame=f)
                if "lens" in kf:
                    cdata.lens = float(kf["lens"])
                    cdata.keyframe_insert(data_path="lens", frame=f)
                if "dof_fstop" in kf:
                    cdata.dof.use_dof = True
                    cdata.dof.aperture_fstop = float(kf["dof_fstop"])
                    cdata.dof.keyframe_insert(data_path="aperture_fstop", frame=f)
                if "dof_distance" in kf:
                    cdata.dof.use_dof = True
                    cdata.dof.focus_distance = float(kf["dof_distance"])
                    cdata.dof.keyframe_insert(data_path="focus_distance", frame=f)
            # Smooth Bezier easing on camera, target, and lens curves
            for anim_holder in (cobj, tgt, cdata):
                ad = anim_holder.animation_data
                if ad and ad.action:
                    for fc in ad.action.fcurves:
                        for kp in fc.keyframe_points:
                            kp.interpolation = "BEZIER"
                            kp.handle_left_type = "AUTO_CLAMPED"
                            kp.handle_right_type = "AUTO_CLAMPED"
        else:
            loc = Vector(_xform_pt(ccfg["location"], in_scene))
            target = Vector(_xform_pt(ccfg["target"], in_scene))
            cobj.location = loc
            direction = (target - loc).normalized()
            up_axis = ccfg.get("up_axis", "Y")
            # For straight-down views, align camera horizontal axis with Scene East (rot_deg)
            if abs(direction.z) > 0.998:
                yaw_rad = math.radians(rot_deg) if in_scene else 0.0
                cobj.rotation_euler = (0.0, 0.0, yaw_rad) if direction.z < 0 else (math.pi, 0.0, yaw_rad)
            else:
                cobj.rotation_euler = direction.to_track_quat("-Z", up_axis).to_euler()
        cameras[name] = cobj

    chosen = active_camera_name or cfg.get("active_camera") or (next(iter(cameras)) if cameras else None)
    if chosen and chosen in cameras:
        scene.camera = cameras[chosen]
    return cameras


def _compute_trail_ribbon_verts(
    trails_f: np.ndarray,
    head_width: float = 0.44,
    tail_width: float = 0.04,
    *,
    speeds_f: Optional[np.ndarray] = None,
    head_width_min: Optional[float] = None,
) -> np.ndarray:
    """Convert `(N, K, 3)` curved particle trails into `(N, 2*K, 3)` tapered horizontal ribbon vertices."""
    # trails_f: (N, K, 3) float32, point 0 = tail, point K-1 = head
    N, K, _ = trails_f.shape
    tang = np.empty_like(trails_f)
    tang[:, 0, :] = trails_f[:, 1, :] - trails_f[:, 0, :]
    tang[:, -1, :] = trails_f[:, -1, :] - trails_f[:, -2, :]
    if K > 2:
        tang[:, 1:-1, :] = trails_f[:, 2:, :] - trails_f[:, :-2, :]

    # Horizontal perpendicular normal (-ty, tx, 0) so ribbons read crisply from oblique & straight top-down!
    tlen = np.hypot(tang[:, :, 0], tang[:, :, 1])
    nx = np.where(tlen > 1e-4, -tang[:, :, 1] / np.maximum(tlen, 1e-4), 0.0)
    ny = np.where(tlen > 1e-4, tang[:, :, 0] / np.maximum(tlen, 1e-4), 1.0)

    # Collapse freshly re-seeded zero-length trails cleanly to 0 width
    seg_d = np.linalg.norm(trails_f[:, 1:, :] - trails_f[:, :-1, :], axis=-1)
    total_len = seg_d.sum(axis=1)  # (N,)
    valid = (total_len > 0.15).astype(np.float32)[:, None]

    u_frac = np.linspace(0.0, 1.0, K, dtype=np.float32)[None, :]  # (1, K)
    if speeds_f is not None and head_width_min is not None:
        hw_local = float(head_width_min) + (float(head_width) - float(head_width_min)) * np.clip(speeds_f, 0.0, 1.0)
    else:
        hw_local = float(head_width)
    half_w = 0.5 * (tail_width + (hw_local - tail_width) * (u_frac ** 1.10)) * valid  # (N, K)

    co = np.empty((N, 2 * K, 3), dtype=np.float32)
    co[:, 0::2, 0] = trails_f[:, :, 0] - nx * half_w
    co[:, 0::2, 1] = trails_f[:, :, 1] - ny * half_w
    co[:, 0::2, 2] = trails_f[:, :, 2]
    co[:, 1::2, 0] = trails_f[:, :, 0] + nx * half_w
    co[:, 1::2, 1] = trails_f[:, :, 1] + ny * half_w
    co[:, 1::2, 2] = trails_f[:, :, 2]
    return co


def _compute_flow_ribbon_verts(
    pos_f: np.ndarray,
    binorm_f: np.ndarray,
    width: float = 0.95,
    tail_width: float = 0.05,
    *,
    width_min: Optional[float] = None,
    speeds_f: Optional[np.ndarray] = None,
    alpha_f: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Convert `(M, K, 3)` ribbon spines + twist binormals into `(M, 2*K, 3)` speed-scaled flat band vertices."""
    M, K, _ = pos_f.shape
    u = np.linspace(0.0, 1.0, K, dtype=np.float32)
    taper_in = 0.5 * (1.0 - np.cos(np.pi * np.minimum(u / 0.16, 1.0)))
    taper_out = 0.5 * (1.0 - np.cos(np.pi * np.minimum((1.0 - u) / 0.20, 1.0)))
    end_taper = (taper_in * taper_out)[None, :]  # (1, K)

    if speeds_f is not None and width_min is not None:
        w_spd = float(width_min) + (float(width) - float(width_min)) * np.clip(speeds_f, 0.0, 1.0)
    else:
        w_spd = np.full((M, K), float(width), dtype=np.float32)

    hw = 0.5 * (tail_width + (w_spd - tail_width) * end_taper)
    if alpha_f is not None:
        hw = hw * np.where(alpha_f > 0.005, 1.0, 0.0).astype(np.float32)

    off = binorm_f * hw[:, :, None]
    co = np.empty((M, 2 * K, 3), dtype=np.float32)
    co[:, 0::2, :] = pos_f - off
    co[:, 1::2, :] = pos_f + off
    return co


def _setup_dynamic_flow_vis(
    scene: Any,
    export_dir: Path,
    manifest: Dict[str, Any],
    cfg: Dict[str, Any],
) -> Tuple[Optional[Any], Optional[Any], Optional[Any]]:
    """Create blowing-sand streaks, curved LES flow particles, unsteady 3D twisting flow ribbons,
    and feature-window translucent Q-criterion vortex isosurfaces, plus per-frame driver.

    Returns `(flow_particles_opacity_node, flow_ribbons_opacity_node, q_iso_opacity_node)`.
    """
    import bpy

    fvis = manifest.get("flow_vis") or {}
    p_info = fvis.get("pressure") or {}
    has_cp_atlas = bool(p_info.get("building_cp_atlas_first") and Path(p_info["building_cp_atlas_first"]).is_file())
    cp_npy = None if has_cp_atlas else p_info.get("building_cp_corners_npy")
    sand_npz = (fvis.get("sand_streaks") or {}).get("sand_streaks_npz")
    fp_npz = (fvis.get("flow_particles") or {}).get("flow_particles_npz")
    fr_npz = (fvis.get("flow_ribbons") or {}).get("flow_ribbons_npz")
    q_info = fvis.get("q_criterion") or {}
    q_dir = q_info.get("q_iso_dir")
    has_cp = bool(cp_npy and Path(cp_npy).is_file())
    has_sand = bool(sand_npz and Path(sand_npz).is_file())
    has_fp = bool(fp_npz and Path(fp_npz).is_file())
    has_fr = bool(fr_npz and Path(fr_npz).is_file())
    has_q = bool(q_dir and Path(q_dir).is_dir())
    if not (has_cp or has_sand or has_fp or has_fr or has_q):
        return None, None, None

    # 1. Blowing-sand streaks in gusts (clearly visible backlit golden-white streaks in opening)
    sand_cfg = cfg.get("blowing_sand", {})
    sand_hw = float(sand_cfg.get("half_width", 0.032))
    sand_alpha = float(sand_cfg.get("alpha", 0.65))
    sand_col = tuple(float(c) for c in sand_cfg.get("color", [0.98, 0.91, 0.76, 1.0]))
    sand_em_col = tuple(float(c) for c in sand_cfg.get("emission_color", [1.0, 0.95, 0.82, 1.0]))
    sand_em_str = float(sand_cfg.get("emission_strength", 0.55))
    if has_sand:
        sd = np.load(sand_npz)
        heads0 = sd["heads"][0].astype(np.float32)  # (N, 3)
        tails0 = sd["tails"][0].astype(np.float32)
        n_p = len(heads0)
        hw_arr = np.where(heads0[:, 2] >= 0.0, sand_hw, 0.0).astype(np.float32)[:, None]
        z_off = np.zeros((n_p, 3), dtype=np.float32)
        z_off[:, 2] = hw_arr[:, 0]
        v0 = tails0 - z_off
        v1 = tails0 + z_off
        v2 = heads0 + z_off
        v3 = heads0 - z_off
        verts = np.stack([v0, v1, v2, v3], axis=1).reshape(-1, 3)
        faces = np.arange(4 * n_p, dtype=np.int32).reshape(n_p, 4)

        smesh = bpy.data.meshes.new("uDALES_BlowingSandMesh")
        smesh.from_pydata(verts.tolist(), [], faces.tolist())
        smesh.update()

        smat = bpy.data.materials.new("uDALES_BlowingSandMat")
        smat.use_nodes = True
        nt = smat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        mix_s = nt.nodes.new("ShaderNodeMixShader")
        transp = nt.nodes.new("ShaderNodeBsdfTransparent")
        bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
        bsdf.inputs["Base Color"].default_value = sand_col
        bsdf.inputs["Roughness"].default_value = 0.55
        if "Emission Color" in bsdf.inputs and "Emission Strength" in bsdf.inputs:
            bsdf.inputs["Emission Color"].default_value = sand_em_col
            bsdf.inputs["Emission Strength"].default_value = sand_em_str
        mix_s.inputs["Fac"].default_value = sand_alpha
        nt.links.new(transp.outputs["BSDF"], mix_s.inputs[1])
        nt.links.new(bsdf.outputs["BSDF"], mix_s.inputs[2])
        nt.links.new(mix_s.outputs["Shader"], out.inputs["Surface"])
        smesh.materials.append(smat)

        sobj = bpy.data.objects.new("uDALES_BlowingSand", smesh)
        sobj.visible_shadow = False
        scene.collection.objects.link(sobj)
        sand_max_frame = int(cfg.get("timeline", {}).get("sand_max_frame", 165))
        if sand_max_frame > 0:
            sobj.hide_render = False
            sobj.keyframe_insert(data_path="hide_render", frame=1)
            sobj.keyframe_insert(data_path="hide_render", frame=sand_max_frame)
            sobj.hide_render = True
            sobj.keyframe_insert(data_path="hide_render", frame=sand_max_frame + 1)

    # 2. Sleek tapered curved comet-tail ribbons for pedestrian-height LES flow particles
    fp_opacity_node = None
    fpcfg = cfg.get("flow_particles", {})
    fp_head_w = float(fpcfg.get("head_width", 0.44))
    fp_head_w_min = float(fpcfg.get("head_width_min", 0.14))
    fp_tail_w = float(fpcfg.get("tail_width", 0.03))
    fp_emit_str = float(fpcfg.get("emission_strength", 6.0))
    fp_b_min = float(fpcfg.get("speed_brightness_min", 0.45))
    fp_b_max = float(fpcfg.get("speed_brightness_max", 2.40))
    fp_color = tuple(float(c) for c in fpcfg.get("color", [0.98, 0.99, 1.0, 1.0]))
    fp_max_alpha = float(fpcfg.get("max_alpha", 0.94))
    if has_fp:
        fd = np.load(fp_npz)
        trails0 = fd["trails"][0].astype(np.float32)  # (N, K, 3)
        speeds0 = fd["speeds"][0].astype(np.float32) if "speeds" in fd else None
        n_fp, k_pts, _ = trails0.shape
        co0 = _compute_trail_ribbon_verts(
            trails0, head_width=fp_head_w, tail_width=fp_tail_w,
            speeds_f=speeds0, head_width_min=fp_head_w_min,
        )

        faces_fp = []
        for pi in range(n_fp):
            base_v = pi * (2 * k_pts)
            for j in range(k_pts - 1):
                a = base_v + 2 * j
                b = base_v + 2 * j + 1
                c = base_v + 2 * (j + 1) + 1
                d = base_v + 2 * (j + 1)
                faces_fp.append((a, b, c, d))

        fpmesh = bpy.data.meshes.new("uDALES_FlowParticlesMesh")
        fpmesh.from_pydata(co0.reshape(-1, 3).tolist(), [], faces_fp)
        fpmesh.update()

        # Per-vertex normalized LES speed attribute (drives monochrome brightness + width!)
        spd_attr = fpmesh.attributes.new(name="speed", type="FLOAT", domain="POINT")
        if speeds0 is not None:
            sp0 = np.repeat(speeds0, 2, axis=1).ravel()
        else:
            sp0 = np.full(n_fp * 2 * k_pts, 0.5, dtype=np.float32)
        spd_attr.data.foreach_set("value", sp0)

        uv_layer = fpmesh.uv_layers.new(name="UVMap_Trail")
        u_steps = np.linspace(0.0, 1.0, k_pts, dtype=np.float32)
        quad_uv = np.empty((k_pts - 1, 4, 2), dtype=np.float32)
        for j in range(k_pts - 1):
            u0, u1 = u_steps[j], u_steps[j + 1]
            quad_uv[j] = [[u0, 0.0], [u0, 1.0], [u1, 1.0], [u1, 0.0]]
        all_uv = np.tile(quad_uv.reshape(-1, 2), (n_fp, 1))
        uv_layer.data.foreach_set("uv", all_uv.ravel())

        fpmat = bpy.data.materials.new("uDALES_FlowParticlesMat")
        fpmat.use_nodes = True
        nt = fpmat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        mix_sh = nt.nodes.new("ShaderNodeMixShader")
        transp = nt.nodes.new("ShaderNodeBsdfTransparent")
        emit = nt.nodes.new("ShaderNodeEmission")

        sp_n = nt.nodes.new("ShaderNodeAttribute")
        sp_n.attribute_name = "speed"
        if fpcfg.get("speed_colormap"):
            sp_ramp = nt.nodes.new("ShaderNodeValToRGB")
            _set_color_ramp(sp_ramp, fpcfg["speed_colormap"])
            nt.links.new(sp_n.outputs["Fac"], sp_ramp.inputs["Fac"])
            nt.links.new(sp_ramp.outputs["Color"], emit.inputs["Color"])
            emit.inputs["Strength"].default_value = fp_emit_str
        else:
            # Strictly monochrome white: encode local speed purely via brightness (0.45 -> 2.4 x base)
            emit.inputs["Color"].default_value = fp_color
            sp_bright = nt.nodes.new("ShaderNodeMapRange")
            sp_bright.clamp = True
            sp_bright.inputs["From Min"].default_value = 0.0
            sp_bright.inputs["From Max"].default_value = 1.0
            sp_bright.inputs["To Min"].default_value = fp_b_min * fp_emit_str
            sp_bright.inputs["To Max"].default_value = fp_b_max * fp_emit_str
            nt.links.new(sp_n.outputs["Fac"], sp_bright.inputs["Value"])
            nt.links.new(sp_bright.outputs["Result"], emit.inputs["Strength"])

        uv_n = nt.nodes.new("ShaderNodeUVMap")
        uv_n.uv_map = "UVMap_Trail"
        sep_uv = nt.nodes.new("ShaderNodeSeparateXYZ")
        nt.links.new(uv_n.outputs["UV"], sep_uv.inputs["Vector"])

        # Smooth head-to-tail alpha ramp: 0.0 at tail (u=0) -> max_alpha at bright head (u=1)
        u_pow = nt.nodes.new("ShaderNodeMath")
        u_pow.operation = "POWER"
        u_pow.use_clamp = True
        u_pow.inputs[1].default_value = 1.05
        nt.links.new(sep_uv.outputs["X"], u_pow.inputs[0])

        u_alpha = nt.nodes.new("ShaderNodeMath")
        u_alpha.operation = "MULTIPLY"
        u_alpha.inputs[1].default_value = fp_max_alpha
        nt.links.new(u_pow.outputs["Value"], u_alpha.inputs[0])

        # Soft cross-ribbon anti-aliased edge profile: 1 - |2v - 1|^3
        v_map = nt.nodes.new("ShaderNodeMapRange")
        v_map.inputs["From Min"].default_value = 0.0
        v_map.inputs["From Max"].default_value = 1.0
        v_map.inputs["To Min"].default_value = -1.0
        v_map.inputs["To Max"].default_value = 1.0
        nt.links.new(sep_uv.outputs["Y"], v_map.inputs["Value"])
        v_abs = nt.nodes.new("ShaderNodeMath"); v_abs.operation = "ABSOLUTE"
        nt.links.new(v_map.outputs["Result"], v_abs.inputs[0])
        v_p3 = nt.nodes.new("ShaderNodeMath"); v_p3.operation = "POWER"
        v_p3.inputs[1].default_value = 3.0
        nt.links.new(v_abs.outputs["Value"], v_p3.inputs[0])
        v_edge = nt.nodes.new("ShaderNodeMath"); v_edge.operation = "SUBTRACT"; v_edge.use_clamp = True
        v_edge.inputs[0].default_value = 1.0
        nt.links.new(v_p3.outputs["Value"], v_edge.inputs[1])

        trail_a = nt.nodes.new("ShaderNodeMath"); trail_a.operation = "MULTIPLY"
        nt.links.new(u_alpha.outputs["Value"], trail_a.inputs[0])
        nt.links.new(v_edge.outputs["Value"], trail_a.inputs[1])

        fp_opacity_node = nt.nodes.new("ShaderNodeValue")
        fp_opacity_node.name = "udblend_flow_particles_opacity"
        fp_opacity_node.outputs[0].default_value = float(fpcfg.get("opacity", 1.0))

        final_a = nt.nodes.new("ShaderNodeMath"); final_a.operation = "MULTIPLY"; final_a.use_clamp = True
        nt.links.new(trail_a.outputs["Value"], final_a.inputs[0])
        nt.links.new(fp_opacity_node.outputs[0], final_a.inputs[1])

        nt.links.new(final_a.outputs["Value"], mix_sh.inputs["Fac"])
        nt.links.new(transp.outputs["BSDF"], mix_sh.inputs[1])
        nt.links.new(emit.outputs["Emission"], mix_sh.inputs[2])
        nt.links.new(mix_sh.outputs["Shader"], out.inputs["Surface"])
        fpmesh.materials.append(fpmat)

        fpobj = bpy.data.objects.new("uDALES_FlowParticles", fpmesh)
        fpobj.visible_shadow = False
        fpobj.visible_diffuse = False
        fpobj.visible_glossy = False
        fpobj.visible_transmission = False
        fpobj.visible_volume_scatter = False
        scene.collection.objects.link(fpobj)

    # 3. Rake-seeded smooth monochrome-white flat twisting bands (NOT round tubes!)
    fr_opacity_node = None
    frcfg = cfg.get("flow_ribbons", {})
    fr_width = float(frcfg.get("width", 0.95))
    fr_width_min = float(frcfg.get("width_min", 0.45))
    fr_tail_w = float(frcfg.get("tail_width", 0.05))
    fr_alpha = float(frcfg.get("alpha", 0.78))
    fr_emit_str = float(frcfg.get("emission_strength", 4.2))
    fr_b_min = float(frcfg.get("speed_brightness_min", 0.42))
    fr_b_max = float(frcfg.get("speed_brightness_max", 2.15))
    fr_color = tuple(float(c) for c in frcfg.get("color", [0.99, 0.995, 1.0, 1.0]))
    fr_back_color = tuple(float(c) for c in frcfg.get("back_color", [0.64, 0.67, 0.72, 1.0]))
    fr_edge_color = tuple(float(c) for c in frcfg.get("edge_color", [0.76, 0.78, 0.81, 1.0]))
    if has_fr:
        rd = np.load(fr_npz)
        pos0 = rd["pos"][0].astype(np.float32)       # (M, K, 3)
        bn0 = rd["binorm"][0].astype(np.float32)     # (M, K, 3)
        rsp_arr0 = rd["speeds"][0].astype(np.float32) if "speeds" in rd else None
        ral_arr0 = rd["alpha"][0].astype(np.float32) if "alpha" in rd else None
        n_fr, k_fr, _ = pos0.shape
        co_r0 = _compute_flow_ribbon_verts(
            pos0, bn0, width=fr_width, tail_width=fr_tail_w,
            width_min=fr_width_min, speeds_f=rsp_arr0, alpha_f=ral_arr0,
        )

        faces_fr = []
        for ri in range(n_fr):
            base_v = ri * (2 * k_fr)
            for j in range(k_fr - 1):
                a = base_v + 2 * j
                b = base_v + 2 * j + 1
                c = base_v + 2 * (j + 1) + 1
                d = base_v + 2 * (j + 1)
                faces_fr.append((a, b, c, d))

        frmesh = bpy.data.meshes.new("uDALES_FlowRibbonsMesh")
        frmesh.from_pydata(co_r0.reshape(-1, 3).tolist(), [], faces_fr)
        frmesh.polygons.foreach_set("use_smooth", [True] * len(frmesh.polygons))
        frmesh.update()

        fr_spd_attr = frmesh.attributes.new(name="speed", type="FLOAT", domain="POINT")
        if rsp_arr0 is not None:
            rsp0 = np.repeat(rsp_arr0, 2, axis=1).ravel()
        else:
            rsp0 = np.full(n_fr * 2 * k_fr, 0.5, dtype=np.float32)
        fr_spd_attr.data.foreach_set("value", rsp0)

        fr_al_attr = frmesh.attributes.new(name="ribbon_alpha", type="FLOAT", domain="POINT")
        if ral_arr0 is not None:
            ral0 = np.repeat(ral_arr0, 2, axis=1).ravel()
        else:
            ral0 = np.ones(n_fr * 2 * k_fr, dtype=np.float32)
        fr_al_attr.data.foreach_set("value", ral0)

        uv_r = frmesh.uv_layers.new(name="UVMap_Ribbon")
        u_steps_r = np.linspace(0.0, 1.0, k_fr, dtype=np.float32)
        quad_uv_r = np.empty((k_fr - 1, 4, 2), dtype=np.float32)
        for j in range(k_fr - 1):
            u0, u1 = u_steps_r[j], u_steps_r[j + 1]
            quad_uv_r[j] = [[u0, 0.0], [u0, 1.0], [u1, 1.0], [u1, 0.0]]
        uv_r.data.foreach_set("uv", np.tile(quad_uv_r.reshape(-1, 2), (n_fr, 1)).ravel())

        frmat = bpy.data.materials.new("uDALES_FlowRibbonsMat")
        frmat.use_nodes = True
        nt = frmat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        mix_sh = nt.nodes.new("ShaderNodeMixShader")
        transp = nt.nodes.new("ShaderNodeBsdfTransparent")
        bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
        bsdf.inputs["Roughness"].default_value = float(frcfg.get("roughness", 0.28))
        if "Specular IOR Level" in bsdf.inputs:
            bsdf.inputs["Specular IOR Level"].default_value = 0.48

        uv_n = nt.nodes.new("ShaderNodeUVMap")
        uv_n.uv_map = "UVMap_Ribbon"
        sep = nt.nodes.new("ShaderNodeSeparateXYZ")
        nt.links.new(uv_n.outputs["UV"], sep.inputs["Vector"])

        # Cross-ribbon abs_v = |2v - 1| in [0..1]
        v_sym = nt.nodes.new("ShaderNodeMapRange")
        v_sym.inputs["From Min"].default_value = 0.0; v_sym.inputs["From Max"].default_value = 1.0
        v_sym.inputs["To Min"].default_value = -1.0; v_sym.inputs["To Max"].default_value = 1.0
        nt.links.new(sep.outputs["Y"], v_sym.inputs["Value"])
        abs_v = nt.nodes.new("ShaderNodeMath"); abs_v.operation = "ABSOLUTE"
        nt.links.new(v_sym.outputs["Result"], abs_v.inputs[0])

        # Crisp flat architectural band cross-section (flat across 88% width, anti-aliased edge over 0.88..1.0!)
        flat_edge = nt.nodes.new("ShaderNodeMapRange")
        flat_edge.clamp = True; flat_edge.interpolation_type = "SMOOTHSTEP"
        flat_edge.inputs["From Min"].default_value = 0.86; flat_edge.inputs["From Max"].default_value = 1.0
        flat_edge.inputs["To Min"].default_value = 1.0; flat_edge.inputs["To Max"].default_value = 0.0
        nt.links.new(abs_v.outputs["Value"], flat_edge.inputs["Value"])

        # Subtle architectural selvedge border along 0.80..0.94 to accentuate twist geometry
        e_up = nt.nodes.new("ShaderNodeMapRange")
        e_up.clamp = True; e_up.interpolation_type = "SMOOTHSTEP"
        e_up.inputs["From Min"].default_value = 0.78; e_up.inputs["From Max"].default_value = 0.88
        nt.links.new(abs_v.outputs["Value"], e_up.inputs["Value"])
        edge_band = nt.nodes.new("ShaderNodeMath"); edge_band.operation = "MULTIPLY"
        nt.links.new(e_up.outputs["Result"], edge_band.inputs[0])
        nt.links.new(flat_edge.outputs["Result"], edge_band.inputs[1])

        # Front/Back flat-band twist shading contrast (lit top face vs cool-shaded underside!)
        geom_r = nt.nodes.new("ShaderNodeNewGeometry")
        sp_rn = nt.nodes.new("ShaderNodeAttribute")
        sp_rn.attribute_name = "speed"

        if frcfg.get("speed_colormap"):
            sp_rr = nt.nodes.new("ShaderNodeValToRGB")
            _set_color_ramp(sp_rr, frcfg["speed_colormap"])
            nt.links.new(sp_rn.outputs["Fac"], sp_rr.inputs["Fac"])
            col_out = sp_rr.outputs["Color"]
            em_str_out = None
        else:
            # Strictly MONOCHROME WHITE: front = luminous sunlit white, underside = cool shaded neutral grey
            face_mix = nt.nodes.new("ShaderNodeMix")
            face_mix.data_type = "RGBA"
            face_mix.inputs["A"].default_value = fr_color
            face_mix.inputs["B"].default_value = fr_back_color
            nt.links.new(geom_r.outputs["Backfacing"], face_mix.inputs["Factor"])

            c_mix = nt.nodes.new("ShaderNodeMix")
            c_mix.data_type = "RGBA"
            c_mix.inputs["B"].default_value = fr_edge_color
            nt.links.new(edge_band.outputs["Value"], c_mix.inputs["Factor"])
            nt.links.new(face_mix.outputs["Result"], c_mix.inputs["A"])
            col_out = c_mix.outputs["Result"]

            # Speed-encoded monochrome brightness (dim in wakes -> bright in fast gap jets),
            # attenuated on underside (0.38x) so 3D helical twist reads immediately!
            sp_em = nt.nodes.new("ShaderNodeMapRange")
            sp_em.clamp = True
            sp_em.inputs["From Min"].default_value = 0.0
            sp_em.inputs["From Max"].default_value = 1.0
            sp_em.inputs["To Min"].default_value = fr_b_min * fr_emit_str
            sp_em.inputs["To Max"].default_value = fr_b_max * fr_emit_str
            nt.links.new(sp_rn.outputs["Fac"], sp_em.inputs["Value"])

            bf_scale = nt.nodes.new("ShaderNodeMapRange")
            bf_scale.clamp = True
            bf_scale.inputs["From Min"].default_value = 0.0
            bf_scale.inputs["From Max"].default_value = 1.0
            bf_scale.inputs["To Min"].default_value = 1.0
            bf_scale.inputs["To Max"].default_value = 0.36
            nt.links.new(geom_r.outputs["Backfacing"], bf_scale.inputs["Value"])

            em_mod = nt.nodes.new("ShaderNodeMath"); em_mod.operation = "MULTIPLY"
            nt.links.new(sp_em.outputs["Result"], em_mod.inputs[0])
            nt.links.new(bf_scale.outputs["Result"], em_mod.inputs[1])
            em_str_out = em_mod.outputs["Value"]

        nt.links.new(col_out, bsdf.inputs["Base Color"])
        if "Emission Color" in bsdf.inputs and "Emission Strength" in bsdf.inputs:
            nt.links.new(col_out, bsdf.inputs["Emission Color"])
            if em_str_out is not None:
                nt.links.new(em_str_out, bsdf.inputs["Emission Strength"])
            else:
                bsdf.inputs["Emission Strength"].default_value = fr_emit_str

        # Alpha = fr_alpha * flat_edge * ribbon_alpha (smooth head/tail & lifecycle fade) * global_opacity
        ra_attr = nt.nodes.new("ShaderNodeAttribute")
        ra_attr.attribute_name = "ribbon_alpha"
        a_body = nt.nodes.new("ShaderNodeMath"); a_body.operation = "MULTIPLY"
        a_body.inputs[1].default_value = fr_alpha
        nt.links.new(flat_edge.outputs["Result"], a_body.inputs[0])
        a_life = nt.nodes.new("ShaderNodeMath"); a_life.operation = "MULTIPLY"
        nt.links.new(a_body.outputs["Value"], a_life.inputs[0])
        nt.links.new(ra_attr.outputs["Fac"], a_life.inputs[1])

        fr_opacity_node = nt.nodes.new("ShaderNodeValue")
        fr_opacity_node.name = "udblend_flow_ribbons_opacity"
        fr_opacity_node.outputs[0].default_value = float(frcfg.get("opacity", 1.0))

        fr_fin_a = nt.nodes.new("ShaderNodeMath"); fr_fin_a.operation = "MULTIPLY"; fr_fin_a.use_clamp = True
        nt.links.new(a_life.outputs["Value"], fr_fin_a.inputs[0])
        nt.links.new(fr_opacity_node.outputs[0], fr_fin_a.inputs[1])

        nt.links.new(fr_fin_a.outputs["Value"], mix_sh.inputs["Fac"])
        nt.links.new(transp.outputs["BSDF"], mix_sh.inputs[1])
        nt.links.new(bsdf.outputs["BSDF"], mix_sh.inputs[2])
        nt.links.new(mix_sh.outputs["Shader"], out.inputs["Surface"])
        frmesh.materials.append(frmat)

        frobj = bpy.data.objects.new("uDALES_FlowRibbons", frmesh)
        frobj.visible_shadow = False
        frobj.visible_diffuse = False
        frobj.visible_glossy = False
        frobj.visible_volume_scatter = False
        scene.collection.objects.link(frobj)

    # 4. Dedicated Q-Criterion translucent glassy/frosted-white vortex isosurfaces ("Inside the turbulence")
    q_opacity_node = None
    qcfg = cfg.get("q_criterion", {})
    q_base_alpha = float(qcfg.get("base_alpha", 0.24))
    q_rim_alpha = float(qcfg.get("rim_alpha", 0.44))
    q_emit_str = float(qcfg.get("emission_strength", 1.2))
    if has_q:
        qmesh = bpy.data.meshes.new("uDALES_QCriterionMesh")
        qmat = bpy.data.materials.new("uDALES_QCriterionMat")
        qmat.use_nodes = True
        nt = qmat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        mix_sh = nt.nodes.new("ShaderNodeMixShader")
        transp = nt.nodes.new("ShaderNodeBsdfTransparent")
        bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
        bsdf.inputs["Roughness"].default_value = float(qcfg.get("roughness", 0.16))
        bsdf.inputs["IOR"].default_value = float(qcfg.get("ior", 1.22))
        if "Specular IOR Level" in bsdf.inputs:
            bsdf.inputs["Specular IOR Level"].default_value = 0.72
        if "Coat Weight" in bsdf.inputs:
            bsdf.inputs["Coat Weight"].default_value = 0.45
            bsdf.inputs["Coat Roughness"].default_value = 0.08

        # Subtle cool-white to pale-ice-blue height/speed tint
        q_attr = nt.nodes.new("ShaderNodeAttribute")
        q_attr.attribute_name = "q_scalar"
        q_ramp = nt.nodes.new("ShaderNodeValToRGB")
        default_q_stops = [
            [0.0, 0.94, 0.98, 1.0, 1.0],
            [0.55, 0.84, 0.94, 0.99, 1.0],
            [1.0, 0.68, 0.86, 0.96, 1.0],
        ]
        _set_color_ramp(q_ramp, qcfg.get("colormap", default_q_stops))
        nt.links.new(q_attr.outputs["Fac"], q_ramp.inputs["Fac"])
        nt.links.new(q_ramp.outputs["Color"], bsdf.inputs["Base Color"])

        # Delicate Fresnel glassy rim (transparent core -> crisp luminous spun-glass edges!)
        lw = nt.nodes.new("ShaderNodeLayerWeight")
        lw.inputs["Blend"].default_value = 0.35
        rim_pow = nt.nodes.new("ShaderNodeMath"); rim_pow.operation = "POWER"
        rim_pow.inputs[1].default_value = 1.65
        nt.links.new(lw.outputs["Facing"], rim_pow.inputs[0])

        rim_a = nt.nodes.new("ShaderNodeMath"); rim_a.operation = "MULTIPLY"
        rim_a.inputs[1].default_value = q_rim_alpha
        nt.links.new(rim_pow.outputs["Value"], rim_a.inputs[0])
        tot_a = nt.nodes.new("ShaderNodeMath"); tot_a.operation = "ADD"; tot_a.use_clamp = True
        tot_a.inputs[0].default_value = q_base_alpha
        nt.links.new(rim_a.outputs["Value"], tot_a.inputs[1])

        if "Emission Color" in bsdf.inputs and "Emission Strength" in bsdf.inputs:
            nt.links.new(q_ramp.outputs["Color"], bsdf.inputs["Emission Color"])
            em_rim = nt.nodes.new("ShaderNodeMath"); em_rim.operation = "MULTIPLY_ADD"
            em_rim.inputs[1].default_value = 1.35 * q_emit_str
            em_rim.inputs[2].default_value = 0.45 * q_emit_str
            nt.links.new(rim_pow.outputs["Value"], em_rim.inputs[0])
            nt.links.new(em_rim.outputs["Value"], bsdf.inputs["Emission Strength"])

        q_opacity_node = nt.nodes.new("ShaderNodeValue")
        q_opacity_node.name = "udblend_q_iso_opacity"
        q_opacity_node.outputs[0].default_value = float(qcfg.get("opacity", 0.0))

        q_fin_a = nt.nodes.new("ShaderNodeMath"); q_fin_a.operation = "MULTIPLY"; q_fin_a.use_clamp = True
        nt.links.new(tot_a.outputs["Value"], q_fin_a.inputs[0])
        nt.links.new(q_opacity_node.outputs[0], q_fin_a.inputs[1])

        nt.links.new(q_fin_a.outputs["Value"], mix_sh.inputs["Fac"])
        nt.links.new(transp.outputs["BSDF"], mix_sh.inputs[1])
        nt.links.new(bsdf.outputs["BSDF"], mix_sh.inputs[2])
        nt.links.new(mix_sh.outputs["Shader"], out.inputs["Surface"])
        qmesh.materials.append(qmat)

        qobj = bpy.data.objects.new("uDALES_QCriterion", qmesh)
        qobj.visible_shadow = False
        qobj.visible_diffuse = False
        qobj.visible_glossy = False
        qobj.visible_volume_scatter = False
        qobj.hide_render = True
        scene.collection.objects.link(qobj)

    # 5. Embed & register frame_change_post driver inside the .blend (post-F-curve evaluation -> exact opacity!)
    sand_max_f = int(cfg.get("timeline", {}).get("sand_max_frame", 165))
    fp_frame_offset = int(cfg.get("timeline", {}).get("flow_particles_frame_offset", cfg.get("timeline", {}).get("smoke_frame_offset", 0)))
    fr_frame_offset = int(cfg.get("timeline", {}).get("flow_ribbons_frame_offset", fp_frame_offset))
    q_frame_offset = int(cfg.get("timeline", {}).get("q_criterion_frame_offset", 0))
    driver_src = f"""from pathlib import Path
import bpy
import numpy as np

_CP_PATH = {str(cp_npy)!r} if {has_cp!r} else None
_SAND_PATH = {str(sand_npz)!r} if {has_sand!r} else None
_FP_PATH = {str(fp_npz)!r} if {has_fp!r} else None
_FR_PATH = {str(fr_npz)!r} if {has_fr!r} else None
_Q_DIR = {str(q_dir)!r} if {has_q!r} else None
_SAND_MAX_FRAME = {sand_max_f!r}
_SAND_HW = {sand_hw!r}
_FP_OFFSET = {fp_frame_offset!r}
_FP_HEAD_W = {fp_head_w!r}
_FP_HEAD_W_MIN = {fp_head_w_min!r}
_FP_TAIL_W = {fp_tail_w!r}
_FR_OFFSET = {fr_frame_offset!r}
_FR_WIDTH = {fr_width!r}
_FR_WIDTH_MIN = {fr_width_min!r}
_FR_TAIL_W = {fr_tail_w!r}
_Q_OFFSET = {q_frame_offset!r}
_CP_MMAP = None
_SAND_DATA = None
_FP_DATA = None
_FP_SPEEDS = None
_FR_POS = None
_FR_BN = None
_FR_SPEEDS = None
_FR_ALPHA = None
_LAST_FRAME = None
_LAST_Q_FRAME = None

def _ensure_loaded():
    global _CP_MMAP, _SAND_DATA, _FP_DATA, _FP_SPEEDS, _FR_POS, _FR_BN, _FR_SPEEDS, _FR_ALPHA
    if _CP_PATH and _CP_MMAP is None:
        _CP_MMAP = np.load(_CP_PATH, mmap_mode='r')
    if _SAND_PATH and _SAND_DATA is None:
        d = np.load(_SAND_PATH)
        _SAND_DATA = (d['heads'].astype(np.float32), d['tails'].astype(np.float32))
    if _FP_PATH and _FP_DATA is None:
        d = np.load(_FP_PATH)
        _FP_DATA = d['trails']
        _FP_SPEEDS = d['speeds'] if 'speeds' in d else None
    if _FR_PATH and _FR_POS is None:
        d = np.load(_FR_PATH)
        _FR_POS = d['pos']
        _FR_BN = d['binorm']
        _FR_SPEEDS = d['speeds'] if 'speeds' in d else None
        _FR_ALPHA = d['alpha'] if 'alpha' in d else None

def udales_update_flow_vis(scene, depsgraph=None):
    global _LAST_FRAME, _LAST_Q_FRAME
    f = int(scene.frame_current)
    if f == _LAST_FRAME:
        return
    _LAST_FRAME = f
    _ensure_loaded()
    if _CP_MMAP is not None:
        bld = bpy.data.objects.get('uDALES_Buildings')
        need_cp = True
        bmat = bpy.data.materials.get('uDALES_Buildings')
        if bmat and bmat.use_nodes:
            pnode = bmat.node_tree.nodes.get('udblend_pressure_mix')
            if pnode is not None and float(pnode.outputs[0].default_value) < 1e-4:
                need_cp = False
        if need_cp and bld is not None and bld.data is not None:
            att = bld.data.attributes.get('pressure_norm_smooth')
            if att is not None:
                idx = max(0, min(len(_CP_MMAP) - 1, f - 1))
                vals = (_CP_MMAP[idx].astype(np.float32) * (1.0 / 255.0))
                if len(vals) == len(att.data):
                    att.data.foreach_set('value', vals)
                    bld.data.update()
                    bld.data.update_tag()
                    bld.update_tag(refresh={{'DATA'}})
    if _SAND_DATA is not None and (_SAND_MAX_FRAME <= 0 or f <= _SAND_MAX_FRAME):
        sobj = bpy.data.objects.get('uDALES_BlowingSand')
        if sobj is not None and sobj.data is not None:
            heads_all, tails_all = _SAND_DATA
            idx = max(0, min(len(heads_all) - 1, f - 1))
            h = heads_all[idx]
            t = tails_all[idx]
            hw = np.where(h[:, 2] >= 0.0, _SAND_HW, 0.0).astype(np.float32)
            n_p = len(h)
            co = np.empty((n_p, 4, 3), dtype=np.float32)
            co[:, 0, :] = t; co[:, 0, 2] -= hw
            co[:, 1, :] = t; co[:, 1, 2] += hw
            co[:, 2, :] = h; co[:, 2, 2] += hw
            co[:, 3, :] = h; co[:, 3, 2] -= hw
            sobj.data.vertices.foreach_set('co', co.ravel())
            sobj.data.update()
            sobj.data.update_tag()
            sobj.update_tag(refresh={{'DATA'}})
    if _FP_DATA is not None:
        fpobj = bpy.data.objects.get('uDALES_FlowParticles')
        fpmat = bpy.data.materials.get('uDALES_FlowParticlesMat')
        need_fp = True
        if fpmat and fpmat.use_nodes:
            opn = fpmat.node_tree.nodes.get('udblend_flow_particles_opacity')
            if opn is not None and float(opn.outputs[0].default_value) < 1e-4:
                need_fp = False
        if fpobj is not None:
            fpobj.hide_render = (not need_fp)
        if need_fp and fpobj is not None and fpobj.data is not None:
            idx = max(0, min(len(_FP_DATA) - 1, f - 1 + _FP_OFFSET))
            tr = _FP_DATA[idx].astype(np.float32)
            N, K, _ = tr.shape
            tang = np.empty_like(tr)
            tang[:, 0, :] = tr[:, 1, :] - tr[:, 0, :]
            tang[:, -1, :] = tr[:, -1, :] - tr[:, -2, :]
            if K > 2:
                tang[:, 1:-1, :] = tr[:, 2:, :] - tr[:, :-2, :]
            tlen = np.hypot(tang[:, :, 0], tang[:, :, 1])
            nx = np.where(tlen > 1e-4, -tang[:, :, 1] / np.maximum(tlen, 1e-4), 0.0)
            ny = np.where(tlen > 1e-4, tang[:, :, 0] / np.maximum(tlen, 1e-4), 1.0)
            seg_d = np.linalg.norm(tr[:, 1:, :] - tr[:, :-1, :], axis=-1)
            valid = (seg_d.sum(axis=1) > 0.15).astype(np.float32)[:, None]
            u_frac = np.linspace(0.0, 1.0, K, dtype=np.float32)[None, :]
            if _FP_SPEEDS is not None:
                sp_f = np.clip(_FP_SPEEDS[idx].astype(np.float32), 0.0, 1.0)
                hw_loc = _FP_HEAD_W_MIN + (_FP_HEAD_W - _FP_HEAD_W_MIN) * sp_f
            else:
                sp_f = None
                hw_loc = _FP_HEAD_W
            hw = 0.5 * (_FP_TAIL_W + (hw_loc - _FP_TAIL_W) * (u_frac ** 1.10)) * valid
            co = np.empty((N, 2 * K, 3), dtype=np.float32)
            co[:, 0::2, 0] = tr[:, :, 0] - nx * hw
            co[:, 0::2, 1] = tr[:, :, 1] - ny * hw
            co[:, 0::2, 2] = tr[:, :, 2]
            co[:, 1::2, 0] = tr[:, :, 0] + nx * hw
            co[:, 1::2, 1] = tr[:, :, 1] + ny * hw
            co[:, 1::2, 2] = tr[:, :, 2]
            fpobj.data.vertices.foreach_set('co', co.ravel())
            if sp_f is not None:
                att_s = fpobj.data.attributes.get('speed')
                if att_s is not None:
                    sp = np.repeat(sp_f, 2, axis=1).ravel()
                    att_s.data.foreach_set('value', sp)
            fpobj.data.update()
            fpobj.data.update_tag()
            fpobj.update_tag(refresh={{'DATA'}})
    if _FR_POS is not None:
        frobj = bpy.data.objects.get('uDALES_FlowRibbons')
        frmat = bpy.data.materials.get('uDALES_FlowRibbonsMat')
        need_fr = True
        if frmat and frmat.use_nodes:
            opn = frmat.node_tree.nodes.get('udblend_flow_ribbons_opacity')
            if opn is not None and float(opn.outputs[0].default_value) < 1e-4:
                need_fr = False
        if frobj is not None:
            frobj.hide_render = (not need_fr)
        if need_fr and frobj is not None and frobj.data is not None:
            idx = max(0, min(len(_FR_POS) - 1, f - 1 + _FR_OFFSET))
            pos = _FR_POS[idx].astype(np.float32)
            bn = _FR_BN[idx].astype(np.float32)
            M, K, _ = pos.shape
            u = np.linspace(0.0, 1.0, K, dtype=np.float32)
            tin = 0.5 * (1.0 - np.cos(np.pi * np.minimum(u / 0.16, 1.0)))
            tout = 0.5 * (1.0 - np.cos(np.pi * np.minimum((1.0 - u) / 0.20, 1.0)))
            end_t = (tin * tout)[None, :]
            if _FR_SPEEDS is not None:
                sp_r = np.clip(_FR_SPEEDS[idx].astype(np.float32), 0.0, 1.0)
                w_spd = _FR_WIDTH_MIN + (_FR_WIDTH - _FR_WIDTH_MIN) * sp_r
            else:
                sp_r = None
                w_spd = np.full((M, K), _FR_WIDTH, dtype=np.float32)
            hw = 0.5 * (_FR_TAIL_W + (w_spd - _FR_TAIL_W) * end_t)
            if _FR_ALPHA is not None:
                al_r = _FR_ALPHA[idx].astype(np.float32)
                hw = hw * np.where(al_r > 0.005, 1.0, 0.0).astype(np.float32)
            else:
                al_r = None
            off = bn * hw[:, :, None]
            co = np.empty((M, 2 * K, 3), dtype=np.float32)
            co[:, 0::2, :] = pos - off
            co[:, 1::2, :] = pos + off
            frobj.data.vertices.foreach_set('co', co.ravel())
            if sp_r is not None:
                att_s = frobj.data.attributes.get('speed')
                if att_s is not None:
                    sp = np.repeat(sp_r, 2, axis=1).ravel()
                    att_s.data.foreach_set('value', sp)
            if al_r is not None:
                att_a = frobj.data.attributes.get('ribbon_alpha')
                if att_a is not None:
                    al = np.repeat(al_r, 2, axis=1).ravel()
                    att_a.data.foreach_set('value', al)
            frobj.data.update()
            frobj.data.update_tag()
            frobj.update_tag(refresh={{'DATA'}})
    if _Q_DIR is not None:
        qobj = bpy.data.objects.get('uDALES_QCriterion')
        qmat = bpy.data.materials.get('uDALES_QCriterionMat')
        need_q = True
        if qmat and qmat.use_nodes:
            opn = qmat.node_tree.nodes.get('udblend_q_iso_opacity')
            if opn is not None and float(opn.outputs[0].default_value) < 1e-4:
                need_q = False
        q_f = f + _Q_OFFSET
        q_file = Path(_Q_DIR) / f'q_{{q_f:04d}}.npz'
        if not need_q or not q_file.is_file():
            if qobj is not None:
                qobj.hide_render = True
        elif qobj is not None and qobj.data is not None:
            qobj.hide_render = False
            if _LAST_Q_FRAME != q_f:
                _LAST_Q_FRAME = q_f
                qd = np.load(q_file)
                verts = qd['verts'].astype(np.float32)
                faces = qd['faces'].astype(np.int32)
                scalar = qd['scalar'].astype(np.float32) if 'scalar' in qd else None
                qm = qobj.data
                qm.clear_geometry()
                if len(verts) > 0 and len(faces) > 0:
                    qm.from_pydata(verts.tolist(), [], faces.tolist())
                    qm.polygons.foreach_set('use_smooth', [True] * len(qm.polygons))
                    if scalar is not None and len(scalar) == len(qm.vertices):
                        att_q = qm.attributes.get('q_scalar') or qm.attributes.new(name='q_scalar', type='FLOAT', domain='POINT')
                        att_q.data.foreach_set('value', scalar)
                qm.update()
                qm.update_tag()
                qobj.update_tag(refresh={{'DATA'}})
    try:
        bpy.context.view_layer.update()
    except Exception:
        pass

def register():
    for hs in (bpy.app.handlers.frame_change_pre, bpy.app.handlers.frame_change_post):
        for h in list(hs):
            if getattr(h, '__name__', '') == 'udales_update_flow_vis':
                hs.remove(h)
    bpy.app.handlers.frame_change_post.append(udales_update_flow_vis)

register()
"""
    txt = bpy.data.texts.new("udales_flow_driver.py")
    txt.from_string(driver_src)
    txt.use_module = True
    ns: Dict[str, Any] = {}
    exec(compile(driver_src, "udales_flow_driver.py", "exec"), ns)
    return fp_opacity_node, fr_opacity_node, q_opacity_node


def _apply_timeline_keyframes(
    scene: Any,
    cfg: Dict[str, Any],
    smoke_dens_node: Optional[Any],
    pressure_mix_nodes: Sequence[Any],
    flow_particles_opacity_node: Optional[Any] = None,
    flow_ribbons_opacity_node: Optional[Any] = None,
    q_iso_opacity_node: Optional[Any] = None,
) -> None:
    tcfg = cfg.get("timeline", {})
    if "frame_start" in tcfg:
        scene.frame_start = int(tcfg["frame_start"])
    if "frame_end" in tcfg:
        scene.frame_end = int(tcfg["frame_end"])

    if smoke_dens_node is not None and "smoke_density_keyframes" in tcfg:
        for f, val in tcfg["smoke_density_keyframes"]:
            smoke_dens_node.outputs[0].default_value = float(val)
            smoke_dens_node.outputs[0].keyframe_insert(data_path="default_value", frame=int(f))

    if pressure_mix_nodes and "pressure_mix_keyframes" in tcfg:
        for pmix in pressure_mix_nodes:
            if pmix is None:
                continue
            for f, val in tcfg["pressure_mix_keyframes"]:
                pmix.outputs[0].default_value = float(val)
                pmix.outputs[0].keyframe_insert(data_path="default_value", frame=int(f))

    if flow_particles_opacity_node is not None and "flow_particles_opacity_keyframes" in tcfg:
        for f, val in tcfg["flow_particles_opacity_keyframes"]:
            flow_particles_opacity_node.outputs[0].default_value = float(val)
            flow_particles_opacity_node.outputs[0].keyframe_insert(data_path="default_value", frame=int(f))

    if flow_ribbons_opacity_node is not None and "flow_ribbons_opacity_keyframes" in tcfg:
        for f, val in tcfg["flow_ribbons_opacity_keyframes"]:
            flow_ribbons_opacity_node.outputs[0].default_value = float(val)
            flow_ribbons_opacity_node.outputs[0].keyframe_insert(data_path="default_value", frame=int(f))

    if q_iso_opacity_node is not None and "q_iso_opacity_keyframes" in tcfg:
        for f, val in tcfg["q_iso_opacity_keyframes"]:
            q_iso_opacity_node.outputs[0].default_value = float(val)
            q_iso_opacity_node.outputs[0].keyframe_insert(data_path="default_value", frame=int(f))


def main(argv: Optional[Sequence[str]] = None) -> int:
    import bpy

    args = _parse_args(argv)
    manifest_path = args.manifest.resolve()
    export_dir = manifest_path.parent
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    cfg = json.loads(args.config.resolve().read_text(encoding="utf-8"))
    if args.asset_dir is not None:
        cfg["asset_dir"] = str(args.asset_dir.resolve())

    # Apply named uDALES style preset (CLI --style or config["style"]) as defaults underneath cfg
    style_name = args.style or cfg.get("style")
    if style_name or args.colormap:
        # Load sibling styles.py directly so Blender's bundled Python does not
        # trigger udblend/__init__.py (which imports export deps like f90nml/netCDF4).
        import importlib.util

        _styles_path = Path(__file__).resolve().with_name("styles.py")
        _spec = importlib.util.spec_from_file_location("_udblend_styles", _styles_path)
        assert _spec is not None and _spec.loader is not None
        _styles_mod = importlib.util.module_from_spec(_spec)
        _spec.loader.exec_module(_styles_mod)

        if style_name:
            cfg = _styles_mod.apply_style_to_config(cfg, str(style_name), colormap=args.colormap)
        elif args.colormap:
            stops = _styles_mod.get_colormap(str(args.colormap))
            cfg.setdefault("pressure", {})
            cfg["pressure"]["colormap"] = stops
            cfg["pressure"]["ground_colormap"] = stops

    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene

    backend = _configure_cycles(scene, cfg, args.backend)
    if args.samples is not None:
        scene.cycles.samples = int(args.samples)
    if args.res is not None:
        w, h = args.res.lower().split("x")
        scene.render.resolution_x = int(w)
        scene.render.resolution_y = int(h)

    _build_world(scene, cfg)
    _bld, _gnd, pmix_nodes = _import_buildings_and_ground(scene, export_dir, manifest, cfg)
    n_trees = _populate_trees(scene, export_dir, manifest, cfg)
    _vol, dens_node = _import_smoke_volume(scene, export_dir, manifest, cfg)
    fp_opacity_node, fr_opacity_node, q_opacity_node = _setup_dynamic_flow_vis(scene, export_dir, manifest, cfg)
    _setup_cameras(scene, cfg, args.camera, manifest=manifest)
    _apply_timeline_keyframes(
        scene, cfg, dens_node, pmix_nodes, fp_opacity_node, fr_opacity_node, q_opacity_node
    )

    # Apply explicit CLI overrides (useful for contact sheets & lookdev stills)
    if args.smoke_density is not None and dens_node is not None:
        dens_node.outputs[0].default_value = float(args.smoke_density)
    if args.pressure_mix is not None:
        for pmix in pmix_nodes:
            if pmix is not None:
                pmix.outputs[0].default_value = float(args.pressure_mix)

    if args.out_blend is not None:
        args.out_blend.parent.mkdir(parents=True, exist_ok=True)
        if args.pack_resources:
            bpy.ops.file.pack_all()
        bpy.ops.wm.save_as_mainfile(filepath=str(args.out_blend.resolve()), compress=True)
        print(f"[udblend] Saved scene -> {args.out_blend} (trees={n_trees}, backend={backend})", flush=True)

    if args.render_still is not None and args.render_frames:
        args.render_still.parent.mkdir(parents=True, exist_ok=True)
        for tok in args.render_frames.split(","):
            tok = tok.strip()
            if not tok:
                continue
            fnum = int(tok)
            scene.frame_set(fnum)
            out_p = args.render_still.parent / f"{args.render_still.name}{fnum:04d}.png"
            scene.render.filepath = str(out_p.resolve())
            t0 = time.time()
            bpy.ops.render.render(write_still=True)
            dt = time.time() - t0
            print(
                f"[udblend] RENDER_STILL path={out_p} camera={args.camera} "
                f"frame={fnum} res={scene.render.resolution_x}x{scene.render.resolution_y} "
                f"samples={scene.cycles.samples} backend={backend} elapsed={dt:.2f}s",
                flush=True,
            )
    elif args.render_still is not None:
        args.render_still.parent.mkdir(parents=True, exist_ok=True)
        if args.frame is not None:
            scene.frame_set(int(args.frame))
        scene.render.filepath = str(args.render_still.resolve())
        t0 = time.time()
        bpy.ops.render.render(write_still=True)
        dt = time.time() - t0
        print(
            f"[udblend] RENDER_STILL path={args.render_still} camera={args.camera} "
            f"frame={scene.frame_current} res={scene.render.resolution_x}x{scene.render.resolution_y} "
            f"samples={scene.cycles.samples} backend={backend} elapsed={dt:.2f}s",
            flush=True,
        )

    if args.render_anim is not None:
        args.render_anim.parent.mkdir(parents=True, exist_ok=True)
        if args.frame_start is not None:
            scene.frame_start = int(args.frame_start)
        if args.frame_end is not None:
            scene.frame_end = int(args.frame_end)
        scene.render.filepath = str(args.render_anim.resolve())
        t0 = time.time()
        bpy.ops.render.render(animation=True)
        dt = time.time() - t0
        print(
            f"[udblend] RENDER_ANIM prefix={args.render_anim} "
            f"frames={scene.frame_start}..{scene.frame_end} elapsed={dt:.2f}s",
            flush=True,
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
