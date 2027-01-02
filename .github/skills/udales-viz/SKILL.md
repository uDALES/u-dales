---
name: udales-viz
description: Produce photoreal scientific visualisations, figures, and showcase films from uDALES LES simulations using the udblend Blender/Cycles pipeline, applying the calibrated uDALES house style, physics-honesty rules, and HPC GPU render-farm workflow.
---

# uDALES Visualisation & Blender Pipeline Skill

This skill encodes the end-to-end workflow, visual design grammar ("uDALES house style"), and HPC GPU render-farm lessons for turning uDALES LES outputs into publication-grade stills and animations via `tools/python/udblend/`.

## When to use

Use this skill whenever the user asks to:
- Visualise a uDALES simulation in Blender / Cycles (stills, animations, showcase reels, conference videos, social cuts, README loops).
- Export uDALES fields (`ins_field`, `ins_kslice`, `fac`, STL geometry, `veg.inp`) into OpenVDB volumes, surface/ground pressure or temperature maps, flow ribbons, tracer particles, or vegetation cues.
- Match or extend the uDALES house visual look (`udales-photoreal`, `udales-architectural`, `udales-dark`).

## Non-negotiable rules

1. **Physics honesty:** Every smoke plume, ribbon, tracer particle, pressure colour, temperature colour, foliage sway, blowing-sand gust, and sea roughness patch must come directly from uDALES LES output. Staging (chapter cross-fades, opening before source onset, short temporal sub-stepping between snapshots) is allowed; invented flow, sculpted smoke, or non-data colours are not.
2. **Licensed assets only:** Use CC0 / SIL OFL (or equivalent public-use) external textures, HDRIs, 3D plants, and fonts. Record every asset's source URL and licence in a `CREDITS.md` next to renders and copy into `docs/` when committing a public film.
3. **Never commit large binaries:** Keep simulation output, `.vdb` sequences, raw frames, encoded videos, downloaded assets, and packed `.blend` files out of Git (store large data in cluster scratch — e.g. `~/tmp/<name>` on HX1 or `$EPHEMERAL` on CX3 — and link into the project folder).
4. **Visually inspect stills before farming:** Never launch a multi-GPU 4K/1080p frame farm without first rendering and inspecting representative hero frames across every chapter.

## Proven 4-Stage Production Workflow

Always iterate coarse-first so creative/framing fixes cost minutes rather than GPU-hours:

1. **Coarse look-dev (`~1 m` grid):**
   - Build geometry with uniform `~0.5 m` building facets and `stl_ground = .false.` (ground data comes from the lowest `k = 1` slice).
   - Export with `udblend.export`, build the scene with `udblend.scene --style udales-photoreal`, and render a multi-frame contact sheet (`1080p`, `24–48 spp`).
2. **Coarse animatic (`~1 m` grid, low-res / `24 spp`):**
   - Lock camera paths, chapter timing, typography, and transitions on cheap fast renders (`960×540` / `540×960`).
   - Check animated wind motion (ribbons, particles, foliage) in a short clip before full rendering.
3. **Fine production simulation (e.g. `0.25 m` stretched-`z`):**
   - Run a **mandatory 2 s GPU test** first to measure exact VRAM, host RAM, step time, and `divmax` (`~1e-14`) before submitting a multi-hour spin-up.
   - Verify statistical stationarity (`TKE` and `u*` plateau in `stats_xyt.<expnr>.nc`) after `≥ 4` domain passes before starting output.
   - For real plume onset in a specific chapter, use a two-segment warm-start (`Seg 1`: `lscasrc = .false.`, `Seg 2`: `lscasrc = .true.`) rather than fading a pre-developed plume.
   - Confirm NetCDF output precision (`NF90_FLOAT`, 4 B/value) and estimate total storage against filesystem quota before setting dump intervals (`8 Hz` + `--substeps 3` → smooth `24 fps`).
4. **Hero verification → GPU render farm → Portable hand-over:**
   - Export fine run with `udblend.export --roof-mask --z-max <~1.5H>`.
   - Render and inspect `1080p` hero stills + **1 × 4K benchmark frame** to size PBS chunk walltimes accurately.
   - Fan out frame chunks across GPUs (respecting cluster GPU concurrency caps), composite typography cleanly as a swappable post-process layer, and save a `--pack-resources` `.blend` with laptop reopen instructions.

## Simulation Checklist for Visualisation Runs

- **Geometry:** Remesh building STL facets to uniform `~0.5 m` (no long vertical slivers; eliminates faceted shading triangles). Include the ground in the STL (`stl_ground = .true.`; `generate_udales_city.py --with-ground`): the ground is a facet surface with the neutral wall function (`iwallmom = 3`).
- **Vegetation:** Include tree crowns (not trunks) and hedges as porous canopy-drag regions in `veg.inp.<expnr>` so rendered foliage matches the flow obstacles.
- **Output streams (all `float32`):**
  - `fac.<expnr>.nc` at frame/substep rate (`dtfac = 0.125 s` for 8 Hz; works cleanly with the sub-second `dtfac` fix) for `~1.5 s` running-mean evolving surface `Cp` (or `Tfac` with SEB).
  - `ins_kslice` (`u, v, w, p`) over the lowest `~1.5 H` only (for ground `Cp`, wind ribbons, tracer particles, gust sand, sea gusts, and foliage sway — avoids storing full 3D velocity).
  - `ins_field` (`s1` only, and only during the smoke segment) for 3D sparse OpenVDB plumes.
- **Open scalar outflow:** In doubly periodic momentum setups (`BCxm = BCym = 1`, `luvolflowr/lvvolflowr = .true.`) with scalar outflow (`BCxs = BCys = 2`), verify `s1` exits cleanly without accumulating over the inflow edge.

## Quick Commands

```bash
# 1. Export a uDALES run to Blender-native assets + manifest.json
python -m udblend.export /path/to/case/957 \
    --expnr 957 \
    --out-dir /path/to/export/957_out \
    --substeps 3 \
    --cp-range 0.35 \
    --clip-min 0.005 \
    --scale-factor 0.22 \
    --z-max 40.0 \
    --roof-mask \
    --blender /path/to/blender

# 2. Build a scene using the calibrated uDALES photoreal house preset
blender -b -P tools/python/udblend/scene.py -- \
    --manifest /path/to/export/957_out/manifest.json \
    --config /path/to/config.json \
    --style udales-photoreal \
    --out-blend /path/to/scene.blend \
    --pack-resources

# 3. Run udblend unit tests (offline, no Blender/OpenVDB required)
python -m unittest discover -s tools/python/tests -p "test_udblend.py" -v
```

## References to consult

Read these before designing a new look, debugging visual artefacts, or setting up a GPU render farm:

- `references/visual-style-guide.md` — the uDALES house style (presets, palettes, chapter discipline, wind/smoke/pressure rules, failure-mode table).
- `references/hx1-blender-farm.md` — headless Blender 4.5 LTS on HX1 (OptiX, Mesa, module clashes, PBS chunking under the 12-GPU cap, FFmpeg 4K/1080p/WebP/`<5 MB` GIF recipes, portable `.blend` packing).
- `docs/udales-blender-pipeline.md` — user-facing CLI reference.
- `tools/python/udblend/styles.py` — programmatic look presets (`udales-photoreal`, `udales-architectural`, `udales-dark`) and CVD-safe colour ramps (`cp_coral_blue`, `temp_thermal`, `speed_mono_white`, `dark_glow_cp`).
- `tools/python/examples/blender_showcase/` — full reference showcase implementation (city generator, 30 s 4-chapter config builder, typography compositor).

## Self-update rule

When new visualisation techniques (e.g. SEB surface temperatures, `0.25 m` $Q$-criterion vortex tubes, multi-species chemistry plumes) or new cluster Blender setups are validated, append them to `references/visual-style-guide.md` or `references/hx1-blender-farm.md`.
