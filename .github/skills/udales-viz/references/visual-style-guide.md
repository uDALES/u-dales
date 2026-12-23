# uDALES Visual Style Guide

Distilled from six look-development iterations on the `0.25 m` uDALES showcase film. These rules are encoded numerically in `tools/python/udblend/styles.py` and should be treated as the baseline house look for uDALES films, talks, and publication visuals.

---

## 1. Named Look Presets (`--style`)

| Preset | Best For | Lighting & Material Baseline |
|---|---|---|
| `udales-photoreal` *(default house look)* | Showcase films, outreach, keynote hero reels | Golden-hour Nishita physical sky (`sun_elevation_deg = 18°`, `sun_rotation_deg = 140°`), `AgX - Medium High Contrast`, warm poured concrete (`[0.76, 0.72, 0.66]`, roughness `0.72`), real CC0 botanicals |
| `udales-architectural` | Paper figures, technical documentation, clean orthographic comparisons | Soft higher daylight (`32°`), `AgX - Base Contrast`, matte light plaster (`[0.86, 0.85, 0.83]`), restrained neutral-grey smoke |
| `udales-dark` | Dark-theme slides, conference posters on dark backgrounds | Dark slate sky/ground (`[0.015, 0.020, 0.032]`), `AgX - High Contrast`, rim-lit dark concrete silhouettes, glowing cyan/amber overlays |

---

## 2. Storytelling, Framing & Chapter Discipline

- **One physics layer per chapter:** Do not stack smoke, pressure colours, and flow ribbons simultaneously. Give each phenomenon its own clear beat (e.g. `Wind` → `Wind-induced pressure` → `Pollutant transport` → End card) with a single restrained bottom label matching the active layer.
- **Work without sound or colour bars:** Avoid matplotlib/ParaView axes and heavy legends. Convey scale and orientation through human-scale landmarks (trees, roads, shadows) and camera progression.
- **Pedestrian-to-orthographic dolly zoom:** Opening low (`~3–6 m`) with a normal lens (`~35 mm`) builds immediate physical intuition; a smooth analytical dolly zoom rising and lengthening to `~850 mm` (`~89.6°` pitch) transitions seamlessly into an orthographic scientific map view with zero jump cuts.
- **Swappable typography:** Composite chapter labels and end-card text in a separate post-process step (PIL/FFmpeg over raw PNG frames) so URLs, taglines, or translations can be changed in seconds without re-rendering Cycles. Place end-card text over clean water or open ground — never over buildings, and never dim the scene.
- **Aspect-ratio framing:** Give vertical `9:16` social cuts their own closer, taller camera path rather than cropping `16:9`.

---

## 3. Turbulent Wind Visualisation

- **Time-integrated RK4 pathlines/streaklines, never instantaneous streamlines:** Instantaneous streamlines jump and flicker frame-to-frame in turbulent LES. Integrate 3D paths with sub-stepped RK4 through time-interpolated `u, v, w` snapshots, with **finite lifetime and fading tails** so they read as clean moving strokes rather than a growing tangle.
- **Upwind rake seeding:** Seed 1–3 evenly spaced upwind rows at fixed heights so ribbons arrive roughly parallel, then visibly split around buildings, accelerate through street canyons, and break up in wakes (order → turbulence).
- **Flat twisting bands, strictly occluded by buildings:** Use flat ribbons (lit top vs cool-shaded underside) so shear/rotation reads in 3D. Enforce a 2D building signed-distance-field (SDF) wall-normal deflection/clipping pass so zero ribbon vertices ever pass through or draw on top of solid buildings.
- **Monochrome white palette (`speed_mono_white`):** Encode wind speed $|U|$ strictly via **width and brightness** (fast = thicker & brighter), **never hue**. Coloured wind streamlines (e.g. teal/cyan) collide with the negative end of diverging pressure/temperature maps and disappear over water.
- **Pedestrian-scale environmental cues (all LES-driven):**
  - Foliage/frond sway driven by local LES wind speed (`tree_wind.json`).
  - Sparse blowing-sand / dust streaks in the lowest `~1 m`, emitted only where local wind speed exceeds a gust threshold so gusts become visible on the ground.
  - Water-surface gust patches ("cat's paws") darkening/roughening flat water via a smooth ramp above threshold rather than fake geometric ocean waves.
- **$Q$-criterion guidance:** Avoid $Q$-criterion at `≥ 1 m` grid spacing (produces blobby "ice cube" artefacts). Only use $Q$-criterion at `≤ 0.25 m`, at a fairly high threshold for coherent roof-edge vortex tubes, and only for a dedicated brief beat.

---

## 4. Scalar Plumes (Smoke / Pollutants)

- **Pure sunlit white, thin and semi-transparent:** Buildings must always remain readable through the plume. Avoid brown/tan absorption tints (which read as dust storms).
- **Cycles volume stability rule:** Always keep `density_gamma = 1.0` and do **not** enable Blender's Mist compositor pass over heterogeneous OpenVDB volumes (both cause noisy speckle artefacts in Cycles). Use shader distance haze instead.
- **Footprint-based smooth roof-height masking (`--roof-mask`):** For overhead/oblique urban readability, mask scalar density to zero above each building's local roof height $z_{\text{roof}}(x, y)$ with a smooth `3–4 m` cosine fade underneath (no hard flat horizontal slice). Street-canyon dispersion stays vivid while building footprints/letterforms remain razor sharp.
- **Stretched-`z` sparse VDBs:** Resample stretched vertical grids onto uniform `dz` cropped at `z_max ≈ 1.5 H` and clip negligible values (`--clip-min 0.005`) to keep `0.25 m` sequences compact (`~0.4–0.5 GB` for 360 frames).

---

## 5. Surface & Ground Fields ($C_p$, Future SEB $T_{\text{fac}}$)

- **Short running mean (`~1.5 s`) of high-rate (`8 Hz`) snapshots:** Preserves real turbulent gust evolution without single-timestep flicker.
- **Shared fixed range across façades and ground:** Normalise pressure to $C_p = (p - \bar{p}) / (\tfrac{1}{2} U_{\text{ref}}^2)$ with one fixed symmetric range (e.g. `cp_range = 0.35`) so façade and ground intensities match.
- **CVD-safe diverging palette with concrete-matched neutral midpoint:**
  - Pressure (`cp_coral_blue`): deep slate-blue (suction) → pale sky → neutral warm off-white `[0.84, 0.81, 0.76]` (matches bare concrete) → coral → crimson-coral (windward stagnation).
  - Thermal/SEB (`temp_thermal`): cool teal-slate → neutral off-white → warm ochre → terracotta-red.
- **Unlit (Emission-blended) ground overlay:** Dark building shadows mixed onto a diffuse ground overlay tint shadows blue and make them read falsely as negative pressure/suction. Blend ground $C_p$ through an unlit `ShaderNodeEmission` (`ground_emission_strength ≈ 4.2`) and mix `~35%` emission on walls (`wall_emission_mix = 0.35`) so colour equals data everywhere.
- **UV-mapped image atlas (`building_cp_atlas/`):** Never call `mesh.data.update()` per frame to animate vertex colours on large meshes (it forces a full OptiX BVH rebuild every frame, costing ~15 s/frame). Pack vertex/corner values into a `Closest`-sampled grayscale PNG sequence mapped via UVs: zero BVH rebuilds and 100% script-free playback when reopening the `.blend` on a laptop.

---

## 6. Geometry, Setting & Troubleshooting Table

| Symptom | Root Cause | Fix |
|---|---|---|
| Visible triangular facets on buildings | Tall vertical STL sliver triangles or un-smoothed facet values | Remesh STL to uniform `~0.5 m` triangles + interpolate facet values to vertices |
| Grey horizon band / dark sky gap in oblique shots | Nishita sky lower hemisphere exposed past ground plane edge | Extend ground/sea far extent to `~120 km` with shader distance horizon haze |
| Pale translucent rectangle behind buildings in top-down shots | Bounded local plaza/domain pad mesh differing slightly in albedo | Use one continuous seamless ground plane with no bounded pad edges |
| Faint straight line across water plane | `PINGPONG` mirror-tiling of gust texture | Cross-blend periodic tile with a C¹ raised-cosine seam fade |
| Strongest blue $C_p$ sits inside building shadows | Diffuse ground overlay darkened by sky-tinted shadows | Drive ground $C_p$ through unlit `ShaderNodeEmission` |
| Ribbons drawn over buildings or clipping walls | Unconstrained 3D advection / no solid occlusion | Apply 2D building SDF wall-normal deflection & clipping during `udblend.export` |
| Speckles / fireflies inside smoke volume | `density_gamma < 1.0` or Mist pass enabled | Set `density_gamma = 1.0`, disable Mist pass, use `AgX` + GPU OIDN |
| `~15 s/frame` stall before Cycles starts sampling | Per-frame `mesh.data.update()` rebuilding OptiX BVH | Use UV-mapped `building_cp_atlas/` PNG sequence + `use_persistent_data = True` |
