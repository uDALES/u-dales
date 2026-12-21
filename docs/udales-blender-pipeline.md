# uDALES to Blender Visualisation Pipeline (`udblend`)

`tools/python/udblend` converts uDALES LES outputs (`geom.<expnr>.STL`, `fac.<expnr>.nc`, `ins_field.*.<expnr>.nc`, `ins_kslice.*.<expnr>.nc`, and `veg.inp.<expnr>`) into Blender-native formats and builds reproducible Cycles GPU scenes headlessly in Blender 4.5 LTS.

## 1. Export a uDALES Run

Activate the Python virtual environment (`tools/python/.venv`) and run `udblend.export`:

```bash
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
```

### Exported Assets (`manifest.json`)
- `buildings.ply` & `buildings_attrs.npz` — building STL separated from ground, with per-face and corner-smoothed pressure attributes.
- `vdb/smoke_XXXX.vdb` — sparse OpenVDB volume sequence from 3D `ins_field.*.nc` (`s1`), resampled onto uniform `z` when vertical stretching is active, with optional STL roof-height cosine mask (`--roof-mask`).
- `building_cp_atlas/bcp_XXXX.png` — UV-mapped grayscale PNG atlas sequence of time-evolving running-mean facade $C_p$ (zero per-frame BVH rebuild in Blender).
- `ground_cp/ground_cp_XXXX.png` — time-evolving running-mean ground $C_p$ from the lowest $k$-slice (`k = 1`).
- `sea_gusts/gust_XXXX.png` — seamless periodic near-surface wind-speed tile sequence.
- `flow_ribbons.npz` — rake-seeded RK4 3D twisting architectural flow ribbons with strict 2D building SDF clearance.
- `flow_particles.npz` — pedestrian-height RK4 curved comet-tail tracer particles.
- `sand_streaks.npz` — gust-thresholded saltation streaks in the lowest 1 m.
- `trees.json` & `tree_wind.json` — canopy locations and per-tree LES wind sway timeseries.

## 2. Build a Headless Blender Scene

All lighting, materials, cameras, and timeline keyframes are driven by a JSON configuration file (`--config`). You can optionally layer one of the calibrated uDALES house look presets (`--style`) and colour-vision-deficiency-safe colour maps (`--colormap`) underneath your config (`udales-photoreal`, `udales-architectural`, `udales-dark`; colour ramps `cp_coral_blue`, `temp_thermal`, `dark_glow_cp`) — any explicit keys in `--config` override the preset defaults:

```bash
blender -b -P tools/python/udblend/scene.py -- \
    --manifest /path/to/export/957_out/manifest.json \
    --config /path/to/config.json \
    --style udales-photoreal \
    --out-blend /path/to/scene.blend \
    --pack-resources
```

For quick single-still look-dev checks:

```bash
blender -b -P tools/python/udblend/scene.py -- \
    --manifest /path/to/export/957_out/manifest.json \
    --config /path/to/config.json \
    --style udales-photoreal \
    --render-still /path/to/stills/check_f \
    --render-frames 48,180,300,480,680 \
    --samples 48 \
    --res 1920x1080
```

For the complete visual style guide, flow-visualisation rules, and HX1 GPU render-farm workflow distilled from the showcase film, see the repo-local skill `.github/skills/udales-viz/`.

## 3. External Assets (`UDBLEND_ASSET_DIR`)

Optional botanical scatter assets, PBR textures, HDRIs, and fonts are never bundled in the repository. Set `UDBLEND_ASSET_DIR` (or pass `--asset-dir` / config key `"asset_dir"`) to a local directory using relative paths underneath it:

```text
$UDBLEND_ASSET_DIR/
  fonts/Montserrat-ExtraBold.ttf
  fonts/Montserrat-Bold.ttf
  shrubs/<asset>/<asset>_2k.blend
  grass/<asset>/<asset>_2k.blend
```

Missing optional assets are skipped with a warning rather than failing the scene build. Download links and CC0 / SIL OFL licences for every asset used in the showcase example are listed in `docs/udales-blender-credits.md`.

## 4. Render & Composite

Render frame ranges in parallel across GPU workers using Cycles OptiX with `use_persistent_data = True` and GPU OpenImageDenoise:

```bash
blender -b /path/to/scene.blend -P tools/python/udblend/scene.py -- ...
# or via a lightweight frame-chunk script calling bpy.ops.render.render(animation=True)
```

For the showcase film example (parametric city generator, 30 s 4-chapter camera/timeline config builder, and swappable PIL/FFmpeg typography compositor), see `tools/python/examples/blender_showcase/`.

## 5. Running Unit Tests

The `udblend` unit tests run offline without Blender or OpenVDB:

```bash
python -m unittest discover -s tools/python/tests -p "test_udblend.py" -v
```
