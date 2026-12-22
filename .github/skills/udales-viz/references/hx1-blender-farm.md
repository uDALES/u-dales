# Headless Blender & GPU Render Farm on Imperial HX1

Operational recipe verified during the `0.25 m` uDALES showcase production run (`1,584` final frames at `96 spp`, 4K + 1080p + 9:16 + seamless loop).

---

## 1. Portable Blender LTS Installation (No Admin / No Internet on Compute Nodes)

Download the official Linux tarball **on a login node** (compute nodes may lack internet) and unpack under your project directory or `~/tmp/<name>` (note: HX1 has no `$EPHEMERAL` filesystem):

```bash
# Example (Blender 4.5.18 LTS):
mkdir -p ~/projects/animations/blender
cd ~/projects/animations/blender
curl -LO https://download.blender.org/release/Blender4.5/blender-4.5.18-linux-x64.tar.xz
tar -xf blender-4.5.18-linux-x64.tar.xz
```

Download external CC0 assets (Poly Haven textures/HDRIs/plants, Google Fonts) on the login node as well, and record every URL + licence in `CREDITS.md`.

---

## 2. HX1 Modules & Environment Gotchas

- **Blender runtime on A100 compute nodes:**
  ```bash
  module purge
  module load Mesa/23.1.9-GCCcore-13.2.0
  ```
- **Avoid the `GCCcore` conflict:** Never load `Python/3.13.1-GCCcore-14.2.0` and `FFmpeg/7.1.2-GCCcore-14.3.0` in the same `module load` call — they require incompatible `GCCcore` versions. Load them in separate steps/subshells (e.g. run Python/PIL frame compositing first, then `module purge && module load FFmpeg/7.1.2-GCCcore-14.3.0` for encoding).
- **Cycles GPU backend on A100:** Even though A100s lack RT cores, **OptiX + GPU OpenImageDenoise + `scene.render.use_persistent_data = True`** runs reliably and faster than CUDA/CPU once kernels compile on frame 1.

---

## 3. Verified A100 Render Performance (`96 spp`, `0.25 m` VDB + 147k-facet STL + Botanicals)

| Output | Resolution | Avg Time / Frame (1 × A100 80 GB) | Total (`720` or `144` f) |
|---|---|---|---|
| Full film 16:9 (4K master) | `3840 × 2160` | **`85.9 s/f`** | `17.18` GPU-h (`720 f`) |
| Social cut 9:16 | `1080 × 1920` | **`29.2 s/f`** | `5.84` GPU-h (`720 f`) |
| Top-down loop | `1920 × 1080` | **`39.2 s/f`** | `1.57` GPU-h (`144 f`) |

*Tip:* Always render **1 × 4K benchmark frame** before launching the farm so chunk sizes fit comfortably inside PBS walltime limits (with ~30% margin).

---

## 4. PBS Render Farm Chunking (Respecting HX1's 12-GPU User Cap)

HX1 enforces a maximum of **12 concurrent GPUs per user** across simulation, tests, and rendering. Prefer **1-GPU jobs** (`select=1:ncpus=8:mem=64gb:ngpus=1:gpu_type=A100`) fanned across `≤ 11` chunks — they backfill much faster than multi-GPU allocations and avoid idle GPUs when one chunk finishes early:

```bash
#!/bin/bash
#PBS -N ud-render-c01
#PBS -l select=1:ncpus=8:mem=64gb:ngpus=1:gpu_type=A100
#PBS -l walltime=04:00:00
#PBS -j oe

set -euo pipefail
module purge
module load Mesa/23.1.9-GCCcore-13.2.0

BLENDER=/path/to/blender-4.5.18-linux-x64/blender
BLEND=/path/to/scene_16x9.blend
OUT_PREFIX=/path/to/renders/frames_16x9_4k/frame_

"$BLENDER" -b "$BLEND" --python-expr "
import bpy
s = bpy.context.scene
s.render.use_persistent_data = True
s.frame_start = 1
s.frame_end = 100
s.render.filepath = '${OUT_PREFIX}'
bpy.ops.render.render(animation=True)
"
```

---

## 5. FFmpeg Encoding Recipes (Master, Web, Social & Seamless Loop)

Load `module purge && module load FFmpeg/7.1.2-GCCcore-14.3.0`:

```bash
# 4K 16:9 Master (CRF 16, web-streamable +faststart)
ffmpeg -y -framerate 24 -i frames_4k_comp/frame_%04d.png \
    -c:v libx264 -pix_fmt yuv420p -crf 16 -preset slow -movflags +faststart \
    udales_showcase_16x9_4k.mp4

# 1080p Web Copy (Lanczos downscale from 4K)
ffmpeg -y -i udales_showcase_16x9_4k.mp4 \
    -vf "scale=1920:1080:flags=lanczos" \
    -c:v libx264 -pix_fmt yuv420p -crf 18 -preset slow -movflags +faststart \
    udales_showcase_16x9_1080p.mp4

# Seamless 5 s Loop (120 f @ 24 fps, crossfading extra 24 tail frames over head)
# Animated WebP (full quality, infinite loop)
ffmpeg -y -framerate 24 -i loop_blend/frame_%04d.png \
    -c:v libwebp -loop 0 -q:v 82 -preset picture \
    udales_showcase_loop_1080p.webp

# GitHub README GIF (< 5 MB, 2-pass palette)
ffmpeg -y -framerate 24 -i loop_blend/frame_%04d.png \
    -vf "fps=15,scale=640:-1:flags=lanczos,palettegen=max_colors=192:stats_mode=diff" \
    palette.png
ffmpeg -y -framerate 24 -i loop_blend/frame_%04d.png -i palette.png \
    -lavfi "fps=15,scale=640:-1:flags=lanczos [x]; [x][1:v] paletteuse=dither=bayer:bayer_scale=3" \
    udales_showcase_loop.gif
```

---

## 6. Portable `.blend` Packing for Laptop Reopening

Pass `--pack-resources` to `udblend/scene.py` (which calls `bpy.ops.file.pack_all()` and saves with `compress=True`). All PBR textures, HDRIs, and botanical assets are embedded inside the `.blend`.

Because OpenVDB volumes (`vdb/`) and animated image sequences (`building_cp_atlas/`, `ground_cp/`, `sea_gusts/`) stay external, ship the `export/<case>/` folder alongside the `.blend`. On a laptop, open the `.blend`, run **File → External Data → Find Missing Files**, point at the local `export/<case>/` directory, and switch Cycles to Metal / OptiX / CUDA / CPU.
