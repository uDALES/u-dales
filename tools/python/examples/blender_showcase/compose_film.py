#!/usr/bin/env python3
"""Prepare swappable Stage 4 Production typography overlays (minimal lower-third physics labels
+ sea-grouped 3-line end card) & blended seamless-loop frames (Python/PIL step), and
optionally emit or run clean FFmpeg encode commands.

Minimal Lower-Third Physics Section Labels (30.0 s = 720 frames @ 24 fps, ZERO box, ZERO dimming):
  - Chapter A (f 24..216):  "Wind"                  (fade in 24..38, fade out 202..216)
  - Chapter B (f 240..360): "Wind-induced pressure" (fade in 240..254, fade out 346..360)
  - Chapter C (f 384..550): "Pollutant transport"   (fade in 384..398, fade out 536..550)

End-Card Layout & Timing (Chapter D, f 564..720, locked straight top-down, ALL THREE LINES
grouped cleanly over the turquoise sea in the bottom band, NO dimming, NO full stop):
  - f 564..588 (1.0 s):  Clean hold, NO text
  - f 588..602:          Fade in LARGE: "Watch the city breathe"
  - f 602..640 (1.6 s):  Hold
  - f 640..654:          Fade in TOGETHER underneath:
                           "Metre-scale simulation of the urban microclimate"
                           "udales.github.io/u-dales"
  - f 654..720 (2.75 s): Clean hold over live flat sea & streaming NE roof-masked white smoke.
"""
from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import warnings
from pathlib import Path
from typing import Optional

from PIL import Image, ImageDraw, ImageFilter, ImageFont


DEFAULT_FONT_EXTRABOLD = "fonts/Montserrat-ExtraBold.ttf"
DEFAULT_FONT_BOLD = "fonts/Montserrat-Bold.ttf"


def _resolve_font_path(rel_name: str, font_dir: Optional[Path] = None) -> Optional[Path]:
    if font_dir is not None:
        for cand in (font_dir / Path(rel_name).name, font_dir / rel_name):
            if cand.is_file():
                return cand
    asset_root = os.environ.get("UDBLEND_ASSET_DIR")
    if asset_root:
        cand = Path(asset_root).expanduser() / rel_name
        if cand.is_file():
            return cand
    return None


def _font(rel_name: str, size: int, font_dir: Optional[Path] = None) -> ImageFont.FreeTypeFont:
    path = _resolve_font_path(rel_name, font_dir=font_dir)
    if path is not None:
        return ImageFont.truetype(str(path), size=size)
    warnings.warn(
        f"Font {rel_name!r} not found (pass --font-dir or set UDBLEND_ASSET_DIR); falling back to PIL default font."
    )
    return ImageFont.load_default()


def _draw_tracked_text_centered(
    im: Image.Image,
    text: str,
    font: ImageFont.FreeTypeFont,
    cy: int,
    fill: tuple[int, int, int, int],
    shadow_color: tuple[int, int, int, int],
    *,
    tracking_px: float = 0.0,
    shadow_offset: tuple[int, int] = (0, 3),
    shadow_blur: float = 5.0,
) -> None:
    """Draw horizontally centered text with optional letter tracking and soft Gaussian shadow."""
    w, h = im.size
    draw_tmp = ImageDraw.Draw(im)
    if tracking_px <= 0.1:
        tb = draw_tmp.textbbox((0, 0), text, font=font)
        tw, th = tb[2] - tb[0], tb[3] - tb[1]
        x0 = (w - tw) // 2 - tb[0]
        y0 = cy - th // 2 - tb[1]
        sh = Image.new("RGBA", (w, h), (0, 0, 0, 0))
        sd = ImageDraw.Draw(sh)
        sd.text((x0 + shadow_offset[0], y0 + shadow_offset[1]), text, font=font, fill=shadow_color)
        if shadow_blur > 0.2:
            sh = sh.filter(ImageFilter.GaussianBlur(radius=shadow_blur))
        im.alpha_composite(sh)
        draw_main = ImageDraw.Draw(im)
        draw_main.text((x0, y0), text, font=font, fill=fill)
        return

    advs = [draw_tmp.textlength(ch, font=font) for ch in text]
    total_w = sum(advs) + tracking_px * max(0, len(text) - 1)
    tb = draw_tmp.textbbox((0, 0), text, font=font)
    th = tb[3] - tb[1]
    x_start = 0.5 * (w - total_w)
    y0 = cy - th // 2 - tb[1]

    sh = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    sd = ImageDraw.Draw(sh)
    xc = x_start
    for ch, adv in zip(text, advs):
        sd.text((xc + shadow_offset[0], y0 + shadow_offset[1]), ch, font=font, fill=shadow_color)
        xc += adv + tracking_px
    if shadow_blur > 0.2:
        sh = sh.filter(ImageFilter.GaussianBlur(radius=shadow_blur))
    im.alpha_composite(sh)

    draw_main = ImageDraw.Draw(im)
    xc = x_start
    for ch, adv in zip(text, advs):
        draw_main.text((xc, y0), ch, font=font, fill=fill)
        xc += adv + tracking_px


def make_section_label_png(
    out_path: Path,
    width: int,
    height: int,
    label: str,
    y_frac: Optional[float] = None,
    font_dir: Optional[Path] = None,
) -> None:
    """Minimal clean white lower-third physics label (NO background box, NO scene dimming)."""
    im = Image.new("RGBA", (width, height), (0, 0, 0, 0))
    s = min(width, height) / 1080.0
    is_portrait = height > width
    f_size = max(16, int(round((38 if is_portrait else 38) * s)))
    font = _font(DEFAULT_FONT_BOLD, f_size, font_dir=font_dir)
    if y_frac is None:
        y_frac = 0.905 if is_portrait else 0.908
    cy = int(round(height * y_frac))
    _draw_tracked_text_centered(
        im,
        label,
        font,
        cy,
        fill=(255, 255, 255, 244),
        shadow_color=(6, 18, 26, 185),
        tracking_px=1.6 * s,
        shadow_offset=(0, max(1, int(round(2.5 * s)))),
        shadow_blur=max(2.0, 6.5 * s),
    )
    im.save(out_path)


def make_endcard_headline_png(
    out_path: Path,
    width: int,
    height: int,
    headline: str = "Watch the city breathe",
    y_frac: Optional[float] = None,
    font_dir: Optional[Path] = None,
) -> None:
    """Large crisp white headline positioned cleanly in the upper turquoise sea band (NO full stop!)."""
    im = Image.new("RGBA", (width, height), (0, 0, 0, 0))
    s = min(width, height) / 1080.0
    is_portrait = height > width
    f_size = max(22, int(round((62 if is_portrait else 66) * s)))
    font = _font(DEFAULT_FONT_BOLD, f_size, font_dir=font_dir)
    if y_frac is None:
        y_frac = 0.680 if is_portrait else 0.720
    cy = int(round(height * y_frac))
    _draw_tracked_text_centered(
        im,
        headline,
        font,
        cy,
        fill=(255, 255, 255, 252),
        shadow_color=(4, 24, 34, 185),  # soft dark-teal shadow over turquoise sea, zero box!
        tracking_px=1.1 * s,
        shadow_offset=(0, max(1, int(round(3 * s)))),
        shadow_blur=max(2.0, 7.0 * s),
    )
    im.save(out_path)


def make_endcard_sublines_png(
    out_path: Path,
    width: int,
    height: int,
    tagline: str = "Metre-scale simulation of the urban microclimate",
    url: str = "udales.github.io/u-dales",
    y_frac_tag: Optional[float] = None,
    y_frac_url: Optional[float] = None,
    font_dir: Optional[Path] = None,
) -> None:
    """Enlarged descriptor (~58% of headline) + URL (~46% of headline) grouped right underneath
    the headline over the turquoise sea."""
    im = Image.new("RGBA", (width, height), (0, 0, 0, 0))
    s = min(width, height) / 1080.0
    is_portrait = height > width

    # Clearly enlarged relative to headline (66/62): ~58% descriptor, ~46% URL!
    f_tag_sz = max(16, int(round((36 if is_portrait else 38) * s)))
    f_url_sz = max(14, int(round((29 if is_portrait else 30) * s)))
    f_tag = _font(DEFAULT_FONT_BOLD, f_tag_sz, font_dir=font_dir)
    f_url = _font(DEFAULT_FONT_BOLD, f_url_sz, font_dir=font_dir)

    draw_m = ImageDraw.Draw(im)
    tb_tag = draw_m.textbbox((0, 0), tagline, font=f_tag)
    tag_w = tb_tag[2] - tb_tag[0]
    if is_portrait and tag_w > int(width * 0.88):
        tag_lines = ["Metre-scale simulation of", "the urban microclimate"]
    else:
        tag_lines = [tagline]

    if y_frac_tag is None:
        y_frac_tag = 0.755 if is_portrait else 0.812
    if y_frac_url is None:
        y_frac_url = (0.855 if len(tag_lines) > 1 else 0.825) if is_portrait else 0.888

    line_step = int(round(f_tag_sz * 1.26))
    cy_tag_start = int(round(height * y_frac_tag))
    for i, ln in enumerate(tag_lines):
        _draw_tracked_text_centered(
            im,
            ln,
            f_tag,
            cy_tag_start + i * line_step,
            fill=(252, 254, 255, 248),
            shadow_color=(4, 24, 34, 185),
            tracking_px=0.5 * s,
            shadow_offset=(0, max(1, int(round(2.5 * s)))),
            shadow_blur=max(2.0, 6.0 * s),
        )

    cy_url = int(round(height * y_frac_url))
    _draw_tracked_text_centered(
        im,
        url,
        f_url,
        cy_url,
        fill=(242, 250, 254, 238),
        shadow_color=(4, 24, 34, 185),
        tracking_px=1.9 * s,
        shadow_offset=(0, max(1, int(round(2 * s)))),
        shadow_blur=max(1.5, 5.5 * s),
    )
    im.save(out_path)


def compose_still_with_endcard(
    src_still: Path,
    out_still: Path,
    *,
    headline: str = "Watch the city breathe",
    tagline: str = "Metre-scale simulation of the urban microclimate",
    url: str = "udales.github.io/u-dales",
    head_y_frac: Optional[float] = None,
    bot_tag_y_frac: Optional[float] = None,
    bot_url_y_frac: Optional[float] = None,
    font_dir: Optional[Path] = None,
) -> None:
    """Composite all 3 sea-grouped end-card lines cleanly onto a single still PNG."""
    base = Image.open(src_still).convert("RGBA")
    w, h = base.size
    tmp_h = out_still.parent / "_tmp_endcard_head.png"
    tmp_s = out_still.parent / "_tmp_endcard_sub.png"
    out_still.parent.mkdir(parents=True, exist_ok=True)
    make_endcard_headline_png(tmp_h, w, h, headline=headline, y_frac=head_y_frac, font_dir=font_dir)
    make_endcard_sublines_png(
        tmp_s, w, h, tagline=tagline, url=url, y_frac_tag=bot_tag_y_frac, y_frac_url=bot_url_y_frac, font_dir=font_dir
    )
    with Image.open(tmp_h) as ov_h, Image.open(tmp_s) as ov_s:
        base.alpha_composite(ov_h)
        base.alpha_composite(ov_s)
    base.convert("RGB").save(out_still)
    tmp_h.unlink(missing_ok=True)
    tmp_s.unlink(missing_ok=True)


def compose_still_with_label(
    src_still: Path, out_still: Path, label: str, *, font_dir: Optional[Path] = None
) -> None:
    """Composite a single lower-third physics label onto a still PNG for verification."""
    base = Image.open(src_still).convert("RGBA")
    w, h = base.size
    tmp_l = out_still.parent / "_tmp_section_label.png"
    out_still.parent.mkdir(parents=True, exist_ok=True)
    make_section_label_png(tmp_l, w, h, label=label, font_dir=font_dir)
    with Image.open(tmp_l) as ov_l:
        base.alpha_composite(ov_l)
    base.convert("RGB").save(out_still)
    tmp_l.unlink(missing_ok=True)


def _fmt_cmd(cmd: list[str]) -> str:
    return " ".join(shlex.quote(c) for c in cmd)


def prep_film(
    frames_pattern: str,
    out_mp4: Path,
    work_dir: Path,
    *,
    fps: int = 24,
    crf: int = 18,
    preset: str = "slow",
    add_overlays: bool = True,
    headline: str = "Watch the city breathe",
    tagline: str = "Metre-scale simulation of the urban microclimate",
    url: str = "udales.github.io/u-dales",
    head_y_frac: Optional[float] = None,
    bot_tag_y_frac: Optional[float] = None,
    bot_url_y_frac: Optional[float] = None,
    font_dir: Optional[Path] = None,
) -> list[list[str]]:
    first_frame = Path(frames_pattern % 1)
    if not first_frame.is_file():
        raise FileNotFoundError(f"First frame not found: {first_frame}")
    with Image.open(first_frame) as im0:
        w, h = im0.size

    out_mp4.parent.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    if not add_overlays:
        return [[
            "ffmpeg", "-y", "-framerate", str(fps), "-i", frames_pattern,
            "-c:v", "libx264", "-preset", str(preset), "-pix_fmt", "yuv420p", "-crf", str(crf), "-movflags", "+faststart",
            str(out_mp4),
        ]]

    # 3 minimal lower-third physics labels + 2 staggered sea-grouped end-card layers
    p_lbl1 = work_dir / "label_wind.png"
    p_lbl2 = work_dir / "label_pressure.png"
    p_lbl3 = work_dir / "label_pollutant.png"
    p_head = work_dir / "endcard_headline.png"
    p_sub = work_dir / "endcard_sublines.png"

    make_section_label_png(p_lbl1, w, h, "Wind", font_dir=font_dir)
    make_section_label_png(p_lbl2, w, h, "Wind-induced pressure", font_dir=font_dir)
    make_section_label_png(p_lbl3, w, h, "Pollutant transport", font_dir=font_dir)
    make_endcard_headline_png(p_head, w, h, headline=headline, y_frac=head_y_frac, font_dir=font_dir)
    make_endcard_sublines_png(
        p_sub, w, h, tagline=tagline, url=url, y_frac_tag=bot_tag_y_frac, y_frac_url=bot_url_y_frac, font_dir=font_dir
    )

    # Exact Stage 4 Production frame timings at `fps` (default 24 fps, 720 frames = 30.0 s):
    #   Wind:                  fade in f=24..38,   fade out f=202..216
    #   Wind-induced pressure: fade in f=240..254, fade out f=346..360
    #   Pollutant transport:   fade in f=384..398, fade out f=536..550
    #   End-card headline:     fade in f=588..602 after 1.0 s clean hold (f=564..588)
    #   End-card sublines:     fade in f=640..654 -> clean hold to f=720 (30.0 s)
    def _t(frame_num: int) -> str:
        return f"{frame_num / float(fps):.4f}"

    d_fade = f"{14.0 / float(fps):.4f}"
    fc = (
        f"[1:v]format=rgba,fade=t=in:st={_t(24)}:d={d_fade}:alpha=1,fade=t=out:st={_t(202)}:d={d_fade}:alpha=1[ov1];"
        f"[2:v]format=rgba,fade=t=in:st={_t(240)}:d={d_fade}:alpha=1,fade=t=out:st={_t(346)}:d={d_fade}:alpha=1[ov2];"
        f"[3:v]format=rgba,fade=t=in:st={_t(384)}:d={d_fade}:alpha=1,fade=t=out:st={_t(536)}:d={d_fade}:alpha=1[ov3];"
        f"[4:v]format=rgba,fade=t=in:st={_t(588)}:d={d_fade}:alpha=1[ov4];"
        f"[5:v]format=rgba,fade=t=in:st={_t(640)}:d={d_fade}:alpha=1[ov5];"
        "[0:v][ov1]overlay=0:0:shortest=1[v1];"
        "[v1][ov2]overlay=0:0:shortest=1[v2];"
        "[v2][ov3]overlay=0:0:shortest=1[v3];"
        "[v3][ov4]overlay=0:0:shortest=1[v4];"
        "[v4][ov5]overlay=0:0:shortest=1[vout]"
    )
    return [[
        "ffmpeg", "-y",
        "-framerate", str(fps), "-i", frames_pattern,
        "-loop", "1", "-framerate", str(fps), "-i", str(p_lbl1),
        "-loop", "1", "-framerate", str(fps), "-i", str(p_lbl2),
        "-loop", "1", "-framerate", str(fps), "-i", str(p_lbl3),
        "-loop", "1", "-framerate", str(fps), "-i", str(p_head),
        "-loop", "1", "-framerate", str(fps), "-i", str(p_sub),
        "-filter_complex", fc,
        "-map", "[vout]",
        "-c:v", "libx264", "-preset", str(preset), "-pix_fmt", "yuv420p", "-crf", str(crf), "-movflags", "+faststart",
        str(out_mp4),
    ]]


def prep_single_chapter_clip(
    frames_pattern: str,
    out_mp4: Path,
    work_dir: Path,
    *,
    label: str = "Wind",
    fps: int = 24,
    crf: int = 18,
    fade_in_frame: int = 24,
    fade_out_frame: int = 142,
    font_dir: Optional[Path] = None,
) -> list[list[str]]:
    """Compose a standalone chapter review clip with a single minimal lower-third label."""
    first_frame = Path(frames_pattern % 1)
    if not first_frame.is_file():
        raise FileNotFoundError(f"First frame not found: {first_frame}")
    with Image.open(first_frame) as im0:
        w, h = im0.size

    out_mp4.parent.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    p_lbl = work_dir / "label_clip.png"
    make_section_label_png(p_lbl, w, h, label, font_dir=font_dir)

    def _t(frame_num: int) -> str:
        return f"{frame_num / float(fps):.4f}"

    d_fade = f"{14.0 / float(fps):.4f}"
    fc = (
        f"[1:v]format=rgba,fade=t=in:st={_t(fade_in_frame)}:d={d_fade}:alpha=1,"
        f"fade=t=out:st={_t(fade_out_frame)}:d={d_fade}:alpha=1[ov1];"
        "[0:v][ov1]overlay=0:0:shortest=1[vout]"
    )
    return [[
        "ffmpeg", "-y",
        "-framerate", str(fps), "-i", frames_pattern,
        "-loop", "1", "-framerate", str(fps), "-i", str(p_lbl),
        "-filter_complex", fc,
        "-map", "[vout]",
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", str(crf), "-movflags", "+faststart",
        str(out_mp4),
    ]]


def prep_seamless_loop(
    frames_dir: Path,
    out_mp4: Path,
    work_dir: Path,
    *,
    fps: int = 24,
    crf: int = 16,
    preset: str = "slow",
    n_frames: int = 120,
    blend_frames: int = 24,
    out_gif: Optional[Path] = None,
    out_webp: Optional[Path] = None,
) -> list[list[str]]:
    """Cross-fade tail frames into head frames -> exact 120-frame seamless loop."""
    src_frames = sorted(frames_dir.glob("frame_*.png"))
    if len(src_frames) < n_frames + blend_frames:
        raise ValueError(f"Need at least {n_frames + blend_frames} frames for seamless loop, found {len(src_frames)}")

    work_dir.mkdir(parents=True, exist_ok=True)
    out_mp4.parent.mkdir(parents=True, exist_ok=True)
    for i in range(n_frames):
        dst = work_dir / f"loop_{i + 1:04d}.png"
        if i >= n_frames - blend_frames:
            k = i - (n_frames - blend_frames)
            alpha = (k + 1) / float(blend_frames + 1)
            im_tail = Image.open(src_frames[blend_frames + i]).convert("RGB")
            im_head = Image.open(src_frames[k]).convert("RGB")
            Image.blend(im_tail, im_head, alpha).save(dst)
        else:
            Image.open(src_frames[blend_frames + i]).convert("RGB").save(dst)

    pat = str(work_dir / "loop_%04d.png")
    cmds: list[list[str]] = [[
        "ffmpeg", "-y", "-framerate", str(fps), "-i", pat,
        "-c:v", "libx264", "-preset", str(preset), "-pix_fmt", "yuv420p", "-crf", str(crf), "-movflags", "+faststart",
        str(out_mp4),
    ]]
    if out_webp is not None:
        cmds.append([
            "ffmpeg", "-y", "-i", str(out_mp4),
            "-vcodec", "libwebp", "-lossless", "0", "-q:v", "82", "-loop", "0",
            str(out_webp),
        ])
    if out_gif is not None:
        pal = work_dir / "palette.png"
        cmds.append([
            "ffmpeg", "-y", "-i", str(out_mp4),
            "-vf", "fps=15,scale=640:-1:flags=lanczos,palettegen=max_colors=128",
            str(pal),
        ])
        cmds.append([
            "ffmpeg", "-y", "-i", str(out_mp4), "-i", str(pal),
            "-lavfi", "fps=15,scale=640:-1:flags=lanczos[x];[x][1:v]paletteuse=dither=bayer:bayer_scale=3",
            str(out_gif),
        ])
    return cmds


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["film", "loop", "still", "label", "chapter_clip"], default="film")
    ap.add_argument("--frames", required=True, help="Frame printf pattern (film), dir (loop), or PNG (still/label)")
    ap.add_argument("--out-mp4", type=Path, required=True, help="Output MP4 (film/loop) or composed PNG (still/label)")
    ap.add_argument("--out-gif", type=Path, default=None)
    ap.add_argument("--out-webp", type=Path, default=None)
    ap.add_argument("--work-dir", type=Path, required=True, help="Directory for overlay/loop assets & script")
    ap.add_argument("--write-script", type=Path, default=None, help="Write ffmpeg commands to this shell script")
    ap.add_argument("--prep-only", action="store_true", help="Only run PIL prep + write script (do not invoke ffmpeg)")
    ap.add_argument("--fps", type=int, default=24)
    ap.add_argument("--crf", type=int, default=18)
    ap.add_argument("--preset", default="slow")
    ap.add_argument("--no-overlays", action="store_true")
    ap.add_argument("--headline", default="Watch the city breathe")
    ap.add_argument("--tagline", default="Metre-scale simulation of the urban microclimate")
    ap.add_argument("--url", default="udales.github.io/u-dales")
    ap.add_argument("--label", default="Wind")
    ap.add_argument("--head-y-frac", type=float, default=None)
    ap.add_argument("--bot-tag-y-frac", type=float, default=None)
    ap.add_argument("--bot-url-y-frac", type=float, default=None)
    ap.add_argument("--loop-frames", type=int, default=120)
    ap.add_argument("--blend-frames", type=int, default=24)
    ap.add_argument("--fade-in-frame", type=int, default=24)
    ap.add_argument("--fade-out-frame", type=int, default=142)
    ap.add_argument("--font-dir", type=Path, default=None, help="Directory containing Montserrat TTF fonts (or set UDBLEND_ASSET_DIR)")
    args = ap.parse_args()

    if args.mode == "still":
        compose_still_with_endcard(
            Path(args.frames),
            args.out_mp4,
            headline=args.headline,
            tagline=args.tagline,
            url=args.url,
            head_y_frac=args.head_y_frac,
            bot_tag_y_frac=args.bot_tag_y_frac,
            bot_url_y_frac=args.bot_url_y_frac,
            font_dir=args.font_dir,
        )
        print(f"Composed end-card still -> {args.out_mp4}")
        return 0

    if args.mode == "label":
        compose_still_with_label(Path(args.frames), args.out_mp4, label=args.label, font_dir=args.font_dir)
        print(f"Composed section-label still -> {args.out_mp4}")
        return 0

    if args.mode == "film":
        cmds = prep_film(
            args.frames, args.out_mp4, args.work_dir,
            fps=args.fps, crf=args.crf, preset=args.preset,
            add_overlays=not args.no_overlays,
            headline=args.headline, tagline=args.tagline, url=args.url,
            head_y_frac=args.head_y_frac, bot_tag_y_frac=args.bot_tag_y_frac, bot_url_y_frac=args.bot_url_y_frac,
            font_dir=args.font_dir,
        )
    elif args.mode == "chapter_clip":
        cmds = prep_single_chapter_clip(
            args.frames, args.out_mp4, args.work_dir,
            label=args.label, fps=args.fps, crf=args.crf,
            fade_in_frame=args.fade_in_frame, fade_out_frame=args.fade_out_frame,
            font_dir=args.font_dir,
        )
    else:
        cmds = prep_seamless_loop(
            Path(args.frames), args.out_mp4, args.work_dir,
            fps=args.fps, crf=args.crf, preset=args.preset,
            n_frames=args.loop_frames, blend_frames=args.blend_frames,
            out_gif=args.out_gif, out_webp=args.out_webp,
        )

    if args.write_script is not None:
        args.write_script.parent.mkdir(parents=True, exist_ok=True)
        lines = ["#!/bin/bash", "set -euo pipefail"] + [_fmt_cmd(c) for c in cmds]
        args.write_script.write_text("\n".join(lines) + "\n", encoding="utf-8")

    if not args.prep_only:
        for c in cmds:
            subprocess.run(c, check=True)
        print(f"Encoded -> {args.out_mp4}")
    else:
        print(f"Prepared assets in {args.work_dir} (script={args.write_script})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
