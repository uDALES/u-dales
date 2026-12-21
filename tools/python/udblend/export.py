"""Top-level exporter CLI turning a uDALES simulation directory into Blender-ready assets."""
from __future__ import annotations

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, Optional, Sequence

import f90nml

from .flow_vis import export_all_flow_vis
from .geometry import export_geometry
from .trees import export_trees
from .volumes import discover_field_files, export_vdb_sequence


@dataclass
class ExportManifest:
    expnr: int
    case_dir: str
    geometry: Dict[str, Any]
    volumes: Optional[Dict[str, Any]]
    trees: Dict[str, Any]
    flow_vis: Optional[Dict[str, Any]] = None
    scene_transform: Optional[Dict[str, Any]] = None
    coastal_layout_scene: Optional[Dict[str, Any]] = None
    hedges: Optional[list] = None
    dune_grass: Optional[list] = None
    domain: Optional[Dict[str, Any]] = None


def _resolve_stl(case_dir: Path, expnr: int, stl_override: Optional[Path] = None) -> Path:
    if stl_override is not None:
        return stl_override
    namelist_path = case_dir / f"namoptions.{expnr:03d}"
    if namelist_path.is_file():
        nml = f90nml.read(namelist_path)
        stl_name = nml.get("inps", {}).get("stl_file")
        if stl_name:
            cand = case_dir / str(stl_name).strip()
            if cand.is_file():
                return cand
    for pattern in (f"geom.{expnr:03d}.STL", f"geom.{expnr:03d}.stl", "*.STL", "*.stl"):
        matches = sorted(case_dir.glob(pattern))
        if matches:
            return matches[0]
    raise FileNotFoundError(f"Could not find STL geometry in {case_dir}")


def _resolve_grid_spacing(case_dir: Path, expnr: int) -> tuple[float, float, float]:
    namelist_path = case_dir / f"namoptions.{expnr:03d}"
    if not namelist_path.is_file():
        return (1.0, 1.0, 1.0)
    nml = f90nml.read(namelist_path)
    dom = nml.get("domain", {})
    inps = nml.get("inps", {})
    itot = int(dom.get("itot", 1))
    jtot = int(dom.get("jtot", 1))
    ktot = int(dom.get("ktot", 1))
    xlen = float(dom.get("xlen", itot))
    ylen = float(dom.get("ylen", jtot))
    zsize = float(inps.get("zsize", ktot))
    return (xlen / itot, ylen / jtot, zsize / ktot)


def export_run(
    case_dir: Path,
    expnr: int,
    out_dir: Path,
    *,
    stl_path: Optional[Path] = None,
    fac_nc_path: Optional[Path] = None,
    scalar_var: str = "s1",
    substeps: int = 1,
    time_indices: Optional[Sequence[int]] = None,
    clip_min: float = 0.002,
    scale_factor: Optional[float] = None,
    z_max: Optional[float] = None,
    roof_mask: bool = False,
    roof_fade_m: float = 3.5,
    roof_margin_m: float = 1.5,
    cp_range: float = 0.35,
    pressure_time_slice: slice | int | None = None,
    blender_exe: Optional[Path] = None,
    skip_volumes: bool = False,
    flow_vis_only: bool = False,
    skip_pressure: bool = False,
    enable_q_criterion: bool = False,
    enable_sea_gusts: bool = False,
    enable_blowing_sand: bool = False,
    dry_run_npz_only: bool = False,
) -> ExportManifest:
    """Export geometry (+ facet pressure), OpenVDB volume sequence, and trees."""
    case_dir = Path(case_dir).resolve()
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    exp = f"{expnr:03d}"

    resolved_stl = _resolve_stl(case_dir, expnr, stl_path)
    resolved_fac = fac_nc_path if fac_nc_path is not None else (case_dir / f"fac.{exp}.nc")
    facets_inp = case_dir / f"facets.inp.{exp}"
    q_range = (155, 275) if enable_q_criterion else None

    existing_manifest_path = out_dir / "manifest.json"
    if flow_vis_only and existing_manifest_path.is_file():
        prev = json.loads(existing_manifest_path.read_text(encoding="utf-8"))
        flow_vis_new = export_all_flow_vis(
            case_dir,
            expnr,
            out_dir,
            resolved_stl,
            cp_range=cp_range,
            substeps=substeps,
            q_frame_range=q_range,
            skip_pressure=skip_pressure,
            enable_sea_gusts=enable_sea_gusts,
            enable_blowing_sand=enable_blowing_sand,
        ) or {}
        merged_fvis = dict(prev.get("flow_vis") or {})
        merged_fvis.update(flow_vis_new)
        prev["flow_vis"] = merged_fvis
        existing_manifest_path.write_text(json.dumps(prev, indent=2) + "\n", encoding="utf-8")
        return ExportManifest(
            expnr=int(prev["expnr"]),
            case_dir=str(prev["case_dir"]),
            geometry=prev["geometry"],
            volumes=prev.get("volumes"),
            trees=prev["trees"],
            flow_vis=merged_fvis,
            scene_transform=prev.get("scene_transform"),
            coastal_layout_scene=prev.get("coastal_layout_scene"),
            hedges=prev.get("hedges"),
            dune_grass=prev.get("dune_grass"),
            domain=prev.get("domain"),
        )

    geom_info = export_geometry(
        resolved_stl,
        out_dir,
        fac_nc_path=resolved_fac if resolved_fac.is_file() else None,
        facets_inp_path=facets_inp if facets_inp.is_file() else None,
        pressure_time_slice=pressure_time_slice,
    )

    dx, dy, dz = _resolve_grid_spacing(case_dir, expnr)
    trees_info = export_trees(case_dir, expnr, out_dir, dx=dx, dy=dy, dz=dz)

    vol_info: Optional[Dict[str, Any]] = None
    if not skip_volumes and discover_field_files(case_dir, expnr):
        vol_info = export_vdb_sequence(
            case_dir,
            expnr,
            out_dir,
            var_name=scalar_var,
            substeps=substeps,
            time_indices=time_indices,
            clip_min=clip_min,
            scale_factor=scale_factor,
            z_max=z_max,
            roof_mask_stl=resolved_stl if roof_mask else None,
            roof_fade_m=roof_fade_m,
            roof_margin_m=roof_margin_m,
            blender_exe=blender_exe,
            dry_run_npz_only=dry_run_npz_only,
        )

    flow_vis_info = export_all_flow_vis(
        case_dir,
        expnr,
        out_dir,
        resolved_stl,
        cp_range=cp_range,
        substeps=substeps,
        q_frame_range=q_range,
        skip_pressure=skip_pressure,
        enable_sea_gusts=enable_sea_gusts,
        enable_blowing_sand=enable_blowing_sand,
    )

    scene_transform = None
    coastal_layout_scene = None
    hedges = None
    dune_grass = None
    domain_info = None
    city_meta_path = case_dir / "city_meta.json"
    if city_meta_path.is_file():
        try:
            cmeta = json.loads(city_meta_path.read_text(encoding="utf-8"))
            scene_transform = cmeta.get("scene_transform")
            coastal_layout_scene = cmeta.get("coastal_layout_scene")
            hedges = cmeta.get("hedges")
            dune_grass = cmeta.get("dune_grass")
            domain_info = cmeta.get("domain")
        except Exception:
            pass

    manifest = ExportManifest(
        expnr=expnr,
        case_dir=str(case_dir),
        geometry=geom_info,
        volumes=vol_info,
        trees=trees_info,
        flow_vis=flow_vis_info,
        scene_transform=scene_transform,
        coastal_layout_scene=coastal_layout_scene,
        hedges=hedges,
        dune_grass=dune_grass,
        domain=domain_info,
    )
    (out_dir / "manifest.json").write_text(json.dumps(asdict(manifest), indent=2) + "\n", encoding="utf-8")
    return manifest


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Export a uDALES run to Blender-native formats.")
    parser.add_argument("case_dir", type=Path, help="uDALES simulation directory")
    parser.add_argument("--expnr", type=int, required=True, help="Experiment number (e.g. 951)")
    parser.add_argument("--out-dir", type=Path, required=True, help="Output directory for exported assets")
    parser.add_argument("--stl", type=Path, default=None, help="Override STL file path")
    parser.add_argument("--fac-nc", type=Path, default=None, help="Override fac.<expnr>.nc path")
    parser.add_argument("--scalar-var", default="s1", help="3D NetCDF scalar variable (default: s1)")
    parser.add_argument("--substeps", type=int, default=1, help="Temporal interpolation factor between snapshots")
    parser.add_argument("--clip-min", type=float, default=0.002, help="Background threshold after density scaling")
    parser.add_argument("--scale-factor", type=float, default=None, help="Explicit density multiplier")
    parser.add_argument("--z-max", type=float, default=None, help="Optional vertical ceiling (m) for stretched VDB resampling")
    parser.add_argument("--roof-mask", action="store_true", help="Apply smooth footprint-based roof-height smoke mask from STL")
    parser.add_argument("--roof-fade-m", type=float, default=3.5, help="Vertical cosine fade thickness (m) below local roof elevation")
    parser.add_argument("--roof-margin-m", type=float, default=1.5, help="Horizontal soft margin (m) around building footprints")
    parser.add_argument("--cp-range", type=float, default=0.35, help="Symmetric Cp range for evolving pressure normalization")
    parser.add_argument("--blender", type=Path, default=None, help="Path to Blender executable (for bundled openvdb)")
    parser.add_argument("--skip-volumes", action="store_true", help="Export only geometry and trees")
    parser.add_argument("--flow-vis-only", action="store_true", help="Update only flow_vis assets & manifest in-place")
    parser.add_argument("--skip-pressure", action="store_true", help="Skip re-exporting pressure atlases (reuse existing)")
    parser.add_argument("--enable-q", action="store_true", help="Export Q-criterion vortex isosurfaces (disabled by default at 1 m)")
    parser.add_argument("--sea-gusts", action="store_true", help="Export periodic sea-surface gust tile sequence (coastal scenes)")
    parser.add_argument("--blowing-sand", action="store_true", help="Export near-ground gust-thresholded blowing-sand streaks (coastal scenes)")
    args = parser.parse_args(argv)

    manifest = export_run(
        args.case_dir,
        args.expnr,
        args.out_dir,
        stl_path=args.stl,
        fac_nc_path=args.fac_nc,
        scalar_var=args.scalar_var,
        substeps=args.substeps,
        clip_min=args.clip_min,
        scale_factor=args.scale_factor,
        z_max=args.z_max,
        roof_mask=args.roof_mask,
        roof_fade_m=args.roof_fade_m,
        roof_margin_m=args.roof_margin_m,
        cp_range=args.cp_range,
        blender_exe=args.blender,
        skip_volumes=args.skip_volumes,
        flow_vis_only=args.flow_vis_only,
        skip_pressure=args.skip_pressure,
        enable_q_criterion=args.enable_q,
        enable_sea_gusts=args.sea_gusts,
        enable_blowing_sand=args.blowing_sand,
    )
    print(f"Exported uDALES expnr {manifest.expnr:03d} -> {args.out_dir / 'manifest.json'}")
    print(
        f"  Buildings: {manifest.geometry['building_facets']} faces "
        f"(pressure={manifest.geometry['has_pressure']}, p_scale={manifest.geometry['pressure_scale']:.3e})"
    )
    print(f"  Trees: {manifest.trees['n_trees']} ({manifest.trees['source']})")
    if manifest.volumes:
        print(
            f"  Volumes: {manifest.volumes['n_frames']} VDB frames "
            f"({manifest.volumes['n_snapshots']} snapshots x {manifest.volumes['substeps']})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
