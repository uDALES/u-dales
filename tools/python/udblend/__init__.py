"""Reusable uDALES-to-Blender export and headless scene pipeline.

Turns any uDALES simulation directory into Blender-native assets:
- Building and ground meshes (.ply + face-attribute .npz) with time-averaged
  facet pressure mapped from fac.<expnr>.nc.
- 3D scalar / velocity fields as OpenVDB (.vdb) sequences.
- Tree point-cloud / instance metadata from trees JSON or veg.inp.<expnr>.
- A generic headless Blender script (udblend.scene) that builds a Cycles GPU
  scene from the exported manifest and an external look/camera config.
"""
from __future__ import annotations

from .export import ExportManifest, export_run
from .geometry import export_geometry
from .styles import (
    COLORMAPS,
    STYLE_PRESETS,
    apply_style_to_config,
    get_colormap,
    get_style_preset,
    list_colormaps,
    list_styles,
)
from .trees import export_trees
from .volumes import export_vdb_sequence

__all__ = [
    "COLORMAPS",
    "ExportManifest",
    "STYLE_PRESETS",
    "apply_style_to_config",
    "export_geometry",
    "export_run",
    "export_trees",
    "export_vdb_sequence",
    "get_colormap",
    "get_style_preset",
    "list_colormaps",
    "list_styles",
]
