"""Unit tests for the reusable uDALES-to-Blender exporter (udblend).

Runs without Blender or OpenVDB on small synthetic uDALES inputs.
"""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import trimesh
from netCDF4 import Dataset

from udblend.export import export_run
from udblend.geometry import export_geometry
from udblend.trees import export_trees
from udblend.volumes import export_vdb_sequence


def _make_synthetic_stl(path: Path) -> int:
    """Create a tiny STL with a ground quad (2 faces at z=0) and a box (12 faces)."""
    ground = trimesh.Trimesh(
        vertices=[[0, 0, 0], [16, 0, 0], [16, 8, 0], [0, 8, 0]],
        faces=[[0, 1, 2], [0, 2, 3]],
        process=False,
    )
    box = trimesh.creation.box(extents=[4.0, 4.0, 6.0])
    box.apply_translation([8.0, 4.0, 3.0])
    combined = trimesh.util.concatenate([ground, box])
    combined.export(path)
    return len(combined.faces)


def _make_synthetic_fac_nc(path: Path, nfcts: int) -> None:
    with Dataset(path, "w") as ds:
        ds.createDimension("time", 2)
        ds.createDimension("f", nfcts)
        t = ds.createVariable("t", "f4", ("time",))
        t[:] = [10.0, 20.0]
        p = ds.createVariable("pres", "f4", ("time", "f"))
        vals = np.linspace(-2.0, 2.0, nfcts, dtype=np.float32)
        p[0, :] = vals
        p[1, :] = vals * 1.5
        pf = ds.createVariable("pres_flc", "f4", ("time", "f"))
        pf[:, :] = 0.1


def _make_synthetic_ins_field(case_dir: Path, expnr: int, nprocx: int = 2) -> None:
    nx_local = 4
    ny = 4
    nz = 4
    for rx in range(nprocx):
        p = case_dir / f"ins_field.{rx:03d}.{expnr:03d}.nc"
        with Dataset(p, "w") as ds:
            ds.createDimension("time", 3)
            ds.createDimension("zt", nz)
            ds.createDimension("yt", ny)
            ds.createDimension("xt", nx_local)
            ds.createVariable("time", "f4", ("time",))[:] = [1.0, 2.0, 3.0]
            ds.createVariable("zt", "f4", ("zt",))[:] = np.arange(nz, dtype=np.float32) + 0.5
            ds.createVariable("yt", "f4", ("yt",))[:] = np.arange(ny, dtype=np.float32) + 0.5
            ds.createVariable("xt", "f4", ("xt",))[:] = (
                np.arange(nx_local, dtype=np.float32) + rx * nx_local + 0.5
            )
            s1 = ds.createVariable("s1", "f4", ("time", "zt", "yt", "xt"))
            for ti in range(3):
                arr = np.zeros((nz, ny, nx_local), dtype=np.float32)
                arr[1:3, 1:3, :] = float(ti + 1) * (rx + 1)
                s1[ti] = arr


class TestUDBlend(unittest.TestCase):
    def test_geometry_and_pressure_mapping(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            stl = tmp_p / "geom.101.STL"
            nfcts = _make_synthetic_stl(stl)
            fac_nc = tmp_p / "fac.101.nc"
            _make_synthetic_fac_nc(fac_nc, nfcts)

            out = tmp_p / "out"
            info = export_geometry(stl, out, fac_nc_path=fac_nc)
            self.assertEqual(info["total_facets"], nfcts)
            # Ground quad (2 faces) + bottom of the box sitting at z=0 (2 faces)
            self.assertEqual(info["ground_facets"], 4)
            self.assertEqual(info["building_facets"], nfcts - 4)
            self.assertTrue(info["has_pressure"])
            self.assertTrue((out / "buildings.ply").is_file())
            self.assertTrue((out / "ground.ply").is_file())

            attrs = np.load(out / "buildings_attrs.npz")
            self.assertEqual(len(attrs["pressure_norm"]), nfcts - 4)
            self.assertEqual(len(attrs["pressure_norm_corner"]), 3 * (nfcts - 4))
            self.assertGreaterEqual(float(attrs["pressure_norm"].min()), 0.0)
            self.assertLessEqual(float(attrs["pressure_norm"].max()), 1.0)
            self.assertGreaterEqual(float(attrs["pressure_norm_corner"].min()), 0.0)
            self.assertLessEqual(float(attrs["pressure_norm_corner"].max()), 1.0)

    def test_volume_multi_rank_assembly_and_interpolation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            case = tmp_p / "case"
            case.mkdir()
            _make_synthetic_ins_field(case, 101, nprocx=2)

            out = tmp_p / "out"
            info = export_vdb_sequence(
                case, 101, out, var_name="s1", substeps=2, clip_min=0.0, dry_run_npz_only=True
            )
            self.assertEqual(info["shape_xyz"], [8, 4, 4])
            # 3 snapshots with substeps=2 -> 1, 1.5, 2, 2.5, 3 => 5 frames
            self.assertEqual(info["n_frames"], 5)
            self.assertEqual(info["frame_times"], [1.0, 1.5, 2.0, 2.5, 3.0])

            f1 = np.load(out / "vdb" / "smoke_0001.npz")["density"]
            f2 = np.load(out / "vdb" / "smoke_0002.npz")["density"]
            f3 = np.load(out / "vdb" / "smoke_0003.npz")["density"]
            self.assertEqual(f1.shape, (8, 4, 4))
            np.testing.assert_allclose(f2, 0.5 * (f1 + f3), rtol=1e-5, atol=1e-6)
            # Right rank (x>=4) had 2x scalar of left rank (x<4)
            self.assertAlmostEqual(float(f1[5, 1, 1] / f1[1, 1, 1]), 2.0, places=5)

    def test_tree_clustering_from_veg_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            case = tmp_p / "case"
            case.mkdir()
            # Two disjoint tree clusters
            (case / "veg.inp.101").write_text(
                "# position (i,j,k)\n"
                "3 3 3\n3 3 4\n4 3 3\n4 3 4\n"
                "12 10 4\n12 10 5\n12 10 6\n",
                encoding="utf-8",
            )
            (case / "veg_params.inp.101").write_text(
                "# id lad cd ud dec lsize r_s\n"
                "1 1.2 0.3 0.0 0.3 0.15 50.0\n"
                "1 1.2 0.3 0.0 0.3 0.15 50.0\n"
                "1 1.2 0.3 0.0 0.3 0.15 50.0\n"
                "1 1.2 0.3 0.0 0.3 0.15 50.0\n"
                "2 1.5 0.3 0.0 0.3 0.15 50.0\n"
                "2 1.5 0.3 0.0 0.3 0.15 50.0\n"
                "2 1.5 0.3 0.0 0.3 0.15 50.0\n",
                encoding="utf-8",
            )
            out = tmp_p / "out"
            info = export_trees(case, 101, out, dx=1.0, dy=1.0, dz=1.0)
            self.assertEqual(info["n_trees"], 2)
            trees = json.loads((out / "trees.json").read_text(encoding="utf-8"))["trees"]
            self.assertEqual(trees[0]["tree_id"], 1)
            self.assertAlmostEqual(trees[0]["height"], 4.0)
            self.assertAlmostEqual(trees[1]["height"], 6.0)
            self.assertAlmostEqual(trees[1]["lad"], 1.5)

    def test_full_export_run_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            case = tmp_p / "case"
            case.mkdir()
            nfcts = _make_synthetic_stl(case / "geom.101.STL")
            _make_synthetic_fac_nc(case / "fac.101.nc", nfcts)
            _make_synthetic_ins_field(case, 101, nprocx=1)
            (case / "veg.inp.101").write_text("# i j k\n2 2 2\n2 2 3\n", encoding="utf-8")

            out = tmp_p / "export"
            manifest = export_run(case, 101, out, dry_run_npz_only=True)
            self.assertEqual(manifest.expnr, 101)
            self.assertTrue((out / "manifest.json").is_file())
            self.assertEqual(manifest.trees["n_trees"], 1)
            self.assertIsNotNone(manifest.volumes)
            self.assertEqual(manifest.volumes["n_frames"], 3)


    def test_stretched_z_volume_resampling(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            case = tmp_p / "case"
            case.mkdir()
            # Stretched zt: 0.5, 1.5, 2.5 (uniform dz=1.0), then 4.5, 8.5 (stretched)
            zt = np.array([0.5, 1.5, 2.5, 4.5, 8.5], dtype=np.float32)
            p = case / "ins_field.000.102.nc"
            with Dataset(p, "w") as ds:
                ds.createDimension("time", 1)
                ds.createDimension("zt", len(zt))
                ds.createDimension("yt", 3)
                ds.createDimension("xt", 3)
                ds.createVariable("time", "f4", ("time",))[:] = [1.0]
                ds.createVariable("zt", "f4", ("zt",))[:] = zt
                ds.createVariable("yt", "f4", ("yt",))[:] = [0.5, 1.5, 2.5]
                ds.createVariable("xt", "f4", ("xt",))[:] = [0.5, 1.5, 2.5]
                s1 = ds.createVariable("s1", "f4", ("time", "zt", "yt", "xt"))
                arr = np.zeros((len(zt), 3, 3), dtype=np.float32)
                # Linear profile in z (s1 = zt) up to k=3
                for k in range(4):
                    arr[k, 1, 1] = float(zt[k])
                s1[0] = arr

            out = tmp_p / "out"
            info = export_vdb_sequence(
                case, 102, out, var_name="s1", substeps=1, scale_factor=1.0, clip_min=0.0, dry_run_npz_only=True
            )
            self.assertTrue(info["z_stretched_resampled"])
            self.assertAlmostEqual(info["voxel_size"][2], 1.0)
            f1 = np.load(out / "vdb" / "smoke_0001.npz")["density"]
            # At z=3.5 (index 3 in uniform 1.0 grid), linear interp between z=2.5 (2.5) and z=4.5 (4.5) is 3.5!
            self.assertAlmostEqual(float(f1[1, 1, 3]), 3.5, places=4)

    def test_flow_vis_cp_atlas_and_gust_sand(self) -> None:
        from PIL import Image
        from udblend.flow_vis import export_blowing_sand_streaks, export_evolving_pressure, export_flow_particles

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            stl = tmp_p / "geom.103.STL"
            nfcts = _make_synthetic_stl(stl)
            fac_nc = tmp_p / "fac.103.nc"
            _make_synthetic_fac_nc(fac_nc, nfcts)

            out = tmp_p / "out"
            export_geometry(stl, out, fac_nc_path=fac_nc)

            # Synthetic kslice dict (T=3, K=3, Y=12, X=16) with clear spatial wind gust contrast
            T, K, Y, X = 3, 3, 12, 16
            xt = np.arange(X, dtype=np.float64) + 0.5
            yt = np.arange(Y, dtype=np.float64) + 0.5
            zt = np.array([0.5, 1.5, 2.5], dtype=np.float64)
            u = np.broadcast_to(np.linspace(1.5, 6.0, X, dtype=np.float32), (T, K, Y, X)).copy()
            v = np.full_like(u, 0.8)
            w = np.zeros_like(u)
            # Mark a solid obstacle block in the middle
            u[:, :, 4:7, 7:10] = 0.0
            v[:, :, 4:7, 7:10] = 0.0
            p = np.linspace(-3.0, 3.0, X, dtype=np.float32)[None, None, None, :] * np.ones((T, K, Y, 1), dtype=np.float32)
            kslices = {"time": np.array([0.0, 0.5, 1.0]), "xt": xt, "yt": yt, "zt": zt, "u": u, "v": v, "w": w, "p": p}

            p_info = export_evolving_pressure(kslices, fac_nc, stl, out, cp_range=0.35, substeps=2, atlas_width=16)
            self.assertEqual(p_info["cp_range"], 0.35)
            self.assertEqual(p_info["building_cp_n_frames"], 5)
            atlas_first = Path(p_info["building_cp_atlas_first"])
            self.assertTrue(atlas_first.is_file())
            with Image.open(atlas_first) as im:
                self.assertEqual(im.size, tuple(p_info["building_cp_atlas_size"]))

            s_info = export_blowing_sand_streaks(
                kslices, out, n_particles=200, x_bounds=(1.0, 15.0), y_bounds=(1.0, 11.0),
                z_min=0.04, z_max=1.05, gust_percentile=68.0, substeps=2,
            )
            sd = np.load(s_info["sand_streaks_npz"])
            hz = sd["heads"][:, :, 2]
            active_z = hz[hz >= 0.0]
            collapsed_z = hz[hz < 0.0]
            self.assertGreater(active_z.size, 0)
            self.assertGreater(collapsed_z.size, 0)
            self.assertLessEqual(float(active_z.max()), 1.06)
            self.assertGreaterEqual(float(active_z.min()), 0.035)

            fp_info = export_flow_particles(
                kslices, out, n_particles=120, n_trail_pts=11, trail_duration_s=1.35,
                x_bounds=(0.5, 15.5), y_bounds=(0.5, 11.5), substeps=2,
            )
            self.assertEqual(fp_info["n_particles"], 120)
            self.assertEqual(fp_info["n_trail_pts"], 11)
            fp_data = np.load(fp_info["flow_particles_npz"])
            trails = fp_data["trails"]
            self.assertEqual(trails.shape, (5, 120, 11, 3))
            self.assertEqual(trails.dtype, np.float16)
            self.assertIn("speeds", fp_data)
            self.assertEqual(fp_data["speeds"].shape, (5, 120, 11))
            self.assertGreaterEqual(float(trails[:, :, :, 2].min()), 1.15)
            self.assertLessEqual(float(trails[:, :, :, 2].max()), 3.05)

    def test_flow_ribbons_q_criterion_and_periodic_sea(self) -> None:
        from PIL import Image
        from udblend.flow_vis import (
            export_flow_ribbons,
            export_q_criterion_meshes,
            export_sea_gust_sequence,
        )

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir()
            # Synthetic 3D vortex shear field (T=3, K=6, Y=14, X=18)
            T, K, Y, X = 3, 6, 14, 18
            xt = np.arange(X, dtype=np.float64) + 0.5
            yt = np.arange(Y, dtype=np.float64) + 0.5
            zt = np.array([0.5, 1.5, 2.5, 4.5, 6.5, 8.5], dtype=np.float64)
            zz, yy, xx = np.meshgrid(zt, yt, xt, indexing="ij")
            # Swirl vortex centered at (9, 7, 4.5) superimposed on mean WSW flow
            rx = xx - 9.0
            ry = yy - 7.0
            r2 = rx * rx + ry * ry
            gauss = np.exp(-r2 / 14.0)
            u_base = 4.0 - 2.2 * ry * gauss
            v_base = 1.2 + 2.2 * rx * gauss
            w_base = 0.6 * np.sin(0.4 * xx) * gauss
            u = np.broadcast_to(u_base.astype(np.float32), (T, K, Y, X)).copy()
            v = np.broadcast_to(v_base.astype(np.float32), (T, K, Y, X)).copy()
            w = np.broadcast_to(w_base.astype(np.float32), (T, K, Y, X)).copy()
            # Solid obstacle block
            u[:, :3, 4:7, 3:5] = 0.0
            v[:, :3, 4:7, 3:5] = 0.0
            w[:, :3, 4:7, 3:5] = 0.0
            kslices = {"time": np.array([0.0, 0.25, 0.5]), "xt": xt, "yt": yt, "zt": zt, "u": u, "v": v, "w": w}

            # 1. Seamless periodic sea gusts
            sg_info = export_sea_gust_sequence(kslices, out, y_max_sea_strip=10.0, substeps=2)
            self.assertTrue(sg_info["periodic_y_blended"])
            with Image.open(sg_info["sea_gusts_first"]) as im:
                arr = np.asarray(im, dtype=np.float32)
                # Top & bottom rows of C^1 periodic tile must match closely (zero seam!)
                edge_diff = float(np.mean(np.abs(arr[0] - arr[-1])))
                self.assertLess(edge_diff, 12.0)

            # 2. Unsteady time-integrated 3D twisting flow ribbons (rake-seeded RK4, building-occluded)
            fr_info = export_flow_ribbons(kslices, out, n_spine_nodes=24, ribbon_duration_s=1.0, substeps=2)
            self.assertEqual(fr_info["n_frames"], 5)
            self.assertEqual(fr_info["n_spine_nodes"], 24)
            self.assertEqual(fr_info["n_inside_building_verts"], 0)
            with np.load(fr_info["flow_ribbons_npz"]) as rd:
                self.assertEqual(rd["pos"].shape, (5, fr_info["n_ribbons"], 24, 3))
                self.assertEqual(rd["binorm"].shape, (5, fr_info["n_ribbons"], 24, 3))
                self.assertEqual(rd["speeds"].shape, (5, fr_info["n_ribbons"], 24))
                self.assertEqual(rd["alpha"].shape, (5, fr_info["n_ribbons"], 24))
                # Binormals should be unit-length
                bn_len = np.linalg.norm(rd["binorm"].astype(np.float32), axis=-1)
                np.testing.assert_allclose(bn_len, 1.0, atol=0.03)

            # 3. Feature-window Q-criterion vortex isosurface meshes
            q_info = export_q_criterion_meshes(
                kslices, out, frame_start=2, frame_end=4, q_percentile=75.0,
                smooth_sigma=0.5, min_component_voxels=3, substeps=2,
            )
            self.assertEqual(q_info["n_frames"], 3)
            self.assertGreater(q_info["mean_verts"], 0)
            self.assertGreater(q_info["mean_faces"], 0)
            qf = Path(q_info["q_iso_dir"]) / "q_0003.npz"
            self.assertTrue(qf.is_file())
            with np.load(qf) as qd:
                self.assertEqual(qd["verts"].ndim, 2)
                self.assertEqual(qd["faces"].shape[1], 3)
                self.assertEqual(len(qd["scalar"]), len(qd["verts"]))

    def test_roof_height_smoke_mask(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            case = tmp_p / "case"
            case.mkdir()

            # Build synthetic STL with a lower building (z=4.0 at x in [2..6], y in [2..6])
            # and a taller building (z=7.0 at x in [10..14], y in [2..6])
            low_b = trimesh.creation.box(extents=[4.0, 4.0, 4.0])
            low_b.apply_translation([4.0, 4.0, 2.0])
            tall_b = trimesh.creation.box(extents=[4.0, 4.0, 7.0])
            tall_b.apply_translation([12.0, 4.0, 3.5])
            stl_path = case / "geom.104.STL"
            trimesh.util.concatenate([low_b, tall_b]).export(stl_path)

            # Uniform 3D scalar field s1 = 1.0 everywhere on (16, 10, 10) grid
            nx, ny, nz = 16, 10, 10
            p = case / "ins_field.000.104.nc"
            with Dataset(p, "w") as ds:
                ds.createDimension("time", 1)
                ds.createDimension("zt", nz)
                ds.createDimension("yt", ny)
                ds.createDimension("xt", nx)
                ds.createVariable("time", "f4", ("time",))[:] = [1.0]
                ds.createVariable("zt", "f4", ("zt",))[:] = np.arange(nz, dtype=np.float32) + 0.5
                ds.createVariable("yt", "f4", ("yt",))[:] = np.arange(ny, dtype=np.float32) + 0.5
                ds.createVariable("xt", "f4", ("xt",))[:] = np.arange(nx, dtype=np.float32) + 0.5
                s1 = ds.createVariable("s1", "f4", ("time", "zt", "yt", "xt"))
                s1[0] = np.ones((nz, ny, nx), dtype=np.float32)

            out = tmp_p / "out"
            info = export_vdb_sequence(
                case,
                104,
                out,
                var_name="s1",
                substeps=1,
                scale_factor=1.0,
                clip_min=0.0,
                roof_mask_stl=stl_path,
                roof_fade_m=2.0,
                roof_margin_m=1.0,
                dry_run_npz_only=True,
            )
            self.assertTrue(info["roof_mask_applied"])
            f1 = np.load(out / "vdb" / "smoke_0001.npz")["density"]

            # Above low building (x=3.5, y=3.5 -> ix=3, iy=3, z_roof=4.0):
            # z=4.5..9.5 (k>=4) must be strictly 0.0; z=2.5 (k=2) in fade band (0..1); z=1.5 (k=1) == 1.0
            self.assertEqual(float(f1[3, 3, 4:].max()), 0.0)
            self.assertGreater(float(f1[3, 3, 2]), 0.05)
            self.assertLess(float(f1[3, 3, 2]), 0.95)
            self.assertAlmostEqual(float(f1[3, 3, 1]), 1.0, places=5)

            # Above tall building (x=11.5, y=3.5 -> ix=11, iy=3, z_roof=7.0):
            # z=7.5..9.5 (k>=7) must be strictly 0.0; z=5.5 (k=5) in fade band; z=4.5 (k=4) == 1.0
            self.assertEqual(float(f1[11, 3, 7:].max()), 0.0)
            self.assertGreater(float(f1[11, 3, 5]), 0.05)
            self.assertLess(float(f1[11, 3, 5]), 0.95)
            self.assertAlmostEqual(float(f1[11, 3, 4]), 1.0, places=5)

            # In free canyon air (x=8.5, y=8.5 -> ix=8, iy=8, dist > 1.0 m): untouched 1.0 at all heights!
            np.testing.assert_allclose(f1[8, 8, :], 1.0, atol=1e-5)

    def test_style_presets_and_colormaps(self) -> None:
        from udblend.styles import (
            apply_style_to_config,
            get_colormap,
            get_style_preset,
            list_colormaps,
            list_styles,
        )

        styles = list_styles()
        self.assertIn("udales-photoreal", styles)
        self.assertIn("udales-architectural", styles)
        self.assertIn("udales-dark", styles)

        cmaps = list_colormaps()
        self.assertIn("cp_coral_blue", cmaps)
        self.assertIn("temp_thermal", cmaps)

        for name in styles:
            preset = get_style_preset(name)
            # Cycles volume speckle guard: density_gamma must stay 1.0
            self.assertEqual(preset["smoke"]["density_gamma"], 1.0)
            # Unified facade & ground colormap + unlit ground emission active
            self.assertEqual(preset["pressure"]["colormap"], preset["pressure"]["ground_colormap"])
            self.assertGreater(preset["pressure"]["ground_emission_strength"], 0.0)
            # Persistent data enabled by default for GPU render farms
            self.assertTrue(preset["render"]["persistent_data"])

        # Deep-merge preserves user overrides while filling missing house-style sections
        user_cfg = {
            "render": {"resolution": [1280, 720], "samples": 32},
            "world": {"sun_elevation_deg": 25.0},
            "cameras": {"main": {"location": [0, -50, 20], "target": [0, 0, 5]}},
        }
        merged = apply_style_to_config(user_cfg, "udales-photoreal", colormap="temp_thermal")
        self.assertEqual(merged["render"]["resolution"], [1280, 720])
        self.assertEqual(merged["render"]["samples"], 32)
        self.assertEqual(merged["render"]["backend"], "OPTIX")
        self.assertEqual(merged["world"]["sun_elevation_deg"], 25.0)
        self.assertEqual(merged["world"]["sun_rotation_deg"], 140.0)
        self.assertIn("smoke", merged)
        self.assertIn("flow_ribbons", merged)
        self.assertEqual(merged["pressure"]["colormap"], get_colormap("temp_thermal"))
        self.assertEqual(merged["pressure"]["ground_colormap"], get_colormap("temp_thermal"))
        # Original user config must not be mutated
        self.assertNotIn("smoke", user_cfg)

        with self.assertRaises(KeyError):
            get_style_preset("nonexistent-style")
        with self.assertRaises(KeyError):
            get_colormap("nonexistent-cmap")

    def test_uniform_z_cap_inference_and_coastal_gating(self) -> None:
        from udblend.flow_vis import _build_uniform_z_interp, _infer_uniform_z_cap

        # Uniform 0.25 m up to z = 10.0 m, then stretched above -> cap inferred at 10.0 m
        zt_stretched = np.array([0.25, 0.50, 0.75, 1.0, 1.25, 1.75, 2.5, 4.0], dtype=np.float64)
        self.assertAlmostEqual(_infer_uniform_z_cap(zt_stretched), 1.25, places=6)
        z_uni, _, _, _ = _build_uniform_z_interp(zt_stretched, dz=0.25, z_max_cap=None)
        self.assertLessEqual(float(z_uni[-1]), 1.25 + 1e-6)

        # Purely uniform grid -> cap reaches full top of zt
        zt_uniform = np.array([0.5, 1.5, 2.5, 3.5, 4.5], dtype=np.float64)
        self.assertAlmostEqual(_infer_uniform_z_cap(zt_uniform), 4.5, places=6)

        # Coastal helpers (sea_gusts, sand_streaks) must be off by default in export_run
        import inspect
        from udblend.flow_vis import export_all_flow_vis

        sig_exp = inspect.signature(export_run)
        self.assertIs(sig_exp.parameters["enable_sea_gusts"].default, False)
        self.assertIs(sig_exp.parameters["enable_blowing_sand"].default, False)
        sig_fv = inspect.signature(export_all_flow_vis)
        self.assertIs(sig_fv.parameters["enable_sea_gusts"].default, False)
        self.assertIs(sig_fv.parameters["enable_blowing_sand"].default, False)


if __name__ == "__main__":
    unittest.main()
