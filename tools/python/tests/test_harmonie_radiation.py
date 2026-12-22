"""Tests for HARMONIE radiation conversion helpers."""

import csv
from contextlib import redirect_stdout
from datetime import datetime
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import types
import unittest
from unittest import mock

import numpy as np
from netCDF4 import Dataset

from _common import PYTHON_DIR  # noqa: F401

from udbase_inputs.ncio import read_input_file
from udbase_inputs.schema import file_name, group_path, var_name
from udprep.harmonie_radiation import (
    ShortwaveAtmosphere,
    accumulated_flux_series,
    format_forecast_offset,
    generate_timedepsw_from_harmonie,
    interpolate_flux_to_times,
    map_atmosphere_to_facets,
    make_longwave_times,
    make_model_times,
    split_global_horizontal_erbs,
    write_timedeplw,
    write_timedepsw,
)
from udprep.radiation_timing import ShortwaveTimingRecorder, TimingSample


class FakeAccumulationReader:
    field = "ssrd"

    def __init__(self, values):
        self.values = values

    def mean_accumulation(self, offset_seconds):
        return self.values[offset_seconds]


class TestHarmonieRadiationTimes(unittest.TestCase):
    def test_format_forecast_offset(self):
        self.assertEqual(format_forecast_offset(18 * 3600), "0018h00m00s")
        self.assertEqual(format_forecast_offset(18 * 3600 + 15 * 60), "0018h15m00s")
        self.assertEqual(format_forecast_offset(48 * 3600), "0048h00m00s")

    def test_make_model_times_uses_nt_when_available(self):
        np.testing.assert_allclose(make_model_times(108060.0, 600.0, 181)[[0, -1]], [0.0, 108000.0])
        self.assertEqual(make_model_times(108060.0, 600.0, 181).size, 181)

    def test_make_longwave_times_preserves_hourly_case_300_style(self):
        times = make_longwave_times(108060.0, 31)
        self.assertEqual(times.size, 31)
        np.testing.assert_allclose(times[[0, -1]], [0.0, 108000.0])


class TestAccumulatedFluxSeries(unittest.TestCase):
    def test_differences_accumulated_energy_to_flux(self):
        reader = FakeAccumulationReader(
            {
                900: 9000.0,
                1800: 27000.0,
                2700: 54000.0,
                3600: 90000.0,
            }
        )
        times, fluxes = accumulated_flux_series(
            reader,
            start_offset_seconds=1800,
            end_offset_seconds=3600,
            difference_interval_seconds=900,
        )
        np.testing.assert_allclose(times, [0.0, 900.0, 1800.0])
        np.testing.assert_allclose(fluxes, [20.0, 30.0, 40.0])

    def test_cycle_start_uses_zero_previous_accumulation(self):
        reader = FakeAccumulationReader(
            {
                0: 0.0,
                900: 9000.0,
                1800: 27000.0,
            }
        )
        times, fluxes = accumulated_flux_series(
            reader,
            start_offset_seconds=0,
            end_offset_seconds=1800,
            difference_interval_seconds=900,
        )
        np.testing.assert_allclose(times, [0.0, 900.0, 1800.0])
        np.testing.assert_allclose(fluxes, [0.0, 10.0, 20.0])

    def test_clamps_tiny_negative_accumulation_noise(self):
        reader = FakeAccumulationReader({900: 1000.0, 1800: 999.5})
        _, fluxes = accumulated_flux_series(
            reader,
            start_offset_seconds=1800,
            end_offset_seconds=1800,
            difference_interval_seconds=900,
        )
        np.testing.assert_allclose(fluxes, [0.0])

    def test_interpolates_native_flux_to_target_times(self):
        source_times = np.array([0.0, 900.0, 1800.0])
        source_fluxes = np.array([0.0, 90.0, 180.0])
        target_times = np.array([0.0, 600.0, 1200.0, 1800.0])
        np.testing.assert_allclose(
            interpolate_flux_to_times(source_times, source_fluxes, target_times),
            [0.0, 60.0, 120.0, 180.0],
        )


class TestErbsSplit(unittest.TestCase):
    def test_zero_or_nighttime_has_no_shortwave(self):
        when = datetime(2023, 8, 21, 0)
        self.assertEqual(split_global_horizontal_erbs(0.0, 45.0, when), (0.0, 0.0))
        self.assertEqual(split_global_horizontal_erbs(100.0, 95.0, when), (0.0, 0.0))

    def test_split_conserves_global_horizontal_irradiance(self):
        when = datetime(2023, 8, 21, 12)
        ghi = 650.0
        zenith = 35.0
        dni, dsky = split_global_horizontal_erbs(ghi, zenith, when)
        reconstructed = dni * np.cos(np.radians(zenith)) + dsky
        self.assertGreater(dni, 0.0)
        self.assertGreater(dsky, 0.0)
        self.assertLessEqual(dsky, ghi)
        self.assertAlmostEqual(reconstructed, ghi, places=10)

    def test_very_low_sun_is_treated_as_diffuse(self):
        when = datetime(2023, 8, 21, 20)
        self.assertEqual(
            split_global_horizontal_erbs(25.0, 89.9, when, min_direct_cos_zenith=0.01),
            (0.0, 25.0),
        )


def _write_minimal_case_with_seb(case_dir: Path, expnr: str = "300") -> None:
    import udbase
    from udprep.udprep_ibm import IBMSection

    (case_dir / f"namoptions.{expnr}").write_text(
        f"&RUN\niexpnr = {int(expnr)}\n/\n"
        "&DOMAIN\nitot = 4\njtot = 4\nktot = 4\nxlen = 16.0\nylen = 16.0\n/\n"
        "&WALLS\nlEB = .true.\n/\n",
        encoding="ascii",
    )
    row = np.array([[1, 0, 0.05, 0.00035, 0.5, 0.85, 0.1, 2e6, 1.0, 4e-7, 4e-7]], dtype=float)
    udbase.write_input_groups(
        case_dir,
        "seb",
        {group_path("seb", "materials"): IBMSection._build_materials_group(row, 1)},
        expnr=expnr,
    )


class TestLongwaveWriter(unittest.TestCase):
    def test_write_timedeplw_format(self):
        with TemporaryDirectory() as tmp:
            case_dir = Path(tmp)
            (case_dir / "namoptions.300").write_text(
                "&RUN\niexpnr = 300\n/\n"
                "&DOMAIN\nitot = 4\njtot = 4\nktot = 4\nxlen = 16.0\nylen = 16.0\n/\n",
                encoding="ascii",
            )
            out = write_timedeplw(
                case_dir / file_name("seb_forcing", "300"),
                np.array([0.0, 3600.0]),
                np.array([300.0, 301.25]),
                overwrite=False,
            )
            self.assertEqual(out, case_dir / file_name("seb_forcing", "300"))
            kind, data, _ = read_input_file(out)
            self.assertEqual(kind, "seb_forcing")
            g_lw = group_path("seb_forcing", "lw")
            np.testing.assert_allclose(
                data[g_lw][var_name("seb_forcing", "lw", "time_lw")], [0.0, 3600.0]
            )
            np.testing.assert_allclose(
                data[g_lw][var_name("seb_forcing", "lw", "skyLW")], [300.0, 301.25]
            )
            with self.assertRaises(FileExistsError):
                write_timedeplw(out, np.array([0.0]), np.array([300.0]), overwrite=False)


class TestShortwaveWriters(unittest.TestCase):
    def test_write_timedepsw_format(self):
        with TemporaryDirectory() as tmp:
            case_dir = Path(tmp)
            _write_minimal_case_with_seb(case_dir, "300")
            knet = np.array([[1.25, 2.5], [3.75, 5.0]])
            out = write_timedepsw(
                case_dir / file_name("seb_forcing", "300"),
                np.array([0.0, 60.0]),
                knet,
                overwrite=False,
            )
            self.assertEqual(out, case_dir / file_name("seb_forcing", "300"))
            kind, data, _ = read_input_file(out)
            self.assertEqual(kind, "seb_forcing")
            g_sw = group_path("seb_forcing", "sw")
            np.testing.assert_allclose(
                data[g_sw][var_name("seb_forcing", "sw", "time_sw")], [0.0, 60.0]
            )
            np.testing.assert_allclose(
                data[g_sw][var_name("seb_forcing", "sw", "netsw")], knet.T
            )
            with self.assertRaises(FileExistsError):
                write_timedepsw(out, np.array([0.0, 60.0]), knet, overwrite=False)

    def test_generate_timedepsw_writes_matching_netsw(self):
        with TemporaryDirectory() as tmp:
            case_dir = Path(tmp) / "300"
            case_dir.mkdir()
            case_dir = case_dir.resolve()
            _write_minimal_case_with_seb(case_dir, "300")
            prep = types.SimpleNamespace(
                sim=types.SimpleNamespace(path=case_dir, expnr="300"),
                radiation=types.SimpleNamespace(
                    year=2023, month=8, day=21, hour=0, minute=0, second=0
                ),
            )
            atmosphere = ShortwaveAtmosphere(
                times=np.array([0.0, 10.0]),
                ghi=np.array([100.0, 110.0]),
                dni=np.array([80.0, 90.0]),
                dsky=np.array([20.0, 20.0]),
                zenith=np.array([30.0, 31.0]),
                azimuth_local=np.array([180.0, 181.0]),
            )
            sdir = np.array([[1.0, 2.0], [3.0, 4.0]])
            knet = np.array([[10.0, 11.0], [20.0, 21.0]])

            with (
                mock.patch("udprep.udprep.UDPrep", return_value=prep),
                mock.patch(
                    "udprep.harmonie_radiation.prepare_harmonie_ssrd_atmosphere",
                    return_value=(atmosphere, types.SimpleNamespace(mask_points=4)),
                ),
                mock.patch(
                    "udprep.harmonie_radiation.map_atmosphere_to_facets",
                    return_value=(sdir, knet, None),
                ),
            ):
                result = generate_timedepsw_from_harmonie(
                    case_dir=case_dir,
                    nwp_root=Path(tmp),
                    write_sdir_nc=False,
                    verbose=False,
                    timing_prefix=case_dir / "benchmark",
                )

            expected_sf = case_dir / file_name("seb_forcing", "300")
            self.assertEqual(result.timedepsw_path, expected_sf)
            self.assertEqual(result.netsw_path, expected_sf)
            self.assertEqual(result.shortwave_forcing_path, case_dir / "shortwave_forcing.300.nc")
            with Dataset(result.shortwave_forcing_path) as archive:
                for name, expected in (
                    ("time", atmosphere.times),
                    ("ghi", atmosphere.ghi),
                    ("dni", atmosphere.dni),
                    ("dsky", atmosphere.dsky),
                    ("solar_zenith", atmosphere.zenith),
                    ("solar_azimuth_local", atmosphere.azimuth_local),
                ):
                    np.testing.assert_array_equal(archive.variables[name][:], expected)
                self.assertEqual(archive.simulation_start, "2023-08-21T00:00:00")
                self.assertIn("Erbs", archive.source)
            sf_data = read_input_file(expected_sf)[1]
            g_sw = group_path("seb_forcing", "sw")
            np.testing.assert_allclose(
                sf_data[g_sw][var_name("seb_forcing", "sw", "time_sw")], atmosphere.times
            )
            np.testing.assert_allclose(
                sf_data[g_sw][var_name("seb_forcing", "sw", "netsw")], knet.T
            )
            np.testing.assert_allclose(
                sf_data[g_sw][var_name("seb_forcing", "sw", "netsw")][0], knet[:, 0]
            )
            summary = json.loads(
                (case_dir / "benchmark.summary.json").read_text(encoding="ascii")
            )
            self.assertEqual(summary["status"], "completed")
            self.assertEqual(summary["outputs"]["shortwave_forcing"], str(result.shortwave_forcing_path))
            self.assertIn("total_wall_seconds", summary)


class TestShortwaveTiming(unittest.TestCase):
    @staticmethod
    def _nighttime_mapping_fixture():
        class FakeRadiation:
            lEB = False
            maxD = 96.0
            year, month, day = 2023, 8, 20
            hour, minute, second = 18, 0, 0
            timezone = 0.0

            @staticmethod
            def _shortwave_method():
                return "scanline_f2py", 0.5

        sim = types.SimpleNamespace(
            geom=types.SimpleNamespace(
                stl=types.SimpleNamespace(
                    face_normals=np.array([[0.0, 0.0, 1.0]])
                )
            ),
            assign_prop_to_fac=lambda _name: np.array([0.2]),
        )
        prep = types.SimpleNamespace(sim=sim, radiation=FakeRadiation())
        atmosphere = ShortwaveAtmosphere(
            times=np.array([0.0]),
            ghi=np.array([0.0]),
            dni=np.array([0.0]),
            dsky=np.array([0.0]),
            zenith=np.array([100.0]),
            azimuth_local=np.array([180.0]),
        )
        return prep, atmosphere

    def test_progress_detail_follows_timing_and_quiet_controls(self):
        prep, atmosphere = self._nighttime_mapping_fixture()

        concise_stream = io.StringIO()
        with redirect_stdout(concise_stream):
            map_atmosphere_to_facets(prep, atmosphere, verbose=True)
        concise = concise_stream.getvalue()
        self.assertIn("[start   1/1]", concise)
        self.assertIn("[done   1/1] mode=night", concise)
        self.assertIn("wall=", concise)
        self.assertNotIn("GHI=", concise)
        self.assertNotIn("cpu=", concise)
        self.assertNotIn("peak_rss=", concise)
        self.assertNotIn("pid=", concise)

        with TemporaryDirectory() as tmp:
            detailed_recorder = ShortwaveTimingRecorder(
                Path(tmp) / "detailed", metadata={}, overwrite=False
            )
            detailed_stream = io.StringIO()
            with redirect_stdout(detailed_stream):
                map_atmosphere_to_facets(
                    prep,
                    atmosphere,
                    verbose=True,
                    timing=detailed_recorder,
                )
            detailed_recorder.finish(
                status="completed", total=TimingSample(1.0, 1.0, 10.0)
            )
            detailed = detailed_stream.getvalue()
            self.assertIn("GHI=", detailed)
            self.assertIn("cpu=", detailed)
            self.assertIn("peak_rss=", detailed)
            self.assertIn("pid=", detailed)

            quiet_recorder = ShortwaveTimingRecorder(
                Path(tmp) / "quiet", metadata={}, overwrite=False
            )
            quiet_stream = io.StringIO()
            with redirect_stdout(quiet_stream):
                map_atmosphere_to_facets(
                    prep,
                    atmosphere,
                    verbose=False,
                    timing=quiet_recorder,
                )
            quiet_recorder.finish(
                status="completed", total=TimingSample(1.0, 1.0, 10.0)
            )
            self.assertEqual(quiet_stream.getvalue(), "")
            with (Path(tmp) / "quiet.timestamps.csv").open(
                "r", encoding="ascii", newline=""
            ) as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 1)

    def test_recorder_flushes_timestamp_csv_and_summary(self):
        with TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "baseline"
            recorder = ShortwaveTimingRecorder(
                prefix,
                metadata={"experiment": "302"},
                overwrite=False,
            )
            recorder.record_stage("load", TimingSample(1.0, 0.5, 12.0))
            recorder.record_timestamp(
                {
                    "index": 1,
                    "total": 2,
                    "model_time_seconds": 0.0,
                    "mode": "night",
                    "step_wall_seconds": 0.01,
                    "step_cpu_seconds": 0.01,
                }
            )

            with Path(f"{prefix}.timestamps.csv").open(
                "r", encoding="ascii", newline=""
            ) as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["mode"], "night")

            running = json.loads(
                Path(f"{prefix}.summary.json").read_text(encoding="ascii")
            )
            self.assertEqual(running["status"], "running")
            self.assertEqual(running["timestamps_completed"], 1)

            recorder.finish(
                status="completed",
                total=TimingSample(2.0, 1.0, 13.0),
            )
            completed = json.loads(
                Path(f"{prefix}.summary.json").read_text(encoding="ascii")
            )
            self.assertEqual(completed["status"], "completed")
            self.assertEqual(completed["peak_rss_mib"], 13.0)

    def test_facet_mapping_timing_preserves_results_and_classifies_steps(self):
        class FakeRadiation:
            lEB = False
            maxD = 96.0
            year, month, day = 2023, 8, 20
            hour, minute, second = 18, 0, 0
            timezone = 0.0

            @staticmethod
            def _shortwave_method():
                return "scanline_f2py", 0.5

            @staticmethod
            def _compute_knet(*_args, timing=None, **_kwargs):
                if timing is not None:
                    timing.update(
                        direct_wall_seconds=0.1,
                        direct_cpu_seconds=0.1,
                        net_wall_seconds=0.01,
                        net_cpu_seconds=0.01,
                    )
                return np.array([10.0, 20.0]), np.array([8.0, 16.0]), None

        sim = types.SimpleNamespace(
            geom=types.SimpleNamespace(
                stl=types.SimpleNamespace(
                    face_normals=np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]])
                )
            ),
            assign_prop_to_fac=lambda _name: np.array([0.2, 0.2]),
        )
        prep = types.SimpleNamespace(sim=sim, radiation=FakeRadiation())
        atmosphere = ShortwaveAtmosphere(
            times=np.array([0.0, 10.0, 20.0]),
            ghi=np.array([450.0, 50.0, 0.0]),
            dni=np.array([500.0, 0.0, 0.0]),
            dsky=np.array([100.0, 50.0, 0.0]),
            zenith=np.array([45.0, 95.0, 100.0]),
            azimuth_local=np.array([180.0, 190.0, 200.0]),
        )

        untimed = map_atmosphere_to_facets(prep, atmosphere, verbose=False)
        with TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "mapping"
            recorder = ShortwaveTimingRecorder(prefix, metadata={}, overwrite=False)
            timed = map_atmosphere_to_facets(
                prep, atmosphere, verbose=False, timing=recorder
            )
            recorder.finish(
                status="completed",
                total=TimingSample(1.0, 1.0, 10.0),
            )
            with Path(f"{prefix}.timestamps.csv").open(
                "r", encoding="ascii", newline=""
            ) as handle:
                rows = list(csv.DictReader(handle))

        np.testing.assert_array_equal(timed[0], untimed[0])
        np.testing.assert_array_equal(timed[1], untimed[1])
        self.assertIsNone(timed[2])
        self.assertEqual([row["mode"] for row in rows], ["direct", "diffuse", "night"])
        self.assertEqual(float(rows[0]["direct_wall_seconds"]), 0.1)
        self.assertGreaterEqual(float(rows[1]["net_wall_seconds"]), 0.0)

    def test_facet_checkpoints_resume_without_recomputation(self):
        class FakeRadiation:
            lEB = False
            maxD = 96.0
            calls = 0

            @staticmethod
            def _shortwave_method():
                return "scanline_f2py", 0.5

            def _compute_knet(self, *_args, timing=None, **_kwargs):
                self.calls += 1
                return np.array([10.0, 20.0]), np.array([8.0, 16.0]), None

        radiation = FakeRadiation()
        sim = types.SimpleNamespace(
            geom=types.SimpleNamespace(
                stl=types.SimpleNamespace(
                    face_normals=np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]])
                )
            ),
            assign_prop_to_fac=lambda _name: np.array([0.2, 0.2]),
        )
        prep = types.SimpleNamespace(sim=sim, radiation=radiation)
        atmosphere = ShortwaveAtmosphere(
            times=np.array([0.0, 10.0]),
            ghi=np.array([450.0, 0.0]),
            dni=np.array([500.0, 0.0]),
            dsky=np.array([100.0, 0.0]),
            zenith=np.array([45.0, 100.0]),
            azimuth_local=np.array([180.0, 200.0]),
        )

        with TemporaryDirectory() as tmp:
            checkpoint_dir = Path(tmp) / "checkpoints"
            first = map_atmosphere_to_facets(
                prep,
                atmosphere,
                verbose=False,
                checkpoint_dir=checkpoint_dir,
            )
            self.assertEqual(radiation.calls, 1)
            self.assertEqual(len(list(checkpoint_dir.glob("step_*.npz"))), 2)

            second = map_atmosphere_to_facets(
                prep,
                atmosphere,
                verbose=False,
                checkpoint_dir=checkpoint_dir,
                resume=True,
            )

        self.assertEqual(radiation.calls, 1)
        np.testing.assert_array_equal(second[0], first[0])
        np.testing.assert_array_equal(second[1], first[1])

    @unittest.skipUnless(
        "fork" in __import__("multiprocessing").get_all_start_methods(),
        "parallel facet mapping requires multiprocessing fork support",
    )
    def test_parallel_facet_mapping_matches_serial(self):
        class FakeRadiation:
            lEB = False
            maxD = 96.0

            @staticmethod
            def _shortwave_method():
                return "scanline_f2py", 0.5

            @staticmethod
            def _compute_knet(*_args, timing=None, **_kwargs):
                return np.array([10.0, 20.0]), np.array([8.0, 16.0]), None

        sim = types.SimpleNamespace(
            geom=types.SimpleNamespace(
                stl=types.SimpleNamespace(
                    face_normals=np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]])
                )
            ),
            assign_prop_to_fac=lambda _name: np.array([0.2, 0.2]),
        )
        prep = types.SimpleNamespace(sim=sim, radiation=FakeRadiation())
        atmosphere = ShortwaveAtmosphere(
            times=np.array([0.0, 10.0, 20.0]),
            ghi=np.array([450.0, 50.0, 0.0]),
            dni=np.array([500.0, 0.0, 0.0]),
            dsky=np.array([100.0, 50.0, 0.0]),
            zenith=np.array([45.0, 95.0, 100.0]),
            azimuth_local=np.array([180.0, 190.0, 200.0]),
        )

        serial = map_atmosphere_to_facets(prep, atmosphere, verbose=False)
        parallel = map_atmosphere_to_facets(
            prep, atmosphere, verbose=False, workers=2
        )

        np.testing.assert_array_equal(parallel[0], serial[0])
        np.testing.assert_array_equal(parallel[1], serial[1])
        self.assertIsNone(parallel[2])


if __name__ == "__main__":
    unittest.main()
