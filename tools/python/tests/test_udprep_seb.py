"""Characterization tests for udprep.udprep_seb (SEBSection).

These pin the CURRENT behaviour of the surface-energy-balance preprocessing
section as a regression net ahead of the planned SEB redesign. They must PASS
against the code as-is; where current behaviour looks suspect it is asserted
verbatim and flagged in the review report rather than "fixed".
"""
import sys
import types
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import mock

import numpy as np

from _common import PYTHON_DIR  # noqa: F401  (kept for parity with sibling tests)

from udprep.udprep_seb import SEBSection, SPEC, DEFAULTS, FIELDS  # noqa: E402
from exceptions import DependencyError  # noqa: E402
from udbase_inputs.ncio import read_input_file  # noqa: E402
from udbase_inputs.schema import file_name, group_path, var_name  # noqa: E402


def make_seb_section(workdir, *, expnr="777", nfcts=3, lEB=False,
                     iwallmom=1, iwalltemp=1, iwallmoist=1, ltempeq=True,
                     facet_types=None, bldT=293.0, flrT=285.0, waterT=-1.0,
                     **field_overrides):
    """Build a SEBSection over a minimal stub sim.

    The SEB fields come from DEFAULTS (overridable); the run-condition gates
    (lEB / iwallmom / iwalltemp / iwallmoist / ltempeq), nfcts, facet_types,
    and boundary temperatures live on the stub sim, mirroring how other
    sections populate them. ``ltempeq`` is read only for the iwallmom==2
    neutral-wall fallback (issue #316).
    """
    workdir = Path(workdir)
    nm = workdir / f"namoptions.{expnr}"
    if not nm.is_file():
        nm.write_text(
            f"&RUN\niexpnr = {int(expnr)}\n/\n"
            "&DOMAIN\nitot = 4\njtot = 4\nktot = 4\nxlen = 16.0\nylen = 16.0\n/\n",
            encoding="ascii",
        )
    if facet_types is None and nfcts > 0:
        facet_types = np.ones(nfcts, dtype=np.int32)
    sim = SimpleNamespace(
        path=workdir,
        expnr=expnr,
        nfcts=nfcts,
        facet_types=facet_types,
        bldT=bldT,
        flrT=flrT,
        waterT=waterT,
        lEB=lEB,
        iwallmom=iwallmom,
        iwalltemp=iwalltemp,
        iwallmoist=iwallmoist,
        ltempeq=ltempeq,
    )
    values = {
        "facT": field_overrides.pop("facT", 288.0),
        "lfacTlyrs": field_overrides.pop("lfacTlyrs", False),
        "nfaclyrs": field_overrides.pop("nfaclyrs", 10),
        "facT_file": field_overrides.pop("facT_file", ""),
        "dtEB": field_overrides.pop("dtEB", 10.0),
    }
    values.update(field_overrides)
    section = SEBSection("seb", values, sim=sim, defaults=dict(values))
    return section, sim


def fake_netcdf_module(variables):
    """A stand-in netCDF4 module whose Dataset yields the given variables."""
    module = types.ModuleType("netCDF4")

    class _Dataset:
        def __init__(self, path, mode):
            self.variables = variables

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

    module.Dataset = _Dataset
    return module


class TestSEBSpecAndDefaults(unittest.TestCase):
    def test_spec_metadata_matches_section(self):
        self.assertEqual(SPEC.name, "seb")
        self.assertIs(SPEC.section_cls, SEBSection)
        self.assertEqual(set(SPEC.fields), set(FIELDS))

    def test_defaults_expose_expected_fields(self):
        self.assertEqual(
            set(FIELDS),
            {"facT", "lfacTlyrs", "nfaclyrs", "facT_file", "dtEB"},
        )
        self.assertEqual(DEFAULTS["facT"], 288.0)
        self.assertEqual(DEFAULTS["lfacTlyrs"], False)
        self.assertEqual(DEFAULTS["nfaclyrs"], 10)
        self.assertEqual(DEFAULTS["facT_file"], "")
        self.assertEqual(DEFAULTS["dtEB"], 10.0)

    def test_construction_proxies_field_values_to_sim(self):
        with TemporaryDirectory() as tmp:
            section, sim = make_seb_section(tmp, facT=295.0, lfacTlyrs=True)
            self.assertEqual(section.facT, 295.0)
            self.assertEqual(sim.facT, 295.0)
            self.assertTrue(section.lfacTlyrs)
            self.assertEqual(section.nfaclyrs, 10)


class TestWriteTfacinit(unittest.TestCase):
    def setUp(self):
        self.temp_dir = TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.workdir = Path(self.temp_dir.name)

    def test_writes_uniform_facet_temperature_file(self):
        # Mix building (>0), floor (-1), and water-body (-21) facets to verify
        # linear outdoor-to-indoor/deep profile and water override.
        facet_types = np.array([1, -1, -21, 2], dtype=np.int32)
        section, _ = make_seb_section(
            self.workdir,
            expnr="654",
            nfcts=4,
            nfaclyrs=3,
            facT=290.5,
            facet_types=facet_types,
            bldT=296.5,
            flrT=284.5,
            waterT=289.0,
        )
        section.write_Tfacinit()

        path = self.workdir / file_name("seb", "654")
        self.assertTrue(path.exists())
        kind, data, _ = read_input_file(path)
        self.assertEqual(kind, "seb")
        g_init = group_path("seb", "init")
        self.assertIn(g_init, data)
        off = data[g_init][var_name("seb", "init", "facnode_offset")]
        facT = data[g_init][var_name("seb", "init", "facT")]
        np.testing.assert_array_equal(off, np.array([0, 4, 8, 12, 16], dtype=np.int32))
        mat = facT.reshape(4, 4)
        # Building (type 1, 2): linear from 290.5 to bldT=296.5 across 3 layers
        np.testing.assert_allclose(mat[0], [290.5, 292.5, 294.5, 296.5])
        np.testing.assert_allclose(mat[3], [290.5, 292.5, 294.5, 296.5])
        # Floor (type -1): linear from 290.5 to flrT=284.5 across 3 layers
        np.testing.assert_allclose(mat[1], [290.5, 288.5, 286.5, 284.5])
        # Water body (type -21): uniform waterT=289.0 at all nodes
        np.testing.assert_allclose(mat[2], [289.0, 289.0, 289.0, 289.0])

    def test_water_override_falls_back_to_flrT_when_waterT_negative(self):
        facet_types = np.array([-21, 1], dtype=np.int32)
        section, _ = make_seb_section(
            self.workdir,
            expnr="654",
            nfcts=2,
            nfaclyrs=2,
            facT=292.0,
            facet_types=facet_types,
            bldT=296.0,
            flrT=286.0,
            waterT=-1.0,
        )
        section.write_Tfacinit()
        data = read_input_file(self.workdir / file_name("seb", "654"))[1]
        mat = data[group_path("seb", "init")][var_name("seb", "init", "facT")].reshape(2, 3)
        np.testing.assert_allclose(mat[0], [286.0, 286.0, 286.0])
        np.testing.assert_allclose(mat[1], [292.0, 294.0, 296.0])

    def test_nfcts_zero_raises(self):
        section, _ = make_seb_section(self.workdir, nfcts=0)
        with self.assertRaisesRegex(ValueError, "nfcts"):
            section.write_Tfacinit()

    def test_sim_none_raises(self):
        section = SEBSection("seb", dict(DEFAULTS), sim=None, defaults=dict(DEFAULTS))
        with self.assertRaisesRegex(ValueError, "UDBase"):
            section.write_Tfacinit()


class TestRunAllGating(unittest.TestCase):
    def setUp(self):
        self.temp_dir = TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.workdir = Path(self.temp_dir.name)

    def _seb_nc(self, expnr="777"):
        return self.workdir / file_name("seb", expnr)

    def _has_seb_init(self, expnr="777"):
        path = self._seb_nc(expnr)
        if not path.is_file():
            return False
        return group_path("seb", "init") in read_input_file(path)[1]

    def test_skips_when_no_facet_temperature_needed(self):
        # lEB False and no iwall*==2 -> section is a no-op.
        section, _ = make_seb_section(self.workdir)
        section.run_all()
        self.assertFalse(self._seb_nc().exists())

    def test_runs_when_lEB_enabled(self):
        section, _ = make_seb_section(self.workdir, lEB=True)
        section.run_all()
        self.assertTrue(self._has_seb_init())

    def test_runs_when_iwallmom_is_2(self):
        # #316: iwallmom==2 needs a facet temperature only for a *valid* combo
        # (ltempeq and iwalltemp != 1); otherwise the section falls back to a
        # neutral wall (iwallmom=3) and writes nothing. Use the valid
        # stability-wall config here; the fallback path is covered in
        # test_udprep_core.TestSEBSection.
        section, _ = make_seb_section(
            self.workdir, lEB=False, iwallmom=2, iwalltemp=3, ltempeq=True
        )
        section.run_all()
        self.assertTrue(self._has_seb_init())

    def test_runs_when_iwalltemp_is_2(self):
        section, _ = make_seb_section(self.workdir, lEB=False, iwalltemp=2)
        section.run_all()
        self.assertTrue(self._has_seb_init())

    def test_runs_when_iwallmoist_is_2(self):
        section, _ = make_seb_section(self.workdir, lEB=False, iwallmoist=2)
        section.run_all()
        self.assertTrue(self._has_seb_init())

    def test_lfacTlyrs_dispatches_to_layers_writer(self):
        section, _ = make_seb_section(self.workdir, lEB=True, lfacTlyrs=True)
        section.write_Tfacinit = mock.Mock()
        section.write_Tfacinit_layers = mock.Mock()
        section.run_all()
        section.write_Tfacinit_layers.assert_called_once_with()
        section.write_Tfacinit.assert_not_called()

    def test_default_dispatches_to_scalar_writer(self):
        section, _ = make_seb_section(self.workdir, lEB=True, lfacTlyrs=False)
        section.write_Tfacinit = mock.Mock()
        section.write_Tfacinit_layers = mock.Mock()
        section.run_all()
        section.write_Tfacinit.assert_called_once_with()
        section.write_Tfacinit_layers.assert_not_called()

    def test_run_all_sim_none_raises(self):
        section = SEBSection("seb", dict(DEFAULTS), sim=None, defaults=dict(DEFAULTS))
        with self.assertRaisesRegex(ValueError, "UDBase"):
            section.run_all()


class TestWriteTfacinitLayers(unittest.TestCase):
    def setUp(self):
        self.temp_dir = TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.workdir = Path(self.temp_dir.name)

    def test_writes_last_layer_temperatures(self):
        facT_path = self.workdir / "facT.nc"
        facT_path.write_bytes(b"placeholder")  # existence check only; Dataset mocked
        facet_types = np.array([1, -21, -1], dtype=np.int32)
        section, _ = make_seb_section(
            self.workdir,
            expnr="654",
            nfcts=3,
            nfaclyrs=3,
            lfacTlyrs=True,
            facT_file="facT.nc",
            facet_types=facet_types,
            bldT=295.0,
            flrT=285.0,
            waterT=288.5,
        )
        # T shape (nfcts=3, nlayers=3, ntimes=4); writer takes the last time slice Tfac[:, :, -1].
        Tfac = np.arange(36, dtype=float).reshape(3, 3, 4) + 280.0
        fake = fake_netcdf_module({"T": Tfac})
        with mock.patch.dict(sys.modules, {"netCDF4": fake}):
            section.write_Tfacinit_layers()

        out = self.workdir / file_name("seb", "654")
        self.assertTrue(out.exists())
        data = read_input_file(out)[1]
        g_init = group_path("seb", "init")
        off = data[g_init][var_name("seb", "init", "facnode_offset")]
        facT = data[g_init][var_name("seb", "init", "facT")].reshape(3, 4)
        np.testing.assert_array_equal(off, np.array([0, 4, 8, 12], dtype=np.int32))
        # Building facet: layers from Tfac[:, :, -1], inner boundary bldT
        np.testing.assert_allclose(facT[0, :3], Tfac[0, :, -1])
        self.assertAlmostEqual(facT[0, 3], 295.0)
        # Water facet (-21): all nodes overridden with waterT
        np.testing.assert_allclose(facT[1], np.full(4, 288.5))
        # Floor facet (-1): layers from Tfac[:, :, -1], deep boundary flrT
        np.testing.assert_allclose(facT[2, :3], Tfac[2, :, -1])
        self.assertAlmostEqual(facT[2, 3], 285.0)

    def test_missing_facT_file_field_raises(self):
        section, _ = make_seb_section(self.workdir, lfacTlyrs=True, facT_file="")
        with self.assertRaisesRegex(ValueError, "facT_file"):
            section.write_Tfacinit_layers()

    def test_nonexistent_facT_file_raises(self):
        section, _ = make_seb_section(
            self.workdir, lfacTlyrs=True, facT_file="does_not_exist.nc"
        )
        with self.assertRaises(FileNotFoundError):
            section.write_Tfacinit_layers()

    def test_missing_T_variable_raises(self):
        facT_path = self.workdir / "facT.nc"
        facT_path.write_bytes(b"placeholder")
        section, _ = make_seb_section(
            self.workdir, lfacTlyrs=True, facT_file="facT.nc"
        )
        fake = fake_netcdf_module({"S": np.zeros((2, 3, 4))})
        with mock.patch.dict(sys.modules, {"netCDF4": fake}):
            with self.assertRaisesRegex(ValueError, "'T'"):
                section.write_Tfacinit_layers()

    def test_T_variable_not_3d_raises(self):
        facT_path = self.workdir / "facT.nc"
        facT_path.write_bytes(b"placeholder")
        section, _ = make_seb_section(
            self.workdir, lfacTlyrs=True, facT_file="facT.nc"
        )
        fake = fake_netcdf_module({"T": np.zeros((2, 3))})
        with mock.patch.dict(sys.modules, {"netCDF4": fake}):
            with self.assertRaisesRegex(ValueError, "3D"):
                section.write_Tfacinit_layers()

    def test_T_variable_more_than_3d_raises(self):
        # P27: an explicit dimension check rejects >3D arrays that would
        # otherwise be silently mis-sliced by Tfac[:, :, -1].
        facT_path = self.workdir / "facT.nc"
        facT_path.write_bytes(b"placeholder")
        section, _ = make_seb_section(
            self.workdir, lfacTlyrs=True, facT_file="facT.nc"
        )
        fake = fake_netcdf_module({"T": np.zeros((2, 3, 4, 5))})
        with mock.patch.dict(sys.modules, {"netCDF4": fake}):
            with self.assertRaisesRegex(ValueError, "3D"):
                section.write_Tfacinit_layers()

    def test_missing_netcdf4_dependency_raises_dependency_error(self):
        facT_path = self.workdir / "facT.nc"
        facT_path.write_bytes(b"placeholder")
        section, _ = make_seb_section(
            self.workdir, lfacTlyrs=True, facT_file="facT.nc"
        )
        # Setting the module to None in sys.modules makes `import netCDF4` raise
        # ImportError, which the writer wraps as DependencyError.
        with mock.patch.dict(sys.modules, {"netCDF4": None}):
            with self.assertRaises(DependencyError):
                section.write_Tfacinit_layers()

    def test_sim_none_raises(self):
        section = SEBSection("seb", dict(DEFAULTS), sim=None, defaults=dict(DEFAULTS))
        with self.assertRaisesRegex(ValueError, "UDBase"):
            section.write_Tfacinit_layers()


if __name__ == "__main__":
    unittest.main()
