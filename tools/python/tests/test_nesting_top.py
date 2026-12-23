"""Unit tests T1--T12 of the nested top (nesting v2, design case C, schema 3).

The top is a fifth, optional, controlled face: ``u_top``/``v_top``/``w_top``
over the whole child plan, ``nzone_top + 1`` levels each, the ``u``/``v``
ghost centre above the lid last.  Each test isolates one mechanism:

============ ============================================================
 T1           top-slab geometry: shapes, dimensions, indices, coordinates
 T2           schema 3 round trip, with and without a top, both back-ends
 T3           schema 1 and 2 files still write and read; schema < 3 refuses a top
 T4           five-face flux: the correction zeroes Phi, the lid included
 T5           fluid_top_area and a partially solid lid
 T6           diagnostics: correction report and cadence see the lid
 T7           sync_initial_condition with a non-zero lid
 T8           the streaming writer equals the whole-record path
 T9           child lower than the parent: the r = 1 cut is the parent itself
 T10          the parent must reach above the child lid
 T11          refinement: slabs_from_parent == cut of interpolate_child_fields
 T12          analytic fixture with a top
============ ============================================================
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from netCDF4 import Dataset

TESTS_DIR = Path(__file__).resolve().parent
if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

from _common import PYTHON_DIR  # noqa: E402

if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from exceptions import ConfigurationError  # noqa: E402

from udprep.nesting import (  # noqa: E402
    COMPONENTS,
    FACES,
    REQUIRED_GLOBAL_ATTRIBUTES_V3,
    SCHEMA_VERSION,
    STAGGER,
    TOP_FACE,
    TOP_VARIABLES,
    FaceMasks,
    NestGrid,
    NestingData,
    NestingSchemaError,
    NestingWriter,
    analytic_field,
    analytic_initial_fields,
    analytic_slabs,
    apply_divergence_correction,
    boundary_faces,
    cadence_courant,
    correction_report,
    discrete_divergence,
    face_masks_from_ibm,
    fluid_face_area,
    fluid_lateral_area,
    fluid_top_area,
    ghost_extended_grid,
    interpolate_child_fields,
    nesting_data_from_parent,
    net_volume_flux,
    read_nesting_file,
    slab_shape,
    slabs_from_fields,
    slabs_from_parent,
    sync_initial_condition,
    top_coordinates,
    top_dimensions,
    top_indices,
    top_shape,
    top_z_coordinates,
    validate_nesting_file,
    verify_stored_residual,
    write_analytic_nesting_file,
    write_nesting_file,
)


def stretched_grid(itot=8, jtot=6, ktot=5):
    """Non-cubic (itot != jtot, so a transposed lid mask shows), stretched vertical."""
    xh = np.linspace(0.0, 80.0, itot + 1)
    yh = np.linspace(0.0, 30.0, jtot + 1)
    zh = np.cumsum(np.concatenate(([0.0], 1.0 + np.arange(ktot) ** 1.5)))
    return NestGrid.from_faces(xh, yh, zh)


def random_top_data(nzone=3, nzone_top=2, ntime=3, seed=11, rho=True, **kwargs):
    """Random slabs on all five faces; density varies unless ``rho`` is off."""
    rng = np.random.default_rng(seed)
    grid = kwargs.pop("grid", None) or stretched_grid()
    slabs = {}
    for face in FACES:
        for component in COMPONENTS:
            slabs[f"{component}_{face}"] = rng.normal(
                size=(ntime,) + slab_shape(grid, nzone, face, component))
    for component in COMPONENTS:
        slabs[f"{component}_{TOP_FACE}"] = rng.normal(
            size=(ntime,) + top_shape(grid, nzone_top, component))
    if rho:
        kwargs.setdefault("rhobf", 1.2 * np.exp(-grid.zf / 8000.0))
        kwargs.setdefault("rhobh", 1.2 * np.exp(-grid.zh / 8000.0))
    return NestingData(grid=grid, nzone=nzone, times=60.0 * np.arange(ntime), slabs=slabs,
                       parent_dx=20.0, parent_dt=60.0, nzone_top=nzone_top, **kwargs)


def lateral_only(data):
    """The same data without the top, for comparisons with the four-face path."""
    return NestingData(grid=data.grid, nzone=data.nzone, times=data.times.copy(),
                       slabs={k: v.copy() for k, v in data.slabs.items()
                              if k not in TOP_VARIABLES},
                       rhobf=data.rhobf, rhobh=data.rhobh, parent_dx=data.parent_dx,
                       parent_dt=data.parent_dt)


class _TmpCase(unittest.TestCase):
    def setUp(self):
        self._tmp = TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)


# --------------------------------------------------------------------------- #
# T1 -- geometry
# --------------------------------------------------------------------------- #


class TestT1TopGeometry(unittest.TestCase):

    def test_shapes_and_dimensions(self):
        grid = stretched_grid()
        self.assertEqual(top_dimensions("u"), ("yf", "xh", "nzt"))
        self.assertEqual(top_dimensions("v"), ("yh", "xf", "nzt"))
        self.assertEqual(top_dimensions("w"), ("yf", "xf", "nzt"))
        self.assertEqual(top_shape(grid, 2, "u"), (6, 9, 3))
        self.assertEqual(top_shape(grid, 2, "v"), (7, 8, 3))
        self.assertEqual(top_shape(grid, 2, "w"), (6, 8, 3))

    def test_index_convention(self):
        """Level m = 1..nzt is child k = ktot - nzone_top + m (1-based)."""
        grid = stretched_grid()
        ktot = grid.ktot
        for nzone_top in (1, 2, ktot):
            k0 = top_indices(grid, nzone_top, "w")
            m = np.arange(1, nzone_top + 2)
            np.testing.assert_array_equal(k0 + 1, ktot - nzone_top + m)
        with self.assertRaises(ConfigurationError):
            top_indices(grid, 0, "w")
        with self.assertRaises(ConfigurationError):
            top_indices(grid, ktot + 1, "w")

    def test_z_coordinates_end_on_the_ghost_centre_and_the_lid(self):
        grid = stretched_grid()
        zt, zm = top_z_coordinates(grid, 2)
        np.testing.assert_array_equal(zt[:-1], grid.zf[-2:])
        self.assertEqual(zt[-1], 2.0 * grid.zh[-1] - grid.zf[-1])
        np.testing.assert_array_equal(zm, grid.zh[-3:])

    def test_ghost_extended_grid(self):
        grid = stretched_grid()
        ext = ghost_extended_grid(grid)
        np.testing.assert_array_equal(ext.zh[:-1], grid.zh)
        np.testing.assert_array_equal(ext.zf[:-1], grid.zf)
        self.assertEqual(ext.zf[-1], 2.0 * grid.zh[-1] - grid.zf[-1])
        self.assertAlmostEqual(ext.zh[-1] - ext.zh[-2], grid.dzf[-1], places=12)
        self.assertAlmostEqual(0.5 * (ext.zh[-1] + ext.zh[-2]), ext.zf[-1], places=12)

    def test_analytic_slab_values(self):
        """Every stored point is the analytic field at its (x, y, z); the u/v
        ghost level is the field at 2 zh - zf, w's last level at the lid."""
        grid = stretched_grid()
        t = 30.0
        slabs = analytic_slabs(grid, 2, [0.0, t], nzone_top=2)
        for component in COMPONENTS:
            arr = slabs[f"{component}_{TOP_FACE}"]
            self.assertEqual(arr.shape, (2,) + top_shape(grid, 2, component))
            xs, ys, zs = top_coordinates(grid, 2, component)
            j, i = 1, 2
            for m in range(3):
                self.assertEqual(arr[1, j, i, m],
                                 analytic_field(component, xs[i], ys[j], zs[m], t))
        ghost = 2.0 * grid.zh[-1] - grid.zf[-1]
        self.assertEqual(slabs["u_top"][1, 3, 4, -1],
                         analytic_field("u", grid.xh[4], grid.yf[3], ghost, t))
        self.assertEqual(slabs["w_top"][1, 3, 4, -1],
                         analytic_field("w", grid.xf[4], grid.yf[3], grid.zh[-1], t))
        no_top = analytic_slabs(grid, 2, [0.0, t])
        self.assertFalse(any(name in no_top for name in TOP_VARIABLES))

    def test_slabs_from_fields_cuts_the_top(self):
        grid = stretched_grid()
        ext = ghost_extended_grid(grid)
        fields = analytic_initial_fields(ext, 0.0)
        slabs = slabs_from_fields(grid, 2, fields["u"], fields["v"], fields["w"], nzone_top=2)
        reference = analytic_slabs(grid, 2, [0.0], nzone_top=2)
        for name, arr in reference.items():
            np.testing.assert_array_equal(slabs[name], arr[0], err_msg=name)


# --------------------------------------------------------------------------- #
# T2 -- schema 3 round trip
# --------------------------------------------------------------------------- #


class TestT2SchemaThreeRoundTrip(_TmpCase):

    def test_default_schema_is_four(self):
        # schema 4 (v2 WP7, scalars) is schema 3 plus the scalars attributes
        self.assertEqual(SCHEMA_VERSION, 4)

    def test_round_trip_without_top(self):
        data = lateral_only(random_top_data())
        apply_divergence_correction(data)
        path = write_nesting_file(self.tmp / "a.nc", data)
        attrs = validate_nesting_file(path)
        for key in REQUIRED_GLOBAL_ATTRIBUTES_V3:
            self.assertIn(key, attrs)
        self.assertEqual(int(attrs["udales_nesting_schema"]), SCHEMA_VERSION)
        self.assertEqual(int(attrs["has_top"]), 0)
        self.assertEqual(int(attrs["nzone_top"]), 0)
        self.assertEqual(float(attrs["fluid_top_area"]), 0.0)
        with Dataset(path) as ds:
            self.assertNotIn("nzt", ds.dimensions)
            for name in TOP_VARIABLES + ("zt_top", "zm_top"):
                self.assertNotIn(name, ds.variables)
        back = read_nesting_file(path)
        self.assertEqual(back.nzone_top, 0)
        self.assertFalse(back.has_top)
        for name in data.slabs:
            self.assertEqual(back.slabs[name].tobytes(), data.slabs[name].tobytes(), name)

    def test_round_trip_with_top(self):
        data = random_top_data()
        apply_divergence_correction(data)
        for backend, name in (("netcdf", "b.nc"), ("raw", "b.dat")):
            with self.subTest(backend=backend):
                path = write_nesting_file(self.tmp / name, data)
                if backend == "netcdf":
                    attrs = validate_nesting_file(path)
                    self.assertEqual(int(attrs["has_top"]), 1)
                    self.assertEqual(int(attrs["nzone_top"]), 2)
                    self.assertEqual(float(attrs["fluid_top_area"]),
                                     data.grid.xlen * data.grid.ylen)
                    with Dataset(path) as ds:
                        self.assertEqual(len(ds.dimensions["nzt"]), 3)
                        zt, zm = top_z_coordinates(data.grid, 2)
                        np.testing.assert_array_equal(ds.variables["zt_top"][:], zt)
                        np.testing.assert_array_equal(ds.variables["zm_top"][:], zm)
                        for component in COMPONENTS:
                            var = ds.variables[f"{component}_top"]
                            self.assertEqual(tuple(var.dimensions),
                                             ("time",) + top_dimensions(component))
                            self.assertEqual(var.stagger, STAGGER[component])
                            chunks = var.chunking()
                            self.assertEqual(chunks[0], 1)
                            self.assertEqual(chunks[3], 3)
                back = read_nesting_file(path)
                self.assertEqual(back.nzone_top, 2)
                for vname in data.slabs:
                    self.assertEqual(back.slabs[vname].tobytes(),
                                     data.slabs[vname].tobytes(), vname)
                np.testing.assert_array_equal(back.flux_residual, data.flux_residual)
                self.assertEqual(back.fluid_top_area, data.fluid_top_area)
                verify_stored_residual(back)

    def test_validator_rejects_inconsistent_top_attributes(self):
        data = random_top_data()
        apply_divergence_correction(data)
        path = write_nesting_file(self.tmp / "c.nc", data)
        with Dataset(path, "a") as ds:
            ds.setncattr("has_top", np.int32(0))
        with self.assertRaises(NestingSchemaError):
            validate_nesting_file(path)
        path = write_nesting_file(self.tmp / "d.nc", data)
        with Dataset(path, "a") as ds:
            ds.variables["zt_top"][-1] = ds.variables["zh"][-1]   # lid, not the ghost
        with self.assertRaises(NestingSchemaError):
            validate_nesting_file(path)
        path = write_nesting_file(self.tmp / "e.nc", data)
        with Dataset(path, "a") as ds:
            ds.variables["w_top"][1, 0, 0, 0] = np.nan
        with self.assertRaises(NestingSchemaError):
            validate_nesting_file(path)


# --------------------------------------------------------------------------- #
# T3 -- older schemas
# --------------------------------------------------------------------------- #


class TestT3OlderSchemas(_TmpCase):

    def test_schema_1_and_2_still_write_and_read(self):
        data = lateral_only(random_top_data())
        apply_divergence_correction(data)
        for schema in (1, 2):
            with self.subTest(schema=schema):
                path = write_nesting_file(self.tmp / f"v{schema}.nc", data, schema=schema)
                attrs = validate_nesting_file(path)
                self.assertEqual(int(attrs["udales_nesting_schema"]), schema)
                self.assertNotIn("has_top", attrs)
                back = read_nesting_file(path)
                self.assertEqual(back.nzone_top, 0)
                for name in data.slabs:
                    self.assertEqual(back.slabs[name].tobytes(), data.slabs[name].tobytes())

    def test_a_top_needs_schema_3(self):
        data = random_top_data()
        apply_divergence_correction(data)
        for schema in (1, 2):
            with self.subTest(schema=schema):
                with self.assertRaises(ConfigurationError):
                    write_nesting_file(self.tmp / "x.nc", data, schema=schema)
                with self.assertRaises(ConfigurationError):
                    NestingWriter(self.tmp / "y.nc", data.grid, 3, nzone_top=2, schema=schema)

    def test_top_slabs_without_nzone_top_are_refused(self):
        data = random_top_data()
        with self.assertRaises(ConfigurationError):
            NestingData(grid=data.grid, nzone=3, times=data.times, slabs=data.slabs,
                        parent_dt=60.0)
        slabs = {k: v for k, v in data.slabs.items() if k != "v_top"}
        with self.assertRaises(ConfigurationError):
            NestingData(grid=data.grid, nzone=3, times=data.times, slabs=slabs,
                        parent_dt=60.0, nzone_top=2)


# --------------------------------------------------------------------------- #
# T4 -- five-face flux and the correction
# --------------------------------------------------------------------------- #


class TestT4FiveFaceCorrection(unittest.TestCase):

    def test_net_flux_adds_the_lid(self):
        data = random_top_data()
        grid = data.grid
        lid = np.tensordot(data.slabs["w_top"][:, :, :, -1],
                           grid.dy[:, None] * grid.dx[None, :], axes=([1, 2], [0, 1]))
        np.testing.assert_allclose(net_volume_flux(data),
                                   net_volume_flux(lateral_only(data)) + data.rhobh[-1] * lid,
                                   rtol=1e-13, atol=1e-13)
        self.assertAlmostEqual(
            fluid_face_area(data),
            fluid_face_area(lateral_only(data)) + data.rhobh[-1] * grid.xlen * grid.ylen,
            places=10)
        self.assertEqual(fluid_lateral_area(data), fluid_lateral_area(lateral_only(data)))

    def test_correction_zeroes_the_five_face_residual(self):
        data = random_top_data(seed=5)
        before = net_volume_flux(data).copy()
        original = {k: v.copy() for k, v in data.slabs.items()}
        apply_divergence_correction(data)
        scale = fluid_face_area(data) * max(np.max(np.abs(v)) for v in data.slabs.values())
        self.assertLess(np.max(np.abs(net_volume_flux(data))) / scale, 1e-14)
        np.testing.assert_array_equal(data.net_volume_flux, before)
        np.testing.assert_array_equal(data.flux_residual, net_volume_flux(data))
        delta = -before / fluid_face_area(data)
        # one uniform outward increment: +delta on the lid's w, east's u, ...
        lid = data.slabs["w_top"][:, :, :, -1] - original["w_top"][:, :, :, -1]
        np.testing.assert_allclose(lid, np.broadcast_to(delta[:, None, None], lid.shape),
                                   rtol=1e-12, atol=1e-15)
        east = data.slabs["u_east"][:, :, :, -1] - original["u_east"][:, :, :, -1]
        west = data.slabs["u_west"][:, :, :, 0] - original["u_west"][:, :, :, 0]
        np.testing.assert_allclose(east, np.broadcast_to(delta[:, None, None], east.shape),
                                   rtol=1e-12, atol=1e-15)
        np.testing.assert_allclose(west, -np.broadcast_to(delta[:, None, None], west.shape),
                                   rtol=1e-12, atol=1e-15)
        # only the lid level of the top slab moves, and u_top/v_top not at all
        np.testing.assert_array_equal(data.slabs["w_top"][..., :-1], original["w_top"][..., :-1])
        np.testing.assert_array_equal(data.slabs["u_top"], original["u_top"])
        np.testing.assert_array_equal(data.slabs["v_top"], original["v_top"])

    def test_the_lid_changes_the_correction(self):
        """Not a four-face correction with a passenger: the lid's flux counts."""
        data = random_top_data(seed=6)
        lateral = lateral_only(data)
        apply_divergence_correction(data)
        apply_divergence_correction(lateral)
        self.assertGreater(np.max(np.abs(net_volume_flux(lateral_only(data)))), 1e-6)

    def test_verify_catches_a_changed_lid(self):
        data = random_top_data(seed=7)
        apply_divergence_correction(data)
        verify_stored_residual(data)
        boundary_faces(data)[TOP_FACE][1, 2, 3] += 0.5
        with self.assertRaises(ConfigurationError):
            verify_stored_residual(data)


# --------------------------------------------------------------------------- #
# T5 -- the lid mask
# --------------------------------------------------------------------------- #


class TestT5LidMask(unittest.TestCase):

    def test_face_masks_from_ibm_gives_the_cell_below_the_lid(self):
        rng = np.random.default_rng(3)
        fluid = rng.random((8, 6, 5)) > 0.3
        masks = face_masks_from_ibm(fluid)
        np.testing.assert_array_equal(masks.top, fluid[:, :, -1])
        np.testing.assert_array_equal(face_masks_from_ibm(~fluid, solid=True).top,
                                      fluid[:, :, -1])

    def test_partially_solid_lid(self):
        data = random_top_data(seed=8)
        grid = data.grid
        top = np.ones((grid.itot, grid.jtot), dtype=bool)        # (x, y) order
        top[1:4, 2] = False
        top[6, :] = False
        masks = FaceMasks(top=top)
        expected = float(np.sum(top * (grid.dx[:, None] * grid.dy[None, :])))
        self.assertAlmostEqual(fluid_top_area(data, masks), expected, places=12)
        self.assertLess(fluid_top_area(data, masks), grid.xlen * grid.ylen)
        self.assertEqual(fluid_top_area(lateral_only(data), masks), 0.0)

        original = data.slabs["w_top"].copy()
        apply_divergence_correction(data, masks)
        self.assertLess(np.max(np.abs(net_volume_flux(data, masks))), 1e-12)
        self.assertEqual(data.fluid_top_area, expected)
        change = data.slabs["w_top"][:, :, :, -1] - original[:, :, :, -1]   # (t, y, x)
        solid = ~top.T
        np.testing.assert_array_equal(change[:, solid], 0.0)
        self.assertTrue(np.all(np.abs(change[:, ~solid]) > 0.0))
        with self.assertRaises(ConfigurationError):
            FaceMasks(top=top.T).get(grid, TOP_FACE)                 # wrong orientation


# --------------------------------------------------------------------------- #
# T6 -- diagnostics
# --------------------------------------------------------------------------- #


class TestT6Diagnostics(unittest.TestCase):

    def test_correction_report_lists_the_lid(self):
        data = random_top_data(seed=9)
        rep = correction_report(data)
        self.assertEqual(set(rep["faces"]), set(FACES) | {TOP_FACE})
        self.assertAlmostEqual(sum(f["area_fraction"] for f in rep["faces"].values()), 1.0,
                               places=12)
        rep4 = correction_report(lateral_only(data))
        self.assertEqual(set(rep4["faces"]), set(FACES))

    def test_cadence_sees_the_lid(self):
        data = random_top_data(seed=10)
        boundary_faces(data)[TOP_FACE][2, 1, 1] = 50.0
        rep = cadence_courant(data, log=False)
        self.assertEqual(rep["max_normal_speed"], 50.0)
        self.assertEqual(rep["level"], 2)
        self.assertLess(cadence_courant(lateral_only(data), log=False)["max_normal_speed"], 50.0)


# --------------------------------------------------------------------------- #
# T7 -- initial condition with a non-zero lid
# --------------------------------------------------------------------------- #


class TestT7InitialConditionWithLid(unittest.TestCase):

    def test_projection_keeps_the_lid_flux(self):
        data = random_top_data(seed=12, rho=False)
        grid = data.grid
        rng = np.random.default_rng(13)
        data.initial_fields = {c: rng.normal(size=grid.component_shape(c)) for c in COMPONENTS}
        before = net_volume_flux(data).copy()
        self.assertGreater(abs(before[0]), 1e-3)
        apply_divergence_correction(data)           # syncs and projects the block
        w = data.initial_fields["w"]
        lid = data.slabs["w_top"][0, :, :, -1].T
        self.assertGreater(np.max(np.abs(lid)), 0.1)
        np.testing.assert_array_equal(w[:, :, -1], lid)
        np.testing.assert_array_equal(w[:, :, 0], 0.0)
        div = discrete_divergence(grid, *(data.initial_fields[c] for c in COMPONENTS))
        self.assertLess(np.max(np.abs(div)), 1e-10)
        # the lateral boundary-normal velocities are the corrected slabs at t0
        np.testing.assert_array_equal(data.initial_fields["u"][-1], data.slabs["u_east"][0, :, :, -1])
        np.testing.assert_array_equal(data.initial_fields["v"][:, 0], data.slabs["v_south"][0, :, :, 0])

    def test_close_lid_does_not_close_a_nested_lid(self):
        data = random_top_data(seed=14, rho=False)
        data.initial_fields = analytic_initial_fields(data.grid)
        apply_divergence_correction(data, project_initial=False)
        sync_initial_condition(data, close_lid=True)
        np.testing.assert_array_equal(data.initial_fields["w"][:, :, -1],
                                      data.slabs["w_top"][0, :, :, -1].T)

    def test_without_top_the_lid_is_closed_as_before(self):
        data = lateral_only(random_top_data(seed=15, rho=False))
        data.initial_fields = analytic_initial_fields(data.grid)
        apply_divergence_correction(data)
        np.testing.assert_array_equal(data.initial_fields["w"][:, :, -1], 0.0)


# --------------------------------------------------------------------------- #
# T8 -- streaming writer
# --------------------------------------------------------------------------- #


class TestT8StreamingWriter(_TmpCase):

    def test_streaming_equals_whole_record(self):
        raw = random_top_data(seed=16, rho=False)
        grid = raw.grid
        rng = np.random.default_rng(17)
        init = {c: rng.normal(size=grid.component_shape(c)) for c in COMPONENTS}
        fluid = np.ones((grid.itot, grid.jtot, grid.ktot), dtype=bool)
        fluid[2:4, 1:3, -1] = False
        masks = face_masks_from_ibm(fluid)
        # w = 0 on the solid lid faces, as the parent inside a building gives:
        # the correction leaves solid faces alone, and the initial-condition
        # projection (like the lateral faces' already) needs them flux-free
        raw.slabs["w_top"][:, ~masks.top.T, -1] = 0.0

        whole = raw.copy()
        whole.initial_fields = {c: a.copy() for c, a in init.items()}
        apply_divergence_correction(whole, masks)
        write_nesting_file(self.tmp / "whole.nc", whole)

        with NestingWriter(self.tmp / "stream.nc", grid, raw.nzone, masks=masks,
                           nzone_top=raw.nzone_top, parent_dx=20.0, parent_dt=60.0) as w:
            for n in range(raw.ntime):
                w.append_level(raw.times[n], {k: v[n] for k, v in raw.slabs.items()},
                               initial_fields=init if n == 0 else None)
        self.assertIn(TOP_FACE, w.diagnostics["correction"]["faces"])
        a = read_nesting_file(self.tmp / "whole.nc")
        b = read_nesting_file(self.tmp / "stream.nc")
        self.assertEqual(b.nzone_top, raw.nzone_top)
        for name in a.slabs:
            np.testing.assert_allclose(b.slabs[name], a.slabs[name], rtol=0, atol=1e-13,
                                       err_msg=name)
        for c in COMPONENTS:
            np.testing.assert_allclose(b.initial_fields[c], a.initial_fields[c], rtol=0,
                                       atol=1e-10)
        np.testing.assert_allclose(b.flux_residual, 0.0, atol=1e-12)
        self.assertEqual(b.fluid_top_area, a.fluid_top_area)
        self.assertLess(b.fluid_top_area, grid.xlen * grid.ylen)
        # the original slabs were not modified by the writer
        pristine = random_top_data(seed=16).slabs["w_top"]
        pristine[:, ~masks.top.T, -1] = 0.0
        np.testing.assert_array_equal(raw.slabs["w_top"], pristine)

    def test_writer_needs_the_top_slabs_and_refuses_unexpected_ones(self):
        data = random_top_data(seed=18)
        level = {k: v[0] for k, v in data.slabs.items()}
        with self.assertRaises(ConfigurationError):
            with NestingWriter(self.tmp / "a.nc", data.grid, 3, parent_dt=60.0) as w:
                w.append_level(0.0, level)
        self.assertFalse((self.tmp / "a.nc").exists())
        partial = {k: v for k, v in level.items() if k != "u_top"}
        with self.assertRaises(ConfigurationError):
            with NestingWriter(self.tmp / "b.nc", data.grid, 3, nzone_top=2,
                               parent_dt=60.0) as w:
                w.append_level(0.0, partial)


# --------------------------------------------------------------------------- #
# T9--T11 -- child lower than the parent
# --------------------------------------------------------------------------- #


def tall_parent(nz=9, dz=5.0, rx=1, rz=1):
    """A parent of ``nz`` levels and a child the lower 5 of them (refined by r)."""
    parent = NestGrid.uniform(6, 4, nz, 48.0, 32.0, nz * dz)
    child = NestGrid.uniform(6 * rx, 4 * rx, 5 * rz, 48.0, 32.0, 5 * dz)
    return parent, child


class TestT9LowerChildCut(unittest.TestCase):

    def test_r1_top_slabs_are_the_parent_values(self):
        parent, child = tall_parent()
        rng = np.random.default_rng(20)
        pu, pv, pw = (rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        kc, nt = child.ktot, 2
        for prolongation in ("linear", "constant"):
            with self.subTest(prolongation=prolongation):
                slabs = slabs_from_parent(parent, pu, pv, pw, child=child, nzone=2,
                                          nzone_top=nt, prolongation=prolongation)
                np.testing.assert_array_equal(slabs["u_top"],
                                              pu[:, :, kc - nt:kc + 1].transpose(1, 0, 2))
                np.testing.assert_array_equal(slabs["v_top"],
                                              pv[:, :, kc - nt:kc + 1].transpose(1, 0, 2))
                np.testing.assert_array_equal(slabs["w_top"],
                                              pw[:, :, kc - nt:kc + 1].transpose(1, 0, 2))
                # the lateral slabs of the lower child are the parent's lower levels
                np.testing.assert_array_equal(slabs["u_west"][:, :, 0], pu[0, :, :kc])
                # the plain vertical cut gives the same bits
                cut = slabs_from_fields(child, 2, pu, pv, pw, nzone_top=nt)
                for name in slabs:
                    np.testing.assert_array_equal(cut[name], slabs[name], err_msg=name)

    def test_cut_needs_the_level_above_the_lid(self):
        parent, child = tall_parent()
        rng = np.random.default_rng(21)
        pu, pv, pw = (rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        kc = child.ktot
        with self.assertRaises(ConfigurationError):
            slabs_from_fields(child, 2, pu[:, :, :kc], pv[:, :, :kc], pw[:, :, :kc + 1],
                              nzone_top=2)
        # one level above is enough
        slabs_from_fields(child, 2, pu[:, :, :kc + 1], pv[:, :, :kc + 1], pw[:, :, :kc + 2],
                          nzone_top=2)
        # without a top the shapes stay strict, as before
        with self.assertRaises(ConfigurationError):
            slabs_from_fields(child, 2, pu, pv, pw)

    def test_nesting_data_from_a_taller_parent(self):
        parent, child = tall_parent(rx=2, rz=2)
        rng = np.random.default_rng(22)
        fields = [tuple(rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
                  for _ in range(2)]
        data = nesting_data_from_parent(parent, child, 3, [0.0, 10.0], fields, nzone_top=4,
                                        initial=True)
        self.assertEqual(data.nzone_top, 4)
        apply_divergence_correction(data)
        self.assertLess(np.max(np.abs(data.flux_residual)), 1e-11)
        np.testing.assert_array_equal(data.initial_fields["w"][:, :, -1],
                                      data.slabs["w_top"][0, :, :, -1].T)
        div = discrete_divergence(child, *(data.initial_fields[c] for c in COMPONENTS))
        self.assertLess(np.max(np.abs(div)), 1e-9)


class TestT10ParentMustReachAboveTheLid(unittest.TestCase):

    def test_coincident_lids_are_an_error(self):
        parent = NestGrid.uniform(6, 4, 5, 48.0, 32.0, 25.0)
        child = NestGrid.uniform(12, 8, 10, 48.0, 32.0, 25.0)
        rng = np.random.default_rng(23)
        fields = tuple(rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        with self.assertRaises(ConfigurationError) as ctx:
            slabs_from_parent(parent, *fields, child=child, nzone=2, nzone_top=2)
        self.assertIn("nzone_top = 0", str(ctx.exception))
        with self.assertRaises(ConfigurationError):
            interpolate_child_fields(parent, *fields, child, ghost_top=True)
        with self.assertRaises(ConfigurationError):
            nesting_data_from_parent(parent, child, 2, [0.0], [fields], nzone_top=2)
        # without a top nothing changes
        slabs_from_parent(parent, *fields, child=child, nzone=2)

    def test_parent_ending_inside_the_ghost_cell(self):
        parent = NestGrid.from_faces(np.linspace(0, 48, 7), np.linspace(0, 32, 5),
                                     [0.0, 10.0, 20.0, 30.0, 40.0, 47.5])
        child = NestGrid.uniform(12, 8, 9, 48.0, 32.0, 45.0)        # lid 45, ghost to 50
        rng = np.random.default_rng(24)
        fields = tuple(rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        with self.assertRaises(ConfigurationError) as ctx:
            slabs_from_parent(parent, *fields, child=child, nzone=2, nzone_top=2)
        self.assertIn("ghost", str(ctx.exception))
        slabs_from_parent(parent, *fields, child=child, nzone=2)   # no top: fine


class TestT11RefinedLowerChild(unittest.TestCase):

    def test_slabs_from_parent_equals_the_cut_of_the_ghost_field(self):
        parent, child = tall_parent(rx=2, rz=2)
        rng = np.random.default_rng(25)
        fields = tuple(rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        for prolongation in ("linear", "constant"):
            with self.subTest(prolongation=prolongation):
                direct = slabs_from_parent(parent, *fields, child=child, nzone=3, nzone_top=4,
                                           prolongation=prolongation)
                full = interpolate_child_fields(parent, *fields, child, ghost_top=True,
                                                prolongation=prolongation)
                self.assertEqual(full[0].shape[2], child.ktot + 1)
                self.assertEqual(full[2].shape[2], child.ktot + 2)
                via = slabs_from_fields(child, 3, *full, nzone_top=4)
                self.assertEqual(set(via), set(direct))
                for name in direct:
                    np.testing.assert_allclose(via[name], direct[name], rtol=0, atol=1e-14,
                                               err_msg=name)

    def test_ghost_value_is_conservative(self):
        """At r = 2 the ghost cell lies inside the parent cell above the child
        lid, so with the constant scheme the ghost u is that cell's value."""
        parent, child = tall_parent(rx=2, rz=2)
        rng = np.random.default_rng(26)
        pu, pv, pw = (rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        slabs = slabs_from_parent(parent, pu, pv, pw, child=child, nzone=3, nzone_top=2,
                                  prolongation="constant")
        kp = 5                                     # parent cell above the child lid (0-based)
        np.testing.assert_array_equal(slabs["u_top"][:, 0, -1], pu[0, :, kp].repeat(2))

    def test_misaligned_ghost_cell_is_caught(self):
        # parent face 2.5 m above the child lid splits the 5 m ghost cell
        parent = NestGrid.from_faces(np.linspace(0, 48, 7), np.linspace(0, 32, 5),
                                     [0.0, 10.0, 20.0, 30.0, 40.0, 47.5, 60.0])
        child = NestGrid.uniform(12, 8, 9, 48.0, 32.0, 45.0)
        rng = np.random.default_rng(27)
        fields = tuple(rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        with self.assertRaises(ConfigurationError):
            slabs_from_parent(parent, *fields, child=child, nzone=2, nzone_top=2)
        slabs_from_parent(parent, *fields, child=child, nzone=2, nzone_top=2,
                          allow_misaligned=True)


# --------------------------------------------------------------------------- #
# T12 -- analytic fixture
# --------------------------------------------------------------------------- #


class TestT12AnalyticFixture(_TmpCase):

    def test_analytic_file_with_top(self):
        grid = stretched_grid()
        times = [0.0, 10.0, 20.0]
        data = write_analytic_nesting_file(self.tmp / "an.nc", grid, times, 2, nzone_top=3,
                                           initial=True)
        back = read_nesting_file(self.tmp / "an.nc")
        self.assertEqual(back.nzone_top, 3)
        reference = analytic_slabs(grid, 2, times, nzone_top=3)
        for name, arr in reference.items():
            np.testing.assert_array_equal(back.slabs[name], arr, err_msg=name)
        np.testing.assert_array_equal(back.flux_residual, net_volume_flux(back))
        np.testing.assert_array_equal(back.net_volume_flux, data.net_volume_flux)
        self.assertNotEqual(back.flux_residual[0], net_volume_flux(lateral_only(back))[0])
        # the analytic initial block already carries the lid value of w_top at t0
        np.testing.assert_array_equal(back.initial_fields["w"][:, :, -1],
                                      back.slabs["w_top"][0, :, :, -1].T)

    def test_default_analytic_file_has_no_top(self):
        grid = stretched_grid()
        write_analytic_nesting_file(self.tmp / "an0.nc", grid, [0.0, 10.0], 2)
        attrs = validate_nesting_file(self.tmp / "an0.nc")
        self.assertEqual(int(attrs["has_top"]), 0)
        with Dataset(self.tmp / "an0.nc") as ds:
            self.assertNotIn("w_top", ds.variables)

    def test_corrected_analytic_file_with_top(self):
        grid = stretched_grid()
        write_analytic_nesting_file(self.tmp / "anc.nc", grid, [0.0, 10.0], 2, nzone_top=1,
                                    correct_divergence=True)
        back = read_nesting_file(self.tmp / "anc.nc")
        self.assertLess(np.max(np.abs(back.flux_residual)), 1e-12)
        verify_stored_residual(back)


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
