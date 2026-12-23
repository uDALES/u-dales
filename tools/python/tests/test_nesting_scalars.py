"""Unit tests S1--S11 of scalar nesting (nesting v2 WP7, schema 4).

Every scalar the file names (``thl``, ``qt``, ``s1``..``sN``) is carried on
every slab the file has, at the cell-centre stagger ``"xf yf zf"``, and in the
initial-condition block.  Scalars carry no flux bookkeeping and no correction.

============ ============================================================
 S1           geometry and names: staggers, dimensions, shapes, file order
 S2           analytic scalar fixture: the formula and constants Fortran mirrors
 S3           schema 4 round trip, both back-ends, with/without top and init
 S4           the validator rejects missing/stray/mis-staggered/NaN scalars
 S5           the divergence correction leaves the scalars untouched
 S6           r = 1: scalar interpolation is the cut, bit for bit
 S7           r = 2: conservative interpolation preserves the cell means
 S8           a scalar-free file is the schema 3 file, attributes aside
 S9           streaming writer, nesting_data_from_parent, error paths
 S10          sync_initial_condition leaves the scalar blocks alone
 S11          NestingData checks the scalar slabs and blocks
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
    ANALYTIC_SCALAR_COEFFS,
    COMPONENTS,
    FACES,
    REQUIRED_GLOBAL_ATTRIBUTES_V4,
    SCALAR_COMPONENT,
    SCALAR_STAGGER,
    SCHEMA_VERSION,
    STAGGER,
    TOP_FACE,
    NestGrid,
    NestingData,
    NestingSchemaError,
    NestingWriter,
    analytic_scalar_coeffs,
    analytic_scalar_field,
    analytic_initial_fields,
    analytic_slabs,
    apply_divergence_correction,
    init_dimensions,
    interpolate_child_fields,
    interpolate_child_scalars,
    nesting_data_from_parent,
    net_volume_flux,
    order_scalar_names,
    read_nesting_file,
    slab_coordinates,
    slab_dimensions,
    slab_shape,
    slabs_from_fields,
    slabs_from_parent,
    stagger_masks_from_ibm,
    sync_initial_condition,
    top_coordinates,
    top_dimensions,
    top_shape,
    top_z_coordinates,
    validate_nesting_file,
    write_analytic_nesting_file,
    write_nesting_file,
)

SCALARS = ("thl", "qt", "s1", "s2")


def stretched_grid(itot=8, jtot=6, ktot=5):
    xh = np.linspace(0.0, 80.0, itot + 1)
    yh = np.linspace(0.0, 30.0, jtot + 1)
    zh = np.cumsum(np.concatenate(([0.0], 1.0 + np.arange(ktot) ** 1.5)))
    return NestGrid.from_faces(xh, yh, zh)


def random_data(scalars=SCALARS, nzone=3, nzone_top=0, ntime=3, seed=31, initial=False,
                **kwargs):
    """Random velocity and scalar slabs (scalars offset so they are not ~0)."""
    rng = np.random.default_rng(seed)
    grid = kwargs.pop("grid", None) or stretched_grid()
    slabs = {}
    for face in FACES:
        for c in COMPONENTS:
            slabs[f"{c}_{face}"] = rng.normal(size=(ntime,) + slab_shape(grid, nzone, face, c))
    if nzone_top:
        for c in COMPONENTS:
            slabs[f"{c}_{TOP_FACE}"] = rng.normal(size=(ntime,) + top_shape(grid, nzone_top, c))
    for n, s in enumerate(scalars):
        for face in FACES:
            slabs[f"{s}_{face}"] = 10.0 * n + rng.normal(
                size=(ntime,) + slab_shape(grid, nzone, face, SCALAR_COMPONENT))
        if nzone_top:
            slabs[f"{s}_{TOP_FACE}"] = 10.0 * n + rng.normal(
                size=(ntime,) + top_shape(grid, nzone_top, SCALAR_COMPONENT))
    if initial:
        init = {c: rng.normal(size=grid.component_shape(c)) for c in COMPONENTS}
        for s in scalars:
            init[s] = rng.normal(size=grid.component_shape(SCALAR_COMPONENT))
        kwargs["initial_fields"] = init
    return NestingData(grid=grid, nzone=nzone, times=60.0 * np.arange(ntime), slabs=slabs,
                       parent_dx=20.0, parent_dt=60.0, nzone_top=nzone_top,
                       scalars=scalars, **kwargs)


def strip_scalars(data):
    """The same data without its scalars."""
    init = (None if data.initial_fields is None
            else {c: data.initial_fields[c].copy() for c in COMPONENTS})
    return NestingData(grid=data.grid, nzone=data.nzone, times=data.times.copy(),
                       slabs={k: v.copy() for k, v in data.slabs.items()
                              if k.split("_")[0] in COMPONENTS},
                       parent_dx=data.parent_dx, parent_dt=data.parent_dt,
                       nzone_top=data.nzone_top, initial_fields=init,
                       created="fixed", creator="test")


class _TmpCase(unittest.TestCase):
    def setUp(self):
        self._tmp = TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)

    def write(self, data, name="a.nc", **kwargs):
        return write_nesting_file(self.tmp / name, data, **kwargs)


# --------------------------------------------------------------------------- #
# S1 -- geometry and names
# --------------------------------------------------------------------------- #


class TestS1Geometry(unittest.TestCase):

    def test_cell_centre_stagger(self):
        self.assertEqual(SCALAR_STAGGER, "xf yf zf")
        self.assertEqual(STAGGER[SCALAR_COMPONENT], SCALAR_STAGGER)
        self.assertNotIn(SCALAR_COMPONENT, COMPONENTS)
        self.assertEqual(slab_dimensions("west", "c"), ("yf", "zf", "nz"))
        self.assertEqual(slab_dimensions("east", "c"), ("yf", "zf", "nz"))
        self.assertEqual(slab_dimensions("south", "c"), ("xf", "zf", "nz"))
        self.assertEqual(slab_dimensions("north", "c"), ("xf", "zf", "nz"))
        self.assertEqual(top_dimensions("c"), ("yf", "xf", "nzt"))
        self.assertEqual(init_dimensions("c"), ("xf", "yf", "zf"))
        grid = stretched_grid()
        self.assertEqual(slab_shape(grid, 3, "west", "c"), (6, 5, 3))
        self.assertEqual(slab_shape(grid, 3, "north", "c"), (8, 5, 3))
        self.assertEqual(top_shape(grid, 2, "c"), (6, 8, 3))

    def test_slab_points_are_the_cell_centres(self):
        grid = stretched_grid()
        xs, ys, zs = slab_coordinates(grid, 3, "east", "c")
        np.testing.assert_array_equal(xs, grid.xf[-3:])
        np.testing.assert_array_equal(ys, grid.yf)
        np.testing.assert_array_equal(zs, grid.zf)
        xs, ys, zs = top_coordinates(grid, 2, "c")
        np.testing.assert_array_equal(zs, top_z_coordinates(grid, 2)[0])   # zt_top
        self.assertEqual(zs[-1], 2.0 * grid.zh[-1] - grid.zf[-1])          # ghost centre last

    def test_names_and_order(self):
        self.assertEqual(order_scalar_names(["s2", "thl", "s1", "qt"]), SCALARS)
        self.assertEqual(order_scalar_names("qt thl"), ("thl", "qt"))
        self.assertEqual(order_scalar_names(""), ())
        self.assertEqual(order_scalar_names(None), ())
        self.assertEqual(order_scalar_names(["s1", "s2", "s3", "s10", "s4", "s5", "s6", "s7",
                                             "s8", "s9"])[-1], "s10")
        for bad in (["e12"], ["thl", "thl"], ["s2"], ["s0"], ["s01"], ["u"], ["thl", "s1", "s3"]):
            with self.subTest(bad=bad), self.assertRaises(ConfigurationError):
                order_scalar_names(bad)


# --------------------------------------------------------------------------- #
# S2 -- analytic fixture
# --------------------------------------------------------------------------- #


class TestS2AnalyticScalars(unittest.TestCase):

    def test_constants(self):
        self.assertEqual(ANALYTIC_SCALAR_COEFFS["thl"],
                         (290.0, 1.0, 0.019, 0.013, 0.031, 0.04, 3.0e-6))
        self.assertEqual(ANALYTIC_SCALAR_COEFFS["qt"],
                         (0.008, 0.001, 0.011, 0.017, 0.027, 0.02, -2.0e-6))
        for n in (1, 2, 7):
            self.assertEqual(analytic_scalar_coeffs(f"s{n}"),
                             (1.0 + n, 0.5, 0.015 + 0.002 * n, 0.009 + 0.003 * n,
                              0.021 + 0.004 * n, 0.03, 2.0e-6 * n))
        with self.assertRaises(ConfigurationError):
            analytic_scalar_coeffs("e12")

    def test_formula(self):
        x, y, z, t = 13.0, 7.0, 3.5, 40.0
        for name in ("thl", "qt", "s1", "s3"):
            s0, A, a, b, c, d, e = analytic_scalar_coeffs(name)
            expected = s0 + A * (np.sin(a * x + b * y) * np.cos(c * z) * (1 + d * t)
                                 + e * x * y * z)
            self.assertEqual(analytic_scalar_field(name, x, y, z, t), expected)

    def test_slab_and_init_values(self):
        grid = stretched_grid()
        t = 30.0
        slabs = analytic_slabs(grid, 2, [0.0, t], nzone_top=2, scalars=("thl", "s1"))
        self.assertNotIn("qt_west", slabs)
        # west slab, stored (time, y, z, zone): point (i=1, j=3, k=4)
        self.assertEqual(slabs["thl_west"][1, 3, 4, 1],
                         analytic_scalar_field("thl", grid.xf[1], grid.yf[3], grid.zf[4], t))
        # east slab index m <-> i = itot - nzone + m
        self.assertEqual(slabs["s1_east"][1, 2, 0, 0],
                         analytic_scalar_field("s1", grid.xf[grid.itot - 2], grid.yf[2],
                                               grid.zf[0], t))
        # north slab, stored (time, x, z, zone)
        self.assertEqual(slabs["thl_north"][0, 5, 2, 1],
                         analytic_scalar_field("thl", grid.xf[5], grid.yf[grid.jtot - 1],
                                               grid.zf[2], 0.0))
        # top slab, stored (time, y, x, nzt), ghost centre last
        ghost = 2.0 * grid.zh[-1] - grid.zf[-1]
        self.assertEqual(slabs["thl_top"][1, 3, 4, -1],
                         analytic_scalar_field("thl", grid.xf[4], grid.yf[3], ghost, t))
        self.assertEqual(slabs["thl_top"][1, 3, 4, 0],
                         analytic_scalar_field("thl", grid.xf[4], grid.yf[3], grid.zf[-2], t))
        init = analytic_initial_fields(grid, t, scalars=("s1",))
        self.assertEqual(init["s1"].shape, (grid.itot, grid.jtot, grid.ktot))
        self.assertEqual(init["s1"][2, 1, 3],
                         analytic_scalar_field("s1", grid.xf[2], grid.yf[1], grid.zf[3], t))

    def test_analytic_file_stores_the_field_exactly(self):
        grid = stretched_grid()
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "an.nc"
            data = write_analytic_nesting_file(path, grid, [0.0, 10.0, 20.0], 2, nzone_top=2,
                                               initial=True, correct_divergence=True,
                                               scalars=("s1", "thl"))
            ref = analytic_slabs(grid, 2, [0.0, 10.0, 20.0], nzone_top=2,
                                 scalars=("thl", "s1"))
            back = read_nesting_file(path)
            self.assertEqual(back.scalars, ("thl", "s1"))
            for s in ("thl", "s1"):
                for face in FACES + (TOP_FACE,):
                    name = f"{s}_{face}"
                    np.testing.assert_array_equal(back.slabs[name], ref[name], err_msg=name)
                    np.testing.assert_array_equal(data.slabs[name], ref[name], err_msg=name)
            np.testing.assert_array_equal(back.initial_fields["thl"],
                                          analytic_initial_fields(grid, 0.0,
                                                                  scalars=("thl",))["thl"])


# --------------------------------------------------------------------------- #
# S3 -- round trip
# --------------------------------------------------------------------------- #


class TestS3RoundTrip(_TmpCase):

    def check_round_trip(self, data, backend):
        name = "r.nc" if backend == "netcdf" else "r.dat"
        path = self.write(data, name)
        if backend == "netcdf":
            attrs = validate_nesting_file(path)
            for key in REQUIRED_GLOBAL_ATTRIBUTES_V4:
                self.assertIn(key, attrs)
            self.assertEqual(int(attrs["udales_nesting_schema"]), 4)
            self.assertEqual(attrs["scalars"], " ".join(data.scalars))
            self.assertEqual(int(attrs["nscalar"]), len(data.scalars))
            with Dataset(path) as ds:
                for s in data.scalars:
                    for face in FACES:
                        var = ds.variables[f"{s}_{face}"]
                        self.assertEqual(tuple(var.dimensions),
                                         ("time",) + slab_dimensions(face, "c"))
                        self.assertEqual(var.stagger, "xf yf zf")
                        self.assertEqual(var.units, data.scalar_units[s])
                    if data.has_top:
                        var = ds.variables[f"{s}_top"]
                        self.assertEqual(tuple(var.dimensions), ("time", "yf", "xf", "nzt"))
                        self.assertEqual(var.stagger, "xf yf zf")
                    else:
                        self.assertNotIn(f"{s}_top", ds.variables)
                    if data.initial_fields is not None:
                        var = ds.variables[f"{s}_init"]
                        self.assertEqual(tuple(var.dimensions), ("xf", "yf", "zf"))
                        self.assertEqual(var.stagger, "xf yf zf")
                    else:
                        self.assertNotIn(f"{s}_init", ds.variables)
        back = read_nesting_file(path)
        self.assertEqual(back.scalars, data.scalars)
        self.assertEqual(back.scalar_units, data.scalar_units)
        self.assertEqual(set(back.slabs), set(data.slabs))
        for vname in data.slabs:
            self.assertEqual(back.slabs[vname].tobytes(), data.slabs[vname].tobytes(), vname)
        if data.initial_fields is not None:
            self.assertEqual(set(back.initial_fields), set(data.initial_fields))
            for k in data.initial_fields:
                self.assertEqual(back.initial_fields[k].tobytes(),
                                 data.initial_fields[k].tobytes(), k)

    def test_round_trip(self):
        for nzone_top in (0, 2):
            for initial in (False, True):
                for backend in ("netcdf", "raw"):
                    with self.subTest(nzone_top=nzone_top, initial=initial, backend=backend):
                        data = random_data(nzone_top=nzone_top, initial=initial)
                        apply_divergence_correction(data)
                        self.check_round_trip(data, backend)

    def test_units(self):
        data = random_data(scalar_units={"s1": "kg m-3"})
        self.assertEqual(data.scalar_units,
                         {"thl": "K", "qt": "kg/kg", "s1": "kg m-3", "s2": "1"})
        apply_divergence_correction(data)
        self.check_round_trip(data, "netcdf")

    def test_scalars_need_schema_4(self):
        data = random_data(scalars=("thl",))
        apply_divergence_correction(data)
        for schema in (1, 2, 3):
            with self.subTest(schema=schema), self.assertRaises(ConfigurationError):
                self.write(data, f"s{schema}.nc", schema=schema)
        with self.assertRaises(ConfigurationError):
            NestingWriter(self.tmp / "w.nc", data.grid, 3, schema=3, scalars=("thl",))

    def test_inferred_names(self):
        data = random_data()
        inferred = NestingData(grid=data.grid, nzone=data.nzone, times=data.times,
                               slabs=data.slabs, parent_dt=60.0)
        self.assertEqual(inferred.scalars, SCALARS)


# --------------------------------------------------------------------------- #
# S4 -- validator
# --------------------------------------------------------------------------- #


class TestS4Validator(_TmpCase):

    def fresh(self, name, nzone_top=2, initial=True, scalars=("thl", "qt")):
        data = random_data(scalars=scalars, nzone_top=nzone_top, initial=initial)
        apply_divergence_correction(data)
        path = self.write(data, name)
        validate_nesting_file(path)
        return path

    def assertRejects(self, path, edit, fragment=None):
        with Dataset(path, "a") as ds:
            edit(ds)
        with self.assertRaises(NestingSchemaError) as ctx:
            validate_nesting_file(path)
        if fragment is not None:
            self.assertIn(fragment, str(ctx.exception))

    def test_missing_scalar_variable(self):
        # the file names s1, which it does not carry
        def edit(ds):
            ds.setncattr("scalars", "thl qt s1")
            ds.setncattr("nscalar", np.int32(3))
        self.assertRejects(self.fresh("a.nc"), edit, "s1_")

    def test_stray_scalar_variable(self):
        def edit(ds):
            ds.setncattr("scalars", "thl")
            ds.setncattr("nscalar", np.int32(1))
        self.assertRejects(self.fresh("b.nc"), edit, "qt")

    def test_nscalar_and_order(self):
        self.assertRejects(self.fresh("c.nc"), lambda ds: ds.setncattr("nscalar", np.int32(1)),
                           "nscalar")
        self.assertRejects(self.fresh("d.nc"), lambda ds: ds.setncattr("scalars", "qt thl"),
                           "order")
        self.assertRejects(self.fresh("e.nc"), lambda ds: ds.setncattr("scalars", "thl e12"))
        self.assertRejects(self.fresh("e2.nc"), lambda ds: ds.delncattr("nscalar"), "nscalar")

    def test_wrong_stagger(self):
        for name in ("thl_west", "qt_north", "thl_top", "qt_init"):
            with self.subTest(name=name):
                self.assertRejects(self.fresh(f"f_{name}.nc"),
                                   lambda ds: setattr(ds.variables[name], "stagger",
                                                      "xh yf zf"),
                                   name)

    def test_nan(self):
        def nan_slab(ds):
            ds.variables["thl_south"][1, 2, 0, 0] = np.nan

        def nan_top(ds):
            ds.variables["qt_top"][2, 0, 1, -1] = np.nan

        def nan_init(ds):
            ds.variables["thl_init"][0, 1, 2] = np.nan
        for k, edit in enumerate((nan_slab, nan_top, nan_init)):
            with self.subTest(k=k):
                self.assertRejects(self.fresh(f"g{k}.nc"), edit, "NaN")

    def test_missing_units(self):
        self.assertRejects(self.fresh("h.nc"), lambda ds: ds.variables["qt_east"].delncattr(
            "units"), "units")

    def test_no_scalars_validates(self):
        path = self.fresh("i.nc", scalars=())
        attrs = validate_nesting_file(path)
        self.assertEqual(attrs["scalars"], "")
        self.assertEqual(int(attrs["nscalar"]), 0)
        self.assertEqual(read_nesting_file(path).scalars, ())


# --------------------------------------------------------------------------- #
# S5 -- the correction leaves the scalars alone
# --------------------------------------------------------------------------- #


class TestS5NoScalarCorrection(_TmpCase):

    def test_whole_record(self):
        for nzone_top in (0, 2):
            with self.subTest(nzone_top=nzone_top):
                data = random_data(nzone_top=nzone_top, initial=True)
                before = {k: v.copy() for k, v in data.slabs.items()}
                init_before = {k: v.copy() for k, v in data.initial_fields.items()}
                plain = strip_scalars(data)
                np.testing.assert_array_equal(net_volume_flux(data), net_volume_flux(plain))
                residual = apply_divergence_correction(data)
                apply_divergence_correction(plain)
                self.assertGreater(np.max(np.abs(residual)), 1.0)    # it did correct
                for name, arr in data.slabs.items():
                    if name.split("_")[0] in COMPONENTS:
                        # the velocity is exactly what the scalar-free data get
                        np.testing.assert_array_equal(arr, plain.slabs[name], err_msg=name)
                    else:
                        self.assertEqual(arr.tobytes(), before[name].tobytes(), name)
                for s in SCALARS:
                    self.assertEqual(data.initial_fields[s].tobytes(),
                                     init_before[s].tobytes(), s)
                for c in COMPONENTS:
                    np.testing.assert_array_equal(data.initial_fields[c],
                                                  plain.initial_fields[c])
                np.testing.assert_array_equal(data.flux_residual, plain.flux_residual)
                np.testing.assert_array_equal(data.net_volume_flux, plain.net_volume_flux)

    def test_streaming_writer(self):
        data = random_data(nzone_top=2, initial=True)
        path = self.tmp / "w.nc"
        with NestingWriter(path, data.grid, data.nzone, nzone_top=2, parent_dt=60.0,
                           parent_dx=20.0, scalars=data.scalars) as w:
            for n in range(data.ntime):
                level = {k: v[n] for k, v in data.slabs.items()}
                w.append_level(data.times[n], level,
                               initial_fields=data.initial_fields if n == 0 else None)
        back = read_nesting_file(path)
        for name in data.slabs:
            if name.split("_")[0] not in COMPONENTS:
                self.assertEqual(back.slabs[name].tobytes(), data.slabs[name].tobytes(), name)
        for s in SCALARS:
            self.assertEqual(back.initial_fields[s].tobytes(),
                             data.initial_fields[s].tobytes(), s)
        self.assertLess(np.max(np.abs(back.flux_residual)), 1e-10)


# --------------------------------------------------------------------------- #
# S6 -- refinement ratio 1 is the cut
# --------------------------------------------------------------------------- #


class TestS6RatioOneIsTheCut(unittest.TestCase):

    def test_same_grid(self):
        grid = stretched_grid()
        rng = np.random.default_rng(41)
        pu, pv, pw = (rng.normal(size=grid.component_shape(c)) for c in COMPONENTS)
        sc = {s: 300.0 + rng.normal(size=grid.component_shape("c")) for s in ("thl", "s1")}
        fluid = rng.random((grid.itot, grid.jtot, grid.ktot)) > 0.2
        for prolongation in ("linear", "constant"):
            for masks in (None, stagger_masks_from_ibm(fluid)):
                with self.subTest(prolongation=prolongation, masked=masks is not None):
                    slabs = slabs_from_parent(grid, pu, pv, pw, child=grid, nzone=3,
                                              prolongation=prolongation, parent_masks=masks,
                                              scalars=sc)
                    cut = slabs_from_fields(grid, 3, pu, pv, pw, scalars=sc)
                    self.assertEqual(set(slabs), set(cut))
                    for name in cut:
                        self.assertEqual(slabs[name].tobytes(), cut[name].tobytes(), name)
                    full = interpolate_child_scalars(grid, sc, grid, prolongation=prolongation,
                                                     parent_masks=masks)
                    for s in sc:
                        self.assertEqual(full[s].tobytes(), sc[s].tobytes(), s)

    def test_lower_child_with_a_top(self):
        """The child is the lower 5 of 9 parent levels: the top slab's ghost
        level is the parent's next level, bit for bit."""
        parent = NestGrid.uniform(6, 4, 9, 48.0, 32.0, 45.0)
        child = NestGrid.uniform(6, 4, 5, 48.0, 32.0, 25.0)
        rng = np.random.default_rng(42)
        pu, pv, pw = (rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        sc = {"thl": 290.0 + rng.normal(size=parent.component_shape("c")),
              "qt": 0.01 * rng.random(parent.component_shape("c"))}
        kc, nt = child.ktot, 2
        for prolongation in ("linear", "constant"):
            with self.subTest(prolongation=prolongation):
                slabs = slabs_from_parent(parent, pu, pv, pw, child=child, nzone=2,
                                          nzone_top=nt, prolongation=prolongation, scalars=sc)
                for s in sc:
                    np.testing.assert_array_equal(
                        slabs[f"{s}_top"], sc[s][:, :, kc - nt:kc + 1].transpose(1, 0, 2))
                    np.testing.assert_array_equal(slabs[f"{s}_west"][:, :, 0],
                                                  sc[s][0, :, :kc])
                cut = slabs_from_fields(child, 2, pu, pv, pw, nzone_top=nt, scalars=sc)
                self.assertEqual(set(slabs), set(cut))
                for name in cut:
                    self.assertEqual(slabs[name].tobytes(), cut[name].tobytes(), name)
                *_, ghost = interpolate_child_fields(parent, pu, pv, pw, child, ghost_top=True,
                                                     prolongation=prolongation, scalars=sc)
                for s in sc:
                    np.testing.assert_array_equal(ghost[s], sc[s][:, :, :kc + 1])


# --------------------------------------------------------------------------- #
# S7 -- conservative at r = 2
# --------------------------------------------------------------------------- #


def refined(parent, r):
    """``parent`` with every cell split into ``r`` equal parts on each axis."""
    def split(edges):
        return np.concatenate([np.linspace(a, b, r + 1)[:-1] for a, b in
                               zip(edges[:-1], edges[1:])] + [edges[-1:]])
    return NestGrid.from_faces(split(parent.xh), split(parent.yh), split(parent.zh))


def parent_cell_means(child, field, r):
    """Volume-weighted mean of the child cells in each parent cell."""
    vol = (child.dx[:, None, None] * child.dy[None, :, None] * child.dzf[None, None, :])
    nx, ny, nz = (n // r for n in field.shape)

    def block(a):
        return a.reshape(nx, r, ny, r, nz, r).sum(axis=(1, 3, 5))
    return block(vol * field) / block(vol)


class TestS7ConservativeAtRatioTwo(unittest.TestCase):

    def test_cell_means(self):
        rng = np.random.default_rng(51)
        for stretched in (False, True):
            parent = (NestGrid.from_faces(np.linspace(0, 48, 5), np.linspace(0, 36, 4),
                                          np.cumsum(np.r_[0.0, 2.0 + np.arange(5) ** 1.3]))
                      if stretched else NestGrid.uniform(4, 3, 5, 48.0, 36.0, 40.0))
            child = refined(parent, 2)
            sc = {"thl": 290.0 + rng.normal(size=parent.component_shape("c")),
                  "s1": rng.normal(size=parent.component_shape("c"))}
            fluid = rng.random((parent.itot, parent.jtot, parent.ktot)) > 0.2
            for prolongation in ("linear", "constant"):
                for masks in (None, stagger_masks_from_ibm(fluid)):
                    with self.subTest(stretched=stretched, prolongation=prolongation,
                                      masked=masks is not None):
                        out = interpolate_child_scalars(parent, sc, child,
                                                        prolongation=prolongation,
                                                        parent_masks=masks)
                        for s in sc:
                            self.assertEqual(out[s].shape, child.component_shape("c"))
                            np.testing.assert_allclose(parent_cell_means(child, out[s], 2),
                                                       sc[s], rtol=1e-13, atol=1e-12)
                        if prolongation == "linear" and masks is None:
                            # not merely the piecewise constant
                            self.assertFalse(np.array_equal(
                                out["s1"], np.repeat(np.repeat(np.repeat(
                                    sc["s1"], 2, 0), 2, 1), 2, 2)))

    def test_slabs_are_the_cut_of_the_full_interpolation(self):
        parent = NestGrid.uniform(4, 3, 5, 48.0, 36.0, 40.0)
        child = refined(parent, 2)
        rng = np.random.default_rng(52)
        pu, pv, pw = (rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
        sc = {"qt": rng.random(parent.component_shape("c"))}
        slabs = slabs_from_parent(parent, pu, pv, pw, child=child, nzone=3, scalars=sc)
        full = interpolate_child_fields(parent, pu, pv, pw, child, scalars=sc)
        cut = slabs_from_fields(child, 3, *full[:3], scalars=full[3])
        for name in cut:
            np.testing.assert_allclose(slabs[name], cut[name], rtol=0, atol=1e-13,
                                       err_msg=name)

    def test_constant_field_is_kept(self):
        parent = NestGrid.uniform(4, 3, 5, 48.0, 36.0, 40.0)
        child = refined(parent, 2)
        sc = {"thl": np.full(parent.component_shape("c"), 293.15)}
        out = interpolate_child_scalars(parent, sc, child)
        np.testing.assert_allclose(out["thl"], 293.15, rtol=1e-15)

    def test_parent_shape_is_checked(self):
        parent = NestGrid.uniform(4, 3, 5, 48.0, 36.0, 40.0)
        with self.assertRaises(ConfigurationError):
            interpolate_child_scalars(parent, {"thl": np.zeros((5, 3, 5))}, refined(parent, 2))


# --------------------------------------------------------------------------- #
# S8 -- no scalars: the schema 3 file
# --------------------------------------------------------------------------- #


class TestS8ScalarFreeIsSchemaThree(_TmpCase):

    IGNORED = {"udales_nesting_schema", "created", "tool_version", "scalars", "nscalar"}

    def compare(self, path_a, path_b, ignore_vars=()):
        with Dataset(path_a) as a, Dataset(path_b) as b:
            ga = {k: a.getncattr(k) for k in a.ncattrs() if k not in self.IGNORED}
            gb = {k: b.getncattr(k) for k in b.ncattrs() if k not in self.IGNORED}
            self.assertEqual(ga.keys(), gb.keys())
            for k in ga:
                np.testing.assert_array_equal(ga[k], gb[k], err_msg=k)
            self.assertEqual({k: len(v) for k, v in a.dimensions.items()},
                             {k: len(v) for k, v in b.dimensions.items()})
            names_b = [n for n in b.variables if n not in ignore_vars]
            self.assertEqual(list(a.variables), names_b)
            for name in a.variables:
                va, vb = a.variables[name], b.variables[name]
                self.assertEqual(va.dimensions, vb.dimensions, name)
                self.assertEqual(va.chunking(), vb.chunking(), name)
                self.assertEqual({k: va.getncattr(k) for k in va.ncattrs()},
                                 {k: vb.getncattr(k) for k in vb.ncattrs()}, name)
                self.assertEqual(np.asarray(va[:]).tobytes(), np.asarray(vb[:]).tobytes(), name)

    def test_schema_4_without_scalars_is_schema_3(self):
        for nzone_top in (0, 2):
            for initial in (False, True):
                with self.subTest(nzone_top=nzone_top, initial=initial):
                    data = strip_scalars(random_data(nzone_top=nzone_top, initial=initial))
                    apply_divergence_correction(data)
                    p4 = self.write(data, f"v4_{nzone_top}_{initial}.nc")
                    p3 = self.write(data, f"v3_{nzone_top}_{initial}.nc", schema=3)
                    with Dataset(p4) as ds:
                        self.assertEqual(int(ds.udales_nesting_schema), SCHEMA_VERSION)
                        self.assertEqual(ds.scalars, "")
                        self.assertEqual(int(ds.nscalar), 0)
                    with Dataset(p3) as ds:
                        self.assertNotIn("scalars", ds.ncattrs())
                        self.assertEqual(int(ds.udales_nesting_schema), 3)
                    self.compare(p3, p4)

    def test_adding_scalars_leaves_the_velocity_file_alone(self):
        data = random_data(nzone_top=2, initial=True)
        plain = strip_scalars(data)
        data.created = plain.created = "fixed"
        data.creator = "test"
        apply_divergence_correction(data)
        apply_divergence_correction(plain)
        pa = self.write(plain, "plain.nc")
        pb = self.write(data, "scal.nc")
        self.compare(pa, pb, ignore_vars=set(
            f"{s}_{suffix}" for s in SCALARS for suffix in FACES + (TOP_FACE, "init")))


# --------------------------------------------------------------------------- #
# S9 -- writer and builder paths
# --------------------------------------------------------------------------- #


class TestS9WriterPaths(_TmpCase):

    def test_streaming_equals_whole_record(self):
        data = random_data(nzone_top=2, initial=True)
        apply_divergence_correction(data)
        whole = self.write(data, "whole.nc")
        stream = self.tmp / "stream.nc"
        raw = random_data(nzone_top=2, initial=True)     # same seed: uncorrected copy
        with NestingWriter(stream, raw.grid, raw.nzone, nzone_top=2, parent_dt=60.0,
                           parent_dx=20.0, scalars=raw.scalars, created=data.created,
                           creator=data.creator) as w:
            for n in range(raw.ntime):
                w.append_level(raw.times[n], {k: v[n] for k, v in raw.slabs.items()},
                               initial_fields=raw.initial_fields if n == 0 else None)
        a, b = read_nesting_file(whole), read_nesting_file(stream)
        for name in data.slabs:
            np.testing.assert_allclose(a.slabs[name], b.slabs[name], rtol=0, atol=1e-13,
                                       err_msg=name)
        for k in data.initial_fields:
            np.testing.assert_allclose(a.initial_fields[k], b.initial_fields[k], rtol=0,
                                       atol=1e-11, err_msg=k)

    def test_writer_errors(self):
        data = random_data(scalars=("thl", "qt"))
        level = {k: v[0] for k, v in data.slabs.items()}
        cases = {
            "missing": ({k: v for k, v in level.items() if k != "qt_east"}, ("thl", "qt")),
            "undeclared": (level, ("thl",)),
            "undeclared, none": (level, ()),
            "nan": ({**level, "thl_west": np.full_like(level["thl_west"], np.nan)},
                    ("thl", "qt")),
            "shape": ({**level, "thl_west": level["thl_west"][:, :, :2]}, ("thl", "qt")),
        }
        for label, (slabs, scalars) in cases.items():
            with self.subTest(label):
                path = self.tmp / "e.nc"
                w = NestingWriter(path, data.grid, data.nzone, parent_dt=60.0, scalars=scalars)
                w.open()
                with self.assertRaises((ConfigurationError, NestingSchemaError)):
                    w.append_level(0.0, slabs)
                self.assertFalse(path.exists())

    def test_initial_condition_must_carry_every_scalar(self):
        data = random_data(scalars=("thl",), initial=True)
        init = {c: data.initial_fields[c] for c in COMPONENTS}
        w = NestingWriter(self.tmp / "i.nc", data.grid, data.nzone, parent_dt=60.0,
                          scalars=("thl",))
        w.open()
        with self.assertRaises(ConfigurationError):
            w.append_level(0.0, {k: v[0] for k, v in data.slabs.items()}, initial_fields=init)

    def test_nesting_data_from_parent(self):
        parent = NestGrid.uniform(4, 3, 9, 48.0, 36.0, 45.0)
        child = refined(NestGrid.uniform(4, 3, 5, 48.0, 36.0, 25.0), 2)
        rng = np.random.default_rng(61)
        fields = [tuple(rng.normal(size=parent.component_shape(c)) for c in COMPONENTS)
                  for _ in range(2)]
        scal = [{"s1": rng.normal(size=parent.component_shape("c")),
                 "thl": 290 + rng.normal(size=parent.component_shape("c"))} for _ in range(2)]
        data = nesting_data_from_parent(parent, child, 3, [0.0, 10.0], fields, initial=True,
                                        nzone_top=2, scalar_fields=scal)
        self.assertEqual(data.scalars, ("thl", "s1"))
        for n in range(2):
            ref = slabs_from_parent(parent, *fields[n], child=child, nzone=3, nzone_top=2,
                                    scalars=scal[n])
            for name in ("thl_west", "s1_north", "thl_top"):
                np.testing.assert_array_equal(data.slabs[name][n], ref[name])
        np.testing.assert_array_equal(
            data.initial_fields["s1"], interpolate_child_scalars(parent, scal[0], child)["s1"])
        apply_divergence_correction(data)
        path = self.write(data, "p.nc")
        validate_nesting_file(path)
        with self.assertRaises(ConfigurationError):
            nesting_data_from_parent(parent, child, 3, [0.0, 10.0], fields,
                                     scalar_fields=[scal[0], {"thl": scal[1]["thl"]}])


# --------------------------------------------------------------------------- #
# S10 -- sync_initial_condition
# --------------------------------------------------------------------------- #


class TestS10SyncLeavesScalars(unittest.TestCase):

    def test_sync(self):
        data = random_data(nzone_top=2, initial=True)
        apply_divergence_correction(data, project_initial=False)
        before = {s: data.initial_fields[s].copy() for s in SCALARS}
        sync_initial_condition(data)
        for s in SCALARS:
            self.assertEqual(data.initial_fields[s].tobytes(), before[s].tobytes(), s)


# --------------------------------------------------------------------------- #
# S11 -- NestingData checks
# --------------------------------------------------------------------------- #


class TestS11NestingDataChecks(unittest.TestCase):

    def test_errors(self):
        good = random_data(scalars=("thl", "qt"), nzone_top=2, initial=True)

        def build(slabs=None, init=None, **kw):
            return NestingData(grid=good.grid, nzone=good.nzone, times=good.times,
                               slabs=dict(good.slabs if slabs is None else slabs),
                               parent_dt=60.0, nzone_top=kw.pop("nzone_top", 2),
                               initial_fields=good.initial_fields if init is None else init,
                               **kw)
        build()     # the good case
        bad = {
            "missing lateral": dict(slabs={k: v for k, v in good.slabs.items()
                                           if k != "qt_south"}),
            "missing top": dict(slabs={k: v for k, v in good.slabs.items() if k != "thl_top"}),
            "wrong shape": dict(slabs={**good.slabs, "thl_east": good.slabs["thl_east"][:1]}),
            "undeclared": dict(scalars=("thl",)),
            "init lacks a block": dict(init={k: v for k, v in good.initial_fields.items()
                                             if k != "qt"}),
            "init block shape": dict(init={**good.initial_fields,
                                           "qt": good.initial_fields["qt"][:-1]}),
            "unknown scalar": dict(scalars=("thl", "qt", "e12")),
        }
        for label, kw in bad.items():
            with self.subTest(label), self.assertRaises(ConfigurationError):
                build(**kw)
        no_top = {k: v for k, v in good.slabs.items() if not k.endswith("_top")
                  or k == "thl_top"}
        with self.assertRaises(ConfigurationError):
            build(slabs=no_top, nzone_top=0)

    def test_copy(self):
        data = random_data(nzone_top=2, initial=True, scalar_units={"s2": "ppm"})
        twin = data.copy()
        self.assertEqual(twin.scalars, data.scalars)
        self.assertEqual(twin.scalar_units["s2"], "ppm")
        twin.slabs["thl_west"][:] = 0.0
        self.assertFalse(np.all(data.slabs["thl_west"] == 0.0))


if __name__ == "__main__":
    unittest.main()
