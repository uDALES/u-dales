"""Characterization tests for pure numeric helpers in the radiation section.

These pin the current behaviour of the IO-free compute helpers so they can later
be extracted from the IO/subprocess-heavy RadiationSection without changing
results (task 7 prerequisite).
"""
import sys
import unittest
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from _common import PYTHON_DIR  # noqa: E402

from udprep.udprep_radiation import RadiationSection  # noqa: E402

class TestInterpMakima(unittest.TestCase):
    """Modified-Akima interpolation (RadiationSection._interp_makima)."""

    interp = staticmethod(RadiationSection._interp_makima)

    def test_passes_through_data_points(self):
        x = np.array([0.0, 1, 2, 3, 4])
        y = np.array([0.0, 1, 4, 9, 16])
        np.testing.assert_allclose(self.interp(x, y, x), y)

    def test_reproduces_linear_data_exactly(self):
        x = np.array([0.0, 1, 2])
        y = np.array([0.0, 2, 4])
        np.testing.assert_allclose(self.interp(x, y, np.array([0.5, 1.5])), [1.0, 3.0])

    def test_known_values_on_quadratic_samples(self):
        x = np.array([0.0, 1, 2, 3, 4])
        y = np.array([0.0, 1, 4, 9, 16])
        np.testing.assert_allclose(
            self.interp(x, y, np.array([0.5, 2.5])), [0.3125, 6.239583], rtol=1e-6
        )

    def test_two_points_falls_back_to_linear(self):
        # Regression: two points used to IndexError on m[1]. Now linear.
        x = np.array([0.0, 1.0])
        y = np.array([0.0, 2.0])
        np.testing.assert_allclose(
            self.interp(x, y, np.array([0.0, 0.5, 1.0, 2.0])),  # incl. extrapolation
            [0.0, 1.0, 2.0, 4.0],
        )

    def test_rejects_degenerate_input(self):
        with self.assertRaises(ValueError):
            self.interp(np.array([0.0]), np.array([0.0]), np.array([0.0]))
        with self.assertRaises(ValueError):
            self.interp(np.array([0.0, 0.0]), np.array([1.0, 2.0]), np.array([0.0]))

def _parallel_unit_squares() -> float:
    """View factor between directly opposed unit squares one unit apart."""
    X = Y = 1.0
    return 2.0 / (np.pi * X * Y) * (
        np.log(np.sqrt((1 + X**2) * (1 + Y**2) / (1 + X**2 + Y**2)))
        + X * np.sqrt(1 + Y**2) * np.arctan(X / np.sqrt(1 + Y**2))
        + Y * np.sqrt(1 + X**2) * np.arctan(Y / np.sqrt(1 + X**2))
        - X * np.arctan(X) - Y * np.arctan(Y)
    )


def _perpendicular_unit_squares() -> float:
    """View factor between perpendicular unit squares sharing an edge."""
    W = H = 1.0
    r = np.sqrt(H**2 + W**2)
    a = (1 + W**2) * (1 + H**2) / (1 + W**2 + H**2)
    b = (W**2 * (1 + W**2 + H**2) / ((1 + W**2) * (W**2 + H**2))) ** (W**2)
    c = (H**2 * (1 + H**2 + W**2) / ((1 + H**2) * (H**2 + W**2))) ** (H**2)
    return (W * np.arctan(1 / W) + H * np.arctan(1 / H) - r * np.arctan(1 / r)
            + 0.25 * np.log(a * b * c)) / (np.pi * W)


def _open_unit_cube():
    """Floor (0) and walls (1..4, 1 facing 3, 2 facing 4) of a cube open at the top.

    Analytical view factors: all faces have unit area, so F is symmetric
    (exactly reciprocal), and each row plus the sky view factor (the open top)
    sums to one.
    """
    fpar, fperp = _parallel_unit_squares(), _perpendicular_unit_squares()
    F = np.zeros((5, 5))
    F[0, 1:] = F[1:, 0] = fperp
    for w in range(1, 5):
        opposite = (w + 1) % 4 + 1
        for v in range(1, 5):
            if v != w:
                F[w, v] = fpar if v == opposite else fperp
    svf = np.array([fpar] + [fperp] * 4)
    return F, svf


class TestNetShortwaveReflections(unittest.TestCase):
    """Multi-bounce net shortwave (calc_reflections_sw), uDALES #445.

    Every bounce is followed until the error of the incident shortwave is within
    the common radiation criterion RAD_ATOL + RAD_RTOL*K_down, so the shortwave
    budget closes to that bound.
    """

    @staticmethod
    def _reflect(*args, **kwargs):
        # self is unused by calc_reflections_sw; a bare instance is enough.
        section = object.__new__(RadiationSection)
        return section.calc_reflections_sw(*args, **kwargs)

    @staticmethod
    def _exact(sdir, dsky, vf, svf, albedo):
        kdown = np.linalg.solve(np.eye(len(sdir)) - vf * albedo[None, :], sdir + dsky * svf)
        return (1.0 - albedo) * kdown, kdown

    def _assert_within_criterion(self, knet, sdir, dsky, vf, svf, albedo):
        from udprep import _radiation_compute as rc

        exact, kdown = self._exact(sdir, dsky, vf, svf, albedo)
        tol = (1.0 - albedo) * (rc.RAD_ATOL + rc.RAD_RTOL * kdown)
        self.assertTrue(np.all(np.abs(knet - exact) <= tol), (knet, exact))

    def test_no_view_factors_reduces_to_absorbed_direct_plus_diffuse(self):
        # With vf=0 there are no reflections: knet = (1-albedo)*(sdir + dsky*svf).
        knet = self._reflect(
            np.array([100.0, 200.0]), 0.0, np.zeros((2, 2)),
            np.array([1.0, 1.0]), np.array([0.5, 0.5]),
        )
        np.testing.assert_allclose(knet, [50.0, 100.0])

    def test_mutual_reflection_between_two_facets(self):
        # K1 = 100 + 0.25 K2, K2 = 0.25 K1  ->  knet = 0.5*(320/3, 80/3)
        args = (np.array([100.0, 0.0]), 0.0, np.array([[0.0, 0.5], [0.5, 0.0]]),
                np.array([0.5, 0.5]), np.array([0.5, 0.5]))
        knet = self._reflect(*args)
        np.testing.assert_allclose(knet, [160.0 / 3.0, 40.0 / 3.0], atol=0.05)
        self._assert_within_criterion(knet, *args)

    def test_diffuse_sky_contribution(self):
        args = (np.array([50.0, 50.0]), 100.0, np.array([[0.0, 0.5], [0.5, 0.0]]),
                np.array([0.3, 0.7]), np.array([0.2, 0.2]))
        knet = self._reflect(*args)
        np.testing.assert_allclose(knet, [74.343434, 103.434343], atol=0.25)  # criterion: 0.1 + 0.1 % of K_down
        self._assert_within_criterion(knet, *args)

    def test_zero_albedo_absorbs_all_incoming(self):
        # albedo=0 -> nothing reflected -> knet == sdir + dsky*svf.
        knet = self._reflect(
            np.array([80.0, 120.0]), 50.0, np.array([[0.0, 1.0], [1.0, 0.0]]),
            np.array([0.5, 0.5]), np.array([0.0, 0.0]),
        )
        np.testing.assert_allclose(knet, [80.0 + 50.0 * 0.5, 120.0 + 50.0 * 0.5])

    def test_open_cube_view_factors_are_reciprocal_and_closed(self):
        F, svf = _open_unit_cube()
        np.testing.assert_allclose(F, F.T, atol=1e-15)
        np.testing.assert_allclose(F.sum(axis=1) + svf, 1.0, atol=1e-12)

    def test_open_cube_shortwave_budget_closes(self):
        # What enters through the open top is absorbed or leaves through it again.
        from udprep import _radiation_compute as rc

        F, svf = _open_unit_cube()
        sdir = np.array([600.0, 300.0, 0.0, 0.0, 0.0])
        dsky = 120.0
        for albedo in (np.full(5, 0.3), np.array([0.9, 0.8, 0.1, 0.5, 0.95])):
            with self.subTest(albedo=albedo):
                knet = self._reflect(sdir, dsky, F, svf, albedo)
                self._assert_within_criterion(knet, sdir, dsky, F, svf, albedo)
                kdown = knet / (1.0 - albedo)
                entering = np.sum(sdir + dsky * svf)
                escaping = np.sum(svf * albedo * kdown)
                bound = np.sum(rc.RAD_ATOL + rc.RAD_RTOL * kdown)
                self.assertLessEqual(abs(entering - knet.sum() - escaping), bound)

    def test_high_albedo_is_not_truncated(self):
        # The former 1 %-per-bounce stop lost ~1 % here; the error bound does not.
        F, svf = _open_unit_cube()
        sdir = np.array([800.0, 0.0, 0.0, 0.0, 0.0])
        albedo = np.full(5, 0.9)
        knet = self._reflect(sdir, 0.0, F, svf, albedo)
        exact, _ = self._exact(sdir, 0.0, F, svf, albedo)
        self.assertLess(abs(knet.sum() - exact.sum()) / exact.sum(), 1e-3)

    def test_validation(self):
        with self.assertRaises(ValueError):
            self._reflect(np.array([1.0, 2.0]), 0.0, np.zeros((2, 2)),
                          np.array([1.0]), np.array([0.5, 0.5]))  # shape mismatch
        with self.assertRaises(ValueError):
            self._reflect(np.array([1.0]), 0.0, np.zeros((1, 1)),
                          np.array([1.0]), np.array([0.5]), rtol=0.0, atol=0.0)

    def test_non_decaying_reflections_raise(self):
        # two perfect mirrors that only see each other
        with self.assertRaises(RuntimeError):
            self._reflect(np.array([1.0, 0.0]), 0.0, np.array([[0.0, 1.0], [1.0, 0.0]]),
                          np.array([0.0, 0.0]), np.array([1.0, 1.0]))

    def test_mirror_without_sky_converges_with_two_step_bound(self):
        # facet 0 has no sky and sees only facet 1, a perfect mirror that sees
        # half sky: rho_1 = 1 but rho_2 = 0, and x is exact after two passes:
        # x1 = s1, x0 = s0 + x1
        from udprep import _radiation_compute as rc
        x = rc.incident_with_reflections(
            np.array([10.0, 20.0]), np.array([[0.0, 1.0], [0.5, 0.0]]),
            np.array([0.0, 1.0]))
        np.testing.assert_allclose(x, [30.0, 20.0])

    def test_iteration_cap_warns_and_returns_last_iterate(self):
        # slow decay (rho = 0.99) cannot meet the criterion in 5 passes
        from udprep import _radiation_compute as rc
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            x = rc.incident_with_reflections(
                np.array([100.0]), np.array([[0.99]]), np.array([1.0]), max_iter=5)
        messages = [str(w.message) for w in caught if issubclass(w.category, RuntimeWarning)]
        self.assertTrue(any("not converged after 5 iterations" in m and "facet 0" in m
                            for m in messages))
        np.testing.assert_allclose(x, 100.0 * sum(0.99**k for k in range(6)))

    def test_rtol_is_active(self):
        # one facet reflecting into itself: x = s/(1-r); with atol tiny the
        # relative criterion alone must stop the iteration near 1e-3
        from udprep import _radiation_compute as rc
        x = rc.incident_with_reflections(
            np.array([1000.0]), np.array([[0.5]]), np.array([0.9]),
            rtol=1e-3, atol=1e-12)
        exact = 1000.0 / (1.0 - 0.45)
        self.assertLessEqual(abs(x[0] - exact), 1e-3 * x[0])
        self.assertGreater(abs(x[0] - exact), 1e-6 * exact)  # stopped early

    def test_section_wrapper_delegates_to_pure_function(self):
        from udprep import _radiation_compute as rc

        args = (np.array([100.0, 0.0]), 0.0, np.array([[0.0, 0.5], [0.5, 0.0]]),
                np.array([0.5, 0.5]), np.array([0.5, 0.5]))
        np.testing.assert_allclose(
            self._reflect(*args), rc.net_shortwave_reflections(*args)
        )

class TestNonScatteringShortwave(unittest.TestCase):
    def test_absorbed_direct_plus_diffuse(self):
        from udprep import _radiation_compute as rc

        knet = rc.net_shortwave_nonscattering(
            np.array([100.0, 200.0]), 50.0, np.array([0.5, 1.0]), np.array([0.2, 0.4])
        )
        # (1-albedo) * (sdir + dsky*fss)
        np.testing.assert_allclose(knet, [0.8 * (100 + 25), 0.6 * (200 + 50)])


class TestSolverSolidMaskHandling(unittest.TestCase):
    """P4: the solver must not silently mis-compute when the IBM solid mask is
    absent (Moller truncated the traced volume; facsec produced sdir~0)."""

    @staticmethod
    def _grid(ktot=10):
        from types import SimpleNamespace

        return SimpleNamespace(
            Sc=None, ktot=ktot, zm=np.arange(float(ktot)),
            zsize=float(ktot), dzt=np.ones(ktot),
        )

    def test_ktot_covers_mesh_extent_when_solid_absent(self):
        from types import SimpleNamespace

        from udprep.directshortwave import _compute_ktot_and_z_edges

        grid = self._grid()
        # Without any hint, no-solid + no-veg collapses to ktot=2 (the old bug).
        ktot_bare, *_ = _compute_ktot_and_z_edges(grid, None)
        self.assertEqual(ktot_bare, 2)
        # With a mesh whose top is at z=5.5, the traced volume now reaches it.
        mesh = SimpleNamespace(vertices=np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 5.5]]))
        ktot, z_edges, z_max, _ = _compute_ktot_and_z_edges(grid, None, mesh=mesh)
        self.assertGreater(ktot, ktot_bare)
        self.assertGreaterEqual(float(z_edges[-1]), 5.5)

    def test_facsec_raises_without_solid_mask(self):
        import trimesh
        from types import SimpleNamespace

        from exceptions import RadiationError
        from udprep.directshortwave import DirectShortwaveSolver

        box = trimesh.creation.box(extents=(2.0, 2.0, 2.0))
        sim = SimpleNamespace(
            geom=SimpleNamespace(stl=box),
            Sc=None, dx=1.0, dy=1.0, itot=4, jtot=4, ktot=6,
            zm=np.arange(6.0), zsize=6.0, dzt=np.ones(6),
        )
        with self.assertRaises(RadiationError):
            DirectShortwaveSolver(sim, method="facsec")


class TestShortwaveStaleness(unittest.TestCase):
    """P5: cached Sdir/netsw must be re-derived when the inputs change, so a
    sun-position sweep does not keep returning the first run's result."""

    def _section(self, tmp, nfcts=3):
        from types import SimpleNamespace

        from udprep.udprep_radiation import RadiationSection

        sim = SimpleNamespace(
            path=Path(tmp), expnr="001", stl_file="geom.stl",
            geom=SimpleNamespace(stl=SimpleNamespace(
                faces=np.zeros((nfcts, 3), dtype=int),
                face_normals=np.zeros((nfcts, 3)),
            )),
        )
        sim.assign_prop_to_fac = lambda _p: np.zeros(nfcts)
        section = RadiationSection("radiation", {}, sim=sim, defaults={})
        section.view3d_out = 0
        section.lvfsparse = False
        section.maxD = 100.0
        section.Dsky = 50.0
        # Isolate the file-cache logic from the numba solver / View3D.
        section.calc_view_factors = lambda **kw: (object(), np.zeros(nfcts), {})
        section.calc_reflections_sw = lambda sdir, *a, **k: sdir * 2.0
        return section

    def test_recomputes_when_sun_changes(self):
        with TemporaryDirectory() as tmp:
            section = self._section(tmp)
            calls = []

            def fake_direct(nsun, irr, method=None, **kw):
                calls.append(np.asarray(nsun, float).copy())
                return np.full(3, float(nsun[2]) * irr), np.zeros(0), {}

            section.calc_direct_sw = fake_direct
            sdir1, k1, _ = section.calc_short_wave(np.array([0.0, 0.0, 1.0]), 100.0)
            sdir2, k2, _ = section.calc_short_wave(np.array([0.0, 1.0, 0.5]), 100.0)
            self.assertEqual(len(calls), 2)               # recomputed, not cached-stale
            self.assertFalse(np.allclose(sdir1, sdir2))   # reflects the new sun
            np.testing.assert_allclose(k2, sdir2 * 2.0)   # netsw re-derived too

    def test_reuses_when_inputs_identical(self):
        with TemporaryDirectory() as tmp:
            section = self._section(tmp)
            calls = []

            def fake_direct(nsun, irr, method=None, **kw):
                calls.append(1)
                return np.full(3, 42.0), np.zeros(0), {}

            section.calc_direct_sw = fake_direct
            section.calc_short_wave(np.array([0.0, 0.0, 1.0]), 100.0)
            section.calc_short_wave(np.array([0.0, 0.0, 1.0]), 100.0)
            self.assertEqual(len(calls), 1)               # identical inputs -> reuse Sdir.txt


if __name__ == "__main__":
    unittest.main()
