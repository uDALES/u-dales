import contextlib
import io
import sys
import types
import unittest
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import numpy as np
from netCDF4 import Dataset
from scipy import sparse

from _common import PYTHON_DIR

from udbase import UDBase  # noqa: E402
from udprep.udprep import Section, SectionSpec, SKIP, UDPrep  # noqa: E402
from udprep.udprep_bcs import SPEC as BCS_SPEC  # noqa: E402
from udprep.udprep_ibm import IBMSection  # noqa: E402
from udprep.udprep_radiation import RadiationSection, SPEC as RADIATION_SPEC  # noqa: E402
from udprep.udprep_seb import SEBSection  # noqa: E402
from udgeom.view3d import (  # noqa: E402
    ViewFactorRepairLimits,
    ViewFactorValidationError,
)

class DummySection(Section):
    def ping(self):
        self.called = True

    def accept_named(self, force=False):
        self.force_seen = force

    def accept_kwargs(self, **kwargs):
        self.kwargs_seen = kwargs

def _make_veg_case(case_dir, expnr, nveg):
    """namoptions and veg.nc.inp with ``nveg`` points: veg_forcing.nc.inp /sw drives it."""
    import udbase
    case_dir = Path(case_dir)
    (case_dir / f"namoptions.{expnr}").write_text(
        "&DOMAIN\nitot = 4\njtot = 4\nktot = 3\nxlen = 40.0\nylen = 40.0\n/\n"
        "&INPS\nltrees = .true.\n/\n", encoding="ascii")
    ones = np.ones(nveg, dtype=np.int32)
    group = {"i": ones, "j": ones, "k": ones, "id": ones, "zt": np.array([0.5, 1.5, 2.5])}
    for name in ("lad", "cd", "ud", "dec", "lsize", "r_s"):
        group[name] = np.zeros(nveg)
    udbase.write_input_groups(case_dir, "veg", {"/": group}, expnr=expnr)


def _read_sw(case_dir, expnr):
    from udbase_inputs.ncio import read_input_file
    return read_input_file(Path(case_dir) / f"veg_forcing.nc.inp.{expnr}")[1]["/sw"]


def _ensure_namoptions(case_dir, expnr):
    """Ensure a minimal ``namoptions.<expnr>`` exists for synthetic unit-test sims."""
    case_dir = Path(case_dir)
    nm = case_dir / f"namoptions.{expnr}"
    if not nm.is_file():
        nm.write_text(
            f"&RUN\niexpnr = {int(expnr)}\n/\n"
            "&DOMAIN\nitot = 4\njtot = 4\nktot = 4\nxlen = 16.0\nylen = 16.0\n/\n",
            encoding="ascii",
        )


def _write_minimal_seb_nc(case_dir, expnr, sim=None):
    """Write a minimal ``seb.nc.inp.<expnr>`` (/materials) so seb_forcing.nc.inp can drive it."""
    import udbase
    from udbase_inputs import writer
    from udbase_inputs.schema import group_path

    _ensure_namoptions(case_dir, expnr)
    row = np.array([[1, 0, 0.05, 0.00035, 0.5, 0.85, 0.1, 2e6, 1.0, 4e-7, 4e-7]], dtype=float)
    cfg = writer.config_from_sim(sim, case_dir=case_dir, expnr=expnr) if sim is not None else None
    return udbase.write_input_groups(
        case_dir,
        "seb",
        {group_path("seb", "materials"): IBMSection._build_materials_group(row, 1)},
        expnr=expnr,
        cfg=cfg,
    )


def _write_seb_forcing_sw(case_dir, expnr, times, netsw, sim=None):
    """Write ``seb_forcing.nc.inp.<expnr>`` ``/sw`` (creating ``seb.nc.inp`` if absent)."""
    import udbase
    from udbase_inputs import writer
    from udbase_inputs.schema import file_name, group_path, var_name

    case_dir = Path(case_dir)
    if not (case_dir / file_name("seb", expnr)).is_file():
        _write_minimal_seb_nc(case_dir, expnr, sim=sim)
    cfg = writer.config_from_sim(sim, case_dir=case_dir, expnr=expnr) if sim is not None else None
    return udbase.write_input_groups(
        case_dir,
        "seb_forcing",
        {
            group_path("seb_forcing", "sw"): {
                var_name("seb_forcing", "sw", "time_sw"): np.asarray(times, dtype=np.float64),
                var_name("seb_forcing", "sw", "netsw"): np.asarray(netsw, dtype=np.float64),
            }
        },
        expnr=expnr,
        cfg=cfg,
    )


class DummySim:
    def __init__(self, expnr="999", path=None):
        self.expnr = expnr
        self.path = Path(path or ".")
        self.saved = []
        self.foo = 10
        self.bar = 5

    def save_param(self, key, value):
        self.saved.append((key, value))

class FakeSection:
    def __init__(self, name, values, sim=None, defaults=None):
        self._name = name
        self.sim = sim
        self._defaults = defaults or {}
        self.values = dict(values)
        for key, val in values.items():
            setattr(self, key, val)
        self.run_all_calls = []
        self.write_changed_params_calls = 0
        self.show_changed_params_calls = 0

    def run_all(self, **kwargs):
        self.run_all_calls.append(kwargs)

    def write_changed_params(self):
        self.write_changed_params_calls += 1

    def show_changed_params(self):
        self.show_changed_params_calls += 1

    def __repr__(self):
        return f"{self._name}:"

class TestSectionCore(unittest.TestCase):
    def test_resolve_default_supports_fraction_reference(self):
        ctx = types.SimpleNamespace(foo=12.0, bar=3.0)
        value = Section.resolve_default(
            "grid",
            "ratio",
            ctx,
            {"grid": {"ratio": "foo / bar"}},
            {},
        )
        self.assertEqual(value, 4.0)

    def test_resolve_default_does_not_split_non_identifier_slash_string(self):
        # P17: a string default containing "/" that is not an identifier/identifier
        # fraction (e.g. a path or a units label) must be returned verbatim, not
        # interpreted as a division of two ctx attributes.
        ctx = types.SimpleNamespace()
        for literal in ("some/path", "W/m2", "1/foo", "foo/2"):
            with self.subTest(literal=literal):
                value = Section.resolve_default(
                    "grid",
                    "label",
                    ctx,
                    {"grid": {"label": literal}},
                    {},
                )
                self.assertEqual(value, literal)

    def test_resolve_default_falls_back_to_callable(self):
        ctx = types.SimpleNamespace(foo=8)
        value = Section.resolve_default(
            "grid",
            "bar",
            ctx,
            {},
            {"bar": lambda obj: obj.foo + 1},
        )
        self.assertEqual(value, 9)

    def test_resolve_default_returns_skip_for_missing(self):
        value = Section.resolve_default("grid", "missing", object(), {}, {})
        self.assertIs(value, SKIP)

    def test_run_steps_filters_kwargs_by_signature(self):
        section = DummySection("dummy", {})
        section.run_steps(
            "dummy",
            [
                ("accept_named", section.accept_named),
                ("accept_kwargs", section.accept_kwargs),
            ],
            force=True,
            ignored=123,
        )
        self.assertTrue(section.force_seen)
        self.assertEqual(section.kwargs_seen, {"force": True, "ignored": 123})

    def test_write_changed_params_skips_arrays_and_nested_collections(self):
        sim = DummySim()
        section = Section(
            "dummy",
            {
                "alpha": 2,
                "arr": np.array([1, 2]),
                "nested": [1, np.array([2, 3])],
            },
            sim=sim,
            defaults={"alpha": 1, "arr": np.array([0]), "nested": []},
        )
        with mock.patch.object(section, "save_param") as mock_sp:
            section.write_changed_params()
        mock_sp.assert_called_once_with("alpha", 2)

    def test_changed_params_detects_numpy_arrays(self):
        section = Section(
            "dummy",
            {"arr": np.array([1, 2]), "same": np.array([3])},
            defaults={"arr": np.array([1, 3]), "same": np.array([3])},
        )
        changed = section._changed_params()
        self.assertEqual(len(changed), 1)
        self.assertEqual(changed[0][0], "arr")

class TestIBMSection(unittest.TestCase):
    def setUp(self):
        self.temp_dir = TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.workdir = Path(self.temp_dir.name)

    def _make_section(self, **overrides):
        _ensure_namoptions(self.workdir, "321")
        sim = types.SimpleNamespace(
            path=self.workdir,
            expnr="321",
            geom=object(),
        )
        values = {
            "libm": True,
            "gen_geom": True,
            "geom_path": "",
            "lfacetuniform": False,
            "iwallmom": 2,
            "ltempeq": False,
            "lmoist": False,
            "lwritefac": False,
            "stl_ground": True,
            "diag_neighbs": True,
            "nompthreads": 8,
            "ibmtol": 5e-4,
            "ray_dir_u": [0.0, 0.0, 1.0],
            "ray_dir_v": [0.0, 0.0, 1.0],
            "ray_dir_w": [0.0, 0.0, 1.0],
            "ray_dir_c": [0.0, 0.0, 1.0],
            "read_types": False,
            "types_path": "",
        }
        values.update(overrides)
        return IBMSection("ibm", values, sim=sim, defaults={})

    def _udbase_section(self, **overrides):
        """An IBM section on a real UDBase (the IBM readers go through it); 4x4x4 grid, expnr 321."""
        (self.workdir / "namoptions.321").write_text(
            "&RUN\niexpnr = 321\n/\n&DOMAIN\nitot = 4\njtot = 4\nktot = 4\nxlen = 40.0\n"
            "ylen = 40.0\nzsize = 40.0\n/\n&WALLS\nlibm = .true.\n/\n", encoding="ascii")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sim = UDBase("321", self.workdir, load_geometry=False, suppress_load_warnings=True)
        old = self._make_section(**overrides)
        section = IBMSection("ibm", {k: getattr(old.sim, k) for k in old._fields}, sim=sim, defaults={})
        sim.geom = object()
        return section

    def _recording_section(self, **overrides):
        section = self._make_section(**overrides)
        calls = []
        section.run_ibm = mock.Mock(side_effect=lambda backend="f2py": calls.append(("run_ibm", backend)))
        section.write_facets = mock.Mock(side_effect=lambda: calls.append(("write_facets", None)))
        section.write_facets_unused = mock.Mock(side_effect=lambda: calls.append(("write_facets_unused", None)))
        section.write_facetarea = mock.Mock(side_effect=lambda: calls.append(("write_facetarea", None)))
        section.generate_factypes = mock.Mock(side_effect=lambda: calls.append(("generate_factypes", None)))
        section.write_factypes = mock.Mock(side_effect=lambda: calls.append(("write_factypes", None)))
        section.copy_geom_outputs = mock.Mock(side_effect=lambda: calls.append(("copy_geom_outputs", None)))
        return section, calls

    def test_run_all_orchestrates_ibm_preprocessing_modes(self):
        with self.subTest("generate geometry and default factypes"):
            section, calls = self._recording_section()
            section.run_all(backend="legacy")

            self.assertEqual(
                calls,
                [
                    ("run_ibm", "legacy"),
                    ("write_facets", None),
                    ("write_facetarea", None),
                    ("generate_factypes", None),
                    ("write_factypes", None),
                ],
            )

        with self.subTest("write unused facets when c facet sections are enabled"):
            section, calls = self._recording_section(ltempeq=True)
            section.run_all()

            self.assertEqual(
                calls,
                [
                    ("run_ibm", "f2py"),
                    ("write_facets", None),
                    ("write_facetarea", None),
                    ("write_facets_unused", None),
                    ("generate_factypes", None),
                    ("write_factypes", None),
                ],
            )

        with self.subTest("preserve existing factypes"):
            section, calls = self._recording_section()
            _write_minimal_seb_nc(self.workdir, "321", sim=section.sim)
            with self.assertWarns(UserWarning):
                section.run_all()

            self.assertEqual(
                calls,
                [
                    ("run_ibm", "f2py"),
                    ("write_facets", None),
                    ("write_facetarea", None),
                ],
            )

        with self.subTest("copy existing geometry outputs"):
            section, calls = self._recording_section(gen_geom=False)
            section.run_all()

            self.assertEqual(calls, [("copy_geom_outputs", None)])

        with self.subTest("copy existing geometry outputs with c sections"):
            section, calls = self._recording_section(gen_geom=False, ltempeq=True)
            section.run_all()

            self.assertEqual(calls, [("copy_geom_outputs", None)])

        with self.subTest("skip when IBM disabled"):
            section, calls = self._recording_section(libm=False)
            section.run_all()

            self.assertEqual(calls, [])

    def test_write_facets_unused_records_facets_without_c_sections(self):
        section = self._udbase_section(ltempeq=True)
        section.sim.nfcts = 5
        section.sim.calculate_facet_sections_c = True
        (self.workdir / "facet_sections_c.txt").write_text(
            "# facet area flux point distance\n"
            "1 0.5 10 0.1\n"
            "3 0.7 11 0.2\n"
            "3 0.2 12 0.3\n",
            encoding="ascii",
        )

        section.write_facets_unused()

        self.assertEqual((self.workdir / "facets_unused.321").read_text(encoding="ascii"), "2\n4\n5\n")

    def test_write_facets_unused_writes_empty_file_when_all_facets_are_used(self):
        section = self._udbase_section(ltempeq=True)
        section.sim.nfcts = 3
        section.sim.calculate_facet_sections_c = True
        (self.workdir / "facet_sections_c.txt").write_text(
            "# facet area flux point distance\n"
            "1 0.5 10 0.1\n"
            "2 0.7 11 0.2\n"
            "3 0.2 12 0.3\n",
            encoding="ascii",
        )

        section.write_facets_unused()

        self.assertEqual((self.workdir / "facets_unused.321").read_text(encoding="ascii"), "")

    def test_copy_geom_outputs_copies_existing_facets_unused(self):
        geom_path = self.workdir / "geom"
        geom_path.mkdir()
        for name in ("solid_c.txt", "fluid_boundary_c.txt"):
            (geom_path / name).write_text("# header\n1 2 3\n", encoding="ascii")
        (geom_path / "facet_sections_c.txt").write_text("# header\n1 0.5 1 0.1\n", encoding="ascii")
        (geom_path / "facets.inp.999").write_text(
            "# type nx ny nz\n1 0.0 0.0 1.0\n1 0.0 1.0 0.0\n1 1.0 0.0 0.0\n-1 0.0 0.0 1.0\n",
            encoding="ascii",
        )
        (geom_path / "facetarea.inp.999").write_text("# area\n1.0\n1.0\n1.0\n1.0\n", encoding="ascii")
        (geom_path / "factypes.inp.999").write_text(
            "# wall types\n# 1=concrete, -1=asphalt\n# cols\n"
            " 1 0 0.05 0.00035 0.5 0.85 0.1 2e6 1.0 4e-7 4e-7\n"
            "-1 0 0.05 0.00035 0.3 0.90 0.2 1.8e6 0.8 3e-7 3e-7\n",
            encoding="ascii",
        )
        (geom_path / "facets_unused.999").write_text("2,4\n", encoding="ascii")

        section = self._udbase_section(
            gen_geom=False,
            geom_path=str(geom_path),
            iwallmom=1,
            ltempeq=True,
        )
        section.sim.geom = types.SimpleNamespace(stl=types.SimpleNamespace(faces=[0, 1, 2, 3]))
        section.sim.calculate_facet_sections_uvw = False
        section.sim.calculate_facet_sections_c = True
        section.save_param = mock.Mock()

        section.copy_geom_outputs()

        self.assertEqual(section.sim.nsolpts_c, 1)
        self.assertTrue((self.workdir / "udales.nc.inp.321").is_file())
        self.assertTrue((self.workdir / "geometry.nc.inp.321").is_file())
        self.assertTrue((self.workdir / "seb.nc.inp.321").is_file())
        self.assertFalse((self.workdir / "solid_c.txt").exists())

        self.assertEqual((self.workdir / "facets_unused.321").read_text(encoding="ascii"), "2,4\n")

    def test_write_facets_reads_case_relative_headerless_type_file(self):
        from udbase_inputs.ncio import read_input_file
        from udbase_inputs.schema import file_name, group_path, var_name

        section = self._make_section(read_types=True, types_path="geom_facet_types.txt")
        normals = np.array(
            [
                [0.0, 0.0, 1.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
            ],
            dtype=float,
        )
        section.sim.geom = types.SimpleNamespace(
            stl=types.SimpleNamespace(
                faces=np.array([[0, 1, 2], [2, 3, 0], [0, 3, 4]], dtype=int),
                face_normals=normals,
            )
        )
        (self.workdir / "geom_facet_types.txt").write_text("1\n2\n4\n", encoding="ascii")

        section.write_facets()

        self.assertEqual(section.sim.facet_types.tolist(), [1, 2, 4])
        geom_path = self.workdir / file_name("geometry", "321")
        self.assertTrue(geom_path.is_file())
        data = read_input_file(geom_path)[1]
        g_fac = group_path("geometry", "facets")
        np.testing.assert_array_equal(data[g_fac][var_name("geometry", "facets", "facets")], [1, 2, 4])
        np.testing.assert_allclose(data[g_fac][var_name("geometry", "facets", "facnorm")], normals)

    def test_write_facets_does_not_overwrite_existing_file(self):
        # Regression: an existing geometry.nc.inp /facets is authored input. A re-run
        # must not clobber hand-assigned materials (previously it overwrote
        # unconditionally, destroying e.g. green-roof/asphalt-floor types).
        import udbase
        from udbase_inputs import writer
        from udbase_inputs.schema import file_name, group_path, var_name

        section = self._make_section()
        normals = np.array(
            [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]], dtype=float
        )
        section.sim.geom = types.SimpleNamespace(
            stl=types.SimpleNamespace(
                faces=np.array([[0, 1, 2], [2, 3, 0], [0, 3, 4]], dtype=int),
                face_normals=normals,
            )
        )
        geom_path = udbase.write_input_groups(
            self.workdir,
            "geometry",
            {
                group_path("geometry", "facets"): {
                    var_name("geometry", "facets", "facets"): np.array([-1, 1, 12], dtype=np.int32),
                    var_name("geometry", "facets", "facnorm"): normals,
                }
            },
            expnr="321",
            cfg=writer.config_from_sim(section.sim),
        )
        before = geom_path.read_bytes()

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            section.write_facets()

        # File is left untouched, and its types are loaded into state.
        self.assertEqual(geom_path.read_bytes(), before)
        self.assertEqual(section.sim.facet_types.tolist(), [-1, 1, 12])
        self.assertEqual(section.sim.nfcts, 3)
        self.assertTrue(any("NOT overwriting" in str(w.message) for w in caught))

    def test_load_facet_types_accepts_one_line_header(self):
        types_path = self.workdir / "types.txt"
        types_path.write_text("type\n1\n2\n4\n", encoding="ascii")

        values = IBMSection._load_facet_types(types_path, 3)

        self.assertEqual(values.tolist(), [1, 2, 4])

    def test_load_facet_types_rejects_wrong_count(self):
        types_path = self.workdir / "types.txt"
        types_path.write_text("1\n2\n", encoding="ascii")

        with self.assertRaisesRegex(ValueError, "expected 3"):
            IBMSection._load_facet_types(types_path, 3)

    def test_ray_direction_parses_lists_and_namoptions_strings(self):
        section = self._make_section(
            ray_dir_u=[1.0, 0.0, 0.0],
            ray_dir_v="0.0, 1.0, 0.0",
            ray_dir_w="0.0 0.0 -1.0",
            ray_dir_c=np.array([1.0, 1.0, 1.0]),
        )

        np.testing.assert_allclose(section._ray_direction("ray_dir_u"), [1.0, 0.0, 0.0])
        np.testing.assert_allclose(section._ray_direction("ray_dir_v"), [0.0, 1.0, 0.0])
        np.testing.assert_allclose(section._ray_direction("ray_dir_w"), [0.0, 0.0, -1.0])
        np.testing.assert_allclose(section._ray_direction("ray_dir_c"), [1.0, 1.0, 1.0])

    def test_ray_direction_rejects_invalid_values(self):
        section = self._make_section(ray_dir_u="1.0, 2.0")
        with self.assertRaisesRegex(ValueError, "exactly three"):
            section._ray_direction("ray_dir_u")

        section = self._make_section(ray_dir_u="0.0, 0.0, 0.0")
        with self.assertRaisesRegex(ValueError, "non-zero"):
            section._ray_direction("ray_dir_u")

        section = self._make_section(ray_dir_u="1.0, nope, 0.0")
        with self.assertRaisesRegex(ValueError, "numeric"):
            section._ray_direction("ray_dir_u")

    def test_write_ibm_input_files_uses_configured_ray_directions(self):
        section = self._make_section(
            ibmtol=1e-4,
            nompthreads=3,
            diag_neighbs=False,
            ray_dir_u="1.0, 0.0, 0.0",
            ray_dir_v=[0.0, 1.0, 0.0],
            ray_dir_w=[0.0, 0.0, -1.0],
            ray_dir_c=[1.0, 1.0, 1.0],
        )
        stl = types.SimpleNamespace(
            vertices=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                ]
            ),
            faces=np.array([[0, 1, 2]], dtype=int),
        )
        section.sim.geom = types.SimpleNamespace(
            stl=stl,
            face_incenters=np.array([[0.25, 0.25, 0.0]]),
            face_normals=np.array([[0.0, 0.0, 1.0]]),
        )
        section.sim.dx = 2.0
        section.sim.dy = 3.0
        section.sim.itot = 4
        section.sim.jtot = 5
        section.sim.ktot = 2
        section.sim.zt = np.array([0.5, 1.5])
        section.sim.zm = np.array([0.0, 1.0])
        section.sim.BCxm = 1
        section.sim.BCym = 2

        section._write_ibm_input_files()

        lines = (self.workdir / "inmypoly_inp_info.txt").read_text(encoding="ascii").splitlines()
        rays = [[float(part) for part in lines[idx].split()] for idx in range(3, 7)]
        self.assertEqual(
            rays,
            [
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, -1.0],
                [1.0, 1.0, 1.0],
            ],
        )


class TestSEBSection(unittest.TestCase):
    def setUp(self):
        self.temp_dir = TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.workdir = Path(self.temp_dir.name)

    def _make_section(self, **overrides):
        _ensure_namoptions(self.workdir, "321")
        sim_values = {
            "path": self.workdir,
            "expnr": "321",
            "nfcts": 3,
            "facet_types": np.ones(3, dtype=np.int32),
            "bldT": 295.0,
            "flrT": 295.0,
            "waterT": -1.0,
            "lEB": False,
            "iwallmom": 3,
            "iwalltemp": 1,
            "iwallmoist": 1,
            "ltempeq": True,
        }
        sim_values.update({key: overrides.pop(key) for key in list(overrides) if key in sim_values})
        sim = types.SimpleNamespace(**sim_values)
        values = {
            "facT": 295.0,
            "lfacTlyrs": False,
            "nfaclyrs": 10,
            "facT_file": "",
            "dtEB": 10.0,
        }
        values.update(overrides)
        return SEBSection("seb", values, sim=sim, defaults={})

    def test_writes_tfacinit_for_all_solver_read_conditions(self):
        from udbase_inputs.ncio import read_input_file
        from udbase_inputs.schema import file_name, group_path, var_name

        triggers = [
            ("energy_balance", {"lEB": True}),
            ("fixed_wall_temperature", {"iwalltemp": 2}),
            ("stability_wall_momentum", {"iwallmom": 2, "iwalltemp": 3, "ltempeq": True}),
            ("fixed_wall_moisture", {"iwallmoist": 2}),
        ]
        for name, overrides in triggers:
            with self.subTest(name=name):
                path = self.workdir / file_name("seb", "321")
                if path.exists():
                    path.unlink()
                section = self._make_section(**overrides)

                section.run_all()

                self.assertTrue(path.is_file())
                data = read_input_file(path)[1]
                g_init = group_path("seb", "init")
                self.assertIn(g_init, data)
                values = data[g_init][var_name("seb", "init", "facT")].reshape(3, 11)
                np.testing.assert_allclose(values, np.full((3, 11), 295.0))

    def test_switches_invalid_iwallmom_temperature_combinations_to_neutral(self):
        from udbase_inputs.schema import file_name

        cases = [
            ("fixed_flux_temperature", {"iwallmom": 2, "iwalltemp": 1, "ltempeq": True}),
            ("temperature_not_evolved", {"iwallmom": 2, "iwalltemp": 3, "ltempeq": False}),
        ]
        for name, overrides in cases:
            with self.subTest(name=name):
                path = self.workdir / file_name("seb", "321")
                if path.exists():
                    path.unlink()
                section = self._make_section(**overrides)

                with self.assertWarnsRegex(UserWarning, "Changing to neutral wall function"):
                    section.run_all()

                self.assertEqual(section.sim.iwallmom, 3)
                self.assertFalse(path.exists())

    def test_uses_layered_facet_temperature_file_when_configured(self):
        section = self._make_section(iwalltemp=2, lfacTlyrs=True)
        section.write_Tfacinit_layers = mock.Mock()

        section.run_all()

        section.write_Tfacinit_layers.assert_called_once_with()


class TestUDPrepCore(unittest.TestCase):
    def setUp(self):
        self.temp_dir = TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        # validate_expnr requires: dir name == namoptions suffix == iexpnr value.
        self.workdir = Path(self.temp_dir.name) / "123"
        self.workdir.mkdir()
        (self.workdir / "namoptions.123").write_text("&RUN\niexpnr = 123\n/\n")

    def _fake_udbase_module(self):
        module = types.ModuleType("udbase")

        class FakeUDBase(DummySim):
            def __init__(self, expnr, path=None, load_geometry=True, suppress_load_warnings=False):
                super().__init__(expnr=expnr, path=path)
                self.load_geometry = load_geometry
                self.existing = 4

        module.UDBase = FakeUDBase
        return module

    def _make_run_all_prep(self, *, libm=True, radiation_lEB=True, ltrees=False):
        specs = [
            SectionSpec("grid", ["x"], {"x": 1}, FakeSection),
            SectionSpec("forcing", ["x"], {"x": 1}, FakeSection),
            SectionSpec("seb", ["x"], {"x": 1}, FakeSection),
            SectionSpec("ibm", ["libm", "gen_geom"], {"libm": libm, "gen_geom": True}, FakeSection),
            SectionSpec(
                "vegetation",
                ["ltrees", "ltreesfile"],
                {"ltrees": ltrees, "ltreesfile": False},
                FakeSection,
            ),
            SectionSpec(
                "scalars",
                ["nsv", "lscasrc", "lscasrcl"],
                {"nsv": 0, "lscasrc": False, "lscasrcl": False},
                FakeSection,
            ),
            SectionSpec("radiation", ["lEB"], {"lEB": radiation_lEB}, FakeSection),
        ]
        fake_module = self._fake_udbase_module()
        with mock.patch.dict(sys.modules, {"udbase": fake_module}):
            with mock.patch.object(UDPrep, "SECTION_SPECS", specs):
                prep = UDPrep("123", path=self.workdir)
        prep.SECTION_SPECS = specs
        prep.ibm.libm = libm
        prep.radiation.lEB = radiation_lEB
        prep.vegetation.ltrees = ltrees
        prep.vegetation.ltreesfile = False
        prep.scalars.nsv = 0
        return prep

    def test_init_populates_sections_from_defaults_and_sim(self):
        specs = [
            SectionSpec(
                name="alpha",
                fields=["foo", "bar"],
                defaults={"foo": lambda ctx: ctx.existing + 1, "bar": 7},
                section_cls=FakeSection,
            ),
        ]

        fake_module = self._fake_udbase_module()
        with mock.patch.dict(sys.modules, {"udbase": fake_module}):
            with mock.patch.object(UDPrep, "SECTION_SPECS", specs):
                prep = UDPrep("123", path=self.workdir, load_geometry=False)
        prep.SECTION_SPECS = specs
        self.assertEqual(prep.alpha.foo, 10)
        self.assertEqual(prep.alpha.bar, 5)

    def test_addvar_updates_specific_section(self):
        specs = [
            SectionSpec(
                name="alpha",
                fields=["foo", "bar"],
                defaults={"foo": 1, "bar": 2},
                section_cls=FakeSection,
            ),
        ]
        fake_module = self._fake_udbase_module()
        with mock.patch.dict(sys.modules, {"udbase": fake_module}):
            with mock.patch.object(UDPrep, "SECTION_SPECS", specs):
                prep = UDPrep("123", path=self.workdir)
        prep.SECTION_SPECS = specs
        prep.addvar("bar", 9, section="alpha")
        self.assertEqual(prep.alpha.bar, 9)
        self.assertEqual(prep.alpha.values["foo"], 10)

    def test_addvar_rejects_unknown_section_and_field(self):
        specs = [
            SectionSpec(name="alpha", fields=["foo"], defaults={"foo": 1}, section_cls=FakeSection),
        ]
        fake_module = self._fake_udbase_module()
        with mock.patch.dict(sys.modules, {"udbase": fake_module}):
            with mock.patch.object(UDPrep, "SECTION_SPECS", specs):
                prep = UDPrep("123", path=self.workdir)
        with self.assertRaises(ValueError):
            prep.addvar("foo", 1, section="missing")
        with self.assertRaises(ValueError):
            prep.addvar("bar", 1, section="alpha")

    def test_bcs_section_uses_defaults_and_preserves_namoptions_overrides(self):
        fake_module = self._fake_udbase_module()
        with mock.patch.dict(sys.modules, {"udbase": fake_module}):
            with mock.patch.object(UDPrep, "SECTION_SPECS", [BCS_SPEC]):
                prep = UDPrep("123", path=self.workdir, load_geometry=False)

        self.assertIsInstance(prep.bcs, Section)
        self.assertEqual(prep.bcs.BCxm, 1)
        self.assertEqual(prep.bcs.BCym, 1)
        self.assertEqual(prep.bcs.iwallmom, 2)
        self.assertEqual(prep.sim.BCxm, 1)
        self.assertEqual(prep.sim.BCym, 1)
        self.assertEqual(prep.sim.iwallmom, 2)

        class OverrideUDBase(DummySim):
            def __init__(self, expnr, path=None, load_geometry=True, suppress_load_warnings=False):
                super().__init__(expnr=expnr, path=path)
                self.BCxm = 2
                self.BCym = 3

        override_module = types.ModuleType("udbase")
        override_module.UDBase = OverrideUDBase
        with mock.patch.dict(sys.modules, {"udbase": override_module}):
            with mock.patch.object(UDPrep, "SECTION_SPECS", [BCS_SPEC]):
                prep = UDPrep("123", path=self.workdir, load_geometry=False)

        self.assertEqual(prep.bcs.BCxm, 2)
        self.assertEqual(prep.bcs.BCym, 3)
        self.assertEqual(prep.sim.BCxm, 2)
        self.assertEqual(prep.sim.BCym, 3)

    def test_radiation_section_owns_receptor_height_default(self):
        fake_module = self._fake_udbase_module()
        with mock.patch.dict(sys.modules, {"udbase": fake_module}):
            with mock.patch.object(UDPrep, "SECTION_SPECS", [RADIATION_SPEC]):
                prep = UDPrep("123", path=self.workdir, load_geometry=False)

        self.assertEqual(prep.radiation.receptor_height, 1.1)
        self.assertEqual(prep.sim.receptor_height, 1.1)

        prep.radiation.receptor_height = 1.5
        self.assertEqual(prep.sim.receptor_height, 1.5)

    def test_run_all_respects_section_gates(self):
        prep = self._make_run_all_prep(libm=True, radiation_lEB=True, ltrees=True)
        prep.sim.lEB = True
        prep.vegetation.save = mock.Mock()
        prep.radiation.run_all = mock.Mock()
        prep.seb.run_all = mock.Mock()

        prep.run_all(force=True, ibm_backend="legacy")

        self.assertEqual(len(prep.grid.run_all_calls), 1)
        self.assertEqual(len(prep.forcing.run_all_calls), 1)
        self.assertEqual(len(prep.vegetation.run_all_calls), 1)
        self.assertEqual(len(prep.scalars.run_all_calls), 0)
        self.assertEqual(prep.ibm.run_all_calls, [{"backend": "legacy"}])
        prep.radiation.run_all.assert_called_once_with(force=True)
        prep.seb.run_all.assert_called_once()

    def test_run_all_uses_radiation_lEB_for_current_radiation_gate(self):
        prep = self._make_run_all_prep(libm=True, radiation_lEB=True)
        prep.sim.lEB = False
        prep.radiation.run_all = mock.Mock()
        prep.seb.run_all = mock.Mock()

        prep.run_all(force=True, ibm_backend="legacy")

        self.assertEqual(prep.ibm.run_all_calls, [{"backend": "legacy"}])
        prep.radiation.run_all.assert_called_once_with(force=True)
        # P7 / #316: SEB is decoupled from the radiation gate. The orchestrator
        # always delegates to SEBSection when libm is set; the section itself
        # decides whether to write Tfacinit (a no-op here, since sim.lEB=False
        # and no iwall*==2). Section-level gating is covered by TestSEBSection.
        prep.seb.run_all.assert_called_once()

    def test_run_all_skips_radiation_but_still_runs_facet_temperature_gate_when_lEB_is_false(self):
        # P7 / #316: SEB is decoupled from the radiation gate. Radiation is
        # disabled here while the facet-temperature step still runs; the two
        # gates are independent.
        prep = self._make_run_all_prep(libm=True, radiation_lEB=False)
        prep.sim.lEB = True
        prep.radiation.run_all = mock.Mock()
        prep.seb.run_all = mock.Mock()

        prep.run_all(force=True, ibm_backend="legacy")

        self.assertEqual(prep.ibm.run_all_calls, [{"backend": "legacy"}])
        prep.radiation.run_all.assert_not_called()
        prep.seb.run_all.assert_called_once()

    def test_run_all_runs_seb_for_wall_temperature_bc_without_lEB(self):
        # P7 / #316: a non-EB case with iwalltemp=2 must still get Tfacinit from
        # the pipeline. Radiation stays off (radiation_lEB=False); the
        # orchestrator delegates to SEBSection, which gates on iwalltemp==2.
        prep = self._make_run_all_prep(libm=True, radiation_lEB=False)
        prep.sim.lEB = False
        prep.sim.iwalltemp = 2
        prep.radiation.run_all = mock.Mock()
        prep.seb.run_all = mock.Mock()

        prep.run_all(force=True, ibm_backend="legacy")

        prep.radiation.run_all.assert_not_called()
        prep.seb.run_all.assert_called_once()

    def test_run_all_skips_radiation_and_seb_when_ibm_is_disabled(self):
        prep = self._make_run_all_prep(libm=False, radiation_lEB=True)
        prep.radiation.run_all = mock.Mock()
        prep.seb.run_all = mock.Mock()

        prep.run_all(force=True, ibm_backend="legacy")

        self.assertEqual(prep.ibm.run_all_calls, [])
        prep.radiation.run_all.assert_not_called()
        prep.seb.run_all.assert_not_called()

    def test_write_changed_params_and_show_changed_params_visit_all_sections(self):
        specs = [
            SectionSpec("alpha", ["foo"], {"foo": 1}, FakeSection),
            SectionSpec("beta", ["bar"], {"bar": 2}, FakeSection),
        ]
        fake_module = self._fake_udbase_module()
        with mock.patch.dict(sys.modules, {"udbase": fake_module}):
            with mock.patch.object(UDPrep, "SECTION_SPECS", specs):
                prep = UDPrep("123", path=self.workdir)
        prep.SECTION_SPECS = specs
        prep.write_changed_params()
        prep.show_changed_params()
        self.assertEqual(prep.alpha.write_changed_params_calls, 1)
        self.assertEqual(prep.beta.write_changed_params_calls, 1)
        self.assertEqual(prep.alpha.show_changed_params_calls, 1)
        self.assertEqual(prep.beta.show_changed_params_calls, 1)

class TestRadiationSection(unittest.TestCase):
    @staticmethod
    def _view_factor_conditioning_section(policy):
        sim = DummySim()
        sim.geom = types.SimpleNamespace(
            stl=types.SimpleNamespace(area_faces=np.ones(3, dtype=float))
        )
        section = RadiationSection("radiation", {}, sim=sim, defaults={})
        section.view_factor_policy = policy
        section.view_factor_repair_limits = ViewFactorRepairLimits(
            max_overfull_area_fraction=1.0,
            max_exchange_area_reduction_fraction=1.0,
        )
        return section

    def test_view_factor_repair_policy_conditions_overfull_matrix(self):
        section = self._view_factor_conditioning_section("repair")
        vf = sparse.csr_matrix(
            np.array(
                [
                    [0.0, 0.7, 0.6],
                    [0.7, 0.0, 0.2],
                    [0.6, 0.2, 0.0],
                ]
            )
        )

        repaired, sky, report = section._condition_view_factors(vf)

        self.assertIsNotNone(report)
        self.assertTrue(report.repaired)
        np.testing.assert_allclose(
            np.asarray(repaired.sum(axis=1)).reshape(-1) + sky,
            np.ones(3),
        )

    def test_view_factor_strict_policy_rejects_overfull_matrix(self):
        section = self._view_factor_conditioning_section("strict")
        vf = sparse.csr_matrix(
            np.array(
                [
                    [0.0, 0.7, 0.6],
                    [0.7, 0.0, 0.2],
                    [0.6, 0.2, 0.0],
                ]
            )
        )

        with self.assertRaises(ViewFactorValidationError):
            section._condition_view_factors(vf)

    def test_shortwave_method_maps_ishortwave_to_backend(self):
        sim = DummySim()
        sim.ltrees = False
        section = RadiationSection(
            "radiation",
            {"ishortwave": 1, "psc_res": 0.25},
            sim=sim,
            defaults={},
        )

        expected = {
            0: ("scanline_legacy", 0.25),
            1: ("scanline_f2py", 0.25),
            3: ("facsec", None),
            4: ("moller", None),
        }
        for ishortwave, backend in expected.items():
            with self.subTest(ishortwave=ishortwave):
                section.ishortwave = ishortwave
                self.assertEqual(section._shortwave_method(), backend)

        section.ishortwave = 2
        with self.assertRaisesRegex(ValueError, "use 1, 3, or 4 in Python"):
            section._shortwave_method()

        section.ishortwave = 5
        with self.assertRaisesRegex(ValueError, "Valid Python namelist values are 1 .*3 .*4"):
            section._shortwave_method()

    def test_explicit_scanline_methods_default_to_psc_res(self):
        sim = DummySim()
        sim.ltrees = False
        section = RadiationSection(
            "radiation",
            {
                "ishortwave": 3,
                "psc_res": 0.25,
                "ray_density": 4.0,
                "ray_jitter": 0.0,
                "periodic_xy": False,
            },
            sim=sim,
            defaults={},
        )
        seen = []

        class FakeSolver:
            def compute(self, *_args, **kwargs):
                seen.append(kwargs["resolution"])
                return np.array([1.0]), np.array([]), {}

        section._direct_sw_solver = FakeSolver()
        section._direct_sw_solver_cfg = {
            "method": "scanline_f2py",
            "ray_density": 4.0,
            "ray_jitter": 0.0,
            "veg_key": None,
        }

        section.calc_direct_sw(np.array([0.0, 0.0, 1.0]), 800.0, method=" Scanline_F2PY ")
        section.calc_direct_sw(np.array([0.0, 0.0, 1.0]), 800.0, method="scanline_f2py", resolution=0.1)

        section._direct_sw_solver_cfg = {
            "method": "scanline_legacy",
            "ray_density": 4.0,
            "ray_jitter": 0.0,
            "veg_key": None,
        }
        section.calc_direct_sw(np.array([0.0, 0.0, 1.0]), 800.0, method=" SCANLINE_LEGACY ")

        self.assertEqual(seen, [0.25, 0.1, 0.25])

    def test_direct_shortwave_method_aliases_are_rejected(self):
        section = RadiationSection("radiation", {}, sim=DummySim(), defaults={})
        with self.assertRaisesRegex(ValueError, "Use scanline_f2py"):
            section.calc_direct_sw(np.array([0.0, 0.0, 1.0]), 800.0, method=" scanline ")

        old_names = ("f2py", "legacy_fortran", "raycast", "mt", "section")
        for method in old_names:
            with self.subTest(method=method):
                with self.assertRaisesRegex(ValueError, "Unknown direct shortwave method"):
                    section.calc_direct_sw(np.array([0.0, 0.0, 1.0]), 800.0, method=method)

    def test_run_short_wave_skip_removes_full_vf_text_intermediate(self):
        with TemporaryDirectory() as temp_dir:
            case_dir = Path(temp_dir)
            sim = DummySim(expnr="321", path=case_dir)
            sim.lvfsparse = False
            section = RadiationSection("radiation", {"view3d_out": 0}, sim=sim, defaults={})
            section._compute_knet = mock.Mock()

            (case_dir / "Sdir.txt").write_text("1.0\n", encoding="ascii")
            _write_seb_forcing_sw(case_dir, "321", [0.0], [[1.0]], sim=sim)
            (case_dir / "shortwave_forcing.321.nc").write_bytes(b"cached")
            (case_dir / "facets.321.vs3").write_text("new vs3\n", encoding="ascii")
            legacy_vs3 = case_dir / "facets.vs3"
            legacy_vs3.write_text("legacy vs3\n", encoding="ascii")

            section.run_short_wave()

            section._compute_knet.assert_not_called()
            self.assertFalse(legacy_vs3.exists())

    def test_run_short_wave_recomputes_on_signature_mismatch(self):
        # P5 remainder: outputs that exist with a STALE signature sidecar must
        # not be reused — the section must fall through and recompute.
        with TemporaryDirectory() as temp_dir:
            case_dir = Path(temp_dir)
            sim = DummySim(expnr="321", path=case_dir)
            sim.ltrees = False
            sim.assign_prop_to_fac = lambda _prop: np.ones(3)
            sim.geom = types.SimpleNamespace(
                stl=types.SimpleNamespace(face_normals=np.tile([0.0, 0.0, 1.0], (3, 1)))
            )
            section = RadiationSection("radiation", {}, sim=sim, defaults={})
            section.lEB = False
            section.isolar = 1
            section.ishortwave = 4
            section.psc_res = None
            section.solarzenith = 45.0
            section.solarazimuth = 180.0
            section.xazimuth = 0.0
            section.I = 800.0
            section.Dsky = 100.0
            section.maxD = 1000.0
            section.year, section.month, section.day = 2020, 6, 21
            section.hour, section.minute, section.second = 12, 0, 0

            (case_dir / "Sdir.txt").write_text("1.0\n", encoding="ascii")
            _write_seb_forcing_sw(case_dir, "321", [0.0], [[1.0, 1.0, 1.0]], sim=sim)
            # A stale sidecar that cannot match the current inputs.
            (case_dir / "Sdir.txt.sig").write_text("STALE-DOES-NOT-MATCH", encoding="ascii")

            called = {}

            def fake_compute_knet(*_a, **_k):
                called["hit"] = True
                return np.zeros(3), np.zeros(3), None

            section._compute_knet = fake_compute_knet
            section.run_short_wave()

            self.assertTrue(called.get("hit"), "stale signature must force a recompute")
            with Dataset(case_dir / "shortwave_forcing.321.nc") as archive:
                np.testing.assert_array_equal(archive.variables["dni"][:], [800.0])
                np.testing.assert_array_equal(archive.variables["dsky"][:], [100.0])
                self.assertEqual(archive.simulation_start, "2020-06-21T12:00:00")
            # The recompute must refresh the sidecar so the next run can skip.
            self.assertNotEqual(
                (case_dir / "Sdir.txt.sig").read_text(encoding="ascii"),
                "STALE-DOES-NOT-MATCH",
            )

    def test_run_short_wave_cache_hit_requires_veg_forcing_when_trees_on(self):
        # a deleted veg_forcing.nc.inp (stale voxels) must not be hidden by cached outputs
        with TemporaryDirectory() as temp_dir:
            case_dir = Path(temp_dir)
            _make_veg_case(case_dir, "321", 3)
            sim = DummySim(expnr="321", path=case_dir)
            sim.ltrees = True
            sim.assign_prop_to_fac = lambda _prop: np.ones(3)
            sim.geom = types.SimpleNamespace(
                stl=types.SimpleNamespace(face_normals=np.tile([0.0, 0.0, 1.0], (3, 1)))
            )
            sim.lvfsparse = True
            section = RadiationSection("radiation", {"view3d_out": 0}, sim=sim, defaults={})
            section.lEB = False
            section.isolar = 1
            section.ishortwave = 4
            section.psc_res = None
            section.solarzenith = 45.0
            section.solarazimuth = 180.0
            section.xazimuth = 0.0
            section.I = 800.0
            section.Dsky = 100.0
            section.maxD = 1000.0
            section.year, section.month, section.day = 2020, 6, 21
            section.hour, section.minute, section.second = 12, 0, 0
            (case_dir / "Sdir.txt").write_text("1.0\n", encoding="ascii")
            _write_seb_forcing_sw(case_dir, "321", [0.0], [[1.0, 1.0, 1.0]], sim=sim)
            calls = []

            def fake_compute_knet(*_a, **_k):
                calls.append(1)
                return np.zeros(3), np.zeros(3), np.array([1.0, 2.0, 3.0])

            section._compute_knet = fake_compute_knet
            fpath = case_dir / "veg_forcing.nc.inp.321"
            section.run_short_wave()
            self.assertEqual(len(calls), 1, "no veg_forcing: must recompute, not reuse the cache")
            self.assertTrue(fpath.is_file())
            section.run_short_wave()
            self.assertEqual(len(calls), 1, "veg_forcing current: the cache is reused")
            fpath.unlink()
            section.run_short_wave()
            self.assertEqual(len(calls), 2)
            self.assertTrue(fpath.is_file())

    def test_write_netsw_only_writes_sveg_when_nonempty(self):
        with TemporaryDirectory() as temp_dir:
            case_dir = Path(temp_dir)
            sim = DummySim(expnr="321", path=case_dir)
            section = RadiationSection("radiation", {}, sim=sim, defaults={})
            _make_veg_case(case_dir, "321", 1)
            _write_minimal_seb_nc(case_dir, "321", sim=sim)

            section.write_netsw(np.array([1.0]), s_veg=np.array([]))
            self.assertTrue((case_dir / "seb_forcing.nc.inp.321").exists())
            self.assertFalse((case_dir / "veg_forcing.nc.inp.321").exists())
            self.assertFalse((case_dir / "sveg.inp.321").exists())

            section.write_netsw(np.array([1.0]), s_veg=np.array([2.0]))
            self.assertTrue((case_dir / "veg_forcing.nc.inp.321").exists())
            self.assertFalse((case_dir / "sveg.inp.321").exists())

    def test_write_netsw_sveg_written_verbatim_under_wm3_header(self):
        # The solver scales s_veg to physical W/m3; the writer must store those
        # values verbatim (W m-3, not rounded) (no re-scaling here, so
        # the solver is the single owner of the irradiance factor).
        from udbase_inputs.ncio import read_input_file
        from udbase_inputs.schema import file_name, group_path, var_name

        with TemporaryDirectory() as temp_dir:
            case_dir = Path(temp_dir)
            sim = DummySim(expnr="321", path=case_dir)
            section = RadiationSection("radiation", {}, sim=sim, defaults={})

            _make_veg_case(case_dir, "321", 3)
            _write_minimal_seb_nc(case_dir, "321", sim=sim)
            s_veg = np.array([314.7755, 12.5, 0.25], dtype=float)
            section.write_netsw(np.array([1.0, 2.0]), s_veg=s_veg)

            sw = _read_sw(case_dir, "321")
            self.assertEqual(sw["sw"].shape, (1, 3))   # (time_sw, nvegpts), W m-3
            np.testing.assert_allclose(sw["sw"][0], s_veg, atol=1.0e-4)
            sf = read_input_file(case_dir / file_name("seb_forcing", "321"))[1]
            np.testing.assert_allclose(
                sf[group_path("seb_forcing", "sw")][var_name("seb_forcing", "sw", "netsw")][0],
                [1.0, 2.0],
            )

    def test_write_timedepsveg_written_verbatim_under_wm3_header(self):
        # Per-step physical W/m3 values (already scaled by each step's
        # irradiance in the solver) must be stored verbatim, times first.
        with TemporaryDirectory() as temp_dir:
            case_dir = Path(temp_dir)
            sim = DummySim(expnr="321", path=case_dir)
            section = RadiationSection("radiation", {}, sim=sim, defaults={})

            tSP = np.array([0.0, 100.0, 200.0], dtype=float)
            # (nveg=2, nt=3): distinct per-step values to catch any re-scaling.
            s_veg = np.array([[1.0, 2.0, 3.0], [10.0, 20.0, 30.0]], dtype=float)
            section.write_timedepsveg(tSP, s_veg)

            path = case_dir / "timedepsveg.inp.321"
            header = path.read_text(encoding="ascii").splitlines()[0]
            self.assertIn("[W/m3]", header)
            data = np.loadtxt(path)
            np.testing.assert_allclose(data[0], tSP, atol=1.0e-4)
            np.testing.assert_allclose(data[1:], s_veg, atol=1.0e-4)

    def test_scanline_knet_uses_sdir_file_precision(self):
        section = RadiationSection("radiation", {}, sim=DummySim())
        full_sdir = np.array([1.234, 5.675, 9.999], dtype=float)

        def fake_calc_direct_sw(*_args, **_kwargs):
            # Mirror the REAL solver contract: scanline returns an empty
            # veg-absorption array (np.zeros(0)), never None.
            return full_sdir.copy(), np.zeros(0, dtype=float), {}

        seen = {}

        def fake_calc_reflections_sw(sdir, *_args, **_kwargs):
            seen["sdir"] = sdir.copy()
            return sdir + 1.0

        section.calc_direct_sw = fake_calc_direct_sw
        section.calc_reflections_sw = fake_calc_reflections_sw

        timing = {}
        sdir, knet, s_veg = section._compute_knet(
            np.array([0.0, 0.0, 1.0]),
            800.0,
            250.0,
            "scanline_f2py",
            0.1,
            True,
            np.zeros(3),
            object(),
            np.ones(3),
            None,
            timing=timing,
        )

        expected = np.round(full_sdir, 2)
        np.testing.assert_allclose(seen["sdir"], expected)
        np.testing.assert_allclose(sdir, expected)
        np.testing.assert_allclose(knet, expected + 1.0)
        self.assertIsInstance(s_veg, np.ndarray)
        self.assertEqual(s_veg.size, 0)
        self.assertGreaterEqual(timing["direct_wall_seconds"], 0.0)
        self.assertGreaterEqual(timing["direct_cpu_seconds"], 0.0)
        self.assertGreaterEqual(timing["net_wall_seconds"], 0.0)
        self.assertGreaterEqual(timing["net_cpu_seconds"], 0.0)

    # ------------------------------------------------------------------
    # Item 1 (P1): run_short_wave_timedep vegetation array-shape contract
    # ------------------------------------------------------------------
    def _run_timedep(self, tmp, nfcts, ltrees, s_veg_value):
        """Drive run_short_wave_timedep with the solver mocked to honour the
        REAL contract: _compute_knet returns an s_veg array (never None)."""
        sim = types.SimpleNamespace(
            path=Path(tmp),
            expnr="001",
            ltrees=ltrees,
            geom=types.SimpleNamespace(
                stl=types.SimpleNamespace(face_normals=np.zeros((nfcts, 3)))
            ),
        )
        sim.assign_prop_to_fac = lambda _prop: np.ones(nfcts)

        section = RadiationSection("radiation", {}, sim=sim, defaults={})
        section.ltimedepsw = True
        section.lEB = False
        section.isolar = 2
        section.ishortwave = 4
        section.runtime = 20.0
        section.dtSP = 10.0
        section.year = 2020
        section.month = 6
        section.day = 21
        section.hour = 12
        section.minute = 0
        section.second = 0

        section._solar_state_time = mock.Mock(
            return_value=(np.array([0.0, 0.0, 1.0]), 30.0, 0.0, 800.0, 100.0)
        )
        section._compute_knet = mock.Mock(
            return_value=(np.ones(nfcts), np.ones(nfcts), s_veg_value)
        )
        section._write_sdir_nc = mock.Mock()
        section.write_timedepsw = mock.Mock()
        section.write_timedepsveg = mock.Mock()

        section.run_short_wave_timedep()
        return section

    def test_timedep_no_veg_completes_without_valueerror(self):
        with TemporaryDirectory() as tmp:
            section = self._run_timedep(
                tmp, nfcts=4, ltrees=False, s_veg_value=np.zeros(0, dtype=float)
            )
            with Dataset(Path(tmp) / "shortwave_forcing.001.nc") as archive:
                np.testing.assert_array_equal(archive.variables["time"][:], [0.0, 10.0, 20.0])
                np.testing.assert_array_equal(archive.variables["dni"][:], [800.0] * 3)
                np.testing.assert_array_equal(archive.variables["dsky"][:], [100.0] * 3)
        section.write_timedepsw.assert_called_once()
        _tSP, knet = section.write_timedepsw.call_args.args
        self.assertEqual(knet.shape, (4, 3))
        section._write_sdir_nc.assert_called_once()
        section.write_timedepsveg.assert_not_called()

    def test_timedep_progress_is_indexed_and_backend_agnostic(self):
        stream = io.StringIO()
        with TemporaryDirectory() as tmp, contextlib.redirect_stdout(stream):
            self._run_timedep(
                tmp, nfcts=4, ltrees=False, s_veg_value=np.zeros(0, dtype=float)
            )

        lines = [line for line in stream.getvalue().splitlines() if line]
        self.assertEqual(len(lines), 3)
        self.assertRegex(
            lines[0],
            r"^\[shortwave\s+1/3\] t=\s+0\.0s mode=direct "
            r"method=moller wall=\d+\.\d{3}s$",
        )
        self.assertIn("[shortwave   3/3]", lines[-1])
        self.assertNotIn("Time =", stream.getvalue())

    def test_timedep_veg_stores_nveg_rows(self):
        nfcts, nveg = 4, 7
        with TemporaryDirectory() as tmp:
            _make_veg_case(tmp, "001", nveg)
            section = self._run_timedep(
                tmp, nfcts=nfcts, ltrees=True, s_veg_value=np.arange(nveg, dtype=float)
            )
            # the initial (first-column) sveg goes to veg_forcing.nc.inp /sw
            np.testing.assert_array_equal(_read_sw(tmp, "001")["sw"][0], np.arange(nveg))
        section.write_timedepsveg.assert_called_once()
        _tSP, sveg = section.write_timedepsveg.call_args.args
        self.assertEqual(sveg.shape, (nveg, 3))
        np.testing.assert_allclose(sveg[:, 0], np.arange(nveg))

    def test_timedep_cache_hit_requires_veg_forcing_when_trees_on(self):
        nveg = 5
        with TemporaryDirectory() as tmp:
            _make_veg_case(tmp, "001", nveg)
            first = self._run_timedep(tmp, nfcts=4, ltrees=True, s_veg_value=np.arange(nveg, dtype=float))
            first._compute_knet.assert_called()
            case = Path(tmp)
            fpath = case / "veg_forcing.nc.inp.001"
            # what a real run leaves for the cache test (the helper mocks write_timedepsw)
            (case / "Sdir.nc").write_bytes(b"x")
            _write_seb_forcing_sw(case, "001", [0.0, 10.0, 20.0], np.ones((3, 4)), sim=first.sim)
            (case / "timedepsveg.inp.001").write_text("# h\n0 10 20\n" + "1 1 1\n" * nveg)
            hit = self._run_timedep(tmp, nfcts=4, ltrees=True, s_veg_value=np.arange(nveg, dtype=float))
            hit._compute_knet.assert_not_called()
            fpath.unlink()
            redo = self._run_timedep(tmp, nfcts=4, ltrees=True, s_veg_value=np.arange(nveg, dtype=float))
            redo._compute_knet.assert_called()
            self.assertTrue(fpath.is_file())

    def test_timedep_writes_static_netsw_from_first_column(self):
        from udbase_inputs.ncio import read_input_file
        from udbase_inputs.schema import file_name, group_path, var_name

        with TemporaryDirectory() as tmp:
            nfcts = 3
            sim = types.SimpleNamespace(
                path=Path(tmp),
                expnr="001",
                ltrees=False,
                geom=types.SimpleNamespace(
                    stl=types.SimpleNamespace(face_normals=np.zeros((nfcts, 3)))
                ),
            )
            sim.assign_prop_to_fac = lambda _prop: np.ones(nfcts)
            _write_minimal_seb_nc(tmp, "001", sim=sim)
            section = RadiationSection("radiation", {}, sim=sim, defaults={})
            section.ltimedepsw = True
            section.lEB = False
            section.isolar = 2
            section.ishortwave = 4
            section.runtime = 20.0
            section.dtSP = 10.0
            section.year, section.month, section.day = 2020, 6, 21
            section.hour = 12
            section.minute = section.second = 0

            section._solar_state_time = mock.Mock(
                return_value=(np.array([0.0, 0.0, 1.0]), 30.0, 0.0, 800.0, 100.0)
            )
            knet_steps = [
                np.array([10.0, 20.0, 30.0]),
                np.array([11.0, 21.0, 31.0]),
                np.array([12.0, 22.0, 32.0]),
            ]
            section._compute_knet = mock.Mock(
                side_effect=[
                    (np.zeros(nfcts), knet, np.zeros(0, dtype=float))
                    for knet in knet_steps
                ]
            )
            section._write_sdir_nc = mock.Mock()

            section.run_short_wave_timedep()

            sf = read_input_file(Path(tmp) / file_name("seb_forcing", "001"))[1]
            g_sw = group_path("seb_forcing", "sw")
            netsw = sf[g_sw][var_name("seb_forcing", "sw", "netsw")]
            np.testing.assert_allclose(netsw[0], knet_steps[0])
            np.testing.assert_allclose(netsw, np.vstack(knet_steps))

    def test_timedep_cache_rewrites_static_netsw_from_cached_file(self):
        from udbase_inputs.ncio import read_input_file
        from udbase_inputs.schema import file_name, group_path, var_name

        with TemporaryDirectory() as tmp:
            case_dir = Path(tmp)
            sim = types.SimpleNamespace(path=case_dir, expnr="001", ltrees=False)
            section = RadiationSection("radiation", {}, sim=sim, defaults={})
            section.ltimedepsw = True
            section.runtime = 10.0
            section.dtSP = 10.0

            (case_dir / "Sdir.nc").write_bytes(b"cached")
            (case_dir / "shortwave_forcing.001.nc").write_bytes(b"cached")
            _write_seb_forcing_sw(
                case_dir, "001", [0.0, 10.0], [[100.0, 200.0], [101.0, 201.0]], sim=sim
            )
            section._compute_knet = mock.Mock()

            section.run_short_wave_timedep()

            section._compute_knet.assert_not_called()
            sf = read_input_file(case_dir / file_name("seb_forcing", "001"))[1]
            values = sf[group_path("seb_forcing", "sw")][var_name("seb_forcing", "sw", "netsw")][0]
            np.testing.assert_allclose(values, [100.0, 200.0])

    def test_timedep_cache_backfills_forcing_without_facet_solver(self):
        with TemporaryDirectory() as tmp:
            case_dir = Path(tmp)
            sim = types.SimpleNamespace(path=case_dir, expnr="001", ltrees=False)
            section = RadiationSection("radiation", {}, sim=sim, defaults={})
            section.ltimedepsw = True
            section.runtime, section.dtSP = 20.0, 10.0
            section.year, section.month, section.day = 2020, 6, 21
            section.hour, section.minute, section.second = 12, 0, 0
            section.isolar = 1
            section._solar_state_time = mock.Mock(
                return_value=(np.array([0., 0., 1.]), 30., 180., 800., 100.)
            )
            section._compute_knet = mock.Mock()
            (case_dir / "Sdir.nc").write_bytes(b"cached")
            _write_seb_forcing_sw(case_dir, "001", [0.0, 10.0, 20.0], [[1.0], [2.0], [3.0]], sim=sim)

            section.run_short_wave_timedep()

            section._compute_knet.assert_not_called()
            with Dataset(case_dir / "shortwave_forcing.001.nc") as archive:
                np.testing.assert_array_equal(archive.variables["time"][:], [0., 10., 20.])
                np.testing.assert_array_equal(archive.variables["dni"][:], [800.] * 3)
                np.testing.assert_array_equal(archive.variables["dsky"][:], [100.] * 3)

            (case_dir / "shortwave_forcing.001.nc").unlink()
            _write_seb_forcing_sw(case_dir, "001", [0.0, 20.0, 40.0], [[1.0], [2.0], [3.0]], sim=sim)
            with self.assertRaisesRegex(ValueError, "does not match runtime/dtSP"):
                section.run_short_wave_timedep()
            self.assertFalse((case_dir / "shortwave_forcing.001.nc").exists())

    def test_weather_shortwave_archive_inputs_match_interpolated_forcing(self):
        section = RadiationSection("radiation", {}, sim=DummySim(), defaults={})
        section.isolar = 3
        section.year, section.month, section.day = 2020, 6, 21
        section.hour = section.minute = section.second = 0
        section.xazimuth = 15.0
        section.weatherfname = "unused.csv"
        section._read_weather_table = mock.Mock(return_value={
            "date": np.array([210620] * 3),
            "TIME": np.array([0.0, 10.0, 20.0]),
            "SOLAR": np.array([30.0] * 3),
            "SOLAR_1": np.array([0.0, 10.0, 20.0]),
            "HELIOM": np.array([100.0, 200.0, 300.0]),
            "DIFSOLAR": np.array([10.0, 20.0, 30.0]),
        })

        _, nsun, zenith, azimuth, dni, dsky = section._timedep_shortwave_atmosphere(
            np.array([0.0, 10.0, 20.0])
        )

        np.testing.assert_allclose(zenith, [30.0] * 3)
        np.testing.assert_allclose(azimuth, [75.0, 85.0, 95.0])
        np.testing.assert_allclose(dni, [100.0, 200.0, 300.0])
        np.testing.assert_allclose(dsky, [10.0, 20.0, 30.0])
        self.assertEqual(nsun.shape, (3, 3))

    def test_timedep_skips_near_horizon_step_without_crashing(self):
        # P11: a near-horizon step (|cos(zenith)| < 1e-2, where the solver would
        # raise) must be skipped, not abort the whole multi-step run.
        with TemporaryDirectory() as tmp:
            nfcts = 4
            sim = types.SimpleNamespace(
                path=Path(tmp),
                expnr="001",
                ltrees=False,
                geom=types.SimpleNamespace(
                    stl=types.SimpleNamespace(face_normals=np.zeros((nfcts, 3)))
                ),
            )
            sim.assign_prop_to_fac = lambda _prop: np.ones(nfcts)
            section = RadiationSection("radiation", {}, sim=sim, defaults={})
            section.ltimedepsw = True
            section.lEB = False
            section.isolar = 2
            section.ishortwave = 4
            section.runtime = 20.0
            section.dtSP = 10.0
            section.year, section.month, section.day = 2020, 6, 21
            section.hour = section.minute = section.second = 0
            # step 0: sun at 89.9 deg (cos < 1e-2) -> skip; steps 1,2: high sun.
            near = (np.array([1.0, 0.0, 1.0e-3]), 89.9, 0.0, 500.0, 80.0)
            high = (np.array([0.0, 0.0, 1.0]), 30.0, 0.0, 800.0, 100.0)
            section._solar_state_time = mock.Mock(side_effect=[near, high, high])
            section._compute_knet = mock.Mock(
                return_value=(np.ones(nfcts), np.ones(nfcts), np.zeros(0, dtype=float))
            )
            section._write_sdir_nc = mock.Mock()
            section.write_timedepsw = mock.Mock()
            section.write_timedepsveg = mock.Mock()

            section.run_short_wave_timedep()  # must not raise

            # Only the two high-sun steps reached the solver.
            self.assertEqual(section._compute_knet.call_count, 2)
            section.write_timedepsw.assert_called_once()

    # ------------------------------------------------------------------
    # Item 2 (P3): calc_view_factors honours the per-call maxD argument
    # ------------------------------------------------------------------
    @staticmethod
    def _vf_section(tmp):
        _ensure_namoptions(tmp, "001")
        sim = types.SimpleNamespace(
            path=Path(tmp),
            expnr="001",
            stl_file="geom.stl",
            geom=types.SimpleNamespace(
                stl=types.SimpleNamespace(
                    faces=np.zeros((3, 3), dtype=int),
                    area_faces=np.ones(3, dtype=float),
                )
            ),
        )
        section = RadiationSection("radiation", {}, sim=sim, defaults={})
        section.view_factor_policy = "strict"
        section.view3d_out = 0
        section.lvfsparse = False
        section.maxD = 1000.0
        return section

    @staticmethod
    def _enter_view3d_mocks(stack):
        fake_vf = sparse.csr_matrix(
            np.array([[0.0, 0.25, 0.0], [0.25, 0.0, 0.0], [0.0, 0.0, 0.0]])
        )
        mocks = stack.enter_context(
            mock.patch.multiple(
                "udprep.udprep_radiation",
                stl_to_view3d=mock.DEFAULT,
                resolve_view3d_exe=mock.DEFAULT,
                run_view3d=mock.DEFAULT,
                read_view3d_output=mock.DEFAULT,
                compute_svf=mock.DEFAULT,
                validate_view_factors=mock.DEFAULT,
            )
        )
        mocks["read_view3d_output"].return_value = fake_vf
        mocks["compute_svf"].return_value = np.array([0.75, 0.75, 1.0])
        mocks["_write_view_factors_nc"] = stack.enter_context(
            mock.patch.object(
                RadiationSection, "_write_view_factors_nc", return_value=fake_vf
            )
        )
        return mocks

    def test_calc_view_factors_uses_per_call_maxD(self):
        with TemporaryDirectory() as tmp, contextlib.ExitStack() as stack:
            mocks = self._enter_view3d_mocks(stack)
            section = self._vf_section(tmp)
            section.calc_view_factors(maxD=123.0)
            self.assertEqual(mocks["stl_to_view3d"].call_args.kwargs["maxD"], 123.0)

    def test_calc_view_factors_maxD_none_uses_self_maxD(self):
        with TemporaryDirectory() as tmp, contextlib.ExitStack() as stack:
            mocks = self._enter_view3d_mocks(stack)
            section = self._vf_section(tmp)
            section.calc_view_factors(maxD=None)
            self.assertEqual(mocks["stl_to_view3d"].call_args.kwargs["maxD"], 1000.0)

    def test_calc_view_factors_maxD_participates_in_cache_key(self):
        with TemporaryDirectory() as tmp, contextlib.ExitStack() as stack:
            mocks = self._enter_view3d_mocks(stack)
            section = self._vf_section(tmp)
            section.calc_view_factors(maxD=123.0)
            section.calc_view_factors(maxD=123.0)  # same maxD -> memory cache hit
            self.assertEqual(mocks["stl_to_view3d"].call_count, 1)
            section.calc_view_factors(maxD=456.0)  # different maxD -> recompute
            self.assertEqual(mocks["stl_to_view3d"].call_count, 2)

    def test_calc_view_factors_writes_geometry_nc(self):
        import udbase
        from udbase_inputs import writer
        from udbase_inputs.ncio import read_input_file
        from udbase_inputs.schema import file_name, group_path, var_name

        with TemporaryDirectory() as tmp, contextlib.ExitStack() as stack:
            section = self._vf_section(tmp)
            udbase.write_input_groups(
                tmp,
                "geometry",
                {
                    group_path("geometry", "facets"): {
                        var_name("geometry", "facets", "facets"): np.array([1, 1, 1], dtype=np.int32),
                        var_name("geometry", "facets", "facnorm"): np.tile([0.0, 0.0, 1.0], (3, 1)),
                    }
                },
                expnr="001",
                cfg=writer.config_from_sim(section.sim),
            )
            fake_vf = sparse.csr_matrix(
                np.array([[0.0, 0.25, 0.0], [0.25, 0.0, 0.0], [0.0, 0.0, 0.0]])
            )
            mocks = stack.enter_context(
                mock.patch.multiple(
                    "udprep.udprep_radiation",
                    stl_to_view3d=mock.DEFAULT,
                    resolve_view3d_exe=mock.DEFAULT,
                    run_view3d=mock.DEFAULT,
                    read_view3d_output=mock.DEFAULT,
                    compute_svf=mock.DEFAULT,
                    validate_view_factors=mock.DEFAULT,
                )
            )
            mocks["read_view3d_output"].return_value = fake_vf
            mocks["compute_svf"].return_value = np.array([0.75, 0.75, 1.0])

            section.calc_view_factors()

            gdata = read_input_file(Path(tmp) / file_name("geometry", "001"))[1]
            g_fac = group_path("geometry", "facets")
            g_vf = group_path("geometry", "viewfactors")
            np.testing.assert_allclose(
                gdata[g_fac][var_name("geometry", "facets", "svf")], [0.75, 0.75, 1.0]
            )
            np.testing.assert_array_equal(
                gdata[g_vf][var_name("geometry", "viewfactors", "vf_row")], [1, 2]
            )
            np.testing.assert_array_equal(
                gdata[g_vf][var_name("geometry", "viewfactors", "vf_col")], [2, 1]
            )
            np.testing.assert_allclose(
                gdata[g_vf][var_name("geometry", "viewfactors", "vf")], [0.25, 0.25]
            )

if __name__ == "__main__":
    unittest.main()
