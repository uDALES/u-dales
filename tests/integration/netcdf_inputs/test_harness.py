"""Unit tests of the bit-for-bit harness itself (no solver runs).

    env -u PYTHONPATH tools/python/.venv/bin/python -m unittest discover \
        -s tests/integration/netcdf_inputs -p 'test_*.py'
"""

import shutil
import struct
import sys
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import f90nml  # noqa: E402
from bitwise import (CaseRun, compare, overrides, patch_namoptions, rel_diff, remaining_text,  # noqa: E402
                     stage_case)
from ref import (FFT_PATCH, REPO_ROOT, apply_fft_plan, build_solver, cache_key, env_cmd,  # noqa: E402
                 export_ref_case, ref_available)
from rowcheck import (mutations, scale_nudge_block, scale_sw_column,  # noqa: E402
                      scale_table_row)

FIX = Path(__file__).resolve().parent / "fixtures"


def _write_rec(path, arrays):
    with open(path, "wb") as f:
        for a in arrays:
            b = np.asarray(a, "<f8").tobytes()
            f.write(struct.pack("<i", len(b)) + b + struct.pack("<i", len(b)))


class HarnessTests(unittest.TestCase):
    def test_overrides(self):
        run = CaseRun(case="300", source="x", nprocx=2, nprocy=2, nsteps=10, dt=0.25,
                      extra={"physics": {"lnudge": True}})
        p = overrides(run)
        self.assertEqual(p["RUN"]["runtime"], 2.5)
        self.assertEqual(p["RUN"]["trestart"], 2.25)
        self.assertFalse(p["RUN"]["ladaptive"])
        self.assertEqual(p["PHYSICS"], {"lnudge": True})

    def test_patch_namoptions_keeps_other_keys(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "namoptions.300"
            f.write_text((FIX / "timedep_300" / "namoptions.300").read_text())
            patch_namoptions(f, overrides(CaseRun("300", "x", 2, 2, 6, 0.25)))
            nml = f90nml.read(str(f))
            self.assertEqual(nml["run"]["nprocx"], 2)
            self.assertEqual(nml["run"]["dtmax"], 0.25)
            self.assertEqual(nml["physics"]["ntimedepnudge"], 4)

    def test_compare_and_rel_diff(self):
        with tempfile.TemporaryDirectory() as d:
            a, b = Path(d) / "a", Path(d) / "b"
            a.mkdir(), b.mkdir()
            x = np.linspace(1, 2, 32)
            _write_rec(a / "initd00000001_000_000.300", [x])
            _write_rec(b / "initd00000001_000_000.300", [x])
            _write_rec(a / "initf00000001.300", [x])
            _write_rec(b / "initf00000001.300", [x * (1 + 1e-9)])
            _write_rec(a / "prof_restart.300", [x])
            self.assertEqual(compare(a, b), ["initf00000001.300", "prof_restart.300"])
            self.assertAlmostEqual(rel_diff(a, b)["initf00000001.300"], 1e-9, delta=1e-12)

    def test_fixtures_are_self_consistent(self):
        for fx, case in (("timedep_300", "300"), ("timedep_064", "064")):
            d = FIX / fx
            nml = f90nml.read(str(d / f"namoptions.{case}"))
            for key, name in (("surf", "timedepsurf"), ("lw", "timedeplw")):
                rows = [l for l in (d / f"{name}.inp.{case}").read_text().splitlines()
                        if not l.startswith("#")]
                self.assertEqual(len(rows), nml["physics"]["ntimedep" + key], (fx, name))
            if fx == "timedep_300":
                text = (d / "timedepnudge.inp.300").read_text().splitlines()
                marks = [l for l in text if l.startswith("# ") and l[2:].strip()[:1].isdigit()]
                self.assertEqual(len(marks), nml["physics"]["ntimedepnudge"])
            else:
                lines = (d / "timedepsw.inp.064").read_text().splitlines()
                self.assertEqual(len(lines[1].split()), nml["physics"]["ntimedepsw"])
                self.assertEqual(len(lines) - 2, nml["walls"]["nfcts"])

    def test_fixture_times_increase_and_end_inside_last_interval(self):
        # every row must matter: the run's last compared time lies inside the last interval
        # (064: the energy balance updates at 0.5 and 1.0 use rows 1-2 and 3-4)
        for fx, case, last_t in (("timedep_300", "300", 3.5), ("timedep_064", "064", 1.25)):
            rows = [float(l.split()[0]) for l in
                    (FIX / fx / f"timedepsurf.inp.{case}").read_text().splitlines() if not l.startswith("#")]
            self.assertEqual(rows, sorted(rows))
            self.assertLess(rows[-2], last_t)
            self.assertLess(last_t, rows[-1])
        sw = [float(x) for x in (FIX / "timedep_064" / "timedepsw.inp.064").read_text().splitlines()[1].split()]
        self.assertLess(sw[0], 0.5)
        self.assertLess(0.5, sw[1])
        self.assertLess(sw[2], 1.0)
        self.assertLess(1.0, sw[3])

    def test_fft_plan_patch_asserts_counts(self):
        with tempfile.TemporaryDirectory() as d:
            for rel, n in FFT_PATCH.items():
                p = Path(d) / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("call plan(FFTW_MEASURE)\n" * n)
            apply_fft_plan(Path(d), "estimate")
            for rel, n in FFT_PATCH.items():
                t = (Path(d) / rel).read_text()
                self.assertEqual(t.count("FFTW_ESTIMATE"), n)
                self.assertNotIn("FFTW_MEASURE", t)
            (Path(d) / "src/modpois.f90").write_text("FFTW_MEASURE\n")
            with self.assertRaises(RuntimeError):
                apply_fft_plan(Path(d), "estimate")
            apply_fft_plan(Path(d), "measure")   # no patch, no check

    def test_cache_key_depends_on_args_and_plan(self):
        k = cache_key("ref", "abc", "debug", ["-DA=1", "-DB=2"], "estimate")
        self.assertEqual(k, cache_key("ref", "abc", "debug", ["-DB=2", "-DA=1"], "estimate"))
        self.assertNotEqual(k, cache_key("ref", "abc", "debug", ["-DA=1"], "estimate"))
        self.assertNotEqual(k, cache_key("ref", "abc", "debug", ["-DA=1", "-DB=2"], "measure"))
        self.assertNotEqual(k, cache_key("ref", "abc", "release", ["-DA=1", "-DB=2"], "estimate"))

    def test_remaining_text(self):
        with tempfile.TemporaryDirectory() as d:
            for n in ("namoptions.300", "facets.inp.300", "udales.nc.inp.300"):
                (Path(d) / n).write_text("x")
            self.assertEqual(remaining_text(Path(d)), [])
            for n in ("prof.inp.300", "timedepnudge.inp.300", "solid_u.txt", "veg.inp.300"):
                (Path(d) / n).write_text("x")
            self.assertEqual(len(remaining_text(Path(d))), 4)

    def test_row_mutations_change_one_row(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            for f in (FIX / "timedep_064").glob("timedep*.inp.064"):
                shutil.copy2(f, d / f.name)
            before = (d / "timedeplw.inp.064").read_text().splitlines()
            scale_table_row(d / "timedeplw.inp.064", 3, [1])
            after = (d / "timedeplw.inp.064").read_text().splitlines()
            self.assertEqual([i for i, (a, b) in enumerate(zip(before, after)) if a != b], [5])
            before = (d / "timedepsw.inp.064").read_text().splitlines()
            scale_sw_column(d / "timedepsw.inp.064", 1)
            after = (d / "timedepsw.inp.064").read_text().splitlines()
            self.assertEqual(before[:2], after[:2])
            self.assertTrue(all(a.split()[0] == b.split()[0] and a.split()[1] != b.split()[1]
                                for a, b in zip(before[2:], after[2:])))
            shutil.copy2(FIX / "timedep_300" / "timedepnudge.inp.300", d / "timedepnudge.inp.300")
            before = (d / "timedepnudge.inp.300").read_text().splitlines()
            scale_nudge_block(d / "timedepnudge.inp.300", 2, [1])
            after = (d / "timedepnudge.inp.300").read_text().splitlines()
            changed = [i for i, (a, b) in enumerate(zip(before, after)) if a != b]
            self.assertEqual(len(changed), 32)
            self.assertEqual(len(mutations("timedep_064")), 12)
            self.assertEqual(len(mutations("timedep_300")), 4)

    def test_keep_text_forced_when_new_side_is_ref(self):
        # B side == REF: the converter must run without --remove-text and REF must find its text
        import bitwise
        calls = []
        orig = (bitwise.stage_case, bitwise.convert_case, bitwise.run_solver, bitwise.patch_namoptions)
        try:
            bitwise.stage_case = lambda run, dest: Path(dest)
            bitwise.convert_case = lambda d, keep, case=None: calls.append(keep)
            bitwise.run_solver = lambda *a, **k: []
            bitwise.patch_namoptions = lambda *a, **k: None
            with tempfile.TemporaryDirectory() as d:
                bitwise.run_pair(CaseRun("300", "x"), Path("/x/ref"), Path("/x/ref"), Path(d), "mpiexec",
                                 keep_text=False)
                bitwise.run_pair(CaseRun("300", "x"), Path("/x/ref"), Path("/x/new"), Path(d), "mpiexec",
                                 keep_text=False)
        finally:
            (bitwise.stage_case, bitwise.convert_case, bitwise.run_solver, bitwise.patch_namoptions) = orig
        self.assertEqual(calls, [True, False])

    def test_stage_fixture_overlay(self):
        if not ref_available():
            self.skipTest("REF commit not available")
        import run_bitwise
        import argparse
        ns = argparse.Namespace(nprocx=None, nprocy=None, nsteps=None, dt=None)
        run = run_bitwise.make_case("timedep_300", ns)
        with tempfile.TemporaryDirectory() as d:
            out = stage_case(run, Path(d) / "x")
            self.assertTrue((out / "timedepnudge.inp.300").is_file())
            self.assertTrue((out / "prof.inp.300").is_file())     # from REF
            self.assertIn("ltimedepnudge", (out / "namoptions.300").read_text())

    def test_stage_dir_and_102_defaults(self):
        if not ref_available():
            self.skipTest("REF commit not available")
        import run_bitwise
        import argparse
        ns = argparse.Namespace(nprocx=None, nprocy=None, nsteps=None, dt=None)
        run = run_bitwise.make_case("examples/102", ns)
        self.assertEqual((run.nprocx, run.nprocy, run.nsteps, run.dt), (2, 2, 3, 1.0))
        p = overrides(run)
        self.assertFalse(p["OUTPUT"]["ltdump"])
        self.assertFalse(p["OUTPUT"]["lfielddump"])
        with tempfile.TemporaryDirectory() as d:
            out = stage_case(run, Path(d) / "x")
            self.assertTrue((out / "initd00000267_001_001.102").is_file())   # warmstart_files staged
            self.assertTrue((out / "namoptions.102").is_file())

    def test_force_fixture_overlay(self):
        if not ref_available():
            self.skipTest("REF commit not available")
        import run_bitwise
        import argparse
        ns = argparse.Namespace(nprocx=None, nprocy=None, nsteps=None, dt=None)
        run = run_bitwise.make_case("force_300", ns)
        with tempfile.TemporaryDirectory() as d:
            out = stage_case(run, Path(d) / "x")
            self.assertIn("distinct forcing", (out / "lscale.inp.300").read_text())
            self.assertTrue((out / "prof.inp.300").is_file())

    def test_build_refuses_workdir_inside_repo(self):
        with self.assertRaises(ValueError):
            build_solver("ref", "debug", REPO_ROOT / "build" / "ref", [])

    def test_generic_output_overrides_and_exclusions(self):
        import argparse
        import run_bitwise
        ns = argparse.Namespace(nprocx=None, nprocy=None, nsteps=None, dt=None)
        for name in ("examples/002", "examples/201", "tests/cases/101", "300", "timedep_300", "526-mode2"):
            out = overrides(run_bitwise.make_case(name, ns))["OUTPUT"]
            self.assertEqual((out["lxytdump"], out["lfielddump"], out["ltdump"]), (False, False, False), name)
        self.assertEqual(overrides(run_bitwise.make_case("tests/cases/101", ns))["RUN"]["runmode"], 1)
        self.assertEqual(overrides(run_bitwise.make_case("526-mode2", ns))["TREES"]["itree_mode"], 2)
        runnable = run_bitwise.runnable_cases()
        self.assertNotIn("examples/024", runnable)
        self.assertNotIn("tests/cases/100", runnable)
        self.assertEqual(len(runnable), 13)
        for why in run_bitwise.EXCLUDED.values():
            self.assertTrue(why)

    def test_stage_name_includes_compiler(self):
        from ref import stage_name
        gnu = ["-DCMAKE_Fortran_COMPILER=mpif90"]
        intel = ["-DCMAKE_Fortran_COMPILER=mpiifort"]
        self.assertIn("mpif90", stage_name("ref", "debug", gnu, "estimate"))
        self.assertNotEqual(stage_name("ref", "debug", gnu, "estimate"), stage_name("ref", "debug", intel, "estimate"))
        self.assertNotEqual(stage_name("ref", "debug", intel, "estimate"), stage_name("ref", "release", intel, "estimate"))

    def test_ref_unavailable_outcomes(self):
        import ref
        from unittest import mock

        def fake(rc_dir, shallow, rc_cat):
            def git(*args, **kw):
                out = {("rev-parse", "--git-dir"): (rc_dir, b""),
                       ("rev-parse", "--is-shallow-repository"): (0, b"true\n" if shallow else b"false\n")}
                rc, so = out.get(args[:2], (rc_cat, b""))
                return mock.Mock(returncode=rc, stdout=so)
            return git
        env_off = {k: v for k, v in os.environ.items() if k not in ("CI", "UDALES_REQUIRE_REF")}
        with mock.patch.dict(os.environ, env_off, clear=True):
            with mock.patch.object(ref, "_git", fake(0, True, 1)):          # shallow clone: skip
                with self.assertRaises(unittest.SkipTest):
                    ref._require_ref()
            with mock.patch.object(ref, "_git", fake(128, False, 1)):       # no repository: skip
                with self.assertRaises(unittest.SkipTest):
                    ref._require_ref()
            with mock.patch.object(ref, "_git", fake(0, False, 1)):         # full clone without REF: raise
                with self.assertRaises(RuntimeError):
                    ref._require_ref()
        with mock.patch.dict(os.environ, {**env_off, "CI": "true"}, clear=True):
            with mock.patch.object(ref, "_git", fake(0, True, 1)):          # CI: a skip becomes a failure
                with self.assertRaises(RuntimeError):
                    ref._require_ref()
        with mock.patch.dict(os.environ, {**env_off, "UDALES_REQUIRE_REF": "1"}, clear=True):
            with mock.patch.object(ref, "_git", fake(128, False, 1)):
                with self.assertRaises(RuntimeError):
                    ref._require_ref()

    def test_env_cmd(self):
        self.assertEqual(env_cmd(["a", "b"], None), ["a", "b"])
        self.assertEqual(env_cmd(["a", "b"], Path("/e.sh"))[-3:], ["/e.sh", "a", "b"])

    def test_export_ref_case(self):
        if not ref_available():
            with self.assertRaises(unittest.SkipTest):
                export_ref_case("tests/cases/300", Path("/nonexistent"))
            return
        with tempfile.TemporaryDirectory() as d:
            out = export_ref_case("tests/cases/300", Path(d))
            self.assertTrue((out / "namoptions.300").is_file())


if __name__ == "__main__":
    unittest.main()
