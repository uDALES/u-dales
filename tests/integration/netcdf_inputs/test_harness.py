"""Unit tests of the bit-for-bit harness itself (no solver runs).

    env -u PYTHONPATH tools/python/.venv/bin/python -m unittest discover \
        -s tests/integration/netcdf_inputs -p 'test_*.py'
"""

import struct
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import f90nml  # noqa: E402
from bitwise import CaseRun, compare, overrides, patch_namoptions, rel_diff, stage_case  # noqa: E402
from ref import REPO_ROOT, build_ref_solver, export_ref_case, ref_available  # noqa: E402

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
        nml = f90nml.read(str(FIX / "timedep_300" / "namoptions.300"))
        for key, name in (("surf", "timedepsurf"), ("lw", "timedeplw")):
            n = nml["physics"]["ntimedep" + key]
            rows = [l for l in (FIX / "timedep_300" / f"{name}.inp.300").read_text().splitlines()
                    if not l.startswith("#")]
            self.assertEqual(len(rows), n)
        n = nml["physics"]["ntimedepnudge"]
        text = (FIX / "timedep_300" / "timedepnudge.inp.300").read_text().splitlines()
        self.assertEqual(sum(1 for l in text if l.startswith("# ") and l[2:].strip()[0].isdigit()), n)

    def test_stage_fixture(self):
        with tempfile.TemporaryDirectory() as d:
            run = CaseRun("300", str(FIX / "timedep_300"))
            out = stage_case(run, Path(d) / "x")
            self.assertTrue((out / "timedepnudge.inp.300").is_file())

    def test_build_refuses_workdir_inside_repo(self):
        if not ref_available():
            self.skipTest("REF commit not available")
        with self.assertRaises(ValueError):
            build_ref_solver("debug", REPO_ROOT / "build" / "ref", [])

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
