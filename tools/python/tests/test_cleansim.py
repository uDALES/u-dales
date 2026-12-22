"""Tests for tools/cleansim.sh flag parsing when deciding which forcing NetCDF files to keep."""
from __future__ import annotations

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
CLEANSIM = REPO_ROOT / "tools" / "cleansim.sh"


@unittest.skipUnless(shutil.which("bash"), "bash is required to run tools/cleansim.sh")
class TestCleansimForcingProtection(unittest.TestCase):
    def _dry_run(self, namoptions_text: str) -> str:
        with tempfile.TemporaryDirectory(prefix="udales-cleansim-") as tmp:
            case = Path(tmp) / "999"
            case.mkdir()
            (case / "namoptions.999").write_text(namoptions_text, encoding="ascii")
            for name in (
                "udales.nc.inp.999",
                "udales_forcing.nc.inp.999",
                "seb_forcing.nc.inp.999",
            ):
                (case / name).write_bytes(b"")
            res = subprocess.run(
                ["bash", str(CLEANSIM), str(case), "--preprocess-only"],
                cwd=str(REPO_ROOT),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )
            self.assertEqual(res.returncode, 0, res.stdout)
            return res.stdout

    def test_multi_key_line_keeps_user_forcing(self):
        out = self._dry_run(
            "&PHYSICS\n"
            "lcoriol = .false., ltimedepsurf = .true.\n"
            "/\n"
            "&ENERGYBALANCE\n"
            "ltimedepsw = .true., ltimedeplw = .true.\n"
            "/\n"
        )
        self.assertIn("kept udales_forcing.nc.inp.999", out)
        self.assertIn("kept seb_forcing.nc.inp.999", out)
        self.assertNotIn("  - udales_forcing.nc.inp.999", out)
        self.assertNotIn("  - seb_forcing.nc.inp.999", out)
        self.assertIn("  - udales.nc.inp.999", out)

    def test_single_line_group_keeps_nudge_forcing(self):
        out = self._dry_run("&PHYSICS lcoriol=.false., ltimedepnudge=.true. /\n")
        self.assertIn("kept udales_forcing.nc.inp.999", out)
        self.assertNotIn("  - udales_forcing.nc.inp.999", out)
        self.assertIn("  - seb_forcing.nc.inp.999", out)

    def test_last_assignment_wins(self):
        out = self._dry_run(
            "&PHYSICS\n"
            "ltimedepsurf = .true.\n"
            "ltimedepsurf = .false.\n"
            "/\n"
            "&ENERGYBALANCE\n"
            "ltimedeplw = .true., ltimedeplw = .false.\n"
            "/\n"
        )
        self.assertIn("  - udales_forcing.nc.inp.999", out)
        self.assertIn("  - seb_forcing.nc.inp.999", out)

    def test_commented_out_flags_are_ignored(self):
        out = self._dry_run(
            "&PHYSICS\n"
            "lcoriol = .false. ! ltimedepsurf = .true.\n"
            "/\n"
            "&ENERGYBALANCE\n"
            "! ltimedeplw = .true.\n"
            "/\n"
        )
        self.assertIn("  - udales_forcing.nc.inp.999", out)
        self.assertIn("  - seb_forcing.nc.inp.999", out)


if __name__ == "__main__":
    unittest.main()
