"""Discriminating data for the profile/scalar/forcing part of the input dump (issue #437).

The committed cases cannot detect a wrong profile or scalar value (prof is constant in z,
the scalar profile of examples/101 is all zeros), so these tests rewrite the arrays of a staged
copy of the case with values that differ in every row and column (``distinct_profiles``: five
profile columns, tke above e12min so the clip does not act, sv distinct per (scalar, level),
plus ``distinct_forcing``), and add an nsv = 2 variant of examples/101 (nsv = 2,
scalarsourcel.inp.1 copied to .2). They use ``check_case`` of test_input_dump.py through its
mixin, which has no ``test_`` methods, so the base tests are not run a second time. They need
UDALES_EXE the same way.
"""

import shutil
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_input_dump as t  # noqa: E402
from ncinputs import REPO_ROOT  # noqa: E402


def profile_edits(case_rel, expnr, nsv=None):
    """``edits`` for ``check_case``: distinct profiles (and scalars, forcing) for the case."""
    case = REPO_ROOT / case_rel
    cfg = t.legacy.load_case_config(case, expnr)
    _, files, _ = t.read_input_file(case / f"udales.nc.inp.{expnr}")
    return {"udales": t.distinct_profiles(cfg.ktot, files["/init"]["zt"], nsv or cfg.nsv),
            "udales_forcing": t.distinct_forcing(cfg.ktot)}


class DistinctProfilesTest(t.InputDumpMixin, unittest.TestCase):
    def test_examples_101_distinct(self):
        self.check_case("examples/101", "101", edits=profile_edits("examples/101", "101"))

    def test_examples_101_nsv2(self):
        # nsv = 2: the scalar source file of the second scalar is a copy of the first's
        self.check_case("examples/101", "101", namoptions={"SCALARS": {"nsv": 2}},
                        edits=profile_edits("examples/101", "101", nsv=2),
                        prepare=lambda work: shutil.copy(work / "scalarsourcel.inp.1.101",
                                                         work / "scalarsourcel.inp.2.101"))

    def test_cases_300_distinct(self):
        self.check_case("tests/cases/300", "300", edits=profile_edits("tests/cases/300", "300"))


if __name__ == "__main__":
    unittest.main()
