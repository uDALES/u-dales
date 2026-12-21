"""Discriminating data for the profile/scalar/forcing part of the input dump (issue #437).

The committed cases cannot detect a wrong profile or scalar value (prof.inp is constant in z,
scalar.inp.101 is all zeros), so these tests rewrite the text of a copy of the case with values
that differ in every row and column (``distinct_profiles``: five profile columns, tke above
e12min so the clip does not act, sv distinct per (scalar, level), plus ``distinct_forcing``),
and add an nsv = 2 variant of examples/101 (nsv = 2, scalarsourcel.inp.1 copied to .2).
They reuse ``check_case`` of test_input_dump.py and need UDALES_EXE the same way.
"""

import re
import shutil
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_input_dump as t  # noqa: E402


def distinct_profiles(nsv_new=None):
    """A ``prepare`` hook for ``check_case``."""
    def prepare(case, expnr, ktot):
        z = t.legacy.read_prof(case / f"prof.inp.{expnr}", ktot)["zt"]
        rows = ["# distinct profiles", "# z thl qt u v tke"]
        for k in range(ktot):
            vals = [288 + 0.013 * k, 1e-3 + 1.7e-5 * k, 1 + 0.031 * k, -0.5 + 0.007 * k, 0.1 + 0.0011 * k]
            rows.append(f"{float(z[k])!r} " + " ".join(f"{v:.9e}" for v in vals))
        (case / f"prof.inp.{expnr}").write_text("\n".join(rows) + "\n")
        nsv = nsv_new or t.legacy.load_case_config(case, expnr).nsv
        if nsv_new:
            nm = case / f"namoptions.{expnr}"
            nm.write_text(re.sub(r"nsv\s*=\s*\d+", f"nsv = {nsv_new}", nm.read_text()))
            shutil.copy(case / f"scalarsourcel.inp.1.{expnr}", case / f"scalarsourcel.inp.2.{expnr}")
        if nsv:
            rows = ["# distinct scalars", "# z sv"]
            for k in range(ktot):
                rows.append(f"{float(z[k])!r} " + " ".join(
                    f"{(n + 1) * 10 + 0.0171 * k + 0.3 * n * k:.9e}" for n in range(nsv)))
            (case / f"scalar.inp.{expnr}").write_text("\n".join(rows) + "\n")
        t.distinct_forcing(case, expnr, ktot)
    return prepare


class DistinctProfilesTest(t.InputDumpTest):
    # inherit check_case only: do not re-run the base class tests
    test_cases_300 = test_examples_101 = test_cases_300_distinct_forcing = None
    test_cases_064 = test_examples_001 = None

    def test_examples_101_distinct(self):
        self.check_case("examples/101", "101", prepare=distinct_profiles())

    def test_examples_101_nsv2(self):
        self.check_case("examples/101", "101", prepare=distinct_profiles(2))

    def test_cases_300_distinct(self):
        self.check_case("tests/cases/300", "300", prepare=distinct_profiles())


if __name__ == "__main__":
    unittest.main()
