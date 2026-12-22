import sys
import unittest

import f90nml

from _common import REPO_ROOT, copy_case

sys.path.insert(0, str(REPO_ROOT / "tests" / "integration"))
from ncinputs import restage_inputs  # noqa: E402


class RestageRefusesGridChangeWithIbm(unittest.TestCase):
    def setUp(self):
        tmp, self.case = copy_case(REPO_ROOT / "tests" / "cases" / "101")
        self.addCleanup(tmp.cleanup)

    def test_unchanged_namoptions_is_restaged(self):
        out = restage_inputs(self.case, "101")
        self.assertIn("udales", out)

    def test_itot_change_on_ibm_case_is_refused(self):
        nml = self.case / "namoptions.101"
        f90nml.patch(str(nml), {"DOMAIN": {"itot": 32}}, str(nml) + ".new")
        (self.case / "namoptions.101.new").replace(nml)
        with self.assertRaisesRegex(ValueError, "itot.*/ibm|/ibm.*itot"):
            restage_inputs(self.case, "101")


if __name__ == "__main__":
    unittest.main()
