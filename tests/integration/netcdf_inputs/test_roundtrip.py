"""Round trip of every committed case (issue #437): REF text -> converter -> NetCDF.

For each case the text inputs as of REF_COMMIT are exported with ``legacy_case`` (the helper the
converter tests use, so there is one export mechanism), converted in a copy with
``convert_case(force=True)`` and compared

1. with the independent legacy parse of the same text (``udbase_inputs.legacy``), array by array
   with ``np.array_equal`` (the converter's own read-back check is not trusted here), and
2. with the NetCDF files committed in the repository (all groups, variables and attributes except
   ``created_by``).

So the committed NetCDF is the exact image of the text it replaced, and a later change of the
converter or the format that alters a committed case shows up here. Cases whose text is larger than
20 MB (``examples/949``, ``950``, ``tests/cases/525``) run under ``requires_slow_tests``
(``UDALES_RUN_SLOW_TESTS=1``). The tests are skipped on a shallow clone (no REF commit).

    env -u PYTHONPATH tools/python/.venv/bin/python -m unittest discover \
        -s tests/integration/netcdf_inputs -p 'test_roundtrip.py'
"""

import sys
import unittest
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
sys.path.insert(0, str(REPO_ROOT / "tools" / "python"))
sys.path.insert(0, str(REPO_ROOT / "tools" / "python" / "tests"))
from _common import copy_case, legacy_case, requires_slow_tests  # noqa: E402
from udbase_inputs import convert, legacy  # noqa: E402
from udbase_inputs.ncio import read_input_file  # noqa: E402
from udbase_inputs.schema import FILES  # noqa: E402

# Cases that had text inputs at REF and carry committed NetCDF now (benchmark-900 stays text).
ROUNDTRIP_CASES = [
    "examples/001", "examples/002", "examples/024", "examples/101", "examples/102", "examples/201",
    "examples/999",
    "tests/cases/064", "tests/cases/100", "tests/cases/101", "tests/cases/300", "tests/cases/526",
    "tests/regression/david_tests/cases/103",
]
# text larger than 20 MB: gated
SLOW_CASES = ["examples/949", "examples/950", "tests/cases/525"]

IGNORED_ATTRS = {"created_by"}


def _legacy_expected(case, cfg):
    """``{(file kind, group, variable): array}`` from the legacy parse of the text in ``case``,
    for every input the converter converts (only those with a text file present)."""
    n = cfg.expnr
    out = {}

    def have(name):
        return (case / name).is_file()

    if have(f"prof.inp.{n}"):
        prof = legacy.read_prof(case / f"prof.inp.{n}", cfg.ktot)
        for k in ("zt", "thl", "qt", "u", "v", "tke"):
            out[("udales", "/init", k)] = prof[k]
    if have(f"scalar.inp.{n}") and cfg.nsv > 0:
        out[("udales", "/init", "sv")] = legacy.read_scalar(case / f"scalar.inp.{n}", cfg.ktot, cfg.nsv)
    for g in "uvwc":
        if have(f"solid_{g}.txt"):
            out[("udales", f"/ibm/{g}", "solid")] = legacy.read_ijk(case / f"solid_{g}.txt").reshape(-1, 3)
        if have(f"fluid_boundary_{g}.txt"):
            out[("udales", f"/ibm/{g}", "boundary")] = legacy.read_ijk(
                case / f"fluid_boundary_{g}.txt").reshape(-1, 3)
        if have(f"facet_sections_{g}.txt"):
            d = legacy.read_facet_sections(case / f"facet_sections_{g}.txt")
            out[("udales", f"/ibm/{g}", "sections")] = np.column_stack(
                [d["secfacids"], d["secareas"], d["secbndptids"], d["bnddst"]]).astype(np.float64).reshape(-1, 4)
    if have(f"lscale.inp.{n}"):
        ls = legacy.read_lscale(case / f"lscale.inp.{n}", cfg.ktot)
        for k in ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar"):
            out[("udales_forcing", "/largescale", k)] = ls[k][None, :]
    if have(f"timedepsurf.inp.{n}"):
        ts = legacy.read_timedepsurf(case / f"timedepsurf.inp.{n}", cfg.counts.get("ntimedepsurf"))
        for k in ("time", "bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz"):
            out[("udales_forcing", "/surf", "time_surf" if k == "time" else k)] = ts[k]
    if have(f"timedepnudge.inp.{n}"):
        nd = legacy.read_timedepnudge(case / f"timedepnudge.inp.{n}", cfg.counts.get("ntimedepnudge"), cfg.ktot)
        out[("udales_forcing", "/nudge", "time_nudge")] = nd["time"]
        for k in ("thl", "qt", "u", "v"):
            out[("udales_forcing", "/nudge", k)] = nd[k]
    if have(f"veg.inp.{n}"):
        pts = legacy.read_veg(case / f"veg.inp.{n}")
        for c, k in enumerate("ijk"):
            out[("veg", "/", k)] = pts[:, c]
        par = legacy.read_veg_params(case / f"veg_params.inp.{n}", len(pts))
        for k in ("id", "lad", "cd", "ud", "dec", "lsize", "r_s"):
            out[("veg", "/", k)] = par[k]
        if have(f"sveg.inp.{n}"):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")      # surplus rows (tests/cases/526): cut, as the solver does
                sveg = legacy.read_sveg(case / f"sveg.inp.{n}", len(pts))
            out[("veg_forcing", "/sw", "sw")] = sveg[None, :]
    return out


def _same(a, b):
    """Same shape and equal values (the dtype of a legacy parse is not the stored one)."""
    a, b = np.asarray(a), np.asarray(b)
    return a.shape == b.shape and np.array_equal(a, b)


class RoundTripTest(unittest.TestCase):
    def check_case(self, rel):
        text = legacy_case(rel)                                  # REF text (SkipTest on a shallow clone)
        tmp, work = copy_case(text)
        self.addCleanup(tmp.cleanup)
        cfg = legacy.load_case_config(work)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                      # surplus-row / ignored-file warnings
            written = convert.convert_case(work, force=True)
        self.assertTrue(written, f"{rel}: nothing converted")
        converted = {kind: read_input_file(work / f"{kind}.nc.inp.{cfg.expnr}")
                     for kind in FILES if (work / f"{kind}.nc.inp.{cfg.expnr}").is_file()}

        # 1. the converted file equals the legacy parse of the text, value for value
        expected = _legacy_expected(work, cfg)
        self.assertTrue(expected, f"{rel}: no legacy input found")
        for (kind, group, var), want in expected.items():
            self.assertIn(kind, converted, f"{rel}: {kind} file not written")
            data = converted[kind][1]
            self.assertIn(group, data, f"{rel}: {kind} has no group {group}")
            self.assertIn(var, data[group], f"{rel}: {kind}{group} has no {var}")
            got = data[group][var]
            self.assertIn(got.dtype, (np.float64, np.int32), f"{rel}: {kind}{group}/{var} dtype {got.dtype}")
            self.assertTrue(_same(got, want), f"{rel}: {kind}{group}/{var} differs from the legacy parse")

        # 2. and equals the committed NetCDF of the repository case
        committed_dir = REPO_ROOT / rel
        for kind, (_, data, attrs) in converted.items():
            path = committed_dir / f"{kind}.nc.inp.{cfg.expnr}"
            self.assertTrue(path.is_file(), f"{rel}: {path.name} is not committed")
            _, cdata, cattrs = read_input_file(path)
            self.assertEqual(sorted(data), sorted(cdata), f"{rel}/{kind}: groups")
            for g in data:
                self.assertEqual(sorted(data[g]), sorted(cdata[g]), f"{rel}/{kind}{g}: variables")
                for v in data[g]:
                    self.assertTrue(_same(data[g][v], cdata[g][v]), f"{rel}/{kind}{g}/{v} differs from the committed file")
            keys = sorted(set(attrs) - IGNORED_ATTRS)
            self.assertEqual(keys, sorted(set(cattrs) - IGNORED_ATTRS), f"{rel}/{kind}: attributes")
            for k in keys:
                self.assertEqual(str(attrs[k]), str(cattrs[k]), f"{rel}/{kind}: attribute {k}")
        # nothing committed that the conversion did not produce
        for p in sorted(committed_dir.glob("*.nc.inp.*")):
            if p.name.split(".nc.inp.")[0] in FILES:
                self.assertIn(p.name.split(".nc.inp.")[0], converted, f"{rel}: {p.name} committed but not produced")


def _add(rel, slow):
    def test(self):
        self.check_case(rel)
    test.__name__ = "test_" + rel.replace("/", "_")
    setattr(RoundTripTest, test.__name__, requires_slow_tests(test) if slow else test)


for _rel in ROUNDTRIP_CASES:
    _add(_rel, False)
for _rel in SLOW_CASES:
    _add(_rel, True)

if __name__ == "__main__":
    unittest.main()
