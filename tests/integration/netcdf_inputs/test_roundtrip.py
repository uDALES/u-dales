"""Round trip of every legacy case (issues #437, #438): REF text -> converter -> NetCDF.

For each case the text inputs as of REF_COMMIT are exported with ``legacy_case`` (the helper the
converter tests use, so there is one export mechanism), converted in a copy with
``convert_case(force=True)`` and compared with the independent legacy parse of the same text
(``udbase_inputs.legacy``), array by array with ``np.array_equal`` (the converter's own read-back
check is not trusted here).

The expected values come from the legacy parse of the historical text, never from the NetCDF files
committed in the repository: those are free to change (a regenerated case, a new schema version)
without breaking this test. That the committed files themselves are valid and current is checked
separately and without any history, by ``CommittedCasesTest`` (schema validation, signature checks
across all seven NetCDF input kinds, and absence of leftover legacy facet/SEB text files).

Cases whose text is larger than 20 MB (``examples/949``, ``950``, ``tests/cases/525``) run under
``requires_slow_tests`` (``UDALES_RUN_SLOW_TESTS=1``). The round-trip tests are skipped on a
shallow clone (no REF commit).

    env -u PYTHONPATH tools/python/.venv/bin/python -m unittest discover \
        -s tests/integration/netcdf_inputs -p 'test_roundtrip.py'
"""

import shutil
import sys
import unittest
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(REPO_ROOT / "tools" / "python"))
sys.path.insert(0, str(REPO_ROOT / "tools" / "python" / "tests"))
from _common import copy_case, legacy_case, requires_slow_tests  # noqa: E402
from ncinputs import patch_namoptions  # noqa: E402
from udbase_inputs import convert, legacy  # noqa: E402
from udbase_inputs.ncio import read_input_file  # noqa: E402
from udbase_inputs.schema import COMPONENT, FILES, file_name, group_path, var_name  # noqa: E402
from udbase_inputs.signature import build_signature, compare_signature  # noqa: E402

FIXTURES = HERE / "fixtures"

# Cases that had text inputs at REF and carry committed NetCDF now (benchmark-900 stays text).
ROUNDTRIP_CASES = [
    "examples/001", "examples/002", "examples/024", "examples/101", "examples/102", "examples/201",
    "examples/999",
    "tests/cases/064", "tests/cases/100", "tests/cases/101", "tests/cases/300", "tests/cases/526",
    "tests/regression/david_tests/cases/103",
]
# text larger than 20 MB: gated
SLOW_CASES = ["examples/949", "examples/950", "tests/cases/525"]

_G_UDALES_INIT = group_path("udales", "init")
_G_UDALES_IBM = {g: group_path("udales", f"ibm_{g}") for g in "uvwc"}
_G_LARGESCALE = group_path("udales_forcing", "largescale")
_G_SURF = group_path("udales_forcing", "surf")
_G_NUDGE = group_path("udales_forcing", "nudge")
_G_VEG = group_path("veg", "root")
_G_VEG_SW = group_path("veg_forcing", "sw")
_G_GEOM_FACETS = group_path("geometry", "facets")
_G_GEOM_VF = group_path("geometry", "viewfactors")
_G_SEB_MAT = group_path("seb", "materials")
_G_SEB_INIT = group_path("seb", "init")
_G_SEB_SW = group_path("seb_forcing", "sw")
_G_SEB_LW = group_path("seb_forcing", "lw")


def _legacy_expected(case, cfg):
    """``{(file kind, group, variable): array}`` from the legacy parse of the text in ``case``,
    for every input the converter converts (only those with a text file present)."""
    n = cfg.expnr
    c = cfg.counts
    out = {}

    def have(name):
        return (case / name).is_file()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")

        prof = None
        if have(f"prof.inp.{n}"):
            prof = legacy.read_prof(case / f"prof.inp.{n}", cfg.ktot)
            for k in ("zt", "thl", "qt", "u", "v", "tke"):
                out[("udales", _G_UDALES_INIT, var_name("udales", "init", k))] = prof[k]
        if have(f"scalar.inp.{n}") and cfg.nsv > 0:
            out[("udales", _G_UDALES_INIT, var_name("udales", "init", "sv"))] = legacy.read_scalar(
                case / f"scalar.inp.{n}", cfg.ktot, cfg.nsv
            )
        for g in "uvwc":
            gid = f"ibm_{g}"
            gpath = _G_UDALES_IBM[g]
            if have(f"solid_{g}.txt"):
                out[("udales", gpath, var_name("udales", gid, "solid"))] = legacy.read_ijk(
                    case / f"solid_{g}.txt", c.get(f"nsolpts_{g}")
                ).reshape(-1, 3)
            if have(f"fluid_boundary_{g}.txt"):
                out[("udales", gpath, var_name("udales", gid, "boundary"))] = legacy.read_ijk(
                    case / f"fluid_boundary_{g}.txt", c.get(f"nbndpts_{g}")
                ).reshape(-1, 3)
            if have(f"facet_sections_{g}.txt"):
                d = legacy.read_facet_sections(case / f"facet_sections_{g}.txt", c.get(f"nfctsecs_{g}"))
                out[("udales", gpath, var_name("udales", gid, "sections"))] = np.column_stack(
                    [d["secfacids"], d["secareas"], d["secbndptids"], d["bnddst"]]
                ).astype(np.float64).reshape(-1, 4)

        if have(f"lscale.inp.{n}"):
            ls = legacy.read_lscale(case / f"lscale.inp.{n}", cfg.ktot)
            out[("udales_forcing", _G_LARGESCALE, var_name("udales_forcing", "largescale", "time_largescale"))] = (
                np.zeros(1, dtype=np.float64)
            )
            for k in ("ug", "vg", "pgx", "pgy", "wfls", "dqtdxls", "dqtdyls", "dqtdtls", "thlpcar"):
                out[("udales_forcing", _G_LARGESCALE, var_name("udales_forcing", "largescale", k))] = ls[k][None, :]
        if have(f"timedepsurf.inp.{n}"):
            ts = legacy.read_timedepsurf(case / f"timedepsurf.inp.{n}", c.get("ntimedepsurf"))
            out[("udales_forcing", _G_SURF, var_name("udales_forcing", "surf", "time_surf"))] = ts["time"]
            for k in ("bctfxm", "bctfxp", "bctfym", "bctfyp", "bctfz"):
                out[("udales_forcing", _G_SURF, var_name("udales_forcing", "surf", k))] = ts[k]
        if have(f"timedepnudge.inp.{n}"):
            nd = legacy.read_timedepnudge(case / f"timedepnudge.inp.{n}", c.get("ntimedepnudge"), cfg.ktot)
            out[("udales_forcing", _G_NUDGE, var_name("udales_forcing", "nudge", "time_nudge"))] = nd["time"]
            for k in ("thl", "qt", "u", "v"):
                out[("udales_forcing", _G_NUDGE, var_name("udales_forcing", "nudge", k))] = nd[k]

        if have(f"veg.inp.{n}"):
            pts = legacy.read_veg(case / f"veg.inp.{n}")
            for col, k in enumerate(("i", "j", "k")):
                out[("veg", _G_VEG, var_name("veg", "root", k))] = pts[:, col]
            par = legacy.read_veg_params(case / f"veg_params.inp.{n}", len(pts))
            for k in ("id", "lad", "cd", "ud", "dec", "lsize", "r_s"):
                out[("veg", _G_VEG, var_name("veg", "root", k))] = par[k]
            if prof is not None:
                out[("veg", _G_VEG, var_name("veg", "root", "zt"))] = prof["zt"]
            if have(f"sveg.inp.{n}"):
                sveg = legacy.read_sveg(case / f"sveg.inp.{n}", len(pts))
                out[("veg_forcing", _G_VEG_SW, var_name("veg_forcing", "sw", "time_sw"))] = (
                    np.zeros(1, dtype=np.float64)
                )
                out[("veg_forcing", _G_VEG_SW, var_name("veg_forcing", "sw", "sw"))] = sveg[None, :]

        # ---- geometry.nc.inp
        facets_arr = None
        nfcts = None
        nfcts_exp = cfg.nfcts if (cfg.nfcts is not None and cfg.nfcts > 0) else None
        if have(f"facets.inp.{n}"):
            fac = legacy.read_facets(case / f"facets.inp.{n}", nfcts_exp)
            facets_arr = fac["facets"]
            nfcts = len(facets_arr)
            out[("geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "facets"))] = facets_arr
            out[("geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "facnorm"))] = fac["facnorm"]
            if have(f"facetarea.inp.{n}"):
                out[("geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "faca"))] = (
                    legacy.read_facetarea(case / f"facetarea.inp.{n}", nfcts)
                )
            if have(f"svf.inp.{n}"):
                out[("geometry", _G_GEOM_FACETS, var_name("geometry", "facets", "svf"))] = (
                    legacy.read_svf(case / f"svf.inp.{n}", nfcts)
                )
            has_vfs = have(f"vfsparse.inp.{n}")
            has_vfd = have(f"vf.nc.inp.{n}")
            use_sparse = has_vfs and (cfg.lvfsparse or not has_vfd)
            use_dense = has_vfd and not use_sparse
            if use_sparse:
                vf_raw = legacy.read_vfsparse(case / f"vfsparse.inp.{n}", c.get("nnz"))
                if len(vf_raw["vf_row"]) > 1:
                    order = np.lexsort((vf_raw["vf_col"], vf_raw["vf_row"]))
                    vf_row = vf_raw["vf_row"][order]
                    vf_col = vf_raw["vf_col"][order]
                    vf_val = vf_raw["vf"][order]
                else:
                    vf_row, vf_col, vf_val = vf_raw["vf_row"], vf_raw["vf_col"], vf_raw["vf"]
                out[("geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf_row"))] = vf_row
                out[("geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf_col"))] = vf_col
                out[("geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf"))] = vf_val
            elif use_dense:
                vf_raw = legacy.read_vf_dense(case / f"vf.nc.inp.{n}", expected_nfcts=nfcts)
                out[("geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf_row"))] = vf_raw["vf_row"]
                out[("geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf_col"))] = vf_raw["vf_col"]
                out[("geometry", _G_GEOM_VF, var_name("geometry", "viewfactors", "vf"))] = vf_raw["vf"]

        # ---- seb.nc.inp
        n_layers = int(cfg.nfaclyrs)
        if have(f"factypes.inp.{n}"):
            mat = legacy.read_factypes(case / f"factypes.inp.{n}", nfaclyrs=c.get("nfaclyrs"))
            n_layers = int(mat["nlayers"][0])
            for k, v in mat.items():
                out[("seb", _G_SEB_MAT, var_name("seb", "materials", k))] = v

        has_tf = have(f"Tfacinit.inp.{n}")
        has_tfl = have(f"Tfacinit_layers.inp.{n}")
        if (has_tf or has_tfl) and facets_arr is not None and len(facets_arr) > 0:
            use_layers = (cfg.lfacTlyrs and has_tfl) or (not has_tf and has_tfl)
            facT = np.empty((nfcts, n_layers + 1), dtype=np.float64)
            inner = np.where(facets_arr > 0, float(cfg.bldT), float(cfg.flrT))
            if use_layers:
                facT[:, :n_layers] = legacy.read_Tfacinit_layers(
                    case / f"Tfacinit_layers.inp.{n}", n_layers, nfcts
                )
                facT[:, n_layers] = inner
            else:
                t_init = legacy.read_Tfacinit(case / f"Tfacinit.inp.{n}", nfcts)
                facT[:, 0] = t_init
                facT[:, n_layers] = inner
                for j in range(1, n_layers):
                    facT[:, j] = t_init - (t_init - inner) / n_layers * j
            wT = float(cfg.flrT) if cfg.waterT < 0.0 else float(cfg.waterT)
            facT[(facets_arr <= -20) & (facets_arr > -30), :] = wT
            facnode_offset = np.arange(nfcts + 1, dtype=np.int32) * np.int32(n_layers + 1)
            out[("seb", _G_SEB_INIT, var_name("seb", "init", "facnode_offset"))] = facnode_offset
            out[("seb", _G_SEB_INIT, var_name("seb", "init", "facT"))] = facT.reshape(-1)

        # ---- seb_forcing.nc.inp
        if have(f"timedepsw.inp.{n}"):
            tsw = legacy.read_timedepsw(case / f"timedepsw.inp.{n}", c.get("ntimedepsw"), nfcts)
            out[("seb_forcing", _G_SEB_SW, var_name("seb_forcing", "sw", "time_sw"))] = tsw["time"]
            out[("seb_forcing", _G_SEB_SW, var_name("seb_forcing", "sw", "netsw"))] = tsw["netsw"].T
        elif have(f"netsw.inp.{n}"):
            nsw = legacy.read_netsw(case / f"netsw.inp.{n}", nfcts)
            out[("seb_forcing", _G_SEB_SW, var_name("seb_forcing", "sw", "time_sw"))] = (
                np.zeros(1, dtype=np.float64)
            )
            out[("seb_forcing", _G_SEB_SW, var_name("seb_forcing", "sw", "netsw"))] = nsw[None, :]

        if have(f"timedeplw.inp.{n}"):
            tlw = legacy.read_timedeplw(case / f"timedeplw.inp.{n}", c.get("ntimedeplw"))
            out[("seb_forcing", _G_SEB_LW, var_name("seb_forcing", "lw", "time_lw"))] = tlw["time"]
            out[("seb_forcing", _G_SEB_LW, var_name("seb_forcing", "lw", "skyLW"))] = tlw["skyLW"]

    return out


def _same(a, b):
    """Same shape and equal values (the dtype of a legacy parse is not the stored one)."""
    a, b = np.asarray(a), np.asarray(b)
    return a.shape == b.shape and np.array_equal(a, b)


class RoundTripTest(unittest.TestCase):
    def _convert_and_compare(self, work, rel):
        cfg = legacy.load_case_config(work)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                      # surplus-row / ignored-file warnings
            written = convert.convert_case(work, force=True)
        self.assertTrue(written, f"{rel}: nothing converted")
        converted = {kind: read_input_file(work / file_name(kind, cfg.expnr))
                     for kind in FILES if (work / file_name(kind, cfg.expnr)).is_file()}

        # the converted file equals the legacy parse of the text, value for value
        expected = _legacy_expected(work, cfg)
        self.assertTrue(expected, f"{rel}: no legacy input found")
        actual_keys = {
            (kind, group, var)
            for kind, (_, data, _) in converted.items()
            for group, vs in data.items()
            for var in vs
        }
        self.assertEqual(actual_keys, set(expected), f"{rel}: converted variable set mismatch")
        for (kind, group, var), want in expected.items():
            self.assertIn(kind, converted, f"{rel}: {kind} file not written")
            data = converted[kind][1]
            self.assertIn(group, data, f"{rel}: {kind} has no group {group}")
            self.assertIn(var, data[group], f"{rel}: {kind}{group} has no {var}")
            got = data[group][var]
            self.assertIn(
                got.dtype,
                (np.float64, np.int32, np.dtype("S1")),
                f"{rel}: {kind}{group}/{var} dtype {got.dtype}",
            )
            self.assertTrue(_same(got, want), f"{rel}: {kind}{group}/{var} differs from the legacy parse")
        return cfg, converted

    def check_case(self, rel):
        text = legacy_case(rel)                                  # REF text (SkipTest on a shallow clone)
        tmp, work = copy_case(text)
        self.addCleanup(tmp.cleanup)
        self._convert_and_compare(work, rel)

    def test_roundtrip_Tfacinit_layers_064(self):
        """lfacTlyrs = .true. with Tfacinit_layers.inp converts every layer verbatim."""
        text = legacy_case("tests/cases/064")
        tmp, work = copy_case(text)
        self.addCleanup(tmp.cleanup)

        cfg = legacy.load_case_config(work)
        fac = legacy.read_facets(work / f"facets.inp.{cfg.expnr}", cfg.nfcts)
        mat = legacy.read_factypes(work / f"factypes.inp.{cfg.expnr}", nfaclyrs=cfg.counts.get("nfaclyrs"))
        nfcts = len(fac["facets"])
        n_layers = int(mat["nlayers"][0])

        # Non-linear interior temperatures across all L layers
        n_idx = np.arange(nfcts, dtype=np.float64)[:, None]
        j_idx = np.arange(n_layers, dtype=np.float64)[None, :]
        synth = 290.0 + 0.05 * n_idx + 1.1 * j_idx + 0.35 * (j_idx ** 2)
        tfl_path = work / f"Tfacinit_layers.inp.{cfg.expnr}"
        with tfl_path.open("w", encoding="ascii") as f:
            f.write("# synthetic non-linear layered facet temperatures [K]\n")
            for row in synth:
                f.write(" ".join(f"{v:.8f}" for v in row) + "\n")
        patch_namoptions(work / f"namoptions.{cfg.expnr}", {"ENERGYBALANCE": {"lfacTlyrs": True}})

        _, converted = self._convert_and_compare(work, "tests/cases/064[Tfacinit_layers]")
        facT = converted["seb"][1][_G_SEB_INIT][var_name("seb", "init", "facT")].reshape(nfcts, n_layers + 1)
        linear_mid = facT[:, 0] - (facT[:, 0] - facT[:, -1]) / n_layers
        self.assertFalse(np.allclose(facT[:, 1], linear_mid), "synthetic profile must be non-linear")

    def test_roundtrip_timedep_064(self):
        """timedepsw.inp + timedeplw.inp + timedepsurf.inp on 064 convert into seb_forcing/udales_forcing."""
        text = legacy_case("tests/cases/064")
        tmp, work = copy_case(text)
        self.addCleanup(tmp.cleanup)

        for f in (FIXTURES / "timedep_064").iterdir():
            if f.name.startswith(("timedepsurf.", "timedeplw.", "timedepsw.")):
                shutil.copy2(f, work / f.name)
        patch_namoptions(
            work / "namoptions.064",
            {"PHYSICS": {"ltimedepsurf": True, "ltimedeplw": True, "ltimedepsw": True,
                         "ntimedepsurf": 4, "ntimedeplw": 4, "ntimedepsw": 4}},
        )

        _, converted = self._convert_and_compare(work, "tests/cases/064[timedep_064]")
        sf = converted["seb_forcing"][1]
        nfcts = len(converted["geometry"][1][_G_GEOM_FACETS][var_name("geometry", "facets", "facets")])
        self.assertEqual(sf[_G_SEB_SW][var_name("seb_forcing", "sw", "time_sw")].shape, (4,))
        self.assertEqual(sf[_G_SEB_SW][var_name("seb_forcing", "sw", "netsw")].shape, (4, nfcts))
        self.assertEqual(sf[_G_SEB_LW][var_name("seb_forcing", "lw", "time_lw")].shape, (4,))
        self.assertEqual(sf[_G_SEB_LW][var_name("seb_forcing", "lw", "skyLW")].shape, (4,))

    def test_roundtrip_timedep_300(self):
        """timedeplw.inp on libm=.false. case 300 converts into seb_forcing /lw without geometry/seb."""
        text = legacy_case("tests/cases/300")
        tmp, work = copy_case(text)
        self.addCleanup(tmp.cleanup)

        for f in (FIXTURES / "timedep_300").iterdir():
            if f.name.startswith(("timedepsurf.", "timedepnudge.", "timedeplw.")):
                shutil.copy2(f, work / f.name)
        patch_namoptions(
            work / "namoptions.300",
            {"PHYSICS": {"ltimedepsurf": True, "ltimedepnudge": True, "ltimedeplw": True,
                         "ntimedepsurf": 4, "ntimedepnudge": 4, "ntimedeplw": 4}},
        )

        _, converted = self._convert_and_compare(work, "tests/cases/300[timedep_300]")
        self.assertNotIn("geometry", converted)
        self.assertNotIn("seb", converted)
        sf = converted["seb_forcing"][1]
        self.assertNotIn(_G_SEB_SW, sf)
        self.assertEqual(sf[_G_SEB_LW][var_name("seb_forcing", "lw", "time_lw")].shape, (4,))
        self.assertEqual(sf[_G_SEB_LW][var_name("seb_forcing", "lw", "skyLW")].shape, (4,))


class CommittedCasesTest(unittest.TestCase):
    """The NetCDF files committed with every case are valid and current: no history needed."""

    def check_case(self, rel):
        case = REPO_ROOT / rel
        cfg = legacy.load_case_config(case)
        found = {}
        for kind in FILES:
            path = case / file_name(kind, cfg.expnr)
            if path.is_file():
                found[kind] = read_input_file(path)          # validates schema, dtypes, and group attrs

        self.assertIn("udales", found, f"{rel}: {file_name('udales', cfg.expnr)} is not committed")
        if cfg.libm:
            self.assertIn("geometry", found, f"{rel}: {file_name('geometry', cfg.expnr)} is not committed")
            nfcts = len(found["geometry"][1][_G_GEOM_FACETS][var_name("geometry", "facets", "facets")])
            if nfcts > 0:
                self.assertIn("seb", found, f"{rel}: {file_name('seb', cfg.expnr)} is not committed")
            if cfg.lEB:
                self.assertIn(
                    "seb_forcing", found, f"{rel}: {file_name('seb_forcing', cfg.expnr)} is not committed"
                )

        for kind, (_, _, attrs) in found.items():
            self.assertEqual(
                compare_signature(attrs, build_signature(cfg, case, kind)),
                [],
                f"{rel}/{kind}: stale against namoptions/geometry",
            )
            if kind in COMPONENT:
                comp = COMPONENT[kind]
                if comp in found:
                    self.assertEqual(
                        attrs["component_signature_id"],
                        found[comp][2]["signature_id"],
                        f"{rel}/{kind}: component_signature_id does not match {comp}",
                    )

        # No leftover legacy facet/SEB/radiation text/NetCDF files in committed cases
        leftover = {
            kind: [p.name for p in paths]
            for kind, paths in convert.legacy_sources(case, cfg).items()
            if kind in ("geometry", "seb", "seb_forcing")
        }
        self.assertEqual(leftover, {}, f"{rel}: leftover legacy facet/SEB files committed: {leftover}")


def _add_committed(rel):
    def test(self):
        self.check_case(rel)
    test.__name__ = "test_" + rel.replace("/", "_")
    setattr(CommittedCasesTest, test.__name__, test)


def _add(rel, slow):
    def test(self):
        self.check_case(rel)
    test.__name__ = "test_" + rel.replace("/", "_")
    setattr(RoundTripTest, test.__name__, requires_slow_tests(test) if slow else test)


for _rel in ROUNDTRIP_CASES:
    _add(_rel, False)
for _rel in SLOW_CASES:
    _add(_rel, True)
for _rel in ROUNDTRIP_CASES + SLOW_CASES:
    _add_committed(_rel)

if __name__ == "__main__":
    unittest.main()
