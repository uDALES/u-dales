import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
CLEANSIM = REPO_ROOT / "tools" / "cleansim.sh"
WRITE_INPUTS = REPO_ROOT / "tools" / "write_inputs.py"
CASE_SPECS = [
    {
        "case_dir": REPO_ROOT / "tests" / "cases" / "100",
        "outputs": [
            "lscale.inp.100",
            "prof.inp.100",
            "factypes.inp.100",
            "facets.inp.100",
            "facetarea.inp.100",
            "solid_c.txt",
            "solid_u.txt",
            "solid_v.txt",
            "solid_w.txt",
            "fluid_boundary_c.txt",
            "fluid_boundary_u.txt",
            "fluid_boundary_v.txt",
            "fluid_boundary_w.txt",
            "facet_sections_c.txt",
            "facet_sections_u.txt",
            "facet_sections_v.txt",
            "facet_sections_w.txt",
        ],
    },
    {
        "case_dir": REPO_ROOT / "tests" / "cases" / "064",
        "namoptions_overrides": {
            "ishortwave": 1,
        },
        "outputs": [
            "lscale.inp.064",
            "prof.inp.064",
            "factypes.inp.064",
            "facets.inp.064",
            "facetarea.inp.064",
            "solid_c.txt",
            "solid_u.txt",
            "solid_v.txt",
            "solid_w.txt",
            "fluid_boundary_c.txt",
            "fluid_boundary_u.txt",
            "fluid_boundary_v.txt",
            "fluid_boundary_w.txt",
            "facet_sections_c.txt",
            "facet_sections_u.txt",
            "facet_sections_v.txt",
            "facet_sections_w.txt",
            "svf.inp.064",
            "vfsparse.inp.064",
            "netsw.inp.064",
            "Tfacinit.inp.064",
        ],
    },
]


def _atol_for_output(relpath: str) -> float:
    if relpath.startswith("facet_sections_"):
        # These text files are emitted with 4 decimal places for area and
        # distance, so cross-platform runs can legitimately differ in the last
        # printed digit after floating-point rounding.
        return 1.1e-4
    if relpath.startswith("netsw.inp."):
        return 2.0e-3
    return 1.0e-10


def _legacy_net_shortwave(sdir, dsky, vf, svf, albedo):
    """netShortwave.m as it was when the MATLAB references were made (before
    uDALES #445): stop once a bounce adds < 1 % and drop what is still in flight.
    Used only to compare against the committed MATLAB netsw."""
    kin0 = sdir + dsky * svf
    knet = (1.0 - albedo) * kin0
    kout = albedo * kin0
    while True:
        vf_kout = vf @ kout
        kadd = (1.0 - albedo) * vf_kout
        kout = albedo * vf_kout
        knet = knet + kadd
        if np.max(kadd / np.maximum(knet - kadd, 1.0e-12)) < 0.01:
            return knet


def _shortwave_inputs(case_dir: Path, expnr: str):
    """Sdir, Dsky, view factors, sky view factors and albedo of a prepared case."""
    import f90nml
    from scipy.sparse import coo_matrix

    nml = f90nml.read(case_dir / f"namoptions.{expnr}")
    dsky = next(float(group[key]) for group in nml.values() for key in group if key.lower() == "dsky")
    sdir = np.loadtxt(case_dir / "Sdir.txt", comments="#").ravel()
    svf = np.loadtxt(case_dir / f"svf.inp.{expnr}", comments="#").ravel()
    ijv = np.loadtxt(case_dir / f"vfsparse.inp.{expnr}", comments="#", ndmin=2)
    n = len(svf)
    vf = coo_matrix((ijv[:, 2], (ijv[:, 0].astype(int) - 1, ijv[:, 1].astype(int) - 1)), shape=(n, n)).tocsr()
    types = np.loadtxt(case_dir / f"facets.inp.{expnr}", comments="#", ndmin=2)[:, 0].astype(int)
    factypes = np.loadtxt(case_dir / f"factypes.inp.{expnr}", comments="#", ndmin=2)
    albedo_of = {int(row[0]): row[4] for row in factypes}
    albedo = np.array([albedo_of[t] for t in types])
    return sdir, dsky, vf, svf, albedo


def _set_namoption(path, key, value, block="INP"):
    def _format(val):
        if isinstance(val, bool):
            return ".true." if val else ".false."
        if isinstance(val, str):
            return f"'{val}'"
        return str(val)

    lines = path.read_text(encoding="ascii").splitlines(keepends=True)
    block_lower = block.lower()
    key_lower = key.lower()
    start_idx = None
    end_idx = None

    for idx, line in enumerate(lines):
        stripped = line.strip()
        if stripped.lower().startswith("&") and stripped[1:].strip().lower() == block_lower:
            start_idx = idx
            break

    if start_idx is None:
        lines.extend([f"&{block}\n", f"{key} = {_format(value)}\n", "/\n"])
        path.write_text("".join(lines), encoding="ascii")
        return

    for idx in range(start_idx + 1, len(lines)):
        if lines[idx].strip().startswith("/"):
            end_idx = idx
            break
    if end_idx is None:
        raise ValueError(f"Namelist block {block!r} has no terminator in {path}")

    for idx in range(start_idx + 1, end_idx):
        if "=" in lines[idx] and lines[idx].split("=", 1)[0].strip().lower() == key_lower:
            lines[idx] = f"{key} = {_format(value)}\n"
            break
    else:
        lines.insert(end_idx, f"{key} = {_format(value)}\n")

    path.write_text("".join(lines), encoding="ascii")


class TestPythonPreprocAgainstMatlab(unittest.TestCase):
    """Compare Python preprocessing against committed MATLAB reference outputs."""

    @classmethod
    def setUpClass(cls) -> None:
        if shutil.which("bash") is None:
            raise unittest.SkipTest("bash is required to run tools/cleansim.sh")

    @staticmethod
    def _load_numeric_table(path: Path) -> np.ndarray:
        data = np.loadtxt(path, comments="#")
        if np.ndim(data) == 0:
            return np.asarray([[data]])
        return np.atleast_2d(data)

    def test_reference_cases_match_committed_matlab_outputs(self) -> None:
        for spec in CASE_SPECS:
            case_source = spec["case_dir"]
            outputs = spec["outputs"]
            with self.subTest(case=case_source.name):
                with tempfile.TemporaryDirectory(prefix="udales-preproc-test-") as temp_root:
                    temp_root = Path(temp_root)
                    temp_case = temp_root / case_source.name
                    shutil.copytree(case_source, temp_case)
                    for key, value in spec.get("namoptions_overrides", {}).items():
                        _set_namoption(temp_case / f"namoptions.{case_source.name}", key, value)

                    clean = subprocess.run(
                        ["bash", str(CLEANSIM), str(temp_case), "--preprocess-only", "--delete"],
                        cwd=REPO_ROOT,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,
                        text=True,
                    )
                    if clean.returncode != 0:
                        self.fail(f"cleansim failed for case {case_source.name}:\n{clean.stdout}")

                    env = dict(os.environ)
                    env.setdefault("PREPROC_NCPU", "8")
                    result = subprocess.run(
                        [sys.executable, str(WRITE_INPUTS), str(temp_case)],
                        cwd=REPO_ROOT,
                        env=env,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,
                        text=True,
                    )
                    if result.returncode != 0:
                        self.fail(f"Python preprocessing failed for case {case_source.name}:\n{result.stdout}")

                    mismatches = []
                    for relpath in outputs:
                        reference = case_source / relpath
                        regenerated = temp_case / relpath
                        if not reference.exists():
                            mismatches.append(f"{relpath}: missing committed reference output")
                            continue
                        if not regenerated.exists():
                            mismatches.append(f"{relpath}: missing regenerated output")
                            continue

                        ref_data = self._load_numeric_table(reference)
                        gen_data = self._load_numeric_table(regenerated)
                        if relpath.startswith("netsw.inp."):
                            # The MATLAB reference predates uDALES #445, which made
                            # the reflections converge instead of stopping at 1 % per
                            # bounce. Compare MATLAB with the former algorithm on the
                            # regenerated inputs, and the new netsw with the exact
                            # solution within the common criterion.
                            from udprep import _radiation_compute as rc

                            sdir, dsky, vf, svf, albedo = _shortwave_inputs(temp_case, case_source.name)
                            gen_data = _legacy_net_shortwave(sdir, dsky, vf, svf, albedo).reshape(ref_data.shape)
                            regenerated_netsw = self._load_numeric_table(regenerated).ravel()
                            n = len(svf)
                            kdown = np.linalg.solve(
                                np.eye(n) - vf.toarray() * albedo[None, :], sdir + dsky * svf
                            )
                            tol = (1.0 - albedo) * (rc.RAD_ATOL + rc.RAD_RTOL * kdown) + 0.01  # Sdir.txt is f8.2
                            err = np.abs(regenerated_netsw - (1.0 - albedo) * kdown)
                            if np.any(err > tol):
                                mismatches.append(
                                    f"{relpath}: regenerated netsw differs from the exact solution "
                                    f"by up to {err.max():.4g} W/m2 (facet {int(err.argmax())})"
                                )
                        if ref_data.shape != gen_data.shape:
                            mismatches.append(
                                f"{relpath}: shape mismatch reference {ref_data.shape} vs regenerated {gen_data.shape}"
                            )
                            continue
                        try:
                            np.testing.assert_allclose(
                                gen_data,
                                ref_data,
                                rtol=0.0,
                                atol=_atol_for_output(relpath),
                            )
                        except AssertionError as exc:
                            mismatches.append(f"{relpath}: {exc}")

                    if mismatches:
                        self.fail(
                            f"Preprocessing comparison failed for case {case_source.name}:\n"
                            + "\n".join(mismatches)
                        )


if __name__ == "__main__":
    unittest.main()
