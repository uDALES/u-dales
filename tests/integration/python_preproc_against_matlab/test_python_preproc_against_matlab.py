import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "tools" / "python"))

from udbase_inputs.reader import CaseInputs  # noqa: E402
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


# outputs the NetCDF inputs replaced; they must come from udales.nc.inp, never from text
MOVED_TO_NETCDF = ("solid_", "fluid_boundary_", "facet_sections_", "prof.inp.", "lscale.inp.")


def _regenerated_table(case_dir: Path, relpath: str):
    """prof.inp / lscale.inp / the IBM point lists now live in the NetCDF inputs: rebuild the text table.

    Returns the ``(ktot, 6)`` prof table, the ``(ktot, 10)`` lscale table, or the solid /
    fluid_boundary ``(n, 3)`` and facet_sections ``(n, 4)`` tables of /ibm (same columns and
    row order as the committed text), or ``None`` for an output that is still a text file.
    """
    inputs = CaseInputs(case_dir, case_dir.name)
    for prefix, var in (("solid_", "solid"), ("fluid_boundary_", "boundary"),
                        ("facet_sections_", "sections")):
        if relpath.startswith(prefix):
            group = inputs.ibm(relpath[len(prefix):-len(".txt")])
            return None if group is None or var not in group else np.asarray(group[var], float)
    if relpath.startswith("prof.inp."):
        return inputs.prof()
    if relpath.startswith("lscale.inp."):
        return inputs.lscale()
    return None


def _atol_for_output(relpath: str) -> float:
    if relpath.startswith("facet_sections_"):
        # These text files are emitted with 4 decimal places for area and
        # distance, so cross-platform runs can legitimately differ in the last
        # printed digit after floating-point rounding.
        return 1.1e-4
    if relpath.startswith("netsw.inp."):
        return 2.0e-3
    return 1.0e-10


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
    """Compare Python preprocessing against the committed MATLAB-derived reference inputs.

    The reference is the committed text (facets, view factors, ...) or, for the inputs that moved
    to NetCDF (prof, lscale, IBM point lists), the committed ``udales.nc.inp`` / ``udales_forcing.nc.inp``.
    """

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
                        # the committed reference of a moved output is its NetCDF table
                        ref_nc = _regenerated_table(case_source, relpath)
                        if ref_nc is None and relpath.startswith(MOVED_TO_NETCDF):
                            mismatches.append(f"{relpath}: not in the committed NetCDF reference")
                            continue
                        if ref_nc is None and not reference.exists():
                            mismatches.append(f"{relpath}: missing committed reference output")
                            continue
                        gen_data = _regenerated_table(temp_case, relpath)
                        if gen_data is None and relpath.startswith(MOVED_TO_NETCDF):
                            # moved to NetCDF: text (or nothing) is not an acceptable regeneration
                            mismatches.append(f"{relpath}: not in udales.nc.inp")
                            continue
                        if gen_data is None:
                            if not regenerated.exists():
                                mismatches.append(f"{relpath}: missing regenerated output")
                                continue
                            gen_data = self._load_numeric_table(regenerated)
                        elif regenerated.exists():
                            mismatches.append(f"{relpath}: regenerated as text, expected NetCDF")
                            continue
                        ref_data = ref_nc if ref_nc is not None else self._load_numeric_table(reference)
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
