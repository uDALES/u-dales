"""Run a case with two solvers and compare their restart files byte for byte.

``run_pair`` runs the pinned reference solver (REF) on the case's text inputs and the
solver under test (HEAD) on the same case after ``bin/ud_inp2nc``; both sides get the
same namelist overrides. It returns the names of the restart files that differ.
"""

from __future__ import annotations

import filecmp
import shutil
import struct
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import f90nml
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ref import REPO_ROOT, export_ref_case  # noqa: E402

RESTART_GLOBS = ("init*", "prof_restart.*")


@dataclass
class CaseRun:
    case: str                    # case id, e.g. "300": the namoptions.<case> to run
    source: str                  # "ref": export tests/cases|examples/<case> from git at REF
                                 # otherwise: path of a case directory (a fixture)
    nprocx: int = 1
    nprocy: int = 1
    nsteps: int = 8
    dt: float = 0.5
    extra: Dict[str, Dict[str, object]] = field(default_factory=dict)  # {group: {key: value}}
    case_rel: str = ""           # repository-relative case dir when source == "ref"
    overlay: str = ""            # directory whose files are copied over the staged case

    @property
    def nprocs(self) -> int:
        return self.nprocx * self.nprocy


def overrides(run: CaseRun) -> Dict[str, Dict[str, object]]:
    """The namelist patch applied to both sides."""
    patch: Dict[str, Dict[str, object]] = {"RUN": {
        "ladaptive": False, "dtmax": run.dt, "runtime": run.nsteps * run.dt,
        "trestart": (run.nsteps - 1) * run.dt,
        "nprocx": run.nprocx, "nprocy": run.nprocy}}
    for group, kv in run.extra.items():
        patch.setdefault(group.upper(), {}).update(kv)
    return patch


def patch_namoptions(path: Path, patch: Dict[str, Dict[str, object]]) -> None:
    """Apply ``patch`` to the namelist file. Existing keys are replaced where they stand;
    a key absent from an existing group is appended to it; a missing group is appended."""
    out = path.with_suffix(path.suffix + ".patched")
    f90nml.patch(str(path), patch, str(out))
    out.replace(path)


def stage_case(run: CaseRun, dest: Path) -> Path:
    """Copy the case into ``dest`` (fresh directory) and return it."""
    dest = Path(dest)
    if dest.exists():
        shutil.rmtree(dest)
    if run.source == "ref":
        tmp = dest.parent / (dest.name + ".export")
        if tmp.exists():
            shutil.rmtree(tmp)
        src = export_ref_case(run.case_rel, tmp)
        shutil.copytree(src, dest)
        shutil.rmtree(tmp)
    else:
        shutil.copytree(run.source, dest)
    if run.overlay:
        for f in Path(run.overlay).iterdir():
            if f.is_file() and f.name != "BASE":
                shutil.copy2(f, dest / f.name)
    return dest


def convert_case(case_dir: Path, keep_text: bool) -> None:
    """The B side: ``bin/ud_inp2nc`` (deleting the converted in-scope text unless keep_text)."""
    cmd = [sys.executable, str(REPO_ROOT / "bin" / "ud_inp2nc"), "--force"]
    if not keep_text:
        cmd.append("--remove-text")
    cmd.append(str(case_dir))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"ud_inp2nc failed ({r.returncode}) on {case_dir}:\n{r.stdout}{r.stderr}")


def run_solver(exe: Path, case_dir: Path, case: str, nprocs: int, mpiexec: str,
               timeout: int = 1800) -> List[Path]:
    """Run ``mpiexec -n N exe namoptions.<case>`` in ``case_dir``; return the restart files.

    Raises with the log tail when the run fails or writes no restart file.
    """
    cmd = [*mpiexec.split(), "-n", str(nprocs), str(exe), f"namoptions.{case}"]
    log = case_dir / "run.log"
    with open(log, "w") as lg:
        r = subprocess.run(cmd, cwd=str(case_dir), stdout=lg, stderr=subprocess.STDOUT,
                           timeout=timeout)
    tail = "\n".join(log.read_text(errors="replace").splitlines()[-25:])
    if r.returncode != 0:
        raise RuntimeError(f"{exe} failed ({r.returncode}) in {case_dir}:\n{tail}")
    files = restart_files(case_dir)
    if not files:
        raise RuntimeError(f"{exe} wrote no restart file in {case_dir}:\n{tail}")
    return files


def restart_files(case_dir: Path) -> List[Path]:
    out: List[Path] = []
    for g in RESTART_GLOBS:
        out += sorted(p for p in Path(case_dir).glob(g) if p.is_file())
    return out


def compare(dir_a: Path, dir_b: Path) -> List[str]:
    """Names of the restart files (init*, prof_restart.*) that differ byte for byte
    or exist on one side only."""
    names_a = {p.name for p in restart_files(dir_a)}
    names_b = {p.name for p in restart_files(dir_b)}
    diff = sorted(names_a ^ names_b)
    for n in sorted(names_a & names_b):
        if not filecmp.cmp(dir_a / n, dir_b / n, shallow=False):
            diff.append(n)
    return sorted(diff)


def _records(path: Path) -> List[bytes]:
    """Fortran unformatted sequential records (4-byte markers)."""
    raw = Path(path).read_bytes()
    out, o = [], 0
    while o + 4 <= len(raw):
        n = struct.unpack("<i", raw[o:o + 4])[0]
        out.append(raw[o + 4:o + 4 + n])
        o += 8 + n
    return out


def rel_diff(dir_a: Path, dir_b: Path) -> Dict[str, float]:
    """Relative L-inf difference of every restart file present on both sides (diagnostic
    only: the gate is byte equality). Records that are not float64 arrays are skipped."""
    out: Dict[str, float] = {}
    for fa in restart_files(dir_a):
        fb = Path(dir_b) / fa.name
        if not fb.is_file():
            continue
        worst = 0.0
        for ra, rb in zip(_records(fa), _records(fb)):
            if len(ra) != len(rb) or len(ra) % 8 or len(ra) < 16:
                continue
            xa, xb = np.frombuffer(ra, "<f8"), np.frombuffer(rb, "<f8")
            scale = max(float(np.max(np.abs(xa))), 1e-300)
            worst = max(worst, float(np.max(np.abs(xa - xb))) / scale)
        out[fa.name] = worst
    return out


def pair_dirs(run: CaseRun, workdir: Path):
    """The two run directories run_pair uses (REF side, new side)."""
    return Path(workdir) / f"{run.case}-ref", Path(workdir) / f"{run.case}-new"


def run_pair(run: CaseRun, ref_exe: Path, new_exe: Path, workdir: Path, mpiexec: str,
             keep_text: bool, perturb_new: Optional[Dict[str, Dict[str, object]]] = None
             ) -> List[str]:
    """Run REF on text and HEAD on the converted case; return the differing restart files.

    ``keep_text=False`` deletes the converted in-scope text on the B side (the solver must
    then read NetCDF); the default of callers becomes False once the solver reads NetCDF.
    ``perturb_new`` patches the namelist of the B side only (self-test).
    """
    workdir = Path(workdir)
    tag = f"{run.case}"
    a = stage_case(run, workdir / f"{tag}-ref")
    b = stage_case(run, workdir / f"{tag}-new")
    patch = overrides(run)
    patch_namoptions(a / f"namoptions.{run.case}", patch)
    patch_namoptions(b / f"namoptions.{run.case}", patch)
    if perturb_new:
        patch_namoptions(b / f"namoptions.{run.case}", perturb_new)
    convert_case(b, keep_text)
    run_solver(ref_exe, a, run.case, run.nprocs, mpiexec)
    run_solver(new_exe, b, run.case, run.nprocs, mpiexec)
    return compare(a, b)
