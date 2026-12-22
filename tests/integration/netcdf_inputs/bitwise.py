"""Run a case with two solvers and compare their restart files byte for byte.

``run_pair`` runs the pinned reference solver (REF) on the case's text inputs and the
solver under test (HEAD) on the same case after ``bin/ud_inp2nc``; both sides get the
same namelist overrides. It returns the names of the restart files that differ.
"""

from __future__ import annotations

import filecmp
import re
import shutil
import struct
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional

import f90nml
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "python"))
from ref import REPO_ROOT, env_cmd, export_ref_case  # noqa: E402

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
    stage_dir: str = ""          # directory whose files (restart files) are copied into the run dir
                                 # of BOTH sides, after the overlay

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
    text = path.read_text()
    if not text.endswith("\n"):       # f90nml cannot find the end of a last group closed by "/" at EOF
        path.write_text(text + "\n")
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
    if run.stage_dir:
        for f in Path(run.stage_dir).iterdir():
            if f.is_file():
                shutil.copy2(f, dest / f.name)
    return dest


def make_stratstart(run: CaseRun, ref_exe: Path, workdir: Path, mpiexec: str,
                    env_script: Optional[Path] = None, nsteps: int = 5) -> str:
    """Prepare an lstratstart run of ``run``: run REF on the case's text from a cold start for
    ``nsteps`` steps, keep its restart files in ``workdir/<case>-restart`` and set ``stage_dir``
    (both sides get the files), ``RUN.lstratstart`` and ``RUN.startfile`` on ``run``.
    Returns the start file name."""
    workdir = Path(workdir)
    first = CaseRun(case=run.case, source=run.source, nprocx=run.nprocx, nprocy=run.nprocy,
                    nsteps=nsteps, dt=run.dt, extra=run.extra, case_rel=run.case_rel,
                    overlay=run.overlay)
    d = stage_case(first, workdir / f"{run.case}-start")
    patch_namoptions(d / f"namoptions.{run.case}", overrides(first))
    run_solver(ref_exe, d, run.case, run.nprocs, mpiexec, env_script=env_script)
    stage = workdir / f"{run.case}-restart"
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    initd = sorted(p for p in d.glob(f"initd*.{run.case}") if p.is_file())
    if not initd:
        raise RuntimeError(f"the cold start of {run.case} wrote no initd file in {d}")
    last = max(re.match(r"initd(\d+)_", p.name).group(1) for p in initd)
    for p in d.glob(f"init[ds]{last}_*"):
        shutil.copy2(p, stage / p.name)
    startfile = re.sub(r"_\d+_\d+(\.\w+)$", r"_xxx_xxx\1", f"initd{last}_000_000.{run.case}")
    run.stage_dir = str(stage)
    run.extra.setdefault("RUN", {}).update({"lstratstart": True, "startfile": startfile})
    return startfile


# In-scope text inputs (converted by ud_inp2nc): after a conversion that removes text none may remain.
# (rev. 4: timedepsw/timedeplw/timedepsveg stay text, they belong to the SEB, #313)
IN_SCOPE_TEXT = ("prof.inp.*", "lscale.inp.*", "scalar.inp.*", "timedepsurf.inp.*", "timedepnudge.inp.*",
                 "veg.inp.*", "veg_params.inp.*", "sveg.inp.*", "solid_?.txt", "fluid_boundary_?.txt",
                 "facet_sections_?.txt")
# text that the converter never converts or removes and that the solver still reads
OUT_OF_SCOPE_TEXT = ("timedepsw.inp.*", "timedeplw.inp.*", "timedepsveg.inp.*")


def remaining_text(case_dir: Path) -> List[str]:
    return sorted({p.name for g in IN_SCOPE_TEXT for p in Path(case_dir).glob(g)})


def convert_case(case_dir: Path, keep_text: bool, case: Optional[str] = None) -> None:
    """The B side: ``bin/ud_inp2nc`` (deleting the converted in-scope text unless keep_text).

    The converter's stderr is printed. With ``keep_text=False`` it is asserted that the rev.-4 file
    set exists (``udales`` and ``udales_forcing`` always; ``veg`` and ``veg_forcing`` when the
    vegetation text existed), no in-scope text is left, and the out-of-scope text (timedepsw,
    timedeplw, timedepsveg) is still there.
    """
    cd = Path(case_dir)
    before_veg = bool(list(cd.glob("veg.inp.*")))
    before_sveg = bool(list(cd.glob("sveg.inp.*")))
    before_keep = sorted({p.name for g in OUT_OF_SCOPE_TEXT for p in cd.glob(g)})
    cmd = [sys.executable, str(REPO_ROOT / "bin" / "ud_inp2nc"), "--force"]
    if not keep_text:
        cmd.append("--remove-text")
    cmd.append(str(case_dir))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.stderr.strip():
        print(f"  ud_inp2nc stderr ({Path(case_dir).name}):\n    " + r.stderr.strip().replace("\n", "\n    "))
    if r.returncode != 0:
        raise RuntimeError(f"ud_inp2nc failed ({r.returncode}) on {case_dir}:\n{r.stdout}{r.stderr}")
    if not keep_text:
        want = ["udales", "udales_forcing"] + (["veg"] if before_veg else []) + (["veg_forcing"] if before_sveg else [])
        for stem in (want if case else []):
            nc = cd / f"{stem}.nc.inp.{case}"
            if not nc.is_file():
                raise RuntimeError(f"keep_text=False but {nc.name} was not written in {case_dir}")
        gone = [n for n in before_keep if not (cd / n).is_file()]
        if gone:
            raise RuntimeError(f"the converter removed out-of-scope text in {case_dir}: {gone}")
        left = remaining_text(case_dir)
        if case and f"scalar.inp.{case}" in left:
            # nsv = 0: the solver never reads scalar.inp and the converter ignores it (warning), so it
            # stays (examples/950 at REF still carries one)
            from udbase_inputs.legacy import load_case_config
            if load_case_config(case_dir, case).nsv == 0:
                left.remove(f"scalar.inp.{case}")
        if left:
            raise RuntimeError(f"keep_text=False but in-scope text remains in {case_dir}: {left}")


def run_solver(exe: Path, case_dir: Path, case: str, nprocs: int, mpiexec: str,
               timeout: int = 1800, env_script: Optional[Path] = None) -> List[Path]:
    """Run ``mpiexec -n N exe namoptions.<case>`` in ``case_dir``; return the restart files.

    Raises with the log tail when the run fails or writes no restart file.
    """
    cmd = [*mpiexec.split(), "-n", str(nprocs), str(exe), f"namoptions.{case}"]
    log = case_dir / "run.log"
    with open(log, "w") as lg:
        r = subprocess.run(env_cmd(cmd, env_script), cwd=str(case_dir), stdout=lg, stderr=subprocess.STDOUT,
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
    return {k: v[0] for k, v in diff_stats(dir_a, dir_b).items()}


def diff_stats(dir_a: Path, dir_b: Path) -> Dict[str, tuple]:
    """``{file: (max relative L-inf, max absolute)}`` for files present on both sides."""
    out: Dict[str, tuple] = {}
    for fa in restart_files(dir_a):
        fb = Path(dir_b) / fa.name
        if not fb.is_file():
            continue
        rel = ab = 0.0
        for ra, rb in zip(_records(fa), _records(fb)):
            if len(ra) != len(rb) or len(ra) % 8 or len(ra) < 16:
                continue
            xa, xb = np.frombuffer(ra, "<f8"), np.frombuffer(rb, "<f8")
            d = float(np.max(np.abs(xa - xb)))
            ab = max(ab, d)
            rel = max(rel, d / max(float(np.max(np.abs(xa))), 1e-300))
        out[fa.name] = (rel, ab)
    return out


def pair_dirs(run: CaseRun, workdir: Path):
    """The two run directories run_pair uses (REF side, new side)."""
    return Path(workdir) / f"{run.case}-ref", Path(workdir) / f"{run.case}-new"


def run_pair(run: CaseRun, ref_exe: Path, new_exe: Path, workdir: Path, mpiexec: str,
             keep_text: bool = False, perturb_new: Optional[Dict[str, Dict[str, object]]] = None,
             env_script: Optional[Path] = None,
             mutate_new: Optional[Callable[[Path], None]] = None,
             ref_dir: Optional[Path] = None) -> List[str]:
    """Run REF on text and HEAD on the converted case; return the differing restart files.

    ``keep_text=False`` (the default: every in-scope input is read from NetCDF now) deletes the
    converted in-scope text on the B side, so the solver must read NetCDF; ``True`` keeps it. When the
    B-side executable *is* the REF solver, ``keep_text`` is forced to True (REF reads text).
    ``perturb_new`` patches the namelist, ``mutate_new(case_dir)`` the input text, of the B side
    only (self-tests); the mutation happens before conversion.
    """
    workdir = Path(workdir)
    if Path(new_exe).resolve() == Path(ref_exe).resolve():
        keep_text = True
    a, b = pair_dirs(run, workdir)
    patch = overrides(run)
    if ref_dir is None:        # else: a finished REF run to compare against (row check)
        a = stage_case(run, a)
        patch_namoptions(a / f"namoptions.{run.case}", patch)
    b = stage_case(run, b)
    patch_namoptions(b / f"namoptions.{run.case}", patch)
    if perturb_new:
        patch_namoptions(b / f"namoptions.{run.case}", perturb_new)
    if mutate_new:
        mutate_new(b)
    convert_case(b, keep_text, run.case)
    if ref_dir is None:
        run_solver(ref_exe, a, run.case, run.nprocs, mpiexec, env_script=env_script)
    run_solver(new_exe, b, run.case, run.nprocs, mpiexec, env_script=env_script)
    return compare(ref_dir if ref_dir is not None else a, b)
