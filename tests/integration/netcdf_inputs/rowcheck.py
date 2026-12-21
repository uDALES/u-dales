"""Row check of the timedep fixtures: every time row of every series must matter.

For each series and each row (column for ``timedepsw``) of a fixture, the HEAD side's input text
is perturbed (values scaled by 1.5 and shifted) before conversion; the compared restart files
must then differ from the unperturbed REF run. A row that cannot change the result would let a
wrong read of it go unnoticed, so the fixture times are chosen such that none is dead.
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Dict, List, Tuple

from bitwise import CaseRun, run_pair, run_solver, stage_case, overrides, patch_namoptions, pair_dirs

Mutation = Tuple[str, Callable[[Path], None]]


def _scale(token: str) -> str:
    return "%.6f" % (float(token) * 1.5 + 0.01)


def _rewrite(path: Path, fn: Callable[[List[str]], List[str]]) -> None:
    path.write_text("\n".join(fn(path.read_text().splitlines())) + "\n")


def _data_rows(lines: List[str], header: int) -> List[int]:
    return [i for i, l in enumerate(lines) if i >= header and l.strip() and not l.startswith("#")]


def scale_table_row(path: Path, row: int, cols: List[int], header: int = 2) -> None:
    """timedepsurf / timedeplw: scale ``cols`` of data row ``row`` (0-based)."""
    def fn(lines):
        i = _data_rows(lines, header)[row]
        p = lines[i].split()
        for c in cols:
            p[c] = _scale(p[c])
        lines[i] = " ".join(p)
        return lines
    _rewrite(path, fn)


def scale_nudge_block(path: Path, block: int, cols: List[int]) -> None:
    """timedepnudge: scale ``cols`` of every level of time block ``block`` (0-based)."""
    def fn(lines):
        marks = [i for i, l in enumerate(lines) if l.startswith("# ") and l[2:].strip()[:1].isdigit()]
        end = marks[block + 1] if block + 1 < len(marks) else len(lines)
        for i in range(marks[block] + 1, end):
            p = lines[i].split()
            if len(p) >= 5 and not lines[i].startswith("#"):
                for c in cols:
                    p[c] = _scale(p[c])
                lines[i] = " ".join(p)
        return lines
    _rewrite(path, fn)


def scale_sw_column(path: Path, col: int) -> None:
    """timedepsw: scale time column ``col`` (0-based) of every facet row."""
    def fn(lines):
        for i in range(2, len(lines)):
            if lines[i].strip():
                p = lines[i].split()
                p[col] = _scale(p[col])
                lines[i] = " ".join(p)
        return lines
    _rewrite(path, fn)


def mutations(fixture: str) -> List[Mutation]:
    """The per-row perturbations of a fixture (series without any effect there are omitted)."""
    out: List[Mutation] = []
    if fixture == "timedep_300":     # no walls: only the nudging profiles act
        for b in range(4):
            out.append((f"nudge row {b + 1}", lambda d, b=b: scale_nudge_block(
                d / "timedepnudge.inp.300", b, [1, 3, 4])))
    elif fixture == "timedep_064":
        for r in range(4):
            out.append((f"surf row {r + 1}", lambda d, r=r: scale_table_row(
                d / "timedepsurf.inp.064", r, [1, 2, 3, 4, 5])))
            out.append((f"lw row {r + 1}", lambda d, r=r: scale_table_row(
                d / "timedeplw.inp.064", r, [1])))
            out.append((f"sw column {r + 1}", lambda d, r=r: scale_sw_column(
                d / "timedepsw.inp.064", r)))
    return out


def run_row_check(run: CaseRun, fixture: str, ref_exe: Path, new_exe: Path, workdir: Path,
                  mpiexec: str, env_script=None) -> Dict[str, bool]:
    """``{label: restart changed}`` for every mutation; all must be True."""
    workdir = Path(workdir)
    base_dir = workdir / "base"
    a, _ = pair_dirs(run, base_dir)
    a = stage_case(run, a)
    patch_namoptions(a / f"namoptions.{run.case}", overrides(run))
    run_solver(ref_exe, a, run.case, run.nprocs, mpiexec, env_script=env_script)
    res: Dict[str, bool] = {}
    for label, mut in mutations(fixture):
        diff = run_pair(run, ref_exe, new_exe, workdir / label.replace(" ", "_"), mpiexec,
                        keep_text=False, env_script=env_script, mutate_new=mut, ref_dir=a)
        res[label] = bool(diff)
    return res
