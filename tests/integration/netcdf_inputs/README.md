# NetCDF inputs (issue #437): pinned-reference bit-for-bit harness

Proves that moving the non-facet text inputs to NetCDF-4 changes no result. It runs

- **REF**: the solver built from `git archive REF_COMMIT` (`2a43b168`, the last master commit with text inputs) on the case's text, and
- **HEAD**: the solver built from a copy of the **current worktree** (tracked and untracked-but-not-ignored
  files under `src/`, `cmake/`, `CMakeLists.txt`, including uncommitted edits, so developers can test before
  committing; the run log records the HEAD sha and a dirty flag) on the same case after `bin/ud_inp2nc`,

with identical namelist overrides on both sides (`ladaptive=.false.`, fixed `dtmax`,
`runtime = nsteps*dt`, `trestart = (nsteps-1)*dt`, `nprocx/nprocy`, case extras), and compares
every restart file (`init*`, `prof_restart.*`) byte for byte. The pass rule (PI) is
**debug builds byte-identical**; Intel release byte-identical expected, else relative L-inf <= 1e-13 is accepted
only when the debug pair is byte-identical (AGENTS.md validation ladder, item 5).

This is a **temporary** suite: a solver frozen at REF diverges legitimately at the first
results-changing PR, so it is removed after the NetCDF-input PR merges.

## Files

| file | role |
|---|---|
| `ref.py` | `REF_COMMIT`, source trees (`prepare_tree`), FFT-plan patch, `build_solver` / `build_ref_solver`, `export_ref_case` (`git archive`, `unittest.SkipTest` on a shallow clone) |
| `bitwise.py` | `CaseRun`, `run_pair`, `compare`, `rel_diff`/`diff_stats`, conversion checks |
| `rowcheck.py` | per-row perturbations of the timedep fixtures (`--row-check`) |
| `run_bitwise.py` | CLI for the HX1 campaign |
| `hx1_gnu.sh`, `hx1_intel.sh` | `--env-script` files: modules for the GNU / Intel family (Intel: module purge + the `tools/build_executable.sh hx1` set) |
| `test_harness.py` | unit tests of the harness (no solver run) |
| `fixtures/timedep_300/` | overlay on `tests/cases/300` (exported at REF): `namoptions.300` + hand-written `timedepsurf/nudge/lw.inp.300` |
| `fixtures/timedep_064/` | overlay on `tests/cases/064`: `namoptions.064` + `timedepsurf/lw/sw.inp.064` |

Nothing is written inside the repository, and the repository's `build/*` is never used: both source
trees, the builds (cached by commit/tree hash, build type, hash of the sorted cmake arguments, FFT plan
and the compiler read from the build's CMake cache with its version banner) and all run directories
live under `--workdir` (default `$TMPDIR/udales-bitwise`; a workdir inside the repository is refused).

## FFT plans: why the builds are ESTIMATE builds

The pressure solver plans its transforms with `FFTW_MEASURE` (`src/modpois.f90`, `2decomp-fft/src/fft_fftw3.f90`).
FFTW times candidate algorithms when planning, so the plan chosen, and with it the rounding of the result,
varies from run to run: a 64-point case (064) differs at ~1e-13 even REF against REF. A byte comparison
needs a deterministic planner, so by default (`--fft-plan estimate`) **both** copies are built with
`s/FFTW_MEASURE/FFTW_ESTIMATE/g` applied to those two files. The replacement counts (10 and 1 today) are
asserted on both trees and the build fails loudly otherwise. These ESTIMATE builds exist only for the
comparison (they are never installed and not used for production runs); with ESTIMATE, REF vs REF is
byte-reproducible on GNU and Intel at 1 and 4 ranks. `--fft-plan measure` builds the unpatched code
(only cases such as 300 reproduce there). The harness also fails when `git diff REF_COMMIT --
src/modpois.f90 2decomp-fft` is non-empty (the patch and the comparison assume the FFT code is unchanged;
`--allow-fft-diff` overrides; the diff is logged to `<workdir>/fft_diff.txt`). `--diagnose-noise` re-runs
REF against REF after a difference and reports whether REF reproduces itself.

## Usage

```bash
# GNU (CI's compiler family): login modules without purge + CMake (hx1_gnu.sh)
env -u PYTHONPATH tools/python/.venv/bin/python tests/integration/netcdf_inputs/run_bitwise.py \
    --compiler gnu --env-script tests/integration/netcdf_inputs/hx1_gnu.sh --build-type debug \
    --cases 300 timedep_300 064 timedep_064 --workdir ~/tmp/bitwise

# Intel (the venv python keeps its own environment; only cmake/make/mpiexec see the Intel modules)
... run_bitwise.py --compiler intel --env-script tests/integration/netcdf_inputs/hx1_intel.sh --build-type debug ...

# any committed case at REF, with its own decomposition
... run_bitwise.py --cases examples/001 --nprocx 2 --nprocy 2 --nsteps 6 --dt 0.25
```

`--cases` takes `300`, `064`, ... (`tests/cases/NNN` at REF), a fixture name, or a repository-relative
case directory. `--extra GROUP.key=value` overrides on both sides; `--perturb-new` on the HEAD side only;
`--self-test ref` runs REF on both sides; `--row-check` perturbs every fixture row in turn (below).
Exit status: 0 identical, 1 a difference (or a dead fixture row), 2 a build or run failed; the worst
code over the cases wins. Every case runs inside its own try, so one failure does not abort the campaign.
`tests/cases/525` is run with `idriver=0` automatically (no driver files); 064 with 2x2 ranks, 6 steps,
`lxytdump=.false.`.

Unit tests: `env -u PYTHONPATH tools/python/.venv/bin/python -m unittest discover -s tests/integration/netcdf_inputs -p 'test_*.py'`.

## `keep_text`

`run_pair(..., keep_text=True)` runs the converter without `--remove-text`; `False` deletes the
converted in-scope text so the solver must read NetCDF; the harness then asserts that
`udales.nc.inp.<expnr>` exists and that no in-scope text (prof, lscale, scalar, timedep*, veg*, solid_*,
fluid_boundary_*, facet_sections_*) remains, and prints the converter's stderr. When the HEAD-side
executable is the REF solver (self-test) `keep_text` is forced to True. The CLI default is `--keep-text`
**until Task 10 lands** (until then the solver reads text); **`keep_text=False` becomes the default once
Task 10 lands**, and the harness is then only meaningful with it.

## Fixture design

Every time row must matter: a row that cannot change the result would let a wrong read of it pass.
The interpolation reads a series between the two rows around the current time, so the times are
non-uniform and chosen so that each row is the bracket of some update and the last compared time lies
strictly inside the last interval.

`timedep_300` (16x16x32, no walls; 8 steps of dt=0.5, restart at 3.5 s, 1 rank): `ltimedepnudge` with
`lnudge` (`tnudge = 5`, top 8 levels) is live: rows at 0, 1.2, 2.4, 4.0 s with smooth ramps (u 1.0 -> 1.3,
thl 288 -> 288.6 at the top). `ltimedepsurf` and `ltimedeplw` are read and interpolated but have nothing to
act on without facets (they only test that the files read).

`timedep_064` (tests/cases/064: 64^3, 140 facets, lEB; 2x2 ranks, 6 steps of dt=0.25, restart at 1.25 s):
`ltimedepsurf` (`iwalltemp=1`: the prescribed fluxes drive the wall heat flux), `ltimedeplw`, `ltimedepsw`,
`dtEB = 0.5`. The energy balance runs at 0.5 s and 1.0 s (`tnextEB = NINT(timee+dtEB)`), and `timedeplw/sw`
only interpolate then; rows at 0, 0.7, 0.8, 1.3 s make the first update use rows 1-2 and the second rows 3-4,
while the surface fluxes (every step) use all of them. `timedepsw.inp.064` is `netsw.inp.064` scaled by
1.0/1.1/1.2/1.3. `lxytdump` and `lrandomize` are off.

`--row-check` verifies it: for each series and each row (each column of `timedepsw`) the HEAD side's text
is perturbed in turn and the restart files must differ from the unperturbed REF run.
