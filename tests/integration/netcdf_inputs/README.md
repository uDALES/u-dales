# NetCDF inputs (issue #437): pinned-reference bit-for-bit harness

Proves that moving the non-facet text inputs to NetCDF-4 changes no result. It runs

- **REF**: the solver built at `REF_COMMIT` (`2a43b168`, the last master commit with text inputs) on the case's text, and
- **HEAD**: the solver under test on the same case after `bin/ud_inp2nc`,

with identical namelist overrides on both sides (`ladaptive=.false.`, fixed `dtmax`,
`runtime = nsteps*dt`, `trestart = (nsteps-1)*dt`, `nprocx/nprocy`, case extras), and compares
every restart file (`init*`, `prof_restart.*`) byte for byte.

This is a **temporary** suite: a solver frozen at REF diverges legitimately at the first
results-changing PR, so it is removed after the NetCDF-input PR merges.

## Files

| file | role |
|---|---|
| `ref.py` | `REF_COMMIT`, `export_ref_case` (`git archive`, `unittest.SkipTest` on a shallow clone), `build_ref_solver` (detached `git worktree` under a caller-given workdir, removed after the build; build cached by commit, build type and compiler id) |
| `bitwise.py` | `CaseRun`, `run_pair`, `compare`, `rel_diff` |
| `run_bitwise.py` | CLI for the HX1 campaign |
| `test_harness.py` | unit tests of the harness (no solver run) |
| `fixtures/timedep_300/` | `tests/cases/300` + hand-written `timedepsurf/nudge/lw.inp.300` |
| `fixtures/timedep_064/` | overlay on `tests/cases/064` (exported at REF): `namoptions.064` + `timedepsurf/lw/sw.inp.064` |

Nothing is written inside the repository: the REF worktree and builds, and all run directories,
live under `--workdir` (default `$TMPDIR/udales-bitwise`; a workdir inside the repository is refused).

## Usage

```bash
# GNU (CI's family): login module set, WITHOUT module purge, plus CMake
module load CMake/3.24.3-GCCcore-11.3.0
env -u PYTHONPATH tools/python/.venv/bin/python tests/integration/netcdf_inputs/run_bitwise.py \
    --compiler gnu --build-type debug --cases 300 timedep_300 timedep_064 --workdir ~/tmp/bitwise

# Intel: module purge, the modules of tools/build_executable.sh hx1, then
#   ... run_bitwise.py --compiler intel --build-type debug ...
# (HEAD builds are read from build/{debug,release,gnu-debug,gnu-release}/u-dales)

# any committed case at REF, with its own decomposition
... run_bitwise.py --cases examples/001 --nprocx 2 --nprocy 2 --nsteps 6 --dt 0.25
```

`--cases` takes `300`, `064`, ... (`tests/cases/NNN` at REF), a fixture name, or a repository-relative
case directory. `--extra GROUP.key=value` overrides on both sides; `--perturb-new` on the HEAD side only;
`--self-test ref` runs REF on both sides. Exit status: 0 identical, 1 differ, 2 a run failed,
3 differ on a case where REF does not reproduce itself (below). `tests/cases/525` is run with
`idriver=0` automatically (no driver files).

Run the unit tests with
`env -u PYTHONPATH tools/python/.venv/bin/python -m unittest discover -s tests/integration/netcdf_inputs -p 'test_*.py'`.

## `keep_text`

`run_pair(..., keep_text=True)` runs the converter without `--remove-text`; `False` deletes the
converted in-scope text so the solver must read NetCDF. The CLI default is `--keep-text` **until
Task 10 lands** (until then the solver reads text); **`keep_text=False` becomes the default once
Task 10 lands**, and the harness is then only meaningful with it.

## Pass rule

- Debug builds: **byte-identical** restart files.
- Intel release: byte-identical expected; if not, relative L-inf <= 1e-13 is accepted only when the
  debug pair is byte-identical (AGENTS.md validation ladder, item 5).
- **Noisy cases.** The solver's pressure transforms use `FFTW_MEASURE` (`src/modpois.f90`,
  `2decomp-fft`): the plan chosen depends on timings, so a case whose transform sizes have close
  alternatives (e.g. 064, 64 points) is not reproducible even REF against REF
  (relative ~1e-13 in the fields after a few steps). On 300 (16x16x32) it is reproducible.
  The CLI therefore re-runs REF against REF whenever REF and HEAD differ and reports a `NOISY CASE`.
  On such cases the byte gate does not apply to `initd*`; use (a) `initf*` and `prof_restart.*`,
  which stay byte-identical, (b) the relative difference against the REF-REF noise floor.
  A real input-read error moves `initf`/`initd` by orders of magnitude more (see the fixture
  perturbation checks in the Task 5 report).

## Fixture design

`timedep_300` (16x16x32, no walls; 8 steps of dt=0.5, 1 rank): `ltimedepnudge` with `lnudge`
(`tnudge = 5`, top 8 levels) is *live*: four time rows 0, 2, 4, 6 s span the 4 s run and
the profiles ramp smoothly (u 1.0 -> 1.3, thl 288 -> 288.6 at the top, qt 0), so a wrong read
or wrong interpolation changes `initd`. `ltimedepsurf` and `ltimedeplw` are read and
interpolated but have nothing to act on without facets, so they only test that the file reads.

`timedep_064` (tests/cases/064: 64^3, 140 facets, lEB; 2x2 ranks, 6 steps of dt=0.25): `ltimedepsurf`
(`iwalltemp=1`, so the prescribed fluxes drive the wall heat flux), `ltimedeplw`, `ltimedepsw`, with
`dtEB = 0.5`; four rows 0, 1, 2, 3 s so the run (1.5 s) interpolates inside the second interval.
`timedepsw.inp.064` is `netsw.inp.064` scaled by 1.0/1.1/1.2/1.3. `lxytdump` is off (the run is
shorter than the statistics interval) and `lrandomize` is off.
