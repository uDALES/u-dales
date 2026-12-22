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
| `hx1_gnu.sh`, `hx1_gnu_pbs.sh`, `hx1_intel.sh` | `--env-script` files: modules for the GNU / Intel family (Intel: module purge + the `tools/build_executable.sh hx1` set; GNU: the login set + CMake, or, for a PBS job without the login defaults, the same stack loaded explicitly) |
| `test_roundtrip.py` | permanent: every committed case, REF text -> converter -> NetCDF, equal to the legacy parse and to the committed files (`netcdf_inputs_roundtrip`) |
| `run_ci.sh` | CI entry of the temporary bit-for-bit suite (`netcdf_inputs_bitwise`) |
| `run_dump_all.py` | the input-dump test on every runnable case (campaign sweep) |
| `campaign.sh`, `hx1_campaign.pbs` | one configuration of the HX1 campaign; the PBS job running all three (below) |
| `test_harness.py` | unit tests of the harness (no solver run) |
| `test_input_dump.py`, `test_input_dump_profiles.py` | dump tests of the solver's own input arrays (below) |
| `fixtures/timedep_300/` | overlay on `tests/cases/300` (exported at REF): `namoptions.300` + hand-written `timedepsurf/nudge/lw.inp.300` |
| `fixtures/force_300/` | overlay on `tests/cases/300`: `lscale.inp.300` with a different value in every row of all nine columns (the committed cases have all-zero forcing) |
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
`examples/102` is the warm-start case: its `warmstart_files/*` are copied into the run directory of both
sides (`STAGE` in `run_bitwise.py`, `CaseRun.stage_dir`) and the run is 2x2, 3 steps of dt=1, field and
statistics dumps off; `lper2inout` is then `--cases examples/102 --extra RUN.lper2inout=.true.`.
`--lstratstart` runs REF on each case from a cold start for 5 steps (`make_stratstart`), stages the
resulting `initd*`/`inits*` files on both sides and runs the pair with `RUN.lstratstart=.true.` and
`RUN.startfile=initdNNNNNNNN_xxx_xxx.<case>`: `--cases 300 --lstratstart`. The generic short-run
overrides also set `OUTPUT.ltdump=.false.`.
Automatic overrides of committed cases that are not runnable as is (`CASE_DEFAULTS`, `run_bitwise.py`): `tests/cases/525`
has `BCxm = 3` (driver inflow, which forces `idriver = 2`) and no driver files, runmode 1005 (the MPI-operator self test)
and long statistics intervals, so it runs with `DRIVER.idriver=0`, `BC.BCxm=1`, `RUN.runmode=1`,
`OUTPUT.lxytdump/ltdump=.false.`, `TREES.ltreedump=.false.`; `tests/cases/101` (runmode 1004, `tstatsdump` 10) with
`RUN.runmode=1`, `OUTPUT.lxytdump=.false.`; `examples/101` with `OUTPUT.lxytdump=.false.`; 064 with 2x2 ranks, 6 steps,
`lxytdump=.false.`. **`526-mode2`** is case 526 with `TREES.itree_mode=2`: both committed vegetation cases use
mode 99, where `sveg` is never used, so this is the case that reads and applies the absorbed shortwave from
`veg_forcing.nc.inp`.

Unit tests: `env -u PYTHONPATH tools/python/.venv/bin/python -m unittest discover -s tests/integration/netcdf_inputs -p 'test_*.py'`.

## `keep_text`

`run_pair(..., keep_text=False)` (the default, and `--no-keep-text` is the CLI default) runs the converter with
`--remove-text`: the converted in-scope text is deleted so the solver runs on NetCDF only. The harness then
asserts that the rev.-4 files exist (`udales.nc.inp.<expnr>` and `udales_forcing.nc.inp.<expnr>` always, `veg`
and `veg_forcing` when the vegetation text existed), that no in-scope text (prof, lscale, scalar, timedepsurf,
timedepnudge, veg*, sveg, solid_*, fluid_boundary_*, facet_sections_*) remains, that the out-of-scope text
(`timedepsw`, `timedeplw`, `timedepsveg`) is still there, and prints the converter's stderr. `keep_text=True`
(`--keep-text`) keeps the text. When the HEAD-side executable is the REF solver (self-test) `keep_text` is
forced to True (REF reads text). Every non-facet input is read from NetCDF since Task 10; a stale text copy is
ignored. `--row-check` also runs with `keep_text=False`. `--row-check` on `timedep_300` covers the nudge rows only; the surf rows are proven live by `timedep_064` (sw and lw too).

## Dump tests

`test_input_dump.py` (runmode `TEST_DUMP_INPUTS` = 1008) converts a copy of a case (text kept), runs the
solver at 1 rank, and compares every array the solver dumped (`inputdump.<expnr>.nc`: what the solver
holds after start-up, never a re-read) with `np.array_equal` against the `udbase_inputs.legacy` parse of
the REF text. It is skipped unless a solver is given:

| variable | meaning |
|---|---|
| `UDALES_EXE` | path of a built solver executable (required, else the tests skip) |
| `UDALES_MPIEXEC` | launcher, default `mpiexec` |
| `UDALES_ENV_SCRIPT` | optional script sourced before the run (modules), e.g. `hx1_gnu.sh` |

Task 10 adds the time-dependent inputs (`timeflux`, `bctfxmt`, `bctfxpt`, `bctfymt`, `bctfypt`, `bctfzt`,
`timenudge`, `thlproft`, `qtproft`, `uproft`, `vproft`, compared with the legacy parse of the fixtures'
text) and `test_timedep_length_one_is_constant`: a `time_surf`/`time_nudge` series of length 1 must be applied
as a constant (the dump holds `bctfxm .. bctfz` and `thlprof` etc. after the first `timedep` call; REF's
interpolation loop never applied a single row, so there they stay at their defaults).

`test_input_dump_profiles.py` reuses it with rewritten text, because the committed data cannot show a
wrong profile or scalar value (profiles are constant in z, `scalar.inp.101` is all zeros): five profile
columns, tke and sv that differ in every row and column, distinct forcing, and an `nsv = 2` variant of
`examples/101`.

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

## CI suites and the HX1 campaign

`tests/test_suites.yml`: `netcdf_inputs_dump` (permanent; `supported` and `supported-macos`),
`netcdf_inputs_roundtrip` (permanent; in `python-library`), `netcdf_inputs_bitwise` (temporary; `supported`
only, because REF is built from master-era CMake files that the macOS runner rejects, see the findFFTW
note in `.github/workflows/ci.yml`; it runs `run_ci.sh` with the CI compiler: tests/cases/300 and
timedep_300 on 1x1, tests/cases/101, 064, 526 on 2x2, 5 steps).

Campaign (every runnable case = `--list-cases`, i.e. everything under `examples/` and `tests/cases/`
except `examples/024` and `tests/cases/100`, plus `timedep_300`, `timedep_064`, `force_300`, `526-mode2`, and
`tests/cases/300 --lstratstart`; `examples/102` is the warm start): `hx1_campaign.pbs` runs `campaign.sh` for
GNU debug, Intel debug and Intel release at once on one CPU node and records the hostname and the seconds
per case. `tests/cases/100` cannot start at REF either (its namoptions has `nfaclyrs` in `&WALLS`) and
`examples/024` is 1024^3 on 1024 ranks. Run the pieces on the login node at most with 4 ranks.

Intel parse caveat (Task 6 review): ifort 2023 `-r8` can parse a token with more than 17 significant
digits and an exponent 1 ulp from the correctly rounded value. At REF, no in-scope text file of any
committed case (192 files incl. the fixtures) has such a token (the longest mantissa among exponent
tokens has 10 digits), so every case must be byte-identical on Intel as on GNU.
