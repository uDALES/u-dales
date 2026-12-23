# Testing and CI

This page is a developer-facing guide to how uDALES is tested, how to run
those tests locally, and what continuous integration (CI) checks on a pull
request. For the full test philosophy, layer definitions, and manifest
schema, see [`tests/README.md`](https://github.com/uDALES/u-dales/blob/master/tests/README.md);
this page summarises the parts a contributor needs day to day.

## Test layout

Tests live in two places, split by what they validate rather than by
language:

- **`tests/`** — repo-level tests: solver/MPI-driven checks, case-fixture
  integration tests, and branch-to-branch regressions. Organised into
  `unit/`, `integration/`, `system/`, and `regression/` subdirectories, plus
  `cases/` for shared committed case fixtures (e.g. cases `100`, `101`,
  `525`, `526`).
- **`tools/python/tests/`** — unit tests for the Python package (`udbase`,
  `udgeom`, `udprep`, `udvis`, and related utilities), discovered by
  `unittest discover` on the `test_*.py` naming pattern.

Exploratory or plotting-heavy scripts that aren't stable automated tests
belong in `tools/python/examples/`, not either test tree. Directory location
alone doesn't decide what runs where or under what policy — that's
controlled by the manifest described below.

## Running tests locally

All curated test selections are dispatched through
[`tests/run_tests.py`](https://github.com/uDALES/u-dales/blob/master/tests/run_tests.py),
which reads groups from [`tests/test_suites.yml`](https://github.com/uDALES/u-dales/blob/master/tests/test_suites.yml).
Each suite in the manifest is tagged with a `class` (`supported` or
`experimental`), a `kind` (scope), a `component`, a `platform`, and a rough
`cost` tier; these are printed as the suite runs.

List the available selections by passing an invalid one (or reading the
manifest directly), and `--list` prints a selection without running it:

```bash
python tests/run_tests.py --help
python tests/run_tests.py supported --list
```

Run a named selection:

```bash
python tests/run_tests.py python-library
python tests/run_tests.py supported --branch-a master --branch-b HEAD --build-type Release
python tests/run_tests.py experimental
python tests/run_tests.py all --platform hpc      # on an HPC machine: also the suites too large for CI
```

Every suite carries a `platform:` label, and `--platform` enforces it. `any`
runs everywhere; `linux`/`macos` run on that OS; `hpc` marks a suite too large
for a GitHub runner. Suites that do not match are skipped -- reported as `SKIP`,
never silently dropped -- and `--platform hpc` additionally runs the `hpc`
suites (and the host OS's own) on the target machine. The default is the host
OS, which CI passes explicitly (`--platform linux` or `--platform macos`);
`--platform any` runs everything regardless of label. A selection that ends up
running **zero** suites (everything filtered out, or an empty group) is an
error (exit status 3), not a pass.

- `python-library` — `tools/python` unit tests plus the Python-driven
  integration/reference suites (directshortwave, udprep integration,
  udbase-vs-MATLAB parity, Python-vs-MATLAB preprocessing parity). Needs the
  conda `udales` environment (or equivalent) and `tools/python` installed
  (`pip install -e tools/python --no-deps`); no compiled solver, no MPI.
- `lint` — the compiler warning gate,
  `tests/lint/check_build_warnings.py`. Parses a build log (it does not
  build) and fails when a `(file, warning class)` count exceeds the section
  of `tests/lint/build_warnings_baseline.txt` recorded for the log's
  gfortran major version; a major with no recorded section is report-only,
  and says so. Included by `supported` and `supported-macos`. See "Compiler
  warning gate" in `tests/README.md` for how to produce a log with the CI
  compiler and how to refresh the baseline.
- `nesting-unit` — the nesting tests that run in CI, all `class: supported`.
  Nine in-solver unit-runmode suites on one rank, runmodes 1008-1016, which
  together cover U1-U61 (weights, geometry, io, flux, update, cold-start init,
  prolongation, nested top, scalars); the Python-side abort-case and
  reported-diagnostics suites; the I1 stdout-filter check; and the
  warm-started parent-writer continuation test. These are `platform: any`,
  so they run on Linux and macOS. Two more suites are multi-rank and
  `platform: linux`, so they run on the Linux legs only: I5 decomposition
  parity on 2x2 ranks with a relaxation ramp, `tau > 0` and a cube
  (oversubscribed on a 2-4 core runner), and I11 (nested top, stagnation flow
  through the lid on 1x1 and 2x2, and the pressure pin when unbalanced).
  Included by `supported` and `supported-macos`. Every suite here carries
  `UDALES_REQUIRE_LAUNCHER=1`: an MPI launcher that cannot start a one-rank
  job is a failure, not a skip.
- `supported` — the curated merge-gating selection: `python-library`,
  `lint` and `nesting-unit`, plus the branch-comparison regression harness
  (`platform: linux`), the solver/MPI-driven integration suites (IBM sparse
  input, vertical grid metrics, MPI operators, processor boundaries, stretched
  grid, SGS TKE top BC, geostrophic forcing, fielddump diagnostics, `lchem`,
  `periodicEBcorr`, kslice receptor levels), the tooling checks (execute-script
  output directories, synthetic inflow), and the nesting no-op guarantee (I1)
  on a small periodic case (`platform: linux`) against a baseline the driver
  builds itself from `origin/master` with the compiler and build type of the
  build under test.
  These need a compiled uDALES build; the MPI suites read the build path
  from `UDALES_BUILD` (set per suite by the manifest as
  `build/<build-type-lower>/u-dales`) and launch through `tools/mpi_env.sh` /
  `tests/integration/mpi_env.py` (`MPIEXEC`, else `mpiexec` on `PATH`; one rank
  per CPU, never oversubscribed; see `tests/README.md`). The nesting drivers
  keep their own launcher (`UDALES_MPIEXEC`, then `MPIEXEC`, then `PATH`) and
  oversubscribe the 2x2 parity case. The regression suite additionally needs
  `--branch-a`/`--branch-b` (default `master`/`HEAD`) and builds both
  branches itself.
- `supported-macos` — a temporary macOS compatibility selection:
  `python-library`, `lint` and `nesting-unit` (whose `platform: linux`
  suites, I5 and I11, are skipped on macOS) plus a subset of the solver and
  tooling suites: `lchem`, `periodicEBcorr`, kslice receptor levels, execute
  script output directories, synthetic inflow, vertical grid metrics,
  geostrophic forcing and stretched grid. It leaves out the branch-comparison
  regression and the I1 no-op suite (which builds `master` the same way) until
  an unrelated macOS/Homebrew CMake incompatibility on `master` is fixed, and
  the fixed-2x2 IBM sparse-input suite, since the macOS runner has three CPUs
  and uDALES never oversubscribes.
- `nesting` — `nesting-unit` plus the rest of the nesting integration matrix
  (I1 on the existing case 526 with 4 ranks, I2-I4, I5 on the analytic fields,
  I6 restart parity on one rank and on 2x2 with a cube, I7-I10, and the unit
  runmodes on every decomposition). Apart from the `nesting-unit` part, all of
  it is `class: experimental`, `platform: hpc`: verified on the cluster, not in CI.
- `nesting-validation` — the on-demand validation campaign (V0-V4, C0, D1 and
  harness smoke tests, plus the GMD indoor-geometry check). It is deliberately
  not included by `all`, `supported` or `nesting`; ask for it by name. Almost
  all of it is `platform: hpc`.
- `experimental` — coverage not yet in the merge gate: slower
  directshortwave unit/periodic checks, the vegetation-module-vs-`v2.2.0`
  regression, and the MPI averaging regression; also solver/branch-build
  dependent.
- `all` — `supported` + `experimental` + `nesting`.

`--python` (or `UDALES_TEST_PYTHON`) selects the interpreter used to launch
child suites; by default it's whatever interpreter you invoked
`run_tests.py` with, so activate your conda environment or
`tools/python/.venv` first. Temporary files (run directories, the
matplotlib cache) go under `TMPDIR` when it is set, so on a shared cluster
point it at scratch.

To run only the Python package tests directly, without the dispatcher, use
`python -m unittest discover -s tools/python/tests -p "test_*.py"`. This
needs `tools/python` on the Python path (`pip install -e tools/python
--no-deps`, as CI does) and `environment.yml`'s dependencies. The
visualisation tests (`test_udbase_vis.py`) additionally need
`PYVISTA_OFF_SCREEN=true` and a headless GL/Xvfb setup, and can pull in the
optional Plotly backend (`tools/python/requirements-plotly.txt`).

For suites that need a compiled solver (the solver/MPI-driven suites under
`supported`/`experimental`), build first — see the [development
notes](udales-development-notes.md) for a `Debug` build, or the
[installation guide](udales-installation.md) for a `Release` build.

## Continuous integration

`.github/workflows/ci.yml` runs on every pull request and on pushes to
`master` (a `[skip ci]` marker in the head commit message skips it on
`push`). A feature branch without an open pull request gets no CI run: that
is one trigger per change, deliberately, so open a draft PR for CI on a
branch. It has four jobs:

- **`build-and-supported-tests`** — matrix over `os: [ubuntu-latest,
  macos-latest]` × `build-type: [Debug, Release]`. Installs system
  dependencies (`gfortran`, MPI, NetCDF, Graphviz, FFTW) and the conda
  `udales` environment, builds the preprocessing tools and installs
  `tools/python` editable, builds uDALES with CMake, summarises compiler
  warnings (see below), then runs `tests/run_tests.py supported --platform
  linux` on `ubuntu-latest`, or `tests/run_tests.py supported-macos --platform
  macos` on `macos-latest`.
- **`python-viz`** — Linux-only; installs headless OpenGL/Xvfb and the
  optional Plotly backend, then runs `test_udbase_vis.py` off-screen with
  both the PyVista and Plotly backends via `xvfb-run`.
- **`docs`** — builds the MkDocs site (`mkdocs build --site-dir build/html`)
  and the FORD Fortran API docs (`ford ford.md`), uploads the combined HTML
  as an artifact.
- **`publish-docs`** — only on `push` to `master` (and not `[skip ci]`);
  downloads the `docs` artifact and publishes it to GitHub Pages.

Compiler warnings from each build are summarised by
`.github/scripts/summarise_warnings.sh` into the GitHub Actions step
summary: it counts warnings by `-W` class, flags known-benign classes
(`-Wcompare-reals`, `-Wunused-value`, reviewed in #334) versus everything
else as "review", and lists the actionable warning sites. This step is
reporting-only and never fails the build. The gate is the `lint` suite in
the test step: it uses the same parser (`summarise_warnings.sh --list`) and
*does* fail the Debug leg on a warning above the baseline section recorded
for that runner's gfortran major (13 on `ubuntu-latest`, 16 on
`macos-latest` as of 2026-09; 12 on CX3). CI doesn't pin compiler versions,
so when a runner image moves to a major the baseline has not seen, the gate
turns report-only on that leg and names the missing major, until someone
records it. The Release legs have no Debug log and report "not applicable".

`.github/workflows/ci-rerun-on-cancel.yml` watches for CI runs that GitHub
itself cancelled (infra/runner loss, not a genuine test failure) and
automatically re-triggers them, capped at 3 attempts, so contributors don't
need to manually re-run infra-flaky jobs.

## Expectations for contributions

Before requesting review, a pull request should have a green
`build-and-supported-tests` matrix (all four OS/build-type combinations) and
a green `python-viz` job — together these run the `supported` (or
`supported-macos`) test selection plus both visualisation backends. The
`docs` job should also build cleanly if you touched documentation. A new
compiler warning fails the Debug legs through the `lint` suite;
`tests/run_tests.py lint` against a gfortran Debug build log is the cheapest
way to catch it before pushing.
`experimental` and `heavy` suites are not part of the required gate, but are
worth running locally if your change touches the areas they cover (see
`tests/test_suites.yml` for what each suite exercises).
