# uDALES Agent Notes

## Session Preflight (60 seconds, every session)

1. `git fetch origin` BEFORE branching, diffing, or reading guidance — the
   skills, agent notes, and code evolve on master. Working from a stale base
   has caused an 81-commit rebase and a full re-benchmark before.
2. Confirm what your branch is based on (`git log --oneline master..HEAD` /
   `git merge-base HEAD origin/master`).
3. Route your task via "Agent Skills" below (detect/exec/perf) and read the
   relevant skill before build/run/benchmark work.
4. Know this quirk: `tools/View3D` is a git submodule. A `M tools/View3D
   (new commits)` in `git status` usually means an accidental pointer update,
   not real work — restore with `git checkout -- tools/View3D` and do not
   commit it unless you intended a submodule bump.

## What This Repo Is

uDALES is an urban large-eddy simulation codebase centered on a Fortran MPI
solver, with Python and MATLAB tooling for preprocessing, geometry generation,
 radiation, vegetation, and postprocessing.

## Fast Mental Map

- `src/`: core Fortran solver
- `tools/python/`: current Python tooling and tests
- `tools/matlab/`: legacy MATLAB postprocessing and geometry helpers
- `tools/IBM/`: immersed-boundary preprocessing utilities
- `tools/SEB/`: surface energy balance utilities
- `tools/syntheticInflow/`: inflow-generation tooling
- `tools/View3D/`: external view-factor calculator used by preprocessing
- `examples/`: runnable example cases and reference inputs
- `tests/`: branch-specific test assets organized by scope
- `docs/`: user guides, tutorials, and reference docs
- `2decomp-fft/`: parallel decomposition library submodule/dependency

## Solver Layout

Key Fortran files under `src/`:

- `program.f90`: main entry point and runmode dispatch
- `modglobal.f90`: global parameters/state
- `modstartup.f90`, `in_readnamelists.f90`, `in_readsparsefiles.f90`: startup and input parsing
- `modfields.f90`, `modsave.f90`, `modfielddump.f90`, `modstatsdump.f90`, `modstat_nc.f90`: field/state/output handling
- `modboundary.f90`, `modinlet*.f90`, `moddriver.f90`: boundaries, inflow, driver runs
- `modforces.f90`, `modthermodynamics.f90`, `modsubgrid*.f90`, `modpois.f90`: core physics/numerics
- `modibm*.f90`, `initfac.f90`: immersed boundary method
- `vegetation.f90`, `modEB.f90`, `heatpump.f90`, `modchem.f90`, `modpurifiers.f90`: branch/domain-specific physics
- `tests.f90`: in-solver test routines triggered by runmode

## Tooling

### Python

`tools/python/` is the modern tooling stack.

- `udbase.py`: main analysis/postprocessing interface
- `udprep/`: preprocessing modules for grid, radiation, vegetation, scalars, IBM, SEB, and initialization
- `udgeom/`: geometry generation, manipulation, and viewing
- `udblend/`: reusable uDALES-to-Blender export, look presets (`styles.py`), and headless Cycles GPU scene builder
- `tests/`: Python unit tests
- `examples/`: notebooks and tutorial scripts
- `namelists.json`: tooling-facing namelist metadata

### MATLAB

`tools/matlab/` still matters for some workflows.

- `udbase.m`: legacy postprocessing entry point
- `merge_stat.m`, `time_average.m`, `coarsegrain_field.m`: common postprocessing routines
- `+udgeom/`: MATLAB geometry generation/manipulation helpers
- `tools/SEB/`: older MATLAB/Fortran shortwave and SEB preprocessing code, including the original `directShortwave` implementation

### Other Tools

- `tools/IBM/`: preprocessing and geometry tools for IBM workflows
- `tools/examples/`: assorted helper examples
- `tools/singularity/`: container-related utilities

## Examples

`examples/` contains case directories like `001`, `002`, `024`, `101`, `102`,
`201`, `949`, `950`, and `999`.

Typical case contents:

- `namoptions.*`: main simulation configuration
- `lscale.inp.*`, `prof.inp.*`: forcing/profile inputs
- `facets.*`, `factypes.*`, `facet_sections_*`: geometry/facet inputs
- `solid_*`, `fluid_boundary_*`: IBM sparse boundary data
- optional STL, vegetation, radiation, or scalar inputs depending on the case

## Tests

There are two automated test homes in this repo.

- `tests/`: repo-level tests and shared case fixtures, mainly for compiled
  uDALES behaviour, MPI runs, integration cases, and branch regression
- `tools/python/tests/`: Python package tests for `udbase`, `udprep`,
  `udgeom`, solar utilities, and related tooling

Do not assume all tests belong under `tests/`. Put a new test where the thing
being validated actually lives.

For the current detailed test inventory, fixture layout, and entry points, see
`tests/README.md`.

Placement guidance:

- Put new tests in `tests/` when they validate executable behaviour, MPI runs,
  shared case assets, or cross-branch/regression outputs.
- Put new tests in `tools/python/tests/` when they validate Python APIs or
  internal Python implementations.
- If a test is Python-driven but depends on committed case fixtures under
  `tests/` or compares multiple implementations, prefer `tests/integration/`.
- Put exploratory, visual, or solver-development scripts in
  `tools/python/examples/` or a dedicated dev area, not in the automated test suites.

## Fast Validation Ladder ("did I break it?")

In increasing order of cost — climb only as far as the change warrants:

1. **Compile both build types** (debug catches what release hides: bounds,
   FPE traps, `-warn all`). A release-only compile is not validation.
2. **Smoke run**: a small case (`examples/`, or `simulations/
   benchmark-standard-900` scaled down) for ~50 steps; check it completes,
   divergence stays at machine level, no NaN/oscillation in the log.
3. **Integration tests**: `tests/integration/` entry points (see
   `tests/README.md`).
4. **Branch regression**: `python tests/run_tests.py supported --branch-a
   <a> --branch-b <b> ...` for solver-behaviour changes.
5. **Physics-equivalence check** (refactors/optimizations that must not
   change results): run both versions ~50 steps with `trestart` set to write
   restart files at the end, compare fields (see
   `.github/skills/udales-perf/scripts/compare_restarts.py`). EXPECTATION:
   agreement at ~1e-15 relative L-inf, NOT bitwise — default Intel
   `-fp-model fast` reassociates restructured loops. Diffs at ~1e-15 are
   compiler roundoff; diffs well above that are real behaviour changes.

## Key Docs

- `docs/udales-namoptions-overview.md` — every namelist parameter; consult
  before touching any `namoptions.*`.
- `docs/udales-simulation-setup.md` — case setup workflow (config.sh, DA_*
  variables, preprocessing, submission).
- `docs/udales-pre-processing.md`, `docs/udales-post-processing.md` — the
  MATLAB/Python tooling workflows.
- `docs/CONTRIBUTING.md` — contribution/PR conventions.
- `simulations/README.md` — curated real-case setups (benchmarks, reference
  simulations) and the rules for using them.

## Workflow Automation Scripts (`tools/*.sh`)

The shell wrappers in `tools/` automate the whole simulation lifecycle
(build -> copy_inputs -> write_inputs -> execute -> gather) and are the
PREFERRED interface — use them before hand-rolling cmake/mpiexec/qsub
commands. They read a per-case `config.sh` and support the two production
platforms (ICL CX3 = PBS, ARCHER2 = Slurm) with a documented recipe for
porting to others. Details: `tools/README.md`.

## Build And Run

(Raw commands below for understanding/debugging; prefer the wrapper
scripts above for actual workflows. For repeated compiles while editing
source, `cd build/<type> && make -j4` — with the build's module environment
loaded — skips the configure step and is much faster; see tools/README.md.)

Typical debug build:

```bash
cmake -S . -B build/debug -DCMAKE_BUILD_TYPE=Debug
cmake --build build/debug -j 4
```

Typical release build:

```bash
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release
cmake --build build/release -j 4
```

On the cluster, MPI-enabled builds and tests may require loading the project
module stack first.

Post-build contract for coding agents:

- After any successful solver or preprocessing compilation, run the Python
  library test stream with:
  `python tests/run_tests.py python-library`
- Treat this as the default validation step unless the user explicitly asks to
  skip tests.
- If a suite is skipped due to missing platform prerequisites (for example
  missing `bash` on native Windows), report the skip reason explicitly.

For cluster work, prefer the repo wrappers in `tools/` over ad hoc module and
launcher combinations. In particular, use `tools/build_executable.sh`,
`tools/build_preprocessing.sh`, and the machine-specific run/gather scripts
(`tools/hpc_execute.sh`/`tools/hpc_gather.sh` for CX3 and HX1,
`tools/archer_execute.sh`/`tools/archer_gather.sh` for ARCHER2,
`tools/ecmwf_execute.sh`/`tools/ecmwf_gather.sh` for ECMWF HPC2020,
`tools/local_execute.sh` for workstations) as the source of truth for build
and run environment selection. `bin/ud_run <machine> sim|gather <case>` is
the user-facing entry point that dispatches to those scripts; `<machine>` uses
the `build_executable.sh` names (`icl`, `hx1`, `archer`, `ecmwf`, `common`).
Keep the module lines in each `*_execute.sh`/`*_gather.sh` in step with the
matching `build_executable.sh` block.

## Python Environment

- The canonical virtual environment is **`tools/python/.venv/`**, created by
  `tools/python/setup_venv.sh` (override the location with `VENV_DIR`). Activate
  it before running tools or tests. Do not maintain multiple repo-local venvs.
  On CX3 that venv has not been created; the working one is `~/udales/.venv`
  (a `VENV_DIR` build), which needs `module load tools/prod
  Python/3.9.6-GCCcore-11.2.0` before activation.
- `setup_venv.sh` installs the deps (`requirements.txt`), builds View3D + the
  f2py extensions, and registers the tools as an **editable package**
  (`pip install -e tools/python`). Because of the editable install, `udbase`,
  `udgeom`, `udprep`, `udvis` (and the flat helper modules) import from any
  working directory — notebooks/scripts/tests need **no `sys.path` edits**.
- The test runner (`tests/run_tests.py`) uses the **active interpreter**
  (`sys.executable`) by default — activate the venv, or override with `--python`
  / `UDALES_TEST_PYTHON`. It no longer hard-codes a venv path.
- `setup_venv.sh` expects a Python interpreter with development headers because
  the `directshortwave_f2py` extension is mandatory. On this cluster,
  `/opt/pbs/python/bin/python3` is a known-good interpreter when
  `/usr/bin/python3` lacks `Python.h`.
- View3D and `directshortwave_f2py` are required parts of the Python radiation
  workflow, not optional extras. PyVista is the default 3-D visualization
  backend (core); Plotly (`requirements-plotly.txt`) is an optional alternative.

## Branch-Specific Gotchas

- `tools/View3D` is a submodule. After switching branches, run:
  `git submodule update --init --recursive tools/View3D`
- Build View3D after switching or cloning if the executable is missing:
  `./tools/build_preprocessing.sh common`
- Untracked test artifacts can survive branch switches; Git will not remove them automatically.
- This branch and others may share the same high-level test layout while keeping different test contents.
- CI and scripts should use the refactored regression path:
  `tests/regression/david_tests/run_tests.py`
- For large NetCDF/HDF5 comparison work on shared cluster filesystems, prefer
  reading local copies from `/tmp` (or node-local scratch) rather than reading
  directly from shared storage.

## Agent Skills (Repo-Local)

This repo includes repo-local skills for cluster detection, execution, and
performance work:

- `.github/skills/udales-exec/`: execution/runbook guidance; per-cluster
  module stacks and gotchas in its `references/clusters.md`
- `.github/skills/udales-detect/`: environment detection and site lookup
- `.github/skills/udales-perf/`: performance commissioning of a machine —
  compiler-flag audit, MPI viability probes per node class, benchmark timing
  (frozen cases in `simulations/`) and scaling; per-machine profiles in its
  `references/machines.md`
- `.github/skills/udales-viz/`: scientific visualisation & Blender/Cycles
  pipeline (`udblend`) — calibrated uDALES house style, physics-honesty rules,
  simulation output checklists, and HX1 GPU render-farm recipes

Routing rule:

- For user questions about how to install/build/run on "this machine" (including
  Windows vs WSL vs Linux vs cluster), use `udales-detect` first, then route
  execution/build commands to `udales-exec`.
- For "how fast is this machine" / benchmarking / compiler-flag or scaling
  questions, use `udales-perf`.
- For Blender visualisations, showcase films, publication renders, or
  `udblend` look-dev / render-farm work, use `udales-viz`.

Self-update rule:

- When you discover new machine/cluster facts, append them to the relevant
  skill's `references/` file — that is the shared record across agents and
  sessions. Fetch origin before branching; these files evolve on master.

Compatibility note:

- Keep `.github/skills/` as the canonical location for repo-shared skill
  content and update skill docs there.
