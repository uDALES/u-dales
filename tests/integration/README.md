# Integration Tests

This directory contains end-to-end tests that exercise multiple interacting
components of the model and its tooling.

Integration tests are not all the same. In this repository they generally fall
into two groups:

- CI-eligible integration tests: moderate-cost checks that fit GitHub Actions
  and may depend on compilers, MPI, committed fixtures, or preprocessing
  binaries
- heavy/manual integration tests: larger or more resource-intensive checks that
  are intended for local or cluster execution rather than routine GitHub
  Actions runs

Current contents:

- `cuda_extended_halo_initializer/` for the legacy standalone log-checker entry
  point for the Debug CUDA device self-test suite
- `gpu/` for same-commit CPU/GPU parity, strict NetCDF comparison, Debug CUDA
  self-test enforcement, and single-/multi-GPU selections
- `directshortwave/` for committed direct shortwave cases, including no-tree
  reference case `100` and tree case `525`
- `ibm_sparse_input/` for MPI validation of the sparse IBM input reader on committed case `101`
- `execute_output_dir/` for the run wrappers' refusal to run into an existing
  output directory (and `copy_inputs.sh` not creating one); solver and MPI are stubbed
- `facet_flux/` for the prescribed facet heat/moisture flux (direction, per facet
  type, mixed wall treatments, start-up lines and aborts; `runmode = 1022`, case
  `100`), checked on four decompositions
- `mpi_operators/` for direct MPI validation of `avexy_ibm`, `avey_ibm`,
  `sumx_ibm`, and `sumy_ibm` on committed case `100`
- `poisson/` for validation of both Poisson solvers (`ipoiss` 0 and 3) against
  an exact discrete solution on 1 x 1, 2 x 1, 1 x 2 and 2 x 2 decompositions,
  on the CPU build and, with `UDALES_GPU=1`, on the GPU build (runmode 1019 on
  case `103`)
- `poisson/run_solver_equivalence.py` for the cross-solver check: short
  perturbed runs of case `103` with `ipoiss=0` on the CPU build are the
  reference for `ipoiss=3` on the CPU build and, with `--gpu-executable`, on
  the GPU build, on the same decompositions; every dump and the
  double-precision restart files must agree within a tolerance (default 1e-9)
- `processor_boundaries/` for MPI decomposition parity diagnostics
  The no-tree variant now uses committed case `100` as the Xie/Castro-style reference fixture, while the tree-forcing variant still uses case `526`.
- `udbase_against_matlab/` for Python-vs-MATLAB `UDBase` parity checks against
  committed real cases and harvested MATLAB reference JSON
- `udprep/` for preprocessing integration checks that exercise real `UDPrep`
  workflows against committed cases or preprocessing binaries

`directshortwave/` is Python-driven, but it belongs here because it is anchored
to committed repo fixtures in `tests/cases/` and validates agreement across
multiple implementations rather than a single Python API. It should be treated
as a preprocessing integration suite, not as a pure solver test.

`udprep/` is also Python-driven, but it exercises end-to-end preprocessing
paths that depend on committed cases, compiled wrappers, or external
preprocessing executables. It should be treated as integration coverage rather
than as pure `tools/python` unit coverage.

`udbase_against_matlab/` is Python-driven and offline during normal runs, but
it depends on real case directories under `tests/cases/` and validates parity
between Python and MATLAB implementations rather than a single Python module in
isolation. It should be treated as integration coverage.

`ibm_sparse_input/` is an executable-driven solver test. It
stage shared inputs from `tests/cases/` into temporary run directories before
execution.

Current supported status:

- `directshortwave/`: supported preprocessing/tooling integration coverage on Linux
- `ibm_sparse_input/`: supported solver-facing integration coverage
- `mpi_operators/`: supported solver-facing integration coverage
- `poisson/`: supported solver-facing integration coverage
- `processor_boundaries/`: supported solver-facing integration coverage
- `udprep/`: supported preprocessing/tooling integration coverage
- `udbase_against_matlab/`: supported Python/MATLAB parity integration coverage
- `gpu/`: experimental smoke coverage plus heavy nightly/multi-GPU coverage;
  its hardware-independent harness tests are in the supported Python stream

This directory now feeds two different curated paths through
`tests/test_suites.yml`:

- `supported`: stable integration suites that are part of the supported path
- `experimental`: non-primary integration and regression coverage
- `gpu-smoke`, `gpu-nightly`, `gpu-mpi`, and `gpu-full`: CUDA-specific paths
  requiring an NVHPC build and suitable GPU hardware

Each suite here should state whether it is intended for:

- the supported path
- an experimental, non-blocking lane
- local developer use
- cluster/manual execution only

Direct shortwave prerequisites:

- Python environment with the project tooling installed
- compiled `directshortwave_f2py` wrapper
- `gfortran` for the legacy reference executable used by the no-tree case

Run the direct shortwave integration test with:

```bash
source tools/python/.venv/bin/activate
python tests/integration/directshortwave/test_directshortwave.py
```

Or via the top-level dispatcher:

```bash
python tests/run_tests.py supported
```

The curated selections are defined in `tests/test_suites.yml`.

Supported solver-facing integration prerequisites:

- MPI launcher/runtime available in `PATH`
- built solver executable available to the integration harness
- project module stack loaded where required on the cluster

Run the supported integration path via:

```bash
python tests/run_tests.py supported --branch-a <branch_a> --branch-b <branch_b> --build-type <build_type>
```

In the current supported selection, the solver-facing integration suites are:

- `integration/directshortwave/test_directshortwave.py`
- `integration/ibm_sparse_input/run_test.sh`
- `integration/mpi_operators/run_test.sh`
- `integration/processor_boundaries/test_processor_boundaries.py`
