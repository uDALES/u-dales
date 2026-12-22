# Shared Test Cases

This directory contains committed case fixtures shared by repo-level tests.

Current cases:

- `100/`: no-tree direct shortwave reference case
- `101/`: IBM sparse-input reference case
- `525/`: flat-terrain tree case for direct shortwave integration checks
- `526/`: reduced tree case for legacy vegetation regression against `v2.2.0`
- `300/`: small 16x16x32 case with a stretched vertical grid and `libm = .false.`,
  carrying only `namoptions.300` and the NetCDF files below

Input files:

- The in-scope solver inputs are committed as NetCDF-4, converted from the former text files with
  `bin/ud_inp2nc --remove-text`: `udales.nc.inp.NNN` (profiles, scalars, IBM point lists and facet
  sections), `udales_forcing.nc.inp.NNN` (large-scale forcing, time-dependent surface and nudging)
  and, for the tree cases `525/` and `526/`, `veg.nc.inp.NNN` and `veg_forcing.nc.inp.NNN`.
  They are binary: run `git config diff.ncdump.textconv "ncdump"` to see their contents in diffs.
- Facet, SEB and shortwave inputs (`facets.inp.*`, `factypes.inp.*`, `vf.nc.inp.*`, `svf.*`, `netsw.*`,
  `timedepsw`/`timedeplw`/`timedepsveg`, `trees.inp.*`) and STL files stay as they are (text, and the
  existing `vf.nc.inp.*` NetCDF).
- The deprecated point-count keys (`nsolpts_*`, `nbndpts_*`, `nfctsecs_*`, `ntrees`, `ntimedepsurf`,
  `ntimedepnudge`) are no longer in the committed `namoptions.*`; the counts come from the NetCDF files.
- The input signature in each file must match `namoptions`, so a test that changes the grid or `nsv`
  of a case must regenerate its inputs: `tests/integration/ncinputs.py:restage_inputs` rewrites a
  staged copy's files (optionally with edited arrays) against its edited namoptions; a test that needs
  legacy text takes it from `REF_COMMIT` (`tools/python/tests/_common.py:legacy_case`).

Current consumers:

- `integration/mpi_operators/run_test.sh`
  - `100/` as the staged base case for direct MPI operator validation
- `integration/processor_boundaries/test_processor_boundaries.py`
  - `100/` as the staged base case for no-tree decomposition checks
  - `526/` as the staged base case for vegetation decomposition checks
- `integration/sgs_statistics/run_test.sh`
  - `300/` as the staged base case for the SGS statistics kernel test (`runmode = 1007`)
- `integration/tke_top_bc/test_tke_top_bc.py`
  - `300/` switched to the one-equation SGS model, one run per `BCtopm`
- `integration/fielddump_diagnostics/test_fielddump_diagnostics.py`
  - `300/` on 2x2 ranks with every output-time fielddump diagnostic requested
- `integration/ibm_sparse_input/run_test.sh`
  - `101/` as the staged base case for the `read_nc_sparse_ijk()` IBM test
- `integration/directshortwave/test_directshortwave.py`
  - `100/` for the legacy Fortran vs f2py vs Python no-tree reference test
  - `525/` for the tree-enabled `facsec` vs `moller` comparison
- `regression/new_vegetation_module_against_v2.2/run_test.py`
  - `526/` as the staged base case for the reduced legacy vegetation regression

Guidance:

- Put reusable committed fixtures here when more than one test may need them.
- Keep test-specific scripts and assertions under `tests/integration/`,
  `tests/regression/`, `tests/system/`, or `tests/unit/`.
- Keep each consumer suite responsible for documenting its own runtime class:
  baseline CI, CI integration, CI regression, or heavy/manual.
- Do not store generated solver outputs or local binaries here.
- When you change a case fixture (including `namoptions.*`), update this file
  and the consuming test README(s) so reviewers can quickly see what changed.
