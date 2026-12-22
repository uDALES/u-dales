# NetCDF inputs (issue #437): permanent tests

The solver reads its non-facet inputs from NetCDF-4 files (`udales.nc.inp.NNN`, `udales_forcing.nc.inp.NNN`,
`veg.nc.inp.NNN`, `veg_forcing.nc.inp.NNN`; see `docs/udales-input-files.md`). These tests keep that true.
Shared helpers (`REF_COMMIT`, `export_ref_case`, `patch_namoptions`, `restage_inputs`) are in
`tests/integration/ncinputs.py`.

| file | suite | what it proves |
|---|---|---|
| `test_roundtrip.py` | `netcdf_inputs_roundtrip` (`python-library`) | `RoundTripTest`: for every case that had text inputs, the text as of `REF_COMMIT` (`2a43b168`, the last master commit that read text), converted with `convert_case`, equals the independent legacy parse (`udbase_inputs.legacy`) array by array. `CommittedCasesTest`: every committed case's files pass the schema validation and their signature is current against the case's namoptions and geometry. |
| `test_input_dump.py`, `test_input_dump_profiles.py` | `netcdf_inputs_dump` (`supported`, `supported-macos`) | the arrays the solver holds after start-up (`runmode = 1008`, `inputdump.<expnr>.nc`) equal the variables of the NetCDF files it was given, for the committed cases at HEAD. |
| `fixtures/` | | hand-written text of time-dependent series (`timedep_300`, `timedep_064`) and a forcing table (`force_300`): overlays on `tests/cases/300` and `064` used by the dump test (series are parsed with the legacy reader and written as NetCDF; `timedeplw`/`timedepsw` stay text and are copied as is) and by `tools/python/tests/test_udbase_inputs_loaders.py` (whole overlays on the REF text of the base case named in `BASE`). |

## Why the tests are built this way

A test that compares against the *current* committed cases is a migration check, not a permanent
test: regenerating a committed case (a new schema version, a changed example) would break it for no
good reason. So

- the dump test never uses the text-era history. It copies the committed case, optionally rewrites
  arrays with `restage_inputs` (distinct values in every row and column of the profiles, scalars,
  forcing and time series, because the committed cases are constant in z, all-zero or have no
  time-dependent series) and patches namoptions, runs the solver and compares its dump with the files;
- the round-trip test needs the legacy text, which only exists in history, so it takes it from a
  fixed historical commit (stable for as long as that commit is in the history; CI has full history,
  a shallow clone skips). It compares the converter output with the legacy parse of that text, never
  with the committed NetCDF.

## Dump test

Needs a built solver; skipped without one:

| variable | meaning |
|---|---|
| `UDALES_EXE` | path of a built solver executable (required, else the tests skip) |
| `UDALES_MPIEXEC` | launcher, default `mpiexec` |
| `UDALES_ENV_SCRIPT` | optional script sourced before the run (modules) |

```bash
UDALES_EXE=$PWD/build/debug/u-dales env -u PYTHONPATH tools/python/.venv/bin/python \
    -m unittest discover -s tests/integration/netcdf_inputs -p 'test_input_dump*.py'
```

It covers the profiles, scalars, large-scale forcing, the IBM point lists of all four grids, the
vegetation arrays, the time-dependent surface and nudging series, and the length-1 series rule (a
series of length 1 is applied as a constant). `test_input_dump_profiles.py` reuses `check_case`
through `InputDumpMixin` (a class without `test_` methods, so nothing runs twice). To add an input,
append a row to the mapping tables and add the variable to `tests_dump_inputs` in `src/tests.f90`.

## The bit-for-bit campaign

Before merge, a pinned reference solver (`git archive 2a43b168`, text inputs) was compared with this
branch (NetCDF inputs) on every runnable case, restart files byte for byte, on GNU and Intel; the
results table is in the PR description. The harness that ran it (`run_bitwise.py`, `ref.py`,
`bitwise.py`, `rowcheck.py`, the HX1 job scripts, and the text of this file as it described them)
was site-specific and temporary, and is not part of the repository; the PR description points to an
archive of it as of `490ed0c4`. A frozen reference solver diverges legitimately at the first
results-changing PR, which is why it was never a permanent test.
