# Binaries

This directory contains helper utilities. The solver executable is not here:
it stays where CMake builds it, at `build/<debug|release>/u-dales`.

## Contents

- `ud_run`: Run or gather a case on any supported machine: `ud_run <machine> sim|gather <case>`. Dispatches to the machine-specific scripts in `tools/` (`local_execute.sh`, `hpc_execute.sh`, `archer_execute.sh`, `ecmwf_execute.sh` and the matching gather scripts).
- `ud_nml2json`: Convert namelist input to JSON (no mapping applied).
- `ud_nml2v3`: Apply mapping rules from `docs/schemas/nml_mapping.txt` directly to a namelist file (in-place by default).
- `ud_inp2nc`: Convert a case's legacy text inputs (`prof.inp`, `scalar.inp`, `lscale.inp`, IBM point lists, `veg`, `veg_params`, `sveg`, `timedepsurf`, `timedepnudge`) to the NetCDF-4 inputs `udales.nc.inp.NNN`, `udales_forcing.nc.inp.NNN`, `veg.nc.inp.NNN`, `veg_forcing.nc.inp.NNN`: `ud_inp2nc [--expnr NNN] [--force] [--remove-text] CASE_DIR`. Facet and SEB text (including `timedepsw`, `timedeplw`, `timedepsveg`) is not converted and never removed; `namoptions` is never edited. An existing file is not overwritten (exit 1) unless `--force`; each file is read back and checked bit-exact; `--remove-text` deletes only the converted text files after that check. Exit 2 on error.
- `ud_testenvironment`: Convenience script to set up the test environment.

## Usage Notes

- Most utilities assume `UD_TOPDIR` is set or are run from within the repo.
- `ud_nml2v3 <input.nml> [output.nml]` overwrites the input file if no output is provided.
