# Comparison Scripts

This directory contains standalone Python scripts for comparing u-DALES input and output files, and a shell script for setting up the required Python environment.

For documentation on running the automated test suite, see [`tests/system/README_test_system.md`](../tests/system/README_test_system.md).

---

## Directory layout

```
tools/
├── python/
│   └── setup_venv.sh              # One-time setup of the Python tooling environment
├── ud_compare_inputs.py           # Compare input files for a single case pair
├── ud_compare_outputs.py          # Compare NetCDF output files for a single case pair
├── ud_compare_multiple_inputs.py  # Compare input files across N cases (all pairs)
└── ud_compare_multiple_outputs.py # Compare output files across N cases (all pairs)
```

---

## Setting up the Python environment

`ud_compare_inputs.py` and `ud_compare_outputs.py` require `netCDF4` and `numpy`.
Run `tools/python/setup_venv.sh common` once to create an isolated virtual environment with all required dependencies.
Use `icl` instead of `common` on the Imperial HPC cluster and `ecmwf` on the ECMWF Atos HPC2020.

### Requirements

- Python 3.10 or newer (the script checks and reports if your version is too old)

### Setup (run once from the repo root)

```bash
# For a local machine
bash tools/python/setup_venv.sh common

# For the Imperial HPC machine
bash tools/python/setup_venv.sh icl

# For the ECMWF Atos HPC2020
bash tools/python/setup_venv.sh ecmwf
```

The script will:
1. Run from any location when called with its full path.
2. Create a virtual environment at `tools/python/.venv/`.
3. Install the Python tooling dependencies, including `numpy` and `netCDF4`.
4. Verify the runtime imports work.
5. Build and verify the preprocessing tools requested by the setup target.

If `tools/python/.venv/` already exists, you will be asked whether to recreate it.
Answering **N** skips installation/rebuild and runs validation checks on the existing environment instead.

### Recreating the environment (run from the repo root)

```bash
rm -rf tools/python/.venv

# For a local machine
bash tools/python/setup_venv.sh common

# For the Imperial HPC machine
bash tools/python/setup_venv.sh icl

# For the ECMWF Atos HPC2020
bash tools/python/setup_venv.sh ecmwf
```

---

## `ud_compare_outputs.py`

Compares four NetCDF output files between two experiment directories.

### Signature

```
ud_compare_outputs.py <exp_num> <exppath> <ref_data_path> [tolerance] [tol_thl]
```

| Argument | Description |
|----------|-------------|
| `exp_num` | Experiment number, 1–999 (e.g. `224`) |
| `exppath` | Parent outputs directory; the `<exp_num>` subdirectory is appended automatically |
| `ref_data_path` | Parent directory containing reference output cases |
| `tolerance` | Max absolute error for non-temperature variables (default: `1e-6`; also used for temperature variables when `tol_thl` is omitted) |
| `tol_thl` | Max absolute error for temperature variables (default: same as `tolerance`) |

### What it checks

| File | Variables checked |
|------|------------------|
| `stats_xyt.<case>.nc` | Horizontal-plane and time averages: velocities, pressure, TKE, Reynolds stresses, dispersive fluxes, temperature, moisture, SGS fluxes |
| `stats_t.<case>.nc` | Time-averaged 3-D statistics: velocities, pressure, variances, fluxes, temperature, moisture, scalars `s1`, `s2`, SGS variables, pedestrian wind speeds |
| `ins_field.<case>.nc` | Full 3-D instantaneous fields: u, v, w, thl, qt, s1 |
| `stats_tree.<case>.nc` | Tree-resolved fields: tr_u, tr_v, tr_w, tr_thl, tr_qt, tr_qtR, tr_qtA, tr_sv1, tr_sv2, tr_omega |

For each variable the maximum absolute difference between the two files is computed. A test **passes** if that value is <= the applicable tolerance. Temperature-related variables (names containing `thl`) use `tol_thl`; all other variables use `tolerance`.

- If a dump file is absent from **both** directories it is skipped with `[SKIP]`.
- If a dump file is present in one directory only it is reported as `[FAIL]`.
- The same three-way logic applies at the variable level within each file.

### Examples (from the repo root)

```bash
VENV_PYTHON=tools/python/.venv/bin/python3

# Default tolerance (1e-6 for all variables)
$VENV_PYTHON tools/ud_compare_outputs.py 224 tests/system/outputs/ tests/system/ref_data/

# Custom tolerance for all variables
$VENV_PYTHON tools/ud_compare_outputs.py 224 tests/system/outputs/ tests/system/ref_data/ 1e-8

# Separate tolerances for general and temperature variables
$VENV_PYTHON tools/ud_compare_outputs.py 224 tests/system/outputs/ tests/system/ref_data/ 1e-8 1e-7
```

---

## `ud_compare_inputs.py`

Compares input files between two experiment directories using text, numeric, or NetCDF methods depending on the file type.

### Signature

```
ud_compare_inputs.py <exp_num> <exppath> <ref_path> [tolerance]
```

| Argument | Description |
|----------|-------------|
| `exp_num` | Experiment number, 1–999 |
| `exppath` | Parent experiments directory; the `<exp_num>` subdirectory is appended automatically |
| `ref_path` | Parent reference directory; the `<exp_num>` subdirectory is appended automatically |
| `tolerance` | Max absolute error for numeric/NetCDF files (default: `1e-10`) |

### Comparison methods

| Method | Files |
|--------|-------|
| **Exact text** | `namoptions.<case>` |
| **Numeric** (max absolute error, `#` comments skipped) | `prof.inp`, `lscale.inp`, `probe.inp`, `scalar.inp`, `scalarsourcep.inp.N`, `scalarsourcel.inp.N`, `facetarea.inp`, `facets.inp`, `facets_unused`, `factypes.inp`, `svf.inp`, `netsw.inp`, `Tfacinit.inp`, `heatpump.inp`, `trees.inp`, `Sdir.txt`, `facet_sections_*.txt`, `fluid_boundary_*.txt`, `solid_*.txt` |
| **NetCDF** (all numeric variables, max absolute error) | `vf.nc.inp.<case>` |
| **NetCDF inputs** (read through `udbase_inputs`; replace the text files `prof`, `scalar`, `lscale`, `timedepsurf`, `timedepnudge`, `veg`, `veg_params`, `sveg`, `solid_*`, `fluid_boundary_*`, `facet_sections_*`, which are compared as text only when neither case has the NetCDF file) | `udales.nc.inp.<case>`, `udales_forcing.nc.inp.<case>`, `veg.nc.inp.<case>`, `veg_forcing.nc.inp.<case>` |

- If a file is absent from **both** directories it is skipped with `[SKIP]`.
- If a file is present in one directory but not the other it is reported as `[FAIL]`.

### Examples (from the repo root)

```bash
VENV_PYTHON=tools/python/.venv/bin/python3

# Default tolerance (1e-10)
$VENV_PYTHON tools/ud_compare_inputs.py 224 tests/system/experiments/ tests/system/ref_data/

# Custom tolerance
$VENV_PYTHON tools/ud_compare_inputs.py 224 tests/system/experiments/ tests/system/ref_data/ 1e-8
```

---

## `ud_compare_multiple_outputs.py`

Compares NetCDF output files across N experiment cases (all pairwise combinations). Writes full variable-by-variable details to a timestamped log file; the terminal shows only a one-line result per pair plus an overall summary.

### Signature

```
ud_compare_multiple_outputs.py <exppath1> <exp1> <exppath2> <exp2> [exppath3 exp3 ...] [tolerance] [tol_thl]
```

| Argument | Description |
|----------|-------------|
| `exppathN` | Parent outputs directory for case N |
| `expN` | Experiment number for case N (integer 1–999) |
| `tolerance` | Max absolute error for non-temperature variables (default: `1e-6`; also used for temperature variables when `tol_thl` is omitted); detected as the final trailing float when one tolerance is supplied, or as the first of two trailing floats |
| `tol_thl` | Max absolute error for temperature variables (default: same as `tolerance`); detected as the second of two trailing floats |

At least two cases (4 arguments) are required.

### Examples (from the repo root)

```bash
VENV_PYTHON=tools/python/.venv/bin/python3

# Compare two output directories for exp 224
$VENV_PYTHON tools/ud_compare_multiple_outputs.py tests/system/outputs/ 224 tests/system/ref_data/ 224

# Compare three directories (three pairs)
$VENV_PYTHON tools/ud_compare_multiple_outputs.py path_a/outputs/ 100 path_b/outputs/ 100 path_c/outputs/ 100

# Custom tolerance for all variables
$VENV_PYTHON tools/ud_compare_multiple_outputs.py tests/system/outputs/ 224 tests/system/ref_data/ 224 1e-8

# Separate tolerances for general and temperature variables
$VENV_PYTHON tools/ud_compare_multiple_outputs.py tests/system/outputs/ 224 tests/system/ref_data/ 224 1e-8 1e-7
```

The log file `ud_compare_multiple_outputs_YYYYMMDD_HHMMSS.log` is written to the current working directory.

---

## `ud_compare_multiple_inputs.py`

Compares input files across N experiment cases (all pairwise combinations). Writes full variable-by-variable details to a timestamped log file; the terminal shows only a one-line result per pair plus an overall summary.

### Signature

```
ud_compare_multiple_inputs.py <exppath1> <exp1> <exppath2> <exp2> [exppath3 exp3 ...] [tolerance]
```

| Argument | Description |
|----------|-------------|
| `exppathN` | Parent experiments directory for case N |
| `expN` | Experiment number for case N (integer 1–999) |
| `tolerance` | Max absolute error (default: `1e-10`); detected as the last argument if it parses as a float |

At least two cases (4 arguments) are required.

### Examples (from the repo root)

```bash
VENV_PYTHON=tools/python/.venv/bin/python3

# Compare two input directories for exp 224
$VENV_PYTHON tools/ud_compare_multiple_inputs.py tests/system/experiments/ 224 tests/system/ref_data/ 224

# Compare three directories (three pairs)
$VENV_PYTHON tools/ud_compare_multiple_inputs.py path_a/experiments/ 100 path_b/experiments/ 100 path_c/ 100

# Custom tolerance
$VENV_PYTHON tools/ud_compare_multiple_inputs.py tests/system/experiments/ 224 tests/system/ref_data/ 224 1e-8
```

The log file `ud_compare_multiple_inputs_YYYYMMDD_HHMMSS.log` is written to the current working directory.
