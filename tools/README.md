# uDALES workflow scripts

The shell wrappers in this directory automate the simulation lifecycle and
are the preferred interface — use them before hand-rolling
cmake/mpiexec/qsub commands. Fuller workflow context: `docs/udales-workflow.md`
and `docs/udales-simulation-setup.md`.

## The `config.sh` contract

Every case directory carries a `config.sh` that the wrappers source:

```bash
export DA_EXPDIR=...    # parent directory of the case directories
export DA_WORKDIR=...   # run directory (e.g. $EPHEMERAL on ICL)
export DA_TOOLSDIR=...  # this directory
export DA_BUILD=...     # path to the u-dales executable
# cluster runs additionally:
export NCPU=... NNODE=... WALLTIME="hh:mm:ss" MEM="..."
```

The case number (`iexpnr`) is derived from the LAST THREE characters of the
case directory name — directories may be purely numeric (`900`) or
descriptive with a numeric suffix (`benchmark-standard-900`).

## Lifecycle

| Step | Script | Notes |
|------|--------|-------|
| build solver | `build_executable.sh <system> <debug\|release>` | system = `icl`, `archer`, `cca`, `common`; sets modules + netCDF paths per platform |
| build preprocessing | `build_preprocessing.sh <system>` | View3D and facet-section tooling |
| new case from old | `copy_inputs.sh <src_case_path> <new_case_number> [c\|w]` | cold- or warm-start setup |
| preprocess geometry | `write_inputs.sh <case_path> [c\|l]` | runs the MATLAB preprocessing; `c` submits a compute-node batch job (use for anything big), `l`/default runs where you are; fills the `&WALLS` counts in namoptions. Batch resources overridable via `PRE_NCPU`/`PRE_MEM`/`PRE_WALLTIME` in `config.sh` (defaults 8/128gb/24h; the facet-section stage is OpenMP-parallel, so large cases benefit from 32+ cores and need far more memory) |
| run locally | `local_execute.sh <case_path>` | workstation/login-node mpiexec run |
| run on ICL HPC (PBS) | `hpc_execute.sh <case_path>` | writes a PBS job from config.sh and submits it |
| run on ARCHER2 (Slurm) | `archer_execute.sh <case_path>` | Slurm equivalent |
| merge outputs | `gather_outputs.sh <exp_dir>` (+ `hpc_gather.sh`, `archer_gather.sh`) | merges per-rank NetCDF via NCO (`nco_concatenate_field*.sh`) |
| thermal comfort | `ud_run_thermal_comfort.sh <case_path> [l\|f\|c] [common\|icl\|ecmwf] -- --heights H ...` | MRT/PET/UTCI/WBGT maps from a gathered case in one command (background, foreground or scheduler job); options after `--` go to `python/udcomf/ud_run_thermal_comfort.py`; resources via `COMFORT_NCPU`/`COMFORT_MEM`/`COMFORT_WALLTIME` in `config.sh`; guide in `python/examples/thermal_comfort/` |
| join two runs | `append_outputs.sh <exp1_dir> <exp2_dir>` | concatenate outputs across a restart |
| driver/inflow | `generate_synthetic_inflow.sh`, `link_driver_files.sh` | precursor/driver-simulation workflows |

## NetCDF inputs

The solver reads its non-facet inputs from four NetCDF-4 files per case:
`udales.nc.inp.NNN` (profiles, scalars, IBM points and sections),
`udales_forcing.nc.inp.NNN` (large-scale forcing, time-dependent surface and nudging),
`veg.nc.inp.NNN` and `veg_forcing.nc.inp.NNN` (vegetation). They replace the text
files `prof.inp`, `scalar.inp`, `lscale.inp`, `timedepsurf.inp`, `timedepnudge.inp`,
`solid_*.txt`, `fluid_boundary_*.txt`, `facet_sections_*.txt`, `veg.inp`,
`veg_params.inp` and `sveg.inp`; facet, view-factor, radiation and `trees.inp` files
stay text. The preprocessing writes the NetCDF files. To convert an existing text
case run `bin/ud_inp2nc <case dir>`. The `*_execute.sh` scripts refuse to run a case
that has those text files but not the NetCDF file replacing them (via
`check_nc_inputs.sh`, which they source from `$DA_TOOLSDIR`). `copy_inputs.sh` copies
the NetCDF files (and refuses a source case that only has text inputs); `cleansim.sh` removes
`udales`, `veg` and `veg_forcing` as preprocessing output, and `udales_forcing.nc.inp.NNN` too
unless namoptions sets `ltimedepsurf`/`ltimedepnudge` (it may then hold user-supplied
`/surf`, `/nudge` data, so it is kept). The time-dependent text files that stay text
(`timedepsw`, `timedepsveg`, written by the radiation preprocessing, as before the NetCDF inputs)
are still removed with the preprocessing output; `timedeplw` is not in the list and is never removed.

## Rebuilding during development

`build_executable.sh` is for the FIRST build of a configuration (it loads
modules and runs the cmake configure step, including the findFFTW download).
When iterating on source files, incremental rebuilds are much faster:

```bash
# same module environment as the original build, then:
cd build/release && make -j4
```

cmake regenerates automatically if CMakeLists.txt changed. Only rerun the
wrapper (or `rm -rf build/<type>` first) when the toolchain or compiler
flags change — stale objects built with different flags otherwise mix
silently into the executable.

## Porting to a new platform

The execute/gather scripts target the two production platforms (ICL CX3 =
PBS, ARCHER2 = Slurm) but are deliberately thin:

1. Copy the closest `*_execute.sh` / `*_gather.sh` pair and adapt the
   scheduler directives and module-load lines.
2. Add a system entry (modules, `FC`, netCDF prefixes) in
   `build_executable.sh`.
3. Record the new platform's stack and gotchas in
   `.github/skills/udales-exec/references/clusters.md`, and its performance
   profile in `.github/skills/udales-perf/references/machines.md`.
