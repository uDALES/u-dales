# NetCDF input files

The solver reads its inputs from seven NetCDF-4 files per case, named with the experiment number like the other inputs (`udales.nc.inp.NNN`, not ending in `.nc`). They replace the legacy text and binary files `prof.inp`, `scalar.inp`, `lscale.inp`, `timedepsurf.inp`, `timedepnudge.inp`, `solid_{u,v,w,c}.txt`, `fluid_boundary_{u,v,w,c}.txt`, `facet_sections_{u,v,w,c}.txt`, `veg.inp`, `veg_params.inp`, `sveg.inp`, `facets.inp`, `facetarea.inp`, `svf.inp`, `vfsparse.inp`, `vf.nc.inp`, `factypes.inp`, `Tfacinit.inp`, `Tfacinit_layers.inp`, `netsw.inp`, `timedepsw.inp` and `timedeplw.inp`. The solver reads NetCDF only; a case that still has these legacy files must be converted (see [Migrating old cases](#migrating-old-cases)).

| file | describes | replaces | needed |
|---|---|---|---|
| `udales.nc.inp.NNN` | grid, initial state, IBM points | `prof.inp`, `scalar.inp`, `solid_*`, `fluid_boundary_*`, `facet_sections_*` | always |
| `udales_forcing.nc.inp.NNN` | scenario driving it | `lscale.inp`, `timedepsurf.inp`, `timedepnudge.inp` | always |
| `veg.nc.inp.NNN` | vegetation voxels | `veg.inp`, `veg_params.inp` | `ltrees = .true.` |
| `veg_forcing.nc.inp.NNN` | absorbed shortwave per voxel | `sveg.inp` | `ltrees = .true.` and `itree_mode = 2` (also read if present) |
| `geometry.nc.inp.NNN` | per-facet geometry and sparse view factors | `facets.inp`, `facetarea.inp`, `svf.inp`, `vfsparse.inp`, `vf.nc.inp` | `libm = .true.` |
| `seb.nc.inp.NNN` | wall/material definitions and initial facet temperatures | `factypes.inp`, `Tfacinit.inp`, `Tfacinit_layers.inp` | `libm = .true.` |
| `seb_forcing.nc.inp.NNN` | facet shortwave and time-dependent sky longwave forcing | `netsw.inp`, `timedepsw.inp`, `timedeplw.inp` | `lEB`, `ltimedepsw` or `ltimedeplw` |

The component file describes the thing; the forcing file describes the scenario that drives it. A group name means the same quantity in every file. Python tools build the files with `udprep` (the preprocessing writes NetCDF directly, no text), or from old text with `bin/ud_inp2nc`.

## What stays text

These files are not converted and are read as before: the scalar-source files (`scalarsourcep.inp.*`, `scalarsourcel.inp.*`, `scals.inp`), `probe.inp`, `heatpump.inp`, `purifs.inp`, `trees.inp` (preprocessing source), and `facets_unused`. `timedepsveg.inp` is still written by the preprocessing but never read by the solver.

## Conventions

- Indices (`solid`, `boundary`, vegetation `i`, `j`, `k`, sparse view-factor `vf_row`, `vf_col`) are **1-based**, as in the text files. CSR ragged offsets (`matlyr_offset`, `matnode_offset`, `facnode_offset`) are **0-based**.
- Reals are `double`, integers `int`, fixed-width ASCII material names `char` (`S1`). Conversion from text is bit-exact: each real is the double the Fortran list-directed read of the text gives. `udprep` writes full-precision doubles, so its output differs from a converted case in the last printed digit of the old text.
- **A time axis of length 1 means constant.** Every forcing group has its own axis `time_<group>`; time-dependent variables are `(time_<group>, ...)`. `/largescale` and veg `/sw` must have length 1 (the solver aborts otherwise); `/surf`, `/nudge`, `seb_forcing` `/sw` and `/lw` may be longer and are used when `ltimedepsurf` / `ltimedepnudge` / `ltimedepsw` / `ltimedeplw` are on. With one entry the series is applied as a constant.
- Dimensions are listed in C (Python) order; Fortran sees them reversed.
- Zero-length dimensions are valid (`nsolpts_c = 0`, `nnz = 0`).
- Counts and format switches come from the NetCDF files. The namelist keys `nsolpts_*`, `nbndpts_*`, `nfctsecs_*`, `ntrees`, `ntimedepsurf`, `ntimedepnudge`, `nfcts`, `nnz`, `lvfsparse`, `ntimedepsw` and `ntimedeplw` are **deprecated**: still accepted, ignored, and listed in one warning line at start-up. `nfaclyrs` and `lfacTlyrs` remain preprocessing settings read by `udprep` (to generate `seb.nc.inp /materials` and `/init`), but are ignored by the solver (with one warning each) because the solver reads `nlayers` and `/init/facT` directly from `seb.nc.inp`.

## Signatures and consistency checks

Each file records the case it was built for as `sig_*` global attributes (grid size `itot`, `jtot`, `ktot`, domain `xlen`, `ylen`; for `udales` also `nsv`, `libm` and the geometry file name and sha256; for `geometry` and `seb` the geometry file name and sha256; for `veg` the tree source and its sha256) and `signature_id`, the sha256 of their canonical JSON. The solver compares the attributes it can with `namoptions` and aborts naming the file and the mismatch. The geometry and tree-source hashes can only be checked by the Python tools.

A forcing file also carries `component_signature_id`, the `signature_id` of the component file it drives (`udales_forcing` -> `udales`, `veg_forcing` -> `veg`, `seb_forcing` -> `seb`). The solver refuses a pair whose ids differ, naming both files. Within `geometry.nc.inp`, `/viewfactors` carries group attribute `geometry_signature_id` matching the file's `signature_id`. Shared dimensions are checked across files: `zt` (`udales` and `udales_forcing`), `nvegpts` (`veg` and `veg_forcing`), and `nfcts` (`geometry`, `seb /init`, and `seb_forcing /sw`). `veg.nc.inp` also stores the voxel grid (`grid_itot`, `grid_jtot`, `grid_ktot`, `grid_dx`, `grid_dy`, `zt`), which the solver compares with the case.

A group the solver reads under the current `namoptions` must exist, otherwise it aborts naming file and group; a missing group is never read as zero (except the optional `/largescale` group, whose absent variables mean zero). A missing file with legacy text of its kind present stops with `convert them with: bin/ud_inp2nc <case dir>`; the `*_execute.sh` scripts catch this before the run starts.

Several writers update the same file (`udprep` stages, the converter, your own scripts). Each replaces only the groups it produces. When the signature of an existing file no longer matches the case:

- a full `UDPrep.run_all()` deletes the stale NetCDF files at its start and logs which;
- a single stage, the converter and `udbase.write_input_groups` refuse, name the mismatching items and tell you to delete the file or rerun the preprocessing.

Writing `udales.nc.inp`, `veg.nc.inp`, `geometry.nc.inp` or `seb.nc.inp` with a changed signature or geometry likewise invalidates dependent `/viewfactors` and forcing files: a full run deletes them, a single stage refuses.

## File reference

The tables below are generated from `tools/python/udbase_inputs/schema.py` (`schema_markdown()`); a unit test keeps them equal to it. Do not edit them by hand.

<!-- schema:begin -->
#### `udales.nc.inp.NNN`

Root dimensions: `zt`, `ijk`, `nsec`. Global `sig_*` attributes: `sig_itot`, `sig_jtot`, `sig_ktot`, `sig_xlen`, `sig_ylen`, `sig_nsv`, `sig_libm`, `sig_geometry_file`, `sig_geometry_sha256`; `signature_id` (sha256 of their canonical JSON).

| group | optional | dimensions created in the group |
|---|---|---|
| `/init` | no | `nsv` |
| `/ibm` | yes | - |
| `/ibm/u` | yes | `nsolpts`, `nbndpts`, `nfctsecs` |
| `/ibm/v` | yes | `nsolpts`, `nbndpts`, `nfctsecs` |
| `/ibm/w` | yes | `nsolpts`, `nbndpts`, `nfctsecs` |
| `/ibm/c` | yes | `nsolpts`, `nbndpts`, `nfctsecs` |

`/ibm/u`: the same variable and dimension names in every grid; `boundary` and `sections` are both present or both absent; the id columns of `sections` are integers stored exactly as doubles.

`/ibm/v`: the same variable and dimension names in every grid; `boundary` and `sections` are both present or both absent; the id columns of `sections` are integers stored exactly as doubles.

`/ibm/w`: the same variable and dimension names in every grid; `boundary` and `sections` are both present or both absent; the id columns of `sections` are integers stored exactly as doubles.

`/ibm/c`: the same variable and dimension names in every grid; `boundary` and `sections` are both present or both absent; the id columns of `sections` are integers stored exactly as doubles.

| group | variable | optional | type | dims | units | meaning | legacy source |
|---|---|---|---|---|---|---|---|
| `/init` | `zt` | no | double | (zt) | m | full-level height | prof.inp col 1 |
| `/init` | `thl` | no | double | (zt) | K | liquid water potential temperature | prof.inp col 2 |
| `/init` | `qt` | no | double | (zt) | kg kg-1 | total specific humidity | prof.inp col 3 |
| `/init` | `u` | no | double | (zt) | m s-1 | x velocity | prof.inp col 4 |
| `/init` | `v` | no | double | (zt) | m s-1 | y velocity | prof.inp col 5 |
| `/init` | `tke` | no | double | (zt) | m2 s-2 | subgrid turbulent kinetic energy | prof.inp col 6 |
| `/init` | `sv` | yes | double | (nsv, zt) | 1 | scalar profiles | scalar.inp cols 2..nsv+1 |
| `/ibm/u` | `solid` | no | int | (nsolpts, ijk) | 1 | solid points (1-based i,j,k) | solid_u.txt |
| `/ibm/u` | `boundary` | yes | int | (nbndpts, ijk) | 1 | fluid boundary points (1-based i,j,k) | fluid_boundary_u.txt |
| `/ibm/u` | `sections` | yes | double | (nfctsecs, nsec) | 1 | facet sections: facet id, area [m2], boundary point id, distance [m]; attribute columns = "facet_id area boundary_point_id distance"; attribute column_units = "1 m2 1 m" | facet_sections_u.txt cols 1-4 |
| `/ibm/v` | `solid` | no | int | (nsolpts, ijk) | 1 | solid points (1-based i,j,k) | solid_v.txt |
| `/ibm/v` | `boundary` | yes | int | (nbndpts, ijk) | 1 | fluid boundary points (1-based i,j,k) | fluid_boundary_v.txt |
| `/ibm/v` | `sections` | yes | double | (nfctsecs, nsec) | 1 | facet sections: facet id, area [m2], boundary point id, distance [m]; attribute columns = "facet_id area boundary_point_id distance"; attribute column_units = "1 m2 1 m" | facet_sections_v.txt cols 1-4 |
| `/ibm/w` | `solid` | no | int | (nsolpts, ijk) | 1 | solid points (1-based i,j,k) | solid_w.txt |
| `/ibm/w` | `boundary` | yes | int | (nbndpts, ijk) | 1 | fluid boundary points (1-based i,j,k) | fluid_boundary_w.txt |
| `/ibm/w` | `sections` | yes | double | (nfctsecs, nsec) | 1 | facet sections: facet id, area [m2], boundary point id, distance [m]; attribute columns = "facet_id area boundary_point_id distance"; attribute column_units = "1 m2 1 m" | facet_sections_w.txt cols 1-4 |
| `/ibm/c` | `solid` | no | int | (nsolpts, ijk) | 1 | solid points (1-based i,j,k) | solid_c.txt |
| `/ibm/c` | `boundary` | yes | int | (nbndpts, ijk) | 1 | fluid boundary points (1-based i,j,k) | fluid_boundary_c.txt |
| `/ibm/c` | `sections` | yes | double | (nfctsecs, nsec) | 1 | facet sections: facet id, area [m2], boundary point id, distance [m]; attribute columns = "facet_id area boundary_point_id distance"; attribute column_units = "1 m2 1 m" | facet_sections_c.txt cols 1-4 |

#### `udales_forcing.nc.inp.NNN`

Root dimensions: `zt`. Global `sig_*` attributes: `sig_itot`, `sig_jtot`, `sig_ktot`, `sig_xlen`, `sig_ylen`; `signature_id` (sha256 of their canonical JSON); further required attributes: `component_signature_id`.

| group | optional | dimensions created in the group |
|---|---|---|
| `/largescale` | yes | `time_largescale` |
| `/surf` | yes | `time_surf` |
| `/nudge` | yes | `time_nudge` |

`/largescale`: constant large-scale forcing as a length-1 series; an absent group or variable means zero; the solver aborts if time_largescale has more than one entry.

| group | variable | optional | type | dims | units | meaning | legacy source |
|---|---|---|---|---|---|---|---|
| `/largescale` | `time_largescale` | no | double | (time_largescale) | s | time (0: constant) | lscale.inp (constant: length 1) |
| `/largescale` | `ug` | yes | double | (time_largescale, zt) | m s-1 | geostrophic wind x | lscale.inp col 2 |
| `/largescale` | `vg` | yes | double | (time_largescale, zt) | m s-1 | geostrophic wind y | lscale.inp col 3 |
| `/largescale` | `pgx` | yes | double | (time_largescale, zt) | m s-2 | pressure gradient x | lscale.inp col 4 |
| `/largescale` | `pgy` | yes | double | (time_largescale, zt) | m s-2 | pressure gradient y | lscale.inp col 5 |
| `/largescale` | `wfls` | yes | double | (time_largescale, zt) | m s-1 | large-scale vertical velocity | lscale.inp col 6 |
| `/largescale` | `dqtdxls` | yes | double | (time_largescale, zt) | kg kg-1 m-1 | large-scale dqt/dx | lscale.inp col 7 |
| `/largescale` | `dqtdyls` | yes | double | (time_largescale, zt) | kg kg-1 m-1 | large-scale dqt/dy | lscale.inp col 8 |
| `/largescale` | `dqtdtls` | yes | double | (time_largescale, zt) | kg kg-1 s-1 | large-scale dqt/dt | lscale.inp col 9 |
| `/largescale` | `thlpcar` | yes | double | (time_largescale, zt) | K s-1 | large-scale thl tendency | lscale.inp col 10 |
| `/surf` | `time_surf` | no | double | (time_surf) | s | time | timedepsurf.inp col 1 |
| `/surf` | `bctfxm` | no | double | (time_surf) | K m s-1 | heat flux west | timedepsurf.inp col 2 |
| `/surf` | `bctfxp` | no | double | (time_surf) | K m s-1 | heat flux east | timedepsurf.inp col 3 |
| `/surf` | `bctfym` | no | double | (time_surf) | K m s-1 | heat flux south | timedepsurf.inp col 4 |
| `/surf` | `bctfyp` | no | double | (time_surf) | K m s-1 | heat flux north | timedepsurf.inp col 5 |
| `/surf` | `bctfz` | no | double | (time_surf) | K m s-1 | heat flux top | timedepsurf.inp col 6 |
| `/nudge` | `time_nudge` | no | double | (time_nudge) | s | time | timedepnudge.inp time rows |
| `/nudge` | `thl` | no | double | (time_nudge, zt) | K | nudging thl | timedepnudge.inp |
| `/nudge` | `qt` | no | double | (time_nudge, zt) | kg kg-1 | nudging qt | timedepnudge.inp |
| `/nudge` | `u` | no | double | (time_nudge, zt) | m s-1 | nudging u | timedepnudge.inp |
| `/nudge` | `v` | no | double | (time_nudge, zt) | m s-1 | nudging v | timedepnudge.inp |

#### `veg.nc.inp.NNN`

Root dimensions: `nvegpts`, `zt`. Global `sig_*` attributes: `sig_itot`, `sig_jtot`, `sig_ktot`, `sig_xlen`, `sig_ylen`, `sig_tree_source`, `sig_tree_source_sha256`; `signature_id` (sha256 of their canonical JSON); further required attributes: `grid_itot`, `grid_jtot`, `grid_ktot`, `grid_dx`, `grid_dy`.

| group | optional | dimensions created in the group |
|---|---|---|
| `/` | no | - |

| group | variable | optional | type | dims | units | meaning | legacy source |
|---|---|---|---|---|---|---|---|
| `/` | `i` | no | int | (nvegpts) | 1 | vegetation point index i (1-based) | veg.inp col 1 |
| `/` | `j` | no | int | (nvegpts) | 1 | vegetation point index j (1-based) | veg.inp col 2 |
| `/` | `k` | no | int | (nvegpts) | 1 | vegetation point index k (1-based) | veg.inp col 3 |
| `/` | `id` | no | int | (nvegpts) | 1 | vegetation type id | veg_params.inp col 1 |
| `/` | `lad` | no | double | (nvegpts) | m2 m-3 | leaf area density | veg_params.inp col 2 |
| `/` | `cd` | no | double | (nvegpts) | 1 | drag coefficient | veg_params.inp col 3 |
| `/` | `ud` | no | double | (nvegpts) | m s-1 | threshold velocity | veg_params.inp col 4 |
| `/` | `dec` | no | double | (nvegpts) | 1 | extinction coefficient | veg_params.inp col 5 |
| `/` | `lsize` | no | double | (nvegpts) | m | characteristic leaf size | veg_params.inp col 6 |
| `/` | `r_s` | no | double | (nvegpts) | s m-1 | stomatal resistance | veg_params.inp col 7 |
| `/` | `zt` | no | double | (zt) | m | full-level heights the voxel k index refers to | prof.inp col 1 |

#### `veg_forcing.nc.inp.NNN`

Root dimensions: `nvegpts`. Global `sig_*` attributes: `sig_itot`, `sig_jtot`, `sig_ktot`, `sig_xlen`, `sig_ylen`; `signature_id` (sha256 of their canonical JSON); further required attributes: `component_signature_id`.

| group | optional | dimensions created in the group |
|---|---|---|
| `/sw` | no | `time_sw` |

`/sw`: the solver aborts if time_sw has more than one entry.

| group | variable | optional | type | dims | units | meaning | legacy source |
|---|---|---|---|---|---|---|---|
| `/sw` | `time_sw` | no | double | (time_sw) | s | time (0: constant) | sveg.inp (length 1) |
| `/sw` | `sw` | no | double | (time_sw, nvegpts) | W m-3 | absorbed shortwave | sveg.inp (first nvegpts values) |

#### `geometry.nc.inp.NNN`

Root dimensions: `nfcts`, `ndim`. Global `sig_*` attributes: `sig_itot`, `sig_jtot`, `sig_ktot`, `sig_xlen`, `sig_ylen`, `sig_geometry_file`, `sig_geometry_sha256`; `signature_id` (sha256 of their canonical JSON).

| group | optional | dimensions created in the group |
|---|---|---|
| `/facets` | no | - |
| `/viewfactors` | yes | `nnz` |

`/facets`: per-facet geometry shared by LES and SEB; `facets` holds today's wall/material type id unchanged; `faca` is required when lEB or lwritefac is on; `svf` is required when lEB is on.

`/viewfactors`: sparse COO view factors (1-based indices), sorted by row, zlib compressed, carrying group attribute `geometry_signature_id` matching the file's `signature_id`; required when lEB is on.

| group | variable | optional | type | dims | units | meaning | legacy source |
|---|---|---|---|---|---|---|---|
| `/facets` | `facets` | no | int | (nfcts) | 1 | facet wall/material type id | facets.inp col 1 |
| `/facets` | `facnorm` | no | double | (nfcts, ndim) | 1 | facet outward unit normal | facets.inp cols 2-4 |
| `/facets` | `faca` | yes | double | (nfcts) | m2 | facet area | facetarea.inp |
| `/facets` | `svf` | yes | double | (nfcts) | 1 | sky view factor | svf.inp |
| `/viewfactors` | `vf_row` | no | int | (nnz) | 1 | sparse view factor receiving facet index (1-based); zlib compressed | vfsparse.inp col 1 / vf.nc.inp |
| `/viewfactors` | `vf_col` | no | int | (nnz) | 1 | sparse view factor emitting facet index (1-based); zlib compressed | vfsparse.inp col 2 / vf.nc.inp |
| `/viewfactors` | `vf` | no | double | (nnz) | 1 | sparse view factor; zlib compressed | vfsparse.inp col 3 / vf.nc.inp |

#### `seb.nc.inp.NNN`

Root dimensions: none. Global `sig_*` attributes: `sig_itot`, `sig_jtot`, `sig_ktot`, `sig_xlen`, `sig_ylen`, `sig_geometry_file`, `sig_geometry_sha256`; `signature_id` (sha256 of their canonical JSON).

| group | optional | dimensions created in the group |
|---|---|---|
| `/materials` | no | `nmaterials`, `nmaterials_p1`, `nmat_layers`, `nmat_nodes`, `name_len` |
| `/init` | yes | `nfcts_p1`, `ntotal_nodes` |

`/materials`: one entry per material (row of factypes.inp); layer stacks are ragged by material with 0-based CSR offsets `matlyr_offset` and `matnode_offset`; `facz0` and `facz0h` live here (not in `/facets`); the solver currently requires uniform `nlayers` across materials and aborts otherwise (variable layers need #313 solver work).

`/init`: initial facet node temperatures (outdoor surface to indoor/deep boundary), ragged per facet with 0-based CSR offset `facnode_offset(nfcts+1)`, carrying group attributes `sig_bldT`, `sig_flrT`, `sig_waterT` matching namoptions; required on cold start when lEB, iwallmom=2, iwalltemp=2 or iwallmoist=2.

| group | variable | optional | type | dims | units | meaning | legacy source |
|---|---|---|---|---|---|---|---|
| `/materials` | `material_id` | no | int | (nmaterials) | 1 | wall/material type id | factypes.inp col 1 |
| `/materials` | `material_name` | no | char | (nmaterials, name_len) | 1 | material name (ASCII) | factypes.inp type comment or type_<id> |
| `/materials` | `faclGR` | no | int | (nmaterials) | 1 | green roof indicator (0 or 1) | factypes.inp col 2 |
| `/materials` | `facz0` | no | double | (nmaterials) | m | momentum roughness length | factypes.inp col 3 |
| `/materials` | `facz0h` | no | double | (nmaterials) | m | heat and moisture roughness length | factypes.inp col 4 |
| `/materials` | `facalb` | no | double | (nmaterials) | 1 | shortwave albedo | factypes.inp col 5 |
| `/materials` | `facem` | no | double | (nmaterials) | 1 | longwave emissivity | factypes.inp col 6 |
| `/materials` | `nlayers` | no | int | (nmaterials) | 1 | number of thermal layers per material | factypes.inp nfaclyrs |
| `/materials` | `matlyr_offset` | no | int | (nmaterials_p1) | 1 | 0-based CSR offset into flat layer arrays | cumulative sum of nlayers |
| `/materials` | `matnode_offset` | no | int | (nmaterials_p1) | 1 | 0-based CSR offset into flat node arrays | cumulative sum of nlayers + 1 |
| `/materials` | `facd` | no | double | (nmat_layers) | m | layer thickness | factypes.inp d1..dL |
| `/materials` | `faccp` | no | double | (nmat_layers) | J m-3 K-1 | layer volumetric heat capacity | factypes.inp C1..CL |
| `/materials` | `faclam` | no | double | (nmat_layers) | W m-1 K-1 | layer thermal conductivity | factypes.inp l1..lL |
| `/materials` | `fackappa` | no | double | (nmat_nodes) | m2 s-1 | node thermal diffusivity | factypes.inp k1..k_{L+1} |
| `/init` | `facnode_offset` | no | int | (nfcts_p1) | 1 | 0-based CSR offset of each facet in facT | cumulative sum of nlayers + 1 per facet |
| `/init` | `facT` | no | double | (ntotal_nodes) | K | initial facet node temperatures | Tfacinit.inp / Tfacinit_layers.inp |

#### `seb_forcing.nc.inp.NNN`

Root dimensions: none. Global `sig_*` attributes: `sig_itot`, `sig_jtot`, `sig_ktot`, `sig_xlen`, `sig_ylen`; `signature_id` (sha256 of their canonical JSON); further required attributes: `component_signature_id`.

| group | optional | dimensions created in the group |
|---|---|---|
| `/sw` | yes | `time_sw`, `nfcts` |
| `/lw` | yes | `time_lw` |

`/sw`: net shortwave radiation per facet; time_sw length 1 means constant (replaces netsw.inp); longer series replaces timedepsw.inp when ltimedepsw is on.

`/lw`: time-dependent sky longwave radiation when ltimedeplw is on (length 1 means constant); namelist skyLW stays for constant forcing when ltimedeplw is off.

| group | variable | optional | type | dims | units | meaning | legacy source |
|---|---|---|---|---|---|---|---|
| `/sw` | `time_sw` | no | double | (time_sw) | s | time (0: constant) | netsw.inp (length 1) / timedepsw.inp row 2 |
| `/sw` | `netsw` | no | double | (time_sw, nfcts) | W m-2 | net shortwave radiation on facets | netsw.inp / timedepsw.inp |
| `/lw` | `time_lw` | no | double | (time_lw) | s | time | timedeplw.inp col 1 |
| `/lw` | `skyLW` | no | double | (time_lw) | W m-2 | downward sky longwave radiation | timedeplw.inp col 2 |
<!-- schema:end -->

## Migrating old cases

```sh
bin/ud_inp2nc [--expnr NNN] [--force] [--remove-text] CASE_DIR
```

Writes the seven files next to `namoptions.NNN` (only those with legacy sources), reads each back and checks it bit-exact. `namoptions` is not edited; the deprecated count and format keys may stay in it (the solver warns) or be deleted.

- An existing file is updated at group level; a group it already holds is not overwritten (exit status 1) unless `--force`, which rewrites the whole file from text.
- `--force` with `--remove-text` is refused if it would drop groups that have no text source (for example setter-written `/surf` or `/lw`).
- `--remove-text` deletes the converted legacy files after the verified write.
- Warnings are printed for height columns that differ from `prof.inp`, a `scalar.inp` ignored because `nsv = 0`, and surplus rows.

From Python: `udbase.convert_legacy_inputs(case_dir, expnr=None, kinds=None, force=False, remove_text=False)`.

## Writing inputs from Python

`udprep` writes the files directly. Profiles, surface fluxes, nudging and sky longwave forcing that you compute yourself go through the setters `prep.forcing.set_profiles`, `prep.timedep.set_surface_fluxes`, `prep.timedep.set_nudging` and `prep.timedep.set_sky_longwave`, described in [Pre-processing](udales-pre-processing.md#supplying-your-own-profiles-surface-fluxes-and-nudging). Any group can be written with `udbase.write_input_groups(case_dir, kind, {"/group": {"variable": array}})`, which validates it against the schema and keeps all other groups. Git can show the files readably after `git config diff.ncdump.textconv "ncdump"` (see `DEVELOP.md`).
