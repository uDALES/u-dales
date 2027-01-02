# Changelog

Notable changes to uDALES, newest first. This project uses
[semantic versioning](https://semver.org/); released versions are also tagged on
[GitHub](https://github.com/uDALES/u-dales/releases).

Entries under **Unreleased** are on `master` but not yet in a tagged release.
Changes that alter the meaning, sign, units or location of an output variable,
or that remove or disable a feature, are listed under **Breaking changes** so
that they are easy to find when upgrading.

## Unreleased

### Breaking changes

- **The hydrostatic base state comes from `prof.inp` and `ps`; `thls` and `qts` no longer enter the thermodynamics**
  ([issue #299](https://github.com/uDALES/u-dales/issues/299), [issue #302](https://github.com/uDALES/u-dales/issues/302)).
  Three places read the namelist values before: the floor half level (`thl0h(kb) = thls`, `qt0h(kb) = qts`), the first
  guess of the Exner function (`1 - g z/(cp thls)`) and the pressure step from `ps` to the first level (`thvs`, from
  `thls` and `qts`). Now the floor half level takes the first full level, the first guess is the new base state
  (`src/modbasestate.f90`: a fixed column from the `thl`, `qt` profiles of `prof.inp` and `ps`), and the first pressure
  step uses the slab mean of its own level. `ps` is the pressure at the bottom of the lowest level with fluid cells:
  the domain bottom, unless solid geometry covers the whole floor. See
  [hydrostatic base state](docs/udales-base-state.md).
  Affected: runs with `ltempeq`. Dry runs: the flow is unchanged to the bit (example 101, 40 steps, `thls` 5 K above
  the profile); the hydrostatic pressure moves by about 0.1 Pa. Moist runs with `thls`, `qts` equal to the first level
  of `prof.inp`: round-off (`tests/cases/064`, 60 steps: 1e-12 relative in the velocities; a cloudy column: 8e-8
  relative in `ql`). Moist runs with `thls` away from the air temperature lose that dependence: `thls` 5 K too high
  lowered the liquid water path of the same cloudy column by 0.13 %. The two keys themselves are removed (next entry).
- **The flat-surface scheme is removed: the ground is a facet surface**
  ([#332](https://github.com/uDALES/u-dales/pull/332)). `lbottom = .true.` applied a wall function or a prescribed
  flux on the bottom plane of the domain, a second surface scheme next to the facets. It is gone, with its keys:
  `lbottom` (`&WALLS`) and `BCbotm`, `BCbotT`, `BCbotq`, `BCbots`, `thls`, `qts`, `z0`, `z0h`, `wtsurf`, `wqsurf`,
  `wsvsurfdum` (`&BC`). A `namoptions` that sets one of them stops at start-up with a message that names the key and
  the line; the key is not ignored. Removed code: `modibm:bottom`, `modwallfunctions.f90`, `modsurfdata.f90` (`ps`
  moved to `modbasestate`, the top-boundary values to `modglobal`) and four unused 3-D work arrays.
  Who is affected and what to do:
    - Every case: delete the keys above from `namoptions`. For a case with `lbottom = .false.` (the default) nothing
      else changes: the results are identical to the bit (see the pull request).
    - A case with `lbottom = .true.` needs a floor of facets: `python -m udprep.flat_floor` (in `tools/python`) for a
      flat floor without buildings, or an STL that includes the ground (`stl_ground = .true.`). The roughness lengths
      `z0`, `z0h` go to the floor's facet type in `factypes.inp`; `BCbotm = 3` becomes `iwallmom = 3` and `BCbotm = 2`
      `iwallmom = 2`; `wtsurf`, `wqsurf` become `bctfz`, `bcqfz` (same sign) with `iwalltemp = 1`, `iwallmoist = 1`;
      `BCbotT = 2` with `thls` becomes `iwalltemp = 2` with the floor temperature in `Tfacinit.inp`.
      A neutral channel run both ways (`BCbotm = 3` on master, a `flat_floor` with `iwallmom = 3` here) has the same
      fields to round-off (2e-15 after 21 steps); the horizontally averaged fluxes at the floor level `zm = 0` are
      the fill value -999 instead of 0, as at every level without fluid.
      Two differences of the prescribed facet fluxes: `bcqfz` acts on facets of a type with `lGR = 1` (and on water
      facets) only, and a facet section is skipped while the wind of its cell is exactly zero (the flat-surface
      scheme applied `wtsurf`, `wqsurf` regardless of the wind).
  The `bldump` time series `thls` and `qts` are 0 without Monin-Obukhov facets (they held the namelist values).
  `examples/999` (example 001 with the flat bottom instead of ground facets) is removed; use example 001.
- **The recycling inlet generator is removed.** It could not be switched on: `iinletgen` was in no namelist and its
  initialisation was never called. Removed: `modinlet.f90`, its part of `modinletdata.f90`, and the `&INLET` keys `di`,
  `dti`, `linletRA`, `lstoreplane`, `lreadminl`, `lfixinlet`, `lfixutauin`, `lwallfunc`, which stop a run at start-up
  like the keys above. `&INLET` keeps `Uinf`, `Vinf` and `inletav`. The inflow driver (`idriver`) is not affected.

- **Dense view factors are no longer supported** ([issue #457](https://github.com/uDALES/u-dales/issues/457)).
  With `lEB = .true.` the solver aborts on `lvfsparse = .false.`, or when only `vf.nc.inp.<expnr>` is present, and the
  Python preprocessing always writes `vfsparse.inp.<expnr>`. The default of `lvfsparse` is now `.true.`; the key stays until v3.0.
  Convert an existing dense file with `python -m udprep.convert_view_factors vf.nc.inp.<expnr>` (in `tools/python`) and set the `nnz` it prints.
- **`nnz` must match `vfsparse.inp`.** It was not initialised: a case that left it out read no view factors (or an arbitrary
  number) without any message, so its facets exchanged no longwave with each other. `tests/cases/064` was such a case.
  The solver now aborts when `nnz` differs from the number of entries in the file.
- **The facet energy balance is implicit, with linearised emission** ([issue #457](https://github.com/uDALES/u-dales/issues/457)).
  The facet's own emission is `eps sigma T_n^4 + 4 eps sigma T_n^3 (T_n+1 - T_n)` in a backward Euler step. It replaces the
  explicit emission of [#446](https://github.com/uDALES/u-dales/pull/446) and its automatic shortening of `dtEB`, so `dtEB` is
  used as given. `LWout` in `facEB` is what the facet lost; the other facets received `4 eps sigma T_n^3 (T_n+1 - T_n)` less.
  Affected: every `lEB` run (small changes, see the pull request). The sensible heat flux is still explicit, so `dtEB` must
  stay below about the relaxation time of lightweight outer layers: the solver prints a warning at start-up when it does
  not. See `dtEB` in the namelist overview.

- **The von Karman constant default `fkar` is 0.40 instead of 0.41.** It is now the value used by DALES
  (`fkar = 0.4`), PALM (`kappa = 0.4`) and WRF; the 2.3 % u* gap between uDALES and DALES in the RF01 comparison
  was entirely this constant. `fkar` remains a `&WALLS` input. The inlet generator (`modinlet`) keeps its own
  0.41, which is calibrated together with its Coles wake constants. Affected: every run that does not set `fkar`,
  through the wall functions (`modwallfunctions`, `modibm`), including the Monin-Obukhov facets
  (`iwallmom = 4`, new); for the same roughness length the wall stresses fall by about 5 % (kappa^2 is 0.160 instead of
  0.168). To keep the old behaviour set `fkar = 0.41` in `&WALLS`. Example 303 and the DALES RF01 inputs use the
  recomputed `z0 = z0h = 1.445944e-5 m` (same neutral Cm = 0.0011).
- **The SGS TKE halos are exchanged between MPI ranks** ([issue #405](https://github.com/uDALES/u-dales/issues/405)).
  `modboundary:halos` never called `exchange_halo_z` for `e120` and `e12m`, so with the
  one-equation closure (`loneeqn = .true.`) and `nprocx > 1` or `nprocy > 1` the e12 halo
  cells on inter-rank boundaries kept their initial values for the whole run. The TKE
  diffusion (`diffe`) and the horizontal averages of the closure used them, giving a
  permanent spurious TKE source at the tile edges. Both fields are now exchanged when
  `loneeqn` is set. Affected: every multi-rank run with `loneeqn = .true.` (results change).
  Not affected: Smagorinsky and Vreman runs, and 1-rank runs, which are bit-identical.
- **Initial perturbations use a decomposition-independent hash, and thl/qt noise is
  available** ([issue #395](https://github.com/uDALES/u-dales/issues/395)).
  `modstartup:randomize_field` added one step of a linear congruential generator, seeded
  with the cell's linear index, so the noise was a sawtooth plane wave (58 % of its
  variance at a single wavenumber), and u, v and w received the same number at every cell.
  It is replaced by a splitmix64-style counter-based hash of
  `(irandom, field, iglob, jglob, k)`: uniform, white, independent between fields, and still
  independent of the MPI decomposition. The noise has zero mean on every level (the mean of
  the deviates is removed, from their exact integer sum so that the field stays
  decomposition-independent): the slab-mean profiles, and the bulk velocity that the
  outflow and volume-flow forcings take from the field, are those of the unperturbed start.
  `randthl` and `randqt` (previously ignored,
  default 0 and still 0) now perturb `thl` and `qt` (the m and 0 fields alike, up to `krand`,
  qt capped at its local value so that it stays non-negative). Affected: every case with
  `lrandomize = .true.` (the default) gets different initial velocity noise of the same
  amplitude, so results are no longer bit-identical to earlier versions (statistically
  equivalent). Cases with `lrandomize = .false.` are unchanged.

- **Cloud liquid water `ql0` is now stored at the right level**
  ([issue #403](https://github.com/uDALES/u-dales/issues/403)). `modthermodynamics:thermo`
  declared its `ql` argument from `kb`, while `ql0` is allocated from `kb-1`, so the
  full-level saturation adjustment of level `k+1` was stored in `ql0(k)` (since v2.0).
  The cloud therefore sat one level too low with respect to `thl` and `qt`. The
  half-level `ql0h` (and so the buoyancy term through `thv0h`) was computed at the
  right level, and changes only indirectly, through `presh`/`exnh` (about 1e-4
  relative). Now
  fixed: `thermo` takes assumed-shape arguments with the actual lower bounds. Every
  run with `lmoist = .true.` and any saturated cell changes, through these routes:
  - `ql` itself in field dumps, restart files and the `bldump` files (`ql`, `cfracz`,
    `lwp_bar`, `cfrac`, `qlmax`);
  - the slab means `ql0av`, hence `th0av`, `thvf`, `thvh(kb)`, `presf`/`presh`,
    `exnf`/`exnh` and `rhof`;
  - the moist `dthvdz` of `calthv` (SGS stability and the one-equation buoyancy source);
  - the cloud-water longwave radiation absorber (`iradiation = 2`).
  Dry runs and moist runs that never saturate are unchanged. A warm start from a
  restart file written before this fix carries the shifted `ql0` into the first
  substep's radiation, which is a one-substep transient.
- **Large-scale subsidence acts on the local fields.** `lstend` now applies the
  upwind subsidence term `-whls dphi/dz` to `thl0`, `qt0`, `sv0` (and `u0`, `v0` with
  `lmomsubs`) cell by cell, as DALES dev 075ac4e does, instead of to the slab means
  `thl0av`, `qt0av`, `sv0av`. The mean tendency is the same; the term now also
  advects the fluctuations, which matters at a sharp, wavy inversion (DYCOMS RF01).
  The first level keeps the downward-only treatment (as in DALES). Who is affected:
  runs with a non-zero `wfls` in `lscale.inp`; urban cases (`wfls = 0`) are unchanged
  bit for bit.
- **Latent heat of vaporisation `rlv` is now 2.53e6 J/kg**, the DALES dev 075ac4e
  value. The old 2.26e6 is the value at 100 °C; the atmospheric value is 2.50e6 at
  0 °C and 2.45e6 at 20 °C. 2.53e6 was chosen so that uDALES and DALES use identical
  constants; it is about 3 % above the 20 °C value. It enters the saturation adjustment, `thv`, `dthvdz`, `th0av`
  and the derived constants `rlvi` and `rlvocp`, and through them the latent heat
  flux of green-roof facets in the energy balance (`modEB:updateGR`; the soil-water
  budget uses `rlv*rlvi` and is unchanged) and the psychrometric constant and
  moisture sources of the tree model (`vegetation`, `lmoist` and `ltempeq`). For
  the same `thl` and `qt`, cloud liquid water is about 10-15 % lower than before
  (more in warmer clouds).
  Who is affected: runs with `lmoist = .true.` that form cloud, moist runs with
  trees, and energy-balance runs with green roofs. Dry runs are unchanged. Example 303 (new)
  prescribes `bcqfz = -3.72578241e-5` on its floor facet (115 W/m2 / (1.22 x 2.53e6)).
- **One-equation SGS model (`loneeqn`) aligned with DALES.** Four changes to
  `modsubgrid.f90`, following DALES dev 075ac4e (#401). Who is affected: only runs with
  `loneeqn = .true.` (Vreman and Smagorinsky runs change only through the new
  `Prandtl` default, see the next entry).
  - The turbulent Prandtl number now means `Kh = Km/Prandtl`, as in DALES and as
    the Smagorinsky and Vreman models already used it (`ch = 1/Prandtl`). With
    the default `Prandtl = 1/3`, `Kh = 3 Km` in unstable and neutral cells,
    going to `Km` in strongly stable ones. The model previously used
    `ch = Prandtl`, which gave `Kh = Km/3`: 9 times less SGS heat and moisture
    mixing than intended. No user action is needed, whether or not a case sets
    `Prandtl`: a value set in `&NAMSUBGRID` now means `Kh = Km/Prandtl` in all three
    SGS models. Every one-equation run with `Prandtl = 1/3` (the default; no shipped
    case sets another value) gets 9 times more SGS heat and moisture mixing than
    before.
  - The SGS TKE dissipation no longer carries the extra factor 2 ("added factor
    2. for shear-driven flow"); it is DALES's `-(ce1 + ce2 l/Δ) e^2/(2l)`. The
    near-wall `damp` factor (1 away from walls) is kept.
  - The stable length scale and the buoyancy source use `grav/thvf(k)` (slab
    mean virtual potential temperature) instead of `grav/thvs`, as in DALES. In a
    fully solid slab above `kb` (IBM) `thvf(k)` holds the `-999` fill, so those
    levels use the neutral length scale and no buoyancy source; the fluid cells next
    to such a slab see this through the SGS diffusion of `e12`.
  - The TKE sources at the first level `kb`: there are still none next to the wall
    functions (which set the near-wall state), but they are now set to zero
    explicitly; before, uninitialised memory was added to `e12p(kb)`. Above
    horizontal Monin-Obukhov facets (`iwallmom = 4`, new) they follow DALES, from
    the surface-layer shears; see the [numerics reference](udales-dales-numerics.md).
- **Default turbulent Prandtl number is exactly 1/3** (was 0.333), the DALES value.
  `Kh = Km/Prandtl` was `3.003 Km`; it is now `3 Km`, about 0.1 % less SGS heat,
  moisture and scalar diffusivity. Who is affected: every Smagorinsky, Vreman and
  one-equation run that does not set `Prandtl` in `&NAMSUBGRID`.
- **`wqsurf` is positive downward**, like `wtsurf`, `wttop`, `wqtop` and the facet
  fluxes (`modibm:bottom`; the long-term convention is
  [issue #393](https://github.com/uDALES/u-dales/issues/393)). Before, `wqsurf` alone
  was positive upward. Who is affected: runs that prescribe a non-zero `wqsurf`
  (no shipped case did); change the sign of the input to keep the old flux.
  (`wtsurf` and `wqsurf` were later removed with the flat-surface scheme, see above.)
- **`thls` and `qts` must be set** ([issue #375](https://github.com/uDALES/u-dales/issues/375)).
  `checkinitvalues` aborts when `thls` is unset with `ltempeq` or `lbuoyancy`, or `qts`
  is unset with `lmoist`; dry runs set `qts = 0`. Before, the -1 sentinels entered
  `thvs`, so dry runs had `thvs = 0.392 thls` instead of `thls`. The one-equation
  stable length scale also floors `|dthvdz|` at `eps1`. Who is affected: runs that
  relied on the sentinels (they now stop at start-up), and dry `ltempeq` runs through
  `thvs`.
  (Superseded: `thls` and `qts` were later removed, see above.)

- **Output files and variables renamed; output modules rewritten.** The
  statistics and instantaneous outputs are now written by `out_stats.f90`
  (time- and space-averaged statistics), `out_instants.f90` (fields, slices,
  probes) and `out_write_nc.f90`; `modstatsdump.f90` keeps only the legacy
  `mintdump` and the disabled `tkedump` paths. Files are written **one per
  x-rank** (`<name>.<px>.<expnr>.nc`, covering the rank's whole y-extent)
  instead of one per 2-D pencil; xz-plane output is written per y-rank and
  fully reduced output once. `gather_outputs.sh` was rewritten for the new
  layout. File names:

  | before | now |
  |---|---|
  | `tdump.<px>.<py>.<expnr>.nc` | `stats_t.<px>.<expnr>.nc` |
  | `xytdump.<expnr>.nc` | `stats_xyt.<expnr>.nc` |
  | `xydump.<expnr>.nc` | `stats_xy.<expnr>.nc` |
  | `ytdump.<expnr>.nc` | `stats_yt.<px>.<expnr>.nc` |
  | `ydump.<expnr>.nc` | `stats_y.<px>.<expnr>.nc` |
  | `treedump.<px>.<py>.<expnr>.nc` | `stats_tree.<px>.<expnr>.nc` |
  | `fielddump.<px>.<py>.<expnr>.nc` | `ins_field.<px>.<expnr>.nc` |
  | `islicedump`/`jslicedump`/`kslicedump.<px>.<py>.<expnr>.nc` | `ins_islice.<px>`, `ins_jslice.<py>`, `ins_kslice.<px>.<expnr>.nc` |

  Variable names no longer encode the averaging; the file name does, and the
  same quantity has the same name in every file: `ut`/`uxyt`/`uyt`/`uy` →
  `u`; `upwpt`/`upwpxyt` → `upwp`; `uwxyt` → `uw`; `upuptc` → `upup`;
  `tketc` → `tke`; `thlt` → `thl`; `wpthlpt`/`wthlxyt` → `wpthlp`/`wthl`;
  `usgsxyt` → `usgs`; scalars `sca1t` → `s1`, `sca1psca1pt` → `s1ps1p`,
  `wpsca1pt` → `wps1p`, `sv1sgs` → `s1sgs`; instantaneous `sca1` → `s1`;
  slices `u_kslice` → `u`. Earlier entries in this changelog refer to the
  variables by their former names.
- **`&OUTPUT` namelist.** `tfielddump` is replaced by `tinstantdump`, the
  interval of *all* instantaneous output (fields, slices and probes), and
  `tinstantstart` sets the start of that schedule; a namelist that still
  contains `tfielddump` fails to read. `kslice`, `islice` and `jslice` are
  now lists of `nkslice`, `nislice`, `njslice` planes (several planes per
  direction) and `slicevars` selects the slice variables. `tcheck` moved from
  `&NAMCHECKSIM` to `&OUTPUT`. All example and test cases are updated.
- **Time-averaged statistics on an absolute schedule.** A warm start no
  longer shortens an averaging window: the accumulators restart from zero and
  the next record is written `tstatsdump` seconds later. `stats_xy` and
  `stats_y` are instantaneous spatial averages written every `tsample`, as
  before.
- **Fatal output errors abort all ranks** (`MPI_ABORT`) instead of stopping
  rank 0 and leaving the others waiting.
- **Execute scripts refuse an existing output directory.** `local_execute.sh`,
  `hpc_execute.sh`, `archer_execute.sh` and `ecmwf_execute.sh` (and so
  `ud_run <machine> sim`) now exit with an error when `$DA_WORKDIR/<expnr>`
  already exists, instead of copying the inputs and the executable over it and
  writing the new run next to the old results. To rerun a case, move or delete
  its output directory yourself first. `copy_inputs.sh` no longer creates the
  (empty) output directory of the new case; cases prepared with the previous
  version have an empty output directory that must be removed before the first
  run.

- **SGS flux sign convention.** All subgrid-scale fluxes in the statistics
  output (`usgs*`, `vsgs*`, `wsgs*`, `thlsgs*`, `qtsgs*`, `sv1sgs`–`sv4sgs`,
  `sca1sgs*`–`sca3sgs*`) were previously stored as `+K dphi/dn`, i.e. **minus**
  the physical flux, and were therefore opposite in sign to the resolved fluxes
  written into the same files with the same units. They are now stored as the
  flux itself, `-K dphi/dn`. Any post-processing that compensated for the old
  convention — by negating the SGS term, or by subtracting rather than adding it
  when forming a total flux — must be updated. See
  [Output files](udales-output-files.md) for the explicit definitions.
- **`wsgs` is now a stress, not a tendency.** `wsgs` (and `wsgsyt` in `ytdump`)
  previously held the vertical part of the `w`-diffusion tendency, in `m/s^2`,
  stored at the w-level. It now holds the normal stress
  `tau_33 = -2 K_m dw/dz` in `m^2/s^2`, stored at the **cell centre**. The
  NetCDF grid code changed from `t0mt` to `t0tt` accordingly, so the variable's
  vertical coordinate changed from `zm` to `zt`.
- **`ltkedump` is disabled.** The TKE-budget path never accumulated its budget
  terms, so `tkedump.<expnr>.nc` was written full of zeros. Setting
  `ltkedump = .true.` now aborts the run with an explanatory error rather than
  producing a plausible-looking but meaningless file. Repairing the path is
  tracked in [issue #352](https://github.com/uDALES/u-dales/issues/352).
- **Masked bottom level in SGS profiles.** The w-located xy-averaged profiles
  (`wxy*`, `usgsxy*`, `vsgsxy*`, `thlsgsxy*`) now report `-999.` at the bottom
  level `kb` in IBM runs, consistent with every other fully masked level.
  Previously that level held an unmasked sum over solid points divided by the
  fluid-point count at the top of the domain.
- **Units and metadata corrections** in the statistics NetCDF headers:
  `vsgsxyt` and `vpwpxy` are now `m^2/s^2` (were `K m/s`/`Km/s`); `sv1sgs`–
  `sv4sgs` are now `g/m^2 s` (were `gm/s`); `wqtyt` is now `kg/kg m/s` and
  `wsca1yt`–`wsca3yt` are now `kg/m^2 s` (all were `K m/s`). Placeholder
  `long_name` strings in the TKE-budget header were replaced with the actual
  term names.

### Fixed

- **Moist warm starts without Monin-Obukhov facets and radiation were NaN from the first step**
  ([#421](https://github.com/uDALES/u-dales/issues/421), item 1). The restart files do not hold `presf` and `exnf`,
  and the first substep computes `ql0` from them before they are diagnosed: at zero pressure the saturation adjustment
  divides by a zero temperature. Until [#461](https://github.com/uDALES/u-dales/pull/461) a clamp of that temperature
  to 100 K hid this: `ql0` was finite but wrong for one step. With `lmoist`, `lwarmstart` and `lstratstart` now
  re-diagnose the thermodynamic fields from the restored ones before the first step, as they already did with
  `iwallmom = 4` or `iradiation /= 0`, and the `thl0`, `qt0` ghost level below the first level gets its cold-start
  values back. Dry warm starts are unchanged. The warm-start facet test (`tests/integration/warmstart_facets`)
  compared NaN temperatures as equal within tolerance and passed; it now fails on non-finite values.
- **`inletav` reaches all MPI ranks.** The averaging interval of the free-stream velocity controller (`ifixuinf = 2`)
  is a real number but was broadcast as an integer, so only half of its bytes were sent: on the other ranks it was
  wrong (zero for a value like 100.). Affected: `ifixuinf = 2` on more than one rank.
- **A warm start no longer declares work arrays with undefined bounds.** `readrestartfiles` sized seven arrays of the
  inlet generator by `kbin`, `kein`, which nothing set.
- **Levels without fluid cells hold defined thermodynamic values.** Where solid covers a whole level (a floor raised
  above the domain bottom), the slab means held the fill value -999 of the averaging routine and went into the
  pressure integration as such. With two solid levels on the floor, `rhof` was -1.4e-7 kg/m3 and `exnf` constant at
  those levels; the fluid levels above stayed within single precision of the right column only because that fill value
  makes the pressure step through a solid level nearly zero. The base state now stands in for `thl0av`, `qt0av`,
  `ql0av`, `thvf` and `thvh` at such levels, and `ps` applies at the lowest level with fluid cells by construction.
- **A warm start keeps the facet saturation humidity of the restart file.** With Monin-Obukhov facets or the longwave
  scheme it was recomputed at start-up from the pressure diagnosed then, while the run it continues held the value of
  its cold start (without `lEB`) or of its last energy-balance update. The two agreed only while the pressure of the
  facet's level did not change in time.
- **The saturation adjustment no longer clamps the temperature at 100 K.** The clamp hid the half-level temperature
  that an unset or wrong `thls` produced at the floor ([issue #299](https://github.com/uDALES/u-dales/issues/299)).
- **The `lvoutflowr` outflow correction sums the north outlet plane along `x`**
  ([issue #404](https://github.com/uDALES/u-dales/issues/404), item 1). It called the `y`-sum with a
  slice `vp(ib:je, je, kb:ke)`, which wrote past the `kb:ke` work arrays and gave a wrong outlet flux.
  Affected: runs with `lvoutflowr = .true.` and periodic boundaries.
- **The driver monitor no longer reads `u0` at a fixed `k = 32`.** A precursor run (`idriver = 1`) with
  fewer than 32 levels read out of bounds on every time step. The velocity was only written to
  `monitor<rank>.txt`; the time is still written.
- **`btime` is initialised.** A driven run (`idriver = 2`) read it in `drivergen` before the start-up set it.
- **The start-up noise on `thl` is also applied to the kappa-scheme copy** (`iadv_thl = 7`,
  `randthl > 0`), so the first time step advects the perturbed field.
- `modthermodynamics:thermo` no longer reads the iteration counter `niter` uninitialised
  in the Newton-Raphson saturation adjustment (`lqlnr = .true.`)
  ([issue #400](https://github.com/uDALES/u-dales/issues/400)). `niter` is a diagnostic
  counter only (`nitert` is not used), so results are unchanged.
- `modthermodynamics:calthv`: in a saturated cell where the dry and saturated gradient
  coefficients coincide the moist `dthvdz` divided by zero; it now uses the saturated
  value. Only affects `lmoist = .true.` runs with exactly uniform saturated cells.
- **Facet pressure variance (`pres_flc` in `fac.<expnr>.nc`)** normalised the
  squared mean by the nominal interval `dtfac` instead of the actual output
  window, so windows longer than `dtfac` (a time step that does not divide
  `dtfac`) gave negative variances. Both terms now use the window length. A
  regression test covers the output.
- Cell-centre velocities used by the statistics (`wc`) are computed
  correctly, and the statistics flag gating and window resets are consistent
  after every dump and across restarts.
- The chemistry update of `lchem` is kept: since the fusion of the scalar
  update loop the `svm = sv0` copy ran before `chem`, discarding the
  NO/NO2/O3 update every step (#427). A regression test covers the path.
- **The geostrophic pressure gradient is now applied only with `lcoriol = .true.`**
  (#410). `modstartup` added `om23_gs*vg` and `-om23_gs*ug` to the large-scale
  pressure gradient whether or not the Coriolis force was on, so a run with
  nonzero `ug`/`vg` in `lscale.inp` and `lcoriol = .false.` (and `lprofforc =
  .false.`) was accelerated at a constant `f*|u_g|` (about 1.15e-4 s^-1 times
  `|u_g|` at the default `xlat = 52`). Such runs change; they no longer get
  this spurious body force. Runs with `lcoriol = .true.`, with `ug = vg = 0`
  (the default), or with `lprofforc = .true.` are bit-identical.
- **The f2py preprocessing modules run in double precision.** The IBM
  (`ibm_preproc_f2py`) and direct-shortwave (`directshortwave_f2py`) extension
  modules were compiled with default 4-byte reals while the solver uses
  `-fdefault-real-8`. Geometry, grid coordinates and facet sections were
  therefore computed with about seven significant digits. Facet sections
  lying exactly on a cell face could be assigned to either neighbouring cell
  depending on compiler rounding, small sections near cell faces were lost
  to the 1e-5 m^2 area threshold, and, more seriously, the first cell edge
  (`xt(1) - dx/2`) evaluated in single precision exceeded the 1e-8 bounding-box
  tolerance, so facets touching the `x = 0` or `y = 0` domain boundary were
  rejected as out of bounds and received no facet sections at all (in the
  `997`/`988` test geometry, 105 ground facets covering 5% of the surface).
  Both modules are now built with `-fdefault-real-8 -fdefault-double-8`, their
  signatures declare `real(kind=8)`, and the Python callers pass float64 arrays.
  The flux-point selection in `matchFacetsCells` now treats candidate scores
  that agree to within a relative 1e-6 as tied and takes the first, as the
  MATLAB implementation's `max()` does; in double precision, mirror-image
  candidates (the cells above and below a section on a horizontal cell face)
  otherwise differ in the last bit and the choice was decided by round-off.
  Rebuild the preprocessing tools
  (`tools/build_preprocessing.sh <system> preprocessing_tools`) after updating.
- **Preprocessing x/y grids are built by index, like the solver.** `udprep`
  built `xm`, `xt`, `ym`, `yt` with `np.arange` and a float step, which returns
  `itot+1` points for some `xlen/itot` pairs (for example 120 cells over 5.5 m)
  and so put an extra face at the domain top. They now come from
  `udgrid.horizontal_grid`, the same `(i-1)*dx`, `+dx/2` construction as
  `modglobal.f90`, as the z-grid already did since #388.
- **Prescribed facet heat and moisture flux (`iwalltemp = 1`, `iwallmoist = 1`).**
  `wallfunheat` only assigned the prescribed flux (`bctf*`, `bcqf*`) to facets
  facing exactly `+x`, `-x`, `+y`, `-y` or `+z`; any other facet (sloped, or
  facing down) was left with the flux of the previously processed section, or
  an undefined value, which also entered the total heat and moisture flux and
  the facet energy balance. Such facets now get the flux of their facet type
  when the new optional `factypeflux.inp.<expnr>` lists it (`wallid`, heat flux
  [K m/s], moisture flux [kg/kg m/s]; `factypes.inp` is unchanged and still read
  as before), otherwise `bctf*`/`bcqf*` by direction as before, otherwise zero,
  and a start-up line reports how many facets have no prescribed flux when a
  prescribed flux (including `ltimedepsurf`) is nonzero. The heat and moisture
  fluxes of a section now use separate variables, and the remaining unset paths
  are defined: with `iwallmoist = 2` the moisture flux is zero where the heat
  transfer coefficient times the tangential velocity is zero.
  `iwalltemp` or `iwallmoist` other than 1 or 2, and `iwallmoist = 2` without
  `ltempeq = .true.` and `iwalltemp = 2`, now stop at start-up. Python
  pre-processing writes the new file with `IBMSection.write_factypeflux`.
  Who is affected: (1) runs with non-grid-aligned or downward-facing facets and
  a nonzero `bctf*`/`bcqf*` change (those facets previously got an arbitrary
  flux); (2) runs with `iwalltemp = 2`, `lmoist` and the default `iwallmoist = 1`
  change on green facets that are sloped or face down: they previously received
  the section's wall-function heat flux as a moisture flux, now zero (or the
  `bcqf*`/`factypeflux.inp` value); (3) `iwalltemp = 1` with `iwallmoist = 2`
  no longer lets the moisture flux leak into the heat flux of unmatched facets,
  and now stops at start-up because `iwallmoist = 2` needs `iwalltemp = 2`;
  (4) Debug builds that trap uninitialised reals aborted on these facets.
  Runs with `iwalltemp = 1`, `iwallmoist = 1` (or no moisture) and all
  prescribed fluxes zero are unchanged. See #409.
- The SGS statistics no longer read uninitialised data at the top level
  `ke+kh`, and all SGS output arrays are zeroed before use.
- The 3-D `sv1sgs`–`sv4sgs` output in `tdump` is now masked with `IIw`, so solid
  and wall-adjacent faces report `-999.` instead of an interior-formula value
  the solver never applied.
- `upwpxy`, `vpwpxy` and `wpthlpxy` report `-999.` at masked levels instead of
  the product of two sentinels (`-999000`).
- Several latent bugs inside the (disabled) TKE-budget path were repaired so
  that it is correct if revived: the mean rate-of-strain was a scalar reused
  across the whole domain, the vertical SGS transport term paired the `w`-based
  fluxes with the mean `v`, a shear-production term was double-counted, and a
  four-point average varied the wrong index.
- **A warm start with convective outflow reproduces the continuous run.** The
  boundary call before the time loop also applied the convective outlet
  update, a time integration with the Runge-Kutta coefficient `dt/(4 - rk3step)`,
  with `rk3step = 0`: a spurious quarter step on the restarted ghost cells (up
  to 5e-4 of a plume peak, decaying over the convective time scale of one
  cell). The update now runs only inside the time loop (#436). The warm-start
  outflow test compares the restarted and the continuous run at matching
  times with a round-off tolerance.
- **A warm start of an in/outflow run with a profile inlet reproduces the
  continuous run.** With `luvolflowr` the convective outlet velocity is the
  start-up bulk velocity `ubulk`. The cold start integrates the inlet profile,
  but the warm start took the domain-averaged `u0` at the restart and left
  `vbulk` to the fallback from the mean field, so the outlet ran at a
  different speed after the restart and the differences grew from the inlet
  towards the outlet (#451). The warm start now rebuilds the inlet profile on
  the inlet rank from one interior row over the interior levels (the ghost
  level `ke+1` no longer leaks into `thlprof`), broadcasts it to all ranks,
  and for a profile inlet (`BCxm = 2`) integrates it as the cold start does.
  Driver restarts take the bulk velocity from the horizontal mean field; the
  slab sum used before divided the global sum by the local column count, so
  with more than one rank in x the outlet velocity was scaled by `nprocx`.
  The warm-start outflow test now also compares a profile-inflow warm start
  with the continuous run on one and on two ranks in x.
- **`sv_top` is allocated on a warm start of an in/outflow run.** Neither the
  `lper2inout` nor the `linoutflow` warm-start branch allocated it, so a run
  with `BCtops = 2` read an unallocated array and crashed (#450).
- **A warm start of a y-profile inflow run (`BCym = 2`) reproduces the
  continuous run.** The in/outflow warm start rebuilt every inlet profile from
  the west column, which for an inlet in y is an interior column, so the south
  inlet imposed a wrong profile for the rest of the restarted run (#453). When
  the only profile inlet is in y the profiles are now rebuilt from the south
  row on the ranks that hold it and broadcast, and `vbulk` is their depth
  integral as on a cold start. The warm-start outflow test gains a y-profile
  inflow cold-versus-warm case on one and on two ranks in y.
- **The south profile inlet (`BCym = 2`) sets its ghost cells consistently
  for every variable.** The moisture ghost row looped over `jb - 1 .. ie + 1`
  instead of `ib - 1 .. ie + 1`, and the one-equation SGS TKE ghost was mirrored
  about its own previous value instead of the first interior cell, so with
  `loneeqn = .true.` the inlet TKE alternated about the profile rather than
  enforcing it (#455). Both now follow the x-inlet convention
  `(phi(jb-1) + phi(jb))/2 = profile`. A new regression test checks the inlet
  ghost rows of `e120` and `qt0` in the restart file against the profiles.

### Added

- `src/modbasestate.f90`: the hydrostatic base state (`thl_b`, `qt_b`, `thv_b`, pressures and Exner functions), built
  at every start from `prof.inp` and `ps`; the start-up log reports the pressure anchor. Documentation:
  [hydrostatic base state](docs/udales-base-state.md). In-solver test `runmode = 1014` (`tests.f90:tests_basestate`)
  and `TestBaseState` in `tests/integration/thermo`.
- **`lfftwmeasure` in `&DYNAMICS`** ([issue #399](https://github.com/uDALES/u-dales/issues/399)), default
  `.true.`. With `.false.` the Poisson solver (`ipoiss = 0`) plans its FFTW transforms with `FFTW_ESTIMATE`
  instead of `FFTW_MEASURE`, so two runs of the same executable on the same case are identical to the bit.
  `FFTW_MEASURE` picks the plan by timing at start-up, and the pick can differ from run to run.
- **Monin-Obukhov surface layer on facets** (`iwallmom = 4` in `&WALLS`, with the new inputs
  `mo_maxslope` and `ustin`; `modsurface:mo_local_update`, `modibm:wallfunmom`), ported from DALES
  dev 075ac4e (`isurf = 4`, or `isurf = 3` with a prescribed friction velocity `ustin > 0`) with the
  Obukhov length computed locally (DALES default `lmostlocal = .true.`), per facet section. Facets whose
  normal is within `mo_maxslope` (default 30 degrees) of the vertical use it, from the air state at the
  section's reference point (the interpolation of the other wall functions), the facet `z0`/`z0h` and the
  prescribed facet fluxes: the per-type values of `factypeflux.inp` when the facet type has a row there (#409),
  else `bctfz` and `bcqfz` (the latter on facets whose type has `lGR = 1`, i.e. that exchange moisture, and on
  water facets); such a facet takes these fluxes whatever its slope. With `iwalltemp = 2` the
  Monin-Obukhov facets instead take the facet temperature as the surface temperature, the DALES `isurf = 2`
  analogue (`modsurface:mo_presc_tskin_update`, `modibm:mo_section_tskin`): L from the bulk Richardson number
  between the air and the facet, `u*^2 = Cm U^2`, heat flux `Cs U (Tfacet - Tair)` (upward), which feeds the
  energy balance (`lEB`) unchanged; moisture the prescribed facet flux (`iwallmoist = 1`) or the resistance law with
  `resa = 1/(Cs U)` (`iwallmoist = 2`; on water facets the saturated surface with the aerodynamic resistance only, #446). Steeper facets and walls use the wall function with its stability
  correction (the `iwallmom = 2` path) under `iwalltemp = 2`, and the neutral log-law wall function under
  `iwalltemp = 1` (as `iwallmom = 2` does there). Requires `libm`, `ltempeq`, `iwalltemp = 1` or 2, with
  `lmoist` `iwallmoist = 1` or 2 (2 only with `iwalltemp = 2`), and `z0, z0h > 0` on the Monin-Obukhov facets;
  a start-up line counts the Monin-Obukhov and wall-function facets. `bldump` writes the area means over the
  Monin-Obukhov sections (`ustar`, `obl` as `1/mean(1/L)`, the diagnosed surface `thls`, `qts`, and the applied
  surface fluxes `wtheta`, `wq`, upward positive). A
  warm start with a fixed time step continues the run it restarts from bit for bit
  ([issue #415](https://github.com/uDALES/u-dales/issues/415)), provided `prof.inp` is unchanged:
  the per-section state (L, `tskin`, `qskin`, u*, the transfer coefficients and fluxes), the surface-layer
  gradients of the first-level cells and, with the one-equation closure, the TKE ghost planes below the first
  level are in per-rank `initm<ntrun>_<px>_<py>.<expnr>` restart files, written only with `iwallmom = 4` (the
  other restart files are unchanged); the thermodynamic fields the restart files do not hold (`presf`, `exnf`,
  `rhof`, `thv0h`, `dthvdz`, ...) are re-diagnosed from the restored fields, and the `thl0`, `qt0` ghost level
  below the first level gets its cold-start values (first `prof.inp` level, 0) back. With `ladaptive` the warm
  start still resets `ekm`/`ekh`, which the time-step limit reads, so the time step can differ (a limit shared with
  every warm start, [issue #421](https://github.com/uDALES/u-dales/issues/421)). A warm start from a restart
  without `initm` files (written with another `iwallmom`) starts the Monin-Obukhov state as a cold start does,
  with a warning; an incomplete set aborts. `lstratstart` does not read the `initm` files: the Monin-Obukhov state
  starts as on a cold start. In the cells directly
  above horizontal Monin-Obukhov facets (normal +z; strictly: the cells that own a section of such a
  facet) the one-equation SGS TKE sources and `dthvdz` use the
  Monin-Obukhov surface-layer gradients, the DALES first-level treatment (`modibm:mo_cells_update`, evaluated
  before `subgrid` as in DALES); sloped Monin-Obukhov facets and all other walls keep no TKE source at `kb`.
  `dthvdz` in these cells is the surface-layer gradient for every SGS model, so it also enters the Vreman
  `lbuoycorr` correction and the `dt` field dump. Start-up checks: `iwallmom` must be 1 to 4, `ustin >= 0`;
  Monin-Obukhov sections with `log(dist/max(z0, z0h)) <= 1` are skipped; a rank-0 warning reports
  Monin-Obukhov facets that are within 1e-3 of horizontal but not within 1e-6 (they get no first-level treatment).
  Off by default (`iwallmom = 2`); other runs are bit-identical. `tools/python/udprep/flat_floor.py` writes the IBM
  inputs of a flat floor made of facets (`--tfacinit` also writes `Tfacinit.inp`). Example 304 (dry convective
  boundary layer over a floor of fixed temperature, `iwalltemp = 2`) validates the facet-temperature path against
  DALES `isurf = 2`.
- **Parametrised longwave radiation** (`&NAMRADIATION`, `iradiation = 2`; `modradiation`,
  `modraddata`), DALES `radpar`: cloud-water absorber `rad_absorber = 'ql' | 'sv'`
  (`rad_absorber_sv`), optics `rka`, `dlwtop`, `dlwbot` and `timerad`. `rka` and `dlwtop` (or `dlwbot`)
  have no defaults (0) and `iradiation = 2` aborts without them. Off by default (`iradiation = 0`).
  A warm start or `lstratstart` re-diagnoses `rhof` and `exnf` before the first update
  (`modthermodynamics:thermodynamics` with `lrestart`), updates the tendency at its first step (`thlprad` is not
  in the restart files) and then follows the `timerad` grid (multiples of `timerad`, with a relative tolerance of
  1e-6 for the accumulated time) of the run it continues.
- **Case hooks** (`src/modcases.f90`, `&NAMCASES case_hooks`): case-specific physics
  lives in `src/cases/` and is switched on by name at run time instead of by switches in
  the core modules; see `docs/udales-case-hooks.md`. Hook points: init, radiation,
  forcing, stats; without hooks the results are bit-identical. First hook:
  `dycoms_rf01` (`&NAMCASE_DYCOMS dycoms_D, dycoms_qt_thres`), the DYCOMS-II RF01
  free-troposphere radiation term, computed as the divergence of the analytic flux between cell
  faces (finite at the inversion, conserves the column integral).
- **`bldump` diagnostics** (`lbldump`, `tstatsdump`, `zi_qt_thres`, `zi_sv_index`, `zi_sv_thres` in
  `&OUTPUT`; `modbldiag`, called from `modstatsdump`): `bldump_t.<expnr>.nc` (liquid water path, cloud
  cover, boundary-layer heights, `wmax`, `qlmax`, `ustar`, `obl`, `thls`, `qts`, first-level `u`, `v`) and
  `bldump_z.<expnr>.nc` (slab-mean profiles). Instantaneous samples every `tstatsdump` from `tstatstart`
  on, at the end of the time step, after
  `thermodynamics`, so `ql`, `rhof`, `exnf` and the slab means belong to the same state as
  `thl`, `qt` and `w`. The tracer boundary-layer heights `zi_sv` (`zi_sv_index`, `zi_sv_thres`) and
  `zi_qt` (`zi_qt_thres`) are written only when set. Off by default; the solution itself is unaffected.
  `bldump` replaces the `&NAMTHERMOSTAT` diagnostics of earlier development versions of this branch
  (`lthermostat`, `tthermostat`; the group was never in a release): a leftover `&NAMTHERMOSTAT` group in
  `namoptions` aborts at start-up with a message pointing to `lbldump` and `tstatsdump`.
- `fieldvars = 'dt'` writes `dthvdz` to the instantaneous field output (`ins_field`).
- **Initial `thl` and `qt` noise** (`randthl`, `randqt`; see Breaking changes, issue #395).
- **Examples 301 (BOMEX), 302 (smoke cloud, scalar radiation absorber) and 303 (DYCOMS-II RF01)**, on a
  floor made of one horizontal facet with the Monin-Obukhov facet surface (`iwallmom = 4`), with
  the DALES comparison tooling in `tools/python/examples/dales_cases` (input converter,
  `compare_dales.py`, DALES input sets and patches); results in each example's `RESULTS.md`.
- **Tests**: in-solver runmodes 1009 (`tests_sgs_oneeqn`: one-equation SGS closure and TKE
  sources), 1010 (`tests_lstend`), 1011 (`tests_thermo_levels`: `ql0` level, #403), 1013 (cold
  start, write the initial `ins_field` record and stop), 1012 (`tests_mo_kernels`:
  Monin-Obukhov kernels and the per-section surface update), driven by `tests/integration/thermo/test_thermo.py` (includes the
  1-rank against multi-rank check of the e12 halos, and the Monin-Obukhov facet floor: u* and L
  against the analytic values in a neutral and an unstable case, the applied stress, prescribed u*, and
  the slope criterion).
- **Module hygiene for the new modules**: `modsurface`, `modradiation`, `modraddata`,
  `modbldiag`, `modcases` and `case_dycoms_rf01` are private by default with explicit
  public lists; configuration and namelist read errors in them abort all ranks through
  `modmpi:abort_all_ranks`, after one message from rank 0 (this includes the new start-up
  checks in `checkinitvalues`); `iradiation = 2` also rejects negative `timerad`, `dlwtop`,
  `dlwbot`; a case namelist group whose hook is not in `case_hooks` gives a warning.

- **Time-averaged statistics on selected planes.** `ltislicedump`,
  `ltjslicedump`, `ltkslicedump` write the full `stats_t` variable set only on
  the planes `islice(1:nislice)`, `jslice(1:njslice)`, `kslice(1:nkslice)`
  (`stats_tislice`, `stats_tjslice`, `stats_tkslice`), independently of
  `ltdump`.
- **Point probes.** `lprobedump` writes the `probevars` variables at the
  `nprobe` grid points listed in `probe.inp.<expnr>` (one header line, then
  `i j k` per line) to `ins_probe.<expnr>.nc`; `copy_inputs.sh` copies
  `probe.inp`.
- **Gapped averaging schedule.** `tstatsgap > 0` writes the time-averaged
  statistics at `tstatstart + n*(tstatsdump + tstatsgap)`, each record the
  mean of the `tstatsdump` seconds preceding it, with no sampling in the gap.
  The schedule is kept across warm starts.
- **New output quantities.** Air temperature `tha` (`ltempeq`), relative
  humidity `rh` (`ltempeq` and `lmoist`), hydrostatic absolute pressure
  `pabs` and liquid water `ql` in the statistics files and, through the
  `ta`, `rh`, `pa`, `ql` labels of `fieldvars`/`slicevars`/`probevars`, in the
  instantaneous files. `fieldvars` also accepts the divergence of the
  corrected velocity and its terms (`di,ux,vy,wz`), the pressure correction
  and predicted velocities of the last substep (`pd,pu,pv,pw`) and the
  Poisson right-hand side and its terms (`rs,du,dv,dw`), all computed at
  output time.
- **Pedestrian-level wind speed.** `ws_local`, the time-mean horizontal wind
  speed at `receptor_height` (or at each of `receptor_heights`), and `ws_10`
  at z = 10 m, in `stats_t` and as full xy-planes in `stats_tkslice`.
- **Water-body facets.** Facets with wall types in (-30, -20] are treated as
  open water with a fixed anchor temperature `waterT` (`&ENERGYBALANCE`;
  negative falls back to `flrT`); see [Water bodies](udales-water-bodies.md).
- **Namelist input refactor.** Namelists are read in `in_readnamelists.f90`
  (before the domain decomposition is set up) and sparse `(i, j, k)` input
  files in `in_readsparsefiles.f90`. A round-trip test mode writes the
  namelists back for `tests/integration/input`, which also checks that every
  namelist variable is broadcast and described in
  `docs/schemas/udales_input_schema.json`. New entry points in `bin/`:
  `ud_run` (run or gather a case on any supported machine), `ud_nml2json`,
  `ud_nml2v3`, `ud_testenvironment`.
- **Thermal-comfort post-processing** (`tools/python/udcomf`): one command,
  `tools/ud_run_thermal_comfort.sh <case> [l|f|c] [common|icl|ecmwf] -- --heights ...`
  (or `ud_run_thermal_comfort.py`), takes a finished case from `stats_t` (or
  `stats_tkslice`) and `facEB` to MRT, UTCI, PET and WBGT at the requested
  receptor heights, optionally merging the outputs of several restarted
  segments first. Physical and sensor constants live in
  `comfort_defaults.json`. See `tools/python/examples/thermal_comfort/`.
- `isolarpos` (`&INPS`) selects the solar-position algorithm of the
  preprocessing and post-processing (1 = built-in NREL SPA port, 2 = pvlib).
- Tests reorganised into `tests/integration`, `tests/regression`,
  `tests/system` and `tests/unit`, driven by `tests/test_suites.yml`.
- **Preprocessing on ECMWF HPC2020, and a test suite that survives the
  terminal.** `tools/write_inputs.sh` takes a fourth argument, the system
  (`common`, `icl` or `ecmwf`), and a new start mode `f` that runs the
  preprocessing in the foreground and returns its exit code. With `c ecmwf` it
  submits a Slurm job (`PREPROC_ACCOUNT`, `PREPROC_QOS`, `PREPROC_WALLTIME`,
  `PREPROC_MEM`), next to the existing PBS job for `icl`.
  `tests/system/ud_test_preprocess.sh` accepts `--system ecmwf` (or the bare
  system word): on `common`/`icl` it now detaches from the terminal and writes
  its console output to `logdir/test_inputs.console.log` (`--foreground` to
  opt out); on `ecmwf` it submits the whole suite as one Slurm job. Each case is
  preprocessed in the foreground, so failures are detected from the exit code.
- **Facet-size uniformisation in the Python preprocessing.** With
  `lfacetuniform = .true.` (namelist `&INPS`), `udprep` first rebuilds the STL
  so that facet areas fall within a band around a target area: facets above the
  band are split and coplanar facets of the same type below it are merged, with
  the geometry, the creases, the facet types and the mesh conformity preserved.
  The result is written to `<stem>_uniform.stl` (plus facet types, a face map
  and a JSON sidecar), `stl_file`/`types_path` are pointed at it, and the
  original STL is left untouched. Options `facet_target_edge`,
  `facet_size_band`, `facet_allow_split`, `facet_allow_merge` and
  `facet_count_max`; the default target keeps the facet count about the same.
  The per-patch work runs in up to `nompthreads` worker processes.
  Also available as `udgeom.uniformize_facets` (`workers=`). See
  [Pre-processing](docs/udales-pre-processing.md#facet-size-uniformisation).
- `udprep` now refuses an existing `facets.inp` whose facet count does not
  match the geometry instead of silently reusing it, and `Section.save_param`
  updates a preprocessing-only variable (such as `stl_file`) in the namelist
  block where it already appears instead of appending a new `&INP` block.
- `docs/udales-output-files.md` now documents the SGS flux definitions, their
  sign convention, and the fact that the SGS statistics carry **no** surface or
  wall-model contribution, so the total-stress profile does not close at the
  wall ([issue #353](https://github.com/uDALES/u-dales/issues/353)).
- New experimental test suite `tests/integration/sgs_statistics` (`runmode`
  1006) validating the SGS fluxes against a manufactured solution on a
  stretched vertical grid, against the solver's own diffusion tendencies, and
  against the sign convention, on a new fixture `tests/cases/300`.
