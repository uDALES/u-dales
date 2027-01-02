# Thermo integration tests

Solver tests for the moist thermodynamics, Monin-Obukhov (MO) facet surface and
parametrised radiation. Each test writes a small flat case (16 x 16 x 64,
`thermo_case.py`; the floor is one horizontal facet, by default with the neutral wall
function and no heat or moisture flux), runs `u-dales` and compares the netCDF output
with an independent Python reference. Output is single precision, so tolerances allow
float32 rounding.

Run: `python tests/integration/thermo/test_thermo.py -v [TestClass]`.

## Requirements

- `UDALES_BUILD`: path to the `u-dales` executable (default `build/debug/u-dales`);
  tests skip if it is missing.
- `UDALES_RUNTIME_MODULES`: module list of the stack the executable was built
  with (netCDF, netCDF-Fortran, FFTW, compiler runtime).
- Python with `numpy` and `netCDF4`.
- Up to 4 MPI ranks (`TestDecomposition`). uDALES never oversubscribes; with
  fewer CPUs the run is refused by `tests/integration/mpi_env.py`.

## Test classes

- `TestInitChecks`: the keys removed with the flat-surface scheme and the inlet generator
  (`thls`, `qts`, `z0`, `z0h`, `wtsurf`, `wqsurf`, `wsvsurfdum`, `BCbot*`, `lbottom`; `di`,
  `dti`, `linletRA`, `lstoreplane`, `lreadminl`, `lfixinlet`, `lfixutauin`, `lwallfunc`), one
  per run: the run stops and names the key and its group. Controls: the same case without
  such a key runs, as does a dry case, and a key of the same name in a group the solver does
  not read is left alone. Reference: the documented start-up check.
- `TestBaseState`: the hydrostatic base state from `prof.inp` and `ps`
  (`docs/udales-base-state.md`; #299, #302). In-solver `runmode = 1014`
  (`tests.f90:tests_basestate`): the closed form of a uniform column, the running sums of a
  stratified one, the column of `thermodynamics` against the base state with and without
  two solid levels on the floor (tolerance 1e-12), `ps` and the first pressure step under
  warmer air. A floor raised by two cells (STL plane through the
  Python IBM preprocessing) against the same column on a floor at the domain bottom with
  two levels fewer and the same `ps`: `exnf`, `rhof`, `thl`, `ql` of the fluid levels agree.
- `TestSurfaceSign`: a positive floor flux `bctfz`/`bcqfz` is a downward flux (decision D1).
  Reference: sign of the resulting surface-layer tendency.
- `TestMO`: the Monin-Obukhov facet surface (`iwallmom = 4`) on a flat facet floor
  (`udprep.flat_floor`) in a laminar homogeneous column: `ustar` and the Obukhov length in an
  unstable case (against a Python re-implementation of the MO iteration with the Businger-Dyer
  functions, and against the flux definition of L), the neutral log law, the stress applied in the
  first step (`u*^2 dt / dzf` along the wind), a prescribed `ustin`, the `iwallmoist` start-up
  check, and the slope criterion (a 20 degree facet takes MO, a 60 degree facet the wall function).
  The first level above a horizontal Monin-Obukhov facet: `dthvdz(kb)` is the surface-layer
  gradient (from the recorded u*, L and the prescribed fluxes), and on a floor that is half
  horizontal, half 20 degrees only the horizontal half gets it (the start-up line counts the cells).
  Tolerances 1e-3 relative (float32 records and the drift of the state within a step).
- `TestMOSlopedFacet`: Monin-Obukhov on geometrically sloped facets. A periodic 20 degree ridge STL
  goes through the Python IBM preprocessing (`udprep`, legacy backend; needs `gfortran`, the test skips
  without it), then 3 steps with `iwallmom = 4` on 1 and 2 ranks: `ustar` finite and equal across the
  decompositions (rtol 1e-6), the start-up line counts 4 Monin-Obukhov facets, and the air gains
  `bctfz` x facet area x time (tolerance 3e-3, derivation in the test).
- `TestMOFacetTemperature`: Monin-Obukhov facets with the facet temperature (`iwallmom = 4`,
  `iwalltemp = 2`, the DALES `isurf = 2` analogue) on a flat floor 2 K warmer than the air (fixed,
  `lEB` off), laminar column: L, `wtheta = Cs U (Tfacet - thl)` and `u* = sqrt(Cm) U` against the
  Python iteration on the air state of the last RK substep (mean of the last two records; rtol 1e-4,
  derivation in the class docstring); `iwallmoist = 2` on the green floor (`wq = -moist_flux` with
  `resa = 1/(Cs U)`, `qts = qt + wq/(Cs U)`); a 60 degree facet runs the `iwallmom = 2` wall function
  bit for bit (and differs from the neutral one); the slope split (20 degree facet MO, 60 degree facet
  the `iwallmom = 2` wall function); `lEB` (the facEB `hf` is `-rhof(kb) cp wtheta`, the next MO step uses the EB facet temperature);
  the ridge on 1 and 2 ranks (rtol 1e-6, skips without `gfortran`); the start-up checks of `iwalltemp`/`iwallmoist`;
  a stable facet (2 K colder: L > 0, downward flux, same identities); the first-level `dthvdz(kb)` from the facet-temperature
  state (unstable and stable, rtol 1e-3); and with `lEB` and `iwallmoist = 2` the facEB `ef` is `-rhof(kb) rlv wq`.
  An STL floor off the grid faces (z = 9 m, z0 = 0.5 m), whose c-grid sections use reconstruction points: they get
  no first-level treatment (the start-up line counts 0 cells), `fac_htc = fac_cth` (the MO `Cs`), the air gains
  `dt A wtheta` per step (bound 5e-4) and 1 and 2 ranks agree (skips without `gfortran`).
- `TestMOWarmStart`: warm start with Monin-Obukhov facets (#415). A cold run of 10 fixed steps against a warm start of
  5 steps from its own checkpoint at step 5 (`initd`, `initf`, the per-rank `initm`): every bldump record and every
  restart file at step 10 identical, for `iwalltemp = 1` (moist, prescribed fluxes, with the longwave scheme) and
  `iwalltemp = 2` (green floor evaporating, `iwallmoist = 2`), on 1 and 2 ranks, with the Vreman SGS model and
  `lbuoycorr`, and with the one-equation closure (`iwalltemp = 1` on 1 rank, `iwalltemp = 2` on 2 ranks; its TKE ghost
  planes are in the `initm` files). Without the `initm` files the run warns and differs; an incomplete set aborts.
- `TestMoistWarmStart`: moist warm start without Monin-Obukhov facets and radiation (#421, item 1). The cloudy column
  restarted at step 5 of 10 continues the cold run (`thl`, `qt`, `ql`, `rhof`, `exnf`, the liquid water path; 1e-6
  relative); `lstratstart` from the same checkpoint runs and stays cloudy. Without the re-diagnosis of `presf` and
  `exnf` both are NaN from the first step.
- `TestMO.test_facet_type_flux_overrides_directional_flux`: with `iwalltemp = iwallmoist = 1` a Monin-Obukhov
  facet whose type has a row in `factypeflux.inp` (#409) takes that flux instead of `bctfz`/`bcqfz`, in the applied
  flux (bldump `wtheta`, `wq`) and in its surface layer (the flux definition of L closes with the facet-type fluxes).
- `TestMOFacetTemperature.test_water_facet_saturated_surface`: `iwallmoist = 2` on a Monin-Obukhov water facet
  (walltype in (-30, -20], #446): saturated surface at `waterT`, aerodynamic resistance only,
  `w'qt' = (qsat(Twater) - qt) Cs U`, `qskin = qsat`, as `wallfunheat` applies on water facets under the wall functions.
- `TestCalthv`, `TestCalthvGuard`: `dthvdz` at the surface level is zero; a uniform saturated
  column must not divide by zero.
- `TestBldump`: cloudy-column diagnostics (`ql`, `lwp_bar`) and a dry
  column without moist diagnostics. Reference: Python saturation adjustment of
  the RF01 profiles. The record's `ql` is also recomputed from the same record's
  `thl`, `qt` and `exnf` with the uDALES adjustment (checks `rlv`, the
  bldump timing and that `ql0(k)` belongs to level k, #403).
- `TestRadiation`: `thlprad` for liquid and smoke (`rad_absorber = 'sv'`, also bit-identical to the
  recorded reference `smoke_reference.txt`, see below), `zi_sv`, and the DYCOMS free-troposphere
  term of the `dycoms_rf01` case hook (flux form vs pointwise form, column integral, subsidence balance),
  against the closed-form longwave expressions. A warm start (restart at 5 s, `timerad = 4` s) runs (it
  re-diagnoses `rhof`, `exnf`), updates at its first step and then at 8 s, holding `thlprad` in between; an
  `lstratstart` run with the longwave scheme runs and cools the cloud top.
- `TestCaseHooks`: the `&NAMCASES` registry (unknown names abort, `case_hooks = ''` is a no-op), the
  aborts for required parameters that are not set (including `tstatsdump` with `lbldump`), a namelist read error aborting
  once on all ranks, and the warning for a case group whose hook is not listed
- `TestRandomPerturbation`: the initial noise (`modstartup:randomize_field`, #395) through
  `runmode = 1013` (initial `ins_field` record): bit-identical on 1 and 2 x 2 ranks, uniform
  statistics (mean 0, variance 1/3 of the amplitude squared), white spectrum, independent
  between fields, zero mean on every level (the slab-mean profiles of the perturbed start equal
  those of `lrandomize = .false.`, to float32 output precision, on 1 and 2 x 2 ranks), thl and
  qt noise off by default and on with `randthl`, `randqt` (qt stays non-negative).
- `TestDecomposition`: radiation, the Monin-Obukhov facet floor and moist SGS in a randomised
  short run (`runtime` 2.5 s, `dtmax` 1 s, about 3 steps) on 1, 2 (x) and 4 (2 x 2) ranks. Reference: the serial run.
- `TestSGSOneEqn`: the one-equation SGS model through the in-solver
  `runmode = 1009` (`tests.f90:tests_sgs_oneeqn`), serial, on a synthetic
  stratified state. Kh/Km = 1/Prandtl = 3 where `dthvdz <= 0` and
  `ch1 + ch2*zlt/delta` where `dthvdz > 0` (zlt with `grav/thvf`), interior
  dissipation without the old factor 2, no `e12p(kb)` source (work arrays
  pre-filled with garbage), the DALES first-level sources in hand-set cells above horizontal
  Monin-Obukhov facets (`modibmdata:mocell_*`, at `kb` and at one roof-level cell) and none in the
  other `kb` cells, and a synthetic fully solid level (`thvf = -999`), which must get the
  neutral length scale and no buoyancy source. Reference: the closed-form
  expressions, constants recomputed independently.
- `TestMOKernels`: in-solver `runmode = 1012` (`tests.f90:tests_mo_kernels`): `psim`/`psih` against Businger-Dyer
  and Beljaars-Holtslag reference values, `phim`/`phih`, the `calc_obl_iter` round trip from the bulk Richardson
  number of a known `L`, and `mo_local_update` (the per-section surface of `iwallmom = 4`) at its fixed point: neutral
  `u* = kappa |U| / ln(z1/z0)`, unstable u* with `L = -u*^3 tskin / (kappa g w'thl')`, prescribed `ustin`, the u* floor;
  and `mo_presc_tskin_update` (`iwalltemp = 2`, DALES `isurf = 2`): L recovered from the Richardson number of a known L
  in one update (also with `qskin /= qt`), Cs and u* the drag coefficients of that L, the fluxes closing the flux
  definition of L, neutral, the |U| floor in `Cs U`, `ustin`.
- `TestThermoLevels`: in-solver `runmode = 1011` (`tests.f90:tests_thermo_levels`):
  after `thermodynamics`, `ql0(k)` and `ql0h(k)` are the saturation adjustment of
  `thl0`/`qt0` and `thl0h`/`qt0h` at the same level, cell by cell (#403).
- `TestLstend`: the large-scale subsidence through the in-solver `runmode = 1010`
  (`tests.f90:tests_lstend`), serial. `thl`, `qt`, `sv`, `u` and `v` vary in x,
  `whls` changes sign with height and `lmomsubs` is on. Every cell is compared with
  the DALES dev 075ac4e `lstend` upwind formula, including both kb rules.

`smoke_reference.txt` pins the smoke longwave path exactly (`assert_array_equal`) to
the output of an earlier smoke-specific implementation (Debug build). It
proves that the generic `rad_absorber = 'sv'` path reproduces it. Any later,
intended change to the smoke path, the laminar dry column or the bldump output
breaks it, and a Release `UDALES_BUILD` may differ in the last bit: then retire the test
(or regenerate the fixture from the new code and say so in the commit). Retire it when it is no longer useful.
