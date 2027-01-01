# Boundary conditions

The boundary conditions for uDALES are specified under the `&BC` header in `namoptions.###`.

## Momentum

### Top

Determined by `BCtopm`. Possible values:

- 1: free-slip, i.e. zero flux.
- 2: no-slip, i.e. zero velocity.
- 3: variable vertical velocity (necessary with inflow-outflow lateral boundary conditions).

### Bottom

NB: only relevant if the bottom of the domain is not covered by floor facets. Determined by `BCbotm`. Possible values:

- 1: free slip, i.e. zero flux.
- 2: flux given by wall function involving temperature.
- 3: flux given by neutral wall function.

### Walls

Determined by `iwallmom`. Possible values:

- 1: free-slip, i.e. zero flux.
- 2: flux given by wall function involving temperature.
- 3: flux given by neutral wall function.
- 4: Monin-Obukhov surface layer on the facets whose normal is within `mo_maxslope` (default 30 degrees) of the vertical, so on floors and gentle slopes; the other facets (walls, steep slopes) use the wall function with stability (2) under `iwalltemp = 2` and the neutral wall function (3) under `iwalltemp = 1`.

`iwallmom = 4` is the DALES dev 075ac4e surface layer for prescribed fluxes (`isurf = 4`, or `isurf = 3` with a prescribed friction velocity `ustin > 0` in `&WALLS`), with the Obukhov length computed locally (DALES `lmostlocal = .true.`), per facet section. In each section it takes the air state at the section's reference point (as the other wall functions), the facet roughness lengths `z0`, `z0h` (factypes columns 3 and 4) and the prescribed facet fluxes: `bctfz` for heat, and `bcqfz` for moisture on facets whose type has `lGR = 1` (factypes column 2; in this context the flag only means that the facet exchanges moisture). The drag coefficients use the previous Obukhov length, the new length follows from the bulk Richardson number with the surface `thl` and `qt` diagnosed from the fluxes, `u* = sqrt(Cm) max(|U|, 0.1 m/s)` (at least 0.01 m/s), and the stress is `u*^2` along the tangential wind. A Monin-Obukhov facet takes `bctfz`/`bcqfz` whatever its slope.

With `iwalltemp = 2` the Monin-Obukhov facets take the facet temperature `facT` (layer 1; `Tfacinit.inp`, constant without `lEB`, evolved by the energy balance with `lEB`) as the surface temperature: the DALES dev 075ac4e surface for a prescribed surface temperature (`isurf = 2`, `lmostlocal`; `modsurface:mo_presc_tskin_update`, `modibm:mo_section_tskin`). Per section, the Obukhov length follows from the bulk Richardson number between the air (`thl`, `qt` at the reference point) and the facet (`facT`, `qskin`); with that new length `Cm`, `Cs` give `u* = sqrt(Cm) U` (or `ustin`), `U = max(|U|, 0.1 m/s)`, and the heat flux `Cs U (Tfacet - Tair)` (upward positive). It replaces the wfuno heat flux on the Monin-Obukhov facets only and feeds `fachf`, so `lEB` couples as for any facet; `fac_cth` is `Cs` and `fac_htc` is `Cs U/|utan|` (flux / (|utan| dT), the wfuno definition) on these facets. Moisture on facets with `lGR = 1`: `bcqfz` (`iwallmoist = 1`), or the resistance law (`moist_flux`, as for the other facets) with the aerodynamic resistance `resa = 1/(Cs U)` (`iwallmoist = 2`). The `qskin` of the Richardson number is diagnosed from the previous moisture flux, `qt + w'qt'/(Cs U)` (DALES `isurf = 2` likewise uses the `qskin` of its previous step), and is the air `qt` on facets without moisture exchange. The c-grid sections that carry the heat flux keep their own state; on horizontal facets it is the state of the first-level treatment below (updated once per substep before `subgrid`), on sloped facets wallfunheat updates it. The facet temperature is used as the surface `thl` (no Exner factor), as wfuno does. DALES `thls` is a potential temperature, while `facT` is the temperature of the energy balance and of `qsat(facT)` (the model's Tetens expression at the hydrostatic pressure of the facet's level); the two differ by the Exner factor when the surface pressure differs from `pref0` = 1000 hPa (about 1.3 K at 1015 hPa) and on elevated facets. This convention predates `iwallmom = 4` and is shared with wfuno. On horizontal facets whose c-grid sections use a reconstruction point (the cell centre within `e z0` of a facet that is not on a grid face), the sections get no first-level treatment (that requires `log(dist/max(z0, z0h)) > 1`, which excludes reconstruction points), so wallfunheat updates their state from the air at the reconstruction point and divides by the same tangential wind: `fac_htc = Cs` there (tested with an STL floor at 9 m above a 20 m grid, `TestMOFacetTemperature.test_offset_floor_reconstruction_point`).

Requirements: `libm`, `ltempeq`, `iwalltemp = 1` (prescribed heat flux) or 2 (facet temperature) and, with `lmoist`, `iwallmoist = 1` or 2 (2 only with `iwalltemp = 2`); `z0, z0h > 0` on every Monin-Obukhov facet. Under `iwalltemp = 1` the facet temperature does not follow the prescribed flux, so the steep facets use the neutral wall function, as `iwallmom = 2` already does under `iwalltemp = 1`; under `iwalltemp = 2` they use the wall function with its stability correction (the `iwallmom = 2` path: `mom_transfer_coef_stability`, `heat_transfer_coef_flux`). A start-up line reports how many facets use each. `bldump` (`lbldump`) writes the area means over the Monin-Obukhov sections of `u*`, the Obukhov length (as `1/mean(1/L)`), the surface `thl`, `qt` (diagnosed, or the facet temperature under `iwalltemp = 2`) and the applied surface fluxes `wtheta`, `wq`.

First level above horizontal Monin-Obukhov facets: in the fluid cells that own a c-grid section of a Monin-Obukhov facet whose normal is +z (to within 1e-6; at a roof edge this can be a cell beside the roof), `iwallmom = 4` also applies the DALES first-level treatment of the one-equation SGS model (`loneeqn`; DALES `sgs_surface_fix = .false.`). There the vertical shears in the TKE shear production are the surface-layer gradients `du/dz = u* phim(z1/L) / (kappa z1) u/|U|` (and the same for `v`), and `dthvdz` is the surface-layer gradient built from `dthl/dz = -w'thl' phih(z1/L) / (u* kappa z1)` and `dqt/dz` (fluxes upward-positive), which also enters the buoyancy source and the stable length scale. `dthvdz` in these cells is the surface-layer gradient for every SGS model, so it also enters the Vreman `lbuoycorr` correction and the `dt` field dump (on master it is 0 at `kb`). The Monin-Obukhov state of these cells is computed per c-grid facet section from the cell-centre `thl`, `qt` and horizontal wind (as DALES does per column) with the section distance as `z1`, before the subgrid step of each substep (the DALES order) and, at a cold start, once before the start-up thermodynamics. It is a separate state from that of the u, v, w sections that set the stress; both are identical in a horizontally homogeneous state. A start-up line counts the cells. Cells next to sloped Monin-Obukhov facets and to every other wall keep the general treatment: no TKE source at `kb`, `dthvdz(kb) = 0`, and the interior form above `kb`.

Warm start: the per-section state (Obukhov length, surface `thl`, `qt`, u*, transfer coefficients and fluxes) and the surface-layer gradients of the first-level cells are written to per-rank `initm` restart files (only with `iwallmom = 4`; see [Output files](udales-output-files.md)), and a warm start reads them, re-diagnoses the thermodynamic fields from the restored ones and restores the cold-start values of the ghost level below the first level (the TKE planes from the `initm` files; `thl0` and `qt0` from the first level of `prof.inp` and 0), so with a fixed time step and an unchanged `prof.inp` it continues the run bit for bit. With `ladaptive` the warm start still resets `ekm`/`ekh`, which the time-step limit reads, as every warm start does ([#421](https://github.com/uDALES/u-dales/issues/421)). `lstratstart` does not read the `initm` files: the state starts as on a cold start. Without the `initm` files (a restart written with another `iwallmom`) the state is cold-started (surface values from the first level, `L = -0.1`, the start-up `mo_cells_update`; under `iwalltemp = 2` the surface temperature is the restored facet temperature and only `L` and `qskin` restart) with a warning, and re-converges within a few substeps. Caveats: as with the other wall functions, a section is skipped while its wind is exactly zero. A flat floor of facets for a case without buildings is written by `tools/python/udprep/flat_floor.py`.

### x

Determined by `BCxm`. Possible values:

- 1: periodic
- 2: inflow-outflow, fixed profile
- 3: inflow-outflow, inflow given by time-varying profile from precursor simulation

### y

Determined by `BCym`. Possible values:

- 1: periodic
- 2: inflow-outflow, fixed profile

## Temperature

Global rule: all prescribed boundary fluxes (`wtsurf`, `wqsurf`, `wttop`, `wqtop`, facet `bctf*`/`bcqf*`) are positive in -z, i.e. directed downward (into the surface at the bottom), so a surface heating the air has a negative `wtsurf`.

Only required when `ltempeq = .true.`

### Top

Determined by `BCtopT`. Possible values:

- 1: constant flux given by `wttop`. When `lperiodicEBcorr = .true.` and `wttop` is non-zero, `periodicEBcorr` skips its top-cell volume heat sink so the `(1 - fraction)` share leaves through the lid (matching `wttop = (1 - fraction) * H_proj`, or `(1 - fraction) * bctfz` for a uniform horizontal surface flux over `xlen * ylen`).
- 2: constant temperature given by `thl_top`.

### Bottom

Determined by `BCbotT`. Possible values:

- 1: constant flux given by `wtsurf`.
- 2: flux given by wall function. Temperature of ghost cells below floor facets given by `thls`.

### Walls

Determined by `iwalltemp`. Possible values:

- 1: prescribed flux. A facet whose type is listed in the optional `factypeflux.inp` gets the heat flux of that type [K m/s] (see the facet types in the pre-processing documentation). Otherwise a facet with normal exactly in the -/+ x-direction gets `bctfxm`/`bctfxp`, in the -/+ y-direction `bctfym`/`bctfyp`, and in the +z direction `bctfz`. Any other facet (sloped, or facing down) with no `factypeflux.inp` entry gets zero flux; a start-up line reports how many. A listed type takes both its heat and its moisture flux from the file (it cannot keep the directional value for one of them), and its flux is constant in time: it ignores `timedepsurf.inp`, which varies `bctf*` only.
- 2: flux given by wall function.

Values other than 1 and 2 are rejected at start-up.

## Moisture

Only required when `lmoist = .true.`

### Top

Determined by `BCtopq`. Possible values:

- 1: constant flux given by `wqtop`. When `lperiodicEBcorr = .true.` and `wqtop` is non-zero, `periodicEBcorr` skips its top-cell volume moisture sink so the `(1 - fraction)` share leaves through the lid.
- 2: constant moisture given by `qt_top`.

### Walls

Determined by `iwallmoist`. Possible values:

- 1: prescribed flux, on green (`lGR`) and water facets only. A facet whose type is listed in `factypeflux.inp` gets the moisture flux of that type [kg/kg m/s]. Otherwise a facet with normal exactly in the -/+ x-direction gets `bcqfxm`/`bcqfxp`, in the -/+ y-direction `bcqfym`/`bcqfyp`, and in the +z direction `bcqfz`. Any other facet with no `factypeflux.inp` entry gets zero flux; a start-up line reports how many. A moisture flux listed in `factypeflux.inp` for a type that is neither green nor water is ignored.
- 2: flux given by wall function. This needs the heat transfer coefficient of the temperature wall function, so it requires `ltempeq = .true.` and `iwalltemp = 2`; the run stops at start-up otherwise. Where the heat transfer coefficient times the tangential velocity is zero, the moisture flux is zero.

Heat and moisture fluxes are independent: with `iwalltemp = 2` and `iwallmoist = 1` the moisture flux comes only from `bcqf*` / `factypeflux.inp`.

## Scalars

Only relevant when `nsv > 0`.

### Top

Determined by `BCtops`. Possible values:

- 1: constant flux given by `wsvtop`.
- 2: constant value given by `sv_top`.

### Bottom

NB: only relevant if the bottom of the domain is not covered by floor facets. Determined by `BCbots`. Possible values:

- 1: zero flux.

### x

Determined by `BCxs`. Possible values:

- 1: periodic
- 2: inflow-outflow, fixed profile
- 3: inflow-outflow, inflow given by time-varying profile from precursor simulation
- 4: inflow-outflow, fixed profile imposed only in a narrow strip around the domain's central y-plane; used for demonstration/testing purposes rather than production use.

### y

Determined by `BCys`. Possible values:

- 1: periodic
- 2: inflow-outflow, fixed profile
