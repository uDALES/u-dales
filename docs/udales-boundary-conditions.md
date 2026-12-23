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

### x

Determined by `BCxm`. Possible values:

- 1: periodic
- 2: inflow-outflow, fixed profile
- 3: inflow-outflow, inflow given by time-varying profile from precursor simulation
- 4: nested in a parent simulation (`BCxm_nesting`). Both x faces are imposed from the parent's boundary data and a relaxation zone inside them; the convective outflow is not used. Requires `lnesting = .true.` (otherwise the run stops), `ipoiss = 0` (`POISS_FFT2D`) and `nest_lateral(1:2)` both `.true.`. Unlike the other inflow-outflow options it does not force `BCtopm = 3`: the lid keeps its own condition (see [Nesting](udales-nesting-design.md) and the [file and interface contract](udales-nesting-spec.md)).

### y

Determined by `BCym`. Possible values:

- 1: periodic
- 2: inflow-outflow, fixed profile
- 3: nested in a parent simulation (`BCym_nesting`), as `BCxm = 4` but for the two y faces; requires `lnesting = .true.` and `nest_lateral(3:4)` both `.true.`.

`BCxm = 4` and `BCym = 3` may be used independently, but a nested run needs at least one of them. The nesting namelists (`&NESTING`, `&NESTPARENT`), the input file `nesting.inp.<expnr>.nc` and the parent-side output are described in the [nesting design](udales-nesting-design.md) and [nesting specification](udales-nesting-spec.md). On a nested direction the scalars (temperature, moisture, passive scalars) are also taken from the parent if the nesting file is schema 4; with a file of schema 1-3 the scalars are not nested: the child's own scalar boundary conditions (profile inlet, convective outflow) apply and `nesting_init` prints a WARNING.

## Temperature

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

- 1: constant flux given by `bctfxm`/`bctfxp` for facets with normal in -/+ x-direction, `bctfym`/`bctfyp` for facets with normal in -/+ y-direction, and `bctfz` for facets with normal in +z direction.
- 2: flux given by wall function.

## Moisture

Only required when `lmoist = .true.`

### Top

Determined by `BCtopq`. Possible values:

- 1: constant flux given by `wqtop`. When `lperiodicEBcorr = .true.` and `wqtop` is non-zero, `periodicEBcorr` skips its top-cell volume moisture sink so the `(1 - fraction)` share leaves through the lid.
- 2: constant moisture given by `qt_top`.

### Walls

Determined by `iwallmoist`. Possible values:

- 1: constant flux given by `bcqfxm`/`bcqfxp` for facets with normal in -/+ x-direction, `bcqfym`/`bctfyp` for facets with normal in -/+ y-direction, and `bcqfz` for facets with normal in +z direction.
- 2: flux given by wall function.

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
