# Input parameters

Below we specify the input parameters in the `namoptions` file of your experiment.

## Schema Tooling

The complete JSON schema with parameter definitions, types, defaults, and validation rules is available in [`schemas/udales_input_schema.json`](schemas/udales_input_schema.json). It is intended for tooling, editor support, and validation of machine-generated representations of the namelist interface. Runtime input remains namelist-based.

Tools may represent the namelist structure in JSON like this:

```json
{
  "RUN": {
    "iexpnr": 1,
    "runtime": 100.0,
    "lwarmstart": false
  },
  "DOMAIN": {
    "itot": 64,
    "jtot": 64,
    "ktot": 64
  }
}
```

<!--
This list refers to the original code-base [DALES](https://github.com/dalesteam/dales). The latest version of the namoptions overview of DALES is documented [here](https://github.com/dalesteam/dales/blob/master/utils/doc/input/Namoptions.pdf).
-->
## Namelist RUN

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| iexpnr | 000 | Three digit integer. | Experiment case number | - |
| lwarmstart | .false. | .true. or .false. | If .true. the simulation continues from the restart set named by `startfile`: the `initd` flow fields, and by default also the `inits` scalar fields (`lreadscal`) and the `initf` facet state (`lreadfacT`); with `iwallmom = 4` also the `initm` Monin-Obukhov state. | - |
| lstratstart | .false. | .true. or .false. | Read the flow fields from the restart set named by `startfile` as for a warm start, then overwrite the temperature and humidity profiles from `prof.inp.<expnr>`. Scalar and facet restart files are not read: scalars start from `scalar.inp.<expnr>` and facets from `Tfacinit*.inp.<expnr>`. | - |
| startfile | '' | 'initd00001234_xxx_xxx.000'| Name of restart file, the last three digits should match iexpnr. | - |
| lreadfacT | .true. | .true. or .false. | On a warm start, read the facet state (wall temperatures, soil moisture, humidity, energy-balance interval) from the matching `initf<ntrun>.<expnr>` restart file; `Tfacinit.inp.<expnr>` is then not read, and a missing or mismatched file aborts the run. Set to .false. to re-seed the facet temperatures from `Tfacinit.inp.<expnr>` (or `Tfacinit_layers.inp.<expnr>` with `lfacTlyrs`) instead. | - |
| runtime | 300 | > 0 | Simulation time. | [s] |
| trestart | 10000. | 0 < trestart < runtime | Time at which restart files are written, trestart > runtime will prevent restart files being written.  | [s] |
| dtmax | 20 | > 0 | Maximum allowed numerical integration timestep. With `ladaptive = .false.` it is the fixed time step; `runtime` should then be a multiple of it. | [s] |
| ladaptive | .false. | .true. or .false. | Switch for adaptive time-stepping, .true. recommended. | - |
| courant | -1 (set at start-up: 1.5 for `iadv_mom = 2`, otherwise 1.4; reduced to 1.1 when kappa or upwind advection is used) | > 0 | Courant number limit of the adaptive time step. uDALES measures it as the L1 sum `(|u|/dx + |v|/dy + |w|/dz) dt`, DALES as the L2 norm `sqrt((u dt/dx)^2 + ...)` with default 1.0 (0.7 for kappa and sixth-order advection), so the same number gives a shorter step in uDALES, and DALES's Galilean shift (`cu`, `cv`) has no uDALES equivalent: the same case needs a smaller uDALES `courant` to get the DALES step. The DALES-validation cases 301-303 set it explicitly (see their READMEs). | - |
| diffnr | 0.25 | > 0 | Diffusion number limit of the adaptive time step: `max(ekm, ekh) (1/dz^2 + 1/dx^2 + 1/dy^2) dt <= diffnr`. DALES's `peclet` (default 0.15) uses `ekm dt / min(dx, dy, dz)^2`, i.e. a sum of three terms in uDALES against one in DALES. | - |
| lrandomize | .true. | .true. or .false. | Switch that determines whether initial field is randomised.| - |
| irandom | 43 | `INTEGER` > 0 | Seed for the initial perturbations. The noise is a hash of (seed, field, global i, j, k), so it does not depend on the MPI decomposition, and has zero mean on every level (the slab-mean profiles are unchanged). | - |
| randu | 0.01 |`REAL` > 0 | Amplitude of velocity field randomisation (u, v, w, independent noise, uniform in +-randu). | [m/s] |
| randthl | 0.0 | `REAL` >= 0 | Amplitude of temperature (thl) randomisation, uniform in +-randthl, independent of the velocity noise. 0 switches it off. | [K] |
| randqt | 0.0 | `REAL` >= 0 | Amplitude of moisture (qt) randomisation, uniform in +-randqt, capped pointwise at the local qt so that qt stays non-negative. 0 switches it off. | [kg/kg] |
| krand | `huge(0)` (clipped to `ktot`) | `INTEGER` > 0 | Highest level (counted from the ground) to which randu, randthl and randqt are applied. The default is the largest integer, which the code clips to the top level, so all levels are perturbed. | - |
| libm | .true. | .true. or .false. | Switch that determines whether the Immersed Boundary Method is turned on. | - |
| lles | .true. | .true. or .false. | Switch that determines whether the subgrid model is turned on or constant ekm and ekh are used (DNS). | - |
| nprocx | -  | `INTEGER` > 0 | Number of pencils in the x-direction (see 2decomp documentation [https://2decomp-fft.github.io/]), must be a divisor of itot. | - |
| nprocy | -  | `INTEGER` > 0 | Number of pencils in the y-direction (see 2decomp documentation [https://2decomp-fft.github.io/]), must be a divisor of jtot and ktot. | - |

## Namelist DOMAIN

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| itot | 96 | `INTEGER` > 0  | Number of points in x-direction. | - |
| jtot | 96 | `INTEGER` > 0  | Number of points in y-direction. | - |
| ktot | 96 | `INTEGER` > 0  | Number of points in z-direction. | - |
| xlen | -1 | `REAL` > 0 | Domain size in x-direction.| - |
| ylen | -1 | `REAL` > 0 | Domain size in x-direction.| - |

## Namelist PHYSICS

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| ps | 101325 | `REAL` > 0 | Air pressure at the bottom of the lowest level with fluid cells: the domain bottom, unless solid geometry covers the whole floor. With the `thl` and `qt` profiles of `prof.inp` it gives the [hydrostatic base state](udales-base-state.md). | [Pa] |
| igrw_damp | 0 | 0, 1, 2, 3 | Integer switch to enable gravity wave damping.| - |
| ltempeq | .false. | .true. or .false. | Switch for solving temperature equation. | - |
| lbuoyancy | .false. | .true. or .false. | Switch for buoyancy force in temperature equation. | - |
| lmoist | .false. | .true. or .false. | Switch for solving moisture equation. | - |
| lcoriol | .false. | .true. or .false. | Switch for including the Coriolis force and the balancing geostrophic pressure gradient from `ug`/`vg` in `lscale.inp`. Without it `ug`/`vg` exert no force; they act only as the target wind for `lprofforc` and `igrw_damp = 2`. | - |
| luoutflowr | .false. | .true. or .false. | Switch that determines whether u-velocity is corrected to get a fixed outflow rate. *Only functional when x-direction is not parellelised.* | |
| lvoutflowr | .false. | .true. or .false. | Switch that determines whether u-velocity is corrected to get a fixed outflow rate. *Only functional when y-direction is not parellelised.* | |
| luvolflowr | .false. | .true. or .false. | Switch that determines whether u-velocity is corrected to get a fixed volume flow rate. | - |
| lvvolflowr | .false. | .true. or .false. | Switch that determines whether u-velocity is corrected to get a fixed volume flow rate. | - |
| uflowrate | 1. | `REAL` | U-velocity flow rate for out- or volume-flow forcing. | [m/s] |
| vflowrate | 1. | `REAL` | V-velocity flow rate out- or volume-flow forcing. | [m/s] |
| lprofforc | .false. | .true. or .false. | Switch for nudging flow to a profile (forcing). | - |
| lnudge | .false. | .true. or .false. | Switch for nudging flow to profiles (in `prof.inp.xxx`). | - |
| nnudge | 0 | `INTEGER` | Number of points from bottom to nudge. | - |
| tnudge | 60. | `REAL` | Time scale for nudging | - |
| ltimedepsurf | .false. | .true. or .false. | Switch for time-dependent surface heat flux (`bctfz` etc - see BC section). | - |
| ntimedepsurf | 0 | `REAL` | Number of time-dependent surface heat fluxes in file `timedepsurf.inp.xxx`. | - |
| ltimedepnudge | .false. | .true. or .false. | Switch for time-dependent profiles. When `lnudge = .true.`, then this switch causes the nudging profile to vary in time. If using inflow-outflow boundary conditions with inflow given by profile (`BCxm/BCxT/BCxq = 2`), then the inflow profile varies in time. | - |
| ntimedepnudge | 0 | `REAL` | Number of time-dependent nudging profiles in file `timedepnudge.inp.xxx`. | - |
| ltimedepsw | .false. | .true. or .false. | Time-dependent shortwave radiation on facets | - |
| ntimedepsw | 0 | `REAL` | Number of time-dependent shortwave radiative fluxes in file `timedepsw.inp.xxx`. | - |
| ltimedeplw | .false. | .true. or .false. | Time-dependent longwave radiation on facets. | - |
| ntimedeplw | 0 | `REAL` | Number of time-dependent shortwave radiative fluxes in file `timedeplw.inp.xxx`. | - |

<!---
| ifixuinf | 0 | 1, 2 | Choice for free stream forcing. (0 = nothing) | |
| lvinf | .false. | .true., .false. | Use Vinf instead of Uinf for the fixed velocity at infinity | |
| tscale | | | Timescale: domain height*Uinf/utau\*\*2 | |
| dpdx | 0. | | Constant pressure gradient forcing in x. | |
--->

## Namelist DYNAMICS

Possible advection schemes:

1 = 1st order upwind scheme

2 = 2nd order central difference scheme

7 = Kappa (flux limited) scheme. This scheme can only be applied to passive scalars.

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| lqlnr | .false. | .true. or .false. | Calculate the liquid water by Newton-Raphson iteration (.true.) instead of the linearised solve (.false.). DALES dev uses two linearised steps (within about 0.2 % of the exact solution; its `lqlnr` is ignored) and DALES 4.4.2 iterates by default, so the DALES-validation cases 301-303 set .true., the closest option (see [uDALES and DALES numerics](udales-dales-numerics.md)). | - |
| ipoiss | 0 | 0 | Poisson solver. 0 = using 2D Fast Fourier Transform. | - |
| lfftwmeasure | .true. | .true. or .false. | Planning of the FFTW transforms of the Poisson solver. .true.: `FFTW_MEASURE`, which times several algorithms at start-up and keeps the fastest; the choice, and with it the round-off of every solve, can differ between two runs of the same case. .false.: `FFTW_ESTIMATE`, which gives the same plan on every run, so that two runs of the same executable are identical to the bit. Use .false. for bitwise comparisons. | - |
| iadv_mom | 2 | 2 | Advection scheme for momentum. | - |
| iadv_tke | 2 | 2 | Advection scheme for TKE. Only used if `loneeqn = True`. | - |
| iadv_thl | 2 | 2, 7 | Advection scheme for temperature: 2 (central differences) or 7 (kappa). | - |
| iadv_qt | 2 | 2 | Advection scheme for moisture. | - |
| iadv_sv | 7 | 1, 2, 7 | Advection scheme for scalars. Currently overwritten at start-up: every scalar uses 7 (kappa), whatever is set (`modglobal:initglobal`). | - |

## Namelist BC

Switches for boundary conditions: momentum (m), temperature (T), humidity (q) and scalars (s).

Lateral BCs (BCx, BCy): 1 = periodic, 2 in/outflow conditions, inflow given by profile (usually constant), 3: in/outflow conditions, inflow given by precursor simulation.

BCs at the top (BCtop): 1 = freeslip, 2 = noslip, 3 = should be used with inflow/outflow conditions.

BCs at the bottom (BCbot; only effective if not covered with ground facets): 1 = flux, 2 = wall function, 3 = neutral wall function.

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| BCxm | 1 | 1,2,3 | Domain boundary condition for momentum in x. | - |
| BCxT | 1 | 1,2,3 | Domain boundary condition for temperature in x. | - |
| BCxq | 1 | 1,2,3 | Domain boundary condition for humidity in x. | - |
| BCxs | 1 | 1,2,3 | Domain boundary condition for scalars in x. | - |
| BCym | 1 | 1,2 | Domain boundary condition for momentum in y. | - |
| BCyT | 1 | 1,2 | Domain boundary condition for temperature in y. | - |
| BCyq | 1 | 1,2 | Domain boundary condition for humidity in y. | - |
| BCys | 1 | 1,2 | Domain boundary condition for scalars in y. | - |
| BCtopm | 1 | 1,2,3 | Boundary condition for momentum at domain top. | - |
| BCtopT | 1 | 1,2 | Boundary condition for temperature at domain top. | - |
| BCtopq | 1 | 1,2 | Boundary condition for humidity at domain top. | - |
| BCtops | 1 | 1,2 | Boundary condition for scalars at domain top. | - |
| bctfxm | 0 | `REAL` | Temperature flux on facets with surface normal in -x direction. |  [Km/s] |
| bctfxp | 0 | `REAL` | Temperature flux on facets with surface normal in +x direction. | [Km/s] |
| bctfym | 0 | `REAL` | Temperature flux on facets with surface normal in -y direction. | [Km/s] |
| bctfyp | 0 | `REAL` | Temperature flux on facets with surface normal in +y direction. | [Km/s] |
| bctfz | 0 | `REAL` | Temperature flux on facets with surface normal in +z direction. | [Km/s] |
| bcqfxm | 0 | `REAL` | Moisture flux on facets with surface normal in -x direction. | [m/s] |
| bcqfxp | 0 | `REAL` | Moisture flux on facets with surface normal in +x direction. | [m/s] |
| bcqfym | 0 | `REAL` | Moisture flux on facets with surface normal in -y direction. | [m/s] |
| bcqfyp | 0 | `REAL` | Moisture flux on facets with surface normal in +y direction. | [m/s] |
| bcqfz | 0 | `REAL` | Moisture flux on facets with surface normal in +z direction. | [m/s] |
| thl_top | -1. | `REAL` >= 0 | Temperature at the top boundary. | [K] |
| qt_top | -1. | `REAL` >= 0| Humidity at the top boundary. | [kg/kg] |
| wttop | 0. | `REAL` | Temperature flux at the top boundary (used when `BCtopT = 1`). When non-zero with `lperiodicEBcorr = .true.` and `BCtopT = 1`, replaces the top-cell volume heat sink in `periodicEBcorr`. | [Km/s] |
| wqtop | 0. | `REAL` | Moisture flux at the top boundary (used when `BCtopq = 1`). When non-zero with `lperiodicEBcorr = .true.` and `BCtopq = 1`, replaces the top-cell volume moisture sink in `periodicEBcorr`. | [kg/kg m/s] |
| BCbotm | 2 | 1,2,3 | Boundary condition for momentum at domain bottom (if `lbottom = .true.`). | - |
| BCbotT | 1 | 1,2 | Boundary condition for temperature at domain bottom (if `lbottom = .true.`). | - |
| BCbotq | 1 | 1 | Boundary condition for humidity at domain bottom (if `lbottom = .true.`). | - |
| BCbots | 1 | 1 | Boundary condition for scalars at domain bottom (if `lbottom = .true.`). | - |
| wtsurf | -1. |`REAL` | Kinematic heat flux at domain bottom, positive downward (into the surface) (if `lbottom = .true.`). | [Km/s] |
| wqsurf | -1. | `REAL`| Kinematic moisture flux at domain bottom, positive downward (into the surface) (if `lbottom = .true.`).  | [m/s] |
| thls | -1. (unset) |  `REAL` > 0 | Surface temperature of the wall functions of the flat-bottom scheme: required with `lbottom = .true.`, `ltempeq` and `BCbotm = 2` or `BCbotT = 2` (the run aborts if it is unset). It does not enter the thermodynamics; see [hydrostatic base state](udales-base-state.md). | [K] |
| qts | -1. (unset) | `REAL` >= 0 | Not used by the equations (it was the moisture of the floor half level and of the first-level pressure); written to the `bldump` time series `qts` when there are no Monin-Obukhov facets. | [kg/kg] |
| z0 | -1. |  `REAL`| Momentum roughness length of the domain bottom (if `lbottom = .true.`).  | [m] |
| z0h | -1. |  `REAL`| Heat roughness length of the domain bottom (if `lbottom = .true.`).| [m] |

<!---
| wsvtopdum | 0 | | Scalar boundary conditions top. | - |
| wsvsurfdum | | | Scalar flux at domain bottom (if `lbottom = .true.`). | - |
--->
## Namelist NAMSUBGRID

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| lvreman | .true. | .true. or .false. | Switch for Vreman (2004) sub-grid scheme. | - |
<!-- | c_vreman | 0.07 | `REAL` | Model constant for Vreman scheme. | - | --->
<!---
| lbuoycorr | .false. | .true. or .false. | Switch for buoyancy correlation in the Vreman scheme. | - |
| loneeqn | .false. | .true. or .false. | Switch for one-equation sub-grid scheme. | - |
| ldelta | .false. | .true. or .false. | Switch for diminished sfs in stable flow. | - |
| lmason | .false. | .true. or .false.| Switch for decreased length scale near the surface | - |
--->
| cf | 2.5 | `REAL` > 0 | Filter constant. | - |
| cn | 0.76 | `REAL` > 0 | Subfilter scale parameter. | - |
| Rigc | 0.25 | `REAL` > 0 | Critical Richardson number. | - |
| Prandtl | 1./3. |`REAL` > 0 | Turbulent Prandtl number Km/Kh: Kh = Km/Prandtl in the Smagorinsky, Vreman and one-equation models (for the one-equation model in neutral/unstable cells; Kh goes to Km in strongly stable cells). | - |
<!---
| lsmagorinsky | .false . | .true. or .false. | Switch for Smagorinsky subgrid scheme. | - |
| cs | -1 | > 0 | Smagorinsky constant. | - |
| nmason | 2 | > 0 | Exponent in Mason correction function.| - |
--->

## Namelist NAMRADIATION

Parametrised longwave radiation (Stevens et al. 2005; DALES `radpar`). Off by default. Requires `ltempeq = .true.`; the liquid-water absorber (default) also requires `lmoist = .true.`. The tendency is added to `thlp` every Runge-Kutta substep and recomputed at the first substep of each update. With `iradiation = 2`, `rka` and one of `dlwtop`/`dlwbot` must be set (no defaults; a negative `timerad`, `dlwtop` or `dlwbot` aborts); with `iradiation = 0`, any other setting of this group is ignored with a warning.

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| iradiation | 0 | 0, 2 | Radiation scheme: 0 none, 2 parametrised longwave (`radpar`). | - |
| timerad | 0. | `REAL` >= 0 | Update interval of the radiative tendency; 0 updates every time step. The adaptive time step is not limited to land on the radiation time, so the update may overshoot by up to one step. The tendency is not in the restart files, so a warm start recomputes it at its first step and then follows the `timerad` grid of the run it continues. | [s] |
| rad_longw | .true. | .true. or .false. | Longwave radiation on. | - |
| rad_shortw | .false. | .false. | Shortwave radiation is not supported; `.true.` aborts. | - |
| rad_absorber | 'ql' | 'ql' or 'sv' | Absorber of the longwave scheme: cloud liquid water `ql` (requires `lmoist`), or scalar `rad_absorber_sv` (e.g. smoke). Both use `rka`, `dlwtop` and `dlwbot`. Any other value aborts. | - |
| rad_absorber_sv | 0 (unset) | 1 to `nsv` | Index of the absorbing scalar. Required with `rad_absorber = 'sv'`; the run aborts if it is not set, and also if it is set with `rad_absorber = 'ql'`. | - |
| rka | 0. (unset) | `REAL` > 0 | Extinction coefficient kappa. Required when `iradiation = 2`. | [m2/kg] |
| dlwtop | 0. (unset) | `REAL` >= 0 | Downward longwave flux at the top, F0. Required when `iradiation = 2`, unless `dlwbot` > 0 (at least one of the two must be > 0). | [W/m2] |
| dlwbot | 0. | `REAL` >= 0 | Upward longwave flux at the bottom, F1. 0 switches it off. Required (> 0) only if `dlwtop` is 0. | [W/m2] |
| rad_ls | .false. | .true. or .false. | DALES compatibility only: ignored with a warning; the `thlpcar` column of `lscale.inp` is always applied. | - |

## Namelist NAMCASES

Case hooks: case-specific physics kept out of the core modules, in `src/cases/` (see [Adding case-specific physics with hooks](udales-case-hooks.md)). Off by default.

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| case_hooks | '' | comma-separated list of hook names | Hooks to switch on. Valid names: `dycoms_rf01`. An unknown or repeated name aborts. A case group in namoptions (e.g. `&NAMCASE_DYCOMS`) whose hook is not listed is ignored, with a warning on rank 0. | - |

### Namelist NAMCASE_DYCOMS

Parameters of the `dycoms_rf01` hook: the free-troposphere term of the DYCOMS-II RF01 radiation (Stevens et al. 2005), `F(z) = rho_i cp D alpha_z [(z-zi)^(4/3)/4 + zi (z-zi)^(1/3)]` with `D = dycoms_D` above the local inversion height `zi`. It is added to the radiative `thl` tendency as `-(F(zh(k+1)) - F(zh(k))) / (rho_i cp dzf(k))`, the divergence of `F` between cell faces normalised by `rho_i cp` as in DALES, not by the local `rhof cp exnf`. `zi` is the highest downward crossing of `qt = dycoms_qt_thres` in each column; a column with `qt > dycoms_qt_thres` at the top level has no inversion and gets no term. The hook requires `iradiation = 2` and `lmoist`; both parameters must be set, or the run aborts at startup. Case parameters carry the case prefix because `tools/python/namelists.json` maps variable names to groups globally.

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| dycoms_D | 0. (unset) | `REAL` > 0 | Large-scale divergence (RF01: 3.75e-6). | [1/s] |
| dycoms_qt_thres | 0. (unset) | `REAL` > 0 | `qt` value defining the local inversion height (RF01: 8e-3). | [kg/kg] |

## Namelist WALLS

1 = fixed flux

2 = flux determined by wall function involving temperature

3 = flux determined by neutral wall function (set automatically if `ltempeq = .false.`)

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| nfcts | -1 | `INTEGER` | Number of facets specified in `facets.inp`. | - |
| iwallmom | 2 | 1, 2, 3, 4 (1 means zero flux) | Facet momentum flux: 2 wall function with stability (becomes 3 with `iwalltemp = 1`), 3 neutral wall function, 4 Monin-Obukhov surface layer on facets within `mo_maxslope` of horizontal (from the prescribed facet fluxes with `iwalltemp = 1`, from the facet temperature with `iwalltemp = 2`) and on the others the wall function, neutral with `iwalltemp = 1` and with stability with `iwalltemp = 2` (see [boundary conditions](udales-boundary-conditions.md)). | - |
| iwalltemp | 1 | 1, 2 |  Building wall temperature flux: 1 prescribed (`factypeflux.inp`, else `bctf*`; zero on other facets), 2 from the facet temperature (`Tfacinit.inp`, evolved by `lEB`). Other values stop the run. | - |
| iwallmoist | 1 | 1, 2 |  Building wall moisture flux: 1 prescribed (`factypeflux.inp`, else `bcqf*`; zero on other facets), 2 resistance law on facets with `lGR = 1` and on water facets (needs `ltempeq` and `iwalltemp = 2`; with `iwallmom = 4` it requires `iwalltemp = 2`). Other values stop the run. | - |
| iwallscal | 1 | 1, 2 | Building wall scalar flux | - |
| lbottom | .false. | .true., .false. | Switch for using wall function as bottom BC. *Used only if no ground facets.* | - |
| mo_maxslope | 30. | `REAL` in [0, 90) | `iwallmom = 4`: facets whose normal is at most `mo_maxslope` from the vertical use Monin-Obukhov. | [deg] |
| ustin | 0. | `REAL` >= 0 | `iwallmom = 4`: prescribed friction velocity on the Monin-Obukhov facets (DALES `isurf = 3`); 0 computes it from Monin-Obukhov similarity. | [m/s] |
| fkar | 0.40 | `REAL` > 0 | von Karman constant of the wall functions and the Monin-Obukhov surface (the DALES, PALM and WRF value). Was 0.41 before; set `fkar = 0.41` to keep the old wall stresses (see the CHANGELOG). The inlet generator keeps its own 0.41. | - |
| nsolpts_u | 0 | `INTEGER` | Number of solid points on u-grid. | - |
| nsolpts_v | 0 | `INTEGER` | Number of solid points on v-grid. | - |
| nsolpts_w | 0 | `INTEGER` | Number of solid points on w-grid. | - |
| nsolpts_c | 0 | `INTEGER` | Number of solid points on c-grid. | - |
| nbndpts_u | 0 | `INTEGER` | Number of fluid boundary points on u-grid. | - |
| nbndpts_v | 0 | `INTEGER` | Number of fluid boundary points on v-grid. | - |
| nbndpts_w | 0 | `INTEGER` | Number of fluid boundary points on w-grid. | - |
| nbndpts_c | 0 | `INTEGER` | Number of fluid boundary points on c-grid. | - |
| nfctsecs_u | 0 | `INTEGER` | Number of facet sections on u-grid. | - |
| nfctsecs_v | 0 | `INTEGER` | Number of facet sections on v-grid. | - |
| nfctsecs_w | 0 | `INTEGER` | Number of facet sections on w-grid. | - |
| nfctsecs_c | 0 | `INTEGER` | Number of facet sections on c-grid. | - |
| lnorec | .false. | .true. or .false. | Switch for not using reconstruction. | - |

## Namelist ENERGYBALANCE

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| lEB | .false. | .true. or .false. | Switch for using the facet energy balance. | - |
| lwriteEBfiles | .false. | .true., .false. | Switch for writing facet temperatures and energy budget to file. | - |
| lconstW | .false. | .true. or .false. | Switch whether soil moisture is assumed as constant in time (.true.) or the evaporated water is from the soil (.false.). | - |
| dtEB | 10. | `REAL` | Time interval between calculations of facet energy balance. The facet column is implicit (backward Euler, with the facet's own longwave emission linearised about the temperature at the start of the interval); absorbed longwave and the sensible and latent heat fluxes are explicit. The interval is not adapted to the facet properties, and the explicit sensible heat flux still limits it: for outer layers of low heat capacity, keep `dtEB` below about the thermal relaxation time $C_1 d_1/\left(2(4\varepsilon\sigma T^3 + h_c)\right)$ with $h_c$ the heat transfer coefficient, typically 20 W m⁻² K⁻¹ (about a minute for lightweight insulation, about an hour for masonry); at several times that, the facet temperatures oscillate. The log gets a `WARNING` at start-up when `dtEB` exceeds it on any facet (with $h_c$ = 20 W m⁻² K⁻¹). A warm start recomputes the facet longwave from scratch, so it can differ from a continuous run by up to the radiation convergence criterion (0.1 W m⁻² + 0.1 %). | s |
| bldT | 0. | `REAL` | Internal temperature of the buildings. | [K] |
| flrT | 0. | `REAL` | Internal temperature of the ground. | [K] |
| waterT | -1. | `REAL` | Anchor (deep-layer) temperature of water-body facets (walltype in (-30,-20]); negative means: use flrT. | [K] |
| wsoil | 0. | `REAL` | Water content of soil. | [kg/m3] |
| wgrmax | 450. | `REAL` | Maximum water content. | [kg/m3] |
| wwilt | 171. | `REAL` | Water content at wilting point. | [kg/m3] |
| wfc | 313. | `REAL` | Water content at field capacity. | [kg/m3] |
| skyLW | 0. | `REAL` | Long-wave radiation from the sky. | [W/m2] |
| GRLAI | 2. | `REAL` | Leaf area index of a green roof. | [m2/m2] |
| rsmin | 110. | `REAL` | Minimum resistance of soil/plant. | [s/m] |
| nfaclyrs | 3 | `INTEGER` | Number of layers making up each facet (nwalllayers in uDALES v1). | - |
| lfacTlyrs | .false. | .true. or .false. | Initialise the temperature of every facet layer from `Tfacinit_layers.inp.<expnr>` (nfcts x nfaclyrs) instead of the surface value in `Tfacinit.inp.<expnr>` with a linear profile towards `bldT`/`flrT`. Applies to a cold start and to a warm start with `lreadfacT = .false.`; otherwise the facet state comes from the `initf` restart file and neither file is read. | - |
| lvfsparse | .true. | .true. | View factors are read in sparse (text) format from `vfsparse.inp.<expnr>`. This is the only supported format: with `lEB`, `.false.` aborts at start-up. The key will be removed in v3.0. | - |
| nnz | 0 | `INTEGER` | Number of view factors (lines) in `vfsparse.inp.<expnr>`, written to `namoptions` by the preprocessing. With `lEB`, the run aborts if it does not match the file. | - |
| lperiodicEBcorr | .false. | .true. or .false. | Switch for preventing over-heating and moisture saturation in periodic simulations. Removes `fraction` of the surface flux as a volume sink above `sinkbase` and `(1 - fraction)` either in the top cell (default) or through the lid when a non-zero `wttop`/`wqtop` is active (`BCtopT = 1` / `BCtopq = 1`). | - |
| sinkbase | 0 | `INTEGER` > 0  | k index above which the periodicEBcorr sink is applied (should be above height of tallest building). | - |
| fraction | 1 | `REAL` >= 0  | Ratio of domain height to uncapped boundary layer height (`0` removes the entire flux through the top boundary). | - |

## Namelist SCALARS

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| nsv | 0 | `INTEGER` > 0 | Number of passive scalars. | - |
| lreadscal | .true. | .true., .false. | On a warm start with nsv > 0, read the scalar fields from the matching `inits<ntrun>_<px>_<py>.<expnr>` restart files; a missing file aborts the run. Set to .false. to start the scalars from `scalar.inp.<expnr>` instead. Ignored on a cold start. | - |
| lscasrcr | .false. | .true., .false. |  Switch for 2-D network of point sources at lowest level as defined in scals.inp.xxx.  | - |
| lscasrcl | .false. | .true., .false. |  Switch for passive scalar line source when using canyon geometry.  | - |
| lscasrc | .false. | .true., .false. |  Switch for passive scalar point source defined by xS,yS,zS,SS,sigS. | - |

## Namelist DRIVER

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| idriver | 0 | 0, 1, 2 | Options for running precursor driver simulations where \*driver\* files will be written (`= 1`) and reading a completed driver simulation as the inlet to a simulation (`= 2`). Default (`= 0`) will do neither. | - |
| tdriverstart | 0. | `REAL` | Time at which \*driver\* files start being written. In use for `idriver = 1`. | s |
| dtdriver | 0.1 | `REAL` | Timestep at which \*driver\* file planes are written. In use for `idriver = 1`. | s |
| iplane | - | `INTEGER` | Index of the position on the x-axis of the plane that will be written to \*driver\* files. In use for `idriver = 1`. | |
| driverstore | - | `INTEGER` | Number of timesteps (`idriver = 1`) to be written to \*driver\* files or (`idriver = 2`) contained in \*driver\* files to be read. Must be set when using driver simulations. | - |
| driverjobnr | - | - | Job number of the \*driver\* files to be read. These files should be copied into the experiments folder of the driven simulation. In use for `idriver = 2`. | - |

## Namelist OUTPUT

All output files are NetCDF; see [Output files](udales-output-files.md) for their names and contents. Two schedules exist: instantaneous output (3-D fields, slices, probes) is written at `tinstantstart + n*tinstantdump`; time-averaged statistics are sampled every `tsample` from `tstatstart` and written every `tstatsdump` (optionally with `tstatsgap` between windows). Variable labels in `fieldvars`, `slicevars` and `probevars` are two-character codes separated by commas without spaces.

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| **Instantaneous output** | | | | |
| tinstantstart | 0. | `REAL` >= 0 | Start of the instantaneous-output schedule; fields, slices and probes are all written at `tinstantstart + n*tinstantdump`. | [s] |
| tinstantdump | 10000. | `REAL` > 0 | Interval of all instantaneous output (fields, slices and probes). Replaces the former `tfielddump`. | [s] |
| lfielddump | .false. | .true. or .false. | Write instantaneous 3-D fields to `ins_field.<px>.<expnr>.nc`. | - |
| fieldvars | '' | Comma-separated labels: `u0,v0,w0,p0,pa,th,ta,rh,qt,ql,s1,s2,s3,s4,s5` (prognostic and derived fields, written as `u,v,w,p,pabs,thl,tha,rh,qt,ql,s1..s5`); `dt` (`dthvdz`, the vertical gradient of the virtual potential temperature used by the SGS closure); `tx,ty,tz,hf` (wall stresses `tau_x,tau_y,tau_z` and heat flux `thl_flux`); `mu,mv,mw,mc` (IBM masks `mask_u,mask_v,mask_w,mask_c`); `pd,pu,pv,pw` (pressure correction `p` and predicted velocities `pup,pvp,pwp` of the last substep); `rs,du,dv,dw` (Poisson right-hand side `rhs` and its terms `dpupdx,dpvpdy,dpwpdz`); `di,ux,vy,wz` (divergence `div` of the corrected velocity and its terms `dudx,dvdy,dwdz`) | Variables of the instantaneous 3-D fields. `ta`, `rh` and `pa` are derived at output time (`ta` needs `ltempeq`, `rh` needs `ltempeq` and `lmoist`); the divergence and Poisson terms are computed at output time only. | - |
| lislicedump | .false. | .true. or .false. | Write instantaneous yz-slices at `i = islice(1:nislice)` to `ins_islice.<px>.<expnr>.nc`. | - |
| ljslicedump | .false. | .true. or .false. | Write instantaneous xz-slices at `j = jslice(1:njslice)` to `ins_jslice.<py>.<expnr>.nc`. | - |
| lkslicedump | .false. | .true. or .false. | Write instantaneous xy-slices at `k = kslice(1:nkslice)` to `ins_kslice.<px>.<expnr>.nc`. | - |
| nislice, njslice, nkslice | 0 | `INTEGER` 0 to 1000 | Number of planes requested in each direction; must be > 0 when the corresponding `l?slicedump` or `lt?slicedump` is set. | - |
| islice, jslice, kslice | - | Lists of `nislice`, `njslice`, `nkslice` global grid indices | Positions of the yz-, xz- and xy-planes, e.g. `kslice = 2, 5, 10`. Shared by the instantaneous slices and the time-averaged plane statistics. | - |
| slicevars | '' | Comma-separated labels from `u0,v0,w0,p0,pa,th,ta,rh,qt,ql,s1,s2,s3,s4` | Variables of the instantaneous slices (written as `u,v,w,p,pabs,thl,tha,rh,qt,ql,s1..s4`). Applies to all three slice directions. | - |
| lprobedump | .false. | .true. or .false. | Write time series at `nprobe` grid points to `ins_probe.<expnr>.nc` (one file, written by rank 0). The points are read from `probe.inp.<expnr>`: one header line, then one line `i j k` of global grid indices per probe. | - |
| nprobe | 0 | `INTEGER` > 0 when `lprobedump` | Number of probe points in `probe.inp.<expnr>`. | - |
| probevars | '' | Comma-separated labels from `u0,v0,w0,p0,pa,th,ta,rh,qt,ql,s1,s2,s3,s4` | Variables recorded at the probe points (same names as in the slices). | - |
| **Time-averaged statistics** | | | | |
| tsample | 5. | `REAL` > 0 | Sampling interval of the statistics. | [s] |
| tstatsdump | 10000. | `REAL` > 0 | Length of each averaging window; one record of every time-averaged file is written at the end of each window. | [s] |
| tstatstart | 0. | `REAL` >= 0 | Time from which sampling starts. | [s] |
| tstatsgap | 0. | `REAL` >= 0 | If > 0, the time-averaged statistics are written on a fixed absolute schedule: records at `tstatstart + n*(tstatsdump + tstatsgap)` (n = 1, 2, ...), each averaging the `tstatsdump` seconds preceding it, with no sampling during the gap. The schedule is kept across warm starts. E.g. `tstatstart = 21600`, `tstatsdump = 900`, `tstatsgap = 13500` gives 15-min means ending at t = 36000, 50400, ... | [s] |
| ltdump | .false. | .true. or .false. | Write time-averaged 3-D statistics to `stats_t.<px>.<expnr>.nc`, including the horizontal wind speed at the requested receptor height(s) (`ws_local`) and at z = 10 m (`ws_10`). | - |
| ltislicedump | .false. | .true. or .false. | Write the time-averaged statistics (same variables and schedule as `ltdump`) only on the yz-planes `islice(1:nislice)`, to `stats_tislice.<px>.<expnr>.nc`. Can be used with or without `ltdump`. | - |
| ltjslicedump | .false. | .true. or .false. | As `ltislicedump` for the xz-planes `jslice(1:njslice)`, to `stats_tjslice.<py>.<expnr>.nc`. | - |
| ltkslicedump | .false. | .true. or .false. | As `ltislicedump` for the xy-planes `kslice(1:nkslice)`, to `stats_tkslice.<px>.<expnr>.nc`; also writes `ws_local` and `ws_10` on the full xy-plane, including when `ltdump = .false.`. Without `ltdump`, `kslice` must contain the scalar levels bracketing every receptor height (the run stops at startup otherwise), since `tha`, `qt`, `ql` and `pabs` at receptor height are interpolated from these planes in postprocessing. | - |
| lytdump | .false. | .true. or .false. | Write y- and time-averaged (x, z) statistics to `stats_yt.<px>.<expnr>.nc`. | - |
| lxytdump | .false. | .true. or .false. | Write x-, y- and time-averaged profiles to `stats_xyt.<expnr>.nc`. | - |
| lydump | .false. | .true. or .false. | Write y-averaged instantaneous (x, z) fields to `stats_y.<px>.<expnr>.nc` every `tsample`. | - |
| lxydump | .false. | .true. or .false. | Write x- and y-averaged instantaneous profiles to `stats_xy.<expnr>.nc` every `tsample`. | - |
| lmintdump | .false. | .true. or .false. | Legacy reduced time-averaged statistics (mean `u`, `v`, `w`, `thl`, `qt`, `p` only) to `mintdump.<px>.<py>.<expnr>.nc`, one file per pencil. | - |
| receptor_height | 1.1 | `REAL` > 0 | Height above model ground (`z = 0`) used for the pedestrian-level wind speed `ws_local`. | [m] |
| nreceptor_heights | 0 | `INTEGER` 0 to 1000 | Number of entries in `receptor_heights`; 0 keeps the single `receptor_height` output. | - |
| receptor_heights | - | Positive, finite, strictly increasing list | Requested heights for `ws_local`; the first entry must equal `receptor_height`. With more than one height, `ws_local` gains a `receptor_height` dimension in `stats_t` and `stats_tkslice`. | [m] |
| **Boundary-layer diagnostics** | | | | |
| lbldump | .false. | .true. or .false. | Write `bldump_t.<expnr>.nc` and `bldump_z.<expnr>.nc`: cloud, boundary-layer and radiation diagnostics for boundary-layer cases (BOMEX, smoke, DYCOMS). Instantaneous samples every `tstatsdump`, the first one `tstatsdump` after the later of the start time and `tstatstart`, after the thermodynamics of the time step. Files and variables: see below. | - |
| zi_qt_thres | 0. (off) | `REAL` >= 0 | `bldump`: `qt` threshold whose highest downward crossing is written as `zi_qt`. 0 writes no `zi_qt`; > 0 requires `lmoist`. | [kg/kg] |
| zi_sv_index | 0 (off) | 0 to `nsv` | `bldump`: scalar whose highest downward crossing of `zi_sv_thres` is written as `zi_sv`. 0 writes no `zi_sv`. | - |
| zi_sv_thres | 0. (unset) | `REAL` > 0 | `bldump`: threshold of the `zi_sv` diagnostic. Required with `zi_sv_index > 0`; the run aborts if it is not set. | scalar unit |
| **Monitoring** | | | | |
| tcheck | 0. | `REAL` >= 0 | Interval at which the Courant and diffusion numbers and the velocity divergence are written to the log; 0 writes them every time step. Raised to `dtmax` when `ladaptive = .false.`. | [s] |
<!---
| ltkedump | .false. | .true. or .false. | *Not supported in the current version.* Setting it aborts the run (issue #352). | - |
--->

### bldump files

Time-series and profile diagnostics for boundary-layer cases. Off by default. Variable names follow DALES where an equivalent exists (`modtimestat`, `modgenstat`). Invalid `zi_*` settings abort, as does `lbldump = .true.` with `tstatsdump <= 0`; `zi_sv_thres` without `zi_sv_index`, and `zi_*` settings with `lbldump = .false.`, are ignored with a warning. Both files are written by rank 0 in single precision. Averages are over fluid cells only. Fluxes are resolved fluxes only (no SGS contribution).

`bldump_t.<expnr>.nc` (time series, dimension `time`):

| Variable | Description | Unit |
| -------- | ----------- | ---- |
| lwp_bar | Liquid water path, mean over fluid columns | kg/m^2 |
| cfrac | Cloud cover: fraction of columns with `ql > 0` anywhere | - |
| zi | Boundary-layer height: mean over columns of the half level of maximum `dthl/dz` | m |
| zi_qt | Boundary-layer height: highest downward crossing of `qt = zi_qt_thres` (0 if none). Written only with `zi_qt_thres > 0` | m |
| zi_sv | Boundary-layer height: highest downward crossing of `zi_sv_thres` by scalar `zi_sv_index` (0 if none). Written only with `zi_sv_index > 0` | m |
| wmax | Maximum vertical velocity | m/s |
| qlmax | Maximum liquid water | kg/kg |
| ustar | Friction velocity | m/s |
| obl | Obukhov length | m |
| thls | Surface thl | K |
| qts | Surface qt | kg/kg |
| u1 | Slab-mean u at first level | m/s |
| v1 | Slab-mean v at first level | m/s |
| wtheta | `iwallmom = 4`: surface kinematic heat flux, area mean of the flux applied on the Monin-Obukhov c-grid facet sections in the last substep, upward positive (DALES tmser `wtheta`); 0 otherwise | K m/s |
| wq | `iwallmom = 4`: the same for the moisture flux (DALES tmser `wq`) | kg/kg m/s |

`bldump_z.<expnr>.nc` (slab-mean profiles, dimensions `time` and height; `tt` = full levels, `mt` = half levels):

| Variable | Description | Unit | Levels |
| -------- | ----------- | ---- | ------ |
| thl | Liquid water potential temperature | K | full |
| qt | Total water | kg/kg | full |
| ql | Liquid water | kg/kg | full |
| cfracz | Cloud fraction | - | full |
| rhof | Density | kg/m^3 | full |
| exnf | Exner function | - | full |
| thlprad | Radiative thl tendency (0 without radiation) | K/s | full |
| wthl | Resolved w thl flux | K m/s | half |
| wqt | Resolved w qt flux | m/s | half |
| lwu | Longwave flux, F1 term (0 without radiation) | W/m^2 | half |
| lwd | Longwave flux, F0 term (0 without radiation) | W/m^2 | half |

## Namelist INPS

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| zsize          | -       | -               | Size of domain in z direction.                                                            | [m]     |
| lzstretch      | false   | true or false   | Switch for stretched z grid.                                                              | -           |
| lstretchexp    | false   | true or false   | Switch for z grid stretched using exp function.                                           | -           |
| lstretchtanh   | false   | true or false   | Switch for z grid stretched using tanh function.                                          | -           |
| lstretch2tanh  | false   | true or false   | Switch for z grid stretched using 2tanh function.                                         | -           |
| stretchconst   | 0.01    | -               | Stretch constant.                                                                         | -           |
| nompthreads    | 8       | `INTEGER` > 0   | Number of OpenMP threads used by preprocessing routines that support OpenMP, and the maximum number of worker processes for the facet-size uniformisation. `write_inputs.sh` also uses this value for the preprocessing CPU request and requires it to appear at most once in `namoptions.###`. | - |
| u0             | 0       | -               | Initial u-velocity. Also applied as geostrophic term where applicable.                    | [m/s]         |
| v0             | 0       | -               | Initial v-velocity. Also applied as geostrophic term where applicable.                    | [m/s]         |
| dpdx           | 0       | -               | Pressure gradient in x direction.                                                         | [Pa/m]        |
| dpdy           | 0       | -               | Pressure gradient in y direction.                                                         | [Pa/m]        |
| thl0           | 288     | -               | Temperature at z = 0.                                                                     | -           |
| qt0            | 0       | -               | Specific humidity at z = 0.                                                               | -           |
| lapse          | 0       | -               | Lapse rate.                                                                               | [K/m]         |
| w_s            | 0       | -               | Subsidence.                                                                               | -           |
| dqtdxls        | 0       | -               | Large-scale advective tendency of specific humidity in x direction.                       | [kg/kg/s]   |
| dqtdyls        | 0       | -               | Large-scale advective tendency of specific humidity in y direction.                       | [kg/kg/s]   |
| dqtdtls        | 0       | -               | Large-scale advective tendency of specific humidity in time.                              | [kg/kg/s]   |
| tke            | 0       | -               | Initial turbulence kinetic energy.                                                        | [m^2/s^2]   |
| R              | 0       | -               | Radiative forcing.                                                                        | [W/m^2]       |
| xS | 0 | `REAL` | Position of scalar point source in x. | [m] |
| yS | 0 | `REAL` | Position of scalar point source in y. | [m] |
| zS | 0 | `REAL` | Position of scalar point source in z. | [m] |
| SSp | 0. | `REAL` | Strength of scalar point source. | [g/s] |
| sigSp | 0. | `REAL` | Standard deviation of scalar point source. | [m] |
| xSb | 0 | `REAL` | Start of scalar line source in x. | [m] |
| ySb | 0 | `REAL` | Start of scalar line source in y. | [m] |
| zSb | 0 | `REAL` | Start of scalar line source in z. | [m] |
| xSe | 0 | `REAL` | End of scalar line source in x. | [m] |
| ySe | 0 | `REAL` | End of scalar line source in y. | [m] |
| zSe | 0 | `REAL` | End of scalar line source in z. | [m] |
| SSl | 0. | `REAL` | Strength of scalar line source. | [g/ms] |
| sigSl | 0. | `REAL` | Standard deviation of scalar line source. | [m] |
| NOb            | 0       | -               | Initial concentration of NO.                                                              | -           |
| NO2b           | 0       | -               | Initial concentration of NO2.                                                             | -           |
| O3b            | 0       | -               | Initial concentration of O3.                                                              | -           |
| stl_file | - | `STRING` | Name of STL file defining the geometry. | - |
| read_types | false | true or false | Switch for reading facet types from file. Default: false (all facets are set to type 1). | - |
| types_path | - | `STRING` | Name of types file. | - |
| lfacetuniform | false | true or false | Python preprocessing only. Make the STL facet sizes uniform before anything else is derived from the geometry: facets above the accepted size band are split, coplanar facets of the same type below it are merged, and the result is written to `<stl stem>_uniform.stl` (with a matching types file when `read_types` is true). `stl_file` and `types_path` in `namoptions` are then pointed at the new files. See [Pre-processing](./udales-pre-processing.md#facet-size-uniformisation). | - |
| facet_target_edge | 0 | `REAL` >= 0 | Target facet edge length for `lfacetuniform` (the target facet area is that of the equilateral triangle with this edge). 0 selects the fixed-count default: the mean facet area of the input STL, so the facet count stays about the same. | [m] |
| facet_size_band | 4 | `REAL` >= 1 | Facets with an area between target/band and target*band are accepted as they are. | - |
| facet_allow_split | true | true or false | Allow facets above the band to be split. | - |
| facet_allow_merge | true | true or false | Allow facets below the band to be merged with coplanar neighbours of the same type. | - |
| facet_count_max | 0 | `INTEGER` >= 0 | Abort preprocessing when uniformisation would produce more facets than this. 0 means four times the facet count of the input STL. | - |
| facT | 288 | `REAL` > 0 | If `iwallmom = 2` or  `iwalltemp = 2` then this sets the facet temperature, or if `lEB = .true.` it is the initial facet temperature | [K] |
| ifacsec | 1 | 1 or 2 | Option for facet section calculation. 1: Fortran (default, fast), 2: MATLAB (useful for debugging | - |
| ishortwave   | MATLAB: 1; Python: 3 | 1, 2, 3, or 4 | Option for shortwave radiation calculation. 1: scanline rasterization in both toolchains (MATLAB standalone Fortran executable; Python f2py wrapper). 2: MATLAB-only scanline debug implementation. 3: Python-only facsec method. 4: Python-only moller method. MATLAB errors on 3/4; Python errors on 2. | -  |
| isolar       | 1        | 1 , 2, 3| Option for solar radiation, 1 uses custom values, 2 uses lattitude and lonigtude, 3 uses weather file.             | -  |
| isolarpos    | 1        | 1 or 2 | Solar-position algorithm used with `isolar = 2`, by the time-dependent shortwave preprocessing and by the thermal-comfort postprocessing: 1 is the built-in port of the NREL Solar Position Algorithm (Reda and Andreas, 2004, *Solar Energy* 76, 577-589); 2 is `pvlib.solarposition.get_solarposition` (requires the `pvlib` package). | - |
| view3d_out   | MATLAB: 0; Python: 2 | 0 , 1 , 2                    | Output format for View3D: 0 is text, 1 is binary, 2 is sparse text. The Python preprocessing writes `vfsparse.inp` for each of them.  | - |
| maxD         | Inf      |   `REAL` > 0   | Maximum distance to check view factors, otherwise they are zero.    | - |
| xazimuth     | 90       |  `REAL`    | The azimuthal angle of the x-axis (with respect to North).     | [degrees]  |
| solarazimuth | 135       |  `REAL`            | Solar azimuth, used if isolar = 1.                                   | [degrees] |
| solarzenith  | 28.4066   |  `REAL`               | Solar zenith, used if isolar = 1 .                                  | [degrees] |
| I            | 800       |  `REAL` > 0               | Shortwave direct normal irradiance (DNI), used if isolar = 1.                  | W/m^2   |
| Dsky         | 418.8041  |  `REAL` > 0               | Diffuse sky irradiance, used if isolar = 1.                          | W/m^2   |
| year      | -       |   `INTEGER`   | Year.                                               | -     |
| month     | -       | 1 <= `INTEGER` <= 12         | Month (where 6 corresponds to June), if isoloar = 2 or 3.                | -     |
| day       | -       |  1 <= `INTEGER` <= 31       | Day, if isloar = 2 or 3.                                                | -     |
| hour      | 6       | 0 <= `INTEGER` <= 23        | Hour (0 for midnight, 23 for 11pm), if isloar = 2 or 3.                 | [hours]     |
| minute    | 0       | 0 <= `INTEGER` <= 59       | Minute, if isloar = 2 or 3.                                             | [mins]     |
| second    | 0       | 0 <= `INTEGER` <= 59         | Second, if isloar = 2 or 3.                                             | [s]     |
| longitude | -0.13   |   `REAL`            | Longitude, if isloar = 2.                                          | [degrees]     |
| latitude  | 51.5    |  `REAL`            | Latitude, if isloar = 2.                                           | [degrees]     |
| timezone  | 0       | -               | Timezone, if isloar = 2.                                           | -     |
| elevation | 0       |  `REAL`         | Elevation, if isloar = 2.                                          | -     |
| weatherfname | - | `STRING` | File containing weather data, if isolar = 3. | - |

## Namelist CHEMISTRY
<!--
*This section will be updated with the next version.*
-->

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| lchem | .false. | .true., .false. | Switch for basic chemistry. | - |
| k1 | 0. | | Rate constant (O3 + NO -> NO2 + 02 ). Chemistry model parameter. | |
| JNO2 | 0. | | NO2 photolysis rate. Chemistry model parameter. | |

## Namelist HEATPUMP

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| lheatpump | .false. | .true. or .false. | Switch for basic heat pump. |  |
| lfan_hp | .true. | .true. or .false. | Switch for heat pump fan on/off. |  |
| nhppoints | 0 | `INTEGER` | Number of heat pump grid points. |  |
| Q_dot_hp | 0. | `REAL` | Total volume flux emission from the heat pump in vertical direction. | [m^3/s] |
| QH_dot_hp | 0. | `REAL` | Rate of total heat extracted from the ambient air by the heat pump. | [W] |

<!---
## Namelist INLET

| Name | Default | Possible values | Description | Unit |
| ---- | ------- | --------------- | ----------- | ---- |
| Uinf | 0. | `REAL` | Fixed velocity at domain top (x-direction). | m/s |
| Vinf | 0. | `REAL` | Fixed velocity at domain top (y-direction). | m/s |
-->
