# Thermal-comfort validation

This file records the numerical checks for the `udcomf` thermal-comfort
pipeline. It distinguishes reproducible software verification from physical
validation against measurements.

## Step 12 verification matrix

| Requirement | Automated evidence |
|---|---|
| Wind interpolation at several receptor heights | `test_udcomf_multiheight.py` checks scalar interpolation, saved `ws_local` height selection, `ws_10`, full statistics and k-slice inputs. |
| Nighttime and blocked direct radiation | `test_udcomf_shortwave.py` and `test_udcomf_thermalcomfort.py` check sun visibility, wall shading, direct/non-direct separation and rejection of direct irradiance below the horizon. |
| Body-sampled direct-beam fraction | `test_udcomf_radiation.py` checks the sunlit-fraction limits (0 and 1), a partial fraction against a finite wall, and the below-horizon case. |
| Open sky and uniform-temperature enclosure | `test_udcomf_shortwave.py`, `test_udcomf_longwave.py` and `test_udcomf_thermalcomfort.py` check analytical open-sky, ground and enclosure limits. |
| Radiation sign and energy consistency | Shortwave tests check albedo conversion and analytical plane irradiance; longwave tests check sky/facet partitioning and uniform emission. Negative source fluxes are rejected. |
| Mesh orientation and unknown ray sources | `test_udcomf_radiation.py` checks that visibility queries reject a case without `facets.inp` normals and distinguish back-face hits from unmeshed ground; `test_udcomf_checkpoints.py` checks the radiation files' `n_backface_rays`/`n_unmeshed_ground_rays` diagnostics and totals. |
| Exact preceding-window means | `test_udcomf_checkpoints.py` checks exact integration of a linear series over `[time-duration,time)` for several durations and endpoints, missing coverage, cadence gaps, restart checkpoints and multi-height isolation. |
| NetCDF schema | `test_udcomf_exchange.py` and `test_udcomf_thermalcomfort.py` check `(x,y,time)` order, units, model-grid coordinates and bounds, masks, time bounds, site attributes and missing-value handling. |
| Relative humidity | `test_udcomf_multiheight.py` checks that the solver `rh` is interpolated in height unchanged and that negative values are rejected without clipping. |
| Supersaturation tolerance | `test_udcomf_thermalcomfort.py` checks that relative humidity within the configured tolerance above 100 % is capped to saturation with flag bit 32 and finite indices, while larger overshoots stay invalid with flag bit 1. |
| Relaxed input contract | `test_udcomf_thermalcomfort.py` checks that arbitrary-length time axes are accepted, that a file without the pedestrian mask or time bounds is rejected, and that nonphysical or missing cells are flagged with bit 64 while the rest of the plane is computed. |
| MRT, PET, UTCI and WBGT references | `test_udcomf_thermalcomfort.py` contains the fixed cases listed below. |
| Model-neutral result | The same test supplies identical exchange data under two different model names and requires identical index arrays. |
| End-to-end small case | `test_udcomf_end_to_end.py` runs a synthetic one-cell uDALES case through atmospheric extraction, receptor shortwave/longwave calculation, strict exchange export, and all four indices. |

## Fixed numerical references

### MRT

The test uses the documented six-direction standing-person equation with
horizontal weights 0.06, vertical weights 0.22, shortwave absorptivity 0.70,
longwave emissivity 0.97 and a 60 degree solar zenith. Its independently
evaluated weighted irradiances are:

- shortwave: 225.2922678358 W m-2;
- longwave: 395.6 W m-2;
- expected MRT: 314.985841050193 K.

The uniform-radiation end-to-end case also checks the black-body limit. Each
receiving plane's finite angular weights are normalized to the analytical
constant-radiance integral. This removes the 0.1255 K warm MRT bias that the
unnormalized default 8 by 32 quadrature produced in a 25 degree Celsius
uniform enclosure. The test now requires agreement within 0.0002 K.
The radiation checkpoint manifest was advanced to version 2 so checkpoints
created before this correction cannot be mixed with normalized results;
version 3 adds per-tile ray-source count checkpoints for the
`n_backface_rays`/`n_unmeshed_ground_rays` diagnostics.

The angular quadrature has also been cross-checked against exact
view-factor integration (View3D, finite 0.5 m receptor faces with full
obstruction) at sixteen receptors in a dense real-city geometry, using
identical facet exitance and isotropic sky sources with the direct beam
excluded. In deeply obstructed courtyards (sky-view fractions near 0.03) the
diffuse mean radiant temperature agrees within 0.4 K at the default 8x32
quadrature and within 0.15 K at 16x64, converging toward the view-factor
result with refinement. At open sites the remaining difference is dominated
by the reference's own finite view-factor cull radius rather than by
quadrature error: the ray method sees the true distant skyline. For work
requiring better than ~0.5 K in strongly obstructed scenes, 16x64 is
recommended over the default.

### PET and UTCI

The published `pythermalcomfort` examples are retained as fixed regression
values:

- PET: `tdb=25 C`, `tr=25 C`, `v=0.1 m s-1`, `rh=50%`, `met=1.2`,
  `clo=0.5` gives 24.67 C;
- UTCI: `tdb=25 C`, `tr=25 C`, `v10=1 m s-1`, `rh=50%` gives 24.6 C.

The tests exercise these values through the strict exchange-file pipeline,
not by calling the library directly. The output records the exact
`pythermalcomfort` version.

### WBGT

The ISO 7243 combinations documented by `pythermalcomfort` are reproduced:

- no direct solar load: `Tnwb=25 C`, `Tg=32 C` gives 27.1 C;
- direct solar load: `Tnwb=25 C`, `Tg=32 C`, `Ta=20 C` gives 25.9 C.

A separate directional-radiation case checks the iterative globe and wick
temperatures against roots calculated with an independent bracketed scalar
solver applied to the Liljegren heat balances:

- globe temperature: 311.701170960989 K;
- natural wet-bulb temperature: 296.051700718050 K;
- outdoor WBGT: 26.741424694833 C.

The production fixed-point solver must agree within 0.02 K, its configured
convergence tolerance.

## Scope and remaining evidence

The test suite verifies equations, units, dimensions, numerical convergence,
data flow and limiting cases. The final test uses synthetic solver outputs; it
does not run an LES or establish agreement with a field instrument.

The six-direction urban WBGT radiation treatment deliberately replaces the
flat-ground radiation reconstruction in the published Liljegren program. Its
sensor balances are independently verified, but the directional adaptation
still needs comparison with measured globe and natural-wet-bulb temperatures
before it can be described as measurement-validated. Vegetation radiation is
also rejected explicitly because attenuation and tree longwave emission have
not yet been implemented.

References:

- [Höppe (1999), PET](https://doi.org/10.1007/s004840050118)
- [Bröde et al. (2012), operational UTCI](https://doi.org/10.1007/s00484-011-0454-1)
- [pythermalcomfort model documentation](https://pythermalcomfort.readthedocs.io/en/stable/documentation/models.html)
- [Liljegren WBGT reference source](https://github.com/mdljts/wbgt/blob/master/src/wbgt.c)
- [ISO 7243 WBGT implementation examples](https://pythermalcomfort.readthedocs.io/en/stable/_modules/pythermalcomfort/models/wbgt.html)
