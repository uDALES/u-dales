# Hydrostatic base state

The thermodynamics needs a hydrostatic pressure column: it turns the liquid water potential
temperature into temperature (the Exner function), sets the saturation humidity of moist runs
and gives the density used by the facet energy balance and the radiation. uDALES recomputes
that column every time step from the horizontal means of the flow (`modthermodynamics`:
`diagfld`, `fromztop`). Two things in it cannot come from the flow:

- the pressure at one height, which fixes the integration constant;
- a value at vertical levels that hold no fluid cells, where a horizontal mean does not exist.

Both come from the **base state** (`src/modbasestate.f90`): a fixed column built at every start
(cold, warm and `lstratstart`) from the `thl` and `qt` profiles of `prof.inp` and the pressure
`ps` of `&PHYSICS`. The namelist values `thls` and `qts` do not enter it
(issues [#299](https://github.com/uDALES/u-dales/issues/299),
[#302](https://github.com/uDALES/u-dales/issues/302)).

The dynamics are Boussinesq: buoyancy is the deviation of the virtual potential temperature
from its horizontal mean at the same level, so a shift of the pressure column does not
accelerate the flow. The pressure matters where its absolute value is used: saturation,
temperature and density.

## The discrete column

With $\kappa = R_d/c_p$ and $p_{00}$ = `pref0`, hydrostatic balance for an ideal gas is linear
in $p^{\kappa}$:

$$ \frac{\mathrm{d}\,p^{\kappa}}{\mathrm{d}z} = -\frac{g\, p_{00}^{\kappa}}{c_p\, \theta_v}, $$

so a layer of constant $\theta_v$ and thickness $\Delta z$ is integrated exactly by

$$ p^{\kappa}(z + \Delta z) = p^{\kappa}(z) - \frac{g\, p_{00}^{\kappa}\, \Delta z}{c_p\, \theta_v}. $$

The half-level pressures `presh` step from one cell face to the next with the full-level
$\theta_v(k)$ over `dzf(k)`. The full-level pressures `presf` step from one cell centre to the
next with the half-level $\theta_{v,h}(k)$ over `dzh(k)`, where $\theta_l$, $q_t$ and $q_l$ are
interpolated to the half level with the weights `dzf(k-1)` and `dzf(k)` and $\theta_{v,h}$ is
formed from the interpolated values. The base state (`initbasestate`) and the column of the
running model (`fromztop`) use the same steps, so a run whose horizontal means equal the
profiles of `prof.inp` has the base-state pressure to round-off.

The base state holds no liquid water: $\theta_{v,b} = \theta_{l,b}\,\big(1 + (R_v/R_d - 1)\, q_{t,b}\big)$.

## Where `ps` applies

`ps` is the pressure at the bottom face of the **lowest level that holds fluid cells**,

$$ k_{ps} = \min\{\,k : N_f(k) > 0\,\}, \qquad p_h(k_{ps}) = p_s \ \text{ at } z = z_h(k_{ps}), $$

with $N_f(k)$ the number of fluid cells of level $k$ (`IIcs`). In every case with open ground,
streets or canyons at the domain bottom this is $k_{ps} = k_b$ and $z = 0$: `ps` is the
pressure at the domain bottom. Only when solid geometry covers the whole floor does the anchor
move up, to the lowest height the air reaches. Set `ps` to the pressure at that height in such
a case.

The reason: with the anchor at $z = 0$ under fully solid levels, the pressure of the air would
depend on the $\theta_v$ that `prof.inp` holds inside the solid, which describes no air. With
the anchor at $z_h(k_{ps})$ the pressure the air has is an input, and the part of `prof.inp`
inside the solid changes nothing in the flow.

The half cell from $z_h(k_{ps})$ to the first cell centre is integrated with the horizontal
mean $\theta_v$ of level $k_{ps}$ itself, as the half-level step does for the whole cell.

The start-up log reports the anchor:

```
 Base state: thv =  290.581 K, ps =   101780.0 Pa at z =    40.000 m (k = 3, lowest level with fluid cells)
```

## Levels without fluid cells

The horizontal means are taken over fluid cells. At a level without any (`IIcs(k) = 0`) the
averaging routine leaves its fill value, -999. The thermodynamics replaces it before use:

| Mean | Value at a level without fluid cells |
| --- | --- |
| `thl0av`, `qt0av` | base state $\theta_{l,b}(k)$, $q_{t,b}(k)$ |
| `ql0av` | 0 |
| `thvf` | base state $\theta_{v,b}(k)$ |
| `thvh` (no fluid w-points, `IIws(k) = 0`) | base state $\theta_{v,h,b}(k)$ |

Below $k_{ps}$ the pressure steps are taken downward from the anchor with these values. The
pressures, Exner functions and densities there continue the column smoothly; no fluid cell
uses them. The means of velocity and scalars at such levels are not changed by this.

## The floor half level

`thl0h` and `qt0h` at the half level `kb` (the domain floor) take the value of the first full
level. They feed the half-level liquid water `ql0h(kb)` and `thv0h(kb)`; the buoyancy force
starts at `kb + 1` and does not read them.

## `thls` and `qts`

`thls` is still the surface temperature of the wall functions of the flat-bottom scheme
(`lbottom = .true.` with `BCbotm = 2` or `BCbotT = 2`), and a run that uses them must set it.
Nothing else in the equations reads `thls` or `qts`. Without Monin-Obukhov facets the `bldump`
time series `thls` and `qts` hold the namelist values.

## Tests

- In-solver unit test, `runmode = 1014` (`tests.f90:tests_basestate`): closed form for a uniform
  column, running sums for a stratified one, the column of `thermodynamics` against the base
  state with and without solid levels on the floor, the anchor under warmer air.
- `tests/integration/thermo/test_thermo.py`, `TestBaseState`: runs with `thls` and `qts` far
  apart and unset write identical restart files; a floor raised by two cells against the same
  column on a floor at the domain bottom.
