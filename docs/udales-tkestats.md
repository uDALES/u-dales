# Exact TKE and MKE budgets (`tkestats`)

## What it computes

With `ltkedump = .true.`, uDALES writes the turbulent kinetic energy (TKE) budget and the mean kinetic energy (MKE) budget at **every grid point**, averaged over each statistics window. The terms are built from the solver's own discrete operators, so their sum equals the window-averaged ⟨u′·(stage-3 tendency)⟩ at every fluid point to round-off: nothing is left over for a numerical residual. The primary output is 3-D (`tke_t.<px>.<expnr>.nc`, like `stats_t`). Plane averages (`tke_xyt.<expnr>.nc`, like `stats_xyt`) are derived from it. The module is `tkestats` (`src/tkestats.f90`, stencils in `src/tkestats_ops.f90`). It replaces the old `tkestatsdump` path, which never produced a usable budget (issues #352, #378, #261).

## Switches

Both are in `&OUTPUT`.

| Name | Default | Description |
| ---- | ------- | ----------- |
| `ltkedump` | `.false.` | Compute and write the budgets. With `.false.` nothing is allocated and every hook returns immediately. |
| `ltkeclosure` | `.false.` | Debug switch. Also accumulates the total stage-3 tendency and checks, in double precision, that the budget terms add up to it. Rank 0 prints `TKECHECK <label> <relative error>` at each dump. Costs one more accumulator (4 more 3-D fields). |

The clock is controlled by the usual statistics parameters:

- `tstatstart`: time from which sampling starts;
- `tsample`: interval between samples;
- `tstatsdump`: length of each window, one record per window.

`tkestats` has its own clock. It samples at the first eligible stage 3 and restarts its window counter at every dump, so its windows can differ from `stats_t` by one step and one sample. `tstatsgap > 0` is **not supported** together with `ltkedump`: the run stops at initialisation. Every sample has equal weight. A full window must fit in the run: `runtime >= tstatstart + tstatsdump + dtmax`.

## Definitions

The average ⟨·⟩ is over the samples of one window, at each grid point. A sample is the **stage-3 input** velocity (`u0`, `v0`, `w0` at the start of the third Runge–Kutta stage), the field from which the stage-3 tendencies are computed. ū = ⟨u⟩ and u′ = u − ū, per grid point. Iᵢ is the linear average from the face of component i to the cell centre. All terms are at cell centres.

- TKE: k = ½ Σᵢ Iᵢ⟨u′ᵢ²⟩. MKE: K = ½ Σᵢ Iᵢ(ūᵢ²).
- For a process p with tendency change Tₚ,ᵢ (the change of `up/vp/wp` made by that process in stage 3):
  - TKE term = Σᵢ Iᵢ⟨uᵢTₚ,ᵢ⟩ − Σᵢ Iᵢ(ūᵢ⟨Tₚ,ᵢ⟩), which is ⟨u′·Tₚ⟩;
  - MKE term = Σᵢ Iᵢ(ūᵢ⟨Tₚ,ᵢ⟩).
- A(a; f) is the solver's second-order advection operator with advecting velocity a and advected field f. It is bilinear.

Units are m² s⁻³ for every budget term, and m² s⁻² for `tke` and `mke`.

| Variable | Definition |
| -------- | ---------- |
| `tke`, `mke` | k and K as above |
| `tke_madv` | ⟨u′·A(ū; u′)⟩: advection of TKE by the mean flow |
| `tke_prod` | ⟨u′·A(u′; ū)⟩: shear production |
| `tke_ttr` | ⟨u′·A(u; u)⟩ − `tke_madv` − `tke_prod`: turbulent transport (a remainder) |
| `tke_sgstr` | δⱼ(Fⱼ′): divergence of the turbulent SGS energy flux Fⱼ′ = ⟨Fⱼ⟩ − F̄ⱼ, where Fⱼ = Σᵢ Aⱼ(uᵢτᵢⱼ) on the j-faces and F̄ⱼ is the same expression with ū and ⟨τ⟩ |
| `tke_sgsds` | ⟨u′·D(u)⟩ − `tke_sgstr`: dissipation into the SGS model (a remainder). D is the SGS stress divergence. |
| `tke_pres` | pressure: the stage-3 pressure gradient plus the old-pressure gradient that the solver builds into advection |
| `tke_buoy` | `forces`: buoyancy (a uniform forcing such as `dpdx` contributes ⟨u′⟩·c = 0) |
| `tke_cor` | Coriolis |
| `tke_lst` | large-scale tendencies (`lstend`) |
| `tke_wbot` | bottom wall function |
| `tke_wibm` | IBM wall function and IBM diffusion corrections |
| `tke_ibmn` | IBM normal-velocity forcing |
| `tke_hpump` | heat pump |
| `tke_nudge` | nudging |
| `tke_veg` | vegetation drag |
| `tke_mcor` | mass-flow and free-stream corrections (`masscorr`, `fixuinf1`, `fixuinf2`) |
| `tke_damp` | gravity-wave damping |
| `tke_spbc` | shifted periodic boundary conditions |
| `tke_purif` | purifiers |
| `tke_sum` | sum of all TKE terms, with advection and SGS replaced by their splits |
| `mke_madv` | ū·A(ū; ū) |
| `mke_rsw` | ū·⟨A(u′; u′)⟩ = ū·(⟨A(u; u)⟩ − A(ū; ū)): work of the turbulent stresses |
| `mke_exch` | −`tke_prod`: exchange between MKE and TKE |
| `mke_rstr` | `mke_rsw` − `mke_exch`: transport by the turbulent stresses (a remainder) |
| `mke_sgstr` | δⱼ(F̄ⱼ) |
| `mke_sgsds` | ū·δⱼ⟨τᵢⱼ⟩ − `mke_sgstr` |
| `mke_<process>` | ū·⟨Tₚ⟩ for each process in the list above (`mke_pres`, `mke_buoy`, …) |
| `mke_sum` | sum of all MKE terms |
| `tke_closure`, `mke_closure` | only with `ltkeclosure`: the closure accumulator, which `tke_sum` and `mke_sum` must equal |

A process that is switched off in the run (for example `tke_cor` without `lcoriol`) is inactive: it gets no accumulators and no output variable. There is no storage term: a window average has none at a point, so for statistically steady flow `tke_sum` and `mke_sum` are close to zero. `mke_exch = −tke_prod` holds by construction.

**Output.** `tke_t.<px>.<expnr>.nc` has one file per x-rank, dimensions `(time, z, y, x)`, with solid cells set to `nc_fillvalue`. `tke_xyt.<expnr>.nc` has the fluid-only plane averages `(time, z)` of every variable. NetCDF output is single precision.

## Why it is exact

1. **Capture around every solver call.** `program.f90` calls `tkestats_capture(term)` after every call that changes `up/vp/wp` in stage 3. The captured change is Tₚ = `up` after the call minus `up` before it. Pressure and the other processes are therefore the solver's own numbers, not recomputed ones. The solver arithmetic is unchanged: results are bit-identical to `master` without the budgets.
2. **Multiply on the face, then average to the centre.** Every product uᵢTₚ,ᵢ, ūᵢ⟨Tₚ,ᵢ⟩, u′ᵢu′ⱼ and every pair-form term is formed where both factors live: on the uᵢ face, or on the edge for cross products. Only the finished face quantity is averaged to the cell centre. Interpolating a velocity and a tendency to the centre and multiplying there would give a different number, and the budget would not close.
3. **Neighbour covariances.** Advection is a stencil, so ⟨u′·A(ū; u′)⟩ and ⟨u′·A(u′; ū)⟩ need the covariances of u′ at a point with u′ at its immediate neighbours, ⟨u′ᵢ(x) u′ⱼ(x+o)⟩ for the offsets o in the stencil. Because u′ is not known until the window ends (ū is the window mean), the run accumulates the raw products ⟨uᵢ(x) uⱼ(x+o)⟩ (9 same-component and 12 cross-component products, positive offsets only) and, at dump time, subtracts ūᵢ(x) ūⱼ(x+o). The advection stencil is then applied to these products ("pair form", with the same stretched-grid weights as the solver), and the result is pinned to `advecu/v/w_2nd` by test runmodes 1008 and 1009.
4. **Remainders.** `tke_ttr`, `tke_sgsds`, `mke_rstr` and `mke_sgsds` are defined as remainders, so each split adds up to its captured total whatever the choice of averages. The splits only define *how* a total divides; the totals are exact.

`ltkeclosure` checks the whole chain: with it on, `tke_sum` and `mke_sum` are compared with an independent accumulator of the total stage-3 tendency, and the relative error (about 1e-15) is printed as `TKECHECK tke_closure`, `TKECHECK mke_closure`, and the SGS re-sampling checks `sgs_resample`, `sgs_resample_w`, `mke_sgs_split`. This verifies the dump algebra, the halos and the splits. It cannot detect a process that has no hook, because that process's change would be folded into the next capture.

## Memory

About 80 to 100 3-D double-precision fields per rank (≈80 for a typical urban run with about 11 active processes; 4 more with `ltkeclosure`):

| Group | Fields |
| ----- | ------ |
| ū, v̄, w̄ | 3 |
| ⟨u²⟩, ⟨v²⟩, ⟨w²⟩ | 3 |
| neighbour products | 21 |
| per captured process (1 centre + 3 face fields) | 4 each |
| ⟨τᵢⱼ⟩ and ⟨Fⱼ⟩ | 9 |
| snapshots, previous tendencies and scratch | about 20 |

That is about **640 to 800 MB per million cells**, summed over all ranks: about 5 GB for an 8-million-cell case. Inactive processes allocate nothing.

## Limitations

- **Inflow/outflow (non-periodic x or y).** The boundary-face tendencies `up(ie+1)` and `vp(je+1)` are dropped and the halos are wrapped periodically, so the outermost cells are approximate. At non-periodic x/y boundaries the last cell's face terms, including the SGS flux, are approximate.
- **Remainders.** `tke_ttr`, `mke_rstr`, `tke_sgsds` and `mke_sgsds` are remainders. On a stretched grid `advecw_2nd` weights its x/y fluxes with `dzf(k-1)` and its z flux with `dzf(k)`, so `tke_madv + tke_ttr` and `mke_rstr` need not be exact divergences in z.
- **IBM walls.** Near immersed walls, the SGS flux includes the resolved wall stresses that the `ibmwallfun` corrections later remove, so `tke_sgstr` there is definitional. The total stays exact through `tke_wibm`.
- **Direct overwrites.** The purifiers and the heat-pump fan overwrite `u0`, `um` and `w0` directly, bypassing `up`. Those changes are not in the budget, which uses a snapshot of the sampled stage-3 velocities.
- **Precision of covariances.** Covariances are formed as ⟨ab⟩ − āb̄ in double precision. This loses about ε·(U/u′)² relative accuracy, where ε is machine epsilon. For mean speeds more than about 10⁴ times the fluctuations, one would have to accumulate about a reference state; this is not done in version 1.
- **Single-precision output.** The NetCDF files are single precision, so exactness is checked in Fortran with `ltkeclosure` (the `TKECHECK` lines), not in the files.
- No GPU support (master has no GPU code; the `gpu` branch port is a follow-up). No scalar variance budget. `thermo` momentum hooks (#414) are not included yet.
- `tstatsgap > 0` is not supported; every sample has equal weight.

## Tests

- `tests/integration/tke_operators/run_test.sh`: Fortran runmodes 1008 (SGS stress and divergence versus `diffu/v/w`, LES and DNS), 1009 (pair-form stencils versus `advecu/v/w_2nd` on a stretched grid) and 1010 (SGS flux), serial and on 2×1, 1×2, 2×2 ranks.
- `tests/integration/tkestats/test_tkestats.py`: closure (`TKECHECK`), re-sampling, `tke_xyt` versus `tke_t`, decomposition independence (1 rank against 2×2), physics sanity, and an IBM case (`UDALES_SLOW_TESTS=1`). On HX1 set `MPIEXEC` to the Intel MPI `mpiexec` and `UDALES_RUNTIME_MODULES` to the module list the executable was built with.

## Example

### Closure check

Run a short case with both switches on and look at the log:

```
&OUTPUT
ltkedump     = .true.
ltkeclosure  = .true.
tstatstart   = 1.
tstatsdump   = 8.
tsample      = 0.5
/
```

```
grep TKECHECK run.log
TKECHECK tke_closure 5.05e-15
TKECHECK mke_closure 6.83e-16
```

### Neutral channel

A neutral, flat channel driven by `dpdx` is the physical check: in the log region, shear production balances SGS dissipation, and the plane-averaged `tke_sum` is small once the flow is statistically steady. The case is `tests/cases/300` with these changes:

- `&PHYSICS`: `ltempeq = .false.`.
- `&DOMAIN`: a uniform 32 × 32 × 64 grid (`xlen = ylen = 64`, `zsize = 32`, so `H = 32` and `dz = 0.5`). `prof.inp` and `lscale.inp` are rewritten for 64 levels; the initial `u` in `prof.inp` is the log law `u*/0.41 ln(z/z0)` with `u* = sqrt(dpdx H) ≈ 0.25`.
- `&WALLS`: `lbottom = .true.`. Without it the floor is free-slip and `dpdx` is unbalanced.
- `&BC`: `BCbotm = 3` (neutral wall function), `z0 = 0.01`, `z0h = 0.001`. The top stays free-slip.
- `&INPS`: `dpdx = 0.002`, `u0 = 4`.
- `&RUN` / `&OUTPUT`: `randu = 0.5`, `runtime = 4010`, `tstatstart = 3000`, `tstatsdump = 1000`, `tsample = 1`, so the window starts after spin-up and a full window fits. `tke_wbot` must be non-zero (the wall stress).

Expected, to be confirmed by the run:

- `tke_prod ≈ −tke_sgsds` to within about 30 % between z⁺ ≈ 30 and z/H ≈ 0.3 (here the wall function puts the first cell far above z⁺ = 30, so the script checks 0.05 < z/H < 0.3);
- the plane-averaged `tke_sum` below 5 % of the peak of `tke_prod`.

The ratios measured on HX1 are reported in the pull request. (`mke_exch = −tke_prod` is an output identity that holds by construction; it is not a physics check.)

The plotting script (needs `numpy`, `netCDF4` and `matplotlib`):

```python
#!/usr/bin/env python3
"""Plot the plane-averaged TKE budget of a tkestats run (tke_xyt.<expnr>.nc)."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

ap = argparse.ArgumentParser()
ap.add_argument("ncfile", nargs="?", default="tke_xyt.300.nc")
ap.add_argument("png", nargs="?", default="tke_budget.png")
ap.add_argument("--H", type=float, default=None, help="channel height (default: top of the grid)")
args = ap.parse_args()

with Dataset(args.ncfile) as ds:
    z = np.array(ds.variables["zt"][:])
    get = lambda n: np.ma.filled(ds.variables[n][-1], np.nan).astype(float)  # last window
    prod, sgsds = get("tke_prod"), get("tke_sgsds")
    ttr, sgstr, pres = get("tke_ttr"), get("tke_sgstr"), get("tke_pres")
    tsum, exch = get("tke_sum"), get("mke_exch")

H = args.H or (z[-1] + (z[1] - z[0]) / 2)
zH = z / H
transport = ttr + sgstr + pres

fig, (a, b) = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
a.plot(prod, zH, label="tke_prod")
a.plot(-sgsds, zH, "--", label="-tke_sgsds")
a.plot(transport, zH, label="tke_ttr + tke_sgstr + tke_pres")
a.plot(tsum, zH, ":", label="tke_sum")
a.axvline(0, color="k", lw=0.5)
a.set_xlabel("m$^2$ s$^{-3}$"); a.set_ylabel("z / H"); a.legend(); a.set_title("TKE budget")
b.plot(tsum / np.nanmax(np.abs(prod)), zH, label="tke_sum / max|tke_prod|")
b.plot((exch + prod) / np.nanmax(np.abs(prod)), zH, "--", label="(mke_exch + tke_prod) / max|tke_prod|")
b.axvline(0, color="k", lw=0.5); b.set_xlabel("-"); b.legend(); b.set_title("closure and exchange")
fig.tight_layout(); fig.savefig(args.png, dpi=130)

sel = (zH > 0.05) & (zH < 0.3)
ratio = prod[sel] / -sgsds[sel]
print(f"prod / (-sgsds), 0.05<z/H<0.3: min {ratio.min():.3f} max {ratio.max():.3f} mean {ratio.mean():.3f}")
print(f"max|tke_sum| / max|tke_prod| = {np.nanmax(np.abs(tsum)) / np.nanmax(np.abs(prod)):.3e}")
print(f"max|mke_exch + tke_prod| / max|tke_prod| = {np.nanmax(np.abs(exch + prod)) / np.nanmax(np.abs(prod)):.3e}")
print("wrote", args.png)
```
