# IBM cd2 scalar correction with a kappa scalar

Regression test for item 2 of [#404](https://github.com/uDALES/u-dales/issues/404).

`advecc2nd_corr_conservative` and `advecc2nd_corr_liberal` (`modibm`) declared
their `var`/`rhs` dummies with the `ih/jh/kh` halos, but `sv0`/`svp` are
allocated with `ihc/jhc/khc`. With any kappa scalar in the run (`ihc = 2`,
`ih = 1`) the explicit-shape dummies were misaligned, so the cd2 correction of
a cd2 scalar acted on the wrong cells.

The test runs case 101 (IBM, 2x1 ranks via `nprocy = 1`, 20 fixed time steps) with two scalars
and compares scalar 1 (cd2 in both runs) between

| run | `iadv_sv` | `ihc` vs `ih` |
|---|---|---|
| reference | `2,2` | equal, always aligned |
| test | `2,7` | `2 != 1` |

The scalars are independent, so scalar 1 must agree to round-off. Before the
fix it differed by about `6e-3` on 2 ranks (about `1e-4` on the shipped 2x2
decomposition; the scalar is O(1)); after it the runs are identical. Two ranks
keep the test within the three CPUs of the hosted macOS runner, which
`mpi_env.preflight` would otherwise refuse. Both `lconservativeibm`
settings are run.

Environment: `UDALES_BUILD`, `UDALES_RUNTIME_MODULES`, `MPIEXEC` (as for the other
solver integration tests).
