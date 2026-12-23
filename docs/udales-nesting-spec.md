# uDALES nesting — implementation contract

Companion to `docs/udales-nesting-design.md`. **This file is normative**: every work package codes
against the names, shapes and semantics below. Do not change them unilaterally — if something here
is wrong, say so rather than silently diverging.

Rationale for every design choice is in the design document; this file is the interface only.

---

## 1. Build and verify

```bash
cd <repository root>
./tools/build_executable.sh <system> release   # must end "Built target u-dales"; see docs/udales-installation.md
```

Python (separate module stack — `module purge` first):
```bash
module load tools/prod && module load Python/3.9.6-GCCcore-11.2.0
source <venv>/bin/activate
python -m unittest discover -s tools/python/tests -p 'test_nesting*.py'
```

## 2. Fortran conventions

* Free-form F90, `implicit none`, `save`, `private` + explicit `public` list, as in `modibm.f90`.
* `use modx, only : a, b` — always `only`.
* Two-space indent; match the surrounding file's style exactly.
* Real kind: plain `real` (the build is `-r8` equivalent via 2DECOMP `DOUBLE_PREC`).
* No trailing whitespace. No tabs.
* Every public routine gets a `!>` doc comment naming its call site.
* Guard every routine with `if (.not. lnesting) return` as the first executable statement.

## 3. Constants (owned by `src/modglobal.f90`)

```fortran
integer, parameter :: BCxm_nesting = 4
integer, parameter :: BCym_nesting = 3

integer, parameter :: TEST_NESTING_WEIGHTS  = 1008
integer, parameter :: TEST_NESTING_GEOMETRY = 1009
integer, parameter :: TEST_NESTING_IO       = 1010
integer, parameter :: TEST_NESTING_FLUX     = 1011
integer, parameter :: TEST_NESTING_UPDATE   = 1012
integer, parameter :: TEST_NESTING_INIT     = 1013
integer, parameter :: TEST_NESTING_PROLONG  = 1014
integer, parameter :: TEST_NESTING_TOP      = 1015
integer, parameter :: TEST_NESTING_SCALARS  = 1016
```

## 4. Namelists `&NESTING` and `&NESTPARENT` (read and broadcast in `src/in_readnamelists.f90`)

The `&NESTING` variables are owned by `nesting_scheme` and the `&NESTPARENT` ones by `nesting_parent` (section 9); `readnamelists` reads both groups and `broadcast_nesting_parameters` sends every key to all ranks. The `&NESTING` keys, with their defaults, are:

| Name | Type | Default | Meaning |
|---|---|---|---|
| `lnesting` | logical | `.false.` | master switch |
| `nestfile` | char(256) | `''` | empty ⇒ `nesting.inp.<expnr>.nc` |
| `nest_guardwidth` | real | `0.` | $L_{\rm imp}$ [m] |
| `nest_zonewidth` | real | `0.` | $L_{\rm rel}$ [m] |
| `nest_tau` | real | `0.` | [s]. The relaxation rate is `W/tau`, so `tau<=0` means an infinite rate **wherever `W>0`**, i.e. the whole zone becomes Dirichlet and the ramp is defeated. It is therefore only legal when `nest_zonewidth == 0` (pure guard strip, no ramp); `checkinitvalues` enforces this. |
| `nest_shape` | integer | `1` | 1 raised cosine, 2 quintic |
| `nest_lateral(4)` | logical | `.true.` | W, E, S, N. A nested direction must impose **both** of its faces: with `BCxm = BCxm_nesting`, `nest_lateral(1:2)` must both be `.true.`, and likewise `nest_lateral(3:4)` under `BCym_nesting`. The nesting BC replaces the convective outflow as well as the inflow, so a face left out would get neither and its ghost plane would never be set. `checkinitvalues` and `nesting_init` both reject it. |
| `nest_top` | logical | `.false.` | **v2, design case C: nested top.** Impose the parent's `u, v, w` at the child's top (section 7, "Nested top"), with a vertical relaxation zone under the lid. Requires a schema 3 file with `has_top = 1`, `BCtopm = BCtopm_freeslip` (the nesting overrides it) and `igrw_damp = 0`. |
| `nest_topguardwidth` | real | `0.` | $L_{\rm imp}$ of the top zone [m], measured down from the lid `zh(ktot+1)`. Must be `> 0` with `nest_top`. |
| `nest_topzonewidth` | real | `0.` | $L_{\rm rel}$ of the top zone [m]. `>= 0`; the same `nest_tau` rule as the lateral zone applies (`nest_tau <= 0` only with `nest_topzonewidth == 0`). `nest_topguardwidth + nest_topzonewidth` must fit inside the file's top slab, i.e. not exceed `zh(ktot+1) - zh(ktot+1-nzone_top)`. |
| `nest_timeinterp` | integer | `2` | Default 2: cubic Hermite with **unlimited Catmull-Rom** slopes; 1 = linear. The C0 cadence experiment (2026-09) showed the Hermite halves the interior TKE deficit at the same parent cadence (−9.9 % → −5.7 % at 3 s). The slopes MUST stay unlimited: the interpolant has to be linear in the data or it breaks the flux compatibility of design §3.1 (U44). |
| `nest_nwall` | integer | `1` | wall erosion, cells |
| `l_nest_parentgeom` | logical | `.false.` | parent resolves the child geometry |
| `nest_fluxtol` | real | `1.e-10` | abort threshold on \|Φ\| (normalised, §7) |
| `l_nest_fluxassert` | logical | `.true.` | **on by default** |
| `l_nest_fluxcheckall` | logical | `.false.` | Recompute the flux residual of **every** stored time level from the boundary slabs at init (4 × `ntime` reads on every perimeter rank) instead of validating the residual the writer stored. Off by default; the reader falls back to the recompute on its own for a schema 1 file, or when the file's `fluid_lateral_area` is not this run's. |
| `dt_nest_stats` | real | `-1.` | Interval [s] between `nesting_stats` reports. `< 0` means "use `tstatsdump`"; `0` reports every timestep. A report costs three `MPI_ALLREDUCE`s, three full-domain sweeps and seven lines of stdout, so it is throttled like `statsdump` rather than run every substep. Whatever the interval, the first and the last timestep always report; the energy-injection accumulators sum over every substep since the previous report, and the Φ lines carry the largest-magnitude residuals (six faces, lid, closed faces) seen since the previous report rather than one substep's instantaneous value. With `l_nest_fluxassert = .false.` the flux residual is only evaluated on the substep that reports, so those maxima reduce to it. |
| `l_nest_endabort` | logical | `.true.` | What happens when the simulation time passes the last stored parent level (`time(ntime)`), beyond which the buffer clamps and the boundary freezes on that level. `.true.`: abort — at initialisation already if `timee + runtime` lies beyond the record, at the crossing otherwise. `.false.`: warn once and run on frozen. One timestep of grace is allowed at the end. A single-level file is a steady parent and never triggers this. |
| `l_nest_initfromparent` | logical | `.false.` | **Cold start only.** Fill `u0`/`um`, `v0`/`vm`, `w0`/`wm` from the file's full-domain initial-condition block instead of from `prof.inp`. Requires a schema 2 file with `has_initial_condition = 1`; errors otherwise. Ignored, with a message, on a warm start — the restart file already holds a state consistent with the parent and overwriting it would break restart parity. |

`checkinitvalues` must, when `lnesting`:
0. stop if `BCxm == BCxm_nesting .or. BCym == BCym_nesting` while `lnesting = .false.` (the parent field would never be imposed);
1. require `ipoiss == POISS_FFT2D`, else stop;
2. require `BCxm == BCxm_nesting .or. BCym == BCym_nesting`, else stop;
3. **not** force `BCtopm = BCtopm_pressure` (unlike the `BCxm_profile`/`BCxm_driver` branches);
4. with `nest_top`: require `BCtopm == BCtopm_freeslip` and `igrw_damp == 0`, `nest_topguardwidth > 0`,
   `nest_topzonewidth >= 0`, and `nest_tau > 0` when `nest_topzonewidth > 0`, else stop;
5. stop if `nest_guardwidth <= 0.` or `nest_zonewidth < 0.`;
6. stop if `nest_tau <= 0.` while `nest_zonewidth > 0.` (see the `nest_tau` row above);
7. stop if a nested direction does not impose both of its faces (see the `nest_lateral` row).

## 5. File format `nesting.inp.<expnr>.nc`

**Four schema versions are normative** (`udales_nesting_schema = 1..4`; the reader's `NESTIO_SCHEMA_MIN`/`NESTIO_SCHEMA_MAX` are 1 and 4, and a file outside that range is rejected). Version 1 is the original file. Version 2 adds

* `flux_residual(time)` — the net boundary flux of the data **as stored**, i.e. *after* any
  divergence correction — together with the `fluid_lateral_area` attribute giving the area it was
  summed over, so the solver can validate every stored level at initialisation without re-reading
  the boundary slabs. Both are sums over **all four** lateral faces, and there is no field
  recording a narrower scope. A run that imposes only some of the four (`nest_lateral`, or
  `BCxm`/`BCym` nesting one direction and leaving the other periodic) therefore **cannot be
  certified by them** — a file balanced over four faces is generally not balanced over a subset.
  `check_stored_flux` detects that case and recomputes over the imposed faces instead of trusting
  the header; since the writer corrects over all four faces and has no face-subset option, such a
  file will fail that check. **A partially nested child is not supported by the offline writer**:
  either nest all four lateral faces, or produce a file balanced over the set to be imposed;
* an **optional** full-domain initial condition `u_init`/`v_init`/`w_init`, flagged by the
  `has_initial_condition` attribute, for `l_nest_initfromparent`.

**Version 3 (v2, nested top)** adds the **optional** top slabs, flagged by `has_top`:

```
dimensions:  nzt = nzone_top + 1 ;
variables:
  double zt_top(nzt) ;  double zm_top(nzt) ;   // child zf / zh of the top levels (zt_top's last
                                               // entry is the ghost centre zf(ktot+1) = 2 zh(ktot+1) - zf(ktot))
  double u_top(time, yf, xh, nzt) ;  u_top:stagger = "xh yf zf" ;
  double v_top(time, yh, xf, nzt) ;  v_top:stagger = "xf yh zf" ;
  double w_top(time, yf, xf, nzt) ;  w_top:stagger = "xf yf zh" ;
global attributes (schema 3, all required):
  :has_top = 0 or 1 ;  :nzone_top = ;  // 0 when has_top = 0; 1 <= nzone_top < ktot when has_top = 1
  :fluid_top_area = ;                  // GEOMETRIC fluid area of the lid (IIw at ktot+1), 0 when has_top = 0
```

Fortran sees `(nzt, x, y, time)`: the zone index first, as on the lateral slabs, and a rank's
`(i, j)` block is read as contiguous runs of `nzt*ni`. **Index convention:** level `m = 1..nzone_top+1`
is child `k = ktot - nzone_top + m`. For `u`, `v` the last level (`m = nzone_top+1`) is the ghost
centre above the lid; for `w` it is the lid face `zh(ktot+1)`. Horizontally the top slabs cover the
whole child grid at each component's own stagger (`u` on `xh(1..itot+1)`, `v` on `yh(1..jtot+1)`).

With `has_top = 1` the file's flux bookkeeping covers **five** faces: `net_volume_flux` and
`flux_residual` are sums over the four lateral faces **and the lid** (`+rhobh(ktot+1) w_top(lid) dx dy`
outward), and `flux_residual` is validated against the area `fluid_lateral_area + fluid_top_area`.
The writer's correction is one uniform outward normal-velocity increment over all five faces'
fluid area. The initial-condition block's `w_init` at the lid equals `w_top` at the lid at `time(1)`
(not zero), and the block is projected with that lid flux as a boundary datum.

A file with `has_top = 0` is a schema 2 file in every respect except the attribute values.

**Version 4 (v2 WP7, scalar nesting)** adds the parent's **scalars**: every scalar the file names is
carried on every slab the file has, at the cell-centre stagger `"xf yf zf"`. The scalar names are
the solver's own: `thl` (liquid-water potential temperature, K), `qt` (total specific humidity,
kg/kg) and the passive scalars `s1`..`sN` (the solver's `sv0(:,:,:,1..N)`, units as the case
defines them). `e12` (SGS TKE) is **not** a nested scalar: it is a model quantity of the child's own
resolution, not a parent field.

```
global attributes (schema 4, both required):
  :scalars = "thl qt s1 s2" ;   // space-separated, in this order: thl, qt, s1..sN; "" for none
  :nscalar = 4 ;
variables, for each scalar <s> in :scalars:
  double <s>_west (time, yf, zf, nz) ;   <s>_west:stagger = "xf yf zf" ;   // ... _east: same shape
  double <s>_south(time, xf, zf, nz) ;   <s>_south:stagger = "xf yf zf" ;  // ... _north
  double <s>_top  (time, yf, xf, nzt) ;  <s>_top:stagger = "xf yf zf" ;    // iff has_top = 1; zt_top
                                                                          // levels, ghost centre last
  double <s>_init (xf, yf, zf) ;         <s>_init:stagger = "xf yf zf" ;   // iff has_initial_condition
  // each carries :units
```

Index conventions are the cell-centre ones of the velocity slabs: the west slab covers `i = 1..nzone`,
the east `i = itot-nzone+1..itot`, south/north the same in `j`; the top slab `m = 1..nzone_top+1` is
child `k = ktot - nzone_top + m` at `zt_top`, `m = nzone_top+1` the ghost centre above the lid.
Scalars carry **no flux bookkeeping and no correction**: there is no scalar solvability condition,
so the writer stores them exactly as interpolated, and `net_volume_flux`/`flux_residual` stay
velocity-only. The value check (non-finite or fill) covers the scalar slabs and blocks too.

A file with `scalars = ""` is a schema 3 file in every respect except the attribute values.

**All versions must load and run.** A version 1 file has none of the additions and behaves exactly as
before: the solver recomputes the residual from the boundary slabs, with a warning, and
`l_nest_initfromparent` is an error against it. Everything a later version adds is therefore optional
on read: version 2's `flux_residual`/`fluid_lateral_area`/`has_initial_condition` are required only
of a file declaring schema >= 2, `has_top`/`nzone_top`/`fluid_top_area` only of schema >= 3, and
`scalars`/`nscalar` only of schema 4. With `has_top = 0` or `scalars = ""` the file behaves like the
previous version; a schema 4 file with `scalars = ""` additionally prints a WARNING that the scalars
are not nested. A file with top slabs run with `nest_top = .false.` ignores them, with a note.

CDL dimension order below; **Fortran sees the reverse**. The decomposed index is deliberately the
outermost spatial dimension so a rank's hyperslab is one contiguous run.

```
dimensions:
  time = UNLIMITED ;
  zf = ktot ;  zh = ktot+1 ;
  xf = itot ;  xh = itot+1 ;  yf = jtot ;  yh = jtot+1 ;
  nz  = nzone ;  nzh = nzone+1 ;
variables:
  double time(time) ;
  double xf(xf), xh(xh), yf(yf), yh(yh), zf(zf), zh(zh) ;
  double rhobf(zf), rhobh(zh) ;
  double net_volume_flux(time) ;   // net boundary flux BEFORE correction (provenance).
                                   // Post-correction it is ~1e-16 and carries no information,
                                   // so readers must NOT assume this variable is zero.

  // SCHEMA >= 2, required:
  double flux_residual(time) ;     // net boundary flux of the data AS STORED, same functional
                                   // and same sign convention as net_volume_flux. This is what
                                   // the solver validates at init, normalised by its own total
                                   // fluid boundary area, instead of re-reading the slabs.

  // SCHEMA >= 2, present iff has_initial_condition = 1:
  double u_init(xh, yf, zf) ;      u_init:stagger = "xh yf zf" ;
  double v_init(xf, yh, zf) ;      v_init:stagger = "xf yh zf" ;
  double w_init(xf, yf, zh) ;      w_init:stagger = "xf yf zh" ;
                                   // The full child-grid velocity at time(1). Discretely
                                   // solenoidal on the child grid, with the boundary-normal
                                   // velocities equal to the (corrected) slab values at that
                                   // time and w = 0 on the floor and the lid, so a cold start
                                   // from it begins divergence free and consistent with the
                                   // imposed boundary. Fortran sees (z, y, x): a rank's (i,j)
                                   // block is contiguous in z.

  // west / east slabs: decomposed index is y
  double u_west (time, yf, zf, nzh) ;   u_west:stagger  = "xh yf zf" ;
  double v_west (time, yh, zf, nz ) ;   v_west:stagger  = "xf yh zf" ;
  double w_west (time, yf, zh, nz ) ;   w_west:stagger  = "xf yf zh" ;
  //  ... u_east, v_east, w_east: identical shapes

  // south / north slabs: decomposed index is x
  double u_south(time, xh, zf, nz ) ;   u_south:stagger = "xh yf zf" ;
  double v_south(time, xf, zf, nzh) ;   v_south:stagger = "xf yh zf" ;
  double w_south(time, xf, zh, nz ) ;   w_south:stagger = "xf yf zh" ;
  //  ... u_north, v_north, w_north

// global attributes (all required):
  :Conventions = "CF-1.8" ;  :udales_nesting_schema = 1, 2, 3 or 4 ;
  :divergence_corrected = 1 ;
  :itot = ; :jtot = ; :ktot = ; :nzone = ; :xlen = ; :ylen = ;
  :parent_model = ; :parent_dx = ; :parent_dt = ;
  :child_origin_x = ; :child_origin_y = ; :rotation_deg = 0. ;
  :created = ; :creator = ; :tool_version = ;
  :child_dt = ;        // OPTIONAL: child timestep; without it the temporal-refinement guard is skipped
  :parent_dy = ; :parent_dz = ;   // OPTIONAL: smallest parent spacings in y and z; the writer's
                                  // spatial-refinement guard is the largest per-axis ratio it knows

// SCHEMA >= 2, both required (schema 3 adds has_top, nzone_top, fluid_top_area and schema 4
// adds scalars, nscalar; both are described above):
  :has_initial_condition = 0 or 1 ;   // whether u_init/v_init/w_init are present
  :fluid_lateral_area = ;             // GEOMETRIC (no density) fluid area of the four lateral
                                      // boundary faces that flux_residual was summed over. The
                                      // solver compares it against its own IIu/IIv area and
                                      // falls back to the full recompute if they disagree, so a
                                      // mask mismatch between writer and solver is caught rather
                                      // than trusted.
```

**Coordinates are child-relative.** `xf`, `xh`, `yf`, `yh` are the child's own grid, starting at
0 -- what `nestio_validate` compares against the run's `xh(1:itot+1)` to `nestio_tol = 1e-10` of
`xlen`. The child's position in the parent is carried **only** by `child_origin_x`/`child_origin_y`
(metres, parent coordinates); a writer working in parent coordinates subtracts them before
writing. `zf`/`zh` are the run's vertical and are not shifted.

**Index conventions.** The west slab covers child cells `i = 1..nzone` (centres) and faces
`i = 1..nzone+1`. The east slab covers centres `i = itot-nzone+1..itot` and faces
`i = itot-nzone+1..itot+1`; **its first slab index corresponds to the lowest global index**, i.e.
slab index `m` ↔ global `i = itot-nzone+m` for centres and `i = itot-nzone+m` for faces
(so `m = nzone+1` ↔ `i = itot+1`). South/north follow the same rule in `j`.

**Units** `m s-1` for the slabs; `net_volume_flux` and `flux_residual` carry `m3 s-1` (they are
`sum(rho u_n dA)` with `rhobf == 1`, see the density convention below). Missing/NaN values are an
error, not a sentinel: the reader checks every slab (lateral and, schema 3, top) and every initial-condition block it reads
(`nestio_check_values`) for non-finite elements and for the variable's `_FillValue` (netCDF's
default fill for doubles when none is declared) and aborts, naming the variable, the time level
and the first offending element. A NaN would otherwise pass the flux assertion silently, since
`abs(NaN) > tol` is false.

**Density convention.** Fluxes are weighted by `rhobf(k)` on both the writer and the solver side,
matching DALES's `openboundary_divcorr`. uDALES's own Poisson RHS carries no density (design F1),
so the two agree exactly while `rhobf == 1`, which is always. Both sides must use the same
convention or the runtime flux assertion can fire spuriously.

The one place the two conventions cannot be reconciled is the initial-condition block, which is
projected with the solver's own **density-free** divergence operator: a file carrying an initial
condition must therefore have `rhobf == rhobh == 1`, and the writer refuses anything else rather
than storing a field whose boundary flux does not close.

## 6. `src/nesting_read.f90` — input only, no scheme knowledge

Must not `use nesting`. Standalone and separately compilable.

```fortran
module nesting_read
  implicit none;  save;  private
  public :: nestio_open, nestio_validate, nestio_read, nestio_read_block, &
            nestio_read_top, nestio_close
  public :: nestio_hdr, nestio_header_type, nestio_tread
  public :: nestio_check_values, nestio_fill_value
  public :: nestio_nwords, nestio_word, nestio_has_scalar

  !> Schema versions this reader understands. A schema 1 file must keep loading
  !! and running exactly as before, so everything later schemas add is OPTIONAL here.
  integer, parameter :: NESTIO_SCHEMA_MIN = 1
  integer, parameter :: NESTIO_SCHEMA_MAX = 4

  type nestio_header_type
    integer :: schema = 0, itot = 0, jtot = 0, ktot = 0, nzone = 0, ntime = 0
    real    :: xlen = 0., ylen = 0., rotation_deg = 0.
    logical :: divergence_corrected = .false.
    logical :: has_flux_residual = .false.      ! schema 2
    real    :: fluid_lateral_area = 0.          ! schema 2
    logical :: has_initial_condition = .false.  ! schema 2
    logical :: has_top = .false.                ! schema 3
    integer :: nzone_top = 0                    ! schema 3
    real    :: fluid_top_area = 0.              ! schema 3: geometric lid area
    real, allocatable :: zt_top(:), zm_top(:)   ! schema 3
    character(len=512) :: scalars = ''          ! schema 4: space-separated, thl qt s1..sN
    integer :: nscalar = 0                      ! schema 4
    real, allocatable :: time(:), xf(:), xh(:), yf(:), yh(:), zf(:), zh(:)
    real, allocatable :: rhobf(:), rhobh(:), net_volume_flux(:), flux_residual(:)
  end type nestio_header_type
  type(nestio_header_type) :: nestio_hdr

  !> Open read-only on every rank and populate nestio_hdr. ierr/=0 on failure.
  subroutine nestio_open(fname, ierr)
    character(len=*), intent(in)  :: fname
    integer,          intent(out) :: ierr

  !> Compare the header against modglobal (itot,jtot,ktot,xlen,ylen,xf,xh,yf,yh,zf,zh),
  !! the schema version, AND the per-variable `stagger` attribute of every slab
  !! variable present. On mismatch, write a message naming the offending field
  !! and its two values, then stop 1. The stagger check matters because a file
  !! can have a correct grid and still lay the data out at the wrong staggered
  !! location, which would otherwise be read silently and wrongly.
  !! When has_initial_condition is set, u_init/v_init/w_init are additionally
  !! checked for presence, shape and stagger, on the same terms.
  subroutine nestio_validate()

  !> Read one time level of one variable, for this rank's range of the
  !! decomposed index. varname is e.g. 'u_west'. start2/count2 are 1-based in
  !! the decomposed (outermost spatial) index. buf is (n_zone_dim, n_z_dim, count2).
  subroutine nestio_read(varname, it, start2, count2, buf, ierr)
    character(len=*), intent(in)  :: varname
    integer,          intent(in)  :: it, start2, count2
    real,             intent(out) :: buf(:,:,:)
    integer,          intent(out) :: ierr

  !> Read a rectangular block of one full-domain, time-independent variable
  !! (u_init/v_init/w_init, schema 2). start2/count2 index y and start3/count3
  !! index x, 1-based; the whole vertical is read. buf is (nz, count2, count3),
  !! matching the file's Fortran dimension order (z, y, x).
  subroutine nestio_read_block(varname, start2, count2, start3, count3, buf, ierr)
    character(len=*), intent(in)  :: varname
    integer,          intent(in)  :: start2, count2, start3, count3
    real,             intent(out) :: buf(:,:,:)
    integer,          intent(out) :: ierr

  !> Read one time level of a top slab (u_top/v_top/w_top, schema 3, v2) over
  !! a horizontal block: starti/counti index x, startj/countj index y, 1-based;
  !! all nzt = nzone_top+1 levels are read. buf is (nzt, counti, countj).
  !! Checked by nestio_check_values like every other read.
  subroutine nestio_read_top(varname, it, starti, counti, startj, countj, buf, ierr)

  subroutine nestio_close()
end module
```

Further public entities, documented at their definition in `src/nesting_read.f90`:
`nestio_check_values` (the non-finite and fill-value check of section 5, applied to every read),
`nestio_fill_value` (a variable's `_FillValue`, from the metadata cache), and `nestio_nwords`,
`nestio_word`, `nestio_has_scalar` (parse and query `nestio_hdr%scalars`).

**Metadata cache.** A variable's id, dimension lengths and `_FillValue` are looked up once and cached
(`NVCACHE = 160` slots, enough for every variable a schema 4 file can carry: 18 velocity variables
plus six per scalar for up to 22 scalars: `thl`, `qt` and 20 passive), so a slab read issues no uncached metadata
calls on a shared filesystem. `nestio_open` closes the file again on any error return, and the
schema >= 2 header block is only read for schemas up to `NESTIO_SCHEMA_MAX`.

`nestio_read` must report the elapsed wall time cumulatively in a public
`real :: nestio_tread = 0.` so the I/O fraction can be reported (design §6.2).

## 7. `src/nesting_scheme.f90` — the scheme

**Call order (normative).** `nesting_init` must be called *after* `readinitfiles`, because it
positions the parent time buffer on `timee` and `readinitfiles` is what assigns `timee`
(`modglobal.f90:481` declares it with no initialiser). Its own prerequisites `createmasks` and
`calcfluidvolumes` must still precede it. Getting this wrong traps on a Debug build and silently
breaks restart parity on a Release one — see design §9.5.

The module is `nesting_scheme` (`src/nesting_scheme.f90`). Its public surface, from its `public ::` lines:

* **Scheme routines** (called from `program.f90` and `modboundary`, design §9.3): `nesting_init`,
  `nesting_update_target`, `nesting_apply`, `nesting_boundary`, `nesting_bcpup`, `nesting_stats`,
  `nesting_finalize`.
* **Test hooks**, which must be the same code the solver uses (no duplicated logic) and are exercised
  by `src/tests.f90`: `nest_shape_fn`, `nest_union`, `nest_stagger_coord`, `nest_flux_residual`,
  `nest_flux_split`, `nest_time_interp`, `nest_record_end_warnings`, `nest_injection`,
  `nest_nsolid_zone`, `nest_nscalars`, `nest_scalar_misfit`.
* **Queries for `modboundary`** (which ghosts nesting owns): `nest_owns_top`, `nest_owns_scalars`.
* **Namelist variables**: every `&NESTING` key of section 4.

The hooks beyond the first four below, in one line each:
`nest_time_interp(y1, y2, y3, y4, h1, h2, h3, th, mode)` is the time interpolant for one sample
(mode 1 linear, mode 2 Hermite; `eval_target` calls the same routines);
`integer nest_record_end_warnings()` counts the end-of-record warnings issued since `nesting_init` (0 or 1);
`nest_injection(eguard, erelax, lreset)` returns this rank's energy-injection accumulators and optionally zeroes them;
`integer nest_nsolid_zone()` is the MPI-reduced number of solid points found inside the zone;
`integer nest_nscalars(names)` is the number of nested scalars and their names;
`nest_scalar_misfit(n, rms, npts)` is the MPI-reduced zone rms misfit of scalar `n` and its point count.

The first four, which pin the numerics:

```fortran
  !> Shape function W(s). ishape: 1 raised cosine, 2 quintic.
  !! W=1 for s<=limp; 0 for s>=limp+lrel; C1 (ishape=1) or C2 (ishape=2) between,
  !! with zero slope at BOTH ends.
  real function nest_shape_fn(s, limp, lrel, ishape)

  !> Bounded union W = 1 - product(1-w(1:n)).
  real function nest_union(w, n)

  !> Physical coordinate of staggered variable ivar (1=u,2=v,3=w) at LOCAL indices i,j,k.
  !! u -> (xh(ig), yf(jg), zf(k));  v -> (xf(ig), yh(jg), zf(k));  w -> (xf(ig), yf(jg), zh(k))
  !! with ig = i + zstart(1) - 1, jg = j + zstart(2) - 1.
  subroutine nest_stagger_coord(ivar, i, j, k, x, y, z)

  !> Net volume flux of the predicted velocity through the domain boundary,
  !! summed over FLUID faces only (IIu/IIv/IIw), MPI-reduced over comm3d,
  !! normalised by the total fluid boundary area so the tolerance is dimensionless.
  !! This is Phi over all six faces (design section 3.1).
  real function nest_flux_residual(pup, pvp, pwp, rk3coef)

  !> The same quantity, split into the total and the part the LID carries.
  subroutine nest_flux_split(pup, pvp, pwp, rk3coef, phi_all, phi_lid)
```

**What the flux assertion asserts.** `nesting_bcpup` tests `phi_all` under a rigid lid
(`BCtopm_freeslip`/`BCtopm_noslip`, design case A) and `phi_all - phi_lid` under a leaky one
(`BCtopm_pressure`, case B). Under a rigid lid `bcpup` forces `w* = 0` at `ke+1`, so `phi_lid` is
identically zero and the two are the same number. Under a leaky lid the top face is not a datum:
`bcpup` sets `w*` there from the accumulated pressure and `tderive` adds the matching increment,
which is exactly the Dirichlet-in-the-mean-mode row the solver pins (design F3). The projection is
therefore complete for any net flux, `Phi_total = 0` is **not** a solvability requirement, and the
lid flux is the child breathing against its reservoir rather than an error. What must still vanish
is the flux through the faces the scheme controls. `l_nest_fluxassert` therefore stays on by default
in both cases.

**Faces inside solids.** A boundary face or ghost value whose first interior point is solid at the
component's own stagger (`IIu`/`IIv`/`IIw`) is set to **zero**, not to the parent value, in both
`nesting_bcpup` and `nesting_boundary` (design §4). This is what makes the fluid-face $\Phi$ the
whole flux the Poisson right-hand side sees: an unmasked parent value on a solid face would push its
flow through the building, and since the assertion sums fluid faces only it could not see the
divergence source that creates. The writer must balance the fluid faces only (`FaceMasks`) for the
same reason. `nesting_bcpup` also sets `um`/`u0` at the imposed faces to the target it imposes, so
the integrated field is consistent with the projection at every substep rather than only after the
next `boundary` call. Unit test U45 pins both.

**Target time.** `nesting_update_target` evaluates the target at `timee`, which `tstep_update`
sets to $t^{n+1}$ at the first substep, so all three RK3 substeps of a step relax towards, and
`nesting_bcpup` imposes, the same target $\tilde q(t^{n+1})$ (design §1.2). This matches
`timedep` and the driver inflow.

**Nested top (v2, `nest_top`, design case C).** The top is a fifth imposed face, slab index 5:

* **Zone.** A vertical weight `W_top = nest_shape_fn(zh(ktot+1) - z, nest_topguardwidth,
  nest_topzonewidth, nest_shape)` at each component's own stagger height, joined to the lateral face
  weights by the same bounded union. A zone point takes its target from the face whose weight is
  largest and whose slab contains it, so the top band reads the top slab and the lateral bands
  their own, also in the corners.
* **Lid.** `nesting_bcpup` sets `pwp(i,j,ke+1) = w_top(lid)/rk3coef`, `wp(ke+1) = 0` and
  `wm`/`w0(ke+1)` to the target (the lateral-face pattern), so `w(ke+1)` evolves only with the
  target. `nesting_boundary` sets `w0`/`wm(ke+1)` to the target and the ghost centres
  `u0`/`um(ke+1)`, `v0`/`vm(ke+1)` to `u_top`/`v_top` at the ghost level, over `ib-1..ie+1`,
  `jb-1..je+1`, after the lateral faces (so the corners take the top value). Masked like the lateral
  faces: a `u`/`v` ghost value whose cell below the lid (`k = ke`) is solid is zero, and a lid `w` with
  `IIw(i,j,ke+1) = 0` is zero; the same `IIw(ke+1)` defines `fluid_top_area`.
* **Flux.** The lid is now a controlled face: the assertion is on `phi_all` (all six faces; the floor
  contributes zero), exactly the rigid-lid path. `check_stored_flux` validates the five-face
  `flux_residual` against `area_lat + area_top`, and its recompute path adds the lid term from
  `w_top`.
* **Pressure.** Unchanged. The FFT solver keeps its regularisation (design F3, `modpois.f90`
  `initpois`): the horizontal-mean mode has a Dirichlet row across the top cell (mean `p = 0` on the
  lid face), every other mode is Neumann. Because `tderive` never corrects `w(ke+1)`, the lid stays
  at the parent's value, and with `Phi = 0` the mean-mode Dirichlet row only fixes the pressure
  constant (the implied lid gradient is `Phi`-proportional, hence zero). With `Phi != 0` the solve
  still succeeds and the imbalance stays behind as a horizontally uniform divergence
  `Phi/(itot jtot dx dy dzf(ktot))` (`Phi` the net outflow, m3 s-1) in the top cell layer (design
  section 3.2), which is why the five-face flux assertion is the guard. Integration case I11 (`TestI11UnbalancedLid`) checks this.
  The child's pressure is referenced to its own lid, not to the parent's.
* **Scalars at the top** are nested with a schema 4 file (below): the scalar ghost `ke+1` takes the
  top slab's ghost level, overriding `BCtopT`/`BCtopq`/`BCtops`.

**Scalar nesting (v2 WP7, schema 4).** Every scalar the child carries is nested: `thl` when
`ltempeq`, `qt` when `lmoist`, and `s1..s{nsv}`. There is no switch -- nesting the velocity but not
the scalars lets the parent's stratification, moisture and tracer plumes stop at the child's faces.

* **Which file.** A schema 4 file must name every scalar the child carries, or `nesting_init`
  aborts naming the missing ones; scalars the file carries and the child does not are ignored, with
  a note. A schema 1-3 file has no scalars: the child then runs as before (profile inlet and
  convective outflow under the nesting BCs, the top scalar BCs unchanged) and `nesting_init`
  prints a WARNING that its scalars are not nested.
* **Zone.** One more stagger, the cell centre (`ivar = 4`, `IIc`): the same face weights at
  `(xf, yf, zf)`, the same bounded union with the top band, the same IBM masking and `nest_nwall`
  erosion, the same building-free rule. All scalars share the one zone list.
* **Relaxation.** The momentum update verbatim on `thlp`/`thlm`, `qtp`/`qtm` and `svp`/`svm`, with
  the same `nest_tau` (one relaxation time for velocity and scalars), wherever `W > 0` -- inflow and
  outflow alike.
* **Ghosts** (`nesting_boundary`, after the scalar BCs, on the nested faces only). Lateral: the
  ghost `i = ib-1` takes the parent value of the first cell `i = ib` (slab `m = 1`), `ie+1` that of
  `ie` (`m = nzone`), and likewise in `j`, over `k = kb..ke` and the tangential ghost range
  `ib-1..ie+1`/`jb-1..je+1` -- the zero-gradient rule the tangential velocities use. Top: the ghost
  `ke+1` takes the top slab's ghost-centre level (a true parent value, `zf(ke+1)`). Scalar ghosts are
  **not** IBM-masked: zero is not a neutral value for `thl`, and a scalar inside a solid is never used.
* **Facets keep their own physics.** Wall and facet fluxes (`wfuno`, heated ground and roof facets
  in the mixed-convection cases) are the child's own; nesting touches only the zone and the ghosts.
* **Initial condition.** With `l_nest_initfromparent` the `<s>_init` blocks set `thl0`/`thlm`,
  `qt0`/`qtm`, `sv0`/`svm` like `u_init` sets `u0`/`um`.
* **Buoyancy** is unchanged: the reference is the child's own fluid-mean `thvh(z)`. A horizontally
  uniform reference only shifts the hydrostatic pressure, which the projection removes (the
  mean-mode argument under "Pressure" above), so velocities do not depend on it.
* **Diagnostics.** `nesting_stats` reports the zone rms misfit of each nested scalar next to the
  velocity's. Scalars have no assertion.
* **The child's own scalar BCs, as implemented.** On a nested direction (`BCxm`/`BCym` = nesting)
  `modboundary::boundary` skips the scalar inlet routines (`x?i_profile`/`_driver`, which also
  overwrite the first interior cell) and the convective outlets, so nothing overwrites the nested
  ghosts. Every halo layer is filled: `ih`/`jh`/`kh` for `thl0`/`qt0` and their `m` fields, `ihc`/`jhc`/
  `khc` for `sv0`/`svm` and for `thl0c`, the wide-halo copy the kappa scheme advects. The top scalar
  BC (`BCtopT`/`BCtopq`/`BCtops`) still runs and is then overwritten at a nested top.
* **`reassure_fluxtop_boundary` (fix, applies to the velocity too).** `closurebc` re-imposes the
  top flux condition just before the subgrid diffusion; with a nested top that replaced the parent
  `u`, `v` ghosts at `ke+1` by zero-gradient ones, dropping the parent's shear at the lid from the
  SGS stress. It now leaves the ghosts nesting owns alone (`nest_owns_top`, `nest_owns_scalars`).
* **Order in the step.** `nesting_apply` overwrites `thlp`/`qtp`/`svp` in the zone like `up`; of the
  routines after it only `purifiers` touches a scalar tendency, and it is a sink placed by the case.

**Behaviours fixed in the PR #376 review round (all in the code above).**

* *`bnd_mask` reads halo-exchanged masks.* `IIu`/`IIv`/`IIw` carry no valid halos, so `build_bnd_masks`
  builds `bmsk`, the three fluid masks as reals with exchanged halos (the domain-edge faces `u(ie+1)`,
  `v(je+1)` come from the rank's own mask). A tangential index one past the rank's range reads the
  neighbour's mask, so the face masking is exact across MPI seams and decomposition independent; the
  index is clamped back to the edge cell only at a true domain edge, where the halo is a periodic wrap.
* *`init_from_parent` recomputes the half levels and `thv`.* When it sets the scalars it re-runs
  `calc_halflev` and `thermodynamics`, so `thv0h`/`thvh`/`thvf` are the parent's on the first substep
  rather than `prof.inp`'s.
* *Diagnostic interior.* The grad-p diagnostic's interior excludes solid points, `w` at the ground and
  eroded zone points; the fluid points outside the zone's geometric footprint are counted.
* *Reader caching.* The metadata cache holds 160 variables and also caches `_FillValue`
  (`NVCACHE`, `nestio_fill_value`), so no slab read issues uncached metadata calls.
* *Parent-side.* Continuation only on a warm start, the schedule moving past the last kept record and
  the non-periodic-boundary abort are specified in section 9.

**I/O, as implemented.** Every rank opens the file read-only and reads its own hyperslab; the one
new level at a parent-interval crossing is read synchronously at that crossing. There is no rank-0
scatter and no read-ahead (design §6.3, as revised).

Zone storage uses `zone_type` (design §9.2). The relaxation update is design §1.2, verbatim:

```fortran
qstar = qm(i,j,k) + rk3coef*qp(i,j,k)
qnew  = tgt + (qstar - tgt) * exp(-w * rk3coef / tau)      ! tau==0 => qnew = tgt
qp(i,j,k) = (qnew - qm(i,j,k)) / rk3coef
```

## 8. Ownership — do not edit files you do not own

| Package | Owns |
|---|---|
| **W1-IO** | `src/nesting_read.f90` |
| **W1-PY** | `tools/python/udprep/nesting.py`, `tools/python/tests/test_nesting.py` |
| **W2-CORE** | `src/nesting_scheme.f90` |
| **W2-INT** | `src/modglobal.f90`, `src/modstartup.f90`, `src/in_readnamelists.f90`, `src/program.f90`, `src/modboundary.f90` |
| **W3-TEST** | `src/tests.f90`, `tests/test_suites.yml`, `tests/integration/nesting/**` |
| **D1-DUMP** | `src/nesting_parent.f90`, `tests/validation/nesting/test_nestparent_tiny.py` (the parent-side zone dump, section 9) |

`CMakeLists.txt` needs no change: `file(GLOB_RECURSE src_f90 CONFIGURE_DEPENDS "src/*.f90")` picks the nesting sources up (verified; re-run CMake to see a new file). The table is the original work-package split and is kept as a record. The namelist read and broadcast is in `src/in_readnamelists.f90`, not `modstartup`, and the guards of section 4 are in `modstartup::checkinitvalues`.

## 9. nestparent files `nesting.out.<ipx>.<ipy>.<expnr>.nc`, `nesting.out.init.<ipx>.<ipy>.<expnr>.nc`

**Written by the parent** (`src/nesting_parent.f90`, namelist `&NESTPARENT`, design section 6.2), read by
whatever builds a child's `nesting.inp` -- `tests/validation/nesting/caselib.NestParent` today, other
tools tomorrow, which is why the layout is specified here.  These files are **raw parent velocity**:
no flux correction, no projection; section 5's file is produced from them by the same writer that
produces it from full field dumps.

**Namelist.**

| Name | Default | Meaning |
|---|---|---|
| `l_nest_parent` | `.false.` | switch |
| `dt_nest_parent` | `1.` | dump interval [s]; tested at `rk3step == 3` on the absolute schedule `tinstantstart + n*dt_nest_parent` the instantaneous field dump uses (`out_instants.f90`), the first dump being the first schedule instant at or after `btime`; at or below the timestep every step is written |
| `nest_parent_x0`, `nest_parent_y0` | `0.` | child box origin, parent coordinates [m]; **must coincide with parent cell faces** (`xh`, `yh`) or the run aborts |
| `nest_parent_xsize`, `nest_parent_ysize` | `-1.` | child box size [m]; the far faces must be parent faces too |
| `nest_parent_nzone` | `0` | band thickness in **parent** cells inside each lateral face of the box: the child's guard + ramp (or its stored `nzone`, whichever is wider) on the parent grid, rounded up, **plus one cell** for the tangential-slope stencil of `udprep.nesting.conservative_interpolate`; `2 * nest_parent_nzone` must be below the box size |
| `l_nest_parent_init` | `.true.` | write the whole box once, at the first dump, for the child's initial condition |
| `nest_parent_ztop` | `-1.` | **v2, nested top.** The child's lid height [m] in parent coordinates; **must be a parent z-face** `zh(klid)` with `klid <= ktot` (strictly below the parent's own lid, so the child's ghost cell lies inside the parent), else the run aborts. `<= 0`: no top band (a full-depth child) |
| `nest_parent_nzone_top` | `0` | top band depth in **parent** cells below the lid (>= 1 when `nest_parent_ztop` is set): the child's `nzone_top` on the parent grid, rounded up, plus one for the prolongation stencil; the band also takes the ghost cell `klid` above the lid |

**Index convention.** Global 1-based parent cell indices, as `itot`/`jtot` count them. `u(i)` is the
x-face `xh(i)` west of cell `i`, `v(j)` the y-face `yh(j)` south of cell `j`, `w(k)` the z-face
`zh(k)` below cell `k`.  A block covering cells `i1..i2`, `j1..j2` carries `u` on faces `i1..i2+1`,
`v` on `j1..j2+1` and `w` on `1..ktot+1` (the lid value included), i.e. the complete staggered set
of those cells.  Blocks written by different ranks overlap on their shared faces (and the four strips
of the band overlap at the box corners); overlapping values are identical, the upper face coming from
the halo exchanged immediately before the dump.

**Band file** `nesting.out.<ipx>.<ipy>.<expnr>.nc`, one per rank whose subdomain meets the band; a rank
that misses it writes nothing.  For each of the four strips the rank intersects -- west and east are
`nest_parent_nzone` cells wide over the box's full `j` range, south and north `nest_parent_nzone` cells
deep over the full `i` range -- one block, named by the strip:

```
dimensions:
  time = UNLIMITED ;  zt = ktot ;  zm = ktot+1 ;
  xt_west = i2-i1+1 ;  xm_west = i2-i1+2 ;  yt_west = j2-j1+1 ;  ym_west = j2-j1+2 ;
  // ... _east, _south, _north for the strips this rank writes; absent otherwise
variables:
  float time(time) ;  float zt(zt), zm(zm), xt_west(xt_west), xm_west(xm_west), ... ;   // m
  float u_west(time, zt, yt_west, xm_west) ;   u_west:stagger = "xh yf zf" ;
  float v_west(time, zt, ym_west, xt_west) ;   v_west:stagger = "xf yh zf" ;
  float w_west(time, zm, yt_west, xt_west) ;   w_west:stagger = "xf yf zh" ;
  float thl_west(time, zt, yt_west, xt_west) ;  thl_west:stagger = "xf yf zf" ;   // schema 3, per scalar,
  //  ... qt_west, s1_west, ... and the same for _east/_south/_north/_top, each with units from the scalar
  //  each carries i_start, i_end, j_start, j_end (the block's cells, global 1-based),
  //  units = "m/s", _FillValue = -999.f ;  CDL order shown, Fortran sees the reverse
// global attributes:
  :udales_nestparent_schema = 3 ;  :itot, :jtot, :ktot, :dx, :dy ;   // NESTPARENT_SCHEMA; 1 before v2, 2 with the top block
  :box_x0, :box_y0, :box_xsize, :box_ysize ;                 // the namelist box
  :box_i_start, :box_i_end, :box_j_start, :box_j_end, :box_ni, :box_nj ;   // the box in cells
  :nzone = nest_parent_nzone ;  :dt_nest_parent ;
  :myidx, :myidy, :nprocx, :nprocy, :rank_i_start, :rank_i_end, :rank_j_start, :rank_j_end ;
  :has_top, :ztop, :nzone_top, :top_k_start, :top_k_end ;       // see "Top block" below
  :scalars = "" or "thl qt s1 ..." ;  :nscalar = 0 or the number listed ;   // schema 3
  :index_convention = <the paragraph above, in one line> ;
```

**Scalars (schema 3, v2 WP7).** `NESTPARENT_SCHEMA = 3` in `src/nesting_parent.f90`. When the parent carries scalars (`thl` if `ltempeq`, `qt` if
`lmoist`, `s1..s{nsv}`) every block -- the four strips, the top block and the initial block --
also carries `<s><suffix>` at `"xf yf zf"` over the block's cells (`(time, zt, yt, xt)`, top
`(time, zt_top, yt_top, xt_top)`), and the global attribute `:scalars` lists them as in the nesting
file (with `:nscalar`, their number). `:udales_nestparent_schema = 3`.

**Top block (schema 2, v2).** With `nest_parent_ztop` set, every rank whose subdomain meets the box
writes a fifth block `top` over its part of the whole box, cells `kt1 = klid - nest_parent_nzone_top`
.. `kt2 = klid` (the last is the child's ghost cell), with its own vertical dimensions:

```
dimensions:  zt_top = kt2-kt1+1 ;  zm_top = kt2-kt1+2 ;  xt_top, xm_top, yt_top, ym_top ;
variables:   float zt_top(zt_top) = zf(kt1:kt2), zm_top(zm_top) = zh(kt1:kt2+1) ;
             float u_top(time, zt_top, yt_top, xm_top), v_top(time, zt_top, ym_top, xt_top),
                   w_top(time, zm_top, yt_top, xt_top) ;  // + k_start, k_end (w: kt2+1)
// global attributes (all files, schema 2):  :has_top = 0|1 ;  :ztop ;  :nzone_top ;
//                                           :top_k_start = kt1 ;  :top_k_end = kt2 ;
```

The four strips stay full height. A schema 2 file with `has_top = 0` is a schema 1 file in every
other respect. Assembling the top: as for the box below, over `kt1..kt2` (`w`: `kt1..kt2+1`).

**Initial-block file** `nesting.out.init.<ipx>.<ipy>.<expnr>.nc`, one per rank whose subdomain meets the
box, written once at the first dump time (the instant of the band's first record, from the same
field).  Same global attributes; no time dimension, a scalar `time`; one block `u(zt, yt, xm)`,
`v(zt, ym, xt)`, `w(zm, yt, xt)` with dimensions `xt, xm, yt, ym` over the rank's part of the box.

**Assembling the box.** Allocate `u(ni+1, nj, ktot)`, `v(ni, nj+1, ktot)`, `w(ni, nj, ktot+1)` over
the box, place every block by its `i_start`/`j_start` offset from `box_i_start`/`box_j_start`, and
treat what no block covered as missing (the reader uses `NaN`, so a slab cut or a prolongation stencil
that reaches past the band fails loudly instead of taking zeros).  `time` is single precision, as is
`fielddump`'s, and the velocities are single precision converted by the netCDF library from the
solver's doubles exactly as `fielddump`'s are -- a child built from either source is bit-identical.

**Continuation, schedule and box limits (as implemented).**

* *Warm start continues, cold start clobbers.* With `lwarmstart` the existing band and init files are
  reopened and the series continues from the record at the restart time. On a cold start existing
  `nesting.out.*` files are **not** continued: they are overwritten, because a new series must not be
  appended to a stale one.
* *The schedule moves strictly past the last kept record.* The record at the restart time is kept; if
  `btime` is an exact multiple of `dt_nest_parent` the first scheduled dump would land on it again and
  write a near-duplicate level, so `tnextnestparent` is advanced past the last kept record (the same
  value on every rank).
* *The child box must not touch a non-periodic parent boundary.* `nestparent` runs after the halo
  exchange and before `boundary`, so at a non-periodic `BCxm`/`BCym` domain edge the face values it
  would read are the periodic wrap, not the parent's boundary condition. If the box reaches cell 1 or
  `itot` (`jtot`) in a non-periodic direction the run aborts; move the box at least one cell in.
* Every netCDF define and attribute call is checked, so a failed write aborts instead of leaving a
  silently truncated file.

**Cost accounting.** The parent prints, for the first dump and every 100th, the bytes written over
all ranks and the wall time of the write calls on the slowest rank, and a run total at exit
(`nestparent: <n> dumps, <MB> MB in total (all ranks), <s> s in the write calls (slowest rank)`).

