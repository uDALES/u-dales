!> \file nesting_parent.f90
!!  Parent-side zone dump for one-way nesting (design section 6.2, plan item D1).
!!
!!  A nested child needs the parent's velocity only in a band just inside the
!!  child's lateral boundary -- the guard strip plus the relaxation ramp -- and,
!!  once, over the whole child box for its initial condition.  At the cadence
!!  the scheme requires (C_dump <= 2, i.e. a parent level every ~2 dx/U_max)
!!  full-domain field dumps are ~15x too large for a production parent, so this
!!  module writes ONLY that band, at its own cadence, in single precision.
!!
!!  Geometry.  The child box [x0, x0+xsize] x [y0, y0+ysize] is given in parent
!!  coordinates and must coincide with parent cell faces; the run aborts
!!  otherwise.  The band is the nest_parent_nzone parent cells inside each lateral
!!  face of the box -- the child's guard + ramp expressed on the parent grid,
!!  rounded up, plus one cell so that the tangential slopes of a refined child's
!!  prolongation (udprep.nesting.conservative_interpolate) have a neighbour on
!!  the inner side.  Each rank writes, for each of the four strips (west, east,
!!  south, north) it intersects, the rectangular intersection of that strip with
!!  its own subdomain.  The strips overlap at the box corners, so a corner rank
!!  writes those cells twice; that is a few nzone^2 columns and is accepted for
!!  the simplicity of four rectangles.  A rank whose subdomain misses the band
!!  writes nothing at all.
!!
!!  Staggering.  For a strip covering global parent cells i1..i2, j1..j2 (1-based,
!!  as in the namelist itot/jtot), u is written at the i1..i2+1 x-faces (xh),
!!  v at the j1..j2+1 y-faces (yh) and w at the ktot+1 z-faces (zh, the lid
!!  value included), so the strip carries the complete staggered set of the
!!  cells it covers.  The upper faces come from the halo, which is exchanged
!!  right before this routine runs (program.f90: halos, then fielddump, then
!!  nestparent).  The full-box initial block follows the same rule.
!!
!!  Top band (v2, design case C).  With nest_parent_ztop > 0 the child's lid
!!  sits inside the parent at the parent z-face zh(klid) = nest_parent_ztop,
!!  and a fifth block, 'top', covers the whole box horizontally over the
!!  nest_parent_nzone_top parent cells below the lid PLUS cell klid above it,
!!  which holds the child's ghost level (u, v at its centre, w up to its top
!!  face zh(klid+1)).  The lid must therefore be strictly below the parent's
!!  own (klid <= ktot).  The four strips stay full height.
!!
!!  Files.  nesting.out.<ipx>.<ipy>.<expnr>.nc, one per rank that writes, with
!!  time as the unlimited dimension; nesting.out.init.<ipx>.<ipy>.<expnr>.nc, one
!!  per rank whose subdomain meets the box, written once at the first dump
!!  time.  All index ranges are attributes, so any tool can assemble the box
!!  from the rank files without knowing the decomposition.  The format is
!!  specified in docs/udales-nesting-spec.md (section "nestparent files").
!!
!!  Cadence.  Dumps follow the absolute schedule tinstantstart + n*dt_nest_parent,
!!  the rule the instantaneous output (out_instants.f90) uses for its field
!!  dumps, also across warm starts: the first dump of a run is the first
!!  schedule instant at or after btime.  Tested at rk3step == 3 like the field
!!  dump, so lfielddump and l_nest_parent at the same interval write the same
!!  instants (test_nestparent_tiny builds a child from each and requires them
!!  bit-identical).  When dt_nest_parent is at or below the timestep every step is
!!  written.
!!
!!  \author Maarten van Reeuwijk, Imperial College London
!
!  This file is part of uDALES.
!
! uDALES is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! uDALES is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
! Copyright (C) 2016- the uDALES Team, Imperial College London.
!
module nesting_parent
  use mpi
  use netcdf
  implicit none
  private
  public :: initnestparent, nestparent, exitnestparent
  public :: l_nest_parent, dt_nest_parent, nest_parent_x0, nest_parent_y0, nest_parent_xsize, &
            nest_parent_ysize, nest_parent_nzone, l_nest_parent_init, &
            nest_parent_ztop, nest_parent_nzone_top
  save

  ! --- namelist &NESTPARENT ------------------------------------------------- !
  logical :: l_nest_parent      = .false. !< switch for the parent-side zone dump
  real    :: dt_nest_parent      = 1.      !< dump interval [s]; <= dt means every step
  real    :: nest_parent_x0    = 0.      !< child box origin, parent coordinates [m]
  real    :: nest_parent_y0    = 0.
  real    :: nest_parent_xsize = -1.     !< child box size [m]; must span whole parent cells
  real    :: nest_parent_ysize = -1.
  integer :: nest_parent_nzone = 0       !< band thickness inside each lateral face, parent cells
  logical :: l_nest_parent_init = .true.  !< write the whole box once, at the first dump
  real    :: nest_parent_ztop  = -1.     !< child lid height [m], a parent z-face; <= 0: no top band
  integer :: nest_parent_nzone_top = 0   !< top band depth below the lid, parent cells

  ! --- module state -------------------------------------------------------- !
  !> 2 adds the optional 'top' block (v2); 3 adds the scalars thl, qt, s1..sN
  !! on every block (v2 WP7). A file without either is a schema 1 file.
  integer, parameter :: NESTPARENT_SCHEMA = 3
  integer, parameter :: NPMAXSC = 2 + 20     !< thl, qt and up to 20 passive scalars
  integer, parameter :: NPIECE = 5, PTOP = 5
  character(len=5), parameter :: facename(NPIECE) = (/ 'west ', 'east ', 'south', 'north', 'top  ' /)
  real(kind=4), parameter :: nestparent_fill = -999.

  !> One strip of the band, restricted to this rank.  Index ranges are global
  !! 1-based parent cells; u covers faces i1..i2+1, v faces j1..j2+1.
  type piece_type
    logical :: active = .false.
    integer :: i1 = 0, i2 = 0, j1 = 0, j2 = 0
    integer :: vid_u = -1, vid_v = -1, vid_w = -1
    integer :: vid_s(NPMAXSC) = -1   !< the scalars, in the order of scname
  end type piece_type
  type(piece_type) :: piece(NPIECE)
  logical :: ltop = .false.        !< a top band is written (nest_parent_ztop > 0)
  integer :: klid = 0              !< zh(klid) = nest_parent_ztop
  integer :: kt1 = 0, kt2 = 0      !< top band cells; w on faces kt1..kt2+1
  !> Scalars written on every block: thl when ltempeq, qt when lmoist, then
  !! s1..s{nsv} -- every scalar the parent carries, the order a schema 4 child
  !! file lists them in.
  integer :: nsc = 0
  character(len=8) :: scname(NPMAXSC) = ''
  integer :: sckind(NPMAXSC) = 0, scisv(NPMAXSC) = 0
  character(len=256) :: sclist = ''

  integer :: ilo = 0, ihi = 0, jlo = 0, jhi = 0  !< box cells, global
  integer :: bi1 = 0, bi2 = 0, bj1 = 0, bj2 = 0  !< this rank's part of the box
  logical :: lband = .false.  !< this rank writes a band file
  logical :: lbox  = .false.  !< this rank meets the box (initial block)
  logical :: linitdone = .false.
  logical :: lkeptinit = .false.  !< continuing: the original init block is kept
  integer :: ncid = -1, nrec = 0, vid_time = -1
  real    :: tnextnestparent = 0.
  real(kind=8) :: tlastkept = -huge(1._8)  !< continuing: time of the last band record kept
  integer :: ndump = 0
  real(kind=8) :: bytes_run = 0.d0, twrite_run = 0.d0
  ! Built by concatenation in initnestparent, NOT by writing into fixed
  ! character positions of a template: the old form ('nestdump.xxx...' with
  ! fname(10:12) = cmyidx and so on) silently encodes the length of the file
  ! stem in six magic indices, so renaming the stem corrupts every name
  ! without any compiler or test complaining. Named to pair with the child's
  ! input: nesting.out.* is what a parent writes, the Python writer turns it
  ! into nesting.inp.*, and the child reads that.
  character(len=80) :: fname = ''
  character(len=80) :: fname_init = ''

contains

  !> Locate the box on the parent grid, work out this rank's pieces and open
  !! the band file.  Called after readinitfiles (timee/btime are known).
  subroutine initnestparent
    use modglobal, only : cexpnr, itot, jtot, ktot, xh, yh, zh, dzf, dx, dy, btime, kb, ke, &
                          tinstantstart, lwarmstart, BCxm, BCym, BCxm_periodic, BCym_periodic
    use modmpi,    only : myid, cmyidx, cmyidy
    use decomp_2d, only : zstart, zend
    implicit none
    integer :: ig1, ig2, jg1, jg2, ni, nj, n, ierr, ncont
    real(kind=8) :: tkeeptol
    logical :: exband, exinit

    if (.not. l_nest_parent) return

    tlastkept = -huge(1._8)   ! a re-initialisation must not inherit a previous series

    if (nest_parent_xsize <= 0. .or. nest_parent_ysize <= 0.) call nestparent_abort( &
      'nest_parent_xsize and nest_parent_ysize must be > 0')
    if (nest_parent_nzone < 1) call nestparent_abort('nest_parent_nzone must be >= 1')
    if (dt_nest_parent <= 0.) call nestparent_abort('dt_nest_parent must be > 0')

    call setup_np_scalars

    ! Box faces must be parent faces.  xh(i) is the west face of cell i.
    ilo = face_index(xh, itot, dx, nest_parent_x0, 'x0')
    ihi = face_index(xh, itot, dx, nest_parent_x0 + nest_parent_xsize, 'x0 + xsize') - 1
    jlo = face_index(yh, jtot, dy, nest_parent_y0, 'y0')
    jhi = face_index(yh, jtot, dy, nest_parent_y0 + nest_parent_ysize, 'y0 + ysize') - 1
    ni = ihi - ilo + 1
    nj = jhi - jlo + 1
    if (ni < 1 .or. nj < 1) call nestparent_abort('the child box is empty')
    if (2*nest_parent_nzone > min(ni, nj)) call nestparent_abort( &
      'the band would cover the whole box: 2 * nest_parent_nzone exceeds the box size in cells')
    ! nestparent runs after the halo exchange and before boundary, so at a
    ! non-periodic parent's domain edge the face values it would read are the
    ! periodic wrap, not the parent's boundary condition. Keep the box inside.
    if (BCxm /= BCxm_periodic .and. (ilo == 1 .or. ihi == itot)) call nestparent_abort( &
      'the child box touches the parent''s non-periodic x boundary; move it at least one cell in')
    if (BCym /= BCym_periodic .and. (jlo == 1 .or. jhi == jtot)) call nestparent_abort( &
      'the child box touches the parent''s non-periodic y boundary; move it at least one cell in')

    ! This rank's subdomain, global cells (2DECOMP z-pencil).
    ig1 = zstart(1); ig2 = zend(1)
    jg1 = zstart(2); jg2 = zend(2)
    bi1 = max(ig1, ilo); bi2 = min(ig2, ihi)
    bj1 = max(jg1, jlo); bj2 = min(jg2, jhi)
    lbox = (bi1 <= bi2) .and. (bj1 <= bj2)

    ! The four strips, each intersected with this rank.
    call set_piece(piece(1), ilo, ilo + nest_parent_nzone - 1, jlo, jhi, ig1, ig2, jg1, jg2)
    call set_piece(piece(2), ihi - nest_parent_nzone + 1, ihi, jlo, jhi, ig1, ig2, jg1, jg2)
    call set_piece(piece(3), ilo, ihi, jlo, jlo + nest_parent_nzone - 1, ig1, ig2, jg1, jg2)
    call set_piece(piece(4), ilo, ihi, jhi - nest_parent_nzone + 1, jhi, ig1, ig2, jg1, jg2)

    ! The top band: the whole box over the cells below the child's lid and the
    ! ghost cell above it.
    ltop = nest_parent_ztop > 0.
    if (ltop) then
      if (nest_parent_nzone_top < 1) call nestparent_abort('nest_parent_nzone_top must be >= 1 '// &
        'when nest_parent_ztop is set')
      klid = face_index(zh(kb:ke+1), ktot, minval(dzf(kb:ke)), nest_parent_ztop, 'ztop')
      if (klid > ktot) call nestparent_abort('nest_parent_ztop must be below the parent''s own '// &
        'lid: the child''s ghost cell above it has to lie inside the parent')
      kt1 = klid - nest_parent_nzone_top
      kt2 = klid
      if (kt1 < 1) call nestparent_abort('nest_parent_nzone_top reaches below the ground: '// &
        'it exceeds the parent cells under nest_parent_ztop')
      call set_piece(piece(PTOP), ilo, ihi, jlo, jhi, ig1, ig2, jg1, jg2)
    end if
    lband = any(piece(:)%active)

    ! Same anchor and rule as out_instants::instant_init (see the header).
    if (tinstantstart <= btime) then
      tnextnestparent = tinstantstart + ceiling((btime - tinstantstart)/dt_nest_parent)*dt_nest_parent
    else
      tnextnestparent = tinstantstart
    end if
    linitdone = .not. l_nest_parent_init
    ndump = 0

    fname      = 'nesting.out.'//cmyidx//'.'//cmyidy//'.'//cexpnr//'.nc'
    fname_init = 'nesting.out.init.'//cmyidx//'.'//cmyidy//'.'//cexpnr//'.nc'

    ! A continuation must not rewrite the initial block.  open_band_file below
    ! reopens an existing band file and appends to it, keeping its original
    ! time origin, but write_init_file creates nesting.out.init.*.nc with
    ! NF90_CLOBBER unconditionally.  Left alone, a parent continued across
    ! jobs therefore keeps band times from the first segment and replaces the
    ! full-domain snapshot with one taken at the restart time -- and the child
    ! builder requires the initial snapshot to match the FIRST band level
    ! (make_child_case.py), so the pair becomes unusable and the original
    ! snapshot is destroyed with no way back.
    !
    ! Continuation is decided from the BAND file, not the initial one: a fresh
    ! run started in a directory still holding an old init file must clobber
    ! it, because its new band series would otherwise be paired with a
    ! snapshot from an abandoned run.  The band files are written by all band
    ! ranks together, so any one of them settles it for every rank -- ranks
    ! inside the box but off the band have no band file of their own.
    ! Only a warm start continues: a cold start (lwarmstart = .false.) is a
    ! new series and clobbers whatever band and init files are lying there.
    exband = .false.
    if (lband .and. lwarmstart) inquire(file=trim(fname), exist=exband)
    ncont = 0
    if (exband) ncont = 1
    call MPI_ALLREDUCE(MPI_IN_PLACE, ncont, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (ncont > 0 .and. l_nest_parent_init) then
      if (lbox) then
        inquire(file=trim(fname_init), exist=exinit)
        if (.not. exinit) call nestparent_abort('continuing an existing band file but '// &
          trim(fname_init)//' is missing: the initial block cannot be recovered, and '// &
          'writing a new one now would not match the first band level. Rerun the parent '// &
          'from the start of this output series, or remove the band files to start a new one')
      end if
      linitdone = .true.
      lkeptinit = .true.
    end if

    if (myid == 0) then
      write(*, '(a)') 'nestparent: parent-side zone dump enabled'
      write(*, '(a,i0,a,i0,a,i0,a,i0,a)') '   child box: parent cells i = ', ilo, '..', ihi, &
        ', j = ', jlo, '..', jhi, ' (1-based)'
      write(*, '(a,i0,a,f0.4,a)') '   band thickness: ', nest_parent_nzone, &
        ' parent cells; cadence ', dt_nest_parent, ' s'
      write(*, '(a,l1)') '   initial block over the whole box: ', l_nest_parent_init
      if (ltop) write(*, '(a,f0.5,a,i0,a,i0,a,i0,a)') '   top band: child lid at z = ', &
        nest_parent_ztop, ' m (parent face ', klid, '), cells k = ', kt1, '..', kt2, &
        ' (the last is the child''s ghost cell)'
      write(*, '(a,i0)') '   nestparent schema ', NESTPARENT_SCHEMA
      if (lkeptinit) write(*, '(a)') '   continuing an existing output series: the'// &
        ' original initial block is kept, not rewritten'
    end if

    if (lband) call open_band_file(ni, nj, kb, ke)
    if (lkeptinit .and. lband) call check_kept_init

    ! open_band_file keeps the record AT the restart time. When btime is an
    ! exact schedule multiple the ceiling above lands on it, and the first
    ! step would dump again just after it -- a near-duplicate level. Move the
    ! schedule strictly past the last record kept, on every rank alike.
    ! The band times are stored as real(4), so "at or before the last kept
    ! record" needs the single-precision tolerance of check_kept_init: with a
    ! double-precision one, a btime that rounds down in real(4) (10.3 ->
    ! 10.29999924) would still let the first step write a near-duplicate.
    call MPI_ALLREDUCE(MPI_IN_PLACE, tlastkept, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
    if (tlastkept > -huge(1._8)) then
      tkeeptol = 2._8*real(spacing(max(abs(real(tlastkept, kind=4)), 1._4)), kind=8)
      do while (tnextnestparent <= tlastkept + tkeeptol)
        tnextnestparent = tnextnestparent + dt_nest_parent
      end do
    end if

    n = 0
    if (lband) n = 1
    call MPI_ALLREDUCE(MPI_IN_PLACE, n, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (n == 0) call nestparent_abort('no rank intersects the band; check the box')
    if (myid == 0) write(*, '(a,i0,a)') '   ', n, ' rank(s) write a band file'
  end subroutine initnestparent

  !> Write the band (and, once, the initial block) when a dump is due.
  !! Placed right after instant_main (the field dump) in the time loop: same
  !! instant, same criterion, so both dumps of one run are the same field.
  subroutine nestparent
    use modglobal, only : rk3step, timee, kb, ke
    use modfields, only : u0, v0, w0
    use modmpi,    only : myid
    use decomp_2d, only : zstart
    implicit none
    integer :: n, ierr, iret, l1, l2, m1, m2, nk, isc
    real(kind=8) :: t0, nbytes, nbytes_all, twall, twall_max

    if (.not. l_nest_parent) return
    if (rk3step /= 3) return
    if (timee < tnextnestparent) return
    tnextnestparent = tnextnestparent + dt_nest_parent

    t0 = MPI_Wtime()
    nbytes = 0.d0
    nk = ke - kb + 1

    if (.not. linitdone) then
      if (lbox) call write_init_file(nbytes)
      linitdone = .true.
    end if

    if (lband) then
      nrec = nrec + 1
      iret = nf90_put_var(ncid, vid_time, real(timee, kind=4), start=(/ nrec /))
      call check(iret, 'put time')
      do n = 1, 4
        if (.not. piece(n)%active) cycle
        l1 = piece(n)%i1 - zstart(1) + 1
        l2 = piece(n)%i2 - zstart(1) + 1
        m1 = piece(n)%j1 - zstart(2) + 1
        m2 = piece(n)%j2 - zstart(2) + 1
        iret = nf90_put_var(ncid, piece(n)%vid_u, u0(l1:l2+1, m1:m2, kb:ke), &
                            start=(/ 1, 1, 1, nrec /), count=(/ l2-l1+2, m2-m1+1, nk, 1 /))
        call check(iret, 'put u_'//trim(facename(n)))
        iret = nf90_put_var(ncid, piece(n)%vid_v, v0(l1:l2, m1:m2+1, kb:ke), &
                            start=(/ 1, 1, 1, nrec /), count=(/ l2-l1+1, m2-m1+2, nk, 1 /))
        call check(iret, 'put v_'//trim(facename(n)))
        iret = nf90_put_var(ncid, piece(n)%vid_w, w0(l1:l2, m1:m2, kb:ke+1), &
                            start=(/ 1, 1, 1, nrec /), count=(/ l2-l1+1, m2-m1+1, nk+1, 1 /))
        call check(iret, 'put w_'//trim(facename(n)))
        do isc = 1, nsc
          call put_scalar(ncid, piece(n)%vid_s(isc), isc, l1, l2, m1, m2, kb, ke, nrec)
        end do
        nbytes = nbytes + block_bytes(l2 - l1 + 1, m2 - m1 + 1, nk)
      end do
      if (piece(PTOP)%active) then
        l1 = piece(PTOP)%i1 - zstart(1) + 1
        l2 = piece(PTOP)%i2 - zstart(1) + 1
        m1 = piece(PTOP)%j1 - zstart(2) + 1
        m2 = piece(PTOP)%j2 - zstart(2) + 1
        ! global k == local k (kb = 1)
        iret = nf90_put_var(ncid, piece(PTOP)%vid_u, u0(l1:l2+1, m1:m2, kt1:kt2), &
                            start=(/ 1, 1, 1, nrec /), count=(/ l2-l1+2, m2-m1+1, kt2-kt1+1, 1 /))
        call check(iret, 'put u_top')
        iret = nf90_put_var(ncid, piece(PTOP)%vid_v, v0(l1:l2, m1:m2+1, kt1:kt2), &
                            start=(/ 1, 1, 1, nrec /), count=(/ l2-l1+1, m2-m1+2, kt2-kt1+1, 1 /))
        call check(iret, 'put v_top')
        iret = nf90_put_var(ncid, piece(PTOP)%vid_w, w0(l1:l2, m1:m2, kt1:kt2+1), &
                            start=(/ 1, 1, 1, nrec /), count=(/ l2-l1+1, m2-m1+1, kt2-kt1+2, 1 /))
        call check(iret, 'put w_top')
        do isc = 1, nsc
          call put_scalar(ncid, piece(PTOP)%vid_s(isc), isc, l1, l2, m1, m2, kt1, kt2, nrec)
        end do
        nbytes = nbytes + block_bytes(l2 - l1 + 1, m2 - m1 + 1, kt2 - kt1 + 1)
      end if
      iret = nf90_sync(ncid)
      call check(iret, 'sync')
    end if

    twall = MPI_Wtime() - t0
    ndump = ndump + 1
    bytes_run = bytes_run + nbytes
    twrite_run = twrite_run + twall

    ! The cost report: first dump and every 100th, reduced over the ranks.
    if (ndump == 1 .or. mod(ndump, 100) == 0) then
      call MPI_REDUCE(nbytes, nbytes_all, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      call MPI_REDUCE(twall, twall_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
      if (myid == 0) write(*, '(a,i0,a,f0.3,a,f0.3,a,f0.4,a)') 'nestparent: dump ', ndump, &
        ' at t = ', timee, ' s: ', nbytes_all/1.d6, ' MB written (all ranks) in ', &
        twall_max, ' s (slowest rank)'
    end if
  end subroutine nestparent

  !> Close the band file and report the run total.
  subroutine exitnestparent
    use modmpi, only : myid
    implicit none
    integer :: ierr, iret
    real(kind=8) :: bytes_all, twrite_max

    if (.not. l_nest_parent) return
    if (lband .and. ncid >= 0) then
      iret = nf90_close(ncid)
      call check(iret, 'close')
      ncid = -1
    end if
    call MPI_REDUCE(bytes_run, bytes_all, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    call MPI_REDUCE(twrite_run, twrite_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
    if (myid == 0) write(*, '(a,i0,a,f0.3,a,f0.3,a)') 'nestparent: ', ndump, ' dumps, ', &
      bytes_all/1.d6, ' MB in total (all ranks), ', twrite_max, &
      ' s in the write calls (slowest rank)'
  end subroutine exitnestparent

  ! ======================================================================= !
  ! helpers
  ! ======================================================================= !

  !> Bytes of one single-precision (u, v, w) block over ni x nj cells, nk levels.
  function block_bytes(ni, nj, nk) result(b)
    integer, intent(in) :: ni, nj, nk
    real(kind=8) :: b
    b = 4.d0*real((ni + 1)*nj*nk + ni*(nj + 1)*nk + ni*nj*(nk + 1) + nsc*ni*nj*nk, kind=8)
  end function block_bytes

  !> Which scalars the dump carries (all of the parent's, see scname).
  subroutine setup_np_scalars
    use modglobal, only : ltempeq, lmoist, nsv
    integer :: n
    if (2 + nsv > NPMAXSC) call nestparent_abort('nestparent supports at most 20 passive scalars')
    nsc = 0
    sclist = ''
    if (ltempeq) then
      nsc = nsc + 1; scname(nsc) = 'thl'; sckind(nsc) = 1; scisv(nsc) = 0
    end if
    if (lmoist) then
      nsc = nsc + 1; scname(nsc) = 'qt'; sckind(nsc) = 2; scisv(nsc) = 0
    end if
    do n = 1, nsv
      nsc = nsc + 1
      write(scname(nsc), '(a,i0)') 's', n
      sckind(nsc) = 3; scisv(nsc) = n
    end do
    do n = 1, nsc
      if (n == 1) then
        sclist = trim(scname(n))
      else
        sclist = trim(sclist)//' '//trim(scname(n))
      end if
    end do
  end subroutine setup_np_scalars

  !> Define the scalar variables of one block on the dimensions define_block
  !! made for it (cell centres: xt, yt, zt).
  subroutine define_scalars(id, suffix, ztid, timeid, i1, i2, j1, j2, vs)
    integer,          intent(in)    :: id, ztid, timeid, i1, i2, j1, j2
    character(len=*), intent(in)    :: suffix
    integer,          intent(inout) :: vs(NPMAXSC)
    integer :: n, xtid, ytid, iret
    character(len=16) :: units
    character(len=48) :: lname

    iret = nf90_inq_dimid(id, 'xt'//suffix, xtid)
    call check(iret, 'inq xt'//suffix)
    iret = nf90_inq_dimid(id, 'yt'//suffix, ytid)
    call check(iret, 'inq yt'//suffix)
    do n = 1, nsc
      if (timeid >= 0) then
        iret = nf90_def_var(id, trim(scname(n))//suffix, NF90_FLOAT, (/ xtid, ytid, ztid, timeid /), vs(n))
      else
        iret = nf90_def_var(id, trim(scname(n))//suffix, NF90_FLOAT, (/ xtid, ytid, ztid /), vs(n))
      end if
      call check(iret, 'def '//trim(scname(n))//suffix)
      select case (sckind(n))
      case (1)
        units = 'K'; lname = 'Liquid water potential temperature'
      case (2)
        units = 'kg/kg'; lname = 'Total specific humidity'
      case default
        units = '-'; lname = 'Passive scalar '//trim(scname(n))
      end select
      call put_var_atts(id, vs(n), trim(lname), 'xf yf zf', i1, i2, j1, j2)
      iret = nf90_put_att(id, vs(n), 'units', trim(units))
      call check(iret, 'units '//trim(scname(n))//suffix)
    end do
  end subroutine define_scalars

  !> Write scalar n over local cells l1:l2, m1:m2, k1:k2; rec > 0 is the time
  !! record of a band file, rec = 0 a block without a time dimension.
  subroutine put_scalar(id, vid, n, l1, l2, m1, m2, k1, k2, rec)
    use modfields, only : thl0, qt0, sv0
    integer, intent(in) :: id, vid, n, l1, l2, m1, m2, k1, k2, rec
    integer :: iret, st(4), ct(4)
    st = (/ 1, 1, 1, rec /)
    ct = (/ l2 - l1 + 1, m2 - m1 + 1, k2 - k1 + 1, 1 /)
    select case (sckind(n))
    case (1)
      if (rec > 0) then
        iret = nf90_put_var(id, vid, thl0(l1:l2, m1:m2, k1:k2), start=st, count=ct)
      else
        iret = nf90_put_var(id, vid, thl0(l1:l2, m1:m2, k1:k2))
      end if
    case (2)
      if (rec > 0) then
        iret = nf90_put_var(id, vid, qt0(l1:l2, m1:m2, k1:k2), start=st, count=ct)
      else
        iret = nf90_put_var(id, vid, qt0(l1:l2, m1:m2, k1:k2))
      end if
    case default
      if (rec > 0) then
        iret = nf90_put_var(id, vid, sv0(l1:l2, m1:m2, k1:k2, scisv(n)), start=st, count=ct)
      else
        iret = nf90_put_var(id, vid, sv0(l1:l2, m1:m2, k1:k2, scisv(n)))
      end if
    end select
    call check(iret, 'put '//trim(scname(n)))
  end subroutine put_scalar

  !> Index i with h(i) == x within a tolerance of the spacing; aborts otherwise.
  function face_index(h, ntot, spacing, x, label) result(i)
    real,             intent(in) :: h(:)
    integer,          intent(in) :: ntot
    real,             intent(in) :: spacing, x
    character(len=*), intent(in) :: label
    integer :: i, k
    real :: tol

    tol = 1.e-6*spacing
    i = -1
    do k = 1, ntot + 1
      if (abs(h(k) - x) <= tol) then
        i = k
        exit
      end if
    end do
    if (i < 0) call nestparent_abort('nestparent_'//trim(label)//' does not coincide with a parent '// &
      'cell face; the child box must be aligned with the parent grid')
  end function face_index

  !> Intersect the strip [s1,s2]x[t1,t2] with the rank [ig1,ig2]x[jg1,jg2].
  subroutine set_piece(p, s1, s2, t1, t2, ig1, ig2, jg1, jg2)
    type(piece_type), intent(inout) :: p
    integer,          intent(in)    :: s1, s2, t1, t2, ig1, ig2, jg1, jg2
    p%i1 = max(s1, ig1); p%i2 = min(s2, ig2)
    p%j1 = max(t1, jg1); p%j2 = min(t2, jg2)
    p%active = (p%i1 <= p%i2) .and. (p%j1 <= p%j2)
  end subroutine set_piece

  !> Global attributes shared by the band and the init files.
  subroutine put_global_atts(id, ni, nj)
    use modglobal, only : author, version, itot, jtot, ktot, dx, dy
    use modmpi,    only : myidx, myidy, nprocx, nprocy
    use decomp_2d, only : zstart, zend
    integer, intent(in) :: id, ni, nj
    character(len=12) :: cdate = '', ctime = ''
    integer :: iret

    call date_and_time(cdate, ctime)
    iret = nf90_put_att(id, NF90_GLOBAL, 'history', 'Created on '//trim(cdate)//' at '//trim(ctime))
    call check(iret, 'nf90_put_att history')
    iret = nf90_put_att(id, NF90_GLOBAL, 'Source', trim(version))
    call check(iret, 'nf90_put_att Source')
    iret = nf90_put_att(id, NF90_GLOBAL, 'Author', trim(author))
    call check(iret, 'nf90_put_att Author')
    iret = nf90_put_att(id, NF90_GLOBAL, 'udales_nestparent_schema', NESTPARENT_SCHEMA)
    call check(iret, 'nf90_put_att udales_nestparent_schema')
    iret = nf90_put_att(id, NF90_GLOBAL, 'itot', itot)
    call check(iret, 'nf90_put_att itot')
    iret = nf90_put_att(id, NF90_GLOBAL, 'jtot', jtot)
    call check(iret, 'nf90_put_att jtot')
    iret = nf90_put_att(id, NF90_GLOBAL, 'ktot', ktot)
    call check(iret, 'nf90_put_att ktot')
    iret = nf90_put_att(id, NF90_GLOBAL, 'dx', dx)
    call check(iret, 'nf90_put_att dx')
    iret = nf90_put_att(id, NF90_GLOBAL, 'dy', dy)
    call check(iret, 'nf90_put_att dy')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_x0', nest_parent_x0)
    call check(iret, 'nf90_put_att box_x0')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_y0', nest_parent_y0)
    call check(iret, 'nf90_put_att box_y0')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_xsize', nest_parent_xsize)
    call check(iret, 'nf90_put_att box_xsize')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_ysize', nest_parent_ysize)
    call check(iret, 'nf90_put_att box_ysize')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_i_start', ilo)
    call check(iret, 'nf90_put_att box_i_start')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_i_end', ihi)
    call check(iret, 'nf90_put_att box_i_end')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_j_start', jlo)
    call check(iret, 'nf90_put_att box_j_start')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_j_end', jhi)
    call check(iret, 'nf90_put_att box_j_end')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_ni', ni)
    call check(iret, 'nf90_put_att box_ni')
    iret = nf90_put_att(id, NF90_GLOBAL, 'box_nj', nj)
    call check(iret, 'nf90_put_att box_nj')
    iret = nf90_put_att(id, NF90_GLOBAL, 'nzone', nest_parent_nzone)
    call check(iret, 'nf90_put_att nzone')
    iret = nf90_put_att(id, NF90_GLOBAL, 'tnestparent', dt_nest_parent)
    call check(iret, 'nf90_put_att dt_nest_parent')
    iret = nf90_put_att(id, NF90_GLOBAL, 'has_top', merge(1, 0, ltop))
    call check(iret, 'nf90_put_att has_top')
    iret = nf90_put_att(id, NF90_GLOBAL, 'ztop', nest_parent_ztop)
    call check(iret, 'nf90_put_att ztop')
    iret = nf90_put_att(id, NF90_GLOBAL, 'nzone_top', nest_parent_nzone_top)
    call check(iret, 'nf90_put_att nzone_top')
    iret = nf90_put_att(id, NF90_GLOBAL, 'top_k_start', kt1)
    call check(iret, 'nf90_put_att top_k_start')
    iret = nf90_put_att(id, NF90_GLOBAL, 'top_k_end', kt2)
    call check(iret, 'nf90_put_att top_k_end')
    iret = nf90_put_att(id, NF90_GLOBAL, 'scalars', trim(sclist))
    call check(iret, 'nf90_put_att scalars')
    iret = nf90_put_att(id, NF90_GLOBAL, 'nscalar', nsc)
    call check(iret, 'nf90_put_att nscalar')
    iret = nf90_put_att(id, NF90_GLOBAL, 'myidx', myidx)
    call check(iret, 'nf90_put_att myidx')
    iret = nf90_put_att(id, NF90_GLOBAL, 'myidy', myidy)
    call check(iret, 'nf90_put_att myidy')
    iret = nf90_put_att(id, NF90_GLOBAL, 'nprocx', nprocx)
    call check(iret, 'nf90_put_att nprocx')
    iret = nf90_put_att(id, NF90_GLOBAL, 'nprocy', nprocy)
    call check(iret, 'nf90_put_att nprocy')
    iret = nf90_put_att(id, NF90_GLOBAL, 'rank_i_start', zstart(1))
    call check(iret, 'nf90_put_att rank_i_start')
    iret = nf90_put_att(id, NF90_GLOBAL, 'rank_i_end', zend(1))
    call check(iret, 'nf90_put_att rank_i_end')
    iret = nf90_put_att(id, NF90_GLOBAL, 'rank_j_start', zstart(2))
    call check(iret, 'nf90_put_att rank_j_start')
    iret = nf90_put_att(id, NF90_GLOBAL, 'rank_j_end', zend(2))
    call check(iret, 'nf90_put_att rank_j_end')
    iret = nf90_put_att(id, NF90_GLOBAL, 'index_convention', &
      'global 1-based parent cell indices; u(i) is the x-face xh(i) west of cell i, '// &
      'v(j) the y-face yh(j) south of cell j, w(k) the z-face zh(k) below cell k; '// &
      'each block covers cells i_start..i_end, j_start..j_end and the faces '// &
      'i_start..i_end+1, j_start..j_end+1, 1..ktot+1')
    call check(iret, 'global attributes')
  end subroutine put_global_atts

  !> Define one (u, v, w) block over global cells i1..i2, j1..j2, plus its
  !! four horizontal coordinate variables.  ``suffix`` is '_west' etc. for
  !! the strips and '' for the initial block; ``timeid`` < 0 means no time
  !! dimension.  Coordinate values are written by write_block_coords after
  !! enddef.
  subroutine define_block(id, suffix, i1, i2, j1, j2, ztid, zmid, timeid, vu, vv, vw)
    integer,          intent(in)  :: id, i1, i2, j1, j2, ztid, zmid, timeid
    character(len=*), intent(in)  :: suffix
    integer,          intent(out) :: vu, vv, vw
    integer :: xtid, xmid, ytid, ymid, iret

    iret = nf90_def_dim(id, 'xt'//suffix, i2 - i1 + 1, xtid)

    call check(iret, 'nf90_def_dim xt')
    iret = nf90_def_dim(id, 'xm'//suffix, i2 - i1 + 2, xmid)
    call check(iret, 'nf90_def_dim xm')
    iret = nf90_def_dim(id, 'yt'//suffix, j2 - j1 + 1, ytid)
    call check(iret, 'nf90_def_dim yt')
    iret = nf90_def_dim(id, 'ym'//suffix, j2 - j1 + 2, ymid)
    call check(iret, 'def dims'//suffix)
    call def_coord(id, 'xt'//suffix, xtid, 'West-East displacement of cell centers')
    call def_coord(id, 'xm'//suffix, xmid, 'West-East displacement of cell edges')
    call def_coord(id, 'yt'//suffix, ytid, 'South-North displacement of cell centers')
    call def_coord(id, 'ym'//suffix, ymid, 'South-North displacement of cell edges')
    if (timeid >= 0) then
      iret = nf90_def_var(id, 'u'//suffix, NF90_FLOAT, (/ xmid, ytid, ztid, timeid /), vu)
      call check(iret, 'def u'//suffix)
      iret = nf90_def_var(id, 'v'//suffix, NF90_FLOAT, (/ xtid, ymid, ztid, timeid /), vv)
      call check(iret, 'def v'//suffix)
      iret = nf90_def_var(id, 'w'//suffix, NF90_FLOAT, (/ xtid, ytid, zmid, timeid /), vw)
      call check(iret, 'def w'//suffix)
    else
      iret = nf90_def_var(id, 'u'//suffix, NF90_FLOAT, (/ xmid, ytid, ztid /), vu)
      call check(iret, 'def u'//suffix)
      iret = nf90_def_var(id, 'v'//suffix, NF90_FLOAT, (/ xtid, ymid, ztid /), vv)
      call check(iret, 'def v'//suffix)
      iret = nf90_def_var(id, 'w'//suffix, NF90_FLOAT, (/ xtid, ytid, zmid /), vw)
      call check(iret, 'def w'//suffix)
    end if
    call put_var_atts(id, vu, 'West-East velocity', 'xh yf zf', i1, i2, j1, j2)
    call put_var_atts(id, vv, 'South-North velocity', 'xf yh zf', i1, i2, j1, j2)
    call put_var_atts(id, vw, 'Vertical velocity', 'xf yf zh', i1, i2, j1, j2)
  end subroutine define_block

  subroutine put_var_atts(id, vid, longname, stagger, i1, i2, j1, j2)
    integer,          intent(in) :: id, vid, i1, i2, j1, j2
    character(len=*), intent(in) :: longname, stagger
    integer :: iret
    iret = nf90_put_att(id, vid, 'longname', longname)
    call check(iret, 'nf90_put_att longname')
    iret = nf90_put_att(id, vid, 'units', 'm/s')
    call check(iret, 'nf90_put_att units')
    iret = nf90_put_att(id, vid, 'stagger', stagger)
    call check(iret, 'nf90_put_att stagger')
    iret = nf90_put_att(id, vid, 'i_start', i1)
    call check(iret, 'nf90_put_att i_start')
    iret = nf90_put_att(id, vid, 'i_end', i2)
    call check(iret, 'nf90_put_att i_end')
    iret = nf90_put_att(id, vid, 'j_start', j1)
    call check(iret, 'nf90_put_att j_start')
    iret = nf90_put_att(id, vid, 'j_end', j2)
    call check(iret, 'nf90_put_att j_end')
    iret = nf90_put_att(id, vid, '_FillValue', nestparent_fill)
    call check(iret, 'variable attributes')
  end subroutine put_var_atts

  !> A coordinate variable (single precision, like modstat_nc's).
  subroutine def_coord(id, name, dimid, longname)
    integer,          intent(in) :: id, dimid
    character(len=*), intent(in) :: name, longname
    integer :: vid, iret
    iret = nf90_def_var(id, name, NF90_FLOAT, (/ dimid /), vid)
    call check(iret, 'def '//name)
    iret = nf90_put_att(id, vid, 'longname', longname)
    iret = nf90_put_att(id, vid, 'units', 'm')
  end subroutine def_coord

  subroutine put_coord(id, name, values)
    integer,          intent(in) :: id
    character(len=*), intent(in) :: name
    real,             intent(in) :: values(:)
    integer :: vid, iret
    iret = nf90_inq_varid(id, name, vid)
    call check(iret, 'inq '//name)
    iret = nf90_put_var(id, vid, values)
    call check(iret, 'put '//name)
  end subroutine put_coord

  !> After enddef: the horizontal coordinates of one block.
  subroutine write_block_coords(id, suffix, i1, i2, j1, j2)
    use modglobal, only : xf, xh, yf, yh
    integer,          intent(in) :: id, i1, i2, j1, j2
    character(len=*), intent(in) :: suffix
    call put_coord(id, 'xt'//suffix, xf(i1:i2))
    call put_coord(id, 'xm'//suffix, xh(i1:i2+1))
    call put_coord(id, 'yt'//suffix, yf(j1:j2))
    call put_coord(id, 'ym'//suffix, yh(j1:j2+1))
  end subroutine write_block_coords

  !> Create (or reopen on a warm start) the band file of this rank.
  subroutine open_band_file(ni, nj, kb, ke)
    use modglobal, only : zf, zh, timee, lwarmstart
    integer, intent(in) :: ni, nj, kb, ke
    integer :: iret, n, ztid, zmid, timeid, recid, ntimes, zttid, zmtid, isc
    real(kind=4), allocatable :: xtimes(:)
    logical :: exans

    inquire(file=trim(fname), exist=exans)
    if (exans .and. lwarmstart) then
      ! Warm start of a phase that already wrote this file: continue after the
      ! last record before the restart time, as modstat_nc::open_nc does.
      iret = nf90_open(trim(fname), NF90_WRITE, ncid)
      call check(iret, 'reopen '//trim(fname))
      iret = nf90_inq_varid(ncid, 'time', vid_time)
      call check(iret, 'inq time')
      iret = nf90_inquire(ncid, unlimitedDimId=recid)
      iret = nf90_inquire_dimension(ncid, recid, len=ntimes)
      call check(iret, 'inquire time')
      nrec = 0
      if (ntimes > 0) then
        allocate(xtimes(ntimes))
        iret = nf90_get_var(ncid, vid_time, xtimes)
        call check(iret, 'get time')
        ! Keep every record up to and INCLUDING the restart time, and drop
        ! only those after it (from a segment this run abandons).  The record
        ! at t = timee was written from the same state the restart file holds,
        ! and the next dump is the first schedule instant at or after btime,
        ! reached no earlier than the first step of this run, so treating it
        ! as re-emittable -- the >= convention modstat_nc::open_nc uses for
        ! period-averaged statistics -- overwrites it with a later sample and
        ! loses that boundary level from the record for good.
        do while (nrec < ntimes)
          if (xtimes(nrec + 1) > real(timee, kind=4) + spacing(real(timee, kind=4))) exit
          nrec = nrec + 1
        end do
        if (nrec > 0) tlastkept = real(xtimes(nrec), kind=8)
        deallocate(xtimes)
      end if
      do n = 1, 4
        if (.not. piece(n)%active) cycle
        iret = nf90_inq_varid(ncid, 'u_'//trim(facename(n)), piece(n)%vid_u)
        call check(iret, 'inq u_'//trim(facename(n)))
        iret = nf90_inq_varid(ncid, 'v_'//trim(facename(n)), piece(n)%vid_v)
        call check(iret, 'inq v_'//trim(facename(n)))
        iret = nf90_inq_varid(ncid, 'w_'//trim(facename(n)), piece(n)%vid_w)
        call check(iret, 'inq w_'//trim(facename(n)))
        do isc = 1, nsc
          iret = nf90_inq_varid(ncid, trim(scname(isc))//'_'//trim(facename(n)), piece(n)%vid_s(isc))
          call check(iret, 'inq '//trim(scname(isc))//'_'//trim(facename(n))// &
                     ' (continuing a band file written without scalars?)')
        end do
      end do
      if (piece(PTOP)%active) then
        iret = nf90_inq_varid(ncid, 'u_top', piece(PTOP)%vid_u)
        call check(iret, 'inq u_top (continuing a band file written without a top band?)')
        iret = nf90_inq_varid(ncid, 'v_top', piece(PTOP)%vid_v)
        call check(iret, 'inq v_top')
        iret = nf90_inq_varid(ncid, 'w_top', piece(PTOP)%vid_w)
        call check(iret, 'inq w_top')
        do isc = 1, nsc
          iret = nf90_inq_varid(ncid, trim(scname(isc))//'_top', piece(PTOP)%vid_s(isc))
          call check(iret, 'inq '//trim(scname(isc))//'_top')
        end do
      end if
      return
    end if

    iret = nf90_create(trim(fname), NF90_NETCDF4, ncid)
    call check(iret, 'create '//trim(fname))
    iret = nf90_put_att(ncid, NF90_GLOBAL, 'title', trim(fname))
    call put_global_atts(ncid, ni, nj)
    iret = nf90_def_dim(ncid, 'time', NF90_UNLIMITED, timeid)
    iret = nf90_def_dim(ncid, 'zt', ke - kb + 1, ztid)
    iret = nf90_def_dim(ncid, 'zm', ke - kb + 2, zmid)
    call check(iret, 'def z dims')
    iret = nf90_def_var(ncid, 'time', NF90_FLOAT, (/ timeid /), vid_time)
    call check(iret, 'def time')
    iret = nf90_put_att(ncid, vid_time, 'longname', 'Time')
    iret = nf90_put_att(ncid, vid_time, 'units', 's')
    call def_coord(ncid, 'zt', ztid, 'Vertical displacement of cell centers')
    call def_coord(ncid, 'zm', zmid, 'Vertical displacement of cell edges')
    do n = 1, 4
      if (.not. piece(n)%active) cycle
      call define_block(ncid, '_'//trim(facename(n)), piece(n)%i1, piece(n)%i2, &
                        piece(n)%j1, piece(n)%j2, ztid, zmid, timeid, &
                        piece(n)%vid_u, piece(n)%vid_v, piece(n)%vid_w)
      call define_scalars(ncid, '_'//trim(facename(n)), ztid, timeid, piece(n)%i1, piece(n)%i2, &
                          piece(n)%j1, piece(n)%j2, piece(n)%vid_s)
    end do
    if (piece(PTOP)%active) then
      iret = nf90_def_dim(ncid, 'zt_top', kt2 - kt1 + 1, zttid)
      iret = nf90_def_dim(ncid, 'zm_top', kt2 - kt1 + 2, zmtid)
      call check(iret, 'def top z dims')
      call def_coord(ncid, 'zt_top', zttid, 'Vertical displacement of cell centers, top band')
      call def_coord(ncid, 'zm_top', zmtid, 'Vertical displacement of cell edges, top band')
      call define_block(ncid, '_top', piece(PTOP)%i1, piece(PTOP)%i2, &
                        piece(PTOP)%j1, piece(PTOP)%j2, zttid, zmtid, timeid, &
                        piece(PTOP)%vid_u, piece(PTOP)%vid_v, piece(PTOP)%vid_w)
      call define_scalars(ncid, '_top', zttid, timeid, piece(PTOP)%i1, piece(PTOP)%i2, &
                          piece(PTOP)%j1, piece(PTOP)%j2, piece(PTOP)%vid_s)
      do isc = 1, nsc
        iret = nf90_put_att(ncid, piece(PTOP)%vid_s(isc), 'k_start', kt1)
        iret = nf90_put_att(ncid, piece(PTOP)%vid_s(isc), 'k_end', kt2)
      end do
      iret = nf90_put_att(ncid, piece(PTOP)%vid_u, 'k_start', kt1)
      iret = nf90_put_att(ncid, piece(PTOP)%vid_u, 'k_end', kt2)
      iret = nf90_put_att(ncid, piece(PTOP)%vid_v, 'k_start', kt1)
      iret = nf90_put_att(ncid, piece(PTOP)%vid_v, 'k_end', kt2)
      iret = nf90_put_att(ncid, piece(PTOP)%vid_w, 'k_start', kt1)
      iret = nf90_put_att(ncid, piece(PTOP)%vid_w, 'k_end', kt2 + 1)
      call check(iret, 'top k attributes')
    end if
    iret = nf90_enddef(ncid)
    call check(iret, 'enddef')
    call put_coord(ncid, 'zt', zf(kb:ke))
    call put_coord(ncid, 'zm', zh(kb:ke+1))
    if (piece(PTOP)%active) then
      call put_coord(ncid, 'zt_top', zf(kt1:kt2))
      call put_coord(ncid, 'zm_top', zh(kt1:kt2+1))
      call write_block_coords(ncid, '_top', piece(PTOP)%i1, piece(PTOP)%i2, &
                              piece(PTOP)%j1, piece(PTOP)%j2)
    end if
    do n = 1, 4
      if (.not. piece(n)%active) cycle
      call write_block_coords(ncid, '_'//trim(facename(n)), piece(n)%i1, piece(n)%i2, &
                              piece(n)%j1, piece(n)%j2)
    end do
    nrec = 0
  end subroutine open_band_file

  !> The whole box on this rank, once.  Overwrites an existing file.
  !> Continuing: the kept initial block must still match the first band
  !! level, which is what the child builder pairs them on.  A mismatch means
  !! the two files came from different output series, so fail here rather than
  !! let the child build fail much later with the parent already run.
  subroutine check_kept_init
    use modmpi, only : myid
    integer :: iret, id, vt
    real(kind=4) :: tinit, tband1
    character(len=32) :: c1, c2

    iret = nf90_get_var(ncid, vid_time, tband1, start=(/ 1 /))
    call check(iret, 'get first band time')

    iret = nf90_open(trim(fname_init), NF90_NOWRITE, id)
    call check(iret, 'reopen '//trim(fname_init))
    iret = nf90_inq_varid(id, 'time', vt)
    call check(iret, 'inq time (init)')
    iret = nf90_get_var(id, vt, tinit)
    call check(iret, 'get time (init)')
    iret = nf90_close(id)
    call check(iret, 'close (init, check)')

    if (abs(tinit - tband1) > 2.*spacing(max(abs(tband1), 1._4))) then
      write(c1, '(es14.7)') tinit
      write(c2, '(es14.7)') tband1
      call nestparent_abort('the kept initial block is at t = '//trim(adjustl(c1))// &
        ' but the band record starts at t = '//trim(adjustl(c2))// &
        ': '//trim(fname_init)//' and '//trim(fname)//' are from different output series')
    end if

    if (myid == 0) write(*, '(a,es12.5)') &
      '   kept initial block matches the first band level at t = ', tband1
  end subroutine check_kept_init

  subroutine write_init_file(nbytes)
    use modglobal, only : zf, zh, timee, kb, ke
    use modfields, only : u0, v0, w0
    use decomp_2d, only : zstart
    real(kind=8), intent(inout) :: nbytes
    integer :: id, iret, ztid, zmid, vu, vv, vw, vt, l1, l2, m1, m2, nk, isc
    integer :: vs(NPMAXSC)

    nk = ke - kb + 1
    iret = nf90_create(trim(fname_init), IOR(NF90_NETCDF4, NF90_CLOBBER), id)
    call check(iret, 'create '//trim(fname_init))
    iret = nf90_put_att(id, NF90_GLOBAL, 'title', trim(fname_init))
    call put_global_atts(id, ihi - ilo + 1, jhi - jlo + 1)
    iret = nf90_def_dim(id, 'zt', nk, ztid)
    iret = nf90_def_dim(id, 'zm', nk + 1, zmid)
    call check(iret, 'def z dims (init)')
    iret = nf90_def_var(id, 'time', NF90_FLOAT, vt)
    call check(iret, 'def time (init)')
    iret = nf90_put_att(id, vt, 'longname', 'Time')
    iret = nf90_put_att(id, vt, 'units', 's')
    call def_coord(id, 'zt', ztid, 'Vertical displacement of cell centers')
    call def_coord(id, 'zm', zmid, 'Vertical displacement of cell edges')
    call define_block(id, '', bi1, bi2, bj1, bj2, ztid, zmid, -1, vu, vv, vw)
    vs = -1
    call define_scalars(id, '', ztid, -1, bi1, bi2, bj1, bj2, vs)
    iret = nf90_enddef(id)
    call check(iret, 'enddef (init)')
    call put_coord(id, 'zt', zf(kb:ke))
    call put_coord(id, 'zm', zh(kb:ke+1))
    call write_block_coords(id, '', bi1, bi2, bj1, bj2)
    iret = nf90_put_var(id, vt, real(timee, kind=4))
    call check(iret, 'put time (init)')
    l1 = bi1 - zstart(1) + 1
    l2 = bi2 - zstart(1) + 1
    m1 = bj1 - zstart(2) + 1
    m2 = bj2 - zstart(2) + 1
    iret = nf90_put_var(id, vu, u0(l1:l2+1, m1:m2, kb:ke))
    call check(iret, 'put u (init)')
    iret = nf90_put_var(id, vv, v0(l1:l2, m1:m2+1, kb:ke))
    call check(iret, 'put v (init)')
    iret = nf90_put_var(id, vw, w0(l1:l2, m1:m2, kb:ke+1))
    call check(iret, 'put w (init)')
    do isc = 1, nsc
      call put_scalar(id, vs(isc), isc, l1, l2, m1, m2, kb, ke, 0)
    end do
    iret = nf90_close(id)
    call check(iret, 'close (init)')
    nbytes = nbytes + block_bytes(l2 - l1 + 1, m2 - m1 + 1, nk)
  end subroutine write_init_file

  subroutine check(iret, what)
    integer,          intent(in) :: iret
    character(len=*), intent(in) :: what
    if (iret /= nf90_noerr) call nestparent_abort('netCDF error ('//trim(what)//'): '// &
      trim(nf90_strerror(iret)))
  end subroutine check

  subroutine nestparent_abort(msg)
    use modmpi, only : myid
    character(len=*), intent(in) :: msg
    integer :: ierr
    write(0, '(a,i0,a)') 'ERROR (nestparent, rank ', myid, '): '//trim(msg)
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  end subroutine nestparent_abort

end module nesting_parent
