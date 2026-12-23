!> \file tests.f90
!> Module for testing functionality
!
! This file is part of DALES.
!
! DALES is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.

module tests
  !> In-solver test routines, executed via special runmode values defined in
  !! modglobal (TEST_*).  Each public entry point is dispatched from
  !! execute_runmode_actions in program.f90 and exercises solver
  !! infrastructure that is only reachable after full MPI/2DECOMP
  !! initialization.
  !!
  !! Exact real comparisons (`==` / `/=` on reals) are deliberate throughout
  !! this file: the assertions here are of the form "bitwise unchanged",
  !! "exactly zero", "exactly one", or "this integer count came back through an
  !! MPI reduction as a real".  Replacing them with tolerance comparisons would
  !! remove the property being tested, so gfortran's -Wcompare-reals is
  !! disabled for this file only, in the top-level CMakeLists.txt.  Nothing
  !! else in src/ is exempt -- a real-equality comparison in solver code is
  !! still flagged, which is the point.
  use decomp_2d
  use modmpi, only : myid, comm3d, mpierr, my_real, avexy_ibm, avey_ibm, sumx_ibm, sumy_ibm

  implicit none
  save
  public :: tests_read_sparse_ijk, tests_2decomp_init_exit, tests_mpi_operators
  public :: tests_nesting_weights, tests_nesting_geometry, tests_nesting_io, &
            tests_nesting_flux, tests_nesting_update, tests_nesting_init, &
            tests_nesting_top, tests_nesting_scalars

  !> Synthetic solid box used by the nesting IBM subtests (U11-U13, U34, U45).
  !! Defined on GLOBAL indices so that it marks the same physical cells on
  !! every decomposition. The default box sits inside the zone away from the
  !! boundary; U45 moves it onto the west face with nest_set_solid_box.
  logical            :: nest_solid_on = .false.
  integer, parameter :: NSOL_DEF_I1 = 5, NSOL_DEF_I2 = 7
  integer, parameter :: NSOL_DEF_J1 = 5, NSOL_DEF_J2 = 7
  integer, parameter :: NSOL_DEF_K1 = 3, NSOL_DEF_K2 = 5
  integer :: nsol_i1 = NSOL_DEF_I1, nsol_i2 = NSOL_DEF_I2
  integer :: nsol_j1 = NSOL_DEF_J1, nsol_j2 = NSOL_DEF_J2
  integer :: nsol_k1 = NSOL_DEF_K1, nsol_k2 = NSOL_DEF_K2
  public :: init_tests, exit_tests, tests_roundtrip, tests_zgrid_metrics, tests_sgs_statistics

contains

  !> Report the currently initialized 2DECOMP layout and exit cleanly.
  !! This runmode is dispatched after the normal startup path has already
  !! called initmpi and init2decomp, so it must not initialize MPI or the
  !! decomposition a second time.
  subroutine tests_2decomp_init_exit
    write(*,*) xstart
    write(*,*) ystart
    write(*,*) zstart
    write(*,*) xend
    write(*,*) yend
    write(*,*) zend
    write(*,*) xsize
    write(*,*) ysize
    write(*,*) zsize

  end subroutine tests_2decomp_init_exit

  !> Test read_sparse_ijk by comparing with actual IBM initialization
  !> This test calls initibm which populates all global arrays,
  !> then compares with the generic read_sparse_ijk routine
  !> Returns .true. if all tests pass, .false. otherwise
  logical function tests_read_sparse_ijk()
    use modglobal,    only : runmode
    use readsparsefiles, only : read_sparse_ijk
    use modibm,       only : initibm
    use modibm,       only : solid_info_u, solid_info_v, solid_info_w, solid_info_c
    use modibm,       only : bound_info_u, bound_info_v, bound_info_w, bound_info_c
    use modibm,       only : nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c
    use modibm,       only : nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c
    use initfac,      only : readfacetfiles

    implicit none
    
    integer :: npts_loc_new
    integer, allocatable :: ids_loc_new(:)
    integer, allocatable :: pts_loc_new(:,:)
    logical :: all_passed
    
    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_read_sparse_ijk: SPARSE INPUT FILE TEST'
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'Testing sparse solid_*.txt and fluid_boundary_*.txt files'
    end if

    ! Read facet files and initialize IBM - populates all global arrays
    call readfacetfiles
    call initibm
    
    all_passed = .true.
    
    ! Test solid_u
    call read_sparse_ijk('solid_u.txt', nsolpts_u, npts_loc_new, ids_loc_new, pts_loc_new, 1)
    if (.not. compare_solid(solid_info_u, npts_loc_new, ids_loc_new, pts_loc_new, 'solid_u')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test solid_v
    call read_sparse_ijk('solid_v.txt', nsolpts_v, npts_loc_new, ids_loc_new, pts_loc_new, 1)
    if (.not. compare_solid(solid_info_v, npts_loc_new, ids_loc_new, pts_loc_new, 'solid_v')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test solid_w
    call read_sparse_ijk('solid_w.txt', nsolpts_w, npts_loc_new, ids_loc_new, pts_loc_new, 1)
    if (.not. compare_solid(solid_info_w, npts_loc_new, ids_loc_new, pts_loc_new, 'solid_w')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test solid_c
    call read_sparse_ijk('solid_c.txt', nsolpts_c, npts_loc_new, ids_loc_new, pts_loc_new, 1)
    if (.not. compare_solid(solid_info_c, npts_loc_new, ids_loc_new, pts_loc_new, 'solid_c')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test fluid_boundary_u
    call read_sparse_ijk('fluid_boundary_u.txt', nbndpts_u, npts_loc_new, ids_loc_new, pts_loc_new, 1)
    if (.not. compare_boundary(bound_info_u, npts_loc_new, ids_loc_new, pts_loc_new, 'fluid_boundary_u')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test fluid_boundary_v
    call read_sparse_ijk('fluid_boundary_v.txt', nbndpts_v, npts_loc_new, ids_loc_new, pts_loc_new, 1)
    if (.not. compare_boundary(bound_info_v, npts_loc_new, ids_loc_new, pts_loc_new, 'fluid_boundary_v')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test fluid_boundary_w
    call read_sparse_ijk('fluid_boundary_w.txt', nbndpts_w, npts_loc_new, ids_loc_new, pts_loc_new, 1)
    if (.not. compare_boundary(bound_info_w, npts_loc_new, ids_loc_new, pts_loc_new, 'fluid_boundary_w')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test fluid_boundary_c
    call read_sparse_ijk('fluid_boundary_c.txt', nbndpts_c, npts_loc_new, ids_loc_new, pts_loc_new, 1)
    if (.not. compare_boundary(bound_info_c, npts_loc_new, ids_loc_new, pts_loc_new, 'fluid_boundary_c')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    if (all_passed .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'ALL TESTS PASSED: tests_read_sparse_ijk'
      write(*, '(A)') '  Tested 8 files successfully'
      write(*, '(A)') '  All results match IBM initialization code'
      write(*, '(A)') '================================================'
    else if (.not. all_passed .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'TESTS FAILED: tests_read_sparse_ijk'
      write(*, '(A)') '  One or more tests did not pass'
      write(*, '(A)') '================================================'
    end if
    
    tests_read_sparse_ijk = all_passed
    
  end function tests_read_sparse_ijk

  !> Compare sparse solid points returned by read_sparse_ijk against
  !! the reference arrays populated by initibm.
  function compare_solid(solid_info, npts_loc_new, ids_loc_new, pts_loc_new, label) result(passed)
    use modmpi, only : myid
    use modibm, only : solid_info_type

    type(solid_info_type), intent(in) :: solid_info
    integer, intent(in) :: npts_loc_new
    integer, intent(in) :: ids_loc_new(:), pts_loc_new(:,:)
    character(len=*), intent(in) :: label
    logical :: passed
    integer :: m
    
    passed = .true.
    
    if (npts_loc_new /= solid_info%nsolptsrank) then
      write(*, '(A,I0,A,A,A)') 'FAIL on rank ', myid, ': ', trim(label), ' count mismatch'
      passed = .false.
      return
    end if
    
    do m = 1, solid_info%nsolptsrank
      if (ids_loc_new(m) /= solid_info%solptsrank(m)) then
        write(*, '(A,I0,A,A,A)') 'FAIL on rank ', myid, ': ', trim(label), ' index mismatch'
        passed = .false.
        return
      end if
      if (pts_loc_new(m,1) /= solid_info%solpts_loc(m,1) .or. &
          pts_loc_new(m,2) /= solid_info%solpts_loc(m,2) .or. &
          pts_loc_new(m,3) /= solid_info%solpts_loc(m,3)) then
        write(*, '(A,I0,A,A,A)') 'FAIL on rank ', myid, ': ', trim(label), ' coordinate mismatch'
        passed = .false.
        return
      end if
    end do
    
  end function compare_solid
  
  !> Compare sparse fluid-boundary points returned by read_sparse_ijk
  !! against the reference arrays populated by initibm.
  function compare_boundary(bound_info, npts_loc_new, ids_loc_new, pts_loc_new, label) result(passed)
    use modmpi, only : myid
    use modibm, only : bound_info_type

    type(bound_info_type), intent(in) :: bound_info
    integer, intent(in) :: npts_loc_new
    integer, intent(in) :: ids_loc_new(:), pts_loc_new(:,:)
    character(len=*), intent(in) :: label
    logical :: passed
    integer :: m
    
    passed = .true.
    
    if (npts_loc_new /= bound_info%nbndptsrank) then
      write(*, '(A,I0,A,A,A)') 'FAIL on rank ', myid, ': ', trim(label), ' count mismatch'
      passed = .false.
      return
    end if
    
    do m = 1, bound_info%nbndptsrank
      if (ids_loc_new(m) /= bound_info%bndptsrank(m)) then
        write(*, '(A,I0,A,A,A)') 'FAIL on rank ', myid, ': ', trim(label), ' index mismatch'
        passed = .false.
        return
      end if
      if (pts_loc_new(m,1) /= bound_info%bndpts_loc(m,1) .or. &
          pts_loc_new(m,2) /= bound_info%bndpts_loc(m,2) .or. &
          pts_loc_new(m,3) /= bound_info%bndpts_loc(m,3)) then
        write(*, '(A,I0,A,A,A)') 'FAIL on rank ', myid, ': ', trim(label), ' coordinate mismatch'
        passed = .false.
        return
      end if
    end do
    
  end function compare_boundary

  !> Validate the IBM-aware MPI reduction operators (avexy_ibm, avey_ibm,
  !! sumx_ibm, sumy_ibm) against brute-force local reference sums.
  !! Requires a case with IBM geometry (e.g. case 100) so that the
  !! mask arrays are non-trivial.
  logical function tests_mpi_operators()
    use mpi
    use modglobal, only : ib, ie, jb, je, kb, ke, khc, runmode
    use modfields, only : initfields, IIc, IIu, IIv, IIw, IIuw, IIvw, IIuv, &
                          IIct, IIut, IIvt, IIwt, IIuwt, &
                          IIcs, IIus, IIvs, IIws, IIuws, IIvws, IIuvs
    use modibm, only : initibm, createmasks
    use initfac, only : readfacetfiles

    implicit none

    logical :: all_passed

    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_mpi_operators: MODMPI IBM OPERATOR TEST'
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'Using case 100 masks to validate avexy_ibm/avey_ibm/sumx_ibm/sumy_ibm'
    end if

    call initfields
    call readfacetfiles
    call initibm
    call createmasks

    all_passed = .true.

    if (.not. check_loc_xy('C', 1, IIc, IIcs)) all_passed = .false.
    if (.not. check_loc_xy('U', 2, IIu, IIus)) all_passed = .false.
    if (.not. check_loc_xy('V', 3, IIv, IIvs)) all_passed = .false.
    if (.not. check_loc_xy('W', 4, IIw, IIws)) all_passed = .false.
    if (.not. check_loc_xy('WU', 5, IIuw, IIuws)) all_passed = .false.
    if (.not. check_loc_xy('VW', 6, IIvw, IIvws)) all_passed = .false.
    if (.not. check_loc_xy('UV', 7, IIuv, IIuvs)) all_passed = .false.

    if (.not. check_loc_y('C', 1, IIc, IIct)) all_passed = .false.
    if (.not. check_loc_y('U', 2, IIu, IIut)) all_passed = .false.
    if (.not. check_loc_y('V', 3, IIv, IIvt)) all_passed = .false.
    if (.not. check_loc_y('W', 4, IIw, IIwt)) all_passed = .false.
    if (.not. check_loc_y('WU', 5, IIuw, IIuwt)) all_passed = .false.

    if (all_passed .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'ALL TESTS PASSED: tests_mpi_operators'
      write(*, '(A)') '================================================'
    else if ((.not. all_passed) .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'TESTS FAILED: tests_mpi_operators'
      write(*, '(A)') '================================================'
    end if

    tests_mpi_operators = all_passed

  contains

    logical function check_loc_xy(label, loc_id, mask_3d, mask_1d)
      implicit none
      character(len=*), intent(in) :: label
      integer, intent(in) :: loc_id
      integer, intent(in) :: mask_3d(:,:,:)
      integer, intent(in) :: mask_1d(:)
      real, allocatable :: var_clean(:,:,:)
      real, allocatable :: got(:), exp(:), sum_local(:), sum_global(:)
      integer :: i, j, k

      allocate(var_clean(ib:ie,jb:je,kb:ke+khc))
      allocate(got(kb:ke+khc), exp(kb:ke+khc), sum_local(kb:ke+khc), sum_global(kb:ke+khc))

      do k = kb, ke + khc
        do j = jb, je
          do i = ib, ie
            var_clean(i,j,k) = 0.25 * real(loc_id) + 0.13 * real(i) - 0.07 * real(j) + 0.011 * real(k)
          end do
        end do
      end do

      got = 0.
      call avexy_ibm(got, var_clean, ib, ie, jb, je, kb, ke, khc, mask_3d(ib:ie,jb:je,kb:ke+khc), mask_1d, .true.)

      do k = kb, ke + khc
        sum_local(k) = sum(var_clean(ib:ie,jb:je,k) * real(mask_3d(ib:ie,jb:je,k)))
      end do
      call MPI_ALLREDUCE(sum_local, sum_global, size(sum_local), MY_REAL, MPI_SUM, comm3d, mpierr)

      do k = kb, ke + khc
        if (mask_1d(k) == 0) then
          exp(k) = -999.
        else
          exp(k) = sum_global(k) / real(mask_1d(k))
        end if
      end do

      check_loc_xy = compare_real_1d('avexy_ibm '//trim(label), got, exp, 1.e-9)

      deallocate(var_clean, got, exp, sum_local, sum_global)
    end function check_loc_xy

    logical function check_loc_y(label, loc_id, mask_3d, mask_2d)
      implicit none
      character(len=*), intent(in) :: label
      integer, intent(in) :: loc_id
      integer, intent(in) :: mask_3d(:,:,:)
      integer, intent(in) :: mask_2d(:,:)
      real, allocatable :: var_clean(:,:,:)
      real, allocatable :: got_avg(:,:), got_sum_y(:,:), got_sum_x(:,:)
      real, allocatable :: exp_avg(:,:), exp_sum_y(:,:), exp_sum_x(:,:)
      real, allocatable :: sum_local(:,:), sum_global(:,:)
      real, allocatable :: sumx_local(:,:), sumx_global(:,:)
      integer :: i, j, k

      allocate(var_clean(ib:ie,jb:je,kb:ke))
      allocate(got_avg(ib:ie,kb:ke), got_sum_y(ib:ie,kb:ke), got_sum_x(jb:je,kb:ke))
      allocate(exp_avg(ib:ie,kb:ke), exp_sum_y(ib:ie,kb:ke), exp_sum_x(jb:je,kb:ke))
      allocate(sum_local(ib:ie,kb:ke), sum_global(ib:ie,kb:ke))
      allocate(sumx_local(jb:je,kb:ke), sumx_global(jb:je,kb:ke))

      do k = kb, ke
        do j = jb, je
          do i = ib, ie
            var_clean(i,j,k) = 0.5 * real(loc_id) + 0.21 * real(i) - 0.03 * real(j) + 0.017 * real(k)
          end do
        end do
      end do

      got_avg = 0.
      got_sum_y = 0.
      got_sum_x = 0.
      call avey_ibm(got_avg, var_clean, ib, ie, jb, je, kb, ke, mask_3d(ib:ie,jb:je,kb:ke), mask_2d)
      call sumy_ibm(got_sum_y, var_clean, ib, ie, jb, je, kb, ke, mask_3d(ib:ie,jb:je,kb:ke))
      call sumx_ibm(got_sum_x, var_clean, ib, ie, jb, je, kb, ke, mask_3d(ib:ie,jb:je,kb:ke))

      do k = kb, ke
        do i = ib, ie
          sum_local(i,k) = sum(var_clean(i,jb:je,k) * real(mask_3d(i,jb:je,k)))
        end do
      end do
      call MPI_ALLREDUCE(sum_local, sum_global, size(sum_local), MY_REAL, MPI_SUM, comm3d, mpierr)

      do k = kb, ke
        do i = ib, ie
          exp_sum_y(i,k) = sum_global(i,k)
          if (mask_2d(i,k) == 0) then
            exp_avg(i,k) = -999.
          else
            exp_avg(i,k) = sum_global(i,k) / real(mask_2d(i,k))
          end if
        end do
      end do

      do k = kb, ke
        do j = jb, je
          sumx_local(j,k) = sum(var_clean(ib:ie,j,k) * real(mask_3d(ib:ie,j,k)))
        end do
      end do
      call MPI_ALLREDUCE(sumx_local, sumx_global, size(sumx_local), MY_REAL, MPI_SUM, comm3d, mpierr)
      exp_sum_x = sumx_global

      check_loc_y = compare_real_2d('avey_ibm '//trim(label), got_avg, exp_avg, 1.e-9)
      if (.not. compare_real_2d('sumy_ibm '//trim(label), got_sum_y, exp_sum_y, 1.e-9)) check_loc_y = .false.
      if (.not. compare_real_2d_jk('sumx_ibm '//trim(label), got_sum_x, exp_sum_x, 1.e-9)) check_loc_y = .false.

      deallocate(var_clean, got_avg, got_sum_y, got_sum_x, exp_avg, exp_sum_y, exp_sum_x, &
                 sum_local, sum_global, sumx_local, sumx_global)
    end function check_loc_y

  end function tests_mpi_operators

  ! ===================================================================
  !  Nesting unit tests, docs/udales-nesting-design.md section 10.1.
  !
  !  Every subtest calls the PRODUCTION routines. Where the quantity of
  !  interest lives in a private variable of nesting (the zone weights
  !  and the time-interpolated target), it is recovered through the public
  !  interface rather than recomputed: see nest_probe_weight and
  !  nest_target_now below.
  ! ===================================================================

  !> Shape function W(s), the union of face weights, the C1/C2 joints, the
  !! union bounds and the integral identity of design section 1.4(b).
  !! Pure algebra: no grid, no MPI, no I/O. Covers U1-U7.
  logical function tests_nesting_weights()
    use nesting_scheme, only : nest_shape_fn, nest_union

    implicit none

    real, parameter :: limp = 3., lrel = 8.
    logical :: all_passed
    integer :: ish

    call nest_banner('tests_nesting_weights', 'SHAPE FUNCTION AND UNION (U1-U7)')

    all_passed = .true.

    do ish = 1, 2
      if (.not. u1_values(ish))       all_passed = .false.
      if (.not. u2_monotone(ish))     all_passed = .false.
      if (.not. u3_joints(ish))       all_passed = .false.
      if (.not. u7_integral(ish))     all_passed = .false.
    end do
    if (.not. u4_curvature())         all_passed = .false.
    if (.not. u5_union_bounds())      all_passed = .false.
    if (.not. u6_union_degenerate())  all_passed = .false.

    call nest_verdict('tests_nesting_weights', all_passed)
    tests_nesting_weights = nest_all_ranks(all_passed)

  contains

    !> U1: W = 1 for s <= L_imp (and at s = 0), W = 0 for s >= L_imp + L_rel.
    logical function u1_values(ishape)
      integer, intent(in) :: ishape
      integer :: n
      real    :: s
      character(len=32) :: lbl

      write(lbl,'(a,i0,a)') 'U1 values (shape ', ishape, ')'
      u1_values = .true.

      if (nest_shape_fn(0., limp, lrel, ishape) /= 1.) u1_values = .false.
      do n = 0, 100
        s = limp*real(n)/100.
        if (nest_shape_fn(s, limp, lrel, ishape) /= 1.) u1_values = .false.
      end do
      do n = 0, 100
        s = limp + lrel + 5.*real(n)/100.
        if (nest_shape_fn(s, limp, lrel, ishape) /= 0.) u1_values = .false.
      end do
      ! degenerate ramp: a pure guard strip is a step
      if (nest_shape_fn(limp, limp, 0., ishape) /= 1.) u1_values = .false.
      if (nest_shape_fn(limp + 1.e-8, limp, 0., ishape) /= 0.) u1_values = .false.

      call nest_report(trim(lbl), u1_values)
    end function u1_values

    !> U2: 0 <= W <= 1 and W non-increasing over 10^4 samples.
    logical function u2_monotone(ishape)
      integer, intent(in) :: ishape
      integer, parameter  :: nsamp = 10000
      integer :: n
      real    :: s, w, wprev, ds
      character(len=32) :: lbl

      write(lbl,'(a,i0,a)') 'U2 monotone (shape ', ishape, ')'
      u2_monotone = .true.
      ds = (limp + lrel + 2.)/real(nsamp)
      wprev = 1.
      do n = 0, nsamp
        s = -1. + real(n)*ds
        w = nest_shape_fn(s, limp, lrel, ishape)
        if (w < 0. .or. w > 1.) u2_monotone = .false.
        if (w > wprev + 1.e-15) u2_monotone = .false.
        wprev = w
      end do

      call nest_report(trim(lbl), u2_monotone)
    end function u2_monotone

    !> U3: the numerical slope is continuous and ZERO at both joints, i.e.
    !! it vanishes relative to the slope in the middle of the ramp.
    logical function u3_joints(ishape)
      integer, intent(in) :: ishape
      real    :: h, dmid, dlo_in, dhi_in, dlo_out, dhi_out
      character(len=32) :: lbl

      write(lbl,'(a,i0,a)') 'U3 zero slope (shape ', ishape, ')'
      h = 1.e-4*lrel

      dmid    = (nest_shape_fn(limp + 0.5*lrel + h, limp, lrel, ishape) -   &
                 nest_shape_fn(limp + 0.5*lrel - h, limp, lrel, ishape))/(2.*h)
      dlo_in  = (nest_shape_fn(limp + h, limp, lrel, ishape) -              &
                 nest_shape_fn(limp,     limp, lrel, ishape))/h
      dlo_out = (nest_shape_fn(limp,     limp, lrel, ishape) -              &
                 nest_shape_fn(limp - h, limp, lrel, ishape))/h
      dhi_in  = (nest_shape_fn(limp + lrel,     limp, lrel, ishape) -       &
                 nest_shape_fn(limp + lrel - h, limp, lrel, ishape))/h
      dhi_out = (nest_shape_fn(limp + lrel + h, limp, lrel, ishape) -       &
                 nest_shape_fn(limp + lrel,     limp, lrel, ishape))/h

      u3_joints = (abs(dlo_in)  <= 1.e-3*abs(dmid)) .and.                   &
                  (abs(dlo_out) <= 1.e-3*abs(dmid)) .and.                   &
                  (abs(dhi_in)  <= 1.e-3*abs(dmid)) .and.                   &
                  (abs(dhi_out) <= 1.e-3*abs(dmid)) .and.                   &
                  (abs(dlo_in - dlo_out) <= 1.e-3*abs(dmid)) .and.          &
                  (abs(dhi_in - dhi_out) <= 1.e-3*abs(dmid))

      if (.not. u3_joints .and. myid == 0) then
        write(*,'(a,4es12.4,a,es12.4)') '   slopes in/out at both joints ',  &
          dlo_out, dlo_in, dhi_in, dhi_out, ' vs mid-ramp ', dmid
      end if
      call nest_report(trim(lbl), u3_joints)
    end function u3_joints

    !> Second difference of W at s, step h.
    real function d2w(s, ishape, h)
      real,    intent(in) :: s, h
      integer, intent(in) :: ishape
      d2w = (nest_shape_fn(s + h, limp, lrel, ishape)                       &
             - 2.*nest_shape_fn(s, limp, lrel, ishape)                      &
             + nest_shape_fn(s - h, limp, lrel, ishape))/(h*h)
    end function d2w

    !> U4: the quintic is C2 at the joints; the raised cosine deliberately
    !! is not, and the test documents that difference rather than hiding it.
    logical function u4_curvature()
      real :: h, c1lo, c2lo, c2hi, cmid

      h = 1.e-4*lrel
      c1lo = d2w(limp, 1, h)
      c2lo = d2w(limp, 2, h)
      c2hi = d2w(limp + lrel, 2, h)
      cmid = d2w(limp + 0.25*lrel, 2, h)

      u4_curvature = (abs(c2lo) <= 1.e-3*abs(cmid)) .and.                   &
                     (abs(c2hi) <= 1.e-3*abs(cmid)) .and.                   &
                     (abs(c1lo) >  1.e-2*abs(cmid))

      if (myid == 0) then
        write(*,'(a,3es12.4)') '   d2W/ds2 at joints: quintic lo/hi, cosine lo = ', &
          c2lo, c2hi, c1lo
      end if
      call nest_report('U4 quintic C2 (cosine only C1)', u4_curvature)
    end function u4_curvature

    !> U5: the bounded union is <= 1, >= max face weight, equals 1 exactly
    !! when a face demands 1, and is invariant under face permutation.
    logical function u5_union_bounds()
      real, parameter :: vals(5) = (/ 0., 0.2, 0.5, 0.7, 1. /)
      integer :: i1, i2, i3, i4, p
      real    :: w(4), wp(4), u, up_, wmax
      logical :: anyone

      u5_union_bounds = .true.

      do i1 = 1, 5
        do i2 = 1, 5
          do i3 = 1, 5
            do i4 = 1, 5
              w = (/ vals(i1), vals(i2), vals(i3), vals(i4) /)
              u = nest_union(w, 4)
              wmax = maxval(w)
              anyone = any(w >= 1.)
              if (u > 1. .or. u < 0.) u5_union_bounds = .false.
              if (u < wmax - 1.e-15) u5_union_bounds = .false.
              if (anyone .and. u /= 1.) u5_union_bounds = .false.
              if ((.not. anyone) .and. u >= 1.) u5_union_bounds = .false.
              do p = 1, 3
                wp = cshift(w, p)
                up_ = nest_union(wp, 4)
                if (abs(up_ - u) > 1.e-15) u5_union_bounds = .false.
              end do
            end do
          end do
        end do
      end do

      call nest_report('U5 union bounds and symmetry', u5_union_bounds)
    end function u5_union_bounds

    !> U6: with a single active face the union reduces to that face weight.
    !! 1 - (1 - a) is not bitwise a in binary floating point, so the bound is
    !! one unit in the last place rather than exact equality.
    logical function u6_union_degenerate()
      integer :: n, m
      real    :: a, w(4), u, dmax

      u6_union_degenerate = .true.
      dmax = 0.
      do m = 1, 4
        do n = 0, 1000
          a = real(n)/1000.
          w = 0.
          w(m) = a
          u = nest_union(w, 4)
          dmax = max(dmax, abs(u - a))
          if (abs(u - a) > epsilon(1.)) u6_union_degenerate = .false.
        end do
      end do

      if (myid == 0) write(*,'(a,es12.4,a,es12.4)')                        &
        '   max |W_union - W_f| = ', dmax, ', eps = ', epsilon(1.)
      call nest_report('U6 union degeneracy', u6_union_degenerate)
    end function u6_union_degenerate

    !> U7: int W ds = L_imp + L_rel/2, the optical depth of design 1.4(b).
    !! The two panels meet exactly at the joint, so the only error is the
    !! Simpson truncation of a smooth integrand.
    logical function u7_integral(ishape)
      integer, intent(in) :: ishape
      integer, parameter  :: np = 2000
      integer :: n
      real    :: total, h, s, wgt
      character(len=32) :: lbl

      write(lbl,'(a,i0,a)') 'U7 integral (shape ', ishape, ')'

      total = limp
      h = lrel/real(np)
      do n = 0, np
        s = limp + real(n)*h
        if (n == 0 .or. n == np) then
          wgt = 1.
        else if (mod(n,2) == 1) then
          wgt = 4.
        else
          wgt = 2.
        end if
        total = total + wgt*nest_shape_fn(s, limp, lrel, ishape)*h/3.
      end do

      u7_integral = abs(total - (limp + 0.5*lrel)) <= 1.e-10*(limp + lrel)
      if (myid == 0) write(*,'(a,es22.14,a,es22.14)') '   int W ds = ', total, &
        ', expected ', limp + 0.5*lrel
      call nest_report(trim(lbl), u7_integral)
    end function u7_integral

  end function tests_nesting_weights


  ! ------------------------------------------------------------------
  !  Shared helpers for the nesting tests
  ! ------------------------------------------------------------------

  !> Test banner, rank 0 only.
  subroutine nest_banner(name, what)
    use modglobal, only : runmode

    character(len=*), intent(in) :: name, what

    if (myid == 0) then
      write(*,'(a)') '================================================'
      write(*,'(a,i8)') 'runmode = ', runmode
      write(*,'(a,a,a)') trim(name), ': ', trim(what)
      write(*,'(a)') '------------------------------------------------'
    end if

  end subroutine nest_banner

  !> One subtest result line, rank 0 only.
  subroutine nest_report(label, ok)
    character(len=*), intent(in) :: label
    logical,          intent(in) :: ok

    if (myid == 0) then
      if (ok) then
        write(*,'(a,a)') ' PASS  ', trim(label)
      else
        write(*,'(a,a)') ' FAIL  ', trim(label)
      end if
    end if

  end subroutine nest_report

  !> Closing verdict line, rank 0 only.
  subroutine nest_verdict(name, ok)
    character(len=*), intent(in) :: name
    logical,          intent(in) :: ok

    if (myid == 0) then
      write(*,'(a)') '------------------------------------------------'
      if (ok) then
        write(*,'(a,a)') 'ALL TESTS PASSED: ', trim(name)
      else
        write(*,'(a,a)') 'TESTS FAILED: ', trim(name)
      end if
      write(*,'(a)') '================================================'
    end if

  end subroutine nest_verdict

  !> .true. only when every rank passed, so all ranks return the same code.
  logical function nest_all_ranks(ok)
    use mpi

    logical, intent(in) :: ok

    integer :: il, ig

    il = 0
    if (.not. ok) il = 1
    call MPI_ALLREDUCE(il, ig, 1, MPI_INTEGER, MPI_SUM, comm3d, mpierr)
    nest_all_ranks = (ig == 0)

  end function nest_all_ranks

  !> The reference analytic velocity field of the Python fixture writer,
  !! udprep.nesting.analytic_field:
  !!    f = sin(a x + b y) cos(c z) (1 + d t) + e x y z
  !! with the coefficients of udprep.nesting.ANALYTIC_COEFFS. ic: 1 = u,
  !! 2 = v, 3 = w. The build promotes literals to double (-r8), so these
  !! are the same doubles the writer used.
  real function nest_analytic(ic, x, y, z, t)
    integer, intent(in) :: ic
    real,    intent(in) :: x, y, z, t

    real :: a, b, c, d, e

    select case (ic)
    case (1)
      a = 0.017; b = 0.011; c = 0.023; d = 0.05;  e =  1.0e-5
    case (2)
      a = 0.013; b = 0.019; c = 0.029; d = 0.03;  e = -7.0e-6
    case default
      a = 0.023; b = 0.007; c = 0.013; d = 0.07;  e =  4.0e-6
    end select

    nest_analytic = sin(a*x + b*y)*cos(c*z)*(1. + d*t) + e*(x*y*z)

  end function nest_analytic

  !> Synthetic solid box, on GLOBAL indices so that it is the same set on
  !! every decomposition. Used by U11, U12, U13 and U34.
  logical function nest_ref_solid(ig, jg, k)
    integer, intent(in) :: ig, jg, k

    nest_ref_solid = (ig >= nsol_i1 .and. ig <= nsol_i2) .and.             &
                     (jg >= nsol_j1 .and. jg <= nsol_j2) .and.             &
                     (k  >= nsol_k1 .and. k  <= nsol_k2)

  end function nest_ref_solid

  !> Move the synthetic solid box (global, 1-based, inclusive bounds). Does
  !! not install it: call nest_set_solids afterwards. Pass the NSOL_*
  !! NSOL_DEF_* parameters to restore the default.
  subroutine nest_set_solid_box(i1, i2, j1, j2, k1, k2)
    integer, intent(in) :: i1, i2, j1, j2, k1, k2

    nsol_i1 = i1; nsol_i2 = i2
    nsol_j1 = j1; nsol_j2 = j2
    nsol_k1 = k1; nsol_k2 = k2

  end subroutine nest_set_solid_box

  !> Solid, or within nwall cells (Chebyshev, three dimensions) of a solid.
  !! This is the independent dilation the erosion of design section 5 item 2
  !! has to reproduce.
  logical function nest_ref_blocked(ig, jg, k, nwall)
    integer, intent(in) :: ig, jg, k, nwall

    integer :: di, dj, dk

    nest_ref_blocked = .false.
    if (.not. nest_solid_on) return

    do dk = -nwall, nwall
      do dj = -nwall, nwall
        do di = -nwall, nwall
          if (nest_ref_solid(ig + di, jg + dj, k + dk)) nest_ref_blocked = .true.
        end do
      end do
    end do

  end function nest_ref_blocked

  !> Geometric reference weight of component ivar at GLOBAL indices, built
  !! from an independent coordinate formula (x = (ig-1) dx for a face,
  !! (ig-1/2) dx for a centre) but from the PRODUCTION nest_shape_fn and
  !! nest_union. No IBM mask: this is the weight nesting evaluates BEFORE
  !! it looks at the solids, so it is what decides whether a solid point
  !! counts as "inside the zone" (U13). The ground-plane rule is included.
  real function nest_ref_weight_raw(ivar, ig, jg, k)
    use modglobal,  only : dx, dy, xlen, ylen, kb, ke, zf, zh
    use nesting_scheme, only : nest_shape_fn, nest_union, nest_guardwidth,     &
                           nest_zonewidth, nest_shape, nest_lateral, nest_top, &
                           nest_topguardwidth, nest_topzonewidth

    integer, intent(in) :: ivar, ig, jg, k

    real :: x, y, z, wf(5)

    nest_ref_weight_raw = 0.

    ! w on the ground plane is set by the bottom BC, not by nesting
    if (ivar == 3 .and. k == kb) return

    select case (ivar)
    case (1)
      x = real(ig - 1)*dx;    y = (real(jg) - 0.5)*dy
    case (2)
      x = (real(ig) - 0.5)*dx; y = real(jg - 1)*dy
    case default
      x = (real(ig) - 0.5)*dx; y = (real(jg) - 0.5)*dy
    end select

    wf = 0.
    if (nest_lateral(1)) wf(1) = nest_shape_fn(x, nest_guardwidth, nest_zonewidth, nest_shape)
    if (nest_lateral(2)) wf(2) = nest_shape_fn(xlen - x, nest_guardwidth, nest_zonewidth, nest_shape)
    if (nest_lateral(3)) wf(3) = nest_shape_fn(y, nest_guardwidth, nest_zonewidth, nest_shape)
    if (nest_lateral(4)) wf(4) = nest_shape_fn(ylen - y, nest_guardwidth, nest_zonewidth, nest_shape)
    ! Nested top (v2): distance below the lid at the variable's own height.
    if (nest_top) then
      if (ivar == 3) then
        z = zh(k)
      else
        z = zf(k)
      end if
      wf(5) = nest_shape_fn(zh(ke + 1) - z, nest_topguardwidth, nest_topzonewidth, nest_shape)
    end if

    nest_ref_weight_raw = nest_union(wf, 5)

  end function nest_ref_weight_raw

  !> Reference weight as nesting applies it: nest_ref_weight_raw with the
  !! IBM mask and the wall erosion.
  real function nest_ref_weight(ivar, ig, jg, k)
    use modglobal,  only : libm
    use nesting_scheme, only : nest_nwall

    integer, intent(in) :: ivar, ig, jg, k

    nest_ref_weight = nest_ref_weight_raw(ivar, ig, jg, k)

    if (nest_ref_weight <= 0.) return
    if (.not. nest_solid_on) return
    if (nest_ref_solid(ig, jg, k)) then
      nest_ref_weight = 0.
    else if (libm .and. nest_nwall >= 1) then
      if (nest_ref_blocked(ig, jg, k, nest_nwall)) nest_ref_weight = 0.
    end if

  end function nest_ref_weight

  !> Install (or remove) the synthetic solid box in IIu/IIv/IIw. The box is
  !! defined on global indices, so every rank marks the same physical cells.
  subroutine nest_set_solids(on)
    use modglobal, only : ib, ie, jb, je, kb, ke, kh, libm
    use modfields, only : IIu, IIv, IIw

    logical, intent(in) :: on

    integer :: i, j, k, ig, jg

    nest_solid_on = on
    libm = on

    IIu = 1; IIv = 1; IIw = 1
    if (.not. on) return

    do k = kb, ke + kh
      do j = jb, je
        do i = ib, ie
          ig = i + zstart(1) - 1
          jg = j + zstart(2) - 1
          if (nest_ref_solid(ig, jg, k)) then
            IIu(i,j,k) = 0
            IIv(i,j,k) = 0
            IIw(i,j,k) = 0
          end if
        end do
      end do
    end do

  end subroutine nest_set_solids

  !> Close any open parent file and re-open the given one with the given
  !! settings. Everything here is a public namelist variable of nesting,
  !! so the tests reconfigure the production initialisation rather than
  !! duplicating it.
  subroutine nest_reinit(fname, t0, tau, timeinterp, nwall, fluxtol, lassert)
    use modglobal,  only : timee
    use nesting_scheme, only : lnesting, nestfile, nest_tau, nest_timeinterp,  &
                           nest_nwall, nest_fluxtol, l_nest_fluxassert,     &
                           l_nest_fluxcheckall, l_nest_initfromparent,       &
                           l_nest_endabort, nesting_init, nesting_finalize

    character(len=*), intent(in) :: fname
    real,             intent(in) :: t0, tau, fluxtol
    integer,          intent(in) :: timeinterp, nwall
    logical,          intent(in) :: lassert

    call nesting_finalize

    lnesting         = .true.
    nestfile         = fname
    nest_tau         = tau
    nest_timeinterp  = timeinterp
    nest_nwall       = nwall
    nest_fluxtol     = fluxtol
    l_nest_fluxassert = lassert
    ! pinned, so a subtest exercises the path it names rather than whatever the
    ! namelist happened to select
    l_nest_fluxcheckall   = .false.
    l_nest_initfromparent = .false.
    ! the fixtures end at t = 50 and U46 deliberately walks past that
    l_nest_endabort       = .false.
    timee            = t0

    call nesting_init

  end subroutine nest_reinit

  !> Recover the production zone weight W at every local point.
  !!
  !! nesting_apply computes  up = (tgt - um)(1 - exp(-W dt_s/tau))/dt_s, so
  !! running it twice from um = 0 and um = 1 removes the (unknown) target:
  !!    up(um=0) - up(um=1) = 1 - exp(-W dt_s/tau).
  !! With rk3step = 0 (dt_s = 1) and tau = 1 that is 1 - exp(-W), from which
  !! W follows exactly. Off-zone points are left untouched by nesting_apply,
  !! so they come back as W = 0.
  subroutine nest_probe_weight(wu, wv, ww)
    use modglobal,  only : ib, ie, jb, je, kb, ke, rk3step
    use modfields,  only : um, up, vm, vp, wm, wp
    use nesting_scheme, only : nest_tau, nesting_apply

    real, intent(out) :: wu(ib:ie,jb:je,kb:ke)
    real, intent(out) :: wv(ib:ie,jb:je,kb:ke)
    real, intent(out) :: ww(ib:ie,jb:je,kb:ke)

    real :: tausave

    tausave  = nest_tau
    nest_tau = 1.
    rk3step  = 0

    um = 0.; vm = 0.; wm = 0.
    up = 0.; vp = 0.; wp = 0.
    call nesting_apply
    wu = up(ib:ie,jb:je,kb:ke)
    wv = vp(ib:ie,jb:je,kb:ke)
    ww = wp(ib:ie,jb:je,kb:ke)

    um = 1.; vm = 1.; wm = 1.
    up = 0.; vp = 0.; wp = 0.
    call nesting_apply
    wu = wu - up(ib:ie,jb:je,kb:ke)
    wv = wv - vp(ib:ie,jb:je,kb:ke)
    ww = ww - wp(ib:ie,jb:je,kb:ke)

    ! wu is now 1 - exp(-W); invert it
    where (wu > 0.) wu = -log(1. - wu)
    where (wv > 0.) wv = -log(1. - wv)
    where (ww > 0.) ww = -log(1. - ww)
    where (wu < 0.) wu = 0.
    where (wv < 0.) wv = 0.
    where (ww < 0.) ww = 0.

    nest_tau = tausave

  end subroutine nest_probe_weight

  !> Recover the CURRENT time-interpolated parent target at every zone point,
  !! without advancing the buffer. tau <= 0 makes the update Dirichlet, so
  !! nesting_apply leaves up = (tgt - um)/dt_s; with um = 0 and dt_s = 1 that
  !! is the target itself. Off-zone points come back as 0.
  subroutine nest_target_now(tu, tv, tw)
    use modglobal,  only : ib, ie, jb, je, kb, ke, rk3step
    use modfields,  only : um, up, vm, vp, wm, wp
    use nesting_scheme, only : nest_tau, nesting_apply

    real, intent(out) :: tu(ib:ie,jb:je,kb:ke)
    real, intent(out) :: tv(ib:ie,jb:je,kb:ke)
    real, intent(out) :: tw(ib:ie,jb:je,kb:ke)

    real :: tausave

    tausave  = nest_tau
    nest_tau = 0.
    rk3step  = 0

    um = 0.; vm = 0.; wm = 0.
    up = 0.; vp = 0.; wp = 0.
    call nesting_apply

    tu = up(ib:ie,jb:je,kb:ke)
    tv = vp(ib:ie,jb:je,kb:ke)
    tw = wp(ib:ie,jb:je,kb:ke)

    nest_tau = tausave

  end subroutine nest_target_now

  !> Advance the production buffer to time t and recover the target there.
  subroutine nest_target_at(t, tu, tv, tw)
    use modglobal,  only : ib, ie, jb, je, kb, ke, timee
    use nesting_scheme, only : nesting_update_target

    real, intent(in)  :: t
    real, intent(out) :: tu(ib:ie,jb:je,kb:ke)
    real, intent(out) :: tv(ib:ie,jb:je,kb:ke)
    real, intent(out) :: tw(ib:ie,jb:je,kb:ke)

    timee = t
    call nesting_update_target
    call nest_target_now(tu, tv, tw)

  end subroutine nest_target_at

  !> Physical coordinates of component ivar at LOCAL indices, from the same
  !! independent formula as nest_ref_weight (used to predict the target).
  subroutine nest_ref_coord(ivar, i, j, k, x, y, z)
    use modglobal, only : dx, dy, zf, zh

    integer, intent(in)  :: ivar, i, j, k
    real,    intent(out) :: x, y, z

    integer :: ig, jg

    ig = i + zstart(1) - 1
    jg = j + zstart(2) - 1

    select case (ivar)
    case (1)
      x = real(ig - 1)*dx;     y = (real(jg) - 0.5)*dy; z = zf(k)
    case (2)
      x = (real(ig) - 0.5)*dx; y = real(jg - 1)*dy;     z = zf(k)
    case default
      x = (real(ig) - 0.5)*dx; y = (real(jg) - 0.5)*dy; z = zh(k)
    end select

  end subroutine nest_ref_coord


  !> Stagger coordinates, zone membership and weights across decompositions,
  !! IBM masking, wall erosion, the building-free rule and the width report.
  !! Covers U8-U14. Run on 1x1, 2x1, 1x2 and 2x2.
  logical function tests_nesting_geometry()
    use mpi
    use modglobal,  only : ib, ie, jb, je, kb, ke, itot, jtot, ktot,       &
                           dx, dy, dzf, zh, xlen, ylen, cexpnr
    use modfields,  only : initfields
    use modibm,     only : createmasks
    use nesting_scheme, only : nest_stagger_coord, nest_guardwidth,            &
                           nest_zonewidth, l_nest_parentgeom, nest_nwall,   &
                           nesting_init, nestfile, lnesting, nest_nsolid_zone

    implicit none

    logical :: all_passed
    real    :: gsave, zsave
    real, allocatable :: wu(:,:,:), wv(:,:,:), ww(:,:,:)

    call nest_banner('tests_nesting_geometry',                             &
                     'STAGGER, ZONE, IBM MASK, EROSION (U8-U14)')

    call initfields
    call createmasks

    allocate(wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke), ww(ib:ie,jb:je,kb:ke))

    ! The namelist selects which half of U13 this invocation runs: the
    ! error path aborts inside nesting_init and can only be observed from
    ! outside the process, so the driver runs it as a separate case.
    if (.not. l_nest_parentgeom) then
      tests_nesting_geometry = u13_must_abort()
      deallocate(wu, wv, ww)
      return
    end if

    all_passed = .true.

    if (.not. u8_stagger()) all_passed = .false.

    call nest_set_solids(.false.)
    call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e30, .false.)
    call nest_probe_weight(wu, wv, ww)
    if (.not. u9_membership(wu, wv, ww)) all_passed = .false.
    if (.not. u10_weightsum(wu, wv, ww)) all_passed = .false.

    ! ---- IBM: a solid box inside the zone, no erosion (U11) ----
    call nest_set_solids(.true.)
    call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 0., 4., 2, 0, 1.e30, .false.)
    call nest_probe_weight(wu, wv, ww)
    if (.not. u11_mask(wu, wv, ww)) all_passed = .false.

    ! ---- wall erosion (U12) ----
    call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e30, .false.)
    call nest_probe_weight(wu, wv, ww)
    if (.not. u12_erosion(wu, wv, ww, 1)) all_passed = .false.

    call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 0., 4., 2, 2, 1.e30, .false.)
    call nest_probe_weight(wu, wv, ww)
    if (.not. u12_erosion(wu, wv, ww, 2)) all_passed = .false.

    ! U13, warning half: solids inside the zone are tolerated when the
    ! parent is declared to resolve the child geometry, and the count the
    ! warning reports is the number of solid stagger points the zone
    ! geometry covers. Reaching this line means the three re-inits above
    ! warned instead of aborting; the count is checked against a reference.
    if (.not. u13_solid_count()) all_passed = .false.

    call nest_set_solids(.false.)

    ! ---- width reporting and the two width warnings (U14) ----
    gsave = nest_guardwidth
    zsave = nest_zonewidth
    if (.not. u14_width()) all_passed = .false.
    nest_guardwidth = gsave
    nest_zonewidth  = zsave

    deallocate(wu, wv, ww)

    call nest_verdict('tests_nesting_geometry', all_passed)
    tests_nesting_geometry = nest_all_ranks(all_passed)

  contains

    !> U8: nest_stagger_coord against an independent global formula. This is
    !! the half-cell-error test: u sits on xh, v on yh, w on zh, and the
    !! local-to-global shift is zstart - 1.
    logical function u8_stagger()
      integer :: ivar, i, j, k, ig, jg
      real    :: x, y, z, xr, yr, zr, dzu, dmax, tol

      dzu = zh(ktot + 1)/real(ktot)
      dmax = 0.
      tol  = 1.e-12*max(xlen, ylen, zh(ktot + 1))

      ! the independent z formula assumes the fixture's uniform grid
      do k = kb, ke
        dmax = max(dmax, abs(dzf(k) - dzu))
      end do
      if (dmax > tol) then
        call nest_report('U8 stagger (fixture grid is not uniform in z)', .false.)
        u8_stagger = .false.
        return
      end if

      dmax = 0.
      do ivar = 1, 3
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              call nest_stagger_coord(ivar, i, j, k, x, y, z)
              ig = i + zstart(1) - 1
              jg = j + zstart(2) - 1
              select case (ivar)
              case (1)
                xr = real(ig - 1)*dx;     yr = (real(jg) - 0.5)*dy; zr = (real(k) - 0.5)*dzu
              case (2)
                xr = (real(ig) - 0.5)*dx; yr = real(jg - 1)*dy;     zr = (real(k) - 0.5)*dzu
              case default
                xr = (real(ig) - 0.5)*dx; yr = (real(jg) - 0.5)*dy; zr = real(k - 1)*dzu
              end select
              dmax = max(dmax, abs(x - xr), abs(y - yr), abs(z - zr))
            end do
          end do
        end do
      end do

      ! the top w face, which lives on zh(ke+1)
      do j = jb, je
        do i = ib, ie
          call nest_stagger_coord(3, i, j, ke + 1, x, y, z)
          dmax = max(dmax, abs(z - real(ke)*dzu))
        end do
      end do

      dmax = nest_maxall(dmax)
      u8_stagger = dmax <= tol
      if (myid == 0) write(*,'(a,es12.4)') '   max stagger coordinate error = ', dmax
      call nest_report('U8 stagger coordinates', u8_stagger)
    end function u8_stagger

    !> U9: the set of points carrying W > 0 is exactly the reference set,
    !! and its MPI-reduced size equals the serial global count. Because the
    !! reference is a function of GLOBAL indices only, agreeing with it on
    !! any layout means the layouts agree with each other.
    logical function u9_membership(wu, wv, ww)
      real, intent(in) :: wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke)
      real, intent(in) :: ww(ib:ie,jb:je,kb:ke)

      integer :: ivar, i, j, k, ig, jg, nbad
      real    :: wref, cl(3), cg(3), cref(3), gbad

      nbad = 0
      cl = 0.
      do ivar = 1, 3
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              ig = i + zstart(1) - 1
              jg = j + zstart(2) - 1
              wref = nest_ref_weight(ivar, ig, jg, k)
              if (wref > 0.) cl(ivar) = cl(ivar) + 1.
              if ((wref > 0.) .neqv. (nest_pick(ivar, wu, wv, ww, i, j, k) > 0.)) then
                nbad = nbad + 1
                if (nbad <= 5 .and. myid == 0) write(*,'(a,4i5,2es12.4)')  &
                  '   membership mismatch ivar,ig,jg,k,got,ref ', ivar, ig, jg, k, &
                  nest_pick(ivar, wu, wv, ww, i, j, k), wref
              end if
            end do
          end do
        end do
      end do

      call MPI_ALLREDUCE(cl, cg, 3, MY_REAL, MPI_SUM, comm3d, mpierr)

      cref = 0.
      do ivar = 1, 3
        do k = kb, ke
          do jg = 1, jtot
            do ig = 1, itot
              if (nest_ref_weight(ivar, ig, jg, k) > 0.) cref(ivar) = cref(ivar) + 1.
            end do
          end do
        end do
      end do

      gbad = nest_sumall(real(nbad))
      u9_membership = (gbad == 0.) .and. all(abs(cg - cref) < 0.5)

      if (myid == 0) write(*,'(a,3i8,a,3i8)') '   zone points u/v/w ',      &
        nint(cg(1)), nint(cg(2)), nint(cg(3)), ' reference ',               &
        nint(cref(1)), nint(cref(2)), nint(cref(3))
      call nest_report('U9 zone membership', u9_membership)
    end function u9_membership

    !> U10: the MPI-reduced sum of W equals the serial global sum, so the
    !! total forcing the zone applies does not depend on the decomposition.
    logical function u10_weightsum(wu, wv, ww)
      real, intent(in) :: wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke)
      real, intent(in) :: ww(ib:ie,jb:je,kb:ke)

      integer :: ivar, k, ig, jg
      real    :: sl(3), sg(3), sref(3), dmax

      sl(1) = sum(wu); sl(2) = sum(wv); sl(3) = sum(ww)
      call MPI_ALLREDUCE(sl, sg, 3, MY_REAL, MPI_SUM, comm3d, mpierr)

      sref = 0.
      do ivar = 1, 3
        do k = kb, ke
          do jg = 1, jtot
            do ig = 1, itot
              sref(ivar) = sref(ivar) + nest_ref_weight(ivar, ig, jg, k)
            end do
          end do
        end do
      end do

      dmax = maxval(abs(sg - sref)/max(sref, 1.))
      u10_weightsum = dmax <= 1.e-12

      if (myid == 0) write(*,'(a,3es22.14)') '   sum W  u/v/w = ', sg
      if (myid == 0) write(*,'(a,3es22.14)') '   reference    = ', sref
      call nest_report('U10 weight sum invariance', u10_weightsum)
    end function u10_weightsum

    !> U11: no solid point carries W > 0, and no fluid point lost its weight.
    logical function u11_mask(wu, wv, ww)
      real, intent(in) :: wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke)
      real, intent(in) :: ww(ib:ie,jb:je,kb:ke)

      integer :: ivar, i, j, k, ig, jg, nsol, nbad
      real    :: wref, wgot, gbad, gsol

      nsol = 0
      nbad = 0
      do ivar = 1, 3
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              ig = i + zstart(1) - 1
              jg = j + zstart(2) - 1
              wref = nest_ref_weight(ivar, ig, jg, k)
              wgot = nest_pick(ivar, wu, wv, ww, i, j, k)
              if (nest_ref_solid(ig, jg, k)) then
                nsol = nsol + 1
                if (wgot /= 0.) nbad = nbad + 1
              else if (abs(wgot - wref) > 1.e-12) then
                nbad = nbad + 1
              end if
            end do
          end do
        end do
      end do

      gbad = nest_sumall(real(nbad))
      gsol = nest_sumall(real(nsol))
      u11_mask = (gbad == 0.) .and. (gsol > 0.)
      if (myid == 0) write(*,'(a,i0,a,i0)') '   solid points visited ',     &
        nint(gsol), ', mismatches ', nint(gbad)
      call nest_report('U11 IBM masking', u11_mask)
    end function u11_mask

    !> U12: no point within nest_nwall cells of a solid carries W > 0, and the
    !! eroded set matches an independently computed Chebyshev dilation.
    logical function u12_erosion(wu, wv, ww, nwall)
      real,    intent(in) :: wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke)
      real,    intent(in) :: ww(ib:ie,jb:je,kb:ke)
      integer, intent(in) :: nwall

      integer :: ivar, i, j, k, ig, jg, nbad, nero
      real    :: wref, wgot, gbad, gero
      character(len=40) :: lbl

      write(lbl,'(a,i0,a)') 'U12 wall erosion (nest_nwall = ', nwall, ')'

      nbad = 0
      nero = 0
      do ivar = 1, 3
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              ig = i + zstart(1) - 1
              jg = j + zstart(2) - 1
              wref = nest_ref_weight(ivar, ig, jg, k)
              wgot = nest_pick(ivar, wu, wv, ww, i, j, k)
              if (nest_ref_blocked(ig, jg, k, nwall)) then
                nero = nero + 1
                if (wgot /= 0.) then
                  nbad = nbad + 1
                  if (nbad <= 5 .and. myid == 0) write(*,'(a,4i5,es12.4)') &
                    '   eroded point still forced ivar,ig,jg,k,W ', ivar, ig, jg, k, wgot
                end if
              else if (abs(wgot - wref) > 1.e-12) then
                nbad = nbad + 1
                if (nbad <= 5 .and. myid == 0) write(*,'(a,4i5,2es12.4)')  &
                  '   weight mismatch ivar,ig,jg,k,got,ref ', ivar, ig, jg, k, wgot, wref
              end if
            end do
          end do
        end do
      end do

      gbad = nest_sumall(real(nbad))
      gero = nest_sumall(real(nero))
      u12_erosion = (gbad == 0.) .and. (gero > 0.)
      if (myid == 0) write(*,'(a,i0,a,i0)') '   dilated points ',           &
        nint(gero), ', mismatches ', nint(gbad)
      call nest_report(trim(lbl), u12_erosion)
    end function u12_erosion

    !> U13, warning half: the solid-point count nesting_init reports equals
    !! the number of solid stagger points whose GEOMETRIC weight is positive,
    !! summed over the whole domain from the reference box and weight.
    logical function u13_solid_count()
      integer :: ivar, ig, jg, k, nref, ngot

      nref = 0
      do ivar = 1, 3
        do k = kb, ke
          do jg = 1, jtot
            do ig = 1, itot
              if (.not. nest_ref_solid(ig, jg, k)) cycle
              if (nest_ref_weight_raw(ivar, ig, jg, k) > 0.) nref = nref + 1
            end do
          end do
        end do
      end do
      ngot = nest_nsolid_zone()

      u13_solid_count = (ngot == nref) .and. (nref > 0)
      if (myid == 0) write(*,'(a,i0,a,i0)') '   solid points in the zone: reported ', &
        ngot, ', reference ', nref
      call nest_report('U13 building-free rule warns with l_nest_parentgeom, count matches', &
                       u13_solid_count)
    end function u13_solid_count

    !> U13, error half: with solid points inside the zone and
    !! l_nest_parentgeom = .false., nesting_init must abort. Returning from it
    !! is the failure.
    logical function u13_must_abort()
      call nest_set_solids(.true.)
      lnesting = .true.
      nestfile = 'nesting_analytic.'//cexpnr//'.nc'
      nest_nwall = 1
      if (myid == 0) write(*,'(a)')                                        &
        ' U13: nesting_init must abort (solid points in the zone, l_nest_parentgeom = F)'
      call nesting_init
      call nest_report('U13 building-free enforcement (init did NOT abort)', .false.)
      call nest_verdict('tests_nesting_geometry', .false.)
      u13_must_abort = .false.
    end function u13_must_abort

    !> U14: the cell-equivalent width reported from a width in metres, and
    !! the two width warnings. The warning text itself is checked by the
    !! Python driver, which greps this run's output.
    logical function u14_width()
      real :: ltot, ncell

      nest_guardwidth = 2.
      nest_zonewidth  = 3.5
      ltot  = nest_guardwidth + nest_zonewidth
      ncell = ltot/dx

      u14_width = (abs(ncell - 5.5) <= 1.e-12) .and. (ncell < 6.) .and.     &
                  (ltot > 0.15*xlen) .and. (abs(dx - xlen/real(itot)) <= 1.e-12)

      if (myid == 0) write(*,'(a,f8.3,a,f8.3,a)') '   L_imp + L_rel = ',    &
        ltot, ' m = ', ncell, ' cells; expecting both width warnings below'
      call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e30, .false.)

      call nest_report('U14 width reporting', u14_width)
    end function u14_width

  end function tests_nesting_geometry

  !> Pick component ivar out of the three probe arrays.
  real function nest_pick(ivar, wu, wv, ww, i, j, k)
    use modglobal, only : ib, ie, jb, je, kb, ke

    integer, intent(in) :: ivar, i, j, k
    real,    intent(in) :: wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke)
    real,    intent(in) :: ww(ib:ie,jb:je,kb:ke)

    select case (ivar)
    case (1)
      nest_pick = wu(i,j,k)
    case (2)
      nest_pick = wv(i,j,k)
    case default
      nest_pick = ww(i,j,k)
    end select

  end function nest_pick

  !> MPI sum of a scalar over comm3d.
  real function nest_sumall(v)
    use mpi

    real, intent(in) :: v

    real :: g

    call MPI_ALLREDUCE(v, g, 1, MY_REAL, MPI_SUM, comm3d, mpierr)
    nest_sumall = g

  end function nest_sumall

  !> MPI maximum of a scalar over comm3d.
  real function nest_maxall(v)
    use mpi

    real, intent(in) :: v

    real :: g

    call MPI_ALLREDUCE(v, g, 1, MY_REAL, MPI_MAX, comm3d, mpierr)
    nest_maxall = g

  end function nest_maxall


  !> Maximum, over all local points and all three components, of the
  !! difference between a probed target and the analytic field of the
  !! fixture (zero off the zone). MPI-reduced.
  real function nest_target_error(t, tu, tv, tw)
    use modglobal, only : ib, ie, jb, je, kb, ke

    real, intent(in) :: t
    real, intent(in) :: tu(ib:ie,jb:je,kb:ke), tv(ib:ie,jb:je,kb:ke)
    real, intent(in) :: tw(ib:ie,jb:je,kb:ke)

    integer :: ivar, i, j, k, ig, jg
    real    :: x, y, z, ex, dmax

    dmax = 0.
    do ivar = 1, 3
      do k = kb, ke
        do j = jb, je
          do i = ib, ie
            ig = i + zstart(1) - 1
            jg = j + zstart(2) - 1
            if (nest_ref_weight(ivar, ig, jg, k) > 0.) then
              call nest_ref_coord(ivar, i, j, k, x, y, z)
              ex = nest_analytic(ivar, x, y, z, t)
            else
              ex = 0.
            end if
            dmax = max(dmax, abs(nest_pick(ivar, tu, tv, tw, i, j, k) - ex))
          end do
        end do
      end do
    end do

    nest_target_error = nest_maxall(dmax)

  end function nest_target_error

  !> Number of elements of two probed target sets that are not bitwise equal.
  real function nest_target_ndiff(au, av, aw, bu, bv, bw)
    use modglobal, only : ib, ie, jb, je, kb, ke

    real, intent(in) :: au(ib:ie,jb:je,kb:ke), av(ib:ie,jb:je,kb:ke), aw(ib:ie,jb:je,kb:ke)
    real, intent(in) :: bu(ib:ie,jb:je,kb:ke), bv(ib:ie,jb:je,kb:ke), bw(ib:ie,jb:je,kb:ke)

    nest_target_ndiff = nest_sumall(real(count(au /= bu) + count(av /= bv) + count(aw /= bw)))

  end function nest_target_ndiff


  !> Reader, writer contract and time buffer. Covers U15-U22.
  !! U15 and U16 are the only tests that exercise the Python writer and the
  !! Fortran reader end to end, so they read the file through nesting_read
  !! directly and compare against udprep.nesting.analytic_field evaluated at
  !! each variable's own stagger.
  logical function tests_nesting_io()
    use mpi
    use modglobal,    only : ib, ie, jb, je, kb, ke, itot, jtot, ktot,      &
                             xf, xh, yf, yh, zf, zh, cexpnr, runtime, timee
    use modfields,    only : initfields
    use modibm,       only : createmasks
    use nesting_read, only : nestio_open, nestio_validate, nestio_read,     &
                             nestio_close, nestio_hdr, nestio_check_values, &
                             nestio_fill_value
    use nesting_scheme,   only : nestfile, nesting_finalize, lnesting,          &
                             l_nest_endabort, nest_tau, nest_fluxtol,        &
                             l_nest_fluxassert, nesting_init,                &
                             nest_record_end_warnings

    implicit none

    character(len=5), parameter :: fnam(4) = (/ 'west ', 'east ', 'south', 'north' /)
    character(len=1), parameter :: cnam(3) = (/ 'u', 'v', 'w' /)

    logical :: all_passed
    integer :: ierr, c, f, nzone, ntime
    real, allocatable :: au(:,:,:), av(:,:,:), aw(:,:,:)
    real, allocatable :: bu(:,:,:), bv(:,:,:), bw(:,:,:)

    call nest_banner('tests_nesting_io', 'READER, WRITER CONTRACT, TIME BUFFER (U15-U22, U46)')

    call initfields
    call createmasks
    call nest_set_solids(.false.)

    ! The header-validation cases (U22) abort inside nestio_validate, so the
    ! driver runs each corrupted file as its own invocation and selects it
    ! through the nestfile namelist entry.
    if (index(nestfile, 'bad_') > 0) then
      tests_nesting_io = u22_header()
      return
    end if

    ! U46, abort half: the driver selects it with a &RUN runtime far beyond
    ! the fixtures' 50 s record (the normal invocation has runtime = 1).
    if (runtime > 100.) then
      tests_nesting_io = u46_end_aborts()
      return
    end if

    all_passed = .true.

    ! ---- U15/U16: straight through nesting_read, no scheme involved ----
    call nestio_open('nesting_analytic.'//cexpnr//'.nc', ierr)
    if (ierr /= 0) then
      call nest_report('U15 open nesting_analytic', .false.)
      call nest_verdict('tests_nesting_io', .false.)
      tests_nesting_io = .false.
      return
    end if
    call nestio_validate()
    nzone = nestio_hdr%nzone
    ntime = nestio_hdr%ntime

    do f = 1, 4
      do c = 1, 3
        if (.not. u15_u16_slab(c, f)) all_passed = .false.
      end do
    end do
    if (.not. u47_slab_validator()) all_passed = .false.
    call nestio_close()

    ! ---- the scheme-level tests need the zone machinery ----
    allocate(au(ib:ie,jb:je,kb:ke), av(ib:ie,jb:je,kb:ke), aw(ib:ie,jb:je,kb:ke))
    allocate(bu(ib:ie,jb:je,kb:ke), bv(ib:ie,jb:je,kb:ke), bw(ib:ie,jb:je,kb:ke))

    if (.not. u17_time_exact(1)) all_passed = .false.
    if (.not. u17_time_exact(2)) all_passed = .false.
    if (.not. u18_hermite_c1())  all_passed = .false.
    if (.not. u44_interp_linear(1)) all_passed = .false.
    if (.not. u44_interp_linear(2)) all_passed = .false.
    if (.not. u19_u21_buffer())  all_passed = .false.
    if (.not. u46_record_end())  all_passed = .false.

    deallocate(au, av, aw, bu, bv, bw)
    call nesting_finalize

    call nest_verdict('tests_nesting_io', all_passed)
    tests_nesting_io = nest_all_ranks(all_passed)

  contains

    !> U15: every stored value equals analytic_field at that variable's own
    !! stagger, for every time level, every face and every component.
    !! U16: this rank's hyperslab is bitwise identical to the same range of a
    !! full read, so gathering the buffers from any decomposition gives the
    !! same bits.
    logical function u15_u16_slab(c, f)
      integer, intent(in) :: c, f

      integer :: n1, n2, n3, base, ax, m, kk, d, it, ds, de, nh, igx, jgy
      real    :: x, y, z, ex, dmax, t
      real, allocatable :: full(:,:,:), part(:,:,:)
      logical :: lface_dim, ok16
      character(len=24) :: vname

      vname = cnam(c)//'_'//trim(fnam(f))

      if (f <= 2) then
        lface_dim = (c == 1)
        ax = 2
        n3 = jtot
        if (c == 2) n3 = jtot + 1
        base = 0
        if (f == 2) base = itot - nzone
      else
        lface_dim = (c == 2)
        ax = 1
        n3 = itot
        if (c == 1) n3 = itot + 1
        base = 0
        if (f == 4) base = jtot - nzone
      end if
      n1 = nzone
      if (lface_dim) n1 = nzone + 1
      n2 = ktot
      if (c == 3) n2 = ktot + 1

      allocate(full(n1,n2,n3))

      ds = min(max(zstart(ax), 1), n3)
      de = min(zend(ax) + 1, n3)
      if (de < ds) de = ds
      nh = de - ds + 1
      allocate(part(n1,n2,nh))

      dmax = 0.
      ok16 = .true.

      do it = 1, ntime
        t = nestio_hdr%time(it)

        call nestio_read(trim(vname), it, 1, n3, full, ierr)
        if (ierr /= 0) then
          call nest_report('U15 read '//trim(vname), .false.)
          deallocate(full, part)
          u15_u16_slab = .false.
          return
        end if

        do d = 1, n3
          do kk = 1, n2
            do m = 1, n1
              if (f <= 2) then
                igx = base + m
                jgy = d
              else
                jgy = base + m
                igx = d
              end if
              select case (c)
              case (1)
                x = xh(igx); y = yf(jgy); z = zf(kk)
              case (2)
                x = xf(igx); y = yh(jgy); z = zf(kk)
              case default
                x = xf(igx); y = yf(jgy); z = zh(kk)
              end select
              ex = nest_analytic(c, x, y, z, t)
              dmax = max(dmax, abs(full(m,kk,d) - ex))
            end do
          end do
        end do

        call nestio_read(trim(vname), it, ds, nh, part, ierr)
        if (ierr /= 0) then
          call nest_report('U16 hyperslab read '//trim(vname), .false.)
          deallocate(full, part)
          u15_u16_slab = .false.
          return
        end if
        if (any(part /= full(:,:,ds:de))) ok16 = .false.
      end do

      dmax = nest_maxall(dmax)
      u15_u16_slab = (dmax <= 1.e-13) .and. nest_all_ranks(ok16)

      if (myid == 0) write(*,'(a,a8,a,es12.4,a,l1)') '   ', trim(vname),    &
        ': max |file - analytic| = ', dmax, ', hyperslab bitwise = ', ok16
      call nest_report('U15/U16 '//trim(vname), u15_u16_slab)

      deallocate(full, part)
    end function u15_u16_slab

    !> U47 (review F5): the validator every slab read goes through. A clean
    !! slab passes; the same buffer poisoned with a NaN, with +Inf, and with
    !! the file's fill value is rejected each time. Every rank runs it, since
    !! the reads are per rank.
    logical function u47_slab_validator()
      use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf

      integer :: ierr, nclean, nnan, ninf, nfill
      real    :: keep
      real, allocatable :: buf(:,:,:)

      allocate(buf(nzone + 1, ktot, jtot))
      call nestio_read('u_west', 1, 1, jtot, buf, ierr)
      nclean = ierr                                   ! the read itself validates
      if (ierr == 0) nclean = nestio_check_values('u_west', 1, buf)

      keep = buf(2, 3, 4)
      buf(2, 3, 4) = ieee_value(keep, ieee_quiet_nan)
      nnan = nestio_check_values('u_west', 1, buf)
      buf(2, 3, 4) = ieee_value(keep, ieee_positive_inf)
      ninf = nestio_check_values('u_west', 1, buf)
      buf(2, 3, 4) = nestio_fill_value('u_west')
      nfill = nestio_check_values('u_west', 1, buf)
      buf(2, 3, 4) = keep

      u47_slab_validator = nest_all_ranks((nclean == 0) .and. (nnan /= 0) .and. &
                                          (ninf /= 0) .and. (nfill /= 0))
      if (myid == 0) write(*,'(a,4i4,a,es12.4)') '   validator status clean/NaN/Inf/fill = ', &
        nclean, nnan, ninf, nfill, '; file fill value = ', nestio_fill_value('u_west')
      call nest_report('U47 slab validator rejects NaN, Inf and fill values', u47_slab_validator)
      deallocate(buf)
    end function u47_slab_validator

    !> U17: the fixture is linear in t, so both interpolants must reproduce
    !! it exactly at any time.
    logical function u17_time_exact(interp)
      integer, intent(in) :: interp

      integer :: n
      real    :: t, dmax, err
      character(len=40) :: lbl

      write(lbl,'(a,i0,a)') 'U17 time interpolation (mode ', interp, ')'
      call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 0., 4., interp, 1, 1.e30, .false.)

      dmax = 0.
      do n = 1, 20
        t = 50.*real(n - 1)/19.
        call nest_target_at(t, au, av, aw)
        err = nest_target_error(t, au, av, aw)
        dmax = max(dmax, err)
      end do

      u17_time_exact = dmax <= 1.e-13
      if (myid == 0) write(*,'(a,es12.4)') '   max |target - analytic| over 20 times = ', dmax
      call nest_report(trim(lbl), u17_time_exact)
    end function u17_time_exact

    !> One-sided d(target)/dt jump at a parent node, for interpolation mode
    !! interp, maximised over all zone points and components.
    real function u18_jump(interp)
      integer, intent(in) :: interp

      real, parameter :: tc = 20., h = 1.e-3
      real    :: dmax
      real, allocatable :: du(:,:,:), dv(:,:,:), dw(:,:,:)

      allocate(du(ib:ie,jb:je,kb:ke), dv(ib:ie,jb:je,kb:ke), dw(ib:ie,jb:je,kb:ke))

      call nest_reinit('nesting_nonlinear.'//cexpnr//'.nc', 0., 4., interp, 1, 1.e30, .false.)

      call nest_target_at(tc - h, au, av, aw)
      call nest_target_at(tc,     bu, bv, bw)
      du = (bu - au)/h
      dv = (bv - av)/h
      dw = (bw - aw)/h

      call nest_target_at(tc + h, au, av, aw)
      du = (au - bu)/h - du
      dv = (av - bv)/h - dv
      dw = (aw - bw)/h - dw

      dmax = max(maxval(abs(du)), maxval(abs(dv)), maxval(abs(dw)))
      u18_jump = nest_maxall(dmax)

      deallocate(du, dv, dw)
    end function u18_jump

    !> U18: across a parent-interval crossing the Hermite target has a
    !! continuous time derivative and the linear one does not. The fixture
    !! for this test is deliberately NON-linear in time; a field linear in t
    !! is reproduced exactly by both schemes and so cannot separate them.
    logical function u18_hermite_c1()
      real :: jlin, jher

      jlin = u18_jump(1)
      jher = u18_jump(2)

      u18_hermite_c1 = (jlin > 1.e-4) .and. (jher <= 1.e-2*jlin)
      if (myid == 0) write(*,'(a,es12.4,a,es12.4)')                         &
        '   d(target)/dt jump at t = 20: linear ', jlin, ', Hermite ', jher
      call nest_report('U18 Hermite C1 across an interval crossing', u18_hermite_c1)
    end function u18_hermite_c1

    !> U44: the time interpolant must be LINEAR IN THE DATA.
    !!
    !! This is the property design section 3.1(2) rests on. The net boundary
    !! flux Phi is a linear functional of the boundary values, and the offline
    !! correction makes it zero at every stored level; so if -- and only if --
    !! the interpolated value is a fixed linear combination of the stored
    !! levels, with coefficients that depend on the times but NOT on the data,
    !! does Phi stay zero between levels. Superposition is exactly that
    !! statement, so test it directly:
    !!
    !!     H(alpha*a + beta*b) == alpha*H(a) + beta*H(b)
    !!
    !! An unlimited Hermite passes. A monotone (Fritsch-Carlson) limiter fails
    !! by O(1), which is how the original implementation of this branch broke:
    !! Phi reached 5.2e-5 at run time and divtot 1.7, and no other test in the
    !! matrix could see it -- U28 checks the linear mode's result rather than
    !! its linearity, and I3/I4/I5 all use time-constant boundary data.
    !!
    !! Deliberately uses NON-uniform level spacing and sign-changing data:
    !! a limiter is only active where the one-sided slopes disagree, so data
    !! that happens to be monotone would let it pass.
    logical function u44_interp_linear(mode)
      use nesting_scheme, only : nest_time_interp
      integer, intent(in) :: mode

      integer, parameter :: NTRY = 64
      real,    parameter :: h1 = 0.7, h2 = 1.9, h3 = 0.4
      real,    parameter :: alpha = 1.7, beta = -0.9

      integer :: n, it
      real    :: a(4), b(4), c(4), th, lhs, rhs, sc, worst

      worst = 0.
      do n = 1, NTRY
         ! Deterministic, spread over sign changes and magnitudes so the
         ! limiter's s1*s2 <= 0 branch is exercised.
         do it = 1, 4
            a(it) = sin(1.7*n + 2.3*it) * (1. + 0.5*cos(0.9*n))
            b(it) = cos(0.6*n - 1.1*it) * (1. + 0.5*sin(1.3*n))
         end do
         c = alpha*a + beta*b

         do it = 0, 10
            th  = 0.1*real(it)
            lhs = nest_time_interp(c(1), c(2), c(3), c(4), h1, h2, h3, th, mode)
            rhs = alpha*nest_time_interp(a(1), a(2), a(3), a(4), h1, h2, h3, th, mode) &
                + beta *nest_time_interp(b(1), b(2), b(3), b(4), h1, h2, h3, th, mode)
            sc  = max(1., abs(lhs), abs(rhs))
            worst = max(worst, abs(lhs - rhs)/sc)
         end do
      end do

      u44_interp_linear = (worst <= 1.e-12)
      if (myid == 0) write(*,'(a,i0,a,es12.4)')                             &
        '   nest_timeinterp = ', mode, ': worst relative superposition '//  &
        'error ', worst
      call nest_report('U44 time interpolant is linear in the data', &
                       u44_interp_linear)
    end function u44_interp_linear

    !> U19: stepping across several parent intervals gives the same target as
    !! a fresh initialisation at the same time (which reads every level
    !! eagerly). U21: the incremental roll path and the full-reload path,
    !! which is what a prefetch would bypass, agree bitwise. nesting has
    !! no separate prefetch switch; the two code paths in set_interval are
    !! the thing to compare.
    logical function u19_u21_buffer()
      real, parameter :: tq = 47.3
      real    :: t, nd1, nd2
      integer :: n

      ! eager: fresh init at tq reloads all NSLOT slots
      call nest_reinit('nesting_nonlinear.'//cexpnr//'.nc', tq, 4., 2, 1, 1.e30, .false.)
      call nest_target_now(au, av, aw)

      ! incremental: init at 0, walk forward in small steps (roll path)
      call nest_reinit('nesting_nonlinear.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e30, .false.)
      do n = 1, 20
        t = min(tq, 2.5*real(n))
        call nest_target_at(t, bu, bv, bw)
      end do
      call nest_target_at(tq, bu, bv, bw)
      nd1 = nest_target_ndiff(au, av, aw, bu, bv, bw)

      ! one jump of NSLOT intervals, which takes the full-reload branch
      call nest_reinit('nesting_nonlinear.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e30, .false.)
      call nest_target_at(tq, bu, bv, bw)
      nd2 = nest_target_ndiff(au, av, aw, bu, bv, bw)

      u19_u21_buffer = (nd1 == 0.) .and. (nd2 == 0.)
      if (myid == 0) write(*,'(a,i0,a,i0)') '   differing targets: rolled ', &
        nint(nd1), ', reloaded ', nint(nd2)
      call nest_report('U19/U21 buffer roll and full reload', u19_u21_buffer)
    end function u19_u21_buffer

    !> U46 (review F4), freeze half: with l_nest_endabort = .false. the target
    !! past the last stored level is the last level itself, bitwise, and the
    !! warning is issued exactly once however often the record end is crossed.
    logical function u46_record_end()
      real :: nd1, nd2
      integer :: nw

      call nest_reinit('nesting_nonlinear.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e30, .false.)
      call nest_target_at(50., au, av, aw)          ! exactly the last level
      call nest_target_at(60., bu, bv, bw)          ! past it: must freeze
      nd1 = nest_target_ndiff(au, av, aw, bu, bv, bw)
      call nest_target_at(75., bu, bv, bw)          ! and again
      nd2 = nest_target_ndiff(au, av, aw, bu, bv, bw)
      nw = nest_record_end_warnings()

      u46_record_end = (nd1 == 0.) .and. (nd2 == 0.) .and. (nw == 1)
      if (myid == 0) write(*,'(a,i0,a,i0,a,i0)') '   targets differing from the last level'// &
        ' at t = 60, 75: ', nint(nd1), ', ', nint(nd2), '; warnings issued = ', nw
      call nest_report('U46 past the record: frozen on the last level, warned once', &
                       u46_record_end)
    end function u46_record_end

    !> U46, abort half: with l_nest_endabort (the default) a run whose end time
    !! lies beyond the parent record must abort inside nesting_init. Reaching
    !! the line after nesting_init is the failure.
    logical function u46_end_aborts()
      lnesting         = .true.
      nest_tau         = 4.
      nest_fluxtol     = 1.e30
      l_nest_fluxassert = .false.
      l_nest_endabort   = .true.
      timee            = 0.
      if (myid == 0) write(*,'(a,es10.3,a)')                                   &
        ' U46: nesting_init must abort, the run (runtime = ', runtime,          &
        ' s) outlasts the parent record'
      call nesting_init
      call nest_report('U46 end of record (init did NOT abort)', .false.)
      call nest_verdict('tests_nesting_io', .false.)
      u46_end_aborts = .false.
    end function u46_end_aborts

    !> U22: a header field that disagrees with the run must abort with a
    !! message naming the field. One corrupted file per invocation.
    logical function u22_header()
      integer :: ie2

      if (myid == 0) write(*,'(a,a)') ' U22: nestio_validate must abort on ', trim(nestfile)

      call nestio_open(trim(nestfile), ie2)
      if (ie2 /= 0) then
        call nest_report('U22 open '//trim(nestfile), .false.)
        call nest_verdict('tests_nesting_io', .false.)
        u22_header = .false.
        return
      end if

      ! bad_stagger is now handled by the common path below: nestio_validate
      ! checks the per-variable stagger attribute (spec section 6), so a wrong
      ! tag must abort exactly like a wrong grid.

      call nestio_validate()

      call nest_report('U22 header validation ('//trim(nestfile)//                &
                       '): validate did NOT abort', .false.)
      call nest_verdict('tests_nesting_io', .false.)
      u22_header = .false.
    end function u22_header

  end function tests_nesting_io


  !> Fill an array with a deterministic pattern (assumed shape, so halos are
  !! filled too and an unintended write anywhere shows up as a difference).
  subroutine nest_fill(a, s)
    real, intent(out) :: a(:,:,:)
    real, intent(in)  :: s

    integer :: i, j, k

    do k = 1, size(a,3)
      do j = 1, size(a,2)
        do i = 1, size(a,1)
          a(i,j,k) = s*(0.017*real(i) - 0.011*real(j) + 0.0031*real(k) + 0.25)
        end do
      end do
    end do

  end subroutine nest_fill


  !> The mass-compatibility machinery: Phi against an analytically known
  !! value, its decomposition invariance, the fluid-face mask, a corrected
  !! input file, the assertion firing on an uncorrected one, and the
  !! linearity of Phi in time. Covers U23-U28.
  logical function tests_nesting_flux()
    use mpi
    use modglobal,  only : ib, ie, ih, jb, je, jh, kb, ke, kh, itot, jtot,  &
                           dx, dy, dzf, ibrank, ierank, jbrank, jerank,     &
                           cexpnr, timee
    use modfields,  only : initfields, IIu, IIv, IIw, rhobf, rhobh
    use modibm,     only : createmasks
    use nesting_scheme,   only : nest_flux_residual, nest_flux_split, nesting_bcpup, &
                             nesting_update_target, nestfile, lnesting,          &
                             nest_fluxtol, l_nest_fluxassert, nesting_init,       &
                             nesting_finalize
    use nesting_read, only : nestio_hdr, nestio_read

    implicit none

    real, parameter :: rk3c = 0.7

    logical :: all_passed, lmask
    real, allocatable :: pup(:,:,:), pvp(:,:,:), pwp(:,:,:)

    call nest_banner('tests_nesting_flux', 'BOUNDARY FLUX RESIDUAL (U23-U28, U35-U39, U48)')

    call initfields
    call createmasks
    call nest_set_solids(.false.)

    allocate(pup(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(pvp(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(pwp(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))

    ! U27 is an abort case and gets its own invocation, selected by nestfile.
    if (index(nestfile, 'assertfire') > 0) then
      tests_nesting_flux = u27_assert_fires()
      deallocate(pup, pvp, pwp)
      return
    end if

    all_passed = .true.

    lmask = .false.
    if (.not. u23_phi(lmask)) all_passed = .false.

    lmask = .true.
    call set_boundary_mask(.true.)
    if (.not. u23_phi(lmask)) all_passed = .false.
    call set_boundary_mask(.false.)

    if (.not. u26_corrected()) all_passed = .false.
    if (.not. u28_linear())    all_passed = .false.

    ! design section 10.6 item 5 -- the lid contribution to Phi
    if (.not. u35_lid_split())  all_passed = .false.
    if (.not. u36_closed_lid()) all_passed = .false.

    ! design section 10.6 item 3 -- the stored post-correction residual
    if (.not. u37_stored_residual()) all_passed = .false.
    if (.not. u38_schema1_file())    all_passed = .false.
    if (.not. u39_lying_file())      all_passed = .false.

    ! review 2026-09-06, F9 -- the top of the guard strip under a rigid lid
    if (.not. u48_guard_top_divergence()) all_passed = .false.

    deallocate(pup, pvp, pwp)
    call nesting_finalize

    call nest_verdict('tests_nesting_flux', all_passed)
    tests_nesting_flux = nest_all_ranks(all_passed)

  contains

    !> Imposed normal velocity on the six domain-boundary faces, as a
    !! function of GLOBAL indices. iface: 1 west, 2 east, 3 south, 4 north,
    !! 5 bottom, 6 top.
    real function face_val(iface, ga, gb)
      integer, intent(in) :: iface, ga, gb

      select case (iface)
      case (1)
        face_val =  0.31*sin(0.21*real(ga)) + 0.07*real(gb)
      case (2)
        face_val = -0.19*cos(0.13*real(ga)) + 0.05*real(gb)
      case (3)
        face_val =  0.23*sin(0.17*real(ga)) - 0.03*real(gb)
      case (4)
        face_val =  0.11*cos(0.29*real(ga)) + 0.09*real(gb)
      case (5)
        face_val =  0.013*real(ga) - 0.007*real(gb)
      case default
        face_val = -0.005*real(ga) + 0.011*real(gb)
      end select

    end function face_val

    !> Synthetic fluid/solid pattern on the boundary faces (U25), on global
    !! indices. .true. = fluid.
    logical function face_fluid(iface, ga, gb, lmasked)
      integer, intent(in) :: iface, ga, gb
      logical, intent(in) :: lmasked

      face_fluid = .true.
      if (.not. lmasked) return

      select case (iface)
      case (1)
        face_fluid = .not. (mod(ga,4) == 0 .and. gb <= 4)
      case (2)
        face_fluid = .not. (mod(ga,5) == 0)
      case (3)
        face_fluid = .not. (mod(ga,3) == 0 .and. gb >= 12)
      case (4)
        face_fluid = .not. (mod(ga,7) == 0)
      case (5)
        face_fluid = .not. (mod(ga + gb, 6) == 0)
      case default
        face_fluid = .true.
      end select

    end function face_fluid

    !> Apply (or clear) the synthetic boundary-face mask in IIu/IIv/IIw.
    subroutine set_boundary_mask(on)
      logical, intent(in) :: on

      integer :: i, j, k, ig, jg

      IIu = 1; IIv = 1; IIw = 1
      if (.not. on) return

      if (ibrank) then
        do k = kb, ke
          do j = jb, je
            jg = j + zstart(2) - 1
            if (.not. face_fluid(1, jg, k, .true.)) IIu(ib,j,k) = 0
          end do
        end do
      end if
      if (ierank) then
        do k = kb, ke
          do j = jb, je
            jg = j + zstart(2) - 1
            if (.not. face_fluid(2, jg, k, .true.)) IIu(ie+1,j,k) = 0
          end do
        end do
      end if
      if (jbrank) then
        do k = kb, ke
          do i = ib, ie
            ig = i + zstart(1) - 1
            if (.not. face_fluid(3, ig, k, .true.)) IIv(i,jb,k) = 0
          end do
        end do
      end if
      if (jerank) then
        do k = kb, ke
          do i = ib, ie
            ig = i + zstart(1) - 1
            if (.not. face_fluid(4, ig, k, .true.)) IIv(i,je+1,k) = 0
          end do
        end do
      end if
      do j = jb, je
        do i = ib, ie
          ig = i + zstart(1) - 1
          jg = j + zstart(2) - 1
          if (.not. face_fluid(5, ig, jg, .true.)) IIw(i,j,kb) = 0
        end do
      end do

    end subroutine set_boundary_mask

    !> Impose the six-face field of face_val on the predicted velocity.
    !! ltop selects whether the lid carries data or is closed (w* = 0), which is
    !! what a rigid lid does in bcpup.
    subroutine fill_boundary(ltop)
      logical, intent(in) :: ltop

      integer :: i, j, k, ig, jg

      ! interior values must not enter Phi
      call nest_fill(pup, 3.1)
      call nest_fill(pvp, -2.4)
      call nest_fill(pwp, 1.7)

      if (ibrank) then
        do k = kb, ke
          do j = jb - jh, je + jh
            jg = j + zstart(2) - 1
            pup(ib,j,k) = face_val(1, jg, k)/rk3c
          end do
        end do
      end if
      if (ierank) then
        do k = kb, ke
          do j = jb - jh, je + jh
            jg = j + zstart(2) - 1
            pup(ie+1,j,k) = face_val(2, jg, k)/rk3c
          end do
        end do
      end if
      if (jbrank) then
        do k = kb, ke
          do i = ib - ih, ie + ih
            ig = i + zstart(1) - 1
            pvp(i,jb,k) = face_val(3, ig, k)/rk3c
          end do
        end do
      end if
      if (jerank) then
        do k = kb, ke
          do i = ib - ih, ie + ih
            ig = i + zstart(1) - 1
            pvp(i,je+1,k) = face_val(4, ig, k)/rk3c
          end do
        end do
      end if
      do j = jb - jh, je + jh
        do i = ib - ih, ie + ih
          ig = i + zstart(1) - 1
          jg = j + zstart(2) - 1
          pwp(i,j,kb) = face_val(5, ig, jg)/rk3c
          if (ltop) then
            pwp(i,j,ke+1) = face_val(6, ig, jg)/rk3c
          else
            pwp(i,j,ke+1) = 0.
          end if
        end do
      end do

    end subroutine fill_boundary

    !> Reference Phi over global indices. iset: 1 all six faces, 2 the lid
    !! alone, 3 the five closed faces. All three are normalised by the SAME
    !! total fluid boundary area, as nest_flux_split is.
    real function ref_phi(iset, lmasked)
      integer, intent(in) :: iset
      logical, intent(in) :: lmasked

      integer :: ig, jg, k
      real    :: num, area, af

      num  = 0.
      area = 0.
      do k = kb, ke
        af = dy*dzf(k)
        do jg = 1, jtot
          if (face_fluid(1, jg, k, lmasked)) then
            if (iset /= 2) num = num - rhobf(k)*face_val(1, jg, k)*af
            area = area + af
          end if
          if (face_fluid(2, jg, k, lmasked)) then
            if (iset /= 2) num = num + rhobf(k)*face_val(2, jg, k)*af
            area = area + af
          end if
        end do
        af = dx*dzf(k)
        do ig = 1, itot
          if (face_fluid(3, ig, k, lmasked)) then
            if (iset /= 2) num = num - rhobf(k)*face_val(3, ig, k)*af
            area = area + af
          end if
          if (face_fluid(4, ig, k, lmasked)) then
            if (iset /= 2) num = num + rhobf(k)*face_val(4, ig, k)*af
            area = area + af
          end if
        end do
      end do
      af = dx*dy
      do jg = 1, jtot
        do ig = 1, itot
          if (face_fluid(5, ig, jg, lmasked)) then
            if (iset /= 2) num = num - rhobh(kb)*face_val(5, ig, jg)*af
            area = area + af
          end if
          if (face_fluid(6, ig, jg, lmasked)) then
            if (iset /= 3) num = num + rhobh(ke+1)*face_val(6, ig, jg)*af
            area = area + af
          end if
        end do
      end do

      ref_phi = num/area

    end function ref_phi

    !> U23/U24/U25: Phi for an imposed face field with an analytically known
    !! net flux. The reference is summed over GLOBAL indices, so agreeing
    !! with it on any layout is decomposition invariance.
    logical function u23_phi(lmasked)
      logical, intent(in) :: lmasked

      real    :: phi, ref, tol
      character(len=48) :: lbl

      if (lmasked) then
        lbl = 'U25 Phi over fluid faces only (masked)'
      else
        lbl = 'U23/U24 Phi against an analytic net flux'
      end if

      call fill_boundary(.true.)

      phi = nest_flux_residual(pup, pvp, pwp, rk3c)

      ! independent global reference
      ref = ref_phi(1, lmasked)

      tol = 1.e-13*max(abs(ref), 1.e-3)
      u23_phi = abs(phi - ref) <= tol

      if (myid == 0) then
        write(*,'(a,es24.16)') ' NESTFLUX phi      = ', phi
        write(*,'(a,es24.16)') ' NESTFLUX phi_ref  = ', ref
      end if
      call nest_report(trim(lbl), u23_phi)
    end function u23_phi

    !> U26: every stored level of a writer-corrected file is flux balanced
    !! (nesting_init checks all of them and aborts otherwise), and the faces
    !! nesting_bcpup imposes give Phi = 0 at run time as well.
    logical function u26_corrected()
      integer :: n
      real    :: t, phi, pmax

      call nest_reinit('nesting_corrected.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e-10, .true.)

      pmax = 0.
      do n = 1, 7
        t = 50.*real(n - 1)/6.
        timee = t
        call nesting_update_target
        pup = 0.; pvp = 0.; pwp = 0.
        call nesting_bcpup(pup, pvp, pwp, rk3c)
        phi = nest_flux_residual(pup, pvp, pwp, rk3c)
        pmax = max(pmax, abs(phi))
      end do

      ! A tenth of the production tolerance: bounding Phi at nest_fluxtol
      ! itself only re-checks the assertion nesting_bcpup already ran, so it
      ! could not fail on its own (review 2026-09-06, U26).
      u26_corrected = pmax <= 0.1*nest_fluxtol
      if (myid == 0) write(*,'(a,es12.4,a,es12.4)') '   max |Phi| over 7 times = ', pmax, &
        ', bound ', 0.1*nest_fluxtol
      call nest_report('U26 corrected input gives Phi = 0', u26_corrected)
    end function u26_corrected

    !> U27: an uncorrected file must trip the flux assertion. Reaching the
    !! line after nesting_init is the failure.
    logical function u27_assert_fires()
      lnesting         = .true.
      nest_fluxtol     = 1.e-10
      l_nest_fluxassert = .true.
      timee            = 0.
      if (myid == 0) write(*,'(a,a)')                                       &
        ' U27: nesting_init must abort on the uncorrected file ', trim(nestfile)

      call nesting_init

      call nest_report('U27 flux assertion (init did NOT abort)', .false.)
      call nest_verdict('tests_nesting_flux', .false.)
      u27_assert_fires = .false.
    end function u27_assert_fires


    !> U35: the lid split of design section 10.6 item 5. phi_all must still be
    !! the six-face Phi, phi_lid the top face alone, and the difference the five
    !! closed faces -- each against an independently summed global reference.
    !! This is what lets the flux assertion stay on under BCtopm_pressure, where
    !! the lid flux is a free response and not an imposed datum.
    logical function u35_lid_split()
      real :: phi_all, phi_lid, r_all, r_lid, r_closed, tol

      call fill_boundary(.true.)
      call nest_flux_split(pup, pvp, pwp, rk3c, phi_all, phi_lid)

      r_all    = ref_phi(1, .false.)
      r_lid    = ref_phi(2, .false.)
      r_closed = ref_phi(3, .false.)

      tol = 1.e-13*max(abs(r_all), abs(r_lid), 1.e-3)

      u35_lid_split = abs(phi_all - r_all) <= tol .and.                     &
                      abs(phi_lid - r_lid) <= tol .and.                     &
                      abs((phi_all - phi_lid) - r_closed) <= tol

      if (myid == 0) then
        write(*,'(a,2es22.14)') ' NESTFLUX phi_all, ref = ', phi_all, r_all
        write(*,'(a,2es22.14)') ' NESTFLUX phi_lid, ref = ', phi_lid, r_lid
        write(*,'(a,2es22.14)') ' NESTFLUX closed,  ref = ', phi_all - phi_lid, r_closed
      end if
      call nest_report('U35 Phi splits into lid and closed faces', u35_lid_split)
    end function u35_lid_split

    !> U36: with a rigid lid bcpup sets w* = 0 there, so the lid carries no flux
    !! at all and the asserted quantity is exactly the old six-face Phi. The
    !! split must therefore change nothing for design case A.
    logical function u36_closed_lid()
      real :: phi_all, phi_lid

      call fill_boundary(.false.)
      call nest_flux_split(pup, pvp, pwp, rk3c, phi_all, phi_lid)

      u36_closed_lid = (phi_lid == 0.) .and. (abs(phi_all - ref_phi(3, .false.)) <= 1.e-13)

      if (myid == 0) write(*,'(a,es12.4,a,es12.4)') '   phi_lid = ', phi_lid, &
        ', phi_all = ', phi_all
      call nest_report('U36 a closed lid contributes nothing to Phi', u36_closed_lid)
    end function u36_closed_lid

    !> U37: the schema 2 flux_residual is the residual of the data AS STORED.
    !! Recomputed here from the four boundary-normal slabs, read straight through
    !! nesting_read, which is exactly the quantity the cheap init-time check
    !! trusts (design section 10.6 item 3). Rank 0 reads the whole range, so the
    !! comparison does not depend on the decomposition.
    logical function u37_stored_residual()
      use modglobal, only : cexpnr, ktot

      integer :: it, kk, d, ierr, nz
      real    :: num, dmax, aref
      real, allocatable :: bw(:,:,:), be(:,:,:), bs(:,:,:), bn(:,:,:)
      logical :: ok

      call nest_reinit('nesting_corrected.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e-10, .true.)

      ok = nestio_hdr%has_flux_residual
      dmax = 0.
      aref = 0.

      if (ok .and. myid == 0) then
        nz = nestio_hdr%nzone
        allocate(bw(nz + 1, ktot, jtot), be(nz + 1, ktot, jtot))
        allocate(bs(nz + 1, ktot, itot), bn(nz + 1, ktot, itot))
        do it = 1, nestio_hdr%ntime
          call nestio_read('u_west',  it, 1, jtot, bw, ierr)
          call nestio_read('u_east',  it, 1, jtot, be, ierr)
          call nestio_read('v_south', it, 1, itot, bs, ierr)
          call nestio_read('v_north', it, 1, itot, bn, ierr)
          num = 0.
          do d = 1, jtot
            do kk = 1, ktot
              num = num + (be(nz + 1, kk, d) - bw(1, kk, d))*rhobf(kk)*dy*dzf(kk)
            end do
          end do
          do d = 1, itot
            do kk = 1, ktot
              num = num + (bn(nz + 1, kk, d) - bs(1, kk, d))*rhobf(kk)*dx*dzf(kk)
            end do
          end do
          dmax = max(dmax, abs(num - nestio_hdr%flux_residual(it)))
        end do
        deallocate(bw, be, bs, bn)

        ! the same slab data give the fluid lateral area the file advertises
        aref = 2.*real(jtot)*dy*sum(dzf(kb:ke)) + 2.*real(itot)*dx*sum(dzf(kb:ke))
        ok = ok .and. abs(aref - nestio_hdr%fluid_lateral_area) <= 1.e-12*aref
      end if

      if (myid == 0) then
        ok = ok .and. (dmax <= 1.e-12*max(1., aref))
        write(*,'(a,es12.4)') '   max |stored residual - recomputed| = ', dmax
        write(*,'(a,2es22.14)') '   fluid lateral area file/ref = ', &
          nestio_hdr%fluid_lateral_area, aref
      end if

      u37_stored_residual = nest_all_ranks(ok .or. myid /= 0)
      call nest_report('U37 stored residual matches the stored slabs', u37_stored_residual)
    end function u37_stored_residual

    !> U38: a schema 1 file has no stored residual and must still load and pass,
    !! by the full recompute, with a warning. Backwards compatibility of the file
    !! format is a hard requirement, so it gets its own subtest.
    logical function u38_schema1_file()
      use modglobal, only : cexpnr

      real :: phi

      call nest_reinit('nesting_v1.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e-10, .true.)

      pup = 0.; pvp = 0.; pwp = 0.
      call nesting_bcpup(pup, pvp, pwp, rk3c)
      phi = nest_flux_residual(pup, pvp, pwp, rk3c)

      u38_schema1_file = (nestio_hdr%schema == 1) .and.                     &
                         (.not. nestio_hdr%has_flux_residual) .and.         &
                         (abs(phi) <= 1.e-10)

      if (myid == 0) write(*,'(a,i0,a,l1,a,es12.4)') '   schema = ', nestio_hdr%schema, &
        ', has_flux_residual = ', nestio_hdr%has_flux_residual, ', Phi = ', phi
      call nest_report('U38 a schema 1 file still loads and is checked', u38_schema1_file)
    end function u38_schema1_file

    !> U39: the cheap check believes the writer. A file whose stored residual
    !! claims zero while its data do not is accepted at init -- and caught by the
    !! per-substep assertion in nesting_bcpup instead. The subtest pins that
    !! trade-off rather than leaving it implied; l_nest_fluxcheckall is what
    !! closes it, and its abort case is in the driver.
    logical function u39_lying_file()
      use modglobal, only : cexpnr

      real :: phi

      call nest_reinit('assertfire_lying.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e-10, .false.)

      pup = 0.; pvp = 0.; pwp = 0.
      call nesting_bcpup(pup, pvp, pwp, rk3c)
      phi = nest_flux_residual(pup, pvp, pwp, rk3c)

      u39_lying_file = abs(phi) > 1.e-10

      if (myid == 0) write(*,'(a,es12.4)') &
        '   run-time Phi of the file the cheap check accepted = ', phi
      call nest_report('U39 the run-time assertion backs up the cheap check', &
                       u39_lying_file)
    end function u39_lying_file

    !> U48 (review F9): the zone has no vertical taper, so in the guard strip
    !! w(ke) is parent data while the rigid lid holds w(ke+1) = 0. The review
    !! asked whether that is a permanent divergence source in the top layer.
    !! With a parent whose own lid is closed it is not: the imposed data are
    !! discretely solenoidal on the child grid with w = 0 at the lid, so the
    !! discrete divergence of the target in every guard-strip cell at k = ke,
    !! taking w(ke+1) = 0, is round-off. The fixture nesting_solenoidal is
    !! cut from such a field the way make_child_case cuts a parent dump.
    !! Cells whose five faces are all guard-strip points on this rank.
    logical function u48_guard_top_divergence()
      use modglobal, only : dxi, dyi, dzfi

      real, allocatable :: wu(:,:,:), wv(:,:,:), ww(:,:,:)
      real, allocatable :: tu(:,:,:), tv(:,:,:), tw(:,:,:)
      integer :: i, j, ncell
      real    :: div, dmax, gcell

      allocate(wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke), ww(ib:ie,jb:je,kb:ke))
      allocate(tu(ib:ie,jb:je,kb:ke), tv(ib:ie,jb:je,kb:ke), tw(ib:ie,jb:je,kb:ke))

      if (myid == 0) write(*,'(a)') '   U48 reads nesting_solenoidal.'//cexpnr//'.nc'// &
        ' (tests/integration/nesting/make_fixtures.py); a missing file aborts here'
      call nest_reinit('nesting_solenoidal.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e-10, .true.)
      call nest_probe_weight(wu, wv, ww)
      call nest_target_now(tu, tv, tw)

      dmax  = 0.
      ncell = 0
      do j = jb, je - 1
        do i = ib, ie - 1
          if (wu(i,j,ke) < 0.999 .or. wu(i+1,j,ke) < 0.999) cycle
          if (wv(i,j,ke) < 0.999 .or. wv(i,j+1,ke) < 0.999) cycle
          if (ww(i,j,ke) < 0.999) cycle
          div = (tu(i+1,j,ke) - tu(i,j,ke))*dxi + (tv(i,j+1,ke) - tv(i,j,ke))*dyi &
                + (0. - tw(i,j,ke))*dzfi(ke)
          dmax  = max(dmax, abs(div))
          ncell = ncell + 1
        end do
      end do
      dmax  = nest_maxall(dmax)
      gcell = nest_sumall(real(ncell))

      u48_guard_top_divergence = (dmax <= 1.e-12) .and. (gcell > 0.)
      if (myid == 0) write(*,'(a,i0,a,es12.4)') '   guard-strip cells at k = ke checked: ', &
        nint(gcell), ', max |div| with w(ke+1) = 0: ', dmax
      call nest_report('U48 guard strip top: divergence at round-off under the rigid lid', &
                       u48_guard_top_divergence)

      deallocate(wu, wv, ww, tu, tv, tw)
    end function u48_guard_top_divergence

    !> U28: Phi is a linear functional of the boundary data, so with a target
    !! that is linear in time Phi at the midpoint equals the mean of the
    !! endpoints. This is design section 3.1 item 2, checked in the code.
    logical function u28_linear()
      real :: p1, p2, pm, t1, t2

      call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e30, .false.)

      t1 = 5.
      t2 = 45.
      p1 = phi_at(t1)
      p2 = phi_at(t2)
      pm = phi_at(0.5*(t1 + t2))

      u28_linear = abs(pm - 0.5*(p1 + p2)) <= 1.e-12*max(abs(p1), abs(p2), 1.e-6)
      if (myid == 0) write(*,'(a,3es22.14)') '   Phi(t1), Phi(t2), Phi(tm) = ', p1, p2, pm
      call nest_report('U28 linearity of Phi in time', u28_linear)
    end function u28_linear

    real function phi_at(t)
      real, intent(in) :: t

      timee = t
      call nesting_update_target
      pup = 0.; pvp = 0.; pwp = 0.
      call nesting_bcpup(pup, pvp, pwp, rk3c)
      phi_at = nest_flux_residual(pup, pvp, pwp, rk3c)

    end function phi_at

  end function tests_nesting_flux


  !> The substep-implicit relaxation update of design section 1.2, on the
  !! production zone, and the imposed faces through a real projection.
  !! Covers U29-U34 and U45.
  logical function tests_nesting_update()
    use mpi
    use modglobal,  only : ib, ie, ih, jb, je, jh, kb, ke, kh, dt, rk3step, &
                           cexpnr, timee
    use modfields,  only : initfields, um, up, vm, vp, wm, wp
    use modibm,     only : createmasks
    use modpois,    only : initpois
    use nesting_scheme, only : nest_tau, l_nest_parentgeom, nesting_apply,       &
                           nesting_finalize, nest_injection

    implicit none

    logical :: all_passed
    real, allocatable :: wu(:,:,:), wv(:,:,:), ww(:,:,:)
    real, allocatable :: su(:,:,:), sv(:,:,:), sw(:,:,:)
    real, allocatable :: mu(:,:,:), mv(:,:,:), mw(:,:,:)

    call nest_banner('tests_nesting_update', 'RELAXATION UPDATE (U29-U34, U45, U49)')

    call initfields
    call createmasks
    call nest_set_solids(.false.)
    ! U45 runs the production Poisson solver; its setup is otherwise done by
    ! program.f90 after the runmode dispatch.
    call initpois

    allocate(wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke), ww(ib:ie,jb:je,kb:ke))
    allocate(su(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(sv(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(sw(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(mu(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(mv(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(mw(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))

    call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e30, .false.)
    call nest_probe_weight(wu, wv, ww)

    all_passed = .true.
    if (.not. u29_noop())        all_passed = .false.
    if (.not. u30_dirichlet(0.))     all_passed = .false.
    if (.not. u30_dirichlet(1.e-30)) all_passed = .false.
    if (.not. u31_linear())      all_passed = .false.
    if (.not. u32_fullstep())    all_passed = .false.
    if (.not. u33_stability())   all_passed = .false.
    if (.not. u34_solid())       all_passed = .false.
    if (.not. u49_injection())   all_passed = .false.
    if (.not. u45_solid_faces(.false.)) all_passed = .false.
    if (.not. u45_solid_faces(.true.))  all_passed = .false.

    deallocate(wu, wv, ww, su, sv, sw, mu, mv, mw)
    call nesting_finalize

    call nest_verdict('tests_nesting_update', all_passed)
    tests_nesting_update = nest_all_ranks(all_passed)

  contains

    !> Set up a deterministic (um, up) state and remember it.
    subroutine set_state(s)
      real, intent(in) :: s

      call nest_fill(um, s)
      call nest_fill(vm, 1.3*s)
      call nest_fill(wm, -0.7*s)
      call nest_fill(up, 0.5*s)
      call nest_fill(vp, -0.9*s)
      call nest_fill(wp, 1.1*s)
      mu = um(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh)
      mv = vm(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh)
      mw = wm(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh)
      su = up
      sv = vp
      sw = wp

    end subroutine set_state

    !> Count local points where up changed but the reference weight is zero,
    !! i.e. where nesting_apply was not entitled to touch anything.
    real function offzone_changes()
      integer :: i, j, k, ig, jg, n

      n = 0
      do k = kb, ke + kh
        do j = jb - jh, je + jh
          do i = ib - ih, ie + ih
            ig = i + zstart(1) - 1
            jg = j + zstart(2) - 1
            if (in_zone(1, i, j, k)) cycle
            if (up(i,j,k) /= su(i,j,k)) n = n + 1
          end do
        end do
      end do
      do k = kb, ke + kh
        do j = jb - jh, je + jh
          do i = ib - ih, ie + ih
            if (in_zone(2, i, j, k)) cycle
            if (vp(i,j,k) /= sv(i,j,k)) n = n + 1
          end do
        end do
      end do
      do k = kb, ke + kh
        do j = jb - jh, je + jh
          do i = ib - ih, ie + ih
            if (in_zone(3, i, j, k)) cycle
            if (wp(i,j,k) /= sw(i,j,k)) n = n + 1
          end do
        end do
      end do

      offzone_changes = nest_sumall(real(n))

    end function offzone_changes

    !> .true. when (ivar, i, j, k) is a point the probe found in the zone.
    logical function in_zone(ivar, i, j, k)
      integer, intent(in) :: ivar, i, j, k

      in_zone = .false.
      if (i < ib .or. i > ie) return
      if (j < jb .or. j > je) return
      if (k < kb .or. k > ke) return
      in_zone = (nest_pick(ivar, wu, wv, ww, i, j, k) > 0.)

    end function in_zone

    !> U29: W = 0 leaves up bitwise unchanged, halo planes included.
    logical function u29_noop()
      real :: n

      nest_tau = 4.
      dt       = 0.5
      rk3step  = 2
      timee    = 17.
      call nest_target_at(17., wu, wv, ww)   ! advance the buffer
      call nest_probe_weight(wu, wv, ww)
      nest_tau = 4.
      dt       = 0.5
      rk3step  = 2

      call set_state(1.)
      call nesting_apply
      n = offzone_changes()

      u29_noop = (n == 0.)
      if (myid == 0) write(*,'(a,i0)') '   off-zone points changed = ', nint(n)
      call nest_report('U29 no-op outside the zone', u29_noop)
    end function u29_noop

    !> U30: tau -> 0 (or W dt/tau -> infinity) gives q_new = target exactly.
    logical function u30_dirichlet(tau)
      real, intent(in) :: tau

      integer :: ivar, i, j, k
      real    :: rk3coef, x, y, z, tgt, qnew, dmax
      character(len=40) :: lbl

      write(lbl,'(a,es9.2,a)') 'U30 Dirichlet limit (tau = ', tau, ')'

      nest_tau = tau
      dt       = 0.5
      rk3step  = 2
      rk3coef  = dt/2.

      call set_state(1.)
      call nesting_apply

      dmax = 0.
      do ivar = 1, 3
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              if (.not. in_zone(ivar, i, j, k)) cycle
              call nest_ref_coord(ivar, i, j, k, x, y, z)
              tgt = nest_analytic(ivar, x, y, z, 17.)
              select case (ivar)
              case (1)
                qnew = mu(i,j,k) + rk3coef*up(i,j,k)
              case (2)
                qnew = mv(i,j,k) + rk3coef*vp(i,j,k)
              case default
                qnew = mw(i,j,k) + rk3coef*wp(i,j,k)
              end select
              dmax = max(dmax, abs(qnew - tgt))
            end do
          end do
        end do
      end do
      dmax = nest_maxall(dmax)

      u30_dirichlet = dmax <= 1.e-13
      if (myid == 0) write(*,'(a,es12.4)') '   max |q_new - target| = ', dmax
      call nest_report(trim(lbl), u30_dirichlet)
    end function u30_dirichlet

    !> U31: for W dt_s / tau <= 1e-4 the update agrees with the explicit
    !! linear forcing qp += (W/tau)(target - q*) to second order in that
    !! small parameter.
    logical function u31_linear()
      integer :: ivar, i, j, k
      real    :: rk3coef, x, y, z, tgt, qstar, w, eps, lin, got, err, bound, worst

      nest_tau = 1.e6
      dt       = 1.
      rk3step  = 2
      rk3coef  = dt/2.

      call set_state(1.)
      call nesting_apply

      worst = 0.
      do ivar = 1, 3
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              if (.not. in_zone(ivar, i, j, k)) cycle
              w = nest_pick(ivar, wu, wv, ww, i, j, k)
              call nest_ref_coord(ivar, i, j, k, x, y, z)
              tgt = nest_analytic(ivar, x, y, z, 17.)
              select case (ivar)
              case (1)
                qstar = mu(i,j,k) + rk3coef*su(i,j,k)
                lin   = su(i,j,k) + (w/nest_tau)*(tgt - qstar)
                got   = up(i,j,k)
              case (2)
                qstar = mv(i,j,k) + rk3coef*sv(i,j,k)
                lin   = sv(i,j,k) + (w/nest_tau)*(tgt - qstar)
                got   = vp(i,j,k)
              case default
                qstar = mw(i,j,k) + rk3coef*sw(i,j,k)
                lin   = sw(i,j,k) + (w/nest_tau)*(tgt - qstar)
                got   = wp(i,j,k)
              end select
              eps   = w*rk3coef/nest_tau
              err   = abs(got - lin)
              bound = abs(tgt - qstar)*eps*w/nest_tau + 1.e-14
              worst = max(worst, err/bound)
            end do
          end do
        end do
      end do
      worst = nest_maxall(worst)

      u31_linear = worst <= 1.
      if (myid == 0) write(*,'(a,es12.4)')                                  &
        '   max |update - linear form| / O(eps^2) bound = ', worst
      call nest_report('U31 linear limit', u31_linear)
    end function u31_linear

    !> U32: driving a point through all three RK3 substeps with N = 0 gives
    !! exactly target + (q^n - target) exp(-W dt / tau) -- the C10 property.
    logical function u32_fullstep()
      integer :: ivar, i, j, k, s
      real    :: rk3coef, x, y, z, tgt, w, dmax, qend, expect

      nest_tau = 4.
      dt       = 1.2

      call set_state(1.)
      up = 0.; vp = 0.; wp = 0.
      su = 0.; sv = 0.; sw = 0.

      dmax = 0.
      do s = 1, 3
        rk3step = s
        rk3coef = dt/(4. - real(s))
        up = 0.; vp = 0.; wp = 0.        ! tstep_integrate resets the tendencies
        call nesting_apply
        if (s < 3) cycle
        do ivar = 1, 3
          do k = kb, ke
            do j = jb, je
              do i = ib, ie
                if (.not. in_zone(ivar, i, j, k)) cycle
                w = nest_pick(ivar, wu, wv, ww, i, j, k)
                call nest_ref_coord(ivar, i, j, k, x, y, z)
                tgt = nest_analytic(ivar, x, y, z, 17.)
                select case (ivar)
                case (1)
                  qend   = mu(i,j,k) + rk3coef*up(i,j,k)
                  expect = tgt + (mu(i,j,k) - tgt)*exp(-w*dt/nest_tau)
                case (2)
                  qend   = mv(i,j,k) + rk3coef*vp(i,j,k)
                  expect = tgt + (mv(i,j,k) - tgt)*exp(-w*dt/nest_tau)
                case default
                  qend   = mw(i,j,k) + rk3coef*wp(i,j,k)
                  expect = tgt + (mw(i,j,k) - tgt)*exp(-w*dt/nest_tau)
                end select
                dmax = max(dmax, abs(qend - expect))
              end do
            end do
          end do
        end do
      end do
      dmax = nest_maxall(dmax)

      u32_fullstep = dmax <= 1.e-13
      if (myid == 0) write(*,'(a,es12.4)')                                  &
        '   max |q after 3 substeps - target - (q^n - target) exp(-W dt/tau)| = ', dmax
      call nest_report('U32 full-step composition', u32_fullstep)
    end function u32_fullstep

    !> U33: no overshoot, no sign change and no non-finite value for
    !! dt/tau between 1e-3 and 1e6.
    logical function u33_stability()
      integer :: n, ivar, i, j, k
      real    :: ratio, x, y, z, tgt, qnew, q0, nbad, ov, ovmax, sgmax, tolabs

      q0    = 0.3
      nbad  = 0.
      ovmax = 0.
      sgmax = 0.
      dt      = 1.
      rk3step = 3

      do n = 0, 18
        ratio    = 10.**(-3. + 0.5*real(n))
        nest_tau = dt/ratio

        um = q0; vm = q0; wm = q0
        up = 0.; vp = 0.; wp = 0.
        call nesting_apply

        do ivar = 1, 3
          do k = kb, ke
            do j = jb, je
              do i = ib, ie
                if (.not. in_zone(ivar, i, j, k)) cycle
                call nest_ref_coord(ivar, i, j, k, x, y, z)
                tgt = nest_analytic(ivar, x, y, z, 17.)
                select case (ivar)
                case (1)
                  qnew = q0 + dt*up(i,j,k)
                case (2)
                  qnew = q0 + dt*vp(i,j,k)
                case default
                  qnew = q0 + dt*wp(i,j,k)
                end select
                tolabs = 8.*epsilon(1.)*max(abs(q0), abs(tgt), abs(qnew))
                ov = abs(qnew - tgt) - abs(q0 - tgt)
                ovmax = max(ovmax, ov)
                if (.not. (abs(qnew) < huge(1.))) nbad = nbad + 1.
                if ((qnew - tgt)*(q0 - tgt) < 0.) then
                  sgmax = max(sgmax, abs(qnew - tgt))
                  if (abs(qnew - tgt) > tolabs) nbad = nbad + 1.
                end if
                if (ov > tolabs) nbad = nbad + 1.
              end do
            end do
          end do
        end do
      end do

      nbad  = nest_sumall(nbad)
      ovmax = nest_maxall(ovmax)
      sgmax = nest_maxall(sgmax)

      u33_stability = (nbad == 0.)
      if (myid == 0) write(*,'(a,es12.4,a,es12.4)')                         &
        '   worst overshoot = ', ovmax, ', worst wrong-sign residual = ', sgmax
      if (myid == 0) write(*,'(a,i0)')                                      &
        '   overshoot / sign-change / non-finite violations = ', nint(nbad)
      call nest_report('U33 stability over dt/tau in [1e-3, 1e6]', u33_stability)
    end function u33_stability

    !> U34: solid points are not touched by nesting_apply.
    logical function u34_solid()
      integer :: i, j, k, ig, jg, n
      real    :: gn

      call nest_set_solids(.true.)
      l_nest_parentgeom = .true.
      call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 17., 4., 2, 1, 1.e30, .false.)

      nest_tau = 4.
      dt       = 0.5
      rk3step  = 2
      call set_state(1.)
      call nesting_apply

      n = 0
      do k = kb, ke
        do j = jb, je
          do i = ib, ie
            ig = i + zstart(1) - 1
            jg = j + zstart(2) - 1
            if (.not. nest_ref_solid(ig, jg, k)) cycle
            if (up(i,j,k) /= su(i,j,k)) n = n + 1
            if (vp(i,j,k) /= sv(i,j,k)) n = n + 1
            if (wp(i,j,k) /= sw(i,j,k)) n = n + 1
          end do
        end do
      end do

      gn = nest_sumall(real(n))
      u34_solid = (gn == 0.)
      if (myid == 0) write(*,'(a,i0)') '   solid points changed = ', nint(gn)
      call nest_report('U34 solid points untouched', u34_solid)

      call nest_set_solids(.false.)
    end function u34_solid

    !> U49 (review F11): the energy-injection diagnostic is a volume integral.
    !! With tau = 0 (Dirichlet), um = 0 and dt_s = 1 the update puts q_new =
    !! target, dq = target at every zone point, so the accumulated injection
    !! must equal sum(target^2 dx dy dzf(k)) over the zone, split guard /
    !! ramp by the production weight -- computed here from the probed target
    !! and weight, cell by cell, on this rank. The production split is
    !! W >= 1 exactly; the probe recovers a guard weight to ~1e-16 while a
    !! ramp point near a corner can reach W = 1 - 1e-4 (the union of two
    !! face weights), so the threshold is 1 - 1e-8.
    logical function u49_injection()
      use modglobal, only : dx, dy, dzf

      real, allocatable :: tu(:,:,:), tv(:,:,:), tw(:,:,:)
      integer :: i, j, k
      real    :: eg, er, rg, rr, dv, worst, tol

      allocate(tu(ib:ie,jb:je,kb:ke), tv(ib:ie,jb:je,kb:ke), tw(ib:ie,jb:je,kb:ke))

      call nest_set_solids(.false.)
      call nest_reinit('nesting_analytic.'//cexpnr//'.nc', 17., 4., 2, 1, 1.e30, .false.)
      call nest_probe_weight(wu, wv, ww)
      call nest_target_now(tu, tv, tw)
      call nest_injection(eg, er, .true.)      ! discard what the probes accumulated

      rg = 0.; rr = 0.
      do k = kb, ke
        dv = dx*dy*dzf(k)
        do j = jb, je
          do i = ib, ie
            if (wu(i,j,k) > 0.) then
              if (wu(i,j,k) >= 1. - 1.e-8) then
                rg = rg + tu(i,j,k)**2*dv
              else
                rr = rr + tu(i,j,k)**2*dv
              end if
            end if
            if (wv(i,j,k) > 0.) then
              if (wv(i,j,k) >= 1. - 1.e-8) then
                rg = rg + tv(i,j,k)**2*dv
              else
                rr = rr + tv(i,j,k)**2*dv
              end if
            end if
            if (ww(i,j,k) > 0.) then
              if (ww(i,j,k) >= 1. - 1.e-8) then
                rg = rg + tw(i,j,k)**2*dv
              else
                rr = rr + tw(i,j,k)**2*dv
              end if
            end if
          end do
        end do
      end do

      nest_tau = 0.
      rk3step  = 0
      um = 0.; vm = 0.; wm = 0.
      up = 0.; vp = 0.; wp = 0.
      call nesting_apply
      call nest_injection(eg, er, .true.)

      tol   = 1.e-12*max(rg, rr, 1.e-30)
      worst = max(abs(eg - rg), abs(er - rr))
      worst = nest_maxall(worst)
      u49_injection = nest_all_ranks(worst <= tol) .and. (nest_sumall(rg) > 0.) .and. &
                      (nest_sumall(rr) > 0.)
      if (myid == 0) write(*,'(a,2es22.14)') '   injection guard/ramp (rank 0) = ', eg, er
      if (myid == 0) write(*,'(a,2es22.14)') '   reference sum(t^2 dV)         = ', rg, rr
      call nest_report('U49 energy injection is a volume integral (guard/ramp split)', &
                       u49_injection)

      nest_tau = 4.
      deallocate(tu, tv, tw)
    end function u49_injection

    !> U45 (review 2026-09-06 items F2 and F6): the imposed faces through the
    !! production projection, at the first RK3 substep.
    !!
    !! lbox = .true.: a 2-cell-deep box stands on the west boundary (global
    !! i = 1..2, j = 5..8, k = 3..6), and the parent file
    !! nesting_maskwest.<expnr>.nc was divergence corrected over the FLUID
    !! faces only while keeping non-zero data on the faces the child calls
    !! solid -- a parent that does not resolve the child's building, which
    !! l_nest_parentgeom = .true. permits. nesting_bcpup must impose nothing on
    !! those faces (F2): if it did, the flux they inject is invisible to the
    !! fluid-face assertion and the Poisson problem is incompatible, which
    !! shows up as a divergence of order |Phi_solid| A / V ~ 1e-4 here. With
    !! the mask the projected field is divergence free to round-off, box or
    !! no box. lbox = .false. is the control on the standard corrected file.
    !!
    !! F6: at rk3step = 1 the faces must ALREADY hold the target the
    !! projection used, in um and in u0, so that a subsequent nesting_boundary
    !! changes nothing on them. Before the fix um at the face was whatever the
    !! previous step's boundary call left (0 here), the divergence "of the
    !! integrated field as chkdiv sees it" carried the whole target jump, and
    !! boundary then removed it.
    logical function u45_solid_faces(lbox)
      use modglobal,  only : dx, dy, dzf, dxi, dyi, dzfi, ibrank, ierank, jbrank, jerank
      use modfields,  only : u0, v0, w0, IIu, IIv, IIw
      use modpois,    only : poisson, pup
      use nesting_scheme, only : nesting_boundary
      use decomp_2d,  only : exchange_halo_z

      logical, intent(in) :: lbox

      integer :: i, j, k, nmask, nbad, nmoved, nghost
      real    :: rk3coef, div, dmax, dtot, gmask, gbad, gmoved, gghost, ufac(3)
      real, allocatable :: fu(:,:,:), fv(:,:,:), fw(:,:,:)
      character(len=56) :: lbl

      if (lbox) then
        lbl = 'U45 box on the west face: masked, div at round-off'
        call nest_set_solid_box(1, 2, 5, 8, 3, 6)
        call nest_set_solids(.true.)
        l_nest_parentgeom = .true.
        if (myid == 0) write(*,'(a)') '   U45 reads nesting_maskwest.'//cexpnr//'.nc'// &
          ' (tests/integration/nesting/make_fixtures.py); a missing file aborts here'
        call nest_reinit('nesting_maskwest.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e-10, .true.)
      else
        lbl = 'U45 control (no box): div at round-off'
        call nest_set_solids(.false.)
        call nest_reinit('nesting_corrected.'//cexpnr//'.nc', 0., 4., 2, 1, 1.e-10, .true.)
      end if

      ! the state a first substep would project: rest everywhere, so that the
      ! faces are the only source of motion and um at the faces is NOT the
      ! target until nesting_bcpup makes it so
      dt      = 0.5
      rk3step = 1
      rk3coef = dt/3.
      um = 0.; vm = 0.; wm = 0.
      up = 0.; vp = 0.; wp = 0.
      u0 = 0.; v0 = 0.; w0 = 0.

      call poisson

      ! (a) F2: nothing imposed on the masked faces (west face only has them)
      nmask = 0; nbad = 0
      if (ibrank) then
        do k = kb, ke
          do j = jb, je
            if (IIu(ib,j,k) == 0) then
              nmask = nmask + 1
              if (pup(ib,j,k) /= 0. .or. um(ib,j,k) /= 0. .or. u0(ib,j,k) /= 0.) nbad = nbad + 1
            end if
          end do
        end do
      end if

      ! (b) the projected field, faces included, as tstep_integrate leaves it
      ! and chkdiv reads it: um + rk3coef*qp at every face of every cell
      allocate(fu(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
      allocate(fv(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
      allocate(fw(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
      fu = um(:,:,kb:ke+kh) + rk3coef*up
      fv = vm(:,:,kb:ke+kh) + rk3coef*vp
      fw = wm(:,:,kb:ke+kh) + rk3coef*wp
      ! processor halos, as halos() exchanges u0 after tstep_integrate; the
      ! decomposition is non-periodic under the nesting BCs, so the domain
      ! faces set by nesting_bcpup are left alone
      call exchange_halo_z(fu, opt_zlevel=(/ih,jh,0/))
      call exchange_halo_z(fv, opt_zlevel=(/ih,jh,0/))
      call exchange_halo_z(fw, opt_zlevel=(/ih,jh,0/))
      dmax = 0.; dtot = 0.
      do k = kb, ke
        do j = jb, je
          do i = ib, ie
            div = (fu(i+1,j,k) - fu(i,j,k))*dxi + (fv(i,j+1,k) - fv(i,j,k))*dyi + &
                  (fw(i,j,k+1) - fw(i,j,k))*dzfi(k)
            dmax = max(dmax, abs(div))
            dtot = dtot + div*dx*dy*dzf(k)
          end do
        end do
      end do
      dmax = nest_maxall(dmax)
      dtot = nest_sumall(dtot)

      ! (c) F6: emulate tstep_integrate on the faces, then let boundary run --
      ! it must find the imposed faces already holding the projected target
      u0 = um; v0 = vm; w0 = wm
      u0(:,:,kb:ke+kh) = fu; v0(:,:,kb:ke+kh) = fv; w0(:,:,kb:ke+kh) = fw
      ufac = 0.
      if (ibrank) ufac(1) = maxval(abs(u0(ib, jb:je, kb:ke)))
      if (jbrank) ufac(2) = maxval(abs(v0(ib:ie, jb, kb:ke)))
      call nesting_boundary
      nmoved = 0
      if (ibrank) nmoved = nmoved + count(u0(ib,   jb:je, kb:ke) /= fu(ib,   jb:je, kb:ke))
      if (ierank) nmoved = nmoved + count(u0(ie+1, jb:je, kb:ke) /= fu(ie+1, jb:je, kb:ke))
      if (jbrank) nmoved = nmoved + count(v0(ib:ie, jb,   kb:ke) /= fv(ib:ie, jb,   kb:ke))
      if (jerank) nmoved = nmoved + count(v0(ib:ie, je+1, kb:ke) /= fv(ib:ie, je+1, kb:ke))

      ! (d) F2 in nesting_boundary: the ghost values that serve a solid first
      ! interior point are zero, on every stagger
      nghost = 0
      if (ibrank) then
        do k = kb, ke
          do j = jb, je
            if (IIu(ib,j,k) == 0 .and. (u0(ib-1,j,k) /= 0. .or. um(ib-1,j,k) /= 0.)) nghost = nghost + 1
            if (IIv(ib,j,k) == 0 .and. (v0(ib-1,j,k) /= 0. .or. vm(ib-1,j,k) /= 0.)) nghost = nghost + 1
            if (IIw(ib,j,k) == 0 .and. (w0(ib-1,j,k) /= 0. .or. wm(ib-1,j,k) /= 0.)) nghost = nghost + 1
          end do
        end do
      end if

      gmask  = nest_sumall(real(nmask))
      gbad   = nest_sumall(real(nbad))
      gmoved = nest_sumall(real(nmoved))
      gghost = nest_sumall(real(nghost))
      ufac(1) = nest_maxall(max(ufac(1), ufac(2)))

      u45_solid_faces = (dmax <= 1.e-12) .and. (abs(dtot) <= 1.e-12) .and. &
                        (gbad == 0.) .and. (gmoved == 0.) .and. (gghost == 0.) .and. &
                        (ufac(1) > 1.e-3) .and. ((gmask > 0.) .eqv. lbox)

      if (myid == 0) then
        write(*,'(a,es12.4,a,es12.4)') '   projected field: divmax = ', dmax, ', divtot = ', dtot
        write(*,'(a,i0,a,i0,a)') '   masked west faces = ', nint(gmask), &
          ' (', nint(gbad), ' still carried a value)'
        write(*,'(a,i0,a,i0)') '   faces changed by boundary after the projection = ', &
          nint(gmoved), ', ghost values inside solids = ', nint(gghost)
        write(*,'(a,es12.4)') '   max |imposed face velocity| = ', ufac(1)
      end if
      call nest_report(trim(lbl), u45_solid_faces)

      deallocate(fu, fv, fw)
      call nest_set_solid_box(NSOL_DEF_I1, NSOL_DEF_I2, NSOL_DEF_J1, NSOL_DEF_J2, NSOL_DEF_K1, NSOL_DEF_K2)
      call nest_set_solids(.false.)
    end function u45_solid_faces

  end function tests_nesting_update

  !> Cold-start initialisation of the interior from the parent, design section
  !! 10.6 item 4. Covers U40-U43.
  !!
  !! The fixture nesting_initial.<expnr>.nc carries the analytic field of
  !! udprep.nesting.analytic_field as its full-domain block, written WITHOUT the
  !! divergence correction, so every value the reader is supposed to place can be
  !! predicted here exactly and a transposed, off-by-one or wrongly staggered
  !! read cannot pass. The abort cases (no block, wrong shape, wrong stagger) are
  !! separate invocations selected through the nestfile namelist entry, since
  !! they stop the process.
  logical function tests_nesting_init()
    use mpi
    use modglobal,  only : ib, ie, ih, jb, je, jh, kb, ke, kh, cexpnr,      &
                           timee, lwarmstart, ierank, jerank
    use modfields,  only : initfields, u0, um, v0, vm, w0, wm
    use modibm,     only : createmasks
    use nesting_scheme, only : lnesting, nestfile, nest_tau, nest_fluxtol,       &
                           l_nest_fluxassert, l_nest_initfromparent,           &
                           nesting_init, nesting_finalize

    implicit none

    real, parameter :: SENTINEL_U = 3.75, SENTINEL_V = -1.25, SENTINEL_W = 0.5

    logical :: all_passed, lwarm_save
    real, allocatable :: su(:,:,:), sv(:,:,:), sw(:,:,:)

    call nest_banner('tests_nesting_init', 'COLD-START INIT FROM THE PARENT (U40-U43)')

    call initfields
    call createmasks
    call nest_set_solids(.false.)

    ! The failure modes -- no block, wrong shape, wrong stagger -- stop the
    ! process, so the driver runs each of them as its own invocation and selects
    ! it by pointing nestfile somewhere other than the good fixture.
    if (index(nestfile, 'nesting_initial') == 0) then
      tests_nesting_init = u43_init_aborts()
      return
    end if

    allocate(su(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh))
    allocate(sv(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh))
    allocate(sw(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh))

    lwarm_save = lwarmstart
    all_passed = .true.

    if (.not. u40_fills_from_the_block()) all_passed = .false.
    if (.not. u41_off_leaves_the_fields()) all_passed = .false.
    if (.not. u42_warmstart_is_not_touched()) all_passed = .false.

    lwarmstart = lwarm_save
    deallocate(su, sv, sw)
    call nesting_finalize

    call nest_verdict('tests_nesting_init', all_passed)
    tests_nesting_init = nest_all_ranks(all_passed)

  contains

    !> Fill the velocity fields with a value nothing in the file can produce and
    !! remember them, so any point the reader does not write is recognisable.
    subroutine plant_sentinel()
      u0 = SENTINEL_U; um = SENTINEL_U
      v0 = SENTINEL_V; vm = SENTINEL_V
      w0 = SENTINEL_W; wm = SENTINEL_W
      su = u0; sv = v0; sw = w0
    end subroutine plant_sentinel

    !> Re-initialise nesting with the initial-condition switch in a given state.
    subroutine reinit(fname, lfrom, lwarm)
      character(len=*), intent(in) :: fname
      logical,          intent(in) :: lfrom, lwarm

      call nesting_finalize
      lnesting             = .true.
      nestfile             = fname
      nest_tau             = 4.
      nest_fluxtol         = 1.e30
      l_nest_fluxassert     = .false.
      l_nest_initfromparent = lfrom
      lwarmstart           = lwarm
      timee                = 0.
      call nesting_init
    end subroutine reinit

    !> Largest deviation of one component from the analytic field over the
    !! index range the reader is contractually required to fill, MPI-reduced.
    !! iu/ju/ku extend the local range by one where this rank owns the far face.
    real function block_error(ivar, q)
      integer, intent(in) :: ivar
      real,    intent(in) :: q(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh)

      integer :: i, j, k, iend, jend, kend
      real    :: x, y, z, d, dmax

      iend = ie
      jend = je
      kend = ke
      if (ivar == 1 .and. ierank) iend = ie + 1
      if (ivar == 2 .and. jerank) jend = je + 1
      if (ivar == 3) kend = ke + 1

      dmax = 0.
      do k = kb, kend
        do j = jb, jend
          do i = ib, iend
            call nest_ref_coord(ivar, i, j, k, x, y, z)
            d = abs(q(i,j,k) - nest_analytic(ivar, x, y, z, 0.))
            dmax = max(dmax, d)
          end do
        end do
      end do

      block_error = nest_maxall(dmax)

    end function block_error

    !> U43: nesting_init must stop on a file that cannot serve the switch --
    !! it has no block, or one at the wrong shape or the wrong stagger. Reaching
    !! the line after nesting_init is the failure.
    logical function u43_init_aborts()
      lnesting             = .true.
      nest_tau             = 4.
      nest_fluxtol         = 1.e30
      l_nest_fluxassert     = .false.
      l_nest_initfromparent = .true.
      lwarmstart           = .false.
      timee                = 0.
      if (myid == 0) write(*,'(a,a)')                                       &
        ' U43: nesting_init must abort on ', trim(nestfile)

      call nesting_init

      call nest_report('U43 cold-start init (init did NOT abort)', .false.)
      call nest_verdict('tests_nesting_init', .false.)
      u43_init_aborts = .false.
    end function u43_init_aborts

    !> U40: with l_nest_initfromparent the three components come back as the
    !! stored block, and the m-level copies are bitwise identical to the 0-level.
    logical function u40_fills_from_the_block()
      real :: du, dv, dw
      logical :: lm

      call plant_sentinel()
      call reinit('nesting_initial.'//cexpnr//'.nc', .true., .false.)

      du = block_error(1, u0)
      dv = block_error(2, v0)
      dw = block_error(3, w0)
      lm = nest_sumall(real(count(um /= u0) + count(vm /= v0) + count(wm /= w0))) == 0.

      u40_fills_from_the_block = (max(du, dv, dw) <= 1.e-14) .and. lm

      if (myid == 0) then
        write(*,'(a,3es12.4)') '   max |q - analytic| u/v/w = ', du, dv, dw
        if (.not. lm) write(*,'(a)') '   the m-level fields differ from the 0-level ones'
      end if
      call nest_report('U40 cold start filled from the parent block', &
                       u40_fills_from_the_block)
    end function u40_fills_from_the_block

    !> U41: with the switch off nothing is touched, bitwise. The same file is
    !! used, so this isolates the switch and not the file.
    logical function u41_off_leaves_the_fields()
      real :: n

      call plant_sentinel()
      call reinit('nesting_initial.'//cexpnr//'.nc', .false., .false.)

      n = nest_sumall(real(count(u0 /= su) + count(v0 /= sv) + count(w0 /= sw) + &
                           count(um /= su) + count(vm /= sv) + count(wm /= sw)))
      u41_off_leaves_the_fields = (n == 0.)
      if (myid == 0) write(*,'(a,i0)') '   points changed with the switch off = ', nint(n)
      call nest_report('U41 switch off leaves the fields bitwise unchanged', &
                       u41_off_leaves_the_fields)
    end function u41_off_leaves_the_fields

    !> U42: a warm start already holds a state consistent with the parent, and
    !! overwriting it would break restart parity (I6). The switch must be
    !! ignored, not honoured.
    logical function u42_warmstart_is_not_touched()
      real :: n

      call plant_sentinel()
      call reinit('nesting_initial.'//cexpnr//'.nc', .true., .true.)

      n = nest_sumall(real(count(u0 /= su) + count(v0 /= sv) + count(w0 /= sw) + &
                           count(um /= su) + count(vm /= sv) + count(wm /= sw)))
      u42_warmstart_is_not_touched = (n == 0.)
      if (myid == 0) write(*,'(a,i0)') '   points changed on a warm start = ', nint(n)
      call nest_report('U42 warm start is not overwritten', &
                       u42_warmstart_is_not_touched)
    end function u42_warmstart_is_not_touched

  end function tests_nesting_init

  !> U50 -- the Fortran prolongation reproduces the Python specification.
  !!
  !! Reads every `prolong_*.fix` fixture in the run directory, each written by
  !! `make_fixtures.py` from `udprep.nesting.conservative_interpolate`, and
  !! requires this code to reproduce its output. The Python is the
  !! specification (see nesting_prolong.f90's header): the point of the check
  !! is that moving the spatial interpolation into the solver -- which is what
  !! lets the file carry raw parent-grid bands instead of child-grid slabs,
  !! 16x smaller at r = 2 and 128x at r = 4 -- cannot silently change the
  !! numerics. Agreement is required to round-off; it is in fact bit exact for
  !! every fixture, across both reconstructions, all three components,
  !! refinement ratios 2 and 3, uniform and stretched vertical grids, and with
  !! and without a parent solid mask.
  logical function tests_nesting_prolong()
    use nesting_prolong, only : prolong_axis_map, build_tangential_map,        &
                                build_normal_map, prolong_band, prolong_free
    use modmpi, only : myid
    implicit none
    integer, parameter :: MAXFIX = 64
    character(len=256) :: names(MAXFIX), line
    integer :: nfix, i, u, ios, scheme, imask, isface(3), np(3), nc(3), ierr, nbad
    real, allocatable :: xh(:), yh(:), zh(:), xf(:), yf(:), zf(:)
    real, allocatable :: tx(:), ty(:), tz(:), f(:,:,:), ref(:,:,:), out(:,:,:)
    logical, allocatable :: mask(:,:,:)
    integer, allocatable :: mi(:)
    type(prolong_axis_map) :: mx, my, mz
    real :: emax, tol

    tests_nesting_prolong = .true.
    nbad = 0

    ! The fixture list is a file so that the set is the writer's business, not
    ! this routine's; an empty or missing list is a FAILURE, not a pass -- a
    ! test that silently checks nothing is worse than no test.
    open(newunit=u, file='prolong_fixtures.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
      if (myid == 0) write(*,'(a)') ' U50 FAIL: prolong_fixtures.txt not found;'// &
        ' run make_fixtures.py in this directory first'
      tests_nesting_prolong = .false.
      return
    end if
    nfix = 0
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      nfix = nfix + 1
      if (nfix > MAXFIX) then
        if (myid == 0) write(*,'(a,i0,a)') ' U50 FAIL: more than ', MAXFIX, &
          ' fixtures listed in prolong_fixtures.txt'
        close(u)
        tests_nesting_prolong = .false.
        return
      end if
      names(nfix) = adjustl(trim(line))
    end do
    close(u)
    if (nfix == 0) then
      if (myid == 0) write(*,'(a)') ' U50 FAIL: no fixtures listed'
      tests_nesting_prolong = .false.
      return
    end if

    do i = 1, nfix
      open(newunit=u, file=trim(names(i)), status='old', action='read', iostat=ios)
      if (ios /= 0) then
        if (myid == 0) write(*,'(a,a)') ' U50 FAIL: cannot open ', trim(names(i))
        nbad = nbad + 1
        cycle
      end if
      read(u,*) scheme, imask
      read(u,*) isface
      read(u,*) np
      read(u,*) nc
      call prolong_rd(u, xh); call prolong_rd(u, yh); call prolong_rd(u, zh)
      call prolong_rd(u, xf); call prolong_rd(u, yf); call prolong_rd(u, zf)
      call prolong_rd(u, tx); call prolong_rd(u, ty); call prolong_rd(u, tz)
      allocate(f(np(1),np(2),np(3)), ref(nc(1),nc(2),nc(3)), out(nc(1),nc(2),nc(3)))
      allocate(mask(np(1),np(2),np(3)), mi(np(1)*np(2)*np(3)))
      read(u,*) f
      read(u,*) mi
      mask = reshape(mi == 1, shape(mask))
      read(u,*) ref
      close(u)

      if (isface(1) == 1) then
        call build_normal_map(xh, tx, mx, ierr)
      else
        call build_tangential_map(xh, xf, tx, mx, ierr)
      end if
      if (isface(2) == 1) then
        call build_normal_map(yh, ty, my, ierr)
      else
        call build_tangential_map(yh, yf, ty, my, ierr)
      end if
      if (isface(3) == 1) then
        call build_normal_map(zh, tz, mz, ierr)
      else
        call build_tangential_map(zh, zf, tz, mz, ierr)
      end if

      call prolong_band(f, mx, my, mz, xf, yf, zf, scheme, mask, imask == 1, out, ierr)
      if (ierr /= 0) then
        if (myid == 0) write(*,'(a,a,a,i0)') ' U50 FAIL ', trim(names(i)), &
          ': prolong_band ierr = ', ierr
        nbad = nbad + 1
      else
        emax = maxval(abs(out - ref))
        tol = 1.e-11*max(maxval(abs(ref)), 1.)
        if (emax > tol) then
          if (myid == 0) write(*,'(a,a,a,es12.5,a,es12.5)') ' U50 FAIL ', &
            trim(names(i)), ': max error ', emax, ' exceeds ', tol
          nbad = nbad + 1
        else if (myid == 0) then
          write(*,'(a,a,a,es12.5)') ' U50 ', trim(names(i)), ' max error ', emax
        end if
      end if

      call prolong_free(mx); call prolong_free(my); call prolong_free(mz)
      deallocate(f, ref, out, mask, mi, xh, yh, zh, xf, yf, zf, tx, ty, tz)
    end do

    if (myid == 0) write(*,'(a,i0,a,i0,a)') ' U50 prolongation vs the Python'// &
      ' specification: ', nfix - nbad, ' of ', nfix, ' fixtures reproduced'
    if (nbad > 0) tests_nesting_prolong = .false.
    tests_nesting_prolong = nest_all_ranks(tests_nesting_prolong)
  end function tests_nesting_prolong

  subroutine prolong_rd(unit, a)
    integer, intent(in) :: unit
    real, allocatable, intent(out) :: a(:)
    integer :: n
    read(unit,*) n
    allocate(a(n))
    read(unit,*) a
  end subroutine prolong_rd
  !> Verify the vertical grid metrics after initglobal (TEST_ZGRID_METRICS).
  !!
  !! The solver reads only the cell centres zf from prof.inp and derives every
  !! other vertical metric (zh, dzf, dzh, their inverses and the kappa-scheme
  !! copies). The rest of the code relies on identities of that construction,
  !! most importantly that each centre is the midpoint of its own faces (which
  !! makes the plain 0.5 half-to-full-level averages exact on stretched grids)
  !! and that dzh is the mean of the adjacent dzf. This test asserts those
  !! identities for the grid actually loaded, so it validates uniform and
  !! stretched prof.inp files alike. On a stretched grid it also requires a
  !! Poisson configuration that solves the vertical direction by Gaussian
  !! elimination (ipoiss=0 with BCzp=1, or ipoiss=3); the other branches
  !! assume equidistant spacing in their vertical eigenvalues and are already
  !! rejected by initglobal before this test runs.
  logical function tests_zgrid_metrics()
    use modglobal, only : kb, ke, kh, zf, zh, dzf, dzh, dzfi, dzhi, dzfiq, &
                          dzfi5, dzhiq, dzf2, dzh2i, dzfc, dzfci, dzhci, &
                          delta, dxf, dy, ipoiss, POISS_FFT2D, POISS_FFT2D_2DECOMP, BCzp
    implicit none

    real :: tol, stretch
    integer :: k, i, nfail
    logical :: stretched

    nfail = 0
    tol = 1000.*epsilon(zh(kb))*max(1., zh(ke+1))

    call expect(abs(zh(kb)) <= tol, 'zh(kb) is 0')

    do k = kb, ke
      call expect(dzf(k) > 0., 'dzf positive')
      call expect(abs(dzf(k) - (zh(k+1) - zh(k))) <= tol, 'dzf = zh(k+1)-zh(k)')
      ! the midpoint identity: 0.5*(w(k)+w(k+1)) style averages depend on it
      call expect(abs(zf(k) - 0.5*(zh(k) + zh(k+1))) <= tol, 'zf is the midpoint of its faces')
      if (k > kb) call expect(zf(k) > zf(k-1), 'zf strictly increasing')
    end do

    call expect(abs(dzh(kb) - dzf(kb)) <= tol, 'dzh(kb) ghost convention')
    do k = kb + 1, ke
      call expect(abs(dzh(k) - (zf(k) - zf(k-1))) <= tol, 'dzh = zf(k)-zf(k-1)')
      call expect(abs(dzh(k) - 0.5*(dzf(k-1) + dzf(k))) <= tol, 'dzh is the mean of adjacent dzf')
    end do
    call expect(abs(dzf(kb-1) - dzf(kb)) <= tol, 'dzf bottom ghost convention')
    call expect(abs(dzf(ke+1) - dzf(ke)) <= tol, 'dzf top ghost convention')

    do k = kb, ke + kh
      call expect(abs(dzfi(k)*dzf(k) - 1.) <= tol, 'dzfi = 1/dzf')
      call expect(abs(dzhi(k)*dzh(k) - 1.) <= tol, 'dzhi = 1/dzh')
      call expect(abs(dzfiq(k) - 0.25*dzfi(k)) <= tol, 'dzfiq = dzfi/4')
      call expect(abs(dzhiq(k) - 0.25*dzhi(k)) <= tol, 'dzhiq = dzhi/4')
      call expect(abs(dzfi5(k) - 0.5*dzfi(k)) <= tol, 'dzfi5 = dzfi/2')
      call expect(abs(dzf2(k) - dzf(k)*dzf(k)) <= tol*dzf(k), 'dzf2 = dzf**2')
      call expect(abs(dzh2i(k) - dzhi(k)*dzhi(k)) <= tol*dzhi(k)*dzhi(k), 'dzh2i = dzhi**2')
    end do

    ! kappa-scheme copies exist only when a kappa advection scheme is selected
    if (allocated(dzfc)) then
      do k = kb, ke
        call expect(abs(dzfc(k) - dzf(k)) <= tol, 'dzfc matches dzf on the interior')
        call expect(abs(dzfci(k)*dzfc(k) - 1.) <= tol, 'dzfci = 1/dzfc')
        call expect(abs(dzhci(k) - dzhi(k)) <= tol*dzhi(k), 'dzhci matches dzhi on the interior')
      end do
    end if

    do k = kb, ke
      i = lbound(delta, 1)
      call expect(abs(delta(i,k) - (dxf(i)*dy*dzf(k))**(1./3.)) <= tol, &
                  'delta = (dxf*dy*dzf)**(1/3)')
    end do

    ! a stretched grid must only be combined with a Poisson solve that treats the
    ! vertical direction by Gaussian elimination; the FFT branches hard-code
    ! dzfi(1) in their vertical eigenvalues (modpois: "Assumes equidistant")
    stretch = maxval(dzf(kb:ke))/minval(dzf(kb:ke))
    stretched = stretch > 1. + 100.*epsilon(stretch)
    if (stretched) then
      call expect((ipoiss == POISS_FFT2D .and. BCzp == 1) .or. ipoiss == POISS_FFT2D_2DECOMP, &
                  'stretched grid requires ipoiss=0 with BCzp=1 or ipoiss=3 (vertical Gaussian elimination)')
    end if

    if (myid == 0) then
      write(*,'(A,ES10.2,A,L1)') 'zgrid metrics: max/min dzf = ', stretch, ', stretched = ', stretched
      if (nfail == 0) then
        write(*,*) 'PASS: all vertical grid metric checks passed'
      else
        write(*,'(A,I0,A)') 'FAIL: ', nfail, ' vertical grid metric checks failed'
      end if
    end if

    tests_zgrid_metrics = (nfail == 0)

  contains

    subroutine expect(condition, label)
      logical, intent(in) :: condition
      character(*), intent(in) :: label
      if (.not. condition) then
        nfail = nfail + 1
        if (myid == 0) write(*,'(A,A,A,I0)') 'FAIL zgrid metric: ', label, ' at k=', k
      end if
    end subroutine expect

  end function tests_zgrid_metrics

  !> Prepare for the input round-trip test (TEST_ROUNDTRIP).  Unlike the other
  !! test runmodes, this one is dispatched directly after initrunparams, so it
  !! sets up its own decomposition and finalizes MPI itself in exit_tests.
  subroutine init_tests
    use mpi
    use modmpi,     only : nprocx, nprocy
    use modstartup, only : init2decomp
    implicit none

    integer :: ierr, myid

    call MPI_COMM_RANK(MPI_COMM_WORLD, myid, ierr)

    if (nprocx * nprocy > 32) then
      if (myid == 0) then
        write(*,*) 'ERROR: input round-trip test refuses to run with more than 32 MPI ranks.'
        write(*,*) 'Requested nprocx*nprocy =', nprocx * nprocy
      end if
      call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    end if

    call init2decomp

  end subroutine init_tests

  subroutine exit_tests
    use mpi
    implicit none

    integer :: ierr

    call decomp_2d_finalize
    call MPI_FINALIZE(ierr)
  end subroutine exit_tests

  !> Input round-trip test: the last rank writes the interpreted namelist
  !! state so it can be compared against the input namelists with f90nml.
  subroutine tests_roundtrip
    use mpi
    use modmpi,         only : nprocx, nprocy
    use readnamelists, only : writenamelists
    implicit none

    integer :: ierr, nprocs, myid, last_proc

    call MPI_COMM_RANK(MPI_COMM_WORLD, myid, ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, nprocs, ierr)
    last_proc = nprocs - 1

    if (myid == 0) then
      write(*,*) '========================================='
      write(*,*) 'INPUT ROUND-TRIP TEST'
      write(*,*) '========================================='
      write(*,*) 'Total processes:', nprocs
      write(*,*) 'Requested nprocx*nprocy:', nprocx * nprocy
      write(*,*) 'Last process ID:', last_proc
      write(*,*) '========================================='
    end if

    call MPI_BARRIER(MPI_COMM_WORLD, ierr)

    if (myid == last_proc) then
      write(*,*) '  Last process (', myid, ') received ALL INPUT VALUES:'
      call writenamelists
    end if

  end subroutine tests_roundtrip

  !> Validate the SGS fluxes written by the statistics output (out_stats.f90).
  !! Uses the stretched-grid case 300 (libm = .false.) so that the vertical
  !! metric factors are genuinely non-uniform and dzf/dzh confusion is visible.
  !!
  !! All prescribed fields are pure functions of the GLOBAL coordinates, so the
  !! halos can be filled analytically and the test needs no halo exchange and is
  !! decomposition-invariant.
  !!
  !! Three independent assertions:
  !!   (a) manufactured solution: u = a*z^2, w = b*x, thl = c*z^2 with constant
  !!       ekm/ekh must reproduce -nu*(2*a*z + b) and -kappa*2*c*z, both exactly
  !!       in the discrete sense and to within the expected O(dz) truncation
  !!       error of the analytic profile;
  !!   (b) consistency with the solver: the vertical divergence of the SGS
  !!       fluxes must reproduce the tendency diffu/diffw/diffc add to
  !!       up/wp/thlp, to machine precision. This is what pins wsgs to a stress
  !!       (m^2/s^2) rather than a tendency (m/s^2);
  !!   (c) sign regression: for a monotone shear the SGS momentum flux must be
  !!       negative (down-gradient), guarding the sign convention.
  logical function tests_sgs_statistics()
    use modglobal,    only : ib, ie, ih, jb, je, jh, kb, ke, kh, runmode, &
                             dx, dzf, dzfi, dzh, dzhi, zf, zh
    use modfields,    only : initfields, um, vm, wm, thlm, u0, v0, w0, thl0, up, wp, thlp
    use modsubgrid,   only : initsubgrid, diffc, diffu, diffw, ekh, ekm
    use modboundary,  only : initboundary
    use modibm,       only : initibm, createmasks
    use stats,        only : stats_sgs_fluxes
    use initfac,      only : readfacetfiles
    use decomp_2d,    only : zstart

    implicit none

    real, parameter :: acoef = 0.37   ! u   = acoef*z^2
    real, parameter :: bcoef = 0.21   ! w   = bcoef*x + dcoef*z
    real, parameter :: ccoef = 0.53   ! thl = ccoef*z^2
    real, parameter :: dcoef = 0.43
    real, parameter :: nuconst = 0.17 ! constant ekm for the manufactured solution
    real, parameter :: kaconst = 0.29 ! constant ekh for the manufactured solution

    real, allocatable :: usgs(:,:,:), vsgs(:,:,:), wsgs(:,:,:)
    real, allocatable :: thlsgs(:,:,:), qtsgs(:,:,:)
    real, allocatable :: zc(:), zw(:), got(:,:,:), exp(:,:,:)
    logical :: all_passed
    real    :: trunc_tol, scale
    integer :: i, j, k, gi

    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_sgs_statistics: SGS STATISTICS TEST'
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'Using stretched-grid case 300 to validate the out_stats SGS fluxes'
    end if

    call initfields
    call initboundary
    call initsubgrid
    call readfacetfiles
    call initibm
    call createmasks

    ! the statistics hold the SGS fluxes on the interior cells only
    allocate(usgs  (ib:ie,jb:je,kb:ke+kh))
    allocate(vsgs  (ib:ie,jb:je,kb:ke+kh))
    allocate(wsgs  (ib:ie,jb:je,kb:ke+kh))
    allocate(thlsgs(ib:ie,jb:je,kb:ke+kh))
    allocate(qtsgs (ib:ie,jb:je,kb:ke+kh))
    allocate(got(ib:ie,jb:je,kb:ke+kh), exp(ib:ie,jb:je,kb:ke+kh))

    ! Cell-centre heights, extended one level below the surface by mirroring
    ! (zh(kb) = 0), which is the level the kb stencils actually reach into.
    allocate(zc(kb-kh:ke+kh), zw(kb-kh:ke+kh))
    do k = kb, ke+kh
      zc(k) = zf(k)
      zw(k) = zh(k)
    end do
    zc(kb-kh) = zf(kb) - dzh(kb)
    zw(kb-kh) = zh(kb) - dzf(kb)

    all_passed = .true.

    !----------------------------------------------------------------------
    ! (a) Manufactured solution on the stretched grid
    !----------------------------------------------------------------------
    ekm = nuconst
    ekh = kaconst

    do k = kb-kh, ke+kh
      do j = jb-jh, je+jh
        do i = ib-ih, ie+ih
          gi = zstart(1) + i - 1
          um(i,j,k)   = acoef * zc(k)**2
          vm(i,j,k)   = 0.
          wm(i,j,k)   = bcoef * (real(gi) - 0.5) * dx + dcoef * zw(k)
          thlm(i,j,k) = ccoef * zc(k)**2
        end do
      end do
    end do

    call stats_sgs_fluxes(usgs,vsgs,wsgs,thlsgs,qtsgs)

    ! (a1) exact discrete identity: the second-order stencils are exact for a
    !      quadratic in z and a linear in x, so no truncation error enters here.
    do k = kb, ke+kh
      got(:,:,k) = usgs(ib:ie,jb:je,k)
      exp(:,:,k) = -nuconst * (acoef*(zc(k) + zc(k-1)) + bcoef)
    end do
    if (.not. compare_real_3d('usgs discrete', got, exp, 1.e-10)) all_passed = .false.

    do k = kb, ke+kh
      got(:,:,k) = thlsgs(ib:ie,jb:je,k)
      exp(:,:,k) = -kaconst * ccoef * (zc(k) + zc(k-1))
    end do
    if (.not. compare_real_3d('thlsgs discrete', got, exp, 1.e-10)) all_passed = .false.

    ! wsgs is the normal stress tau_33 = -2*K_m*dw/dz at the CELL CENTRE, so with
    ! dw/dz = dcoef it is exactly -2*nu*dcoef everywhere. If wsgs were the
    ! vertical part of the diffw tendency instead (units m/s^2, not m^2/s^2) this
    ! would be identically zero for a linear w and the check would fail.
    do k = kb, ke
      got(:,:,k) = wsgs(ib:ie,jb:je,k)
      exp(:,:,k) = -2. * nuconst * dcoef
    end do
    got(:,:,ke+kh) = 0.; exp(:,:,ke+kh) = 0.
    if (.not. compare_real_3d('wsgs discrete', got, exp, 1.e-10)) all_passed = .false.

    ! (a2) second-order consistency with the analytic flux at the w-levels.
    !      The stretched grid gives zf(k)+zf(k-1) - 2*zh(k) = (dzf(k)-dzf(k-1))/2,
    !      so anything worse than that bound (a dzf/dzh swap, a missing factor,
    !      a sign error) is caught here.
    trunc_tol = 0.
    do k = kb+1, ke+kh
      trunc_tol = max(trunc_tol, abs(dzf(k) - dzf(k-1)))
    end do
    trunc_tol = 0.5 * trunc_tol

    do k = kb, ke+kh
      got(:,:,k) = usgs(ib:ie,jb:je,k)
      exp(:,:,k) = -nuconst * (2.*acoef*zh(k) + bcoef)
    end do
    if (.not. compare_real_3d('usgs vs analytic', got, exp, &
                              1.05*nuconst*acoef*trunc_tol + 1.e-10)) all_passed = .false.

    do k = kb, ke+kh
      got(:,:,k) = thlsgs(ib:ie,jb:je,k)
      exp(:,:,k) = -kaconst * 2.*ccoef * zh(k)
    end do
    if (.not. compare_real_3d('thlsgs vs analytic', got, exp, &
                              1.05*kaconst*ccoef*trunc_tol + 1.e-10)) all_passed = .false.

    !----------------------------------------------------------------------
    ! (c) Sign regression: monotone positive shear must give a negative
    !     (down-gradient) SGS momentum flux. One-line guard on the convention.
    !----------------------------------------------------------------------
    if (maxval(usgs(ib:ie,jb:je,kb+1:ke)) >= 0.) then
      if (myid == 0) write(*,'(A,1X,A,1X,ES12.4)') 'FAIL', 'usgs sign', &
           maxval(usgs(ib:ie,jb:je,kb+1:ke))
      all_passed = .false.
    end if
    if (maxval(thlsgs(ib:ie,jb:je,kb+1:ke)) >= 0.) then
      if (myid == 0) write(*,'(A,1X,A,1X,ES12.4)') 'FAIL', 'thlsgs sign', &
           maxval(thlsgs(ib:ie,jb:je,kb+1:ke))
      all_passed = .false.
    end if

    !----------------------------------------------------------------------
    ! (b) Consistency with the solver's diffusion terms.
    !     u, v and thl vary in z only and w varies in x only, so the x- and
    !     y-terms of diffu/diffc vanish identically and what is left is exactly
    !     minus the vertical divergence of the SGS fluxes.
    !----------------------------------------------------------------------
    do k = kb-kh, ke+kh
      do j = jb-jh, je+jh
        do i = ib-ih, ie+ih
          gi = zstart(1) + i - 1
          ekm(i,j,k)  = 0.5 + 0.4*sin(1.7*real(gi) + 0.9*real(j) + 0.31*real(k))
          ekh(i,j,k)  = 0.6 + 0.3*cos(0.7*real(gi) - 1.1*real(j) + 0.53*real(k))
          um(i,j,k)   = sin(0.41*real(k)) + 0.3*cos(0.17*real(k))
          vm(i,j,k)   = cos(0.23*real(k)) - 0.2*sin(0.61*real(k))
          wm(i,j,k)   = 0.7*sin(0.29*(real(gi) - 0.5)*dx)
          thlm(i,j,k) = 288. + sin(0.37*real(k)) + 0.4*cos(0.13*real(k))
        end do
      end do
    end do
    u0   = um
    v0   = vm
    w0   = wm
    thl0 = thlm

    call stats_sgs_fluxes(usgs,vsgs,wsgs,thlsgs,qtsgs)

    up   = 0.
    thlp = 0.
    call diffu(up)
    call diffc(ih,jh,kh,thl0,thlp)

    do k = kb, ke
      got(:,:,k) = up(ib:ie,jb:je,k)
      exp(:,:,k) = -(usgs(ib:ie,jb:je,k+1) - usgs(ib:ie,jb:je,k)) * dzfi(k)
    end do
    got(:,:,ke+kh) = 0.; exp(:,:,ke+kh) = 0.
    scale = max(maxval(abs(exp)), 1.)
    if (.not. compare_real_3d('diffu vs div(usgs)', got, exp, 1.e-10*scale)) all_passed = .false.

    do k = kb, ke
      got(:,:,k) = thlp(ib:ie,jb:je,k)
      exp(:,:,k) = -(thlsgs(ib:ie,jb:je,k+1) - thlsgs(ib:ie,jb:je,k)) * dzfi(k)
    end do
    got(:,:,ke+kh) = 0.; exp(:,:,ke+kh) = 0.
    scale = max(maxval(abs(exp)), 1.)
    if (.not. compare_real_3d('diffc vs div(thlsgs)', got, exp, 1.e-10*scale)) all_passed = .false.

    ! Same idea for the normal stress: with u = v = 0 and w a function of z only,
    ! the horizontal terms of diffw vanish and what is left is exactly minus the
    ! vertical divergence of wsgs. This is the check that pins wsgs to a flux
    ! (m^2/s^2) rather than a tendency (m/s^2).
    do k = kb-kh, ke+kh
      do j = jb-jh, je+jh
        do i = ib-ih, ie+ih
          um(i,j,k) = 0.
          vm(i,j,k) = 0.
          wm(i,j,k) = sin(0.33*real(k)) + 0.5*cos(0.19*real(k))
        end do
      end do
    end do
    u0 = um
    v0 = vm
    w0 = wm

    call stats_sgs_fluxes(usgs,vsgs,wsgs,thlsgs,qtsgs)

    wp = 0.
    call diffw(wp)

    got = 0.; exp = 0.
    do k = kb+1, ke
      got(:,:,k) = wp(ib:ie,jb:je,k)
      exp(:,:,k) = -(wsgs(ib:ie,jb:je,k) - wsgs(ib:ie,jb:je,k-1)) * dzhi(k)
    end do
    scale = max(maxval(abs(exp)), 1.)
    if (.not. compare_real_3d('diffw vs div(wsgs)', got, exp, 1.e-10*scale)) all_passed = .false.

    deallocate(usgs, vsgs, wsgs, thlsgs, qtsgs, got, exp, zc, zw)

    if (all_passed .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'ALL TESTS PASSED: tests_sgs_statistics'
      write(*, '(A)') '================================================'
    else if ((.not. all_passed) .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'TESTS FAILED: tests_sgs_statistics'
      write(*, '(A)') '================================================'
    end if

    tests_sgs_statistics = all_passed

  end function tests_sgs_statistics

  !> Shared comparators. Report the largest absolute deviation and where it is.
  logical function compare_real_1d(label, got, exp, tol)
    implicit none
    character(len=*), intent(in) :: label
    real, intent(in) :: got(:), exp(:)
    real, intent(in) :: tol
    real :: max_abs
    integer :: imax(1)

    max_abs = maxval(abs(got - exp))
    compare_real_1d = max_abs <= tol
    if ((.not. compare_real_1d) .and. myid == 0) then
      imax = maxloc(abs(got - exp))
      write(*,'(A,1X,A,1X,ES12.4,1X,A,I0,1X,A,ES12.4,1X,A,ES12.4)') &
           'FAIL', trim(label), max_abs, 'idx', imax(1), 'got', got(imax(1)), 'exp', exp(imax(1))
    end if
  end function compare_real_1d

  logical function compare_real_2d(label, got, exp, tol)
    implicit none
    character(len=*), intent(in) :: label
    real, intent(in) :: got(:,:), exp(:,:)
    real, intent(in) :: tol
    real :: max_abs
    integer :: imax(2)

    max_abs = maxval(abs(got - exp))
    compare_real_2d = max_abs <= tol
    if ((.not. compare_real_2d) .and. myid == 0) then
      imax = maxloc(abs(got - exp))
      write(*,'(A,1X,A,1X,ES12.4,1X,A,I0,A,I0,1X,A,ES12.4,1X,A,ES12.4)') &
           'FAIL', trim(label), max_abs, 'idx', imax(1), ',', imax(2), 'got', got(imax(1),imax(2)), 'exp', exp(imax(1),imax(2))
    end if
  end function compare_real_2d

  logical function compare_real_2d_jk(label, got, exp, tol)
    implicit none
    character(len=*), intent(in) :: label
    real, intent(in) :: got(:,:), exp(:,:)
    real, intent(in) :: tol
    real :: max_abs
    integer :: imax(2)

    max_abs = maxval(abs(got - exp))
    compare_real_2d_jk = max_abs <= tol
    if ((.not. compare_real_2d_jk) .and. myid == 0) then
      imax = maxloc(abs(got - exp))
      write(*,'(A,1X,A,1X,ES12.4,1X,A,I0,A,I0,1X,A,ES12.4,1X,A,ES12.4)') &
           'FAIL', trim(label), max_abs, 'idx', imax(1), ',', imax(2), 'got', got(imax(1),imax(2)), 'exp', exp(imax(1),imax(2))
    end if
  end function compare_real_2d_jk

  logical function compare_real_3d(label, got, exp, tol)
    implicit none
    character(len=*), intent(in) :: label
    real, intent(in) :: got(:,:,:), exp(:,:,:)
    real, intent(in) :: tol
    real :: max_abs
    integer :: imax(3)

    max_abs = maxval(abs(got - exp))
    compare_real_3d = max_abs <= tol
    if ((.not. compare_real_3d) .and. myid == 0) then
      imax = maxloc(abs(got - exp))
      write(*,'(A,1X,A,1X,ES12.4,1X,A,I0,A,I0,A,I0,1X,A,ES12.4,1X,A,ES12.4,1X,A,ES12.4)') &
           'FAIL', trim(label), max_abs, 'idx', imax(1), ',', imax(2), ',', imax(3), &
           'got', got(imax(1),imax(2),imax(3)), 'exp', exp(imax(1),imax(2),imax(3)), 'tol', tol
    end if
  end function compare_real_3d


  ! ===================================================================
  !  Nested top (v2, design case C, spec section 7 "Nested top").
  !  Runmode TEST_NESTING_TOP; fixtures nesting_top_analytic / _corrected
  !  from tests/integration/nesting/make_fixtures.py. Covers U51-U55.
  ! ===================================================================
  logical function tests_nesting_top()
    use mpi
    use modglobal,  only : ib, ie, ih, jb, je, jh, kb, ke, kh, &
                           dx, dy, zf, zh, cexpnr, ierank, jerank
    use modfields,  only : initfields, u0, um, v0, vm, w0, wm, wp
    use modibm,     only : createmasks
    use nesting_scheme, only : nestfile, nest_top, nesting_boundary, nesting_bcpup, &
                               nest_flux_residual, l_nest_fluxcheckall, nesting_init, &
                               nesting_finalize
    use nesting_read,   only : nestio_open, nestio_read_top, nestio_hdr, nestio_close

    implicit none

    real, parameter :: rk3c = 0.7
    real, parameter :: tprobe = 1.5   ! between the fixture's stored levels

    logical :: all_passed
    real, allocatable :: pup(:,:,:), pvp(:,:,:), pwp(:,:,:)
    character(len=128) :: fana, fcor

    call nest_banner('tests_nesting_top', 'NESTED TOP, DESIGN CASE C (U51-U55)')

    call initfields
    call createmasks
    call nest_set_solids(.false.)

    fana = 'nesting_top_analytic.'//cexpnr//'.nc'
    fcor = 'nesting_top_corrected.'//cexpnr//'.nc'

    if (.not. nest_top) then
      call nest_report('runmode needs nest_top = .true. in &NESTING', .false.)
      tests_nesting_top = .false.
      return
    end if

    allocate(pup(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(pvp(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))
    allocate(pwp(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh))

    ! Abort cases get their own invocation, selected by nestfile: the stored
    ! file must be rejected at nesting_init, which never returns.
    if (index(nestfile, 'assertfire_top') > 0 .or. index(nestfile, 'nesting_corrected') > 0) then
      if (myid == 0) write(*,'(a,a)') ' U55: nesting_init must abort on ', trim(nestfile)
      call nest_reinit(trim(nestfile), 0., 4., 2, 1, 1.e-10, .true.)
      call nest_report('U55 nesting_init returned on '//trim(nestfile)//' (must abort)', .false.)
      tests_nesting_top = .false.
      deallocate(pup, pvp, pwp)
      return
    end if

    all_passed = .true.
    if (.not. u51_top_read())    all_passed = .false.
    if (.not. u52_top_weights()) all_passed = .false.
    if (.not. u53_top_targets()) all_passed = .false.
    if (.not. u54_lid())         all_passed = .false.
    if (.not. u55_top_flux())    all_passed = .false.

    call nesting_finalize
    deallocate(pup, pvp, pwp)

    all_passed = nest_all_ranks(all_passed)
    call nest_verdict('tests_nesting_top', all_passed)
    tests_nesting_top = all_passed

  contains

    !> U51: every top-slab value this rank reads (its block, at the component's
    !! stagger, including the ghost level above the lid) equals the analytic
    !! field at the coordinates the spec assigns to it, and zt_top/zm_top end
    !! at the solver's own ghost centre and lid.
    logical function u51_top_read()
      integer :: ierr, c, i1, ni, j1, nj, m, i, j, it, nzt
      real    :: x, y, z, ex, dmax, t
      real, allocatable :: buf(:,:,:)
      logical :: ok

      call nestio_open(trim(fana), ierr)
      if (ierr /= 0) then
        call nest_report('U51 open '//trim(fana), .false.)
        u51_top_read = .false.
        return
      end if

      ok = nestio_hdr%has_top .and. nestio_hdr%nzone_top >= 1
      nzt = nestio_hdr%nzone_top + 1
      if (ok) ok = abs(nestio_hdr%zt_top(nzt) - zf(ke + 1)) < 1.e-12*zh(ke + 1) .and. &
                   abs(nestio_hdr%zm_top(nzt) - zh(ke + 1)) < 1.e-12*zh(ke + 1)
      call nest_report('U51 top header: has_top, nzone_top, ghost level and lid', nest_all_ranks(ok))

      it = 2
      t  = nestio_hdr%time(it)
      dmax = 0.
      do c = 1, 3
        i1 = zstart(1); ni = zend(1) - zstart(1) + 1
        j1 = zstart(2); nj = zend(2) - zstart(2) + 1
        if (c == 1 .and. ierank) ni = ni + 1
        if (c == 2 .and. jerank) nj = nj + 1
        allocate(buf(nzt, ni, nj))
        call nestio_read_top(cmpn(c)//'_top', it, i1, ni, j1, nj, buf, ierr)
        if (ierr /= 0) then
          dmax = huge(1.)
        else
          do j = 1, nj
            do i = 1, ni
              do m = 1, nzt
                call coord(c, i1 + i - 1, j1 + j - 1, x, y)
                if (c == 3) then
                  z = nestio_hdr%zm_top(m)
                else
                  z = nestio_hdr%zt_top(m)
                end if
                ex = nest_analytic(c, x, y, z, t)
                dmax = max(dmax, abs(buf(m, i, j) - ex))
              end do
            end do
          end do
        end if
        deallocate(buf)
      end do
      call nestio_close()

      dmax = nest_maxall(dmax)
      u51_top_read = ok .and. (dmax < 1.e-12)
      if (myid == 0) write(*,'(a,es12.4)') '   max |top slab - analytic| = ', dmax
      call nest_report('U51 top slabs equal the analytic field at their stagger', dmax < 1.e-12)

    end function u51_top_read

    !> U52: the production zone weight, probed through nesting_apply, equals
    !! the independent reference (lateral faces and the top joined by the
    !! bounded union), and the top band exists on its own: points away from
    !! every lateral face carry W > 0 only through the top.
    logical function u52_top_weights()
      real, allocatable :: wu(:,:,:), wv(:,:,:), ww(:,:,:)
      integer :: i, j, k, ivar, ig, jg
      real    :: dmax, ntop, wref
      logical :: ok

      call nest_reinit(trim(fana), 0., 4., 2, 0, 1.e30, .false.)

      allocate(wu(ib:ie,jb:je,kb:ke), wv(ib:ie,jb:je,kb:ke), ww(ib:ie,jb:je,kb:ke))
      call nest_probe_weight(wu, wv, ww)

      dmax = 0.; ntop = 0.
      do ivar = 1, 3
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              ig = i + zstart(1) - 1
              jg = j + zstart(2) - 1
              wref = nest_ref_weight(ivar, ig, jg, k)
              dmax = max(dmax, abs(nest_pick(ivar, wu, wv, ww, i, j, k) - wref))
              if (wref > 0. .and. lateral_raw(ivar, ig, jg) <= 0.) ntop = ntop + 1.
            end do
          end do
        end do
      end do
      dmax = nest_maxall(dmax)
      ntop = nest_sumall(ntop)
      deallocate(wu, wv, ww)

      ok = (dmax < 1.e-10) .and. (ntop > 0.)
      if (myid == 0) write(*,'(a,es12.4,a,i0)') '   max |W - W_ref| = ', dmax, &
        ', points weighted by the top alone = ', nint(ntop)
      call nest_report('U52 zone weights include the top band (bounded union)', ok)
      u52_top_weights = ok

    end function u52_top_weights

    !> U53: the time-interpolated target at every zone point -- the top band
    !! included, read from the top slab -- equals the analytic field.
    logical function u53_top_targets()
      real, allocatable :: tu(:,:,:), tv(:,:,:), tw(:,:,:)
      real :: err

      call nest_reinit(trim(fana), 0., 4., 2, 0, 1.e30, .false.)
      allocate(tu(ib:ie,jb:je,kb:ke), tv(ib:ie,jb:je,kb:ke), tw(ib:ie,jb:je,kb:ke))
      call nest_target_at(tprobe, tu, tv, tw)
      err = nest_target_error(tprobe, tu, tv, tw)
      deallocate(tu, tv, tw)

      if (myid == 0) write(*,'(a,es12.4)') '   max |target - analytic| (zone incl. top band) = ', err
      u53_top_targets = err < 1.e-11
      call nest_report('U53 top-band targets equal the analytic field', u53_top_targets)

    end function u53_top_targets

    !> U54: the lid. nesting_boundary sets w on the lid face and u, v at the
    !! ghost centres to the parent target at t (u0 and um alike), and
    !! nesting_bcpup sets the predicted lid velocity to target/rk3coef with a
    !! zero tendency, so w(ke+1) evolves only with the target.
    logical function u54_lid()
      real, allocatable :: tu(:,:,:), tv(:,:,:), tw(:,:,:)
      integer :: i, j
      real    :: x, y, d0, dm, dp, dw
      logical :: ok

      call nest_reinit(trim(fana), 0., 4., 2, 0, 1.e30, .false.)
      allocate(tu(ib:ie,jb:je,kb:ke), tv(ib:ie,jb:je,kb:ke), tw(ib:ie,jb:je,kb:ke))
      call nest_target_at(tprobe, tu, tv, tw)
      deallocate(tu, tv, tw)

      u0 = -9.; um = -9.; v0 = -9.; vm = -9.; w0 = -9.; wm = -9.
      call nesting_boundary

      d0 = 0.; dm = 0.
      do j = jb, je
        do i = ib, ie
          call coord(1, i + zstart(1) - 1, j + zstart(2) - 1, x, y)
          d0 = max(d0, abs(u0(i,j,ke+1) - nest_analytic(1, x, y, zf(ke+1), tprobe)))
          dm = max(dm, abs(um(i,j,ke+1) - u0(i,j,ke+1)))
          call coord(2, i + zstart(1) - 1, j + zstart(2) - 1, x, y)
          d0 = max(d0, abs(v0(i,j,ke+1) - nest_analytic(2, x, y, zf(ke+1), tprobe)))
          dm = max(dm, abs(vm(i,j,ke+1) - v0(i,j,ke+1)))
          call coord(3, i + zstart(1) - 1, j + zstart(2) - 1, x, y)
          d0 = max(d0, abs(w0(i,j,ke+1) - nest_analytic(3, x, y, zh(ke+1), tprobe)))
          dm = max(dm, abs(wm(i,j,ke+1) - w0(i,j,ke+1)))
        end do
      end do
      d0 = nest_maxall(d0); dm = nest_maxall(dm)
      ok = (d0 < 1.e-11) .and. (dm == 0.)
      if (myid == 0) write(*,'(a,es12.4,a,es12.4)') '   boundary: max |ghost/lid - analytic| = ', &
        d0, ', max |m - 0| = ', dm
      call nest_report('U54 nesting_boundary sets the lid w and the ghost u, v', ok)
      u54_lid = ok

      pup = 0.; pvp = 0.; pwp = 0.; wp = 1.
      call nesting_bcpup(pup, pvp, pwp, rk3c)
      dp = 0.; dw = 0.
      do j = jb, je
        do i = ib, ie
          call coord(3, i + zstart(1) - 1, j + zstart(2) - 1, x, y)
          dp = max(dp, abs(pwp(i,j,ke+1)*rk3c - nest_analytic(3, x, y, zh(ke+1), tprobe)))
          dw = max(dw, abs(wp(i,j,ke+1)))
        end do
      end do
      dp = nest_maxall(dp); dw = nest_maxall(dw)
      ok = (dp < 1.e-11) .and. (dw == 0.)
      if (myid == 0) write(*,'(a,es12.4,a,es12.4)') '   bcpup: max |rk3coef*pwp - analytic| = ', &
        dp, ', max |wp(lid)| = ', dw
      call nest_report('U54 nesting_bcpup imposes the lid and zeroes its tendency', ok)
      u54_lid = u54_lid .and. ok

    end function u54_lid

    !> U55: five-face flux compatibility. A five-face corrected file passes the
    !! stored-residual check AND the full recompute from the slabs (lid term
    !! included), and Phi of the imposed boundary -- lid included -- is at
    !! round-off after nesting_bcpup with the production assertion on.
    logical function u55_top_flux()
      real    :: phi
      logical :: ok

      call nest_reinit(trim(fcor), 0., 4., 2, 1, 1.e-10, .true.)
      call nest_report('U55 five-face corrected file passes the stored-residual check', .true.)

      call nesting_finalize
      l_nest_fluxcheckall = .true.
      call nesting_init
      l_nest_fluxcheckall = .false.
      call nest_report('U55 ... and the full recompute including the lid', .true.)

      call nest_reinit(trim(fcor), 0., 4., 2, 1, 1.e-10, .true.)
      call nest_target_now_dummy()
      pup = 0.; pvp = 0.; pwp = 0.
      call nesting_bcpup(pup, pvp, pwp, rk3c)
      phi = nest_flux_residual(pup, pvp, pwp, rk3c)
      ok = abs(phi) < 1.e-12
      if (myid == 0) write(*,'(a,es12.4)') '   Phi over all faces, lid imposed = ', phi
      call nest_report('U55 Phi including the nested lid is at round-off', ok)
      u55_top_flux = ok

    end function u55_top_flux

    !> Advance the buffer to tprobe without disturbing the fields.
    subroutine nest_target_now_dummy()
      use nesting_scheme, only : nesting_update_target
      use modglobal, only : timee
      timee = tprobe
      call nesting_update_target
    end subroutine nest_target_now_dummy

    !> Lateral-only reference weight at the variable's horizontal position
    !! (k irrelevant): the union over the four lateral faces.
    real function lateral_raw(ivar, ig, jg)
      use modglobal, only : xlen, ylen
      use nesting_scheme, only : nest_shape_fn, nest_union, nest_guardwidth, &
                                 nest_zonewidth, nest_shape, nest_lateral
      integer, intent(in) :: ivar, ig, jg
      real :: x, y, wf(4)
      call coord(ivar, ig, jg, x, y)
      wf = 0.
      if (nest_lateral(1)) wf(1) = nest_shape_fn(x, nest_guardwidth, nest_zonewidth, nest_shape)
      if (nest_lateral(2)) wf(2) = nest_shape_fn(xlen - x, nest_guardwidth, nest_zonewidth, nest_shape)
      if (nest_lateral(3)) wf(3) = nest_shape_fn(y, nest_guardwidth, nest_zonewidth, nest_shape)
      if (nest_lateral(4)) wf(4) = nest_shape_fn(ylen - y, nest_guardwidth, nest_zonewidth, nest_shape)
      lateral_raw = nest_union(wf, 4)
    end function lateral_raw

    !> Horizontal coordinates of component c at GLOBAL indices, the same
    !! independent formula as nest_ref_coord.
    subroutine coord(c, ig, jg, x, y)
      integer, intent(in)  :: c, ig, jg
      real,    intent(out) :: x, y
      select case (c)
      case (1)
        x = real(ig - 1)*dx;     y = (real(jg) - 0.5)*dy
      case (2)
        x = (real(ig) - 0.5)*dx; y = real(jg - 1)*dy
      case default
        x = (real(ig) - 0.5)*dx; y = (real(jg) - 0.5)*dy
      end select
    end subroutine coord

    character(len=1) function cmpn(c)
      integer, intent(in) :: c
      cmpn = 'uvw'(c:c)
    end function cmpn

  end function tests_nesting_top


  !=============================================================================
  !  Runmode TEST_NESTING_SCALARS; fixtures nesting_scalars_analytic /
  !  scalars_missing (tests/integration/nesting/make_fixtures.py).
  !  v2 WP7, scalar nesting (spec section 7, "Scalar nesting"): U56-U61.
  !  The namelist carries thl, qt and one passive scalar, and the nested top.
  !=============================================================================
  logical function tests_nesting_scalars()
    use mpi
    use modglobal,  only : ib, ie, jb, je, kb, ke, itot, jtot, dx, dy, zf, cexpnr, &
                           ibrank, ierank, jbrank, jerank, rk3step, timee, &
                           ih, jh, kh, ihc, jhc, khc, dzf, dzh
    use modfields,  only : initfields, thl0, thlm, thlp, qt0, qtm, qtp, sv0, svm, svp, thl0c, &
                           thl0h, thv0h
    use modthermodynamics, only : initthermodynamics
    use modibm,     only : createmasks
    use nesting_scheme, only : nestfile, nest_top, nesting_boundary, nesting_apply, &
                               nesting_init, nesting_finalize, nest_nscalars, &
                               l_nest_initfromparent, nest_scalar_misfit, nesting_update_target
    use nesting_read,   only : nestio_hdr

    implicit none

    real, parameter :: tprobe = 1.5
    integer, parameter :: NS = 3        ! thl, qt, s1
    logical :: all_passed
    character(len=128) :: fana, fold
    real    :: gdg, gdm, gdc   ! U59 accumulators, updated by chk_ghost

    call nest_banner('tests_nesting_scalars', 'SCALAR NESTING, SCHEMA 4 (U56-U61)')

    call initfields
    call initthermodynamics   ! init_from_parent re-runs thermodynamics
    call createmasks
    call nest_set_solids(.false.)

    fana = 'nesting_scalars_analytic.'//cexpnr//'.nc'
    fold = 'nesting_top_analytic.'//cexpnr//'.nc'

    if (.not. nest_top) then
      call nest_report('runmode needs nest_top = .true. in &NESTING', .false.)
      tests_nesting_scalars = .false.
      return
    end if

    if (index(nestfile, 'scalars_missing') > 0) then
      if (myid == 0) write(*,'(a,a)') ' U61: nesting_init must abort on ', trim(nestfile)
      call nest_reinit(trim(nestfile), 0., 4., 2, 0, 1.e30, .false.)
      call nest_report('U61 nesting_init returned on '//trim(nestfile)//' (must abort)', .false.)
      tests_nesting_scalars = .false.
      return
    end if

    all_passed = .true.
    if (.not. u56_list())    all_passed = .false.
    if (.not. u57_weights()) all_passed = .false.
    if (.not. u58_targets()) all_passed = .false.
    if (.not. u59_ghosts())  all_passed = .false.
    if (.not. u60_init())    all_passed = .false.
    if (.not. u61_old())     all_passed = .false.

    call nesting_finalize
    all_passed = nest_all_ranks(all_passed)
    call nest_verdict('tests_nesting_scalars', all_passed)
    tests_nesting_scalars = all_passed

  contains

    !> The writer's analytic scalar (udprep.nesting): n = 1 thl, 2 qt, 2+m s<m>,
    !!    f = s0 + A (sin(a x + b y) cos(c z) (1 + d t) + e x y z).
    real function sana(n, x, y, z, t)
      integer, intent(in) :: n
      real,    intent(in) :: x, y, z, t
      real :: s0, aa, a, b, c, d, e, rm
      select case (n)
      case (1)
        s0 = 290.;  aa = 1.;    a = 0.019; b = 0.013; c = 0.031; d = 0.04; e =  3.0e-6
      case (2)
        s0 = 0.008; aa = 0.001; a = 0.011; b = 0.017; c = 0.027; d = 0.02; e = -2.0e-6
      case default
        rm = real(n - 2)
        s0 = 1. + rm; aa = 0.5; a = 0.015 + 0.002*rm; b = 0.009 + 0.003*rm
        c = 0.021 + 0.004*rm; d = 0.03; e = 2.0e-6*rm
      end select
      sana = s0 + aa*(sin(a*x + b*y)*cos(c*z)*(1. + d*t) + e*(x*y*z))
    end function sana

    !> Field `which` (0: s0, 1: sm, 2: sp) of scalar n at (i,j,k).
    real function sget(n, which, i, j, k)
      integer, intent(in) :: n, which, i, j, k
      select case (n*10 + which)
      case (10); sget = thl0(i,j,k)
      case (11); sget = thlm(i,j,k)
      case (12); sget = thlp(i,j,k)
      case (20); sget = qt0(i,j,k)
      case (21); sget = qtm(i,j,k)
      case (22); sget = qtp(i,j,k)
      case (30); sget = sv0(i,j,k,1)
      case (31); sget = svm(i,j,k,1)
      case default; sget = svp(i,j,k,1)
      end select
    end function sget

    subroutine sfill(v0, vm, vp)
      real, intent(in) :: v0, vm, vp
      thl0 = v0; qt0 = v0; sv0 = v0
      thlm = vm; qtm = vm; svm = vm
      thlp = vp; qtp = vp; svp = vp
    end subroutine sfill

    !> U56: the scalars the child carries are nested, in the order thl, qt, s1.
    logical function u56_list()
      character(len=8) :: nm(8)
      logical :: ok
      call nest_reinit(trim(fana), 0., 4., 2, 0, 1.e30, .false.)
      ok = (nestio_hdr%schema == 4) .and. (nest_nscalars(nm) == NS)
      if (ok) ok = trim(nm(1)) == 'thl' .and. trim(nm(2)) == 'qt' .and. trim(nm(3)) == 's1'
      if (myid == 0) write(*,'(a,i0,a,a,a)') '   schema ', nestio_hdr%schema, ', file scalars "', &
        trim(nestio_hdr%scalars), '"'
      call nest_report('U56 thl, qt and s1 are nested, in that order', ok)
      u56_list = ok
    end function u56_list

    !> U57: every scalar's zone weight (probed through nesting_apply, as
    !! nest_probe_weight does for the velocity) is the cell-centre reference,
    !! lateral faces and top band joined by the bounded union.
    logical function u57_weights()
      integer :: n
      real    :: dmax
      logical :: ok
      call nest_reinit(trim(fana), 0., 1., 2, 0, 1.e30, .false.)
      rk3step = 0
      dmax = 0.
      do n = 1, NS
        call probe_weight(n, dmax)
      end do
      dmax = nest_maxall(dmax)
      ok = dmax < 1.e-10
      if (myid == 0) write(*,'(a,es12.4)') '   max |W - W_ref| over thl, qt, s1 = ', dmax
      call nest_report('U57 scalar zone weights equal the cell-centre reference', ok)
      u57_weights = ok
    end function u57_weights

    !> nesting_apply from sm = 0 and from sm = 1 (tau = 1, dt_s = 1): the
    !! difference of the two tendencies is 1 - exp(-W), whatever the target.
    subroutine probe_weight(n, dmax)
      integer, intent(in)    :: n
      real,    intent(inout) :: dmax
      real, allocatable :: a0(:,:,:)
      integer :: i, j, k
      real :: wgot, wref
      allocate(a0(ib:ie, jb:je, kb:ke))
      call sfill(0., 0., 0.)
      call nesting_apply
      do k = kb, ke
        do j = jb, je
          do i = ib, ie
            a0(i,j,k) = sget(n, 2, i, j, k)
          end do
        end do
      end do
      call sfill(0., 1., 0.)
      call nesting_apply
      do k = kb, ke
        do j = jb, je
          do i = ib, ie
            wgot = a0(i,j,k) - sget(n, 2, i, j, k)
            if (wgot > 0.) then
              wgot = -log(1. - wgot)
            else
              wgot = 0.
            end if
            wref = nest_ref_weight(4, i + zstart(1) - 1, j + zstart(2) - 1, k)
            dmax = max(dmax, abs(wgot - wref))
          end do
        end do
      end do
      deallocate(a0)
    end subroutine probe_weight

    !> U58: with tau = 0 the update is Dirichlet: every zone point takes the
    !! time-interpolated parent scalar (the analytic field at the cell centre),
    !! every point outside the zone keeps its tendency.
    logical function u58_targets()
      integer :: i, j, k, n
      real    :: x, y, z, dz, dout, w, rms, np
      logical :: ok
      call nest_reinit(trim(fana), 0., 0., 2, 0, 1.e30, .false.)
      timee = tprobe
      call nesting_update_target
      rk3step = 0
      call sfill(0., 0., -7.)
      call nesting_apply
      dz = 0.; dout = 0.
      do n = 1, NS
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              w = nest_ref_weight(4, i + zstart(1) - 1, j + zstart(2) - 1, k)
              call nest_ref_coord(4, i, j, k, x, y, z)
              z = zf(k)
              if (w > 0.) then
                dz = max(dz, abs(sget(n, 2, i, j, k) - sana(n, x, y, z, tprobe))/scl(n))
              else
                dout = max(dout, abs(sget(n, 2, i, j, k) + 7.))
              end if
            end do
          end do
        end do
      end do
      dz = nest_maxall(dz); dout = nest_maxall(dout)
      ok = (dz < 1.e-12) .and. (dout == 0.)
      if (myid == 0) write(*,'(a,es12.4,a,es12.4)') '   max |target - analytic|/scale = ', dz, &
        ', max change outside the zone = ', dout
      call nest_report('U58 scalar targets equal the analytic field; the interior is untouched', ok)
      ! the stats diagnostic sees the same field: put the target in s0
      ! slice explicitly: s0 carries a lower z-halo that sp does not, and a
      ! whole-array assignment would reallocate s0 without it
      thl0(:, :, kb:ke+kh) = thlp
      qt0(:, :, kb:ke+kh)  = qtp
      sv0(:, :, kb:ke+khc, :) = svp
      do n = 1, NS
        call nest_scalar_misfit(n, rms, np)
        ok = ok .and. (rms < 1.e-10*scl(n)) .and. (np > 0.)
        if (myid == 0) write(*,'(a,i0,a,es12.4,a,i0,a)') '   nesting_stats misfit of scalar ', n, &
          ' = ', rms, ' over ', nint(np), ' points'
      end do
      call nest_report('U58 the scalar misfit diagnostic reads the same zone', ok)
      u58_targets = ok
    end function u58_targets

    real function scl(n)
      integer, intent(in) :: n
      select case (n)
      case (1); scl = 290.
      case (2); scl = 0.01
      case default; scl = 1.
      end select
    end function scl

    !> U59: the ghosts. nesting_boundary sets the lateral scalar ghosts to the
    !! parent value of the first interior cell and the top ghost to the parent
    !! at zf(ke+1) -- in s0 and sm alike -- and touches no interior cell.
    logical function u59_ghosts()
      integer :: i, j, k, n, ig, jg
      real    :: x, y, dg, dm, dc, din
      logical :: ok
      call nest_reinit(trim(fana), 0., 4., 2, 0, 1.e30, .false.)
      timee = tprobe
      call nesting_update_target
      call sfill(-9., -9., 0.)
      call nesting_boundary
      gdg = 0.; gdm = 0.; gdc = 0.; din = 0.
      do n = 1, NS
        do k = kb, ke
          do j = jb, je
            jg = j + zstart(2) - 1
            y = (real(jg) - 0.5)*dy
            if (ibrank) call chk_ghost(n, ib - 1, j, k, -1, 0, 0, 0.5*dx, y, zf(k))
            if (ierank) call chk_ghost(n, ie + 1, j, k, 1, 0, 0, (real(itot) - 0.5)*dx, y, zf(k))
          end do
          do i = ib, ie
            ig = i + zstart(1) - 1
            x = (real(ig) - 0.5)*dx
            if (jbrank) call chk_ghost(n, i, jb - 1, k, 0, -1, 0, x, 0.5*dy, zf(k))
            if (jerank) call chk_ghost(n, i, je + 1, k, 0, 1, 0, x, (real(jtot) - 0.5)*dy, zf(k))
          end do
        end do
        do j = jb, je
          do i = ib, ie
            call chk_ghost(n, i, j, ke + 1, 0, 0, 1, (real(i + zstart(1) - 1) - 0.5)*dx, &
                     (real(j + zstart(2) - 1) - 0.5)*dy, zf(ke + 1))
            do k = kb, ke
              din = max(din, abs(sget(n, 0, i, j, k) + 9.))
            end do
          end do
        end do
      end do
      dg = nest_maxall(gdg); dm = nest_maxall(gdm); din = nest_maxall(din)
      dc = nest_maxall(gdc)
      ok = (dg < 1.e-12) .and. (dm == 0.) .and. (din == 0.) .and. (dc < 1.e-12)
      if (myid == 0) write(*,'(a,es12.4,a,es12.4,a,es12.4)') '   max |ghost - parent|/scale = ', dg, &
        ', max |m - 0| = ', dm, ', interior change = ', din
      if (myid == 0) write(*,'(a,es12.4)') '   max |thl0c ghost - parent|/scale (kappa copy) = ', dc
      call nest_report('U59 lateral and top scalar ghosts from the parent; interior untouched', ok)
      u59_ghosts = ok
    end function u59_ghosts

    !> Check every halo layer outward from the first ghost (i, j, k) along
    !! (di, dj, dk): all take the same parent value. thl also checks the
    !! kappa-scheme copy thl0c over its (wider) halo.
    subroutine chk_ghost(n, i, j, k, di, dj, dk, x, y, z)
      integer, intent(in) :: n, i, j, k, di, dj, dk
      real,    intent(in) :: x, y, z
      integer :: m, nh, nc, ii, jj, kk
      real    :: ref
      ref = sana(n, x, y, z, tprobe)
      if (di /= 0) then
        nh = merge(ihc, ih, n == 3); nc = ihc
      else if (dj /= 0) then
        nh = merge(jhc, jh, n == 3); nc = jhc
      else
        nh = merge(khc, kh, n == 3); nc = khc
      end if
      do m = 0, nh - 1
        ii = i + m*di; jj = j + m*dj; kk = k + m*dk
        gdg = max(gdg, abs(sget(n, 0, ii, jj, kk) - ref)/scl(n))
        gdm = max(gdm, abs(sget(n, 1, ii, jj, kk) - sget(n, 0, ii, jj, kk)))
      end do
      if (n == 1) then
        do m = 0, nc - 1
          gdc = max(gdc, abs(thl0c(i + m*di, j + m*dj, k + m*dk) - ref)/scl(n))
        end do
      end if
    end subroutine chk_ghost

    !> U60: l_nest_initfromparent sets s0 and sm from the <s>_init blocks.
    logical function u60_init()
      integer :: i, j, k, n
      real    :: d0, dm, dh, x, y, hl
      logical :: ok
      call nest_reinit(trim(fana), 0., 4., 2, 0, 1.e30, .false.)
      call nesting_finalize
      call sfill(-9., -9., 0.)
      l_nest_initfromparent = .true.
      timee = 0.
      call nesting_init
      l_nest_initfromparent = .false.
      d0 = 0.; dm = 0.
      do n = 1, NS
        do k = kb, ke
          do j = jb, je
            do i = ib, ie
              x = (real(i + zstart(1) - 1) - 0.5)*dx
              y = (real(j + zstart(2) - 1) - 0.5)*dy
              d0 = max(d0, abs(sget(n, 0, i, j, k) - sana(n, x, y, zf(k), nestio_hdr%time(1)))/scl(n))
              dm = max(dm, abs(sget(n, 1, i, j, k) - sget(n, 0, i, j, k)))
            end do
          end do
        end do
      end do
      ! the half levels and thv follow the parent field, not prof.inp
      dh = 0.
      do k = kb + 1, ke
        do j = jb, je
          do i = ib, ie
            hl = (thl0(i,j,k)*dzf(k-1) + thl0(i,j,k-1)*dzf(k))/(2.*dzh(k))
            dh = max(dh, abs(thl0h(i,j,k) - hl)/scl(1))
            if (.not. (thv0h(i,j,k) > 0.5*hl .and. thv0h(i,j,k) < 1.5*hl)) dh = huge(1.)
          end do
        end do
      end do
      d0 = nest_maxall(d0); dm = nest_maxall(dm); dh = nest_maxall(dh)
      ok = (d0 < 1.e-12) .and. (dm == 0.) .and. (dh < 1.e-12)
      if (myid == 0) write(*,'(a,es12.4)') '   max |s_init - analytic|/scale = ', d0
      if (myid == 0) write(*,'(a,es12.4)') '   max |thl0h - halflevel(thl0)|/scale = ', dh
      call nest_report('U60 the <s>_init blocks initialise thl, qt and s1', ok)
      u60_init = ok
    end function u60_init

    !> U61: a schema 3 file nests no scalars (WARNING, v1 behaviour): the
    !! scalar ghosts and tendencies are left alone.
    logical function u61_old()
      real :: d
      logical :: ok
      call nest_reinit(trim(fold), 0., 0., 2, 0, 1.e30, .false.)
      call sfill(-9., -9., -7.)
      rk3step = 0
      call nesting_apply
      call nesting_boundary
      d = max(maxval(abs(thl0 + 9.)), maxval(abs(qt0 + 9.)), maxval(abs(sv0 + 9.)), &
              maxval(abs(thlp + 7.)), maxval(abs(qtp + 7.)), maxval(abs(svp + 7.)))
      d = nest_maxall(d)
      ok = (nest_nscalars() == 0) .and. (d == 0.)
      call nest_report('U61 a schema 3 file leaves the scalars to the child''s own BCs', ok)
      u61_old = ok
    end function u61_old

  end function tests_nesting_scalars

end module tests
