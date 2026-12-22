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
  use decomp_2d
  use modmpi, only : myid, comm3d, mpierr, my_real, avexy_ibm, avey_ibm, sumx_ibm, sumy_ibm

  implicit none
  save
  public :: tests_read_sparse_ijk, tests_2decomp_init_exit, tests_mpi_operators
  public :: init_tests, exit_tests, tests_roundtrip, tests_zgrid_metrics, tests_sgs_statistics, tests_tke_operators, tests_tke_pairform, tests_tke_sgsflux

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

  logical function tests_tke_operators()
    !! Runmode 1008. Pins the diagnostic operator entry points to the solver:
    !! (a) advec?_2nd with explicit u0,v0,w0,pres0 is bit-identical to the default call;
    !! (b) advec?_2nd with pp = 0 differs from the default by exactly the pres0 gradient
    !!     returned by pres0_tend (round-off);
    !! (c) sgs_stress + sgs_div reproduce diffu/diffv/diffw for LES (random ekm) and DNS.
    use modglobal,    only : ib, ie, ih, jb, je, jh, kb, ke, kh, lles, numol
    use modfields,    only : initfields, u0, v0, w0, pres0
    use modsubgrid,   only : initsubgrid, diffu, diffv, diffw, sgs_stress, sgs_div
    use modsubgriddata, only : ekm
    use modboundary,  only : initboundary
    use modadvection, only : advecu_2nd, advecv_2nd, advecw_2nd
    use tkestats_ops, only : pres0_tend
    use tkestats_ops, only : halo_xy
    use decomp_2d,    only : alloc_z
    use mpi
    implicit none
    real, allocatable :: a(:,:,:), b(:,:,:), c(:,:,:), zero(:,:,:), nu(:,:,:)
    real, allocatable :: t11(:,:,:), t22(:,:,:), t33(:,:,:), t12(:,:,:), t13(:,:,:), t23(:,:,:)
    real, allocatable :: ru(:,:,:), rv(:,:,:), rw(:,:,:), su(:,:,:), sv(:,:,:), sw(:,:,:)
    logical :: ok, lles_save
    real :: tol

    if (myid == 0) write(*,'(A)') 'tests_tke_operators: TKE OPERATOR ACCESS TEST'
    call initfields
    call initboundary
    call initsubgrid

    call random_number(u0); call random_number(v0); call random_number(w0)
    call random_number(pres0); call random_number(ekm)
    u0 = u0 - 0.5; v0 = v0 - 0.5; w0 = w0 - 0.5; ekm = 0.1*ekm
    call halo_xy(u0); call halo_xy(v0); call halo_xy(w0)
    call halo_xy(pres0); call halo_xy(ekm)

    allocate(a(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh))
    allocate(b, c, ru, rv, rw, su, sv, sw, mold=a)
    call alloc_z(zero); zero = 0.
    call alloc_z(nu); call alloc_z(t11); call alloc_z(t22); call alloc_z(t33)
    call alloc_z(t12); call alloc_z(t13); call alloc_z(t23)
    ok = .true.

    ! (a) bit-identical
    a = 0.; b = 0.
    call advecu_2nd(u0, a); call advecu_2nd(u0, b, u0, v0, w0, pres0)
    if (.not. compare_real_3d('advecu explicit', a, b, 0.)) ok = .false.
    a = 0.; b = 0.
    call advecv_2nd(v0, a); call advecv_2nd(v0, b, u0, v0, w0, pres0)
    if (.not. compare_real_3d('advecv explicit', a, b, 0.)) ok = .false.
    a = 0.; b = 0.
    call advecw_2nd(w0, a); call advecw_2nd(w0, b, u0, v0, w0, pres0)
    if (.not. compare_real_3d('advecw explicit', a, b, 0.)) ok = .false.

    ! (b) pressure part
    call pres0_tend(pres0, ru, rv, rw)
    tol = 1.e-12 * maxval(abs(pres0)) * 1.e3
    a = 0.; b = 0.
    call advecu_2nd(u0, a); call advecu_2nd(u0, b, pp=zero)
    c = a - b
    if (.not. compare_real_3d('advecu pres part', c(ib:ie,jb:je,kb:ke), ru(ib:ie,jb:je,kb:ke), tol)) ok = .false.
    a = 0.; b = 0.
    call advecv_2nd(v0, a); call advecv_2nd(v0, b, pp=zero)
    c = a - b
    if (.not. compare_real_3d('advecv pres part', c(ib:ie,jb:je,kb:ke), rv(ib:ie,jb:je,kb:ke), tol)) ok = .false.
    a = 0.; b = 0.
    call advecw_2nd(w0, a); call advecw_2nd(w0, b, pp=zero)
    c = a - b
    if (.not. compare_real_3d('advecw pres part', c(ib:ie,jb:je,kb+1:ke), rw(ib:ie,jb:je,kb+1:ke), tol)) ok = .false.

    ! (c) SGS, LES then DNS
    lles_save = lles
    lles = .true.; nu = ekm
    call check_sgs('LES')
    lles = .false.; nu = numol
    call check_sgs('DNS')
    lles = lles_save

    call MPI_ALLREDUCE(MPI_IN_PLACE, ok, 1, MPI_LOGICAL, MPI_LAND, comm3d, mpierr)
    tests_tke_operators = ok
    if (ok .and. myid == 0) write(*,'(A)') 'ALL TESTS PASSED: tests_tke_operators'
  contains
    subroutine check_sgs(tag)
      character(*), intent(in) :: tag
      real :: s
      ru = 0.; rv = 0.; rw = 0.; su = 0.; sv = 0.; sw = 0.
      call diffu(ru); call diffv(rv); call diffw(rw)
      call sgs_stress(u0, v0, w0, nu, t11, t22, t33, t12, t13, t23)
      call sgs_div(t11, t22, t33, t12, t13, t23, su, sv, sw)
      s = 1.e-12 * max(maxval(abs(ru)), maxval(abs(rv)), maxval(abs(rw)), 1.)
      if (.not. compare_real_3d('sgs u '//tag, su(ib:ie,jb:je,kb:ke), ru(ib:ie,jb:je,kb:ke), s)) ok = .false.
      if (.not. compare_real_3d('sgs v '//tag, sv(ib:ie,jb:je,kb:ke), rv(ib:ie,jb:je,kb:ke), s)) ok = .false.
      if (.not. compare_real_3d('sgs w '//tag, sw(ib:ie,jb:je,kb+1:ke), rw(ib:ie,jb:je,kb+1:ke), s)) ok = .false.
    end subroutine check_sgs
  end function tests_tke_operators

  logical function tests_tke_pairform()
    use modglobal,    only : ib, ie, ih, jb, je, jh, kb, ke, kh
    use modfields,    only : initfields
    use modboundary,  only : initboundary
    use modadvection, only : advecu_2nd, advecv_2nd, advecw_2nd
    use tkestats_ops, only : pair_u, pair_v, pair_w, raw_products, halo_xy
    use decomp_2d,    only : alloc_z
    use mpi
    implicit none
    real, allocatable :: qu(:,:,:), qv(:,:,:), qw(:,:,:), mu(:,:,:), mv(:,:,:), mw(:,:,:), zero(:,:,:)
    real, allocatable :: s(:,:,:), madv(:,:,:), prod(:,:,:), ref(:,:,:), got(:,:,:)
    real, allocatable :: cuu(:,:,:,:), cvv(:,:,:,:), cww(:,:,:,:), cuv(:,:,:,:), cuw(:,:,:,:), cvw(:,:,:,:)
    logical :: ok

    if (myid == 0) write(*,'(A)') 'tests_tke_pairform: PAIR-FORM ADVECTION PIN TEST'
    call initfields
    call initboundary
    call alloc_z(qu); call alloc_z(qv); call alloc_z(qw)
    call alloc_z(mu); call alloc_z(mv); call alloc_z(mw); call alloc_z(zero); zero = 0.
    call alloc_z(s); call alloc_z(madv); call alloc_z(prod)
    allocate(ref(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh), got(ib:ie,jb:je,kb:ke))
    call random_number(qu); call random_number(qv); call random_number(qw)
    call random_number(mu); call random_number(mv); call random_number(mw)
    qu = qu-0.5; qv = qv-0.5; qw = qw-0.5; mu = mu+0.5; mv = mv-0.5; mw = 0.3*(mw-0.5)
    call halo_xy(qu); call halo_xy(qv); call halo_xy(qw)
    call halo_xy(mu); call halo_xy(mv); call halo_xy(mw)

    allocate(cuu(lbound(qu,1):ubound(qu,1), lbound(qu,2):ubound(qu,2), lbound(qu,3):ubound(qu,3), 3))
    allocate(cvv, cww, mold=cuu)
    allocate(cuv(lbound(qu,1):ubound(qu,1), lbound(qu,2):ubound(qu,2), lbound(qu,3):ubound(qu,3), 4))
    allocate(cuw, cvw, mold=cuv)
    cuu = 0.; cvv = 0.; cww = 0.; cuv = 0.; cuw = 0.; cvw = 0.
    call raw_products(qu, qv, qw, cuu, cvv, cww, cuv, cuw, cvw)
    ok = .true.

    ! u
    s = qu*qu
    call pair_u(mu, mv, mw, s, cuu, cuv, cuw, madv, prod)
    ref = 0.; call advecu_2nd(qu, ref, mu, mv, mw, zero)
    got = qu(ib:ie,jb:je,kb:ke)*ref(ib:ie,jb:je,kb:ke)
    ok = ok .and. compare_real_3d('madv_u', madv(ib:ie,jb:je,kb:ke), got, 1.e-12)
    ref = 0.; call advecu_2nd(mu, ref, qu, qv, qw, zero)
    got = qu(ib:ie,jb:je,kb:ke)*ref(ib:ie,jb:je,kb:ke)
    ok = ok .and. compare_real_3d('prod_u', prod(ib:ie,jb:je,kb:ke), got, 1.e-12)
    ! v
    s = qv*qv
    call pair_v(mu, mv, mw, s, cvv, cuv, cvw, madv, prod)
    ref = 0.; call advecv_2nd(qv, ref, mu, mv, mw, zero)
    got = qv(ib:ie,jb:je,kb:ke)*ref(ib:ie,jb:je,kb:ke)
    ok = ok .and. compare_real_3d('madv_v', madv(ib:ie,jb:je,kb:ke), got, 1.e-12)
    ref = 0.; call advecv_2nd(mv, ref, qu, qv, qw, zero)
    got = qv(ib:ie,jb:je,kb:ke)*ref(ib:ie,jb:je,kb:ke)
    ok = ok .and. compare_real_3d('prod_v', prod(ib:ie,jb:je,kb:ke), got, 1.e-12)
    ! w (interior w-levels kb+1:ke)
    s = qw*qw
    call pair_w(mu, mv, mw, s, cww, cuw, cvw, madv, prod)
    ref = 0.; call advecw_2nd(qw, ref, mu, mv, mw, zero)
    got = 0.; got(:,:,kb+1:ke) = qw(ib:ie,jb:je,kb+1:ke)*ref(ib:ie,jb:je,kb+1:ke)
    ok = ok .and. compare_real_3d('madv_w', madv(ib:ie,jb:je,kb:ke), got, 1.e-12)
    ref = 0.; call advecw_2nd(mw, ref, qu, qv, qw, zero)
    got = 0.; got(:,:,kb+1:ke) = qw(ib:ie,jb:je,kb+1:ke)*ref(ib:ie,jb:je,kb+1:ke)
    ok = ok .and. compare_real_3d('prod_w', prod(ib:ie,jb:je,kb:ke), got, 1.e-12)

    call MPI_ALLREDUCE(MPI_IN_PLACE, ok, 1, MPI_LOGICAL, MPI_LAND, comm3d, mpierr)
    tests_tke_pairform = ok
    if (ok .and. myid == 0) write(*,'(A)') 'ALL TESTS PASSED: tests_tke_pairform'
  end function tests_tke_pairform

  logical function tests_tke_sgsflux()
    use modglobal,    only : ib, ie, ih, jb, je, jh, kb, ke, kh, dx, dy, dzf, zf, dzh
    use modfields,    only : initfields
    use modboundary,  only : initboundary
    use modsubgrid,   only : initsubgrid, sgs_stress, sgs_div
    use tkestats_ops, only : sgs_flux, div_centre, face_dot_centre, halo_xy
    use decomp_2d,    only : alloc_z
    use mpi
    implicit none
    real, allocatable :: u(:,:,:), v(:,:,:), w(:,:,:), nu(:,:,:), d(:,:,:)
    real, allocatable :: t11(:,:,:), t22(:,:,:), t33(:,:,:), t12(:,:,:), t13(:,:,:), t23(:,:,:)
    real, allocatable :: fx(:,:,:), fy(:,:,:), fz(:,:,:), vol_d(:,:,:)
    real :: vol(2), bnd(2), scale
    logical :: ok, ok2
    integer :: k
    if (myid == 0) write(*,'(A)') 'tests_tke_sgsflux: SGS FLUX DIVERGENCE TELESCOPING TEST'
    call initfields; call initboundary; call initsubgrid
    call alloc_z(u); call alloc_z(v); call alloc_z(w); call alloc_z(nu); call alloc_z(d)
    call alloc_z(t11); call alloc_z(t22); call alloc_z(t33); call alloc_z(t12); call alloc_z(t13); call alloc_z(t23)
    call alloc_z(fx); call alloc_z(fy); call alloc_z(fz); call alloc_z(vol_d)
    call random_number(u); call random_number(v); call random_number(w); call random_number(nu)
    u = u-0.5; v = v-0.5; w = w-0.5; nu = 0.1*nu
    w(:,:,kb) = 0.
    call halo_xy(u); call halo_xy(v); call halo_xy(w); call halo_xy(nu)
    call sgs_stress(u, v, w, nu, t11, t22, t33, t12, t13, t23)
    call sgs_flux(u, v, w, t11, t22, t33, t12, t13, t23, fx, fy, fz)
    call halo_xy(fx); call halo_xy(fy)
    call div_centre(fx, fy, fz, d)
    vol(1) = 0.
    do k = kb, ke
      vol(1) = vol(1) + sum(d(ib:ie,jb:je,k))*dzf(k)*dx*dy
    end do
    bnd(1) = sum(fz(ib:ie,jb:je,ke+1) - fz(ib:ie,jb:je,kb))*dx*dy
    vol(2) = sum(abs(d(ib:ie,jb:je,kb:ke)))
    call MPI_ALLREDUCE(MPI_IN_PLACE, vol, 2, MY_REAL, MPI_SUM, comm3d, mpierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE, bnd(1), 1, MY_REAL, MPI_SUM, comm3d, mpierr)
    scale = vol(2)*dx*dy*maxval(dzf(kb:ke))
    ok = abs(vol(1) - bnd(1)) <= 1.e-11*scale .and. vol(2) > 0.
    if (.not. ok .and. myid == 0) write(*,*) 'FAIL telescoping: vol', vol(1), 'bnd', bnd(1), 'scale', scale

    ! (b) manufactured: u = a*z, constant nu -> transport = nu*a^2, dissipation = -nu*a^2
    ! zf is allocated from kb only: mirror the wall ghost level as tests_sgs_statistics does
    u(:,:,kb-1) = 0.7*(zf(kb) - dzh(kb))
    do k = kb, ke+1
      u(:,:,k) = 0.7*zf(k)
    end do
    v = 0.; w = 0.; nu = 0.13
    call sgs_stress(u, v, w, nu, t11, t22, t33, t12, t13, t23)
    call sgs_flux(u, v, w, t11, t22, t33, t12, t13, t23, fx, fy, fz)
    call halo_xy(fx); call halo_xy(fy)
    call div_centre(fx, fy, fz, d)
    ok2 = maxval(abs(d(ib:ie,jb:je,kb+1:ke-1) - 0.13*0.7**2)) <= 1.e-11
    fx = 0.; fy = 0.; fz = 0.
    call sgs_div(t11, t22, t33, t12, t13, t23, fx(:,:,kb:), fy(:,:,kb:), fz(:,:,kb:))
    ! u.D(u) on faces, then to centres: must be zero; so dissipation = -transport
    call halo_xy(fx); call halo_xy(fy)
    call face_dot_centre(u, fx, v, fy, w, fz, d)
    ok2 = ok2 .and. maxval(abs(d(ib:ie,jb:je,kb+1:ke-1))) <= 1.e-11
    if (.not. ok2 .and. myid == 0) write(*,*) 'FAIL manufactured SGS flux location'
    ok = ok .and. ok2

    ! (c) the other linear fields. These pin which stress component feeds which face and the
    ! gradient stencils. Only the stretched-z cases pin a flux location; the uniform x/y grids
    ! cannot. Constant nu, one nonzero component, tau a single uniform
    ! off-diagonal entry nu*c, so from the stencils: the flux is nu*c^2 times the coordinate of
    ! the face it lives on, div(F) = nu*c^2 exactly, and D(u) = 0 so u.D(u) = 0:
    !   u = c*y : fy = nu c^2 yh(j)  (average of u at yf(j-1), yf(j) = c*yh)
    !   v = c*x : fx = nu c^2 xh(i)
    !   w = c*x : fx = nu c^2 xh(i)  (t13 = nu c: the dzf-weights of t13 sum to 2*dzh)
    !   v = c*z : fz = nu c^2 zh(k)  (the dzf-weighted z interpolation is exact for linear fields)
    ! Checked on cells >= 2 from the global x/y edges (the periodic wrap makes the field jump)
    ! and on kb+1:ke-1 as in (b).
    call check_linear(1, ok2); ok = ok .and. ok2
    call check_linear(2, ok2); ok = ok .and. ok2
    call check_linear(3, ok2); ok = ok .and. ok2
    call check_linear(4, ok2); ok = ok .and. ok2

    call MPI_ALLREDUCE(MPI_IN_PLACE, ok, 1, MPI_LOGICAL, MPI_LAND, comm3d, mpierr)
    tests_tke_sgsflux = ok
    if (ok .and. myid == 0) write(*,'(A)') 'ALL TESTS PASSED: tests_tke_sgsflux'

  contains

    !> icase 1: u = c*y, 2: v = c*x, 3: w = c*x, 4: v = c*z (global coordinates of each staggered point)
    subroutine check_linear(icase, pass)
      use modglobal, only : itot, jtot
      integer, intent(in)  :: icase
      logical, intent(out) :: pass
      real, parameter :: c = 0.7, nuc = 0.13
      real :: e1, e2
      integer :: i, j, k, gi, gj
      u = 0.; v = 0.; w = 0.; nu = nuc
      do k = kb-1, ke+1
        do j = jb-jh, je+jh
          do i = ib-ih, ie+ih
            gi = zstart(1) + i - ib
            gj = zstart(2) + j - jb
            select case (icase)
            case (1); u(i,j,k) = c*(gj - 0.5)*dy
            case (2); v(i,j,k) = c*(gi - 0.5)*dx
            case (3); w(i,j,k) = c*(gi - 0.5)*dx
            case (4)
              if (k == kb-1) then
                v(i,j,k) = c*(zf(kb) - dzh(kb))
              else
                v(i,j,k) = c*zf(k)
              end if
            end select
          end do
        end do
      end do
      call halo_xy(u); call halo_xy(v); call halo_xy(w)     ! periodic wrap: the field jumps at the global edges
      call sgs_stress(u, v, w, nu, t11, t22, t33, t12, t13, t23)
      call sgs_flux(u, v, w, t11, t22, t33, t12, t13, t23, fx, fy, fz)
      call halo_xy(fx); call halo_xy(fy)
      call div_centre(fx, fy, fz, d)
      fx = 0.; fy = 0.; fz = 0.
      call sgs_div(t11, t22, t33, t12, t13, t23, fx(:,:,kb:), fy(:,:,kb:), fz(:,:,kb:))
      call halo_xy(fx); call halo_xy(fy)
      call face_dot_centre(u, fx, v, fy, w, fz, vol_d)
      e1 = 0.; e2 = 0.
      do k = kb+1, ke-1
        do j = jb, je
          do i = ib, ie
            gi = zstart(1) + i - ib
            gj = zstart(2) + j - jb
            if (gi < 3 .or. gi > itot-2 .or. gj < 3 .or. gj > jtot-2) cycle
            e1 = max(e1, abs(d(i,j,k) - nuc*c**2))
            e2 = max(e2, abs(vol_d(i,j,k)))
          end do
        end do
      end do
      pass = e1 <= 1.e-11 .and. e2 <= 1.e-11
      if (.not. pass) write(*,'(A,I0,A,I0,2(A,ES10.3))') 'FAIL linear case ', icase, ' rank ', myid, &
                                                       ': div(F) err ', e1, ' u.D(u) ', e2
    end subroutine check_linear
  end function tests_tke_sgsflux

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

end module tests
