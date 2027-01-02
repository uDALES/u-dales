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
  public :: init_tests, exit_tests, tests_roundtrip, tests_zgrid_metrics, tests_sgs_statistics, tests_facet_flux
  public :: tests_sgs_oneeqn, tests_lstend, tests_thermo_levels, tests_mo_kernels, tests_basestate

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

  !> One-equation SGS TKE model (aligned with DALES dev 075ac4e modsubgrid.f90).
  !! Serial, on a synthetic stratified state; the closure and sources are called directly.
  !!   (a) closure: Kh/Km (molecular parts removed) is 1/Prandtl = 3 where dthvdz <= 0 and
  !!       ch1 + ch2*zlt/delta where dthvdz > 0, with zlt from grav/thvf(k) (not thvs);
  !!   (b) sources: no TKE source at kb, set explicitly (the work arrays are pre-filled
  !!       with garbage), and interior dissipation without the old factor 2, buoyancy
  !!       with grav/thvf(k);
  !!   (c) sources in the cells above horizontal Monin-Obukhov facets (iwallmom = 4,
  !!       modibmdata:mocell_*), set by hand here: a uniform kb plane and one cell above it,
  !!       so the only shear is the surface-layer one; the DALES first-level form with
  !!       mocell_dudz/dvdz and dthvdz; cells not in the list keep zero kb sources;
  !!   (d) a synthetic fully solid level k0 > kb (IIcs(k0) = 0, thvf(k0) = -999, the
  !!       avexy_ibm fill) with dthvdz > 0: neutral length scale, no buoyancy source,
  !!       everything finite (before the guard: sqrt of a negative number).
  !! The namelist must set loneeqn = .true. and ldelta = .false.; Prandtl must be 1/3 to
  !! full precision (the default).
  logical function tests_sgs_oneeqn()
    use modglobal,      only : ib, ie, jb, je, kb, ke, runmode, delta, grav, eps1, numol, &
                               prandtlmoli, pi
    use modfields,      only : initfields, u0, v0, w0, e120, e12p, dthvdz, thvf, IIcs
    use modsubgrid,     only : initsubgrid, closure, sources
    use modsubgriddata, only : ekm, ekh, zlt, sbshr, sbbuo, sbdiss, damp, loneeqn, ldelta, Prandtl, &
                               cn, cf, Rigc, alpha_kolm
    use modboundary,    only : initboundary
    use modibm,         only : initibm, createmasks
    use modibmdata,     only : nmocells, mocell_ijk, mocell_dudz, mocell_dvdz
    use initfac,        only : readfacetfiles
    use decomp_2d,      only : zstart
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan

    implicit none

    real, parameter :: tol = 1.e-10
    real, parameter :: dudz0 = 0.05, dvdz0 = -0.03, dthvdz0 = -0.01
    real :: kmt, kht, ratio, zexp, cm_l, ceps_l, ce1_l, ce2_l, expd, expb, exps, worst
    integer :: i, j, k, gi, nstable, nunstable, nlimited, k0, IIcs_save, n, ncell
    real :: thvf_save
    logical :: all_passed

    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_sgs_oneeqn: ONE-EQUATION SGS MODEL TEST'
      write(*, '(A)') '------------------------------------------------'
    end if

    call initfields
    call initboundary
    call initsubgrid
    call readfacetfiles
    call initibm
    call createmasks

    all_passed = .true.
    if ((.not. loneeqn) .or. ldelta .or. abs(1./Prandtl - 3.) > 1.e-12) then
      if (myid == 0) write(*,'(A)') 'FAIL namelist must set loneeqn, .not. ldelta and Prandtl = 1/3'
      tests_sgs_oneeqn = .false.
      return
    end if

    ! Synthetic stratified state.
    do k = kb, ke
      thvf(k) = 300. + 0.01*real(k)
    end do
    do k = lbound(e120,3), ubound(e120,3)
      do j = lbound(e120,2), ubound(e120,2)
        do i = lbound(e120,1), ubound(e120,1)
          gi = zstart(1) + i - 1
          e120(i,j,k) = 0.3 + 0.1*sin(0.7*real(gi) + 1.1*real(j) + 0.3*real(k))
          u0(i,j,k)   = 2. + 0.5*sin(0.37*real(gi) + 0.21*real(k))
          v0(i,j,k)   = -1. + 0.4*cos(0.29*real(j) + 0.17*real(k))
          w0(i,j,k)   = 0.1*sin(0.53*real(gi) - 0.41*real(j) + 0.11*real(k))
        end do
      end do
    end do
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          gi = zstart(1) + i - 1
          dthvdz(i,j,k) = 0.02*sin(1.3*real(gi) + 0.7*real(j) + 0.4*real(k))
        end do
      end do
    end do

    !----------------------------------------------------------------------
    ! (a) closure: Kh/Km and the stable length scale
    !----------------------------------------------------------------------
    call closure
    nstable = 0; nunstable = 0; nlimited = 0; worst = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          kmt = ekm(i,j,k) - numol
          kht = ekh(i,j,k) - numol*prandtlmoli
          ratio = kht / kmt
          if (dthvdz(i,j,k) <= 0.) then
            nunstable = nunstable + 1
            worst = max(worst, abs(zlt(i,j,k) - delta(i,k))/delta(i,k), abs(ratio - 3.))
          else
            nstable = nstable + 1
            zexp = min(delta(i,k), cn*e120(i,j,k)/sqrt(grav/thvf(k)*max(abs(dthvdz(i,j,k)),eps1)))
            if (zexp < delta(i,k)) nlimited = nlimited + 1
            worst = max(worst, abs(zlt(i,j,k) - zexp)/zexp, &
                        abs(ratio - (1. + (3. - 1.)*zlt(i,j,k)/delta(i,k))))
          end if
        end do
      end do
    end do
    if (myid == 0) write(*,'(A,3(1X,I0),1X,A,ES12.4)') 'closure cells unstable/stable/limited', &
         nunstable, nstable, nlimited, 'worst', worst
    if (worst > tol) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL closure Kh/Km or zlt, worst deviation', worst
      all_passed = .false.
    end if
    if (nunstable == 0 .or. nstable == 0 .or. nlimited == 0) then
      if (myid == 0) write(*,'(A)') 'FAIL closure test is vacuous (need unstable, stable and limited cells)'
      all_passed = .false.
    end if

    !----------------------------------------------------------------------
    ! (b) sources
    !----------------------------------------------------------------------
    sbshr(:,:,kb) = 1.e30; sbbuo(:,:,kb) = -1.e30; sbdiss(:,:,kb) = 1.e30
    e12p = 0.
    call sources
    worst = maxval(abs(e12p(ib:ie,jb:je,kb)))
    if (worst /= 0.) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL e12p(kb) is not zero', worst
      all_passed = .false.
    end if
    if (maxval(abs(e12p(ib:ie,jb:je,kb+1))) == 0.) then
      if (myid == 0) write(*,'(A)') 'FAIL e12p(kb+1) is zero: sources test is vacuous'
      all_passed = .false.
    end if

    ! interior dissipation and buoyancy, constants derived independently of initsubgrid
    cm_l   = cf / (2. * pi) * (1.5*alpha_kolm)**(-1.5)
    ceps_l = 2. * pi / cf * (1.5*alpha_kolm)**(-1.5)
    ce1_l  = cn**2 * (cm_l/Rigc - cm_l)
    ce2_l  = ceps_l - ce1_l
    worst = 0.
    do k = kb+1, ke
      do j = jb, je
        do i = ib, ie
          expd = -(ce1_l + ce2_l*zlt(i,j,k)/delta(i,k)) * e120(i,j,k)**2 / (2.*zlt(i,j,k))
          expb = -(ekh(i,j,k) - numol*prandtlmoli)*grav/thvf(k)*dthvdz(i,j,k)/(2.*e120(i,j,k))
          worst = max(worst, abs(sbdiss(i,j,k) - expd)/abs(expd), &
                      abs(sbbuo(i,j,k) - expb)/max(abs(expb), 1.e-30))
        end do
      end do
    end do
    if (myid == 0) write(*,'(A,ES12.4)') 'interior sbdiss/sbbuo worst relative deviation', worst
    if (worst > tol) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL interior sbdiss or sbbuo', worst
      all_passed = .false.
    end if

    !----------------------------------------------------------------------
    ! (c) cells above horizontal Monin-Obukhov facets: the west half of the kb plane and one
    !     cell at kb+3 (a roof), uniform state there so the only vertical shear is the MO one
    !----------------------------------------------------------------------
    if (nmocells /= 0) then
      if (myid == 0) write(*,'(A)') 'FAIL the test case must not have Monin-Obukhov facets'
      all_passed = .false.
    end if
    ncell = 0
    do j = jb, je
      do i = ib, ie
        if (i + zstart(1) - 1 <= (ie - ib + 1) / 2) ncell = ncell + 1
      end do
    end do
    ncell = ncell + 1
    allocate(mocell_ijk(ncell,3), mocell_dudz(ncell), mocell_dvdz(ncell))
    n = 0
    do j = jb, je
      do i = ib, ie
        if (i + zstart(1) - 1 <= (ie - ib + 1) / 2) then
          n = n + 1
          mocell_ijk(n,:) = (/ i, j, kb /)
        end if
      end do
    end do
    mocell_ijk(ncell,:) = (/ ib + 1, jb + 1, kb + 3 /)
    nmocells = ncell
    mocell_dudz = dudz0; mocell_dvdz = dvdz0
    u0(:,:,kb) = 3.; v0(:,:,kb) = -2.; w0(:,:,kb) = 0.; w0(:,:,kb+1) = 0.
    u0(:,:,kb+3) = 3.; v0(:,:,kb+3) = -2.; w0(:,:,kb+3) = 0.; w0(:,:,kb+4) = 0.
    dthvdz(:,:,kb) = dthvdz0
    dthvdz(:,:,kb+3) = dthvdz0
    call closure
    sbshr(:,:,kb) = 1.e30; sbbuo(:,:,kb) = -1.e30; sbdiss(:,:,kb) = 1.e30
    e12p = 0.
    call sources
    worst = 0.
    do n = 1, nmocells
      i = mocell_ijk(n,1); j = mocell_ijk(n,2); k = mocell_ijk(n,3)
      exps = (ekm(i,j,k) - numol)*(dudz0**2 + dvdz0**2)/(2.*e120(i,j,k)) &
           - (ekh(i,j,k) - numol*prandtlmoli)*grav/thvf(k)*dthvdz0/(2.*e120(i,j,k)) &
           - (ce1_l + ce2_l*zlt(i,j,k)/delta(i,k)) * e120(i,j,k)**2 / (2.*damp(i,j,k)*zlt(i,j,k))
      worst = max(worst, abs(e12p(i,j,k) - exps)/abs(exps))
    end do
    if (myid == 0) write(*,'(A,ES12.4)') 'MO-cell sources worst relative deviation', worst
    if (worst > tol) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL MO-cell sources', worst
      all_passed = .false.
    end if
    ! the east half of kb is not in the list: no source there
    worst = 0.
    do j = jb, je
      do i = ib, ie
        if (i + zstart(1) - 1 > (ie - ib + 1) / 2) worst = max(worst, abs(e12p(i,j,kb)))
      end do
    end do
    if (worst /= 0.) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL e12p(kb) outside the MO cells is not zero', worst
      all_passed = .false.
    end if
    nmocells = 0
    deallocate(mocell_ijk, mocell_dudz, mocell_dvdz)

    !----------------------------------------------------------------------
    ! (d) fully solid level: the grav/thvf guard
    !----------------------------------------------------------------------
    k0 = kb + 2
    IIcs_save = IIcs(k0); thvf_save = thvf(k0)
    IIcs(k0) = 0
    thvf(k0) = -999.
    dthvdz(:,:,k0) = 0.01
    call closure
    e12p = 0.
    call sources
    worst = 0.
    do j = jb, je
      do i = ib, ie
        worst = max(worst, abs(zlt(i,j,k0) - delta(i,k0))/delta(i,k0), abs(sbbuo(i,j,k0)))
        if (ieee_is_nan(zlt(i,j,k0)) .or. ieee_is_nan(ekm(i,j,k0)) .or. ieee_is_nan(ekh(i,j,k0)) &
            .or. ieee_is_nan(sbshr(i,j,k0)) .or. ieee_is_nan(sbdiss(i,j,k0)) &
            .or. ieee_is_nan(e12p(i,j,k0))) worst = huge(1.)
      end do
    end do
    IIcs(k0) = IIcs_save; thvf(k0) = thvf_save
    if (myid == 0) write(*,'(A,ES12.4)') 'fully solid level guard worst deviation', worst
    if (worst > tol) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL fully solid level guard', worst
      all_passed = .false.
    end if

    if (all_passed .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'ALL TESTS PASSED: tests_sgs_oneeqn'
      write(*, '(A)') '================================================'
    else if ((.not. all_passed) .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'TESTS FAILED: tests_sgs_oneeqn'
      write(*, '(A)') '================================================'
    end if

    tests_sgs_oneeqn = all_passed

  end function tests_sgs_oneeqn

  !> Large-scale subsidence (modforces:lstend) against DALES dev 075ac4e lstend, cell by
  !! cell. thl0, qt0, sv0(:,:,:,1), u0 and v0 vary in x and z, whls changes sign with
  !! height, lmomsubs is on and the horizontal large-scale gradients are zero, so the
  !! tendency is the upwind subsidence term only:
  !!   whls(k+1) < 0:     -whls(k+1)*(phi(k+1) - phi(k))/dzh(k+1)
  !!   else, k > kb:      -whls(k)  *(phi(k)   - phi(k-1))/dzh(k)
  !!   else, k = kb:      0 (mean ascent neglected at the first level)
  !! Two passes with opposite whls cover both kb rules. A slab-mean stencil fails the
  !! test, because the fields vary in x. The namelist must set nsv >= 1.
  logical function tests_lstend()
    use modglobal, only : ib, ie, jb, je, kb, ke, dzh, nsv, lmomsubs, itot, runmode, pi
    use modfields, only : initfields, thl0, qt0, sv0, u0, v0, thlp, qtp, svp, up, vp, whls, &
                          u0av, v0av
    use modforces, only : lstend
    use modmpi,    only : mpi_max
    use decomp_2d, only : zstart

    implicit none

    real, parameter :: tol = 1.e-12
    integer :: i, j, k, gi, ipass, n, ndown, nup, nkb
    real :: worst, scale, sgn, e, s, xvar, loc(2), glob(2)
    logical :: all_passed, lmomsubs_save
    real, allocatable :: expt(:,:,:,:), got(:,:,:,:), phi(:,:,:,:)

    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_lstend: LOCAL-FIELD SUBSIDENCE TEST'
      write(*, '(A)') '------------------------------------------------'
    end if

    call initfields
    all_passed = .true.
    if (nsv < 1) then
      if (myid == 0) write(*,'(A)') 'FAIL namelist must set nsv >= 1'
      tests_lstend = .false.
      return
    end if
    lmomsubs_save = lmomsubs
    lmomsubs = .true.
    u0av = 0.; v0av = 0.

    do k = lbound(thl0,3), ubound(thl0,3)
      do j = lbound(thl0,2), ubound(thl0,2)
        do i = lbound(thl0,1), ubound(thl0,1)
          gi = zstart(1) + i - 1
          s = sin(2.*pi*real(gi)/real(itot))
          thl0(i,j,k) = 290. + 0.004*real(k) + 0.3*s*cos(0.2*real(k)) + 0.01*real(j)
          qt0(i,j,k)  = 1.e-2 - 2.e-5*real(k) + 1.e-4*s*sin(0.3*real(k))
          u0(i,j,k)   = 5. + 0.05*real(k) + 0.8*s*cos(0.15*real(k))
          v0(i,j,k)   = -2. + 0.03*real(k) - 0.6*s*sin(0.25*real(k) + 0.1*real(j))
        end do
      end do
    end do
    do k = lbound(sv0,3), ubound(sv0,3)
      do j = lbound(sv0,2), ubound(sv0,2)
        do i = lbound(sv0,1), ubound(sv0,1)
          gi = zstart(1) + i - 1
          s = sin(2.*pi*real(gi)/real(itot))
          sv0(i,j,k,1) = 1. + 0.02*real(k) + 0.5*s*cos(0.35*real(k))
        end do
      end do
    end do

    allocate(expt(ib:ie,jb:je,kb:ke,5), got(ib:ie,jb:je,kb:ke,5), phi(ib:ie,jb:je,kb-1:ke+1,5))
    phi(:,:,:,1) = thl0(ib:ie,jb:je,kb-1:ke+1)
    phi(:,:,:,2) = qt0 (ib:ie,jb:je,kb-1:ke+1)
    phi(:,:,:,3) = sv0 (ib:ie,jb:je,kb-1:ke+1,1)
    phi(:,:,:,4) = u0  (ib:ie,jb:je,kb-1:ke+1)
    phi(:,:,:,5) = v0  (ib:ie,jb:je,kb-1:ke+1)

    ndown = 0; nup = 0; nkb = 0; worst = 0.; xvar = 0.
    do ipass = 1, 2
      sgn = merge(1., -1., ipass == 1)
      ! descent aloft and ascent below (pass 1), the opposite in pass 2; zero at one level
      do k = lbound(whls,1), ubound(whls,1)
        whls(k) = sgn * 0.01 * real((kb + ke)/2 - k) / real(ke - kb + 1)
      end do
      thlp = 0.; qtp = 0.; svp = 0.; up = 0.; vp = 0.
      call lstend
      got(:,:,:,1) = thlp(ib:ie,jb:je,kb:ke)
      got(:,:,:,2) = qtp (ib:ie,jb:je,kb:ke)
      got(:,:,:,3) = svp (ib:ie,jb:je,kb:ke,1)
      got(:,:,:,4) = up  (ib:ie,jb:je,kb:ke)
      got(:,:,:,5) = vp  (ib:ie,jb:je,kb:ke)
      do k = kb, ke
        if (whls(k+1) < 0.) then
          ndown = ndown + 1
          expt(:,:,k,:) = -whls(k+1) * (phi(:,:,k+1,:) - phi(:,:,k,:)) / dzh(k+1)
        else if (k > kb) then
          nup = nup + 1
          expt(:,:,k,:) = -whls(k) * (phi(:,:,k,:) - phi(:,:,k-1,:)) / dzh(k)
        else
          nkb = nkb + 1
          expt(:,:,k,:) = 0.
        end if
      end do
      do n = 1, 5
        scale = max(maxval(abs(expt(:,:,:,n))), tiny(1.))
        e = maxval(abs(got(:,:,:,n) - expt(:,:,:,n))) / scale
        worst = max(worst, e)
        xvar = max(xvar, maxval(abs(got(ie,jb,:,n) - got(ib,jb,:,n))) / scale)
      end do
    end do
    loc = (/worst, xvar/)
    call MPI_ALLREDUCE(loc, glob, 2, MY_REAL, MPI_MAX, comm3d, mpierr)
    worst = glob(1); xvar = glob(2)
    lmomsubs = lmomsubs_save
    deallocate(expt, got, phi)

    if (myid == 0) write(*,'(A,3(1X,I0),1X,A,ES12.4,1X,A,ES12.4)') &
         'lstend levels descent/ascent/kb-ascent', ndown, nup, nkb, &
         'worst relative deviation', worst, 'x variation', xvar
    if (worst > tol) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL lstend differs from the DALES upwind formula', worst
      all_passed = .false.
    end if
    if (ndown == 0 .or. nup == 0 .or. nkb == 0 .or. xvar < 1.e-3) then
      if (myid == 0) write(*,'(A)') 'FAIL lstend test is vacuous (need descent, ascent, kb ascent, x variation)'
      all_passed = .false.
    end if

    if (all_passed .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'ALL TESTS PASSED: tests_lstend'
      write(*, '(A)') '================================================'
    else if ((.not. all_passed) .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'TESTS FAILED: tests_lstend'
      write(*, '(A)') '================================================'
    end if

    tests_lstend = all_passed

  end function tests_lstend

  !> Saturation adjustment at full and half levels (#403). thermodynamics is called on a
  !! saturated state that varies in x and z; then ql0(k) must be the one-step adjustment
  !! of thl0(k), qt0(k) at the pressure that thermo saw (presf/exnf before the call), and
  !! ql0h(k) that of thl0h(k), qt0h(k) at presh/exnh (thermo runs after diagfld and
  !! calc_halflev for the half levels). Before #403 ql0(k) held the ql of level k+1.
  !! The namelist must set lmoist = .true. and lqlnr = .false. (the default).
  logical function tests_thermo_levels()
    use modglobal,  only : ib, ie, jb, je, kb, ke, kh, runmode, lmoist, timee, itot, pi, &
                           es0, at, bt, rd, rv, rlv, cp, tmelt
    use modfields,  only : initfields, thl0, qt0, ql0, thl0h, qt0h, ql0h, presf, presh, exnf, exnh
    use modthermodynamics, only : initthermodynamics, thermodynamics, lqlnr
    use modbasestate, only : initbasestate
    use modmpi,     only : mpi_max, mpi_min
    use modboundary, only : initboundary
    use modibm,     only : initibm, createmasks
    use initfac,    only : readfacetfiles
    use decomp_2d,  only : zstart

    implicit none

    real, parameter :: tol = 1.e-12
    integer :: i, j, k, gi, nsat_f, nsat_h
    real :: s, worst_f, worst_h, qlmax, loc(4), glob(4)
    real, allocatable :: pf(:), ef(:), thlprof(:), qtprof(:)
    logical :: all_passed

    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_thermo_levels: SATURATION ADJUSTMENT LEVELS'
      write(*, '(A)') '------------------------------------------------'
    end if

    call initfields
    call initboundary
    call initthermodynamics
    call readfacetfiles
    call initibm
    call createmasks

    all_passed = .true.
    if ((.not. lmoist) .or. lqlnr) then
      if (myid == 0) write(*,'(A)') 'FAIL namelist must set lmoist = .true. and lqlnr = .false.'
      tests_thermo_levels = .false.
      return
    end if

    ! saturated mixed layer with a lapse in thl and a dip in qt; varies in x
    do k = lbound(thl0,3), ubound(thl0,3)
      do j = lbound(thl0,2), ubound(thl0,2)
        do i = lbound(thl0,1), ubound(thl0,1)
          gi = zstart(1) + i - 1
          s = sin(2.*pi*real(gi)/real(itot))
          thl0(i,j,k) = 287. + 0.004*real(k) + 0.05*s
          qt0(i,j,k)  = 1.2e-2 - 1.e-5*real(k) + 2.e-4*s
        end do
      end do
    end do
    ! the base state that readinitfiles would build from prof.inp: the slab means of this state
    allocate(thlprof(kb:ke), qtprof(kb:ke))
    do k = kb, ke
      thlprof(k) = 287. + 0.004*real(k)
      qtprof(k)  = 1.2e-2 - 1.e-5*real(k)
    end do
    call initbasestate(thlprof, qtprof)
    deallocate(thlprof, qtprof)

    timee = 0.
    call thermodynamics            ! sets presf/exnf (diagfld) for the next call
    timee = 1.                     ! no extra diagfld before thermo
    allocate(pf(kb:ke+kh), ef(kb:ke+kh))
    pf = presf; ef = exnf
    call thermodynamics

    worst_f = 0.; worst_h = 0.; nsat_f = 0; nsat_h = 0; qlmax = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          s = ql_ref(thl0(i,j,k), qt0(i,j,k), pf(k), ef(k))
          if (s > 0.) nsat_f = nsat_f + 1
          qlmax = max(qlmax, s)
          worst_f = max(worst_f, abs(ql0(i,j,k) - s))
          ! the floor half level kb included: it holds the first full level (#299)
          s = ql_ref(thl0h(i,j,k), qt0h(i,j,k), presh(k), exnh(k))
          if (s > 0.) nsat_h = nsat_h + 1
          worst_h = max(worst_h, abs(ql0h(i,j,k) - s))
        end do
      end do
    end do
    loc = (/worst_f, worst_h, qlmax, real(min(nsat_f, nsat_h))/)
    call MPI_ALLREDUCE(loc(1:3), glob(1:3), 3, MY_REAL, MPI_MAX, comm3d, mpierr)
    call MPI_ALLREDUCE(loc(4), glob(4), 1, MY_REAL, MPI_MIN, comm3d, mpierr)
    worst_f = glob(1) / max(glob(3), tiny(1.)); worst_h = glob(2) / max(glob(3), tiny(1.))
    deallocate(pf, ef)

    if (myid == 0) write(*,'(A,ES12.4,1X,A,ES12.4,1X,A,ES12.4,1X,A,1X,I0)') &
         'ql0 full-level worst', worst_f, 'ql0h half-level worst', worst_h, 'max ql', glob(3), &
         'min saturated cells', nint(glob(4))
    if (worst_f > tol) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL ql0 does not match thl0/qt0 at the same level', worst_f
      all_passed = .false.
    end if
    if (worst_h > tol) then
      if (myid == 0) write(*,'(A,ES12.4)') 'FAIL ql0h does not match thl0h/qt0h at the same level', worst_h
      all_passed = .false.
    end if
    if (glob(4) < 1. .or. glob(3) < 1.e-4) then
      if (myid == 0) write(*,'(A)') 'FAIL thermo levels test is vacuous (state not saturated)'
      all_passed = .false.
    end if

    if (all_passed .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'ALL TESTS PASSED: tests_thermo_levels'
      write(*, '(A)') '================================================'
    else if ((.not. all_passed) .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'TESTS FAILED: tests_thermo_levels'
      write(*, '(A)') '================================================'
    end if
    tests_thermo_levels = all_passed

  contains

    !> uDALES modthermodynamics:thermo, one linearised step (lqlnr = .false.)
    real function ql_ref(thl, qt, p, exn)
      real, intent(in) :: thl, qt, p, exn
      real :: tl, es, qsl, b1, qs
      tl  = thl*exn
      es  = es0*exp(at*(tl-tmelt)/(tl-bt))
      qsl = rd/rv*es/(p-(1-rd/rv)*es)
      b1  = rlv**2/(tl**2*cp*rv)
      qs  = qsl*(1.+b1*qt)/(1.+b1*qsl)
      ql_ref = max(qt-qs, 0.)
    end function ql_ref

  end function tests_thermo_levels

  !> Hydrostatic base state (modbasestate) and the pressure column that thermodynamics builds
  !! on it (runmode TEST_BASESTATE; #299, #302). No prof.inp profile enters: the test supplies
  !! its own. The namelist must set lmoist = .true.
  !!   (a) uniform dry column: pf_b, ph_b equal the closed form
  !!       p(z) = (ps**(rd/cp) - grav*pref0**(rd/cp)*z/(cp*thv))**(cp/rd), ph_b(kb) = ps exactly;
  !!   (b) stratified column with humidity: thv_b = thl*(1 + (rv/rd - 1)*qt), pressures equal the
  !!       running sums of the layer steps, the Exner functions match the pressures;
  !!   (c) thermodynamics on fields equal to these profiles: presf, presh, exnf, exnh, thvf are
  !!       the base state, rhof > 0, and the floor half level holds the first full level
  !!       (thl0h(kb) = thl0(kb), qt0h(kb) = qt0(kb)), not a namelist value;
  !!   (d) the two lowest levels made solid (the masks set by hand, unrelated values in the solid
  !!       cells): the anchor moves to kps = kb + 2, ph_b(kps) = ps, the column below continues
  !!       the same steps downward, and thermodynamics again returns the base state at every
  !!       level, with nothing of the -999 fill of the slab averages or of the solid-cell values;
  !!   (e) the air 5 K warmer than the base state above the solid levels: presh(kps) = ps still,
  !!       and the half cell above it is integrated with the slab mean of level kps, not with the
  !!       base state.
  logical function tests_basestate()
    use modglobal,  only : ib, ie, jb, je, kb, ke, kh, runmode, lmoist, timee, zf, zh, dzf, dzh, &
                           grav, cp, rd, rv, pref0
    use modfields,  only : initfields, thl0, qt0, ql0, thl0h, qt0h, presf, presh, exnf, exnh, rhof, &
                           thvf, thvh, IIc, IIcs, IIw, IIws
    use modbasestate, only : ps
    use modbasestate, only : initbasestate, exitbasestate, kps, thl_b, qt_b, thv_b, thvh_b, pf_b, ph_b, &
                             exnf_b, exnh_b
    use modthermodynamics, only : initthermodynamics, thermodynamics
    use modmpi,     only : mpi_max
    use modboundary, only : initboundary
    use modibm,     only : initibm, createmasks
    use initfac,    only : readfacetfiles
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

    implicit none

    real, parameter :: tol = 1.e-12, thv0 = 290., dthl = 5.
    integer, parameter :: nsolid = 2
    real, allocatable :: thlprof(:), qtprof(:)
    real :: rdocp, c, sumf, sumh, loc(2), glob(2), thv_warm
    integer :: k, nfail

    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_basestate: HYDROSTATIC BASE STATE'
      write(*, '(A)') '------------------------------------------------'
    end if

    call initfields
    call initboundary
    call initthermodynamics
    call readfacetfiles
    call initibm
    call createmasks

    nfail = 0
    if (.not. lmoist) then
      if (myid == 0) write(*,'(A)') 'FAIL namelist must set lmoist = .true.'
      tests_basestate = .false.
      return
    end if
    if (any(IIcs(kb:ke) == 0) .or. (ke - kb < 2*nsolid + 2)) then
      if (myid == 0) write(*,'(A)') 'FAIL the test case must have fluid cells at every level and at least 6 levels'
      tests_basestate = .false.
      return
    end if

    rdocp = rd/cp
    c     = grav*(pref0**rdocp)/cp
    allocate(thlprof(kb:ke), qtprof(kb:ke))

    ! ---- (a) uniform dry column
    thlprof = thv0
    qtprof  = 0.
    call initbasestate(thlprof, qtprof)
    call expect_true(kps == kb, 'a: anchor at kb when the first level holds fluid')
    call expect_true(ph_b(kb) == ps, 'a: ph_b(kb) is ps')
    do k = kb, ke + kh
      call expect_close(pf_b(k), (ps**rdocp - c*zf(k)/thv0)**(1./rdocp), 'a: pf_b closed form')
      call expect_close(ph_b(k), (ps**rdocp - c*zh(k)/thv0)**(1./rdocp), 'a: ph_b closed form')
    end do

    ! ---- (b) stratified column with humidity, unsaturated
    do k = kb, ke
      thlprof(k) = 288. + 0.005*zf(k)
      qtprof(k)  = 5.e-3 - 2.e-6*zf(k)
    end do
    call initbasestate(thlprof, qtprof)
    call check_column('b')

    ! ---- (c) thermodynamics on fields equal to the profiles
    call set_fields(0.)
    timee = 0.
    call thermodynamics
    call check_runtime_column('c')
    loc(1) = maxval(abs(thl0h(ib:ie,jb:je,kb) - thl0(ib:ie,jb:je,kb)))
    loc(2) = maxval(abs(qt0h(ib:ie,jb:je,kb) - qt0(ib:ie,jb:je,kb)))
    call MPI_ALLREDUCE(loc, glob, 2, MY_REAL, MPI_MAX, comm3d, mpierr)
    call expect_true(glob(1) == 0., 'c: thl0h(kb) is thl0(kb)')
    call expect_true(glob(2) == 0., 'c: qt0h(kb) is qt0(kb)')

    ! ---- (d) two solid levels on the floor. A w-point is solid when a cell next to it is.
    IIc(:,:,kb:kb+nsolid-1) = 0
    IIcs(kb:kb+nsolid-1)    = 0
    IIw(:,:,kb:kb+nsolid)   = 0
    IIws(kb:kb+nsolid)      = 0
    call initbasestate(thlprof, qtprof)
    call expect_true(kps == kb + nsolid, 'd: anchor at the lowest level with fluid cells')
    call expect_true(ph_b(kps) == ps, 'd: ph_b(kps) is ps')
    call check_column('d')
    call set_fields(0.)
    call thermodynamics
    call check_runtime_column('d')
    do k = kb, kb + nsolid
      call expect_close(thvh(k), thvh_b(k), 'd: thvh at a level without fluid w-points')
    end do

    ! ---- (e) warmer air above the solid levels
    call set_fields(dthl)
    call thermodynamics
    thv_warm = (thl_b(kps) + dthl)*(1. + (rv/rd - 1.)*qt_b(kps))
    call expect_true(presh(kps) == ps, 'e: presh(kps) is ps')
    call expect_close(presf(kps), (ps**rdocp - c*(zf(kps) - zh(kps))/thv_warm)**(1./rdocp), &
                      'e: half cell above the anchor uses the slab mean of its level')
    call expect_close(presh(kps+1), (ps**rdocp - c*dzf(kps)/thv_warm)**(1./rdocp), &
                      'e: first half-level step uses the slab mean of level kps')
    do k = kb, kps - 1
      call expect_close(thvf(k), thv_b(k), 'e: thvf at a level without fluid cells')
      call expect_true(presf(k) > presf(k+1) .and. presh(k) > presh(k+1), 'e: pressure decreases upward below the anchor')
    end do
    do k = kb, ke
      call expect_true(ieee_is_finite(rhof(k)) .and. rhof(k) > 0.5 .and. rhof(k) < 2., 'e: rhof in range')
    end do

    call exitbasestate
    deallocate(thlprof, qtprof)

    if (myid == 0) then
      if (nfail == 0) then
        write(*, '(A)') '------------------------------------------------'
        write(*, '(A)') 'ALL TESTS PASSED: tests_basestate'
        write(*, '(A)') '================================================'
      else
        write(*, '(A)') '------------------------------------------------'
        write(*, '(A,I0,A)') 'TESTS FAILED: tests_basestate (', nfail, ' checks)'
        write(*, '(A)') '================================================'
      end if
    end if
    tests_basestate = (nfail == 0)

  contains

    !> thl0, qt0 equal to the base profiles plus dth at the fluid levels; values unrelated to
    !! the profiles in the solid cells, as the solver has there.
    subroutine set_fields(dth)
      real, intent(in) :: dth
      integer :: kk
      ql0 = 0.
      do kk = lbound(thl0,3), ubound(thl0,3)
        thl0(:,:,kk) = thl_b(min(max(kk, kb), ke)) + dth
        qt0(:,:,kk)  = qt_b(min(max(kk, kb), ke))
      end do
      do kk = kb, ke
        if (IIcs(kk) == 0) then
          thl0(:,:,kk) = 250.
          qt0(:,:,kk)  = 0.
        end if
      end do
    end subroutine set_fields

    !> The base-state column against the running sums of its layer steps, from the anchor
    !! upward and downward, and the Exner functions against the pressures.
    subroutine check_column(tag)
      character(*), intent(in) :: tag
      do k = kb, ke + kh
        call expect_close(thv_b(k), thl_b(k)*(1. + (rv/rd - 1.)*qt_b(k)), tag//': thv_b')
        if (k > kb) call expect_close(thvh_b(k), &
             (thl_b(k)*dzf(k-1) + thl_b(k-1)*dzf(k))/(2.*dzh(k)) &
             *(1. + (rv/rd - 1.)*(qt_b(k)*dzf(k-1) + qt_b(k-1)*dzf(k))/(2.*dzh(k))), tag//': thvh_b')
      end do
      sumh = ps**rdocp
      sumf = ps**rdocp - c*(zf(kps) - zh(kps))/thv_b(kps)
      do k = kps, ke + kh
        if (k > kps) then
          sumh = sumh - c*dzf(k-1)/thv_b(k-1)
          sumf = sumf - c*dzh(k)/thvh_b(k)
        end if
        call expect_close(ph_b(k), sumh**(1./rdocp), tag//': ph_b running sum')
        call expect_close(pf_b(k), sumf**(1./rdocp), tag//': pf_b running sum')
      end do
      sumh = ps**rdocp
      sumf = ps**rdocp - c*(zf(kps) - zh(kps))/thv_b(kps)
      do k = kps - 1, kb, -1
        sumh = sumh + c*dzf(k)/thv_b(k)
        sumf = sumf + c*dzh(k+1)/thvh_b(k+1)
        call expect_close(ph_b(k), sumh**(1./rdocp), tag//': ph_b running sum below the anchor')
        call expect_close(pf_b(k), sumf**(1./rdocp), tag//': pf_b running sum below the anchor')
      end do
      do k = kb, ke + kh
        call expect_close(exnf_b(k), (pf_b(k)/pref0)**rdocp, tag//': exnf_b')
        call expect_close(exnh_b(k), (ph_b(k)/pref0)**rdocp, tag//': exnh_b')
        if (k > kb) call expect_true(pf_b(k) < pf_b(k-1) .and. ph_b(k) < ph_b(k-1), tag//': pressure decreases upward')
      end do
    end subroutine check_column

    !> The column thermodynamics diagnosed against the base state, at every level.
    subroutine check_runtime_column(tag)
      character(*), intent(in) :: tag
      loc(1) = maxval(ql0(ib:ie,jb:je,kb:ke)*IIc(ib:ie,jb:je,kb:ke))
      call MPI_ALLREDUCE(loc(1), glob(1), 1, MY_REAL, MPI_MAX, comm3d, mpierr)
      call expect_true(glob(1) == 0., tag//': test state is unsaturated')
      do k = kb, ke + kh
        call expect_close(presf(k), pf_b(k), tag//': presf is the base state')
        call expect_close(presh(k), ph_b(k), tag//': presh is the base state')
        call expect_close(exnf(k), exnf_b(k), tag//': exnf is the base state')
        call expect_close(exnh(k), exnh_b(k), tag//': exnh is the base state')
        call expect_close(thvf(k), thv_b(k), tag//': thvf is the base state')
        call expect_true(ieee_is_finite(thvh(k)) .and. thvh(k) > 200., tag//': thvh defined')
      end do
      do k = kb, ke
        call expect_close(rhof(k), pf_b(k)/(rd*thv_b(k)*exnf_b(k)), tag//': rhof')
      end do
    end subroutine check_runtime_column

    subroutine expect_close(got, want, label)
      real, intent(in) :: got, want
      character(*), intent(in) :: label
      if (.not. (abs(got - want) <= tol*abs(want))) then
        nfail = nfail + 1
        if (myid == 0) write(*,'(A,A,A,I0,2(A,ES23.15))') 'FAIL basestate ', label, ' at k=', k, ': got', got, ' expected', want
      end if
    end subroutine expect_close

    subroutine expect_true(condition, label)
      logical, intent(in) :: condition
      character(*), intent(in) :: label
      if (.not. condition) then
        nfail = nfail + 1
        if (myid == 0) write(*,'(A,A,A,I0)') 'FAIL basestate ', label, ' at k=', k
      end if
    end subroutine expect_true

  end function tests_basestate

  !> Monin-Obukhov surface-layer kernels of modsurface (runmode TEST_MO_KERNELS), no fields needed:
  !!  - psim, psih at fixed zeta against Businger-Dyer (unstable, with the Paulson integrals) and
  !!    Beljaars-Holtslag 1991 (stable); reference values from the textbook expressions evaluated
  !!    independently in double precision (Python math, exact pi);
  !!  - phim, phih: Businger-Dyer, linear stable branch, cap at zeta >= 1;
  !!  - mo_local_update (the per-section surface of iwallmom = 4) iterated to its fixed point:
  !!    neutral u* = kappa |U| / ln(z1/z0); unstable u* = kappa |U| / (ln(z1/z0) - psim(z1/L)
  !!    + psim(z0/L)) with L = -u*^3 tskin / (kappa g w'thl') (dry), the flux-defined Obukhov
  !!    length; prescribed u* (ustin); the u* >= 0.01 floor;
  !!  - calc_obl_iter: for Ri_b of known L (rib_from_obl) the Newton iteration returns that L
  !!    (to its 1e-4 stopping criterion), neutral Ri_b = 0 gives the 1e6 sentinel, and the sign of
  !!    L follows the sign of Ri_b.
  logical function tests_mo_kernels()
    use modglobal,  only : runmode, fkar, grav, rv, rd
    use modsurface, only : psim, psih, phim, phih, calc_obl_iter, rib_from_obl, mo_local_update, mo_presc_tskin_update
    implicit none

    real, parameter :: ztab(6)  = (/ -2., -0.5, -0.01, 0.1, 1., 5. /)
    real, parameter :: psim_ref(6) = (/ 1.4946911231395577, 0.7933591213265179, 0.038145920788543286, &
                                        -0.4919411586308229, -4.282286443443776, -13.448066064354387 /)
    real, parameter :: psih_ref(6) = (/ 2.431178931723096, 1.3862943611198904, 0.07558646787399062, &
                                        -0.4935897548853774, -4.433943858003452, -16.468618728707632 /)
    ! psim carries pi to 9 digits as in DALES: 2e-9 offset, which cancels in the differences used
    real, parameter :: tol_psi = 1.e-7
    real, parameter :: ltrue(6) = (/ -200., -20., -2., 2., 20., 200. /)
    real, parameter :: z1 = 10., z0 = 1.e-3, z0h = 1.e-4, tskin = 300., ucomp = 5.
    integer :: n
    real :: e, dthv, thl, ustar, expect, lnum, rib, obl, ts, qs, cs, csu, cm, es, eu, ef
    logical :: all_passed

    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_mo_kernels: MONIN-OBUKHOV SURFACE-LAYER KERNELS'
      write(*, '(A)') '------------------------------------------------'
    end if
    all_passed = .true.

    ! stability functions against the reference values
    e = 0.
    do n = 1, size(ztab)
      e = max(e, abs(psim(ztab(n)) - psim_ref(n)), abs(psih(ztab(n)) - psih_ref(n)))
    end do
    if (myid == 0) write(*, '(A,ES12.4)') 'psim/psih worst deviation from reference', e
    if (e > tol_psi) call report_fail('psim/psih deviate from Businger-Dyer / Beljaars-Holtslag')

    ! gradient functions
    e = max(abs(phim(-1.) - 17.**(-0.25)), abs(phih(-1.) - 17.**(-0.5)), abs(phim(0.) - 1.), abs(phih(0.) - 1.), &
            abs(phim(0.5) - 3.5), abs(phih(0.5) - 3.5), abs(phim(1.) - 6.), abs(phih(2.) - 6.), abs(phim(7.) - 6.))
    if (myid == 0) write(*, '(A,ES12.4)') 'phim/phih worst deviation from reference', e
    if (e > 1.e-12) call report_fail('phim/phih deviate from the Businger-Dyer values')

    ! mo_local_update at its fixed point (fixed air state, as for a steady laminar first level)
    ! neutral: zero fluxes, L -> 1e6, u* = kappa |U| / ln(z1/z0) up to psim(z1/1e6) ~ 5e-6
    call iterate(290., 5.e-3, ucomp, 0., 0., 0.)
    expect = fkar * ucomp / log(z1 / z0)
    e = abs(ustar / expect - 1.)
    if (myid == 0) write(*, '(A,ES12.4,A,ES12.4)') 'mo_local_update neutral: u* rel error', e, ', L', obl
    if (e > 1.e-5 .or. obl /= 1.e6) call report_fail('mo_local_update neutral u* is not kappa |U| / ln(z1/z0)')
    ! unstable, dry: w'thl' = 0.1 K m/s upward
    call iterate(290., 0., ucomp, 0.1, 0., 0.)
    expect = fkar * ucomp / (log(z1 / z0) - psim(z1 / obl) + psim(z0 / obl))
    e = abs(ustar / expect - 1.)
    lnum = -ustar**3 * ts / (fkar * grav * 0.1)
    if (myid == 0) write(*, '(A,ES12.4,A,ES12.4,A,2ES12.4)') 'mo_local_update unstable: u* rel error', e, &
                                                     ', L rel error', abs(obl / lnum - 1.), ', L, u*', obl, ustar
    if (e > 1.e-6) call report_fail('mo_local_update unstable u* is not kappa |U| / (ln - psim(z1/L) + psim(z0/L))')
    if (obl >= 0. .or. abs(obl / lnum - 1.) > 1.e-3) &
      call report_fail('mo_local_update unstable L is not the flux Obukhov length -u*^3 thv / (kappa g wthv)')
    ! prescribed u*, and the floors
    call iterate(290., 0., ucomp, 0.1, 0., 0.28)
    if (ustar /= 0.28) call report_fail('mo_local_update: ustin > 0 must prescribe u*')
    call iterate(290., 0., 0.05, 0., 0., 0.)
    if (ustar /= 1.e-2) call report_fail('mo_local_update: u* floor of 0.01 m/s')

    ! Obukhov length iteration: round trip from the Ri_b of a known L (first guess as in the solver)
    e = 0.
    do n = 1, size(ltrue)
      rib  = rib_from_obl(z1, ltrue(n), z0h, z0)
      dthv = rib * ucomp**2 * tskin / (grav * z1)
      lnum = calc_obl_iter(tskin + dthv, 0., tskin, 0., z1, z0, z0h, ucomp, 0., -0.1)
      e = max(e, abs(lnum / ltrue(n) - 1.))
    end do
    if (myid == 0) write(*, '(A,ES12.4)') 'calc_obl_iter worst relative error of L', e
    if (e > 2.e-3) call report_fail('calc_obl_iter does not recover L from its bulk Richardson number')
    lnum = calc_obl_iter(tskin, 0., tskin, 0., z1, z0, z0h, ucomp, 0., -0.1)
    if (lnum /= 1.e6) call report_fail('calc_obl_iter: neutral Ri_b = 0 must give L = 1e6')
    thl = tskin + 1.
    lnum = calc_obl_iter(thl, 0., tskin, 0., z1, z0, z0h, ucomp, 0., -0.1)
    if (lnum <= 0.) call report_fail('calc_obl_iter: warm air over a cold surface must be stable (L > 0)')
    lnum = calc_obl_iter(tskin - 1., 0., tskin, 0., z1, z0, z0h, ucomp, 0., -0.1)
    if (lnum >= 0.) call report_fail('calc_obl_iter: cold air over a warm surface must be unstable (L < 0)')

    ! mo_presc_tskin_update (DALES isurf 2, iwalltemp = 2): one update from the cold start L = -0.1
    ! on the air state whose Ri_b belongs to a known L. L is recovered (as calc_obl_iter above),
    ! Cs and u* are the drag coefficients of that L, and the fluxes they give close the flux
    ! definition of L: -u*^3 tskin / (kappa g Cs U (tskin - thl)) = L (an identity of the
    ! Ri_b - L relation, so only the iteration tolerance 1e-4 remains).
    e = 0.; es = 0.; eu = 0.; ef = 0.
    do n = 1, size(ltrue)
      rib  = rib_from_obl(z1, ltrue(n), z0h, z0)
      dthv = rib * ucomp**2 * tskin / (grav * z1)
      obl  = -0.1
      call mo_presc_tskin_update(tskin + dthv, 0., ucomp, z1, z0, z0h, tskin, 0., 0., obl, ustar, cs, csu)
      cm = fkar**2 / (log(z1/z0) - psim(z1/obl) + psim(z0/obl))**2
      expect = fkar**2 / (log(z1/z0) - psim(z1/obl) + psim(z0/obl)) / (log(z1/z0h) - psih(z1/obl) + psih(z0h/obl))
      e  = max(e, abs(obl / ltrue(n) - 1.))
      es = max(es, abs(cs / expect - 1.), abs(csu / (expect * ucomp) - 1.))
      eu = max(eu, abs(ustar / (sqrt(cm) * ucomp) - 1.))
      lnum = -ustar**3 * tskin / (fkar * grav * csu * (tskin - (tskin + dthv)))
      ef = max(ef, abs(lnum / obl - 1.))
    end do
    if (myid == 0) write(*, '(A,4ES12.4)') 'mo_presc_tskin_update worst rel. error of L, Cs, u*, flux L', e, es, eu, ef
    if (e > 2.e-3) call report_fail('mo_presc_tskin_update does not recover L from the bulk Richardson number')
    if (es > 1.e-6 .or. eu > 1.e-6) call report_fail('mo_presc_tskin_update: Cs, u* are not the drag coefficients of L')
    if (ef > 2.e-3) call report_fail('mo_presc_tskin_update: fluxes do not close the flux definition of L')
    obl = -0.1
    call mo_presc_tskin_update(tskin, 0., ucomp, z1, z0, z0h, tskin, 0., 0., obl, ustar, cs, csu)
    if (obl /= 1.e6 .or. abs(ustar / (fkar * ucomp / log(z1 / z0)) - 1.) > 1.e-5) &
      call report_fail('mo_presc_tskin_update neutral: L = 1e6 and the log-law u*')
    obl = -0.1
    call mo_presc_tskin_update(tskin - 1., 0., 0.05, z1, z0, z0h, tskin, 0., 0., obl, ustar, cs, csu)
    if (abs(csu / (cs * 0.1) - 1.) > 1.e-6) call report_fail('mo_presc_tskin_update: |U| floor 0.1 m/s in Cs U')
    call mo_presc_tskin_update(tskin - 1., 0., ucomp, z1, z0, z0h, tskin, 0., 0.28, obl, ustar, cs, csu)
    if (ustar /= 0.28) call report_fail('mo_presc_tskin_update: ustin > 0 must prescribe u*')
    ! humidity enters Ri_b through thv: qt = 1e-2 in the air and qskin = 1.5e-2 at the surface, the air
    ! thl set so that thv(air) - thv(surface) gives the Ri_b of a known L; L is recovered only if
    ! both humidities enter as in DALES (thv = thl (1 + (rv/rd - 1) qt), thvsl likewise with qskin)
    e = 0.
    do n = 1, size(ltrue)
      rib  = rib_from_obl(z1, ltrue(n), z0h, z0)
      qs   = tskin * (1. + (rv/rd - 1.) * 1.5e-2)              ! thvsl
      dthv = rib * ucomp**2 * qs / (grav * z1)
      thl  = (qs + dthv) / (1. + (rv/rd - 1.) * 1.e-2)
      obl  = -0.1
      call mo_presc_tskin_update(thl, 1.e-2, ucomp, z1, z0, z0h, tskin, 1.5e-2, 0., obl, ustar, cs, csu)
      e = max(e, abs(obl / ltrue(n) - 1.))
    end do
    if (myid == 0) write(*, '(A,ES12.4)') 'mo_presc_tskin_update with qskin /= qt worst rel. error of L', e
    if (e > 2.e-3) call report_fail('mo_presc_tskin_update: the humidities do not enter Ri_b as in DALES')

    if (all_passed .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'ALL TESTS PASSED: tests_mo_kernels'
      write(*, '(A)') '================================================'
    else if ((.not. all_passed) .and. myid == 0) then
      write(*, '(A)') '------------------------------------------------'
      write(*, '(A)') 'TESTS FAILED: tests_mo_kernels'
      write(*, '(A)') '================================================'
    end if
    tests_mo_kernels = all_passed

  contains

    subroutine report_fail(msg)
      character(*), intent(in) :: msg
      if (myid == 0) write(*, '(2A)') 'FAIL ', msg
      all_passed = .false.
    end subroutine report_fail

    !> 200 surface calls at a fixed air state (thl, qt, |U|) from the solver's cold start
    subroutine iterate(thl_a, qt_a, u_a, wthl, wqt, ust)
      real, intent(in) :: thl_a, qt_a, u_a, wthl, wqt, ust
      integer :: it
      obl = -0.1; ts = thl_a; qs = qt_a
      do it = 1, 200
        call mo_local_update(thl_a, qt_a, u_a, z1, z0, z0h, wthl, wqt, ust, obl, ts, qs, ustar)
      end do
    end subroutine iterate

  end function tests_mo_kernels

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

  !> Prescribed facet heat and moisture fluxes on facets that are not grid-aligned (#409).
  !! Uses case 100 (grid-aligned blocks, all facets of type 1, old-format factypes.inp). Facet normals are
  !! overwritten (some roofs sloped or turned to -zhat), fluxes are set, and wallfunheat is called directly.
  !! The variant is selected by the namelist and the inputs of the run directory:
  !!  - direct: no factypeflux.inp, iwalltemp = iwallmoist = 1: grid-aligned facets get bctf*/bcqf*, the rest 0.
  !!    With totals T_all (no sloped roof), T_none (all roofs sloped) and T_odd/T_even (odd/even roofs sloped),
  !!    T_odd + T_even = T_all + T_none and T_none < T_all. With all fluxes zero the tendencies and totals are exactly 0.
  !!  - pertype: factypeflux.inp gives type 1 a flux; the totals do not depend on the normals and equal those
  !!    of uniform direction fluxes with the same value.
  !!  - mixed: iwalltemp = 2, iwallmoist = 1, all bcqf* zero: the moisture flux is exactly 0 (no heat leak).
  !! The totals are printed so that the driver script can compare decompositions.
  logical function tests_facet_flux()
    use modglobal,  only : ib, ie, ih, jb, je, jh, kb, ke, kh, runmode, nfcts, totheatflux, totqflux, iwalltemp, iwallmoist
    use modfields,  only : initfields, u0, v0, w0, thl0, thlp, qtp
    use modibm,     only : initibm, createmasks, wallfunheat
    use modibmdata, only : bctfxm, bctfxp, bctfym, bctfyp, bctfz, bcqfxm, bcqfxp, bcqfym, bcqfyp, bcqfz
    use initfac,    only : readfacetfiles, facnorm, faclGR, facfluxset, facfluxh, facfluxq
    use mpi

    implicit none

    real, parameter :: slope(3) = (/0.6, 0., 0.8/)
    real, parameter :: down(3) = (/0., 0., -1./)
    real, allocatable :: norm0(:,:)
    logical, allocatable :: roof(:)
    real :: th(5), qt(5), thref, qtref, tol, thz(2), qtz(2), tpz(2), qpz(2)
    integer :: n, nroof, nfail
    logical :: lmixed, lpert

    if (myid == 0) then
      write(*, '(A)') '================================================'
      write(*, '(A, I8)') 'runmode = ', runmode
      write(*, '(A)') 'tests_facet_flux: PRESCRIBED FACET FLUX TEST (#409)'
      write(*, '(A)') '------------------------------------------------'
    end if

    call initfields
    call readfacetfiles

    lmixed = (iwalltemp == 2)
    lpert = any(facfluxset)

    u0 = 1.; v0 = 0.5; w0 = 0.2
    thl0 = 290.
    bctfxp = 2.; bctfz = 1.5
    bcqfxp = 1.; bcqfz = 0.5
    if (lmixed) then
      bcqfxp = 0.; bcqfz = 0.
    end if
    faclGR = .true.

    allocate(norm0(nfcts,3), roof(nfcts))
    norm0 = facnorm
    roof = (abs(norm0(:,3) - 1.) < 1.e-6)
    nroof = count(roof)

    nfail = 0
    if (nroof < 2) then
      nfail = nfail + 1
      if (myid == 0) write(*,'(A,I0)') 'FAIL: need at least 2 roof facets, found ', nroof
    end if
    if (lpert) then
      if (.not. all(facfluxset) .or. any(facfluxh /= 3.) .or. any(facfluxq /= 1.5)) nfail = nfail + 1
    else
      ! old-format factypes.inp and no factypeflux.inp: no per-type flux
      if (any(facfluxset)) nfail = nfail + 1
    end if

    ! initibm reports the facets without prescribed flux (start-up line) given nonzero fluxes
    call slope_roofs(1, slope)
    call initibm
    facnorm = norm0
    call createmasks

    ! 1: odd-numbered roofs sloped, 2: all roofs sloped, 3: none sloped, 4: even-numbered roofs sloped, 5: all roofs -zhat
    do n = 1, 5
      facnorm = norm0
      if (n == 5) then
        call slope_roofs(2, down)
      else
        call slope_roofs(n, slope)
      end if
      call total_flux(th(n), qt(n), tpz(1), qpz(1))
    end do
    facnorm = norm0

    tol = 1.e-10 * max(abs(th(3)), abs(qt(3)), 1.e-30)
    if (th(1) /= th(1) .or. qt(1) /= qt(1)) nfail = nfail + 1 ! NaN

    if (lmixed) then
      ! all bcqf* are zero: nothing prescribed, and the wall-function heat flux must not end up in moisture
      if (any(qt /= 0.) .or. tpz(1) /= tpz(1)) nfail = nfail + 1
    else if (lpert) then
      ! the flux of the facet type does not depend on the normal; compare with uniform direction fluxes of the same value
      facfluxset = .false.
      bctfxm = 3.; bctfxp = 3.; bctfym = 3.; bctfyp = 3.; bctfz = 3.
      bcqfxm = 1.5; bcqfxp = 1.5; bcqfym = 1.5; bcqfyp = 1.5; bcqfz = 1.5
      call total_flux(thref, qtref, tpz(1), qpz(1))
      facfluxset = .true.
      if (thref <= 0. .or. qtref <= 0.) nfail = nfail + 1
      do n = 1, 5
        if (abs(th(n) - thref) > 1.e-10 * thref .or. abs(qt(n) - qtref) > 1.e-10 * qtref) nfail = nfail + 1
      end do
    else
      if (abs(th(1) + th(4) - th(3) - th(2)) > tol .or. th(3) - th(2) <= 1.e-3 * th(3)) nfail = nfail + 1
      if (abs(qt(1) + qt(4) - qt(3) - qt(2)) > tol .or. qt(3) - qt(2) <= 1.e-3 * qt(3)) nfail = nfail + 1
      ! facing down is not prescribed either
      if (th(5) /= th(2) .or. qt(5) /= qt(2)) nfail = nfail + 1
      ! no prescribed flux at all: exactly zero tendencies and totals where the zero branch is reached
      bctfxm = 0.; bctfxp = 0.; bctfym = 0.; bctfyp = 0.; bctfz = 0.
      bcqfxm = 0.; bcqfxp = 0.; bcqfym = 0.; bcqfyp = 0.; bcqfz = 0.
      facnorm = norm0
      call slope_roofs(2, slope)
      call total_flux(thz(1), qtz(1), tpz(1), qpz(1))
      facnorm = norm0
      call slope_roofs(2, down)
      call total_flux(thz(2), qtz(2), tpz(2), qpz(2))
      facnorm = norm0
      if (any(thz /= 0.) .or. any(qtz /= 0.) .or. any(tpz /= 0.) .or. any(qpz /= 0.)) nfail = nfail + 1
    end if

    if (myid == 0) then
      write(*,'(A,5(1X,ES24.16))') 'FACETFLUX heat  (odd, all, none, even, down):', th
      write(*,'(A,5(1X,ES24.16))') 'FACETFLUX moist (odd, all, none, even, down):', qt
      if (nfail == 0) then
        write(*,'(A)') 'ALL TESTS PASSED: tests_facet_flux'
      else
        write(*,'(A,I0,A)') 'FAIL tests_facet_flux: ', nfail, ' check(s) failed'
      end if
    end if

    tests_facet_flux = (nfail == 0)

  contains

    subroutine slope_roofs(mode, nrm)
      integer, intent(in) :: mode
      real, intent(in) :: nrm(3)
      integer :: f, r
      r = 0
      do f = 1, nfcts
        if (.not. roof(f)) cycle
        r = r + 1
        if (mode == 2 .or. (mode == 1 .and. mod(r,2) == 1) .or. (mode == 4 .and. mod(r,2) == 0)) facnorm(f,:) = nrm
      end do
    end subroutine slope_roofs

    subroutine total_flux(th_tot, qt_tot, thlp_max, qtp_max)
      real, intent(out) :: th_tot, qt_tot, thlp_max, qtp_max
      real :: loc(4), glob(4)
      thlp = 0.; qtp = 0.
      totheatflux = 0.; totqflux = 0.
      call wallfunheat
      loc = (/totheatflux, totqflux, maxval(abs(thlp)), maxval(abs(qtp))/)
      call MPI_ALLREDUCE(loc(1:2), glob(1:2), 2, my_real, MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(loc(3:4), glob(3:4), 2, my_real, MPI_MAX, comm3d, mpierr)
      th_tot = glob(1); qt_tot = glob(2); thlp_max = glob(3); qtp_max = glob(4)
    end subroutine total_flux

  end function tests_facet_flux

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
