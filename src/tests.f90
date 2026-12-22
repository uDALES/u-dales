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
  public :: init_tests, exit_tests, tests_roundtrip, tests_zgrid_metrics, tests_sgs_statistics
  public :: tests_dump_inputs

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

  !> Test read_nc_sparse_ijk by comparing with actual IBM initialization
  !> This test calls initibm which populates all global arrays,
  !> then compares with the read_nc_sparse_ijk routine
  !> Returns .true. if all tests pass, .false. otherwise
  logical function tests_read_sparse_ijk()
    use modglobal,    only : runmode
    use ncinputschema, only : GRP_UDALES_IBM_U, GRP_UDALES_IBM_V, GRP_UDALES_IBM_W, GRP_UDALES_IBM_C, &
                              VAR_UDALES_IBM_U_SOLID, VAR_UDALES_IBM_V_SOLID, &
                              VAR_UDALES_IBM_W_SOLID, VAR_UDALES_IBM_C_SOLID, &
                              VAR_UDALES_IBM_U_BOUNDARY, VAR_UDALES_IBM_V_BOUNDARY, &
                              VAR_UDALES_IBM_W_BOUNDARY, VAR_UDALES_IBM_C_BOUNDARY, &
                              DIM_NSOLPTS, DIM_NBNDPTS
    use readsparsefiles, only : read_nc_sparse_ijk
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
      write(*, '(A)') 'Testing sparse /ibm/<grid>/solid and /ibm/<grid>/boundary of udales.nc.inp'
    end if

    ! Read facet files and initialize IBM - populates all global arrays
    call readfacetfiles
    call initibm
    
    all_passed = .true.
    
    ! Test solid_u
    call read_nc_sparse_ijk(GRP_UDALES_IBM_U, VAR_UDALES_IBM_U_SOLID, DIM_NSOLPTS, nsolpts_u, npts_loc_new, ids_loc_new, pts_loc_new)
    if (.not. compare_solid(solid_info_u, npts_loc_new, ids_loc_new, pts_loc_new, 'solid_u')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test solid_v
    call read_nc_sparse_ijk(GRP_UDALES_IBM_V, VAR_UDALES_IBM_V_SOLID, DIM_NSOLPTS, nsolpts_v, npts_loc_new, ids_loc_new, pts_loc_new)
    if (.not. compare_solid(solid_info_v, npts_loc_new, ids_loc_new, pts_loc_new, 'solid_v')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test solid_w
    call read_nc_sparse_ijk(GRP_UDALES_IBM_W, VAR_UDALES_IBM_W_SOLID, DIM_NSOLPTS, nsolpts_w, npts_loc_new, ids_loc_new, pts_loc_new)
    if (.not. compare_solid(solid_info_w, npts_loc_new, ids_loc_new, pts_loc_new, 'solid_w')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test solid_c
    call read_nc_sparse_ijk(GRP_UDALES_IBM_C, VAR_UDALES_IBM_C_SOLID, DIM_NSOLPTS, nsolpts_c, npts_loc_new, ids_loc_new, pts_loc_new)
    if (.not. compare_solid(solid_info_c, npts_loc_new, ids_loc_new, pts_loc_new, 'solid_c')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test fluid_boundary_u
    call read_nc_sparse_ijk(GRP_UDALES_IBM_U, VAR_UDALES_IBM_U_BOUNDARY, DIM_NBNDPTS, nbndpts_u, npts_loc_new, ids_loc_new, pts_loc_new)
    if (.not. compare_boundary(bound_info_u, npts_loc_new, ids_loc_new, pts_loc_new, 'fluid_boundary_u')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test fluid_boundary_v
    call read_nc_sparse_ijk(GRP_UDALES_IBM_V, VAR_UDALES_IBM_V_BOUNDARY, DIM_NBNDPTS, nbndpts_v, npts_loc_new, ids_loc_new, pts_loc_new)
    if (.not. compare_boundary(bound_info_v, npts_loc_new, ids_loc_new, pts_loc_new, 'fluid_boundary_v')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test fluid_boundary_w
    call read_nc_sparse_ijk(GRP_UDALES_IBM_W, VAR_UDALES_IBM_W_BOUNDARY, DIM_NBNDPTS, nbndpts_w, npts_loc_new, ids_loc_new, pts_loc_new)
    if (.not. compare_boundary(bound_info_w, npts_loc_new, ids_loc_new, pts_loc_new, 'fluid_boundary_w')) all_passed = .false.
    deallocate(ids_loc_new, pts_loc_new)
    
    ! Test fluid_boundary_c
    call read_nc_sparse_ijk(GRP_UDALES_IBM_C, VAR_UDALES_IBM_C_BOUNDARY, DIM_NBNDPTS, nbndpts_c, npts_loc_new, ids_loc_new, pts_loc_new)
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

  !> Compare sparse solid points returned by read_nc_sparse_ijk against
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
  
  !> Compare sparse fluid-boundary points returned by read_nc_sparse_ijk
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
  !! The solver reads only the cell centres zf from /init of udales.nc.inp and derives every
  !! other vertical metric (zh, dzf, dzh, their inverses and the kappa-scheme
  !! copies). The rest of the code relies on identities of that construction,
  !! most importantly that each centre is the midpoint of its own faces (which
  !! makes the plain 0.5 half-to-full-level averages exact on stretched grids)
  !! and that dzh is the mean of the adjacent dzf. This test asserts those
  !! identities for the grid actually loaded, so it validates uniform and
  !! stretched input grids alike. On a stretched grid it also requires a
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

  !> TEST_DUMP_INPUTS: after ALL start-up reads (dispatched at the end of the initialisation in
  !! program.f90), rank 0 writes inputdump.<expnr>.nc with what the solver itself holds, never
  !! by re-reading the files.  The run then exits cleanly on all ranks.  The dump of a case
  !! read from text must equal the dump of the same case read from NetCDF.
  !! Issue #437: the counts (global attributes), zf, the initial profiles (thlprof, qtprof,
  !! uprof, vprof, e12prof, svprof) and the nine large-scale forcing arrays (ug, vg, pgx, pgy,
  !! wfls, dqtdxls, dqtdyls, dqtdtls, thlpcar), each named after its Fortran array and written
  !! over kb:ke; the IBM inputs (solid_X, boundary_X, sections_X per grid X); the vegetation inputs as read on rank 0 (pts_glob (nvegpts, 3), id_all, lad_all, cd_all, ud_all, dec_all, lsize_all, rs_all and, when read, sveg_all); and the time-dependent inputs: the series timeflux, bctfxmt, bctfxpt, bctfymt, bctfypt, bctfzt (time_surf), timenudge (time_nudge) and thlproft, qtproft, uproft, vproft (zt, time_nudge) when their switch is on, and the surface fluxes bctfxm .. bctfz as set after start-up (global attributes; they show a length-1 series applied as a constant).
  !! The arrays are as the solver holds them after start-up: e12prof of a cold start with
  !! loneeqn is clipped to e12min on read (the dump of the other cases is exactly as read).
  logical function tests_dump_inputs()
    use netcdf
    use modglobal,  only : iexpnr, ktot, ntrees, zf, kb, ke, nsv, libm, lEB, &
                           iwalltemp, iwallmom, iwallmoist, nfcts, nnz, nfaclyrs
    use modmpi,     only : myid
    use modfields,  only : thlprof, qtprof, uprof, vprof, e12prof, svprof, &
                           ug, vg, pgx, pgy, wfls, dqtdxls, dqtdyls, dqtdtls, thlpcar
    use modibm,     only : nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
                           nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
                           nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c
    use modibm,     only : dump_ibm
    use initfac,    only : facets, facnorm, faca, facz0, facz0h, faclGR, facem, &
                           facd, faccp, faclam, svf, netsw, ivfsparse, jvfsparse, vfsparse, facT
    use vegetation, only : dump_veg
    use modtimedep, only : ntimedepsurf, ntimedepnudge, ntimedeplw, ntimedepsw, &
                           ltimedepsurf, ltimedepnudge, ltimedeplw, ltimedepsw, &
                           timeflux, bctfxmt, bctfxpt, bctfymt, bctfypt, bctfzt, timenudge, thlproft, qtproft, &
                           uproft, vproft, timelw, skyLWt, timesw, netswt
    use modibmdata, only : bctfxm, bctfxp, bctfym, bctfyp, bctfz
    use readncinputs, only : nc_fail

    character(len=256) :: fname
    integer :: ncid, status, dimid, nsvdim, i, g
    integer :: ijkdim, secdim, nd, vid, vegdim, tsdim, tndim
    integer :: nfctsdim, lyrdim, lyrp1dim, nnzdim, tlwdim, tswdim
    character(len=8), parameter :: TS_NAMES(6) = (/ 'timeflux', 'bctfxmt ', 'bctfxpt ', 'bctfymt ', 'bctfypt ', 'bctfzt  ' /)
    character(len=8), parameter :: TN_NAMES(4) = (/ 'thlproft', 'qtproft ', 'uproft  ', 'vproft  ' /)
    integer, parameter :: NVEG = 7
    character(len=9), parameter :: VEG_R(NVEG) = (/ 'lad_all  ', 'cd_all   ', 'ud_all   ', 'dec_all  ', 'lsize_all', 'rs_all   ', 'sveg_all ' /)
    character(len=1) :: gl
    integer :: v_zf, v_thl, v_qt, v_u, v_v, v_e12, v_sv, v_f(9)
    character(len=8), parameter :: FNAME_F(9) = (/ 'ug      ', 'vg      ', 'pgx     ', 'pgy     ', &
         'wfls    ', 'dqtdxls ', 'dqtdyls ', 'dqtdtls ', 'thlpcar ' /)
    logical :: has_facT

    tests_dump_inputs = .true.
    if (myid /= 0) return

    write(fname, '(A,I3.3,A)') 'inputdump.', iexpnr, '.nc'
    status = nf90_create(trim(fname), ior(nf90_netcdf4, nf90_classic_model), ncid)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot create', status)

    call put('nsolpts_u', nsolpts_u);   call put('nsolpts_v', nsolpts_v)
    call put('nsolpts_w', nsolpts_w);   call put('nsolpts_c', nsolpts_c)
    call put('nbndpts_u', nbndpts_u);   call put('nbndpts_v', nbndpts_v)
    call put('nbndpts_w', nbndpts_w);   call put('nbndpts_c', nbndpts_c)
    call put('nfctsecs_u', nfctsecs_u); call put('nfctsecs_v', nfctsecs_v)
    call put('nfctsecs_w', nfctsecs_w); call put('nfctsecs_c', nfctsecs_c)
    call put('nvegpts', ntrees)
    call put('ntimedepsurf', ntimedepsurf);   call put('ntimedepnudge', ntimedepnudge)
    call put('ntimedeplw', ntimedeplw);       call put('ntimedepsw', ntimedepsw)
    call put('nfcts', nfcts);                 call put('nnz', nnz)
    call put('nfaclyrs', nfaclyrs)

    has_facT = lEB .or. iwalltemp == 2 .or. iwallmom == 2 .or. iwallmoist == 2

    status = nf90_def_dim(ncid, 'zt', ktot, dimid)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot define zt', status)
    call defvar('zf', v_zf);       call defvar('thlprof', v_thl); call defvar('qtprof', v_qt)
    call defvar('uprof', v_u);     call defvar('vprof', v_v);     call defvar('e12prof', v_e12)
    do i = 1, 9
      call defvar(trim(FNAME_F(i)), v_f(i))
    end do
    if (nsv > 0) then
      status = nf90_def_dim(ncid, 'nsv', nsv, nsvdim)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define nsv', status)
      ! Fortran order (zt, nsv): svprof(kb:ke, 1:nsv)
      status = nf90_def_var(ncid, 'svprof', nf90_double, (/ dimid, nsvdim /), v_sv)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define svprof', status)
    end if
    ! IBM: the global arrays as read, per grid, named by grid (solid_u, boundary_u,
    ! sections_u, ...).  Fortran file shape (ijk, n) / (nsec, n), which netCDF4-python shows as
    ! (n, ijk) / (n, nsec).  An empty array (a dimension of length 0 would be unlimited in
    ! the classic model) or a group the solver does not read is not written.
    status = nf90_def_dim(ncid, 'ijk', 3, ijkdim)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot define ijk', status)
    status = nf90_def_dim(ncid, 'nsec', 4, secdim)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot define nsec', status)
    do g = 1, 4
      gl = 'uvwc'(g:g)
      if (allocated(dump_ibm(g)%solid)) then
        if (size(dump_ibm(g)%solid, 1) > 0) call defibm('solid_'//gl, 'nsolpts_'//gl, ijkdim, size(dump_ibm(g)%solid, 1))
      end if
      if (allocated(dump_ibm(g)%boundary)) then
        if (size(dump_ibm(g)%boundary, 1) > 0) call defibm('boundary_'//gl, 'nbndpts_'//gl, ijkdim, size(dump_ibm(g)%boundary, 1))
      end if
      if (allocated(dump_ibm(g)%sections)) then
        if (size(dump_ibm(g)%sections, 1) > 0) call defibm('sections_'//gl, 'nfctsecs_'//gl, secdim, size(dump_ibm(g)%sections, 1))
      end if
    end do
    ! facets / geometry / SEB: defined only when nfcts > 0 (classic-model NetCDF-4 forbids 0-len dims)
    if (nfcts > 0 .and. libm) then
      status = nf90_def_dim(ncid, 'nfcts', nfcts, nfctsdim)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define nfcts', status)
      status = nf90_def_dim(ncid, 'nfaclyrs', nfaclyrs, lyrdim)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define nfaclyrs', status)
      status = nf90_def_dim(ncid, 'nfaclyrs_p1', nfaclyrs + 1, lyrp1dim)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define nfaclyrs_p1', status)
      call def1d('facets', nf90_int,    nfctsdim)
      call def2d('facnorm', nf90_double, ijkdim,   nfctsdim)
      call def1d('faca',   nf90_double, nfctsdim)
      call def1d('facz0',  nf90_double, nfctsdim)
      call def1d('facz0h', nf90_double, nfctsdim)
      call def1d('faclGR', nf90_int,    nfctsdim)
      call def1d('facem',  nf90_double, nfctsdim)
      call def2d('facd',   nf90_double, lyrdim,    nfctsdim)
      call def2d('faccp',  nf90_double, lyrdim,    nfctsdim)
      call def2d('faclam', nf90_double, lyrp1dim,  nfctsdim)
      if (lEB) then
        call def1d('svf',   nf90_double, nfctsdim)
        call def1d('netsw', nf90_double, nfctsdim)
        if (nnz > 0) then
          status = nf90_def_dim(ncid, 'nnz', nnz, nnzdim)
          if (status /= nf90_noerr) call nc_fail(fname, 'cannot define nnz', status)
          call def1d('ivfsparse', nf90_int,    nnzdim)
          call def1d('jvfsparse', nf90_int,    nnzdim)
          call def1d('vfsparse',  nf90_double, nnzdim)
        end if
      end if
      if (has_facT) then
        call def2d('facT', nf90_double, lyrp1dim, nfctsdim)
      end if
    end if
    ! vegetation: the global arrays as read; Fortran file shape (ijk, nvegpts)
    if (allocated(dump_veg%pts)) then
      if (size(dump_veg%pts, 1) > 0) then
        status = nf90_def_dim(ncid, 'nvegpts', size(dump_veg%pts, 1), vegdim)
        if (status /= nf90_noerr) call nc_fail(fname, 'cannot define nvegpts', status)
        status = nf90_def_var(ncid, 'pts_glob', nf90_int, (/ ijkdim, vegdim /), vid)
        if (status /= nf90_noerr) call nc_fail(fname, 'cannot define pts_glob', status)
        status = nf90_def_var(ncid, 'id_all', nf90_int, (/ vegdim /), vid)
        if (status /= nf90_noerr) call nc_fail(fname, 'cannot define id_all', status)
        do i = 1, NVEG - 1
          status = nf90_def_var(ncid, trim(VEG_R(i)), nf90_double, (/ vegdim /), vid)
          if (status /= nf90_noerr) call nc_fail(fname, 'cannot define '//trim(VEG_R(i)), status)
        end do
        if (allocated(dump_veg%sveg)) then
          status = nf90_def_var(ncid, 'sveg_all', nf90_double, (/ vegdim /), vid)
          if (status /= nf90_noerr) call nc_fail(fname, 'cannot define sveg_all', status)
        end if
      end if
    end if
    ! time-dependent inputs: the series as the solver holds them (Fortran file shape
    ! (zt, time_nudge) for the profile histories, (nfcts, time_sw) for netswt)
    if (ltimedepsurf .and. ntimedepsurf > 0) then
      status = nf90_def_dim(ncid, 'time_surf', ntimedepsurf, tsdim)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define time_surf', status)
      do i = 1, 6
        status = nf90_def_var(ncid, trim(TS_NAMES(i)), nf90_double, (/ tsdim /), vid)
        if (status /= nf90_noerr) call nc_fail(fname, 'cannot define '//trim(TS_NAMES(i)), status)
      end do
    end if
    if (ltimedepnudge .and. ntimedepnudge > 0) then
      status = nf90_def_dim(ncid, 'time_nudge', ntimedepnudge, tndim)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define time_nudge', status)
      status = nf90_def_var(ncid, 'timenudge', nf90_double, (/ tndim /), vid)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define timenudge', status)
      do i = 1, 4
        status = nf90_def_var(ncid, trim(TN_NAMES(i)), nf90_double, (/ dimid, tndim /), vid)
        if (status /= nf90_noerr) call nc_fail(fname, 'cannot define '//trim(TN_NAMES(i)), status)
      end do
    end if
    if (ltimedeplw .and. ntimedeplw > 0) then
      status = nf90_def_dim(ncid, 'time_lw', ntimedeplw, tlwdim)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define time_lw', status)
      call def1d('timelw', nf90_double, tlwdim)
      call def1d('skyLWt', nf90_double, tlwdim)
    end if
    if (ltimedepsw .and. ntimedepsw > 0 .and. nfcts > 0 .and. libm) then
      status = nf90_def_dim(ncid, 'time_sw', ntimedepsw, tswdim)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define time_sw', status)
      call def1d('timesw', nf90_double, tswdim)
      call def2d('netswt', nf90_double, nfctsdim, tswdim)
    end if
    call putr('bctfxm', bctfxm); call putr('bctfxp', bctfxp); call putr('bctfym', bctfym)
    call putr('bctfyp', bctfyp); call putr('bctfz', bctfz)
    status = nf90_enddef(ncid)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot end define mode', status)
    if (ltimedepsurf .and. ntimedepsurf > 0) then
      call putibm_v('timeflux', timeflux); call putibm_v('bctfxmt', bctfxmt); call putibm_v('bctfxpt', bctfxpt)
      call putibm_v('bctfymt', bctfymt);   call putibm_v('bctfypt', bctfypt); call putibm_v('bctfzt', bctfzt)
    end if
    if (ltimedepnudge .and. ntimedepnudge > 0) then
      call putibm_v('timenudge', timenudge)
      call putibm_r('thlproft', thlproft(kb:ke,:)); call putibm_r('qtproft', qtproft(kb:ke,:))
      call putibm_r('uproft', uproft(kb:ke,:));     call putibm_r('vproft', vproft(kb:ke,:))
    end if
    if (ltimedeplw .and. ntimedeplw > 0) then
      call putibm_v('timelw', timelw)
      call putibm_v('skyLWt', skyLWt)
    end if
    if (ltimedepsw .and. ntimedepsw > 0 .and. nfcts > 0 .and. libm) then
      call putibm_v('timesw', timesw)
      call putibm_r('netswt', netswt)
    end if
    if (nfcts > 0 .and. libm) then
      call putibm_i1('facets', facets)
      call putibm_r('facnorm', transpose(facnorm))
      call putibm_v('faca', faca)
      call putibm_v('facz0', facz0)
      call putibm_v('facz0h', facz0h)
      call putibm_i1('faclGR', merge(1, 0, faclGR))
      call putibm_v('facem', facem)
      call putibm_r('facd', transpose(facd))
      call putibm_r('faccp', transpose(faccp))
      call putibm_r('faclam', transpose(faclam))
      if (lEB) then
        call putibm_v('svf', svf)
        call putibm_v('netsw', netsw)
        if (nnz > 0) then
          call putibm_i1('ivfsparse', ivfsparse)
          call putibm_i1('jvfsparse', jvfsparse)
          call putibm_v('vfsparse', vfsparse)
        end if
      end if
      if (has_facT) then
        call putibm_r('facT', transpose(facT))
      end if
    end if
    if (allocated(dump_veg%pts)) then
      if (size(dump_veg%pts, 1) > 0) then
        call putibm_i('pts_glob', transpose(dump_veg%pts))
        call putibm_i1('id_all', dump_veg%id)
        call putibm_v('lad_all', dump_veg%lad);     call putibm_v('cd_all', dump_veg%cd)
        call putibm_v('ud_all', dump_veg%ud);       call putibm_v('dec_all', dump_veg%dec)
        call putibm_v('lsize_all', dump_veg%lsize); call putibm_v('rs_all', dump_veg%rs)
        if (allocated(dump_veg%sveg)) call putibm_v('sveg_all', dump_veg%sveg)
      end if
    end if
    do g = 1, 4
      gl = 'uvwc'(g:g)
      if (allocated(dump_ibm(g)%solid)) then
        if (size(dump_ibm(g)%solid, 1) > 0) call putibm_i('solid_'//gl, transpose(dump_ibm(g)%solid))
      end if
      if (allocated(dump_ibm(g)%boundary)) then
        if (size(dump_ibm(g)%boundary, 1) > 0) call putibm_i('boundary_'//gl, transpose(dump_ibm(g)%boundary))
      end if
      if (allocated(dump_ibm(g)%sections)) then
        if (size(dump_ibm(g)%sections, 1) > 0) call putibm_r('sections_'//gl, transpose(dump_ibm(g)%sections))
      end if
    end do
    call putvar('zf', v_zf, zf(kb:ke));         call putvar('thlprof', v_thl, thlprof(kb:ke))
    call putvar('qtprof', v_qt, qtprof(kb:ke)); call putvar('uprof', v_u, uprof(kb:ke))
    call putvar('vprof', v_v, vprof(kb:ke));    call putvar('e12prof', v_e12, e12prof(kb:ke))
    call putvar('ug', v_f(1), ug(kb:ke));           call putvar('vg', v_f(2), vg(kb:ke))
    call putvar('pgx', v_f(3), pgx(kb:ke));         call putvar('pgy', v_f(4), pgy(kb:ke))
    call putvar('wfls', v_f(5), wfls(kb:ke));       call putvar('dqtdxls', v_f(6), dqtdxls(kb:ke))
    call putvar('dqtdyls', v_f(7), dqtdyls(kb:ke)); call putvar('dqtdtls', v_f(8), dqtdtls(kb:ke))
    call putvar('thlpcar', v_f(9), thlpcar(kb:ke))
    if (nsv > 0) then
      status = nf90_put_var(ncid, v_sv, svprof(kb:ke, 1:nsv))
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot write svprof', status)
    end if
    status = nf90_close(ncid)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot close', status)
    write(*, '(2A)') 'tests_dump_inputs: wrote ', trim(fname)

  contains
    subroutine def1d(name, xtype, d1)
      character(len=*), intent(in) :: name
      integer, intent(in) :: xtype, d1
      status = nf90_def_var(ncid, name, xtype, (/ d1 /), vid)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define '//name, status)
    end subroutine def1d
    subroutine def2d(name, xtype, d1, d2)
      character(len=*), intent(in) :: name
      integer, intent(in) :: xtype, d1, d2
      status = nf90_def_var(ncid, name, xtype, (/ d1, d2 /), vid)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define '//name, status)
    end subroutine def2d
    subroutine defibm(name, dname, cdim, n)
      character(len=*), intent(in) :: name, dname
      integer, intent(in) :: cdim, n
      status = nf90_def_dim(ncid, dname, n, nd)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define '//dname, status)
      status = nf90_def_var(ncid, name, merge(nf90_int, nf90_double, name(1:4) /= 'sect'), (/ cdim, nd /), vid)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define '//name, status)
    end subroutine defibm
    subroutine putibm_i1(name, a)
      character(len=*), intent(in) :: name
      integer, intent(in) :: a(:)
      status = nf90_inq_varid(ncid, name, vid)
      if (status == nf90_noerr) status = nf90_put_var(ncid, vid, a)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot write '//name, status)
    end subroutine putibm_i1
    subroutine putibm_i(name, a)
      character(len=*), intent(in) :: name
      integer, intent(in) :: a(:,:)
      status = nf90_inq_varid(ncid, name, vid)
      if (status == nf90_noerr) status = nf90_put_var(ncid, vid, a)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot write '//name, status)
    end subroutine putibm_i
    subroutine putibm_r(name, a)
      character(len=*), intent(in) :: name
      real, intent(in) :: a(:,:)
      status = nf90_inq_varid(ncid, name, vid)
      if (status == nf90_noerr) status = nf90_put_var(ncid, vid, a)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot write '//name, status)
    end subroutine putibm_r
    subroutine putibm_v(name, a)
      character(len=*), intent(in) :: name
      real, intent(in) :: a(:)
      status = nf90_inq_varid(ncid, name, vid)
      if (status == nf90_noerr) status = nf90_put_var(ncid, vid, a)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot write '//name, status)
    end subroutine putibm_v
    subroutine defvar(name, vid)
      character(len=*), intent(in) :: name
      integer, intent(out) :: vid
      status = nf90_def_var(ncid, name, nf90_double, (/ dimid /), vid)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot define '//name, status)
    end subroutine defvar
    subroutine putvar(name, vid, a)
      character(len=*), intent(in) :: name
      integer, intent(in) :: vid
      real, intent(in) :: a(:)
      status = nf90_put_var(ncid, vid, a)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot write '//name, status)
    end subroutine putvar
    subroutine putr(name, val)
      character(len=*), intent(in) :: name
      real, intent(in) :: val
      status = nf90_put_att(ncid, nf90_global, name, val)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot write attribute '//name, status)
    end subroutine putr
    subroutine put(name, val)
      character(len=*), intent(in) :: name
      integer, intent(in) :: val
      status = nf90_put_att(ncid, nf90_global, name, val)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot write attribute '//name, status)
    end subroutine put
  end function tests_dump_inputs

end module tests
