!> \file program.f90
!! Main program

!! \section License License
!!  This file is part of DALES.
!!
!!  DALES is free software; you can redistribute it and/or modify it under the
!! terms of the GNU General Public License as published by the Free Software
!! Foundation; either version 3 of the License, or (at your option) any later
!! version.
!!
!!  DALES is distributed in the hope that it will be useful, but WITHOUT ANY
!! WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
!! PARTICULAR PURPOSE.  See the GNU General Public License for more details.
!!
!!  You should have received a copy of the GNU General Public License along with
!! this program.  If not, see <http://www.gnu.org/licenses/>.
!!
!!  Copyright 1993-2009 Delft University of Technology, Wageningen University,
!! Utrecht University, KNMI
!!
program uDALES

!!----------------------------------------------------------------
!!     0.0    USE STATEMENTS FOR CORE MODULES
!!----------------------------------------------------------------
  use mpi
  use modmpi,            only : initmpi,exitmpi,starttimer,myid
#if defined(_GPU)
  use cudafor
  use modcuda,           only : initCUDA, updateDevice, &
                                updateHostForFielddump, updateHostForStatsdump, updateHostForMintdump, &
                                updateHostForBldump, exitCUDA
  use modbldiag,         only : bldump_will_sample
  use modibm,            only : mo_cells_update_device, pullMOStateHost
#if defined(UDALES_DEBUG)
  use modcuda,           only : enableDeviceHostChecks
  use tests_cuda,        only : run_cuda_selftests_if_requested
#endif
#endif
  use modglobal,         only : initglobal,rk3step,timeleft
  use modglobal,         only : runmode,RUN_COLDSTART,RUN_WARMSTART,RUN_DRIVER,RUN_STRATSTART, &
                                TEST_ROUNDTRIP,TEST_IO,TEST_SPARSE_IJK,TEST_2DCOMP_INIT_EXIT, &
                                TEST_MPI_OPERATORS,TEST_IBM_CELL_LOOKUP,TEST_NUDGE,TEST_IBM_WALLFUN, &
                                TEST_PERIODIC_EBCORR,TEST_MASSCORR,TEST_IBMNORM,TEST_EB, &
                                TEST_VEGETATION,TEST_CHECKSIM,TEST_DRIVER_PLANES, &
                                TEST_THERMODYNAMICS,TEST_TSTEP,TEST_TIMEDEP,TEST_POISSON, &
                                TEST_ZGRID_METRICS,TEST_SGS_STATS,TEST_FACET_FLUX
  use modglobal,         only : TEST_SGS_ONEEQN,TEST_LSTEND,TEST_THERMO_LEVELS,TEST_MO_KERNELS,RUN_INIT_DUMP
  use modstartup,        only : initrunparams,init2decomp,checkinitvalues,readinitfiles,exitmodules
  use modfields,         only : initfields
  use modsave,           only : writerestartfiles
  use modboundary,       only : initboundary,boundary,boundary_conditions,grwdamp,exchange_halos
  use modthermodynamics, only : initthermodynamics,thermodynamics_step
  use modsubgrid,        only : initsubgrid,subgrid
  use modforces,         only : calcfluidvolumes,forces,coriolis,lstend,fixuinf1,fixuinf2,nudge,masscorr,shiftedPBCs,periodicEBcorr
  use modpois,           only : initpois,poisson
  use modibm,            only : initibm,createmasks,ibmwallfun,ibmnorm,bottom,mo_cells_update
  use vegetation,        only : init_vegetation, vegetation_forcing
#if defined(_GPU)
  use vegetation,        only : updateVegDiagHost, init_vegetation_device
  use modibm,            only : init_ibm_device
#endif
  ! Purifier forcing is not yet supported by the GPU execution path.
  ! use modpurifiers,      only : createpurifiers,purifiers
  use modheatpump,       only : init_heatpump,heatpump,exit_heatpump
  use initfac,           only : readfacetfiles
  use modEB,             only : initEB,EB
  use moddriver,         only : initdriver
  use modchecksim,       only : initchecksim,checksim
  use modtimedep,        only : inittimedep,timedep_step
  use modadvection,      only : advection
  use modtstep,          only : inittstep,tstep_update,tstep_integrate
  use modscalsource,     only : createscals,scalsource,exitscals

!------------------------------------------------------------------------------
!     0.1     USE STATEMENTS FOR STATISTICAL AND INSTANTANEOUS OUTPUT ROUTINES
!------------------------------------------------------------------------------
  use modstatsdump,      only : initstatsdump,statsdump,bldumpstats,exitstatsdump    !tg3315
  use stats,             only : stats_init,stats_main,stats_exit
  use instant,           only : instant_init,instant_main,instant_exit,instant_write_initial_field
  use modradiation,      only : initradiation,radiation,exitradiation
  use modcases,          only : initcases,call_hooks_init,call_hooks_forcing,call_hooks_stats
#if defined(_GPU)
  use modstatsdump,      only : statsdump_will_sample
  use stats,             only : stats_will_sample
  use instant,           only : instant_will_sample, instant_prepare
#endif

!------------------------------------------------------------------------------
!     0.2     USE STATEMENTS FOR TESTS
!------------------------------------------------------------------------------
  use tests,             only : tests_read_sparse_ijk,tests_2decomp_init_exit,tests_mpi_operators, &
                                tests_ibm_cell_lookup,tests_nudge,tests_ibm_wallfun, &
                                tests_periodic_ebcorr,tests_masscorr,tests_ibmnorm,tests_eb, &
                                tests_vegetation,tests_checksim,tests_driver_planes, &
                                tests_thermodynamics,tests_tstep,tests_timedep,tests_poisson, &
                                init_tests,tests_roundtrip,exit_tests,tests_zgrid_metrics,tests_sgs_statistics, &
                                tests_facet_flux
  use tests,             only : tests_sgs_oneeqn,tests_lstend,tests_thermo_levels,tests_mo_kernels
  implicit none

  real    :: stime

!----------------------------------------------------------------
!     0      READ NAMELISTS,INITIALISE GRID, CONSTANTS AND FIELDS
!----------------------------------------------------------------
  call initmpi
  stime = MPI_Wtime()

  !call startup
  call initrunparams

  ! TEST_ROUNDTRIP is dispatched before init2decomp because it manages its
  ! own decomposition setup and teardown in init_tests/exit_tests.
  call execute_early_runmode_actions

  call init2decomp

  call checkinitvalues

  call initglobal

  call inittstep

  ! Execute tests if needed
  call execute_runmode_actions

  call initfields

  call initboundary

  call initthermodynamics
  call initradiation
  call initcases        ! read &NAMCASES, register the case hooks

  call initsubgrid

  ! call initinlet

  call initdriver

  call initpois

  call readfacetfiles
  ! These should be combined once file format is sorted
  call initibm

  call createmasks

  call calcfluidvolumes

  call readinitfiles

  call createscals

!---------------------------------------------------------
!      2     INITIALIZE STATISTICAL ROUTINES AND ADD-ONS
!---------------------------------------------------------
  call initchecksim ! Could be deprecated

  call initstatsdump
  call stats_init
  call instant_init

  call initEB

  call inittimedep

  call boundary

  call init_vegetation

  ! call createpurifiers

  call init_heatpump

  call call_hooks_init  ! case hooks: after startup, cold and warm start

  if (runmode == RUN_INIT_DUMP) then
    ! Test hook: write the initial fields (rk3step == 0) as the first instantaneous field record and stop.
    ! On a GPU build this runs before initCUDA, so the host fields are the complete initial state.
    call instant_write_initial_field
    call instant_exit
    call exitmpi
    stop 0
  end if

#if defined(_GPU)
  ! Device initialisation, all of it, and only once every host initialisation
  ! above is complete - readinitfiles included, so that a warm start's restored
  ! state is what goes up. modcuda owns the fields, the grid and the facet
  ! state; the IBM and vegetation geometry mirrors stay with modibm and
  ! vegetation because both use modcuda and the reverse dependency would be
  ! circular, so they are called from here rather than from inside initibm and
  ! init_vegetation.
  call initCUDA
  call init_ibm_device
  call init_vegetation_device
#if defined(UDALES_DEBUG)
  call run_cuda_selftests_if_requested
  call enableDeviceHostChecks
#endif
#endif
  call print_time('After initialization')

!------------------------------------------------------
!   3.0   MAIN TIME LOOP
!------------------------------------------------------
  call starttimer
  do while ((timeleft>0) .or. (rk3step < 3))

    ! Any routine added to this loop must have its GPU data transfers addressed:
    ! nothing in it may read a host field. Nothing crosses the bus here for
    ! correctness any more - only for output, on the steps a dump or a restart
    ! asks, and each of those has its own updateHostFor... routine.
#if defined(_GPU)
    call updateDevice
#endif

    call tstep_update

    call timedep_step

!-----------------------------------------------------
!   3.2   ADVECTION AND DIFFUSION
!-----------------------------------------------------

    call advection ! includes predicted pressure gradient term

    call shiftedPBCs

#if defined(_GPU)
    call mo_cells_update_device(.false.)
#else
    call mo_cells_update(.false.) ! iwallmom = 4: surface-layer gradients above horizontal MO facets, before subgrid (DALES order)
#endif

    call subgrid

!-----------------------------------------------------
!   3.3   THE SURFACE LAYER
!-----------------------------------------------------

    call bottom

!-----------------------------------------------------
!   3.4   REMAINING TERMS
!-----------------------------------------------------

    call coriolis       !remaining terms of ns equation

    call forces         !remaining terms of ns equation

    call lstend         !large scale forcings

    call call_hooks_forcing ! case hooks (no-op without &NAMCASES)

    call radiation      ! parametrised longwave radiation (iradiation = 2)

    call nudge          ! nudge top cells of fields to enforce steady-state

    call ibmwallfun     ! immersed boundary forcing: only shear forces.

    call periodicEBcorr

    call masscorr       ! correct pred. velocity pup to get correct mass flow

    call ibmnorm        ! immersed boundary forcing: set normal velocities to zero

    call EB

    call vegetation_forcing

    call heatpump

    call scalsource     ! adds continuous forces in specified region of domain

!------------------------------------------------------
!   3.4   EXECUTE ADD ONS
!------------------------------------------------------
    call fixuinf2
    call fixuinf1

!-----------------------------------------------------------------------
!   3.5  PRESSURE FLUCTUATIONS, TIME INTEGRATION AND BOUNDARY CONDITIONS
!-----------------------------------------------------------------------
    call grwdamp        !damping at top of the model

    call poisson

    ! call purifiers      !placing need to be checked; Not GPU compatible yet

    call tstep_integrate

    call exchange_halos

    call checksim

#if defined(_GPU)
    if (statsdump_will_sample()) call updateHostForMintdump
#endif
    call statsdump     ! will depricate soon; contains tke budget only(not working)

#if defined(_GPU)
    if (stats_will_sample()) then
       call updateVegDiagHost
       call updateHostForStatsdump
    end if
#endif
    call stats_main

#if defined(_GPU)
    if (instant_will_sample()) then
       ! Preparing the outputs first reads the probe positions, which the
       ! pull needs: it brings down only the planes the slices and probes
       ! read. instant_main finds the outputs prepared and goes on as before.
       call instant_prepare
       call updateHostForFielddump
    end if
#endif
    call instant_main

    call boundary_conditions

!-----------------------------------------------------
!   3.6   LIQUID WATER CONTENT AND DIAGNOSTIC FIELDS
!-----------------------------------------------------
    call thermodynamics_step

#if defined(_GPU)
    if (bldump_will_sample()) then
       ! The fields bldiag averages, the longwave terms and the Monin-Obukhov
       ! facet state it reports, on the steps it writes.
       call updateHostForBldump
       call pullMOStateHost
    end if
#endif
    ! after thermodynamics, so that ql0, rhof and exnf match thl0/qt0 (as DALES timestat)
    call bldumpstats

    call call_hooks_stats ! case-specific diagnostics (no-op without &NAMCASES)

!-----------------------------------------------------
!   3.7  WRITE RESTARTFILES AND DO STATISTICS
!------------------------------------------------------
    call writerestartfiles

  end do
!-------------------------------------------------------
!             END OF TIME LOOP
!-------------------------------------------------------
  call print_time('After main time loop')
!--------------------------------------------------------
!    4    FINALIZE ADD ONS AND THE MAIN PROGRAM
!-------------------------------------------------------
  call exitstatsdump     !tg3315
  call exitradiation
  call exit_heatpump
  call stats_exit
  call instant_exit
  !call exitmodules
  !call exittest

  call exitscals

#if defined(_GPU)
  call exitCUDA
#endif

  call print_time('After finalization')

  call exitmpi

contains
  subroutine execute_early_runmode_actions
    select case (runmode)
      case (TEST_ROUNDTRIP)
        call init_tests
        call tests_roundtrip
        call exit_tests
        stop
      case default
        return
    end select
  end subroutine execute_early_runmode_actions

  subroutine print_time(phase_name)
#if defined(_GPU)
    use modcuda, only : checkCUDA
#endif
    use modmpi, only : comm3d, mpierr
    implicit none
    character(len=*), intent(in) :: phase_name
    real :: tnow
#if defined(_GPU)
    call checkCUDA( cudaDeviceSynchronize(), 'cudaDeviceSynchronize in program print_time for ' // trim(phase_name) )
#endif
    call MPI_BARRIER(comm3d, mpierr)
    tnow = MPI_Wtime()
    if (myid == 0) then
      write(6,'(3A,F12.6,A)') 'Wall time for phase [', trim(phase_name), '] : ', tnow - stime, ' seconds'
    end if
    stime = tnow
  end subroutine print_time

  subroutine execute_runmode_actions
    logical :: test_failed
    logical :: invalid_runmode

    test_failed = .false.
    invalid_runmode = .false.
    select case (runmode)
      case (RUN_COLDSTART, RUN_WARMSTART, RUN_DRIVER, RUN_STRATSTART, RUN_INIT_DUMP)
        return
        ! Normal execution mode, do nothing special here
      case (TEST_SPARSE_IJK)
        ! Execute tests for reading sparse arrays
        test_failed = .not. tests_read_sparse_ijk()
      case (TEST_MPI_OPERATORS)
        test_failed = .not. tests_mpi_operators()
      case (TEST_IBM_CELL_LOOKUP)
        test_failed = .not. tests_ibm_cell_lookup()
      case (TEST_NUDGE)
        test_failed = .not. tests_nudge()
      case (TEST_IBM_WALLFUN)
        test_failed = .not. tests_ibm_wallfun()
      case (TEST_PERIODIC_EBCORR)
        test_failed = .not. tests_periodic_ebcorr()
      case (TEST_MASSCORR)
        test_failed = .not. tests_masscorr()
      case (TEST_IBMNORM)
        test_failed = .not. tests_ibmnorm()
      case (TEST_EB)
        test_failed = .not. tests_eb()
      case (TEST_VEGETATION)
        test_failed = .not. tests_vegetation()
      case (TEST_CHECKSIM)
        test_failed = .not. tests_checksim()
      case (TEST_DRIVER_PLANES)
        test_failed = .not. tests_driver_planes()
      case (TEST_THERMODYNAMICS)
        test_failed = .not. tests_thermodynamics()
      case (TEST_TSTEP)
        test_failed = .not. tests_tstep()
      case (TEST_TIMEDEP)
        test_failed = .not. tests_timedep()
      case (TEST_POISSON)
        test_failed = .not. tests_poisson()
      case (TEST_ZGRID_METRICS)
        test_failed = .not. tests_zgrid_metrics()
      case (TEST_SGS_STATS)
        test_failed = .not. tests_sgs_statistics()
      case (TEST_FACET_FLUX)
        test_failed = .not. tests_facet_flux()
      case (TEST_SGS_ONEEQN)
        test_failed = .not. tests_sgs_oneeqn()
      case (TEST_LSTEND)
        test_failed = .not. tests_lstend()
      case (TEST_THERMO_LEVELS)
        test_failed = .not. tests_thermo_levels()
      case (TEST_MO_KERNELS)
        test_failed = .not. tests_mo_kernels()
      case (TEST_2DCOMP_INIT_EXIT)
        call tests_2decomp_init_exit
      case (TEST_IO)
        write(*,*) 'TEST_IO mode not yet implemented'
        invalid_runmode = .true.
      case default
        write(*,*) 'Unknown runmode:', runmode
        invalid_runmode = .true.
    end select

    call exitmpi

    if (invalid_runmode) then
      stop 1
    end if

    ! Return appropriate exit code for unit tests:
    ! 0 = success, 1 = failure
    if (test_failed) then
      stop 1
    else
      stop 0
    end if

  end subroutine execute_runmode_actions

end program uDALES
