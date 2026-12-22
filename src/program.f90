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
  use modglobal,         only : initglobal,rk3step,timeleft
  use modglobal,         only : runmode,RUN_COLDSTART,RUN_WARMSTART,RUN_DRIVER,RUN_STRATSTART,TEST_ROUNDTRIP,TEST_IO,TEST_SPARSE_IJK,TEST_2DCOMP_INIT_EXIT,TEST_MPI_OPERATORS,TEST_ZGRID_METRICS,TEST_SGS_STATS,TEST_TKE_OPERATORS,TEST_TKE_PAIRFORM,TEST_TKE_SGSFLUX
  use modstartup,        only : initrunparams,init2decomp,checkinitvalues,readinitfiles,exitmodules
  use modfields,         only : initfields
  use modsave,           only : writerestartfiles
  use modboundary,       only : initboundary,boundary,grwdamp,halos
  use modthermodynamics, only : initthermodynamics,thermodynamics
  use modsubgrid,        only : initsubgrid,subgrid
  use modforces,         only : calcfluidvolumes,forces,coriolis,lstend,fixuinf1,fixuinf2,fixthetainf,nudge,masscorr,shiftedPBCs,periodicEBcorr
  use modpois,           only : initpois,poisson
  use modibm,            only : initibm,createmasks,ibmwallfun,ibmnorm,bottom
  use vegetation,        only : init_vegetation, vegetation_forcing
  use modpurifiers,      only : createpurifiers,purifiers
  use modheatpump,       only : init_heatpump,heatpump,exit_heatpump
  use initfac,           only : readfacetfiles
  use modEB,             only : initEB,EB
  use moddriver,         only : initdriver
  use modchecksim,       only : initchecksim,checksim
  use modtimedep,        only : inittimedep,timedep
  use modadvection,      only : advection
  use modtstep,          only : tstep_update,tstep_integrate
  use modscalsource,     only : createscals,scalsource

!------------------------------------------------------------------------------
!     0.1     USE STATEMENTS FOR STATISTICAL AND INSTANTANEOUS OUTPUT ROUTINES
!------------------------------------------------------------------------------
  use modstatsdump,      only : initstatsdump,statsdump,exitstatsdump    !tg3315
  use stats,             only : stats_init,stats_main,stats_exit
  use tkestats,          only : tkestats_init,tkestats_start_sample,tkestats_capture,tkestats_sample_sgs,tkestats_main,tkestats_exit, &
                                TKE_ADV,TKE_SPBC,TKE_SGS,TKE_WBOT,TKE_COR,TKE_BUOY,TKE_LST,TKE_NUDGE,TKE_WIBM,TKE_MCOR,TKE_IBMN, &
                                TKE_HPUMP,TKE_VEG,TKE_DAMP,TKE_PRES,TKE_PURIF,TKE_TOTAL
  use instant,           only : instant_init,instant_main,instant_exit
  
!------------------------------------------------------------------------------
!     0.2     USE STATEMENTS FOR TESTS
!------------------------------------------------------------------------------
  use tests,             only : tests_read_sparse_ijk,tests_2decomp_init_exit,tests_mpi_operators
  use tests,             only : init_tests,tests_roundtrip,exit_tests,tests_zgrid_metrics,tests_sgs_statistics,tests_tke_operators,tests_tke_pairform,tests_tke_sgsflux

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

  ! Execute tests if needed
  call execute_runmode_actions

  call initfields

  call initboundary

  call initthermodynamics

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
  call tkestats_init                       ! after stats_init
  call instant_init

  call initEB

  call inittimedep

  call boundary

  call init_vegetation

  call createpurifiers

  call init_heatpump

  call print_time('After initialization')

!------------------------------------------------------
!   3.0   MAIN TIME LOOP
!------------------------------------------------------
  call starttimer
  do while ((timeleft>0) .or. (rk3step < 3))

!-----------------------------------------------------------------------
!   tkestats hook review (Task 2, step 7): every call between tstep_update and
!   tstep_integrate, checked by reading its body for assignments to up/vp/wp (or
!   to an actual argument aliased to them). "writes" = changes up/vp/wp.
!     timedep            writes up/vp/wp: no   (surface/nudge/lw/sw profiles only)
!     advection          writes up/vp/wp: yes  -> TKE_ADV (advec?_2nd also add -grad pres0;
!                                                 the capture moves that part to TKE_PRES)
!     shiftedPBCs        writes up/vp/wp: yes  -> TKE_SPBC
!     subgrid            writes up/vp/wp: yes  -> TKE_SGS (diffu/v/w)
!     bottom             writes up/vp/wp: yes  -> TKE_WBOT (wfuno/wfmneutral on up,vp)
!     coriolis           writes up/vp/wp: yes  -> TKE_COR
!     forces             writes up/vp/wp: yes  -> TKE_BUOY (dpdx, buoyancy)
!     lstend             writes up/vp/wp: yes  -> TKE_LST
!     nudge              writes up/vp/wp: yes  -> TKE_NUDGE
!     ibmwallfun         writes up/vp/wp: yes  -> TKE_WIBM (wallfunmom)
!     periodicEBcorr     writes up/vp/wp: no   (thlp/qtp only)
!     masscorr           writes up/vp/wp: yes  -> TKE_MCOR (luoutflowr/luvolflowr, lvoutflowr/lvvolflowr)
!     ibmnorm            writes up/vp/wp: yes  -> TKE_IBMN (solid(): normal-velocity forcing)
!     EB                 writes up/vp/wp: no   (facet energy balance, thlp/qtp only)
!     vegetation_forcing writes up/vp/wp: yes  -> TKE_VEG
!     heatpump           writes up/vp/wp: yes  -> TKE_HPUMP (wp(k+1)=0 at the fan face; it also
!                                                 resets wm/w0 there: see the report, lfan_hp only)
!     scalsource         writes up/vp/wp: no   (svp only)
!     fixuinf2           writes up/vp/wp: no   (only freestreamav/dgdt; hooked with TKE_MCOR, a no-op)
!     fixuinf1           writes up/vp/wp: yes  -> TKE_MCOR (ifixuinf==1)
!     grwdamp            writes up/vp/wp: yes  -> TKE_DAMP
!     poisson            writes up/vp/wp: yes  -> TKE_PRES (up -= dp/dx ..., wp(ke+1))
!     purifiers          writes up/vp/wp: yes  -> TKE_PURIF (sets the purifier cells to 0)
!   TKE_TOTAL (closure check only) uses up itself after the last hook.
!   Activity flags that must cover these writers are in tkestats_init; a hook for a
!   term marked inactive aborts the run if it sees a nonzero change.
!-----------------------------------------------------
    call tstep_update
    call tkestats_start_sample             ! right after tstep_update

    call timedep

!-----------------------------------------------------
!   3.2   ADVECTION AND DIFFUSION
!-----------------------------------------------------

    call advection ! includes predicted pressure gradient term
    call tkestats_capture(TKE_ADV)

    call shiftedPBCs
    call tkestats_capture(TKE_SPBC)

    call subgrid
    call tkestats_capture(TKE_SGS)
    call tkestats_sample_sgs

!-----------------------------------------------------
!   3.3   THE SURFACE LAYER
!-----------------------------------------------------

    call bottom
    call tkestats_capture(TKE_WBOT)

!-----------------------------------------------------
!   3.4   REMAINING TERMS
!-----------------------------------------------------

    call coriolis       !remaining terms of ns equation
    call tkestats_capture(TKE_COR)

    call forces         !remaining terms of ns equation
    call tkestats_capture(TKE_BUOY)

    call lstend         !large scale forcings
    call tkestats_capture(TKE_LST)

    call nudge          ! nudge top cells of fields to enforce steady-state
    call tkestats_capture(TKE_NUDGE)

    call ibmwallfun     ! immersed boundary forcing: only shear forces.
    call tkestats_capture(TKE_WIBM)
    call periodicEBcorr

    call masscorr       ! correct pred. velocity pup to get correct mass flow
    call tkestats_capture(TKE_MCOR)

    call ibmnorm        ! immersed boundary forcing: set normal velocities to zero
    call tkestats_capture(TKE_IBMN)

    call EB

    call vegetation_forcing
    call tkestats_capture(TKE_VEG)

    call heatpump
    call tkestats_capture(TKE_HPUMP)

    call scalsource     ! adds continuous forces in specified region of domain

!------------------------------------------------------
!   3.4   EXECUTE ADD ONS
!------------------------------------------------------
    call fixuinf2
    call tkestats_capture(TKE_MCOR)

    call fixuinf1
    call tkestats_capture(TKE_MCOR)

!-----------------------------------------------------------------------
!   3.5  PRESSURE FLUCTUATIONS, TIME INTEGRATION AND BOUNDARY CONDITIONS
!-----------------------------------------------------------------------
    call grwdamp        !damping at top of the model
    call tkestats_capture(TKE_DAMP)

    call poisson
    call tkestats_capture(TKE_PRES)

    call purifiers      !placing of purifiers here may need to be checked
    call tkestats_capture(TKE_PURIF)
    call tkestats_capture(TKE_TOTAL)

    call tstep_integrate

    call halos

    call checksim

    call statsdump     ! will depricate soon; contains tke budget only(not working)
    call stats_main
    call tkestats_main                     ! right after stats_main
    call instant_main

    call boundary

    !call fixthetainf ! deprecated

!-----------------------------------------------------
!   3.6   LIQUID WATER CONTENT AND DIAGNOSTIC FIELDS
!-----------------------------------------------------
    call thermodynamics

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
  call exit_heatpump
  call stats_exit
  call tkestats_exit
  call instant_exit
  !call exitmodules
  !call exittest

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
    use modmpi, only : comm3d, mpierr
    implicit none
    character(len=*), intent(in) :: phase_name
    real :: tnow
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
      case (RUN_COLDSTART, RUN_WARMSTART, RUN_DRIVER, RUN_STRATSTART)
        return
        ! Normal execution mode, do nothing special here
      case (TEST_SPARSE_IJK)
        ! Execute tests for reading sparse arrays
        test_failed = .not. tests_read_sparse_ijk()
      case (TEST_MPI_OPERATORS)
        test_failed = .not. tests_mpi_operators()
      case (TEST_ZGRID_METRICS)
        test_failed = .not. tests_zgrid_metrics()
      case (TEST_SGS_STATS)
        test_failed = .not. tests_sgs_statistics()
      case (TEST_TKE_OPERATORS)
        test_failed = .not. tests_tke_operators()
      case (TEST_TKE_PAIRFORM)
        test_failed = .not. tests_tke_pairform()
      case (TEST_TKE_SGSFLUX)
        test_failed = .not. tests_tke_sgsflux()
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
