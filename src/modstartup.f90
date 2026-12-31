!> \file modstartup.f90
!!  Initializes the run

!>
!! Initializes the run.
!>
!! Modstartup reads the namelists and initial data, sets the fields and calls
!! the inits of the other routines where necessary. Reading of the
!! restart files also live in this module.
!!  \author Jasper Tomas, TU Delft
!!  \author Chiel van Heerwaarden, Wageningen U.R.
!!  \author Thijs Heus,MPI-M
!!  \todo documentation
!!  \par Revision list
!
!  This file is part of DALES.
!
! DALES is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! DALES is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
!  Copyright 1993-2009 Delft University of Technology, Wageningen University, Utrecht University, KNMI
!

module modstartup

   use mpi
   use modglobal, mg_rv => rv
   use readnamelists, only : read_namelist_inputs, broadcast_config_parameters
   use modsurfdata
   use modfields
   use modpois
   use modboundary
   use modthermodynamics
   use modsubgrid
   use modmpi
   use modinlet
   use modinletdata
   use modibmdata
   use modforces
   use moddriver
   use modtimedep
   use modibm
   use decomp_2d
   implicit none
   ! private
   ! public :: startup,trestart
   save

   logical :: lEBclockrestored = .false. ! readrestartfiles restored tEB/tnextEB from the initf file;
                                         ! readinitfiles must then not re-anchor them at btime
   logical :: lmorestored = .false.      ! readrestartfiles restored the iwallmom = 4 state (initm files)

   contains

   subroutine initrunparams

      call read_namelist_inputs
      call broadcast_config_parameters

      tnextfac = dtfac
      tnextEB = dtEB
      dr = di
      di_test = di
      iangle = iangledeg*pi/180.
      thvs = thls*(1.+(mg_rv/rd - 1.)*qts)
      fkar2 = fkar**2

      allocate (wsvsurf(1:nsv))
      wsvsurf = wsvsurfdum(1:nsv)
      call MPI_BCAST(wsvsurf(1:nsv), nsv, MY_REAL, 0, comm3d, mpierr)
      allocate (wsvtop(1:nsv))
      wsvtop = wsvtopdum(1:nsv)
      if (nsv > 0) call MPI_BCAST(wsvtop(1:nsv), nsv, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(iadv_sv(1:nsv), nsv, MPI_INTEGER, 0, comm3d, mpierr)

   end subroutine initrunparams

   subroutine init2decomp
     use decomp_2d
     use decomp_2d_mpi, only : DECOMP_2D_COMM_CART_Z
     use modglobal, only : itot, jtot, ktot, BCxm, BCym, BCxm_periodic, Bcym_periodic
     use modmpi,    only : comm3d, comm1dx, comm1dy, &
                           myid, myidx, myidy, myid1dx, myid1dy, &
                           cmyidx, cmyidy, nprocx, nprocy, &
                           nbreast, nbrwest, nbrnorth, nbrsouth, &
                           nbrbotx, nbrtopx, nbrboty, nbrtopy, &
                           nproc_total, mpierr
     implicit none

     logical, dimension(3) :: periodic_bc
     integer, dimension(2) :: myids

     ! Set periodic boundary conditions based on namelists
     if (BCxm .eq. BCxm_periodic .and. nprocx > 1) then
       periodic_bc(1) = .true.
     else
       periodic_bc(1) = .false.
     end if

     if (BCym .eq. BCym_periodic .and. nprocy > 1) then
       periodic_bc(2) = .true.
     else
       periodic_bc(2) = .false.
     end if

     periodic_bc(3) = .false.

     ! Initialize 2decomp library
     call decomp_2d_init(itot,jtot,ktot,nprocx,nprocy,periodic_bc)

     ! Get the 2D Cartesian communicator
     comm3d = DECOMP_2D_COMM_CART_Z
     
     ! Get total number of processes
     call MPI_COMM_SIZE(comm3d, nproc_total, mpierr)

     ! Get my coordinates in 2D grid
     call MPI_CART_COORDS(comm3d, myid, 2, myids, mpierr)
     myidx = myids(1)
     myidy = myids(2)

     ! Generate string IDs for file naming
     write(cmyidx,'(i3.3)') myidx
     write(cmyidy,'(i3.3)') myidy

     ! Get neighbors in 2D grid (x and y directions)
     call MPI_CART_SHIFT(comm3d, 0, 1, nbrwest,  nbreast,  mpierr)
     call MPI_CART_SHIFT(comm3d, 1, 1, nbrsouth, nbrnorth, mpierr)

     ! Create 1D sub-communicators for specialized operations
     ! comm1dx: communication in x-direction only (y is collapsed)
     ! comm1dy: communication in y-direction only (x is collapsed)
     call MPI_CART_SUB(comm3d, (/.true., .false./), comm1dx, mpierr)
     call MPI_CART_SUB(comm3d, (/.false., .true./), comm1dy, mpierr)

     ! Get my rank in each 1D communicator
     call MPI_COMM_RANK(comm1dx, myid1dx, mpierr)
     call MPI_COMM_RANK(comm1dy, myid1dy, mpierr)

     ! Get neighbors in 1D directions
     ! These should be consistent with 2D neighbors:
     ! nbrbotx = nbrwest, nbrtopx = nbreast
     ! nbrboty = nbrsouth, nbrtopy = nbrnorth
     call MPI_CART_SHIFT(comm1dx, 0, 1, nbrbotx, nbrtopx, mpierr)
     call MPI_CART_SHIFT(comm1dy, 0, 1, nbrboty, nbrtopy, mpierr)

   end subroutine init2decomp


   subroutine checkinitvalues
      !-----------------------------------------------------------------|
      !                                                                 |
      !      Thijs Heus   TU Delft  9/2/2006                            |
      !                                                                 |
      !     purpose.                                                    |
      !     --------                                                    |
      !                                                                 |
      !      checks whether crucial parameters are set correctly        |
      !                                                                 |
      !     interface.                                                  |
      !     ----------                                                  |
      !                                                                 |
      !     *checkinitvalues* is called from *program*.                 |
      !                                                                 |
      !-----------------------------------------------------------------|

      use modsurfdata, only : ps, thls, qts, thvs
      use modglobal,   only : itot,ktot,jtot,ylen,xlen,dtmax,runtime, &
                              startfile,lwarmstart,lstratstart,lmoist, lbuoyancy, nsv, rv, rd, &
                              BCxm, BCxT, BCxq, BCxs, BCym, BCyT, BCyq, BCtopm, BCbotm, &
                              BCbotm_wfneutral, BCtopm_pressure, &
                              BCxm_periodic, BCxT_periodic, BCxq_periodic, &
                              BCxm_profile, BCxT_profile, BCxq_profile, &
                              BCxm_driver, BCxT_driver, BCxq_driver, BCxs_driver, &
                              BCym_periodic, BCym_profile, BCyT_periodic, BCyT_profile, &
                              BCyq_periodic, BCyq_profile, &
                              linoutflow,ltempeq,iwalltemp,iwallmoist,libm,iwallmom,iwallmom_mo,mo_maxslope,ustin,&
                              ipoiss,POISS_FFT2D,&
                              luoutflowr,lvoutflowr,&
                              lhdriver,lqdriver,lsdriver,ltrees,lEB,itree_mode,&
                              TREE_MODE_DRAG_ONLY,TREE_MODE_SVEG,TREE_MODE_LEGACY_SEB,&
                              lvfsparse,nnz,iexpnr
      use modmpi,      only : myid, comm3d, mpierr, nprocx, nprocy, abort_all_ranks
      use modglobal,   only : idriver
      implicit none
      character(len=32) :: vffile   ! vfsparse.inp.xxx, for the nnz consistency check
      character(len=256) :: vfline
      logical :: lvfexist, lvfentries
      integer :: ivf, ios

      if (mod(jtot, nprocy) /= 0) then
         if (myid == 0) then
            write (0, *) 'STOP ERROR IN NUMBER OF PROCESSORS'
            write (0, *) 'nprocy must divide jtot!!! '
            write (0, *) 'nprocy and jtot are: ', nprocy, jtot
         end if
         call MPI_FINALIZE(mpierr)
         stop 1
      end if

      if (ipoiss==POISS_FFT2D) then
        if(mod(itot,nprocx)/=0)then
          if(myid==0)then
            write(0,*)'STOP ERROR IN NUMBER OF PROCESSORS'
            write(0,*)'nprocx must divide itot!!! '
            write(0,*)'nprocx and itot are: ',nprocx,itot
          end if
          call MPI_FINALIZE(mpierr)
          stop 1
        end if
      end if

      if (mod(ktot, nprocy) /= 0) then ! Only when doing CR
         if (myid == 0) then
            write (0, *) 'STOP ERROR IN NUMBER OF PROCESSORS'
            write (0, *) 'nprocs must divide ktot!!! '
            write (0, *) 'nprocs and ktot are: ', nprocy, ktot
         end if
         call MPI_FINALIZE(mpierr)
         stop 1
      end if

      !Check Namoptions
      if (runtime < 0) then
         write(0, *) 'ERROR: runtime out of range/not set'
         stop 1
      end if
      if (dtmax < 0) then
         write(0, *) 'ERROR: dtmax out of range/not set'
         stop 1
      end if
      if (ps < 0) then
         write(0, *) 'ERROR: psout of range/not set'
         stop 1
      end if

      ! #375: thls/qts default to the sentinel -1; a negative thvs flips the sign
      ! of SGS buoyancy production and of the hydrostatic base state.
      if ((ltempeq .or. lbuoyancy) .and. (thls < 0.)) then
         if (myid == 0) then
            write(0, *) 'ERROR: thls not set (sentinel -1) but ltempeq or lbuoyancy is on.'
            write(0, *) '       Set thls in &BC to the surface liquid water potential temperature [K].'
         end if
         call abort_all_ranks(1)
      end if
      if (qts < 0.) then
         if (lmoist) then
            if (myid == 0) write(0, *) 'ERROR: qts not set (sentinel -1) but lmoist is on. Set qts in &BC [kg/kg].'
            call abort_all_ranks(1)
         else
            qts = 0.   ! dry run: surface humidity is irrelevant but enters thvs
            thvs = thls*(1.+(rv/rd - 1.)*qts)
         end if
      end if
      if ((iwallmom < 1) .or. (iwallmom > 4)) then
         if (myid == 0) write(0, *) 'ERROR: iwallmom must be 1, 2, 3 or 4, got ', iwallmom
         call abort_all_ranks(1)
      end if
      ! iwallmom = 4: Monin-Obukhov on the near-horizontal facets, from the prescribed facet
      ! fluxes (iwalltemp = 1: bctfz, and bcqfz on facets whose type has lGR = 1) or from the
      ! facet temperature (iwalltemp = 2; moisture: bcqfz, or the resistance law with iwallmoist = 2)
      if (iwallmom == iwallmom_mo) then
         if ((.not. libm) .or. (.not. ltempeq) .or. ((iwalltemp /= 1) .and. (iwalltemp /= 2))) then
            if (myid == 0) write(0, '(a)') 'ERROR: iwallmom = 4 (Monin-Obukhov facets) requires libm, ltempeq and iwalltemp = 1 or 2'
            call abort_all_ranks(1)
         end if
         if (lmoist .and. (iwallmoist /= 1) .and. (iwallmoist /= 2)) then
            if (myid == 0) write(0, '(a,i0)') 'ERROR: iwallmom = 4 with lmoist requires iwallmoist = 1 or 2, got ', iwallmoist
            call abort_all_ranks(1)
         end if
         if (lmoist .and. (iwallmoist == 2) .and. (iwalltemp /= 2)) then
            if (myid == 0) write(0, '(a)') 'ERROR: iwallmom = 4 with lmoist and iwallmoist = 2 (resistance law) requires iwalltemp = 2'
            call abort_all_ranks(1)
         end if
         if ((mo_maxslope < 0.) .or. (mo_maxslope >= 90.)) then
            if (myid == 0) write(0, *) 'ERROR: mo_maxslope must be in [0, 90) degrees, got ', mo_maxslope
            call abort_all_ranks(1)
         end if
         if (ustin < 0.) then
            if (myid == 0) write(0, *) 'ERROR: ustin must be >= 0 (0 = u* from Monin-Obukhov similarity), got ', ustin
            call abort_all_ranks(1)
         end if
      end if
      if (xlen < 0) then
         write(0, *) 'ERROR: xlen out of range/not set'
         stop 1
      end if
      if (ylen < 0) then
         write(0, *) 'ERROR: ylen out of range/not set'
         stop 1
      end if

      if ((lwarmstart) .or. (lstratstart)) then
         if (startfile == '') then
            write(0, *) 'ERROR: no restartfile set'
            stop 1
         end if
      end if

      if (ltrees) then
         select case (itree_mode)
         case (TREE_MODE_DRAG_ONLY, TREE_MODE_SVEG, TREE_MODE_LEGACY_SEB)
            continue
         case default
            if (myid == 0) then
               write(0, *) 'ERROR: invalid itree_mode. Supported values are 1 (drag only), 2 (sveg), 99 (legacy SEB).'
               write(0, *) 'Configured itree_mode = ', itree_mode
            end if
            stop 1
         end select

         if ((itree_mode == TREE_MODE_LEGACY_SEB) .and. lEB) then
            if (myid == 0) then
               write(0, *) 'ERROR: legacy tree SEB (itree_mode=99) cannot be combined with lEB=.true.'
            end if
            stop 1
         end if
      end if

      ! Supported wall treatments for heat and moisture (#409): 1 = prescribed flux, 2 = wall function
      if (iwalltemp /= 1 .and. iwalltemp /= 2) then
        if (myid == 0) write(0,*) 'ERROR: iwalltemp must be 1 or 2, got ', iwalltemp
        call MPI_FINALIZE(mpierr)
        stop 1
      end if
      if (iwallmoist /= 1 .and. iwallmoist /= 2) then
        if (myid == 0) write(0,*) 'ERROR: iwallmoist must be 1 or 2, got ', iwallmoist
        call MPI_FINALIZE(mpierr)
        stop 1
      end if
      if (libm .and. lmoist .and. iwallmoist == 2 .and. .not. (ltempeq .and. iwalltemp == 2)) then
        if (myid == 0) write(0,*) 'ERROR: iwallmoist = 2 needs the heat transfer coefficient: set ltempeq = .true. and iwalltemp = 2'
        call MPI_FINALIZE(mpierr)
        stop 1
      end if

      ! Call neutral wall function when air temperature not evolved or if constant heat flux.
      ! Only iwallmom = 2: under iwallmom = 4 the facets steeper than mo_maxslope choose the
      ! stability-corrected or the neutral wall function from iwalltemp themselves (modibm:wallfunmom).
      if (((ltempeq .eqv. .false.) .or. (iwalltemp==1)) .and. (iwallmom==2)) then
        if (myid==0) write(*,*) "Changing to neutral wall function"
         iwallmom = 3
         BCbotm = BCbotm_wfneutral
      end if

      select case(BCxm)
      case(BCxm_periodic)
        !if (myid == 0) write(*,*) "Periodic boundary conditions for velocity in x direction"

        if (ltempeq .and. (BCxT .ne. BCxT_periodic) .and. (myid == 0)) then
          write (*, *) "Warning: temperature not periodic in x, consider setting BCxT = ", BCxT_periodic
        end if

        if (lmoist .and. (BCxq .ne. BCxq_periodic) .and. (myid == 0)) then
          write (*, *) "Warning: moisture not periodic in x, consider setting BCxq = ", BCxq_periodic
        end if

      case(BCxm_profile)
         linoutflow = .true.
         call MPI_BCAST(linoutflow, 1, MPI_LOGICAL, 0, comm3d, mpierr)

         !if (myid == 0) write(*, *) "x inflow velocity given by profile"

         if (ltempeq .and. (BCxT .ne. BCxT_profile) .and. (myid == 0)) then
           write (*, *) "Warning: x inflow temperature not given by profile, &
                         &consider setting BCxT = ", BCxT_profile
         end if

         if (lmoist .and. (BCxq .ne. BCxq_profile) .and. (myid == 0)) then
           write (*, *) "Warning: x inflow moisture not given by profile, &
                        &consider setting BCxq = ", BCxq_profile
         end if

         if (BCtopm .ne. BCtopm_pressure) then
           if (myid==0) write (*, *) "inflow-outflow: allowing vertical velocity at top, setting BCtopm = 3"
           BCtopm = BCtopm_pressure
         end if

       case(BCxm_driver)
         linoutflow = .true.
         idriver = 2
         call MPI_BCAST(linoutflow, 1, MPI_LOGICAL, 0, comm3d, mpierr)
         call MPI_BCAST(idriver, 1, MPI_INTEGER, 0, comm3d, mpierr)

         !if (myid == 0) write (*, *) "x inflow velocity given by file from precursor simulation"

         if (ltempeq) then
           if (BCxT == BCxT_driver) then
             lhdriver = .true.
           else
             lhdriver = .false.
             if (myid==0) write (*, *) "Warning: x inflow temperature not given by precursor."
           end if
         end if

         if (lmoist) then
           if (BCxq == BCxq_driver) then
             lqdriver = .true.
           else
             lqdriver = .false.
             if (myid==0) write (*, *) "Warning: x inflow humidity not given by precursor."
           end if
         end if

         if (nsv > 0) then
           if (BCxs == BCxs_driver) then
             lsdriver = .true.
           else
             lsdriver = .false.
             if (myid == 0) write (*, *) "Warning: x inflow scalars not given by precursor."
           end if
         end if

         if (BCtopm .ne. BCtopm_pressure) then
            if (myid == 0) write (*, *) "inflow-outflow: allowing vertical velocity at top, setting BCtopm = 3"
            BCtopm = BCtopm_pressure
         end if
      end select

      select case(BCym)
      case(BCym_periodic)
        !if (myid == 0) write(*,*) "Periodic boundary conditions for velocity in y direction"

        if (ltempeq .and. (BCyT .ne. BCyT_periodic) .and. (myid == 0)) then
          write (*, *) "Warning: temperature not periodic in y, consider setting BCxT = ", BCxT_periodic
        end if

        if (lmoist .and. (BCyq .ne. BCyq_periodic) .and. (myid == 0)) then
          write (*, *) "Warning: moisture not periodic in y, consider setting BCxq = ", BCxq_periodic
        end if

      case(BCym_profile)
         linoutflow = .true.
         call MPI_BCAST(linoutflow, 1, MPI_LOGICAL, 0, comm3d, mpierr)

         !if (myid == 0) write(*, *) "y inflow velocity given by profile"

         if (ltempeq .and. (BCyT .ne. BCyT_profile) .and. (myid == 0)) then
           write (*, *) "Warning: y inflow temperature not given by profile, &
                         &consider setting BCyT = ", BCyT_profile
         end if

         if (lmoist .and. (BCyq .ne. BCyq_profile) .and. (myid == 0)) then
           write (*, *) "Warning: y inflow moisture not given by profile, &
                        &consider setting BCyq = ", BCyq_profile
         end if

         if (BCtopm .ne. BCtopm_pressure .and. (myid == 0)) then
           write (*, *) "Warning: allowing vertical velocity at top might be necessary, &
                         &consider setting BCtopm = ", BCtopm_pressure
         end if
       end select

       if ((luoutflowr) .and. (nprocx > 1)) then
          write(*, *) "Error: constant x outflow only possible for nprocx = 1."
          stop 1
       end if

       if ((lvoutflowr) .and. (nprocy > 1)) then
          write(*, *) "Error: constant y outflow only possible for nprocy = 1."
          stop 1
       end if

       ! nnz is how many lines of vfsparse.inp.xxx get read, and nothing else
       ! bounds that loop. Left unset it is zero, so the file is opened, no
       ! entry is read, and the energy balance runs with the facets unable to
       ! see each other - only the sky term survives. That is a silent loss of
       ! physics, not a crash, and it went unnoticed in a shipped case: on a
       ! geometry with sky view factors down to 0.53, roughly half of some
       ! facets' incoming longwave simply went missing.
       !
       ! Both preprocessors write nnz alongside the sparse file, so a namelist
       ! without it is stale rather than deliberate. Refuse to start - unless
       ! the sparse file itself has no entries: nnz = 0 is then the truth
       ! (facets that see no other facet, as in master's thermo tests), and
       ! the host solver reads the file that way without complaint.
       lvfentries = .false.
       if (lEB .and. lvfsparse .and. (nnz <= 0)) then
          write(vffile, '(A,I3.3)') 'vfsparse.inp.', iexpnr
          inquire(file=trim(vffile), exist=lvfexist)
          if (lvfexist) then
             open(newunit=ivf, file=trim(vffile), status='old', action='read')
             do
                read(ivf, '(A)', iostat=ios) vfline
                if (ios /= 0) exit
                if (len_trim(vfline) > 0) then
                   lvfentries = .true.
                   exit
                end if
             end do
             close(ivf)
          end if
       end if
       if (lEB .and. lvfsparse .and. (nnz <= 0) .and. lvfentries) then
          if (myid == 0) then
             ! cexpnr is not built until initglobal, which runs after this, so
             ! the experiment number is printed from iexpnr directly.
             write(0, '(A)')      'ERROR: lvfsparse = .true. requires nnz > 0 in &ENERGYBALANCE.'
             write(0, '(A,I3.3,A)') '  nnz is the number of entries to read from vfsparse.inp.', iexpnr, ','
             write(0, '(A,I0)')   '  and its current value is ', nnz
             write(0, '(A)')      '  With nnz <= 0 no view factor is read and the facets do not'
             write(0, '(A)')      '  exchange longwave at all, which no later check would catch.'
             write(0, '(A)')      '  The preprocessing writes nnz into the namelist; rerun it, or'
             write(0, '(A,I3.3)') '  set nnz to the number of lines in vfsparse.inp.', iexpnr
          end if
          call MPI_FINALIZE(mpierr)
          stop 1
       end if

   end subroutine checkinitvalues

   subroutine readinitfiles
      use readnamelists, only: irandom, krand, randu, randthl, randqt
      use modfields, only:u0, v0, w0, um, vm, wm, thlm, thl0, thl0h, qtm, qt0, qt0h, uinit, vinit, &
         ql0, ql0h, thv0h, sv0, svm, e12m, e120, &
         dqtdxls, dqtdyls, dqtdtls, dpdx, dpdxl, dpdyl, &
         wfls, whls, ug, vg, pgx, pgy, uprof, vprof, thlprof, qtprof, e12prof, svprof, &
         v0av, u0av, qt0av, thl0av, qt0av, sv0av, &
         thlpcar, thvh, thvf, IIc, IIcs, IIu, IIus, IIv, IIvs, IIw, IIws, thl0c !, exnf, exnh, presf, presh
            use modglobal,         only : ib,ie,ih,ihc,jb,je,jh,jhc,kb,ke,kh,khc,kmax,rk3step,rk3coef,rk3coefi,dtmax,dt,runtime,timeleft,timee,ntimee,ntrun,btime,dt_lim,nsv,&
         zh, dzf, dzh, rv, rd, cp, rlv, om23_gs, jgb, jge, Uinf, &
         e12min, dzh, cexpnr, ifinput, lwarmstart, lstratstart, trestart, numol, &
         ladaptive, tnextrestart, linoutflow, lper2inout, iinletgen, lreadminl, &
         ltempeq, prandtlmoli, &
         startfile, lprofforc, lcoriol,&
         idriver,dtdriver,driverstore,tdriverstart,tdriverstart_cold,tdriverdump,lchunkread,ibrank,lrandomize,BCxs,&
         tEB,tnextEB,dtEB,BCxs_custom,tfac,tnextfac,dtfac,BCxm,BCxm_profile,BCym,BCym_profile,jbrank,iwallmom,iwallmom_mo
      use modsubgriddata, only:ekm, ekh, loneeqn
      use modsurfdata, only:thls, sv_top
      ! use modsurface,        only : surface,dthldz
      use modboundary, only:boundary, tqaver, halos
      use modmpi, only:slabsum, myid, comm3d, mpierr, my_real, avexy_ibm
      use modthermodynamics, only:thermodynamics, calc_halflev
      use modibm,            only:mo_cells_update, lmoe12ghost, mo_e12ghost
      use modibmdata,        only:lmocells
      use modraddata,        only:iradiation, irad_none
      use modinletdata, only:Uinl, Urec, Wrec, u0inletbc, v0inletbc, w0inletbc, ubulk, vbulk, irecy, Utav, Ttav, &
         uminletbc, vminletbc, wminletbc, u0inletbcold, v0inletbcold, w0inletbcold, &
         storeu0inletbc, storev0inletbc, storew0inletbc, nstepread, nfile, Tinl, &
         Trec, tminletbc, t0inletbcold, t0inletbc, storet0inletbc, utaui, ttaui
      use modinlet, only:readinletfile
      use moddriver, only: readdriverfile,initdriver,drivergen,readdriverfile_chunk

      integer i, j, k, n

      real, allocatable :: height(:), th0av(:)
      real, dimension(ib - ih:ie + ih, jb - jh:je + jh, kb:ke + kh) :: thv0
      real, dimension(kb:ke) :: uaverage ! volume averaged u-velocity
      real, dimension(kb:ke) :: vaverage ! volume averaged v-velocity
      real, dimension(kb:ke) :: uaverager ! recycle plane
      real, dimension(kb:ke) :: uaveragei ! inlet plane
      real, dimension(kb:ke) :: taverager ! recycle plane
      real, dimension(kb:ke) :: taveragei ! inlet plane
      real, dimension(kb:ke + 1) :: waverage
      real, dimension(kb:ke+kh)  :: u_init, v_init, thl_init, qt_init
      real ran, ran1

      character(80) chmess

      allocate (height(kb:ke + kh))
      allocate (th0av(kb:ke + kh))

      if (lstratstart) then ! Switch

         ! Read restart files as in lwarmstart
         call readrestartfiles
         um = u0
         vm = v0
         wm = w0
         thlm = thl0 !do this before or just not?
         qtm = qt0
         svm = sv0
         e12m = e120

         ! Overwrite thlm, thl0, qtm, qt0 from prof.inp.xxx
         if (myid == 0) then
            open (ifinput, file='prof.inp.'//cexpnr)
            read (ifinput, '(a80)') chmess
            !write (*, '(a80)') chmess
            read (ifinput, '(a80)') chmess

            do k = kb, ke
               read (ifinput, *) &
                  height(k), &
                  thlprof(k), &
                  qtprof(k), &
                  uprof(k), &
                  vprof(k), &
                  e12prof(k)
            end do
            close (ifinput)

            ! write (*, *) 'height    thl     qt      u      v     e12'
            ! do k = ke, kb, -1
            !    write (*, '(f7.1,2f8.1,3f7.1)') &
            !       height(k), &
            !       thlprof(k), &
            !       qtprof(k), &
            !       uprof(k), &
            !       vprof(k), &
            !       e12prof(k)
            !
            ! end do
         end if !myid=0

         ! MPI broadcast thl and qt
         call MPI_BCAST(thlprof, kmax, MY_REAL, 0, comm3d, mpierr)
         call MPI_BCAST(qtprof, kmax, MY_REAL, 0, comm3d, mpierr)

         do k = kb, ke
            do j = jb - 1, je + 1
               do i = ib - 1, ie + 1
                  thl0(i, j, k) = thlprof(k)
                  thlm(i, j, k) = thlprof(k)
                  qt0(i, j, k) = qtprof(k)
                  qtm(i, j, k) = qtprof(k)
               end do
            end do
         end do

         !ILS13 reintroduced thv !tg3315 this part may wrong, could need to use
         call calc_halflev
         ! exnf = (presf/pref0)**(rd/cp)  !exner functions not in restart files
         ! anymore.. or at least not read
         ! exnh = (presh/pref0)**(rd/cp)

         !   write(*,*) "exnf",enf
         !   write(*,*) "exnh",exnh
         do k = kb, ke + kh
            do j = jb, je
               do i = ib, ie
                  !write(*,*) "thl0h",thl0h(i,j,k)
                  thv0h(i, j, k) = (thl0h(i, j, k) + rlv*ql0h(i, j, k)/(cp)) &
                                   *(1 + (rv/rd - 1)*qt0h(i, j, k) - rv/rd*ql0h(i, j, k))
               end do
            end do
         end do

         thv0 = 0.
         do j = jb, je
            do i = ib, ie
               do k = kb, ke + kh
                  thv0(i, j, k) = (thl0(i, j, k) + rlv*ql0(i, j, k)/(cp)) &
                                  *(1 + (rv/rd - 1)*qt0(i, j, k) - rv/rd*ql0(i, j, k))
               end do
            end do
         end do

         thvh = 0.
         ! call slabsum(thvh,kb,ke,thv0h,ib-ih,ie+ih,jb-jh,je+jh,kb-kh,ke+kh,ib,ie,jb,je,kb,ke) ! redefine halflevel thv using calculated thv
         call avexy_ibm(thvh(kb:ke+kh),thv0h(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIw(ib:ie,jb:je,kb:ke+kh),IIws(kb:ke+kh),.false.)
         ! thvh = thvh/rslabs

         thvf = 0.0
         call avexy_ibm(thvf(kb:ke+kh),thv0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIc(ib:ie,jb:je,kb:ke+kh),IIcs(kb:ke+kh),.false.)
         ! call slabsum(thvf,kb,ke,thv0,ib-ih,ie+ih,jb-jh,je+jh,kb-kh,ke+kh,ib,ie,jb,je,kb,ke)
         ! thvf = thvf/rslabs

         ! iradiation /= 0: the longwave scheme needs rhof and exnf before the first update; the
         ! restart files do not hold them, so diagnose them (and the other thermodynamic fields)
         ! from the restored and overwritten fields, as the warm start does. With iwallmom = 4 the
         ! Monin-Obukhov state is not read (initm): it starts as on a cold start at the first visit
         ! of each section, the thermodynamic profiles having been replaced.
         if (iradiation /= irad_none) call thermodynamics(lrestart=.true.)

      else !if not lstratstart

         if (.not. lwarmstart) then

            !********************************************************************

            !    1.0 prepare initial fields from files 'prof.inp' and 'scalar.inp'
            !    ----------------------------------------------------------------

            !--------------------------------------------------------------------
            !    1.1 read fields
            !-----------------------------------------------------------------

            dt = dtmax/100.
            timee = 0.
            if (myid == 0) then
               open (ifinput, file='prof.inp.'//cexpnr)
               read (ifinput, '(a80)') chmess
               !write (*, '(a80)') chmess
               read (ifinput, '(a80)') chmess

               do k = kb, ke
                  read (ifinput, *) &
                     height(k), &
                     thlprof(k), &
                     qtprof(k), &
                     uprof(k), &
                     vprof(k), &
                     e12prof(k)
               end do

               ! Apply rotation in horizontal
               !write (6, *) 'iangle = ', iangle

               !uprofrot = uprof*cos(iangle) - vprof*sin(iangle)
               !vprofrot = vprof*cos(iangle) + uprof*sin(iangle)
               !uprof = uprofrot
               !vprof = vprofrot

               close (ifinput)
               ! write (*, *) 'height    thl     qt      u      v     e12'
               ! do k = ke, kb, -1
               !    !write (*, '(f7.1,2f8.1,3f7.1)') &
               !    write (*, *) &
               !       height(k), &
               !       thlprof(k), &
               !       qtprof(k), &
               !       uprof(k), &
               !       vprof(k), &
               !       e12prof(k)
               !
               ! end do

               if (loneeqn) then
                 if (minval(e12prof(kb:ke)) < e12min) then
                   write (*, *) 'e12 value is zero (or less) in prof.inp'
                   do k = kb, ke
                     e12prof(k) = max(e12prof(k), e12min)
                   end do
                 end if
               end if

            end if ! end if myid==0
            ! MPI broadcast numbers reading
            call MPI_BCAST(thlprof, kmax, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(qtprof, kmax, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(uprof, kmax, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(vprof, kmax, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(e12prof, kmax, MY_REAL, 0, comm3d, mpierr)
            do k = kb, ke
            do j = jb - 1, je + 1
            do i = ib - 1, ie + 1
               thl0(i, j, k) = thlprof(k)
               thlm(i, j, k) = thlprof(k)
               qt0(i, j, k) = qtprof(k)
               qtm(i, j, k) = qtprof(k)
               u0(i, j, k) = uprof(k)
               um(i, j, k) = uprof(k)
               v0(i, j, k) = vprof(k)
               vm(i, j, k) = vprof(k)
               w0(i, j, k) = 0.0
               wm(i, j, k) = 0.0
               e120(i, j, k) = e12prof(k)
               e12m(i, j, k) = e12prof(k)
               !        ekm (i,j,k) = 0.0
               !        ekh (i,j,k) = 0.0
               ekm(i, j, k) = numol
               ekh(i, j, k) = numol
            end do
            end do
            end do

            do k = kb, ke
               do j = jb - jhc, je + jhc
                  do i = ib - ihc, ie + ihc
                     thl0c(i, j, k) = thlprof(k)
                  end do
               end do
            end do

            ! if (ibrank) then
            ! do j=jb-1,je+1
            !   um(ib,j,kb:ke) = uprof
            !   um(ib-1,j,kb:ke) = uprof
            ! end do
            ! end if
            !
            ! if (ierank) then
            ! do j=jb-1,je+1
            !   !um(ie,j,kb:ke) = uprof
            !   um(ie+1,j,kb:ke) = uprof
            ! end do
            ! end if


            ekh(:, :, ke + 1) = ekh(:, :, ke) ! also for start up

            ! ILS13 30.11.17, added, not sure if necessary
            ! ILS13 30.11.1, commented
            do j = jb - jh, je + jh
               do i = ib - ih, ie + ih
                  thl0(i, j, ke + 1) = thl0(i, j, ke)
                  thl0(i, j, kb - 1) = thl0(i, j, kb)
               end do
            end do

            if (lrandomize) then
              !! add random fluctuations
              krand = min(krand, ke)
              ! Field tags: 1 = u, 2 = v, 3 = w, 4 = thl, 5 = qt. The m and 0 fields of
              ! thl and qt get the same deviate (they are equal at start-up).
              ! DALES dev 075ac4e src/modstartup.f90:randomize_new perturbs qt and thl, m and 0
              ! (the DALES momentum noise is disabled there); uDALES perturbs u, v, w too.
              do k = kb, krand
                call randomize_field(um, k, randu, irandom, 1, ih, jh)
                call randomize_field(vm, k, randu, irandom, 2, ih, jh)
                call randomize_field(wm, k, randu, irandom, 3, ih, jh)
              end do
              if (randthl > 0.) then
                do k = kb, krand
                  call randomize_field(thlm, k, randthl, irandom, 4, ih, jh)
                  call randomize_field(thl0, k, randthl, irandom, 4, ih, jh)
                end do
                ! the kappa advection scheme works on the copy thl0c: keep it equal to thl0
                thl0c(ib:ie, jb:je, kb:krand) = thl0(ib:ie, jb:je, kb:krand)
              end if
              if (randqt > 0.) then
                ! as in DALES the amplitude is capped at qt, so that qt stays >= 0
                do k = kb, krand
                  call randomize_field(qtm, k, randqt, irandom, 5, ih, jh, cap_by_field=.true.)
                  call randomize_field(qt0, k, randqt, irandom, 5, ih, jh, cap_by_field=.true.)
                end do
              end if
            end if

            !       do k=kb+1,ke-1
            !       do j=jb,je
            !       do i=ib+1,ie-1
            !         call random_number(ran)
            !         ran1 = -1. +2.*ran
            !         wm(i,j,k)=wm(i,j,k)+ 0.1*Uinf*ran1
            !       end do
            !       end do
            !       end do
            !
            !       do k=kb+1,ke-1
            !       do j=jb,je
            !       do i=ib+2,ie-1
            !         call random_number(ran)
            !         ran1 = -1. +2.*ran
            !         um(i,j,k)=um(i,j,k)+ 0.1*Uinf*ran1
            !       end do
            !       end do
            !       end do
            !
            !       do k=kb+1,ke-1
            !       do j=jb,je
            !       do i=ib+1,ie-1
            !         call random_number(ran)
            !         ran1 = -1. +2.*ran
            !         vm(i,j,k)=vm(i,j,k)+ 0.1*Uinf*ran1
            !       end do
            !       end do
            !       end do

            ! SO: Manually override fields

            ! if (((BCxm == 1) .and. (BCym == 1)) .or. ((BCxm == 6) .and. (BCym == 6))) then
            !   ! TGV (assumes equidistant x grid)
            !   do i = ib-1,ie+1
            !     do j = jb-1,je+1
            !       do k = kb-1,ke+1
            !         um(i,j,k) = 1. * sin(4.*atan(1.) * 2. * (dx*((i-1)+myidx*imax)) / ylen) &
            !         * cos(4.*atan(1.) * 2. * (dy*((0.5+(j-1))+myidy*jmax)) / ylen) !&
            !         !* cos(4.*atan(1.) * 2. * zf(k) / ylen)
            !         vm(i,j,k) = 1. *-cos(4.*atan(1.) * 2. * (dx*((0.5+(i-1))+myidx*imax)) / ylen)  &
            !         * sin(4.*atan(1.) * 2. * (dy*((j-1)+myidy*jmax)) / ylen) !&
            !         !* cos(4.*atan(1.) * 2. * zf(k) / ylen)
            !         wm(i,j,k) = 0.
            !       end do
            !     end do
            !   end do
            ! end if

            ! ! For shear case
            ! um(:,:,ke+1) = um(:,:,ke)
            ! um(ib-1,:,:) = um(ib,:,:)
            ! um(ie-1,:,:) = um(ie,:,:)
            ! um(:,jb-1,:) = um(:,jb,:)
            ! um(:,je+1,:) = um(:,je,:)

            u0 = um
            v0 = vm
            w0 = wm

            call halos

            uinit = um
            vinit = vm

            ! ! zeros
            ! do i = ib,ie
            !   do j = jb,je
            !     do k = kb,ke
            !       um(i,j,k) = 0.
            !       u0(i,j,k) = um(i,j,k)
            !       uinit(i,j,k) = um(i,j,k)
            !       vm(i,j,k) = 0.
            !       v0(i,j,k) = vm(i,j,k)
            !       vinit(i,j,k) = vm(i,j,k)
            !       wm(i,j,k) = 0.
            !       w0(i,j,k) = 0.
            !     end do
            !   end do
            ! end do

            ! ! ones
            ! do i = ib,ie
            !   do j = jb,je
            !     do k = kb,ke
            !       um(i,j,k) = 1.
            !       u0(i,j,k) = um(i,j,k)
            !       uinit(i,j,k) = um(i,j,k)
            !       vm(i,j,k) = 1.
            !       v0(i,j,k) = vm(i,j,k)
            !       vinit(i,j,k) = vm(i,j,k)
            !       wm(i,j,k) = 0.
            !       w0(i,j,k) = 0.
            !     end do
            !   end do
            ! end do

            ! do i = ib,ie
            !   do j = jb,je
            !     do k = kb,ke
            !       um(i,j,k) = (i + myidx*imax) * (j + myidy*jmax)
            !       u0(i,j,k) = (i + myidx*imax) * (j + myidy*jmax)
            !       vm(i,j,k) = 0.
            !       v0(i,j,k) = 0.
            !       wm(i,j,k) = 0.
            !       w0(i,j,k) = 0.
            !     end do
            !   end do
            ! end do

            uaverage = 0.
            ! call slabsum(uaverage, kb, ke, um, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke)
            do k = kb, ke
               uaverage(k) = uprof(k)*dzf(k)
            end do
            ubulk = sum(uaverage(kb:ke))/(zh(ke + 1) - zh(kb)) ! averaged u-velocity inflow profile
            !write (6, *) 'Modstartup: ubulk=', ubulk
            vaverage = 0.
            ! call slabsum(vaverage, kb, ke, vm, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke)
            do k = kb, ke
               vaverage(k) = vprof(k)*dzf(k)
            end do
            vbulk = sum(vaverage(kb:ke))/(zh(ke + 1) - zh(kb)) ! averaged u-velocity inflow profile

            ! Set average inlet profile to initial inlet profile in case of inletgenerator mode
            if (iinletgen == 1) then

               uaverage = 0.
               call slabsum(uaverage, kb, ke, um, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke)
               do k = kb, ke
                  uaverage(k) = uprof(k)*dzf(k)
               end do
               ubulk = sum(uaverage(kb:ke))/(zh(ke + 1) - zh(kb)) ! volume-averaged u-velocity
               write (6, *) 'Modstartup: ubulk=', ubulk
               Utav(ib:ie, kb:ke) = um(ib:ie, jb, kb:ke)
               Uinl = um(ib, jb, kb:ke) ! set the initial time-averaged inlet profile equal to um
               Urec = um(ib, jb, kb:ke) ! set the initial time-averaged inlet profile equal to um
               Wrec(kb:ke + 1) = wm(ib, jb, kb:ke + 1) ! set the initial time-averaged inlet profile equal to mean w-profile
               u0inletbcold(jb:je, kb:ke) = um(ib, jb:je, kb:ke)
               v0inletbcold(jb:je, kb:ke) = vm(ib - 1, jb:je, kb:ke)
               w0inletbcold(jb:je, kb:ke + 1) = wm(ib - 1, jb:je, kb:ke + 1)
               uminletbc(jb:je, kb:ke) = um(ib, jb:je, kb:ke)
               vminletbc(jb:je, kb:ke) = vm(ib - 1, jb:je, kb:ke)
               wminletbc(jb:je, kb:ke) = wm(ib - 1, jb:je, kb:ke)
               u0inletbc(jb:je, kb:ke) = um(ib, jb:je, kb:ke)
               v0inletbc(jb:je, kb:ke) = vm(ib - 1, jb:je, kb:ke)
               w0inletbc(jb:je, kb:ke + 1) = wm(ib - 1, jb:je, kb:ke + 1)
               utaui = sqrt(abs(2*numol*Uinl(kb)/dzf(kb))) ! average streamwise friction at inlet (need for first time step)

               if (ltempeq) then
                  Ttav(ib:ie, kb:ke) = thlm(ib:ie, jb, kb:ke) ! set the initial time-averaged inlet profile equal to thlm
                  Tinl = thlm(ib, jb, kb:ke) ! set the initial time-averaged inlet profile equal to thlm
                  Trec = thlm(ib, jb, kb:ke) ! set the initial time-averaged inlet profile equal to thlm
                  t0inletbcold(jb:je, kb:ke) = thlm(ib - 1, jb:je, kb:ke)
                  t0inletbc(jb:je, kb:ke) = thl0(ib - 1, jb:je, kb:ke)
                  tminletbc(jb:je, kb:ke) = thlm(ib - 1, jb:je, kb:ke)
                  ttaui = numol*prandtlmoli*2.*(Tinl(kb) - thls)/(dzf(kb)*utaui) ! average friction temp. at inlet (need for first time step)
               end if

               ! add random perturbations
               if (myid == 0) then
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  write (6, *) 'random=', ran, ran1
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  write (6, *) 'random=', ran, ran1
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  write (6, *) 'random=', ran, ran1
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  write (6, *) 'random=', ran, ran1
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  write (6, *) 'random=', ran, ran1
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  write (6, *) 'random=', ran, ran1
               end if

               do k = kb + 1, kb + 48
               do j = jb, je
               do i = ib + 1, ie - 1
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  wm(i, j, k) = wm(i, j, k) + 0.1*Uinf*ran1
               end do
               end do
               end do

               !       do k=kb+1,ke-1
               do k = kb + 1, kb + 48
               do j = jb, je
               do i = ib + 2, ie - 1
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  um(i, j, k) = um(i, j, k) + 0.1*Uinf*ran1
               end do
               end do
               end do

               !       do k=kb+1,ke-1
               do k = kb + 1, kb + 48
               do j = jb, je
               do i = ib + 1, ie - 1
                  call random_number(ran)
                  ran1 = -1.+2.*ran
                  vm(i, j, k) = vm(i, j, k) + 0.1*Uinf*ran1
               end do
               end do
               end do

               u0 = um
               v0 = vm
               w0 = wm

            else if (iinletgen == 2) then

               nfile = nfile + 1
               call readinletfile
               u0inletbc(:, :) = storeu0inletbc(:, :, nstepread)
               v0inletbc(:, :) = storev0inletbc(:, :, nstepread)
               w0inletbc(:, :) = storew0inletbc(:, :, nstepread)
               uminletbc(:, :) = storeu0inletbc(:, :, nstepread)
               vminletbc(:, :) = storev0inletbc(:, :, nstepread)
               wminletbc(:, :) = storew0inletbc(:, :, nstepread)
               ! determine bulk velocity
               call slabsum(uaverage, kb, ke, u0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke)
               uaverage = uaverage/((ie - ib + 1)*(jge - jgb + 1)) ! this gives the i-j-averaged velocity (only correct for equidistant grid?)
               do k = kb, ke
                  uaverage(k) = uaverage(k)*dzf(k)
               end do
               ubulk = sum(uaverage(kb:ke))/(zh(ke + 1) - zh(kb)) ! volume-averaged u-velocity
               write (6, *) 'Modstartup: ubulk=', ubulk

            elseif (idriver==2) then ! idriver

               if (ibrank) then
                  if (lchunkread) then
                      call readdriverfile_chunk
                  else
                     call readdriverfile
                  end if
                  call drivergen
               end if

               ! do k = kb, ke
               !    do j = jb-1, je+1
               !       do i = ib-1, ie+1
               !          u0(i, j, k) = u0driver(j, k)
               !          um(i, j, k) = umdriver(j, k)
               !          v0(i, j, k) = v0driver(j, k)
               !          vm(i, j, k) = vmdriver(j, k)
               !       end do
               !    end do
               ! end do

               ! if(myid==0) then
                 ! write(*,*) 'Driver inlet velocity'
                 ! do n=1,driverstore
                   ! write (*,'(f9.2,e20.12)') storetdriver(n),     storeu0driver(1,32,n)
                 ! end do
               ! endif

              ! call slabsum(uaverage,kb,ke,u0,ib-1,ie+1,jb-1,je+1,kb-1,ke+1,ib,ie,jb,je,kb,ke)
              ! uaverage = uaverage / ((ie-ib+1)*(jge-jgb+1))  ! this gives the i-j-averaged velocity (only correct for equidistant grid?)

              ! call avexy_ibm(uaverage(kb:ke),u0(ib:ie,jb:je,kb:ke),ib,ie,jb,je,kb,ke,kh,IIu(ib:ie,jb:je,kb:ke),IIus(kb:ke),.false.)
              ! do k=kb,ke
              !   uaverage(k) = uaverage(k)*dzf(k)
              ! end do
              ubulk = sum(uaverage(kb:ke))/(zh(ke+1)-zh(kb)) !volume-averaged u-velocity

              ! if (myid==0) then
              !    write(6,*) 'Modstartup: ubulk=',ubulk
              ! end if

            elseif (idriver==1) then

               if (runtime < tdriverstart) then
                  if (myid==0) write(*,*) 'Warning! No driver files will be written as runtime < tdriverstart.'
               else
                  trestart = (tdriverstart + (driverstore-1)*dtdriver)
                  if (myid==0) then
                     write(*,'(A,F15.5)') 'Warning! for driver simulation, trestart gets set as &
                                           (tdriverstart + (driverstore-1)*dtdriver), ignoring the &
                                           trestart mentioned in namoptions. Hence, trestart = ',(tdriverstart + (driverstore-1)*dtdriver)
                     if (runtime >= tdriverstart .and. runtime+1e-10 < (tdriverstart + (driverstore-1)*dtdriver)) then
                        write(*,*) 'Warning! Driver files cannot be written upto ', driverstore, ' steps. &
                                    &Consider taking runtime >= (tdriverstart + (driverstore-1)*dtdriver).'
                     end if
                  end if
               end if

              call drivergen

            end if

            if (nsv>0) then !tg3315 set these variables here for now and repeat for warmstart

              svprof = 0.
              if (myid == 0) then
                open (ifinput, file='scalar.inp.'//cexpnr)
                read (ifinput, '(a80)') chmess
                read (ifinput, '(a80)') chmess
                do k = kb, ke
                   read (ifinput, *) &
                      height(k), &
                      (svprof(k, n), n=1, nsv)
                end do
                ! open (ifinput, file='scalar.inp.'//cexpnr)
                ! write (6, *) 'height   sv(1) --------- sv(nsv) '
                ! do k = ke, kb, -1
                !    write (6, *) &
                !       height(k), &
                !       (svprof(k, n), n=1, nsv)
                ! end do
              end if ! end if myid==0

              call MPI_BCAST(svprof, (ke + kh - (kb - kh))*nsv, MY_REAL, 0, comm3d, mpierr)

              if (BCxs /= BCxs_custom) then
                 do k = kb, ke
                    do j = jb - 1, je + 1
                       do i = ib - 1, ie + 1
                          do n = 1, nsv
                             sv0(i, j, k, n) = svprof(k, n)
                             svm(i, j, k, n) = svprof(k, n)
                          end do
                       end do
                    end do
                 end do
              end if

              allocate(sv_top(1:nsv))
              sv_top(:) = svprof(ke,1:nsv)

              call MPI_BCAST(sv_top, nsv, MY_REAL, 0, comm3d, mpierr)

              !write(*,*) 'svprof', svprof
              !write(*,*) 'sv_top', sv_top

              !do n = 1,nsv
              !  do j = jb - jhc, je + jhc
              !    do i = ib - ihc, ie + ihc
              !      svm(i, j, ke + 1, n) = svm(i, j, ke)
              !      sv0(i, j, kb - 1, n) = sv0(i, j, kb)
              !    end do
              !  end do
              !end do

            end if

            !-----------------------------------------------------------------
            !    2.2 Initialize surface layer
            !-----------------------------------------------------------------

         !ILS13 reintroduced thv !tg3315 this part may wrong, could need to use
         call calc_halflev
         ! exnf = (presf/pref0)**(rd/cp)  !exner functions not in restart files
         ! anymore.. or at least not read
         ! exnh = (presh/pref0)**(rd/cp)
         !
         ! call boundary ! tg3315 17.10.17 having this in startup was causing issues for running with lmoist ! turned of when pot. temp = temp.
         ! SO: can't do this yet because uses u0 and it does not include halo cells
         call thermodynamics ! turned off when pot. temp = temp.
         ! iwallmom = 4: DALES readinitfiles calls its surface and then thermodynamics again, so the
         ! first subgrid call sees the surface-layer dthvdz above horizontal Monin-Obukhov facets.
         ! mo_cells_update reads u0, v0 at i+1, j+1, so the halos are filled first.
         if (lmocells) then             ! collective (halos): the global flag
            call halos
            call mo_cells_update(.true.)
            call thermodynamics
         end if
         !
         !    call boundary
         !    call thermodynamics ! turned off when pot. temp = temp.

         else !if lwarmstart
            !write (*, *) "doing warmstart"
            call readrestartfiles

            ! The restart files hold levels kb..ke+kh only; the ghost level kb-1 is used by
            ! calc_halflev below (and by the cold start, which mirrors it), so set it here
            ! instead of leaving uninitialised memory that can raise a floating-point trap.
            thl0(:, :, kb - 1) = thl0(:, :, kb)
            qt0(:, :, kb - 1)  = qt0(:, :, kb)

            ! average initial profiles
            call avexy_ibm(u_init(kb:ke+kh),u0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIu(ib:ie,jb:je,kb:ke+kh),IIus(kb:ke+kh),.false.)
            call avexy_ibm(v_init(kb:ke+kh),v0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIv(ib:ie,jb:je,kb:ke+kh),IIvs(kb:ke+kh),.false.)
            call avexy_ibm(thl_init(kb:ke+kh),thl0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIc(ib:ie,jb:je,kb:ke+kh),IIcs(kb:ke+kh),.false.)
            call avexy_ibm(qt_init(kb:ke+kh),qt0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIc(ib:ie,jb:je,kb:ke+kh),IIcs(kb:ke+kh),.false.)

            if (myid == 0) then
               ! Read profiles from file (potentially for forcing)
               open (ifinput, file='prof.inp.'//cexpnr)
               read (ifinput, '(a80)') chmess
               !write (*, '(a80)') chmess
               read (ifinput, '(a80)') chmess

               do k = kb, ke
                  read (ifinput, *) &
                     height(k), &
                     thlprof(k), &
                     qtprof(k), &
                     uprof(k), &
                     vprof(k), &
                     e12prof(k)
               end do
               close (ifinput)

               ! Write initial profile
               open (ifinput, file='prof_restart.'//cexpnr)
               write (ifinput, *) '# SDBL flow'
               write (ifinput, *) '# z thl qt u v e12'
               do k = kb, ke
                  write (ifinput, '(f20.15,5f12.6)') &
                     height(k), &
                     thl_init(k), &
                     qt_init(k), &
                     u_init(k), &
                     v_init(k), &
                     e12prof(k)
               end do
               close (ifinput)

               ! Apply rotation in horizontal
               !write (6, *) 'iangle = ', iangle

               !uprofrot = uprof*cos(iangle) - vprof*sin(iangle)
               !vprofrot = vprof*cos(iangle) + uprof*sin(iangle)
               !uprof = uprofrot
               !vprof = vprofrot

               if (loneeqn) then
                 if (minval(e12prof(kb:ke)) < e12min) then
                   write (*, *) 'e12 value is zero (or less) in prof.inp'
                   do k = kb, ke
                     e12prof(k) = max(e12prof(k), e12min)
                   end do
                 end if
               end if

            end if ! end if myid==0
            ! MPI broadcast numbers reading
            call MPI_BCAST(thlprof, kmax, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(qtprof, kmax, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(uprof, kmax, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(vprof, kmax, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(e12prof, kmax, MY_REAL, 0, comm3d, mpierr)
            btime = timee
            um = u0
            vm = v0
            wm = w0
            thlm = thl0
            qtm = qt0
            svm = sv0 ! What if nsv=0?
            e12m = e120

            ! The kappa scheme advects thl through its wide-halo copy thl0c, which the
            ! cold start fills from the profile but the restart files do not carry; it is
            ! only refreshed in tstep_integrate, after the first advection. Fill its
            ! interior here so the first substep of a warm start advects the restarted
            ! field instead of the allocation value (zero); the halo exchange below
            ! completes the ihc-wide halo.
            if (ltempeq) thl0c(ib:ie, jb:je, kb:ke) = thl0(ib:ie, jb:je, kb:ke)

            ! Exchange the halos, as the cold start does once its fields are built.
            ! The restart files carry the one-cell halo only; the outer cells of the
            ! scalars (ihc = 2, and the kappa scheme reads i-2 on the upwind face) would
            ! otherwise hold their allocation value until the loop's own exchange, which
            ! runs after the first advection, so a warm start diverged from the run it
            ! continued at the west boundary: by 1e-11 on a smooth scalar and 5e-5 once the
            ! limiter had a rough field to switch on.
            call halos

            ekm(:, :, :) = numol
            ekh(:, :, :) = numol*prandtlmoli !tg3315 added because wttop using ekh in modboundary which is called in startup

            ekh(:, :, ke + 1) = ekh(:, :, ke) ! also for start up

            if (idriver==1) then
              !driverstore = (timeleft - tdriverstart)/dtdriver + 1
              !if(myid==0) then
              !  write(*,*) 'driverstore: ', driverstore
              !end if
               if (timee>=tdriverstart) then

                  tdriverstart_cold = tdriverstart
                  tdriverstart = timee
                  trestart = (driverstore-1)*dtdriver

                  if (myid==0) then
                     write(*,'(A,F15.5)') "Warning! during warmstart of driver simulat ion, tdriverstart &
                                           &gets overwritten by the time instant of initd restartfile, ignoring the &
                                           &tdriverstart mentioned in namoptions. Hence, tdriverstart = ",timee
                     write(*,'(A,F15.5)') 'Warning! for this driver simulation, trestart gets set as &
                                           (driverstore-1)*dtdriver, ignoring the trestart mentioned &
                                           in namoptions. Hence, trestart = ',(driverstore-1)*dtdriver
                     if ( runtime < (driverstore-1)*dtdriver ) then
                        write(*,*) 'Warning! Driver files cannot be written upto ', driverstore, ' steps. &
                                    &Consider taking runtime >= (driverstore-1)*dtdriver).'
                     end if
                  end if

               else ! if (timee<tdriverstart)
                  trestart = (tdriverstart + (driverstore-1)*dtdriver) - btime
                  if (myid==0) then
                     write(*,'(A,F15.5)') 'Warning! for this driver simulation, trestart gets set as &
                                           (tdriverstart + (driverstore-1)*dtdriver - btime), ignoring the &
                                           trestart mentioned in namoptions. Hence, trestart = ',(tdriverstart + (driverstore-1)*dtdriver) - btime
                     if ( (timee + runtime) < (tdriverstart + (driverstore-1)*dtdriver) ) then
                        write(*,*) 'Warning! Driver files cannot be written upto ', driverstore, ' steps. &
                                    &Consider taking runtime + ',timee,' >= (tdriverstart + (driverstore-1)*dtdriver).'
                     end if
                  end if
               end if

              call drivergen
              tdriverdump = tdriverstart
            endif

            !ILS13 reintroduced thv
            call calc_halflev
            ! exnf = (presf/pref0)**(rd/cp)  !exner functions not in restart files
            ! anymore.. or at least not read
            ! exnh = (presh/pref0)**(rd/cp)

            !   write(*,*) "exnf",enf
            !   write(*,*) "exnh",exnh

            do j = jb, je
            do i = ib, ie
            do k = kb, ke + kh
               !write(*,*) "thl0h",thl0h(i,j,k)
               thv0h(i, j, k) = (thl0h(i, j, k) + rlv*ql0h(i, j, k)/(cp)) &
                                *(1 + (rv/rd - 1)*qt0h(i, j, k) - rv/rd*ql0h(i, j, k))
            end do
            end do
            end do

            thv0 = 0.
            do j = jb, je
            do i = ib, ie
            do k = kb, ke + kh
               thv0(i, j, k) = (thl0(i, j, k) + rlv*ql0(i, j, k)/(cp)) &
                               *(1 + (rv/rd - 1)*qt0(i, j, k) - rv/rd*ql0(i, j, k))
            end do
            end do
            end do

            thvh = 0.
            ! call slabsum(thvh,kb,ke,thv0h,ib-ih,ie+ih,jb-jh,je+jh,kb-kh,ke+kh,ib,ie,jb,je,kb,ke) ! redefine halflevel thv using calculated thv
            call avexy_ibm(thvh(kb:ke+kh),thv0h(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIw(ib:ie,jb:je,kb:ke+kh),IIws(kb:ke+kh),.false.)
            ! thvh = thvh/rslabs

            thvf = 0.0
            call avexy_ibm(thvf(kb:ke+kh),thv0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIc(ib:ie,jb:je,kb:ke+kh),IIcs(kb:ke+kh),.false.)
            ! call slabsum(thvf,kb,ke,thv0,ib-ih,ie+ih,jb-jh,je+jh,kb-kh,ke+kh,ib,ie,jb,je,kb,ke)
            ! thvf = thvf/rslabs

            ! iwallmom = 4 and iradiation /= 0 (#415): re-diagnose the thermodynamic fields that the
            ! restart files do not hold (presf/presh, exnf/exnh, rhof, the half levels, thv0h, dthvdz,
            ! thvh, thvf) from the restored fields, so that the first substep sees what the
            ! uninterrupted run saw: the surface-layer dthvdz above horizontal Monin-Obukhov facets
            ! (from the restored mocell gradients) and the rhof, exnf of the longwave scheme, which
            ! would otherwise be zero. Without the initm files the Monin-Obukhov state starts as at a
            ! cold start, with the start-up mo_cells_update (halos were exchanged above).
            ! Other configurations are left as they were (issue #421): their first substep runs
            ! without these fields (a moist warm start computes its first ql0 at zero pressure).
            ! The ghost level kb - 1 below the first level is not in the restart files either. A cold
            ! start sets it once (thl0 to the first level of prof.inp, qt0 left at 0) and nothing
            ! updates it, but it enters at round-off (the diffusive flux through the floor that the
            ! facet or bottom boundary condition replaces), so the cold-start values are restored
            ! instead of the copy of the first level made above.
            if ((iwallmom == iwallmom_mo) .or. (iradiation /= irad_none)) then
               thl0(:, :, kb - 1) = thlprof(kb)
               qt0(:, :, kb - 1)  = 0.
               ! one-equation closure: the e12 ghost planes from the initm files (modibm:mo_read_restart)
               if (lmoe12ghost) then
                  e120(:, :, kb - 1) = mo_e12ghost(:, :, 1)
                  e12m(:, :, kb - 1) = mo_e12ghost(:, :, 2)
               end if
               if ((iwallmom == iwallmom_mo) .and. (.not. lmorestored) .and. lmocells) call mo_cells_update(.true.)
               call thermodynamics(lrestart=.true.)
            end if

            ! Set average inlet profile to initial inlet profile in case of inletgenerator mode
            uaverage = 0.
            uaveragei = 0.
            uaverager = 0.
            waverage = 0.
            taveragei = 0.
            taverager = 0.
            if (iinletgen == 1) then
               call slabsum(uaveragei, kb, ke, u0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ib, jb, je, kb, ke)
               call slabsum(uaverager, kb, ke, u0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, irecy, irecy, jb, je, kb, ke)
               call slabsum(waverage, kb, ke + 1, w0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke + 1)
               call slabsum(uaverage, kb, ke, u0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke)
               uaverage = uaverage/((ie - ib + 1)*(jge - jgb + 1)) ! this gives the i-j-averaged velocity (only correct for equidistant grid?)
               uaveragei = uaveragei/(jge - jgb + 1) ! this gives the j-averaged u-velocity at the inlet
               uaverager = uaverager/(jge - jgb + 1) ! this gives the j-averaged u-velocity at the recycle plane
               waverage = waverage/((ie - ib + 1)*(jge - jgb + 1)) ! this gives the i-j-averaged w-velocity (only correct for equidistant grid?)
               if (ltempeq) then
                  call slabsum(taveragei, kb, ke, thl0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke)
                  call slabsum(taverager, kb, ke, thl0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, irecy - 1, irecy - 1, jb, je, kb, ke)
                  taveragei = taveragei/((ie - ib + 1)*(jge - jgb + 1)) ! this gives the j-averaged temperature at the inlet
                  taverager = taverager/(jge - jgb + 1) ! this gives the j-averaged temperature at the recycle plane
               end if
               if (.not. lreadminl) then
                  if (myid == 0) then
                     write (6, *) 'uaverage(kb)=', uaverage(kb)
                     write (6, *) 'uaverage(ke)=', uaverage(ke)
                     write (6, *) 'waverage(ke)=', waverage(ke)
                     write (6, *) 'waverage(ke-20)=', waverage(ke - 20)
                     write (6, *) 'taveragei(kb)=', taveragei(kb)
                     write (6, *) 'taveragei(ke)=', taveragei(ke)
                  end if

                  Utav = 0.
                  do i = ib, ie
                     Utav(i, :) = uaverage
                  end do

                  Uinl = uaverage ! set the initial time-averaged inlet profile equal to mean u-profile read from means
                  write (6, *) 'Uinl(kb+10)=', Uinl(kb + 10)
                  utaui = sqrt(abs(2*numol*Uinl(kb)/dzf(kb))) ! average streamwise friction at inlet (need for first time step)
                  Urec = uaverage ! set the initial time-averaged inlet profile equal to mean u-profile

                  Wrec(kb:ke + 1) = waverage(kb:ke + 1) ! set the initial time-averaged inlet profile equal to mean w-profile
                  Wrec(kb) = 0. ! set the initial time-averaged inlet profile equal to zero
                  if (ltempeq) then
                     Ttav = 0.
                     do i = ib, ie
                        Ttav(i, :) = taveragei(:)
                     end do
                     Tinl = taveragei
                     Trec = taveragei
                     ttaui = numol*prandtlmoli*2.*(Tinl(kb) - thls)/(dzf(kb)*utaui) ! friction temp. at inlet (need at first time step)
                  end if
               else ! -> lreadminl -> Uinl, Urec, Wrec already read
                  call slabsum(uaverage, kb, ke, u0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke)
                  uaverage = uaverage/((ie - ib + 1)*(jge - jgb + 1)) ! this gives the i-j-averaged velocity (only correct for equidistant grid?)
               end if

               ! determine bulk velocity
               do k = kb, ke
                  uaverage(k) = uaverage(k)*dzf(k)
               end do
               ubulk = sum(uaverage(kb:ke))/(zh(ke + 1) - zh(kb)) ! volume-averaged u-velocity
               write (6, *) 'Modstartup: ubulk=', ubulk

               do k = kb, ke
               do j = jb, je
                  uminletbc(j, k) = um(ib, j, k)
                  vminletbc(j, k) = vm(ib - 1, j, k)
                  u0inletbcold(j, k) = um(ib, j, k)
                  v0inletbcold(j, k) = vm(ib - 1, j, k)
                  u0inletbc(j, k) = um(ib, j, k)
                  v0inletbc(j, k) = vm(ib - 1, j, k)
               end do
               end do

               do k = kb, ke + 1
               do j = jb, je
                  wminletbc(j, k) = wm(ib - 1, j, k)
                  w0inletbcold(j, k) = wm(ib - 1, j, k)
                  w0inletbc(j, k) = wm(ib - 1, j, k)
               end do
               end do

               if (ltempeq) then
                  do k = kb, ke
                  do j = jb, je
                     tminletbc(j, k) = thlm(ib - 1, j, k)
                     t0inletbcold(j, k) = thlm(ib - 1, j, k)
                     t0inletbc(j, k) = thlm(ib - 1, j, k)
                  end do
                  end do
               end if

               write (6, *) 'uminletbc(jb,kb),um(ib,jb,kb)=', uminletbc(jb, kb), um(ib, jb, kb)
               write (6, *) 'uminletbc(jb+1,kb+10),um(ib,jb+1,kb+10)=', uminletbc(jb + 1, kb + 10), um(ib, jb + 1, kb + 10)
               write (6, *) 'uminletbc(je,kb+10),um(ib,je,kb+10)=', uminletbc(je, kb + 10), um(ib, je, kb + 10)

            else if (iinletgen == 2) then

               nfile = nfile + 1
               write (6, *) 'Loading inletfile'
               call readinletfile
               u0inletbc(:, :) = storeu0inletbc(:, :, nstepread)
               v0inletbc(:, :) = storev0inletbc(:, :, nstepread)
               w0inletbc(:, :) = storew0inletbc(:, :, nstepread)
               uminletbc(:, :) = storeu0inletbc(:, :, nstepread)
               vminletbc(:, :) = storev0inletbc(:, :, nstepread)
               wminletbc(:, :) = storew0inletbc(:, :, nstepread)
               if (ltempeq) then
                  t0inletbc(:, :) = storet0inletbc(:, :, nstepread)
                  tminletbc(:, :) = storet0inletbc(:, :, nstepread)
               end if
               ! determine bulk velocity
               call slabsum(uaverage, kb, ke, u0, ib - 1, ie + 1, jb - 1, je + 1, kb - 1, ke + 1, ib, ie, jb, je, kb, ke)
               uaverage = uaverage/((ie - ib + 1)*(jge - jgb + 1)) ! this gives the i-j-averaged velocity (only correct for equidistant grid?)
               do k = kb, ke
                  uaverage(k) = uaverage(k)*dzf(k)
               end do
               ubulk = sum(uaverage(kb:ke))/(zh(ke + 1) - zh(kb)) ! volume-averaged u-velocity
               write (6, *) 'Modstartup: ubulk=', ubulk

            elseif (idriver==2) then ! idriver

               if (ibrank) then
                  if (lchunkread) then
                      call readdriverfile_chunk
                  else
                     call readdriverfile
                  end if
                  call drivergen
               end if

              !call slabsum(uaverage,kb,ke,u0,ib-1,ie+1,jb-1,je+1,kb-1,ke+1,ib,ie,jb,je,kb,ke)
              !uaverage = uaverage / ((ie-ib+1)*(jge-jgb+1))  ! this gives the i-j-averaged velocity (only correct for equidistant grid?)
              ! call avexy_ibm(uaverage(kb:ke),u0(ib:ie,jb:je,kb:ke),ib,ie,jb,je,kb,ke,kh,IIu(ib:ie,jb:je,kb:ke),IIus(kb:ke),.false.)
              ! do k=kb,ke
              !   uaverage(k) = uaverage(k)*dzf(k)
              ! end do
              ! ubulk = sum(uaverage(kb:ke))/(zh(ke+1)-zh(kb)) !volume-averaged u-velocity
              ! if (myid==0) then
              !    write(6,*) 'Modstartup: ubulk=',ubulk
              ! end if

            end if ! iinletgen/idriver

            if (lper2inout) then ! if the restart starts from a periodic simulation to in/outflow, lper2inout should be set to .true.
               if (myid == 0) then
                  write (6, *) 'per2inout=.true. -> reading inlet profile from prof.inp.XXX and scalar.inp.XXX'
                  open (ifinput, file='prof.inp.'//cexpnr) !  read the inlet profile from prof.inp
                  read (ifinput, '(a80)') chmess
                  write (*, '(a80)') chmess
                  read (ifinput, '(a80)') chmess

                  do k = kb, ke
                     read (ifinput, *) &
                        height(k), &
                        thlprof(k), &
                        qtprof(k), &
                        uprof(k), &
                        vprof(k), &
                        e12prof(k)
                  end do
                  svprof = 0.
                  if (nsv > 0) then
                     open (ifinput, file='scalar.inp.'//cexpnr)
                     read (ifinput, '(a80)') chmess
                     read (ifinput, '(a80)') chmess
                     do k = kb, ke
                        read (ifinput, *) &
                           height(k), &
                           (svprof(k, n), n=1, nsv)
                     end do
                     open (ifinput, file='scalar.inp.'//cexpnr)
                     write (6, *) 'height   sv(1) --------- sv(nsv) '
                     do k = ke, kb, -1
                        write (6, *) &
                           height(k), &
                           (svprof(k, n), n=1, nsv)
                     end do

                  end if
               end if ! end if myid==0

               ! MPI broadcast numbers reading
               call MPI_BCAST(thlprof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(uprof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(vprof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(e12prof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(qtprof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(svprof, (ke + kh - (kb - kh))*nsv, MY_REAL, 0, comm3d, mpierr)

               if (.not. allocated(sv_top)) allocate (sv_top(1:nsv))
               sv_top(:) = svprof(ke, 1:nsv)

            else if (linoutflow) then ! restart of inoutflow simulation: reproduce inlet boundary condition from restartfile
               ! The inlet is held only by the ranks at that side of the domain (rank 0
               ! is at both the west and the south side). Rebuild the profiles there
               ! from one interior column or row over the interior levels kb..ke (the
               ! inlet writes the same profile along the whole boundary; the ghost level
               ! ke+1 is not part of it) and broadcast them, so that every rank holds
               ! the same profiles and the same bulk velocities.
               if (BCym == BCym_profile .and. BCxm /= BCxm_profile) then
                  ! profile inlet in y only: the south row (jbrank) is the inlet
                  if (jbrank) then
                     do k = kb, ke
                        vprof(k) = v0(ib, jb, k)
                        uprof(k) = (u0(ib, jb - 1, k) + u0(ib, jb, k))/2
                        thlprof(k) = (thl0(ib, jb - 1, k) + thl0(ib, jb, k))/2
                        qtprof(k) = (qt0(ib, jb - 1, k) + qt0(ib, jb, k))/2
                        e12prof(k) = (e120(ib, jb - 1, k) + e120(ib, jb, k))/2
                        do n = 1, nsv
                           svprof(k, n) = (sv0(ib, jb - 1, k, n) + sv0(ib, jb, k, n))/2
                        enddo
                     enddo
                  end if
               else
                  ! inlet in x (profile, driver or inlet generator): the west column (ibrank)
                  if (ibrank) then
                     do k = kb, ke
                        uprof(k) = u0(ib, jb, k)
                        vprof(k) = (v0(ib - 1, jb, k) + v0(ib, jb, k))/2
                        thlprof(k) = (thl0(ib - 1, jb, k) + thl0(ib, jb, k))/2
                        qtprof(k) = (qt0(ib - 1, jb, k) + qt0(ib, jb, k))/2
                        e12prof(k) = (e120(ib - 1, jb, k) + e120(ib, jb, k))/2
                        do n = 1, nsv
                           svprof(k, n) = (sv0(ib - 1, jb, k, n) + sv0(ib, jb, k, n))/2
                        enddo
                     enddo
                  end if
               end if
               call MPI_BCAST(thlprof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(uprof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(vprof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(e12prof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(qtprof, kmax, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(svprof, (ke + kh - (kb - kh))*nsv, MY_REAL, 0, comm3d, mpierr)

               if (.not. allocated(sv_top)) allocate (sv_top(1:nsv))
               sv_top(:) = svprof(ke, 1:nsv)

               ! outlet bulk velocity
               if (BCxm == BCxm_profile .or. BCym == BCym_profile) then
                  ! The inlet is a fixed profile, so its depth integral is the inflow
                  ! rate; taking it as on a cold start keeps the convective outlet
                  ! velocity the same before and after the restart.
                  do k = kb, ke
                     uaverage(k) = uprof(k)*dzf(k)
                     vaverage(k) = vprof(k)*dzf(k)
                  end do
                  ubulk = sum(uaverage(kb:ke))/(zh(ke + 1) - zh(kb)) ! volume-averaged u-velocity
                  vbulk = sum(vaverage(kb:ke))/(zh(ke + 1) - zh(kb)) ! volume-averaged v-velocity
               end if
               ! Driver or inlet generator: the inlet is turbulent and the rebuilt
               ! column is one instantaneous sample, so ubulk and vbulk are left at
               ! their sentinel 0. and taken below from the horizontal mean field
               ! (u0av, v0av: global and fluid cells only). The slabsum used here
               ! before divided the global sum by the local column count and so
               ! scaled ubulk by nprocx.
            else ! else per2per... read svprof regardless...

              if (nsv>0) then !tg3315 set these variables here for now and repeat for warmstart
              
                ! tg3315 read svprof (but do not use regardless of above...)
                svprof = 0.
                if (myid == 0) then
                  open (ifinput, file='scalar.inp.'//cexpnr)
                  read (ifinput, '(a80)') chmess
                  read (ifinput, '(a80)') chmess
                  do k = kb, ke
                     read (ifinput, *) &
                        height(k), &
                        (svprof(k, n), n=1, nsv)
                  end do
                  open (ifinput, file='scalar.inp.'//cexpnr)
                  write (6, *) 'height   sv(1) --------- sv(nsv) '
                  do k = ke, kb, -1
                     write (6, *) &
                        height(k), &
                        (svprof(k, n), n=1, nsv)
                  end do
                end if ! end if myid==0

                call MPI_BCAST(svprof, (ke + kh - (kb - kh))*nsv, MY_REAL, 0, comm3d, mpierr)

                allocate(sv_top(1:nsv))
                sv_top(:) = svprof(ke,1:nsv)

                call MPI_BCAST(sv_top, nsv, MY_REAL, 0, comm3d, mpierr)

              end if

            end if ! end if lper2inout

            u0av = 0.0
            v0av = 0.0
            thl0av = 0.0
            qt0av = 0.0
            th0av = 0.0
            sv0av = 0.

            ! call slabsum(u0av  ,kb,ke+kh,u0(:,:,kb:ke+kh)  ,ib-ih,ie+ih,jb-jh,je+jh,kb,ke+kh,ib,ie,jb,je,kb,ke+kh)
            call avexy_ibm(u0av(kb:ke+kh),u0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIu(ib:ie,jb:je,kb:ke+kh),IIus(kb:ke+kh),.false.)
            ! call slabsum(v0av  ,kb,ke+kh,v0(:,:,kb:ke+kh)  ,ib-ih,ie+ih,jb-jh,je+jh,kb,ke+kh,ib,ie,jb,je,kb,ke+kh)
            call avexy_ibm(v0av(kb:ke+kh),v0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIv(ib:ie,jb:je,kb:ke+kh),IIvs(kb:ke+kh),.false.)

            ! Compute bulk velocities on warm start (matching cold-start vertical
            ! integration) so convective outflow velocities (uouttot/vouttot) do
            ! not remain at their module default of 0. Here 0. acts as the
            ! "not yet set by an inlet/linoutflow branch above" sentinel (and a
            ! warm-started case whose bulk velocity is genuinely zero stays 0.).
            if (ubulk == 0.) then
               do k = kb, ke
                  uaverage(k) = u0av(k)*dzf(k)
               end do
               ubulk = sum(uaverage(kb:ke))/(zh(ke + 1) - zh(kb))
            end if
            if (vbulk == 0.) then
               do k = kb, ke
                  vaverage(k) = v0av(k)*dzf(k)
               end do
               vbulk = sum(vaverage(kb:ke))/(zh(ke + 1) - zh(kb))
            end if
            if (linoutflow) write (6, *) 'Modstartup: ubulk=', ubulk, ' vbulk=', vbulk
            ! call slabsum(thl0av,kb,ke+kh,thl0(:,:,kb:ke+kh),ib-ih,ie+ih,jb-jh,je+jh,kb,ke+kh,ib,ie,jb,je,kb,ke+kh)
            call avexy_ibm(thl0av(kb:ke+kh),thl0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIc(ib:ie,jb:je,kb:ke+kh),IIcs(kb:ke+kh),.false.)
            ! call slabsum(qt0av,kb,ke+kh,qt0(:,:,kb:ke+kh),ib-ih,ie+ih,jb-jh,je+jh,kb,ke+kh,ib,ie,jb,je,kb,ke+kh)
            call avexy_ibm(qt0av(kb:ke+kh),qt0(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIc(ib:ie,jb:je,kb:ke+kh),IIcs(kb:ke+kh),.false.)
            do n = 1, nsv
               ! call slabsum(sv0av(kb,n),kb,ke+kh,sv0(ib-ih,jb-jh,kb,n),ib-ih,ie+ih,jb-jh,je+jh,kb,ke+kh,ib,ie,jb,je,kb,ke+kh)
               call avexy_ibm(sv0av(kb:ke+khc,n),sv0(ib:ie,jb:je,kb:ke+khc,n),ib,ie,jb,je,kb,ke,kh,IIc(ib:ie,jb:je,kb:ke+khc),IIcs(kb:ke+khc),.false.)
            end do

            ! CvH - only do this for fixed timestepping. In adaptive dt comes from restartfile
            if (.not. ladaptive) dt = dtmax
            !  call boundary

         end if ! lwarmstart
      end if ! not lstratstart
      !-----------------------------------------------------------------
      !    2.1 read and initialise fields
      !-----------------------------------------------------------------

      if (myid == 0) then
         open (ifinput, file='lscale.inp.'//cexpnr)
         read (ifinput, '(a80)') chmess
         read (ifinput, '(a80)') chmess
         ! write (6, *) ' height  u_geo  v_geo  pgx  pgy  subs     ' &
         !    , '   dqtdx      dqtdy        dqtdtls     thl_rad '
         do k = kb, ke
            read (ifinput, *) &
               height(k), &
               ug(k), &
               vg(k), &
               pgx(k), &
               pgy(k), &
               wfls(k), &
               dqtdxls(k), &
               dqtdyls(k), &
               dqtdtls(k), &
               thlpcar(k)
         end do
         close (ifinput)

         ! do k = ke, kb, -1
         !    write (6, '(3f7.1,5e12.4)') &
         !       height(k), &
         !       ug(k), &
         !       vg(k), &
         !       pgx(k), &
         !       pgy(k), &
         !       wfls(k), &
         !       dqtdxls(k), &
         !       dqtdyls(k), &
         !       dqtdtls(k), &
         !       thlpcar(k)
         ! end do

      end if ! end myid==0

      ! MPI broadcast variables read in

      call MPI_BCAST(ug, kmax, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(vg, kmax, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(pgx, kmax, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(pgy, kmax, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(wfls, kmax, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(dqtdxls, kmax, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(dqtdyls, kmax, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(dqtdtls, kmax, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(thlpcar, kmax, MY_REAL, 0, comm3d, mpierr)

      !-----------------------------------------------------------------
      !    2.3 make large-scale horizontal pressure gradient
      !-----------------------------------------------------------------

      !******include rho if rho = rho(z) /= 1.0 ***********

      if (lprofforc) then !tg3315
         do k = kb, ke
            dpdxl(k) = -pgx(k) - dpdx !-om23_gs*ug(k)-pgx(k)-dpdx
            dpdyl(k) = -pgy(k)
         end do
      else
         ! The om23_gs terms are the geostrophic balance f k x u_g. They balance the Coriolis
         ! force on the resolved wind, so they are only applied when that force is (#410).
         do k = kb, ke
            if (lcoriol) then
               dpdxl(k) = om23_gs*vg(k) - pgx(k) - dpdx
               dpdyl(k) = -om23_gs*ug(k) - pgy(k)
            else
               dpdxl(k) = -pgx(k) - dpdx
               dpdyl(k) = -pgy(k)
            end if
         end do
      endif

      !-----------------------------------------------------------------
      !    2.4 large-scale subsidence, reintroduced ILS13 05.06.2014
      !-----------------------------------------------------------------

      whls(kb) = 0.0
      do k = kb + 1, ke
         whls(k) = (wfls(k)*dzf(k - 1) + wfls(k - 1)*dzf(k))/(2*dzh(k))
      end do
      ! zh(ke+1) lies half a cell above zf(ke): extrapolate over dzf(ke)/2 (as in DALES)
      whls(ke + 1) = wfls(ke) + 0.5*dzf(ke)*(wfls(ke) - wfls(ke - 1))/dzh(ke)

      !    idtmax = floor(dtmax/tres)
      btime = timee
      !    timeleft=ceiling(runtime/tres)
      timeleft = runtime
      dt_lim = timeleft
      !    write(6,*) 'real(dt)*tres= ',rdt, ' dtmax/100= ',dtmax/100
      if ((lwarmstart) .or. (lstratstart)) then ! tg3315 to have cumulative number on restart files
         read (startfile(6:13), '(i8)') ntrun
         ! ntrun = ichar(startfile(6:13))
      else
         ntrun = 0
      end if
      ntimee = nint(timee/dtmax)
      tnextrestart = btime + trestart
      if (.not. lEBclockrestored) then
         ! cold start, or a warm start without the energy-balance interval state in
         ! the initf file: the EB interval starts afresh at btime
         tEB = btime
         tnextEB = btime + dtEB
      end if
      tfac = btime
      tnextfac = btime + dtfac
      deallocate (height, th0av)

      rk3coef = dt / (4. - dble(rk3step))
      rk3coefi = 1. / rk3coef

      !    call boundary

   end subroutine readinitfiles

   subroutine readrestartfiles

      use modsurfdata, only:thls
      use modfields, only:u0, v0, w0, thl0, qt0, ql0, ql0h, qtav, qlav, e120, sv0, mindist, wall, &
         uav, vav, wav, uuav, vvav, wwav, uvav, uwav, vwav, svav, thlav, thl2av, sv2av, pres0, &
         viscratioav, thluav, thlvav, thlwav, svuav, svvav, svwav, presav, &
         uusgsav, vvsgsav, wwsgsav, uwsgsav, thlusgsav, thlwsgsav, svusgsav, svwsgsav, tkesgsav, &
         strain2av, nusgsav
      use modglobal, only:ib, ie, ih, jb, je, jh, kb, ke, kh, startfile, timee, totavtime, &
         ifinput, nsv, dt, cexpnr, lreadmean, lreadminl, &
         totinletav, lreadscal, ltempeq, dzf, numol, prandtlmoli, &
         lreadfacT, nfcts, nfaclyrs, lEB, iwallmom, iwalltemp, iwallmoist, ifacrestartversion, &
         tEB, tnextEB, lwarmstart, iwallmom_mo
      use modmpi, only:cmyid, cmyidx, cmyidy, myid, comm3d, mpierr, my_real, mpi_logical, abort_all_ranks
      use modibm, only:mo_read_restart
      use modsubgriddata, only:ekm
      use modinlet, only:zinterpolate1d, zinterpolatet1d, zinterpolatew1d, zinterpolate2d, &
         Uinl, Urec, Wrec, Utav, Tinl, Trec, &
         kbin, kein, lzinzsim, utaui, Ttav, ttaui
      use initfac, only:facT, facwsoil, facqsat, fachurel, facf, fachfi, facefi

      real, dimension(ib:ie, jb:je, kb:ke)  ::  dummy3d
      real, dimension(ib:ie, kbin:kein)    ::  Utavin
      real, dimension(ib:ie, kbin:kein)    ::  Ttavin
      real, dimension(kbin:kein)          ::  Uinlin
      real, dimension(kbin:kein)          ::  Urecin
      real, dimension(kbin:kein)          ::  Tinlin
      real, dimension(kbin:kein)          ::  Trecin
      real, dimension(kbin:kein + 1)        ::  Wrecin
      character(len(startfile)) :: name
      character(50) :: name2, name4
      character(50) :: namefac
      logical :: lfacrestart = .false., lscalrestart = .false., lmorank, lmoall, lmoany
      character(len(startfile)) :: namemo
      integer :: ifacversion, nfctsfile, nfaclyrsfile, iostatfac
      real :: timeefac, tEBfac, tnextEBfac
      real dummy
      integer i, j, k, n
      !********************************************************************

      !    1.0 Read initfiles
      !-----------------------------------------------------------------
      name = startfile
      name(5:5) = 'd'
      name(15:17) = cmyidx
      name(19:21) = cmyidy
      !write (6, *) 'loading ', name
      open (unit=ifinput, file=name, form='unformatted', status='old')

      read (ifinput) (((mindist(i, j, k), i=ib, ie), j=jb, je), k=kb, ke)
      read (ifinput) ((((wall(i, j, k, n), i=ib, ie), j=jb, je), k=kb, ke), n=1, 5)
      read (ifinput) (((u0(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((v0(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((w0(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((pres0(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((thl0(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((e120(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((ekm(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((qt0(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((ql0(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) (((ql0h(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh)
      read (ifinput) timee, dt
      close (ifinput)
      !write (6, *) 'finished loading ', name

      ! Scalar fields. On a warm start they are read from the inits restart set by
      ! default (lreadscal); the file must exist, there is no fallback. With
      ! lreadscal = .false. (or for lstratstart) sv0 keeps the scalar.inp profile that
      ! readinitfiles assigned before calling this routine, i.e. the cold-start value.
      if ((nsv > 0) .and. (lwarmstart) .and. (lreadscal)) then
         name(5:5) = 's'
         inquire (file=name, exist=lscalrestart)
         if (.not. lscalrestart) then
            ! Each rank checks its own file, so the rank that misses it reports
            ! and aborts itself (no barrier: the other ranks may not detect this).
            write (0, *) 'ERROR: scalar restart file ', trim(name), ' not found.'
            write (0, *) '       A warm start with nsv > 0 and lreadscal = .true. needs the inits files written with the initd set.'
            write (0, *) '       Set lreadscal = .false. to start the scalars from scalar.inp.'//cexpnr//' instead.'
            flush(0)
            call MPI_ABORT(MPI_COMM_WORLD, 1, mpierr)
         end if
         open (unit=ifinput, file=name, form='unformatted', status='old')
         read (ifinput) ((((sv0(i, j, k, n), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb, ke + kh), n=1, nsv)
         read (ifinput) timee
         close (ifinput)
      end if

      ! Read the facet state written by writerestartfiles. The facet arrays are global
      ! rather than domain-decomposed, so the file has no rank fields and is read by
      ! rank 0 and broadcast. With lreadfacT, readfacetfiles (called before readinitfiles
      ! in program.f90) has not read Tfacinit*.inp, so this is the only source of the
      ! facet state: a missing, mismatched or truncated file aborts the run.
      if ((nfcts > 0) .and. (lwarmstart) .and. (lreadfacT) .and. &
          ((lEB) .or. (iwalltemp == 2) .or. (iwallmom == 2) .or. (iwallmoist == 2))) then
         namefac = 'initf        .'
         namefac(6:13) = startfile(6:13)
         namefac(15:17) = cexpnr

         if (myid == 0) then
            inquire (file=trim(namefac), exist=lfacrestart)
         end if
         call MPI_BCAST(lfacrestart, 1, MPI_LOGICAL, 0, comm3d, mpierr)

         if (lfacrestart) then
            if (myid == 0) then
               open (unit=ifinput, file=trim(namefac), form='unformatted', status='old')
               read (ifinput, iostat=iostatfac) ifacversion, nfctsfile, nfaclyrsfile
               if (iostatfac /= 0) then
                  write (0, *) 'ERROR: cannot read the header of facet restart file ', trim(namefac)
                  flush(0)
                  call MPI_ABORT(MPI_COMM_WORLD, 1, mpierr)
               end if
               if (ifacversion /= ifacrestartversion) then
                  write (0, *) 'ERROR: facet restart file ', trim(namefac), ' has format version ', ifacversion, &
                     ' but this build reads version ', ifacrestartversion
                  flush(0)
                  call MPI_ABORT(MPI_COMM_WORLD, 1, mpierr)
               end if
               if ((nfctsfile /= nfcts) .or. (nfaclyrsfile /= nfaclyrs)) then
                  write (0, *) 'ERROR: facet restart file ', trim(namefac), ' does not match this simulation'
                  write (0, *) '       file       : nfcts = ', nfctsfile, ' nfaclyrs = ', nfaclyrsfile
                  write (0, *) '       namoptions : nfcts = ', nfcts, ' nfaclyrs = ', nfaclyrs
                  flush(0)
                  call MPI_ABORT(MPI_COMM_WORLD, 1, mpierr)
               end if
               read (ifinput, iostat=iostatfac) ((facT(n, j), n=1, nfcts), j=1, nfaclyrs + 1)
               if ((iostatfac == 0) .and. (lEB)) read (ifinput, iostat=iostatfac) (facwsoil(n), n=1, nfcts)
               if (iostatfac == 0) read (ifinput, iostat=iostatfac) (facqsat(n), n=1, nfcts)
               if (iostatfac == 0) read (ifinput, iostat=iostatfac) (fachurel(n), n=1, nfcts)
               if (iostatfac == 0) read (ifinput, iostat=iostatfac) ((facf(n, j), n=1, nfcts), j=1, 5)
               if (iostatfac == 0) read (ifinput, iostat=iostatfac) timeefac
               ! the energy-balance interval in progress at the checkpoint: time of the last
               ! and next EB update and the fluxes accumulated since the last one (rank-0
               ! arrays). Restoring it continues that interval instead of restarting it at
               ! btime, which would drop the accumulated flux.
               if ((iostatfac == 0) .and. (lEB)) then
                  read (ifinput, iostat=iostatfac) tEBfac, tnextEBfac
                  if (iostatfac == 0) read (ifinput, iostat=iostatfac) (fachfi(n), n=1, nfcts)
                  if (iostatfac == 0) read (ifinput, iostat=iostatfac) (facefi(n), n=1, nfcts)
               end if
               close (ifinput)
               if (iostatfac /= 0) then
                  write (0, *) 'ERROR: facet restart file ', trim(namefac), ' is truncated or corrupt (iostat ', &
                     iostatfac, '); the facet state cannot be restored'
                  flush(0)
                  call MPI_ABORT(MPI_COMM_WORLD, 1, mpierr)
               end if
               if (lEB) then
                  tEB = tEBfac
                  tnextEB = tnextEBfac
                  lEBclockrestored = .true.
               end if
               write (*, *) 'Restored facet state from ', trim(namefac), ' (format version ', ifacversion, &
                  ', timee ', timeefac, ')'
               if (lEBclockrestored) then
                  write (*, *) 'Energy-balance interval restored from restart: tEB = ', tEB, &
                     ' tnextEB = ', tnextEB
               end if
            end if

            ! facwsoil is allocated on rank 0 only and used only there, so it is not broadcast
            call MPI_BCAST(facT(1:nfcts, 1:nfaclyrs + 1), nfcts*(nfaclyrs + 1), MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(facqsat(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(fachurel(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(facf(1:nfcts, 1:5), nfcts*5, MY_REAL, 0, comm3d, mpierr)
            ! tEB and the accumulators are used on rank 0 only; tnextEB is tested on every rank
            call MPI_BCAST(lEBclockrestored, 1, MPI_LOGICAL, 0, comm3d, mpierr)
            if (lEBclockrestored) call MPI_BCAST(tnextEB, 1, MY_REAL, 0, comm3d, mpierr)
         else
            ! No fallback: readfacetfiles did not read Tfacinit*.inp for this warm start,
            ! so without the file there is no facet state at all.
            if (myid == 0) then
               write (0, *) 'ERROR: facet restart file ', trim(namefac), ' not found.'
               write (0, *) '       A warm start with lreadfacT = .true. needs the initf file written with the initd set.'
               write (0, *) '       Set lreadfacT = .false. to re-seed the facet temperatures from Tfacinit.inp.'//cexpnr
            end if
            call abort_all_ranks(1)
         end if
      end if

      ! iwallmom = 4: the Monin-Obukhov state of the facet sections, one initm file per rank
      ! (modibm:mo_write_restart). A restart without these files (written by a run with another
      ! iwallmom) starts that state as a cold start does, with a warning: the run still continues
      ! and the cold-started state converges within a few substeps. An incomplete set aborts.
      if ((lwarmstart) .and. (iwallmom == iwallmom_mo)) then
         namemo = startfile
         namemo(5:5) = 'm'
         namemo(15:17) = cmyidx
         namemo(19:21) = cmyidy
         inquire (file=trim(namemo), exist=lmorank)
         call MPI_ALLREDUCE(lmorank, lmoall, 1, MPI_LOGICAL, MPI_LAND, comm3d, mpierr)
         call MPI_ALLREDUCE(lmorank, lmoany, 1, MPI_LOGICAL, MPI_LOR, comm3d, mpierr)
         if (lmoall) then
            call mo_read_restart(trim(namemo))
            lmorestored = .true.
            if (myid == 0) write (*, '(a)') ' iwallmom = 4: restored the Monin-Obukhov state from '//trim(namemo)// &
               ' and the other ranks'' initm files'
         else if (lmoany) then
            if (.not. lmorank) write (0, '(a)') 'ERROR: iwallmom = 4: Monin-Obukhov restart file '//trim(namemo)// &
               ' not found, but other ranks have theirs: copy the complete initm set written with the initd files'
            call abort_all_ranks(1)
         else if (myid == 0) then
            write (0, '(a)') 'WARNING: iwallmom = 4: no Monin-Obukhov restart files ('//trim(namemo)//'): the'// &
               ' per-section state (L, tskin, qskin) starts as on a cold start, so this run does not continue the'// &
               ' previous one exactly'
         end if
      end if

      ! read mean variables if asked for by lreadmean
      name2 = 'means   .'
      name2(6:8) = cmyid
      name2(10:12) = cexpnr
      if (lreadmean) then
         write (6, *) 'Reading meansXXX.XXX, proc = ', myid
         open (unit=ifinput, file=name2, form='unformatted')
         read (ifinput) totavtime, nsv
         read (ifinput) (((uav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((vav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((wav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((thlav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((qtav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((qlav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((presav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) ((((svav(i, j, k, n), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh), n=1, nsv)
         read (ifinput) (((viscratioav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((uuav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((vvav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((wwav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((thl2av(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) ((((sv2av(i, j, k, n), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh), n=1, nsv)
         read (ifinput) (((uvav(i, j, k), i=ib, ie + ih), j=jb, je + jh), k=kb, ke)
         read (ifinput) (((uwav(i, j, k), i=ib, ie + ih), j=jb, je), k=kb, ke + kh)
         read (ifinput) (((vwav(i, j, k), i=ib, ie), j=jb, je + jh), k=kb, ke + kh)
         read (ifinput) (((thluav(i, j, k), i=ib, ie), j=jb, je), k=kb, ke)
         read (ifinput) (((thlvav(i, j, k), i=ib, ie), j=jb, je + jh), k=kb, ke)
         read (ifinput) (((thlwav(i, j, k), i=ib, ie), j=jb, je), k=kb, ke + kh)
         read (ifinput) ((((svuav(i, j, k, n), i=ib, ie), j=jb, je), k=kb, ke), n=1, nsv)
         read (ifinput) ((((svvav(i, j, k, n), i=ib, ie), j=jb, je + jh), k=kb, ke), n=1, nsv)
         read (ifinput) ((((svwav(i, j, k, n), i=ib, ie), j=jb, je), k=kb, ke + kh), n=1, nsv)
         close (ifinput)
         write (6, *) 'Total averaging time so far: ', totavtime

         ! read <x'y'>_SGS to file.
         name2 = 'SGS__   .'
         name2(6:8) = cmyid
         name2(10:12) = cexpnr
         open (unit=ifinput, file=name2, form='unformatted')
         read (ifinput) dummy, dummy
         read (ifinput) (((uusgsav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((vvsgsav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((wwsgsav(i, j, k), i=ib - ih, ie + ih), j=jb - jh, je + jh), k=kb - kh, ke + kh)
         read (ifinput) (((uwsgsav(i, j, k), i=ib, ie + ih), j=jb, je), k=kb, ke + kh)
         read (ifinput) (((dummy3d(i, j, k), i=ib, ie), j=jb, je), k=kb, ke) ! this is dissresav, which will be computed using other mean quantities
         read (ifinput) (((tkesgsav(i, j, k), i=ib, ie), j=jb, je), k=kb, ke)
         read (ifinput) (((dummy3d(i, j, k), i=ib, ie), j=jb, je), k=kb, ke) ! this is disssgsav, which will be computed using other mean quantities
         read (ifinput) (((strain2av(i, j, k), i=ib, ie), j=jb, je), k=kb, ke) ! <SijSij> (NOT <Sij><Sij> !!) (average over time)
         read (ifinput) (((nusgsav(i, j, k), i=ib, ie), j=jb, je), k=kb, ke) ! <nu_sgs> (average over time)
         read (ifinput) (((thlusgsav(i, j, k), i=ib, ie + ih), j=jb, je), k=kb, ke)
         read (ifinput) (((thlwsgsav(i, j, k), i=ib, ie), j=jb, je), k=kb, ke + kh)
         read (ifinput) ((((svusgsav(i, j, k, n), i=ib, ie + ih), j=jb, je), k=kb, ke), n=1, nsv)
         read (ifinput) ((((svwsgsav(i, j, k, n), i=ib, ie), j=jb, je), k=kb, ke + kh), n=1, nsv)
         close (ifinput)

      end if

      ! read mean profiles for inlet generator
      if (lreadminl) then
         if (.not. lzinzsim) then
            name4 = 'meaninlet.   '
            name4(11:13) = cexpnr
            open (unit=ifinput, file=name4, form='unformatted')
            read (ifinput) totinletav ! interval of time-average
            read (ifinput) (Uinlin(k), k=kbin, kein)
            read (ifinput) (Urecin(k), k=kbin, kein)
            read (ifinput) (Wrecin(k), k=kbin, kein + 1)
            read (ifinput) ((Utavin(i, k), i=ib, ie), k=kbin, kein)
            close (ifinput)

            call zinterpolate1d(Uinlin, Uinl) ! interpolate inlet profile to zgrid
            call zinterpolate1d(Urecin, Urec)
            call zinterpolatew1d(Wrecin, Wrec)
            call zinterpolate2d(Utavin, Utav)

            if (ltempeq) then
               name4 = 'tempinlet.   '
               name4(11:13) = cexpnr
               open (unit=ifinput, file=name4, form='unformatted')
               read (ifinput) totinletav ! interval of time-average
               read (ifinput) (Tinlin(k), k=kbin, kein)
               read (ifinput) (Trecin(k), k=kbin, kein)
               read (ifinput) ((Ttavin(i, k), i=ib, ie), k=kbin, kein)
               close (ifinput)

               call zinterpolatet1d(Tinlin, Tinl)
               call zinterpolatet1d(Trecin, Trec)
               call zinterpolate2d(Ttavin, Ttav)
            end if ! ltempeq

         else !lzinzsim=.true. -> inlet grid equals sim grid
            name4 = 'meaninlet.   '
            name4(11:13) = cexpnr
            open (unit=ifinput, file=name4, form='unformatted')
            read (ifinput) totinletav ! interval of time-average
            read (ifinput) (Uinl(k), k=kb, ke)
            read (ifinput) (Urec(k), k=kb, ke)
            read (ifinput) (Wrec(k), k=kb, ke + 1)
            read (ifinput) ((Utav(i, k), i=ib, ie), k=kb, ke)

            close (ifinput)

            if (ltempeq) then
               name4 = 'tempinlet.   '
               name4(11:13) = cexpnr
               open (unit=ifinput, file=name4, form='unformatted')
               read (ifinput) totinletav ! interval of time-average
               read (ifinput) (Tinl(k), k=kb, ke)
               read (ifinput) (Trec(k), k=kb, ke)
               read (ifinput) ((Ttav(i, k), i=ib, ie), k=kb, ke)

               close (ifinput)
            end if ! ltempeq
         end if ! lzinzsim

         utaui = sqrt(abs(2*numol*Uinl(kb)/dzf(kb))) ! average streamwise friction at inlet (need for first time step)
         if (ltempeq) then
            ttaui = numol*prandtlmoli*2.*(Tinl(kb) - thls)/(dzf(kb)*utaui)
         end if
      end if !(lreadminl)

   end subroutine readrestartfiles

   subroutine exitmodules
      use modfields, only:exitfields
      use modglobal, only:exitglobal
      use modmpi, only:exitmpi
      use modpois, only:exitpois
      use modsubgrid, only:exitsubgrid
      use modthermodynamics, only:exitthermodynamics
      use modinlet, only:exitinlet

      call exitthermodynamics
      call exitsubgrid
      call exitpois
      call exitfields
      call exitglobal
      call exitinlet
      call exitmpi

   end subroutine exitmodules

   !> Add a uniform random perturbation, amplitude ampl, to level klev of field.
   !!
   !! The deviate is a pure function of (ir, tag, iglob, jglob, klev), a counter-based
   !! hash, so the result does not depend on the MPI decomposition, and different tags
   !! (fields) get independent noise. It replaces a one-step LCG on a linear index, whose
   !! output was a sawtooth plane wave (58 % of the variance at one wavenumber, #395).
   !!
   !! Hash: the splitmix64 finaliser (Steele, Lea & Flood 2014, OOPSLA; Vigna,
   !! https://prng.di.unimi.it/splitmix64.c) applied after each key is added to the state,
   !! with the golden-ratio increment 0x9E3779B97F4A7C15. Fortran has no unsigned integers,
   !! and signed overflow is undefined (gfortran -O3 exploits it: every tag gave the same
   !! deviate), so each 64-bit value is held as two 32-bit limbs (hi, lo) in integer(int64)
   !! and the add, multiply and shift are done limb-wise without overflow. The result is
   !! bit-identical to the unsigned splitmix64. The top 53 bits give a uniform real in [0,1).
   !!
   !! The level mean of the noise is removed, so that the slab-mean profiles, and the bulk
   !! velocity that the outflow and volume-flow forcings take from the field, are unchanged
   !! by the perturbation: the mean of N uniform deviates is of order ampl/sqrt(3 N), which
   !! for randu = 0.01 on a 16 x 16 slab is 3e-4 m/s, a net momentum source. The mean is
   !! taken from the exact integer sum of the 53-bit deviates over the whole slab (two 27-bit
   !! limbs, MPI_SUM over the ranks), so that it, and so the field, stays independent of the
   !! decomposition.
   !!
   !! cap_by_field = .true. caps the amplitude pointwise at the value of field itself, taken
   !! before the perturbation is added (used for qt >= 0). The cap is not a second dummy
   !! argument, which would alias the inout field. Where the cap binds the mean removal
   !! is approximate, and the field is clipped at zero afterwards.
#if defined(_GPU)
   ! nvfortran 23.7 (GPU stack) has no F2008 SHIFTR/SHIFTL; ISHFT with a signed shift count is the
   ! same logical shift on these int64 limbs, so the generator stays bit-identical to the host build.
#define shiftr(v, s) ishft(v, -(s))
#define shiftl(v, s) ishft(v, (s))
#endif
   subroutine randomize_field(field, klev, ampl, ir, tag, ihl, jhl, cap_by_field)

      use decomp_2d, only: zstart
      use modglobal, only: ib, ie, jb, je, kb, ke, kh, itot, jtot
      use modmpi, only: comm3d, mpierr
      use iso_fortran_env, only: int64
      integer, intent(in) :: klev, ir, tag, ihl, jhl
      real, intent(in) :: ampl
      real, intent(inout) :: field(ib - ihl:ie + ihl, jb - jhl:je + jhl, kb - kh:ke + kh)
      logical, intent(in), optional :: cap_by_field
      integer :: i, j, iglob, jglob
      integer(int64) :: h(2), n53, nsuml(2), nsum(2)
      integer(int64), parameter :: m32 = 4294967295_int64, m16 = 65535_int64, m26 = 67108863_int64
      real(8) :: ran, ranmean
      real :: a, pmean
      logical :: lcap

      lcap = .false.
      if (present(cap_by_field)) lcap = cap_by_field

      nsuml = 0_int64
      do j = jb, je
         jglob = j + zstart(2) - 1
         do i = ib, ie
            iglob = i + zstart(1) - 1
            h = limbs(int(ir, int64))
            h = mix64(add64(h, limbs(int(tag, int64))))
            h = mix64(add64(h, limbs(int(iglob, int64))))
            h = mix64(add64(h, limbs(int(jglob, int64))))
            h = mix64(add64(h, limbs(int(klev, int64))))
            ! top 53 bits, h >> 11: an integer in [0, 2^53), exact in double; [0,1) after scaling
            n53 = h(1)*2097152_int64 + shiftr(h(2), 11)
            nsuml(1) = nsuml(1) + shiftr(n53, 26)
            nsuml(2) = nsuml(2) + iand(n53, m26)
            ran = real(n53, 8)*(0.5_8**53)
            a = ampl
            if (lcap) a = min(ampl, field(i, j, klev))
            field(i, j, klev) = field(i, j, klev) + real((ran - 0.5_8)*2.0_8*a)
         end do
      end do

      ! slab mean of the deviate from its exact integer sum (order-independent), and of the noise
      call MPI_ALLREDUCE(nsuml, nsum, 2, MPI_INTEGER8, MPI_SUM, comm3d, mpierr)
      ranmean = (real(nsum(1), 8)*67108864.0_8 + real(nsum(2), 8))/(real(itot, 8)*real(jtot, 8))*(0.5_8**53)
      pmean = real((ranmean - 0.5_8)*2.0_8*ampl)
      field(ib:ie, jb:je, klev) = field(ib:ie, jb:je, klev) - pmean
      if (lcap) field(ib:ie, jb:je, klev) = max(field(ib:ie, jb:je, klev), 0.)

   contains

      !> splitmix64 step: add the golden-ratio increment, then the finaliser.
      pure function mix64(x) result(z)
         integer(int64), intent(in) :: x(2)
         integer(int64) :: z(2)
         ! 0x9E3779B97F4A7C15, 0xBF58476D1CE4E5B9, 0x94D049BB133111EB as (hi, lo) limbs
         integer(int64), parameter :: g(2) = [2654435769_int64, 2135587861_int64]
         integer(int64), parameter :: m1(2) = [3210233709_int64, 484763065_int64]
         integer(int64), parameter :: m2(2) = [2496678331_int64, 321982955_int64]
         z = add64(x, g)
         z = mul64(xorshr(z, 30), m1)
         z = mul64(xorshr(z, 27), m2)
         z = xorshr(z, 31)
      end function mix64

      !> the 64 bits of v (two's complement) as (hi, lo) limbs in [0, 2^32)
      pure function limbs(v) result(r)
         integer(int64), intent(in) :: v
         integer(int64) :: r(2)
         r = [iand(shiftr(v, 32), m32), iand(v, m32)]
      end function limbs

      !> a + b mod 2^64
      pure function add64(a, b) result(r)
         integer(int64), intent(in) :: a(2), b(2)
         integer(int64) :: r(2), lo
         lo = a(2) + b(2)                                   ! < 2^33
         r = [iand(a(1) + b(1) + shiftr(lo, 32), m32), iand(lo, m32)]
      end function add64

      !> x*y mod 2^32 for x, y in [0, 2^32): y split in 16-bit halves, products < 2^48
      pure function mulmod32(x, y) result(r)
         integer(int64), intent(in) :: x, y
         integer(int64) :: r
         r = iand(iand(x*shiftr(y, 16), m16)*65536_int64 + x*iand(y, m16), m32)
      end function mulmod32

      !> a*b mod 2^64: full lo*lo product from 16-bit pieces, cross terms mod 2^32
      pure function mul64(a, b) result(r)
         integer(int64), intent(in) :: a(2), b(2)
         integer(int64) :: r(2), t0, t1, lo, hi
         t0 = iand(a(2), m16)*b(2)                          ! < 2^48
         t1 = shiftr(a(2), 16)*b(2)                         ! < 2^48
         lo = iand(t0, m32) + iand(t1, m16)*65536_int64     ! < 2^33
         hi = shiftr(t0, 32) + shiftr(t1, 16) + shiftr(lo, 32) &
              + mulmod32(a(1), b(2)) + mulmod32(a(2), b(1))
         r = [iand(hi, m32), iand(lo, m32)]
      end function mul64

      !> a xor (a >> s), logical shift, 0 < s < 32
      pure function xorshr(a, s) result(r)
         integer(int64), intent(in) :: a(2)
         integer, intent(in) :: s
         integer(int64) :: r(2)
         r = [ieor(a(1), shiftr(a(1), s)), &
              ieor(a(2), ior(shiftr(a(2), s), iand(shiftl(a(1), 32 - s), m32)))]
      end function xorshr

   end subroutine randomize_field

end module modstartup
