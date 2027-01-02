!!> \file b2f.f90
!!  \author Ivo Suter
!
!   reads the necessary input files to deal with facets
!
!   WARNING: if walls with more than 3 layers (4 points) are to be considered, this file needs to be changed
!            e.g. factypes needs to read 7+4*nlayers columns, offsets in reading facet properties also change accordingly
!
!  This file is part of uDALES.
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
!  Copyright 2006-2021 the uDALES Team.
!
!> Advection redirection function
   module initfac
      use mpi
      use modglobal, only : ifinput, nfcts, cexpnr, libm, bldT, flrT, waterT, rsmin, wsoil, wfc, &
                           nfaclyrs, lEB, nnz, lfacTlyrs, lwritefac, lwarmstart, lreadfacT, kb
      use modmpi,   only : myid, comm3d, mpierr, MY_REAL, nprocs, cmyid
      implicit none
      public :: readfacetfiles,facet_saturation_humidity,init_facet_qsat,netsw
      save

      !integer, allocatable :: block(:, :) !block coordinates and facet Nr corresponding to block faces
      !facet properties
      logical, allocatable :: faclGR(:) !logic array, is it a green (vegetated) facet?
      logical, allocatable :: facwater(:) !logic array, is it a water-body facet (walltype in (-30,-20])?
      real, allocatable    :: facz0(:) !roughness for momentum on facets
      real, allocatable    :: facz0h(:) !roughness for heat and moisture on facets
      real, allocatable    :: facalb(:) !facet shortwave albedo
      real, allocatable    :: facem(:) !facet longwave emissivity of all 5 faces of the blocks
      real, allocatable    :: facd(:,:) !facet thickness
      real, allocatable    :: faccp(:, :) !facet specific heat capacity
      real, allocatable    :: faclam(:, :) !inverse facet heat conductivity
      real, allocatable    :: fackappa(:, :) !facet heat diffusivity (lambda/(rho cp))
      real, allocatable    :: faca(:) !facet area
      !integer, allocatable :: facain(:) !facet area as sum of indeces
      integer, allocatable :: facets(:) !facet orientation, walltype, block and building Nr
      real, allocatable    :: facnorm(:,:)
      ! prescribed fluxes per facet from the optional factypeflux.inp.<expnr> (iwalltemp = 1, iwallmoist = 1); see #409
      real, allocatable    :: facfluxh(:) !prescribed heat flux [Km/s]
      real, allocatable    :: facfluxq(:) !prescribed moisture flux [kg/kg m/s]
      logical, allocatable :: facfluxset(:) !facet type has a prescribed flux in factypeflux.inp
      real, allocatable    :: factypes(:, :) !the defined wall and rooftypes with properties
      !radiation
      real, allocatable    :: svf(:) !sky-viewfactor of facets
      real, allocatable    :: netsw(:) !net shortwave radiation on facets
      real, allocatable    :: facLWin(:) !incident longwave L_down on facets (sky + other facets, incl. reflections) [W/m2]
      real, allocatable    :: facLWout(:) !outgoing longwave L_up = eps*sigma*T^4 + (1-eps)*L_down (radiosity) [W/m2]
      real, allocatable    :: vfsparse(:)
      ! facet indices of the sparse view-factor entries: integer, matching the
      ! `%d %d %.6f` layout written by the pre-processing.
      integer, allocatable :: ivfsparse(:)
      integer, allocatable :: jvfsparse(:)
      !temperature
      real, allocatable    :: Tfacinit(:) !initial facet temperatures
      real, allocatable    :: Tfacinit_layers(:,:) !initial facet temperatures
      real, allocatable    :: facT(:, :) !wall temperatures on surfaces and between layers (1=outdoors,end=indoors)
      real, allocatable    :: facTdash(:, :)!temperature gradient dT/dz
      !fluxes
      real, allocatable    :: facef(:) !evaporative flux on facets [W/m2] (single processor)
      real, allocatable    :: facefi(:) !time integrated latent heat flux [J/m2] (used in modEB)
      real, allocatable    :: facefsum(:) !evaporative flux on facets [W/m2] (sum over all processors)
      real, allocatable    :: fachf(:) !heat flux on facets [Km/s] (single processor)
      real, allocatable    :: fachfi(:) !time integrated heat flux [Km]
      real, allocatable    :: fachfsum(:) !heat flux on facets [Km/s] (sum over all processors)
      !GR
      real, allocatable    :: facf(:, :) !dependence of stomatal resistance/soil resistance
      real, allocatable    :: fachurel(:) !relative humidity at ground surface
      real, allocatable    :: facwsoil(:) !soil moisture of facets
      real, allocatable    :: faccth(:) !sum of all transfer coefficients of the facet, used in Penman Moneith, unused
      real, allocatable    :: facqsat(:) !saturation absoulute humidity at facet temperature
      integer, allocatable :: fack(:) !level (kb..ke) of the fluid cells facet n exchanges with: the area-weighted mean
                                      !level of its c-grid sections (modibm:initibmwallfun), kb for a facet without
                                      !sections; selects the hydrostatic pressure presf and density rhof of the facet

      !misc
      integer, allocatable :: typeloc(:) !array to match the walltype to sequential integers for indexing
      integer              :: nfactypes = 0 !number of different factypes, will be determined automatically
      character(80)        :: chmess !dummy character string
      integer              :: nfacprops

    contains

      subroutine checkviewfactors
        !The energy balance needs sparse view factors, vfsparse.inp.<expnr> with
        !nnz entries: abort on the dense ones (vf.nc.inp.<expnr>) older set-ups
        !use, and on an nnz that does not match the file.
        use modglobal, only : lvfsparse
        use modmpi,    only : abort_all_ranks
        logical :: lbad, lsparsefile, ldensefile
        integer :: io, nentries
        character(256) :: line

        lbad = .false.
        if (myid == 0) then
          inquire (file='vfsparse.inp.'//cexpnr, exist=lsparsefile)
          inquire (file='vf.nc.inp.'//cexpnr, exist=ldensefile)
          if ((.not. lvfsparse) .or. (ldensefile .and. .not. lsparsefile)) then
            lbad = .true.
            if (.not. lvfsparse) then
              write (0, '(A)') 'ERROR: dense view factors (lvfsparse = .false. in &ENERGYBALANCE) are no longer supported.'
            else
              write (0, '(A)') 'ERROR: vfsparse.inp.'//cexpnr//' not found, only vf.nc.inp.'//cexpnr// &
                ': dense view factors are no longer supported.'
            end if
            write (0, '(A)') '       Rerun the preprocessing, which writes vfsparse.inp.'//cexpnr//', or convert the dense file with'
            write (0, '(A)') '       python -m udprep.convert_view_factors vf.nc.inp.'//cexpnr//' (in tools/python).'
            write (0, '(A)') '       Then set lvfsparse = .true. and nnz in &ENERGYBALANCE.'
          else if (.not. lsparsefile) then
            lbad = .true.
            write (0, '(A)') 'ERROR: vfsparse.inp.'//cexpnr//' (view factors, needed with lEB = .true.) not found.'
          else
            nentries = 0
            open (ifinput, file='vfsparse.inp.'//cexpnr, status='old')
            do
              read (ifinput, '(A)', iostat=io) line
              if (io /= 0) exit
              if (len_trim(line) > 0) nentries = nentries + 1
            end do
            close (ifinput)
            if (nentries /= nnz) then
              lbad = .true.
              write (0, '(A,I0,A,I0,A)') 'ERROR: nnz = ', nnz, ' in &ENERGYBALANCE, but vfsparse.inp.'//cexpnr// &
                ' has ', nentries, ' entries. Set nnz to the number of entries.'
            end if
          end if
        end if
        call MPI_BCAST(lbad, 1, MPI_LOGICAL, 0, comm3d, mpierr)
        if (lbad) call abort_all_ranks(1)
      end subroutine checkviewfactors

      subroutine readfacetfiles
        use modglobal, only: cexpnr, iwallmom, iwalltemp, iwallmoist
        implicit none

        !use modglobal, only:block
        !read initial&unchangeable facet values from files
        !read blocks and facet Nr corresponding to block faces (Order: Top, West, East, North, South)
        !define facets with properties and initial temperature
        !read facets.inp.xxx facetarea.inp.xxx vfsparse.inp.xxx factypes.inp.xxx
        !read netsw.inp.xxx (if sun is not constant, K needs to be calculated at every EB-timestep)
        !read tfacinit.inp.xxx
        !use modglobal, only : nblocks, nfcts, cexpnr, ifinput
        integer :: n = 0, m = 0, i = 0, j = 0, io = 0
        logical, allocatable :: tfluxset(:)
        real, allocatable :: tfluxh(:), tfluxq(:)
        character(256) :: fluxline
        real :: fluxh, fluxq
        integer :: fluxid

        if (.not.(nfcts > 0)) return

        if (lEB) call checkviewfactors

        nfacprops = 6 + 4*nfaclyrs+1

        ! used by LES solver - needed on every rank
        allocate (facets(nfcts)); facets = 0
        allocate (facnorm(nfcts,3)); facnorm = 0.
        allocate (facfluxh(nfcts)); facfluxh = 0.
        allocate (facfluxq(nfcts)); facfluxq = 0.
        allocate (facfluxset(nfcts)); facfluxset = .false.
        allocate (facz0(1:nfcts)); facz0 = 0.
        allocate (facz0h(1:nfcts)); facz0h = 0.
        allocate (faca(1:nfcts)); faca = 0.
        allocate (faclGR(1:nfcts)); faclGR = .false.
        allocate (facwater(1:nfcts)); facwater = .false.
        allocate (fack(1:nfcts)); fack = kb

        ! only used by SEB
        if (myid==0) then
          allocate (facalb(1:nfcts)); facalb = 0.
          allocate (facem(1:nfcts)); facem = 0.
          allocate (facd(1:nfcts, nfaclyrs)); facd = 0.
          allocate (faccp(1:nfcts, nfaclyrs)); faccp = 0.
          allocate (faclam(1:nfcts, nfaclyrs+1)); faclam = 0.
          !allocate (fackappa(1:nfcts, nfaclyrs+1)); fackappa = 0.
        end if

        ! quantities needed when temperature/humidity of facets is specified
        if (lEB .or. iwallmom==2 .or. iwalltemp==2 .or. iwallmoist==2) then
           allocate (facT(1:nfcts, nfaclyrs+1)); facT = 0.
           allocate (fachurel(1:nfcts)); fachurel = 0;
           allocate (facqsat(1:nfcts)); facqsat = 0;
           allocate (facf(1:nfcts, 5)); facf = 0.; facf(:,4) = 200.; facf(:,5) = 50. ! standard plant & soil resistance for grass (Manickathan2018) in s/m
           if (myid==0) then
             allocate (Tfacinit(1:nfcts)); Tfacinit = 0.
             allocate (Tfacinit_layers(1:nfcts, nfaclyrs))
           end if
        end if

        ! quantities associated with surface energy balance
        if (lEB) then
           allocate (fachf(1:nfcts)); fachf = 0.
           allocate (facef(1:nfcts)); facef = 0.
           allocate (fachfsum(1:nfcts)); fachfsum = 0.
           allocate (facefsum(1:nfcts)); facefsum = 0.
           if (myid==0) then
             allocate (facTdash(1:nfcts,nfaclyrs+1)); facTdash = 0.
             allocate (fachfi(1:nfcts)); fachfi = 0.
             allocate (facefi(1:nfcts)); facefi = 0.
             allocate (facwsoil(1:nfcts)); facwsoil = 0;
             allocate (svf(1:nfcts)); svf = 0.
             allocate (netsw(1:nfcts)); netsw = 0.
             allocate (facLWin(1:nfcts)); facLWin = 0.
             allocate (facLWout(1:nfcts)); facLWout = 0.
             allocate(ivfsparse(1:nnz)); ivfsparse = 0
             allocate(jvfsparse(1:nnz)); jvfsparse = 0
             allocate(vfsparse(1:nnz)); vfsparse = 0.
          end if
        end if

        ! Read files
        if (myid == 0 .and. libm) then
          nfactypes = -3 !3 lines as headers
          open (ifinput, file='factypes.inp.'//cexpnr)
          do
            read (ifinput, *, iostat=io)
            if (io /= 0) exit
            nfactypes = nfactypes + 1
          end do
          close (ifinput)
        end if

        call MPI_BCAST(nfactypes, 1, MPI_Integer, 0, comm3d, mpierr)
        allocate (factypes(1:nfactypes, nfacprops))

        if (myid == 0 .and. libm) then
          open (ifinput, file='factypes.inp.'//cexpnr)
          read (ifinput, '(a80)') chmess
          read (ifinput, '(a80)') chmess
          read (ifinput, '(a80)') chmess

          do n = 1, nfactypes
            read (ifinput, *) (factypes(n, m), m=1,nfacprops)
          end do
          close (ifinput)

        end if

        call MPI_BCAST(factypes, nfacprops*nfactypes, MY_REAL, 0, comm3d, mpierr)

        !create an array mapping factypes to sequential integers for indexing
        !e.g. lets assume walltype -3,-1,1,2,3 and 5 are defined.
        !index: [-3,-2,-1,0,1,2,3,4,5]  -> [-3,-2,-1,0,1,2,3,4,5]
        !value: [ 0, 0, 0,0,0,0,0,0,0]  -> [ 1, 0, 2,0,3,4,5,0,6]
        allocate (typeloc(int(minval(factypes(:, 1))):int(maxval(factypes(:, 1)))))

        if (myid .eq. 0 .and. libm) then
          typeloc = 0
            do n = 1, nfactypes
              typeloc(int(factypes(n, 1))) = n
              end do

              ! optional prescribed flux per facet type (iwalltemp = 1 / iwallmoist = 1): factypeflux.inp.<expnr>,
              ! rows 'walltype  heat flux [Km/s]  moisture flux [kg/kg m/s]'; lines starting with # are comments.
              ! Types not listed (or no file) use bctf*/bcqf* by facet direction.
              allocate (tfluxset(nfactypes)); tfluxset = .false.
              allocate (tfluxh(nfactypes)); tfluxh = 0.
              allocate (tfluxq(nfactypes)); tfluxq = 0.
              if (iwalltemp == 1 .or. iwallmoist == 1) then
                open (ifinput, file='factypeflux.inp.'//cexpnr, status='old', iostat=io)
                if (io == 0) then
                  do
                    read (ifinput, '(a)', iostat=io) fluxline
                    if (io /= 0) exit
                    if (len_trim(fluxline) == 0) cycle
                    fluxline = adjustl(fluxline)
                    if (fluxline(1:1) == '#') cycle
                    read (fluxline, *, iostat=io) fluxid, fluxh, fluxq
                    if (io /= 0) then
                      write (*, *) 'ERROR: cannot read line of factypeflux.inp.'//cexpnr//': ', trim(fluxline)
                      stop 1
                    end if
                    if (fluxid < lbound(typeloc,1) .or. fluxid > ubound(typeloc,1)) then
                      write (*, *) 'ERROR: factypeflux.inp.'//cexpnr//' lists a wall type not in factypes.inp: ', fluxid
                      stop 1
                    end if
                    if (typeloc(fluxid) == 0) then
                      write (*, *) 'ERROR: factypeflux.inp.'//cexpnr//' lists a wall type not in factypes.inp: ', fluxid
                      stop 1
                    end if
                    tfluxset(typeloc(fluxid)) = .true.
                    tfluxh(typeloc(fluxid)) = fluxh
                    tfluxq(typeloc(fluxid)) = fluxq
                  end do
                  close (ifinput)
                end if
              end if

              open (ifinput, file='facets.inp.'//cexpnr)
              read (ifinput, '(a80)') chmess
              do n = 1, nfcts
                read (ifinput, *) facets(n), facnorm(n,1), facnorm(n,2), facnorm(n,3)
              end do
              close (ifinput)

              do n = 1, nfcts
                i = typeloc(facets(n))
                faclGR(n) = (abs(factypes(i, 2) - 1.00) < 1.0D-5) !logic for green surface, conversion from real to logical
                facwater(n) = (facets(n) <= -20) .and. (facets(n) > -30) !water bodies: reserved walltype band
                if (tfluxset(i)) then
                  facfluxset(n) = .true.
                  facfluxh(n) = tfluxh(i)
                  facfluxq(n) = tfluxq(i)
                end if
                facz0(n) = factypes(i, 3)  !surface momentum roughness
                facz0h(n) = factypes(i, 4) !surface heat & moisture roughness
                facalb(n) = factypes(i, 5) !surface shortwave albedo
                facem(n) = factypes(i, 6)  !surface longwave emissivity

                if (facets(n) < -100) then !it's a bounding wall, or more generally a facet for which we don't want to model SEB
                  do j = 1, nfaclyrs
                    facd(n,j) = 0.
                    faclam(n, j) = 0.
                    faccp(n, j) = 0.
                  end do
                else
                  do j = 1, nfaclyrs !for all layers
                    facd(n, j) = factypes(i, 6 + j) !facet thickness of layer j
                    faccp(n, j) = factypes(i, 6 + nfaclyrs + j) !specific heat capacity of layer j
                    !faclam(n, j) = factypes(i, 6 + 2 * nfaclyrs + j) !heat conductivity of layer j
                  end do
                  faclam(n, 1) = factypes(i, 6 + 2 * nfaclyrs + 1)
                  do j = 2, nfaclyrs
                    faclam(n, j) = (factypes(i, 6 + 2 * nfaclyrs + j - 1) + factypes(i, 6 + 2 * nfaclyrs + j))/2. !inverse of heat conductivity of layer j
                  end do
                end if
                faclam(n, nfaclyrs+1) = faclam(n, nfaclyrs)

                ! do j= 1,nfaclyrs+1
                !   fackappa(n, j) = factypes(i, 6 + 3 * nfaclyrs + j) !heat diffusivity of layer 1
                ! end do
              end do

              if (count(tfluxset) > 0) then
                write (*, '(A,I0,A,I0,A,I0,A)') 'Read factypeflux.inp.'//cexpnr//': prescribed flux for ', count(tfluxset), &
                  ' facet types (', count(facfluxset), ' of ', nfcts, ' facets); used with iwalltemp = 1 / iwallmoist = 1'
              end if

              if (lEB .or. lwritefac) then
                ! read facet areas
                open (ifinput, file='facetarea.inp.'//cexpnr)
                read (ifinput, '(a80)') chmess
                do n = 1, nfcts
                  read (ifinput, *) &
                  faca(n)
                end do
                close (ifinput)
             end if

             if (lEB) then
                open (ifinput, file='vfsparse.inp.'//cexpnr)
                do n = 1, nnz
                  read (ifinput, *) ivfsparse(n), jvfsparse(n), vfsparse(n)
                end do
                close (ifinput)

                ! read skyviewfactors
                open (ifinput, file='svf.inp.'//cexpnr)
                read (ifinput, '(a80)') chmess
                do n = 1, nfcts
                  read (ifinput, *) &
                  svf(n)
                end do
                close (ifinput)

                ! read net shortwave radiation
                open (ifinput, file='netsw.inp.'//cexpnr)
                read (ifinput, '(a80)') chmess
                do n = 1, nfcts
                  read (ifinput, *) &
                  netsw(n)
                end do
                close (ifinput)

                do n = 1,nfcts
                   if (faclGR(n)) then
                      facwsoil(n) = wsoil
                   end if
                end do

              end if !lEB

              if ((lEB) .or. (iwalltemp == 2) .or. (iwallmom == 2) .or. (iwallmoist==2)) then
                if (lwarmstart .and. lreadfacT) then
                 ! Warm start: the facet state (facT, facwsoil, facqsat, fachurel, facf) is
                 ! restored from the initf restart file in readrestartfiles, so neither
                 ! Tfacinit.inp nor Tfacinit_layers.inp is read and facT stays unset until
                 ! then (it is not used in between). readrestartfiles aborts if the file is
                 ! missing or unreadable; set lreadfacT = .false. to re-seed from Tfacinit*.inp.
                 write(*,*) 'Warm start: facet state will be read from the initf restart file; Tfacinit*.inp not read'
                else
                ! initial facet temperatures
                 if (lfacTlyrs) then
                    open (ifinput, file='Tfacinit_layers.inp.'//cexpnr)
                    read (ifinput, '(a80)') chmess
                      do n = 1,nfcts
                        read(ifinput, *) (Tfacinit_layers(n, j), j=1,nfaclyrs)
                      end do
                      close (ifinput)

                      do n = 1,nfcts
                        do j = 1,nfaclyrs
                          facT(n, j) = Tfacinit_layers(n, j)
                        end do
                        if (facets(n) > 0) then ! Not a floor
                          facT(n, nfaclyrs+1) = bldT
                        else !floor
                          facT(n, nfaclyrs+1) = flrT
                        end if
                      end do

                  else
                    open (ifinput, file='Tfacinit.inp.'//cexpnr)
                    read (ifinput, '(a80)') chmess
                    do n = 1, nfcts
                      read (ifinput, *) &
                        Tfacinit(n)
                    end do
                    close (ifinput)

                    do n = 1, nfcts
                      facT(n, 1) = Tfacinit(n) !building surfaces is given an initial temperature
                      if (facets(n) > 0) then ! Not a floor
                        facT(n, nfaclyrs+1) = bldT !inner most layer has the same temperature as the building interior
                        do j = 2,nfaclyrs
                          facT(n, j) = Tfacinit(n)-(Tfacinit(n)-bldT)/nfaclyrs*(j-1) !scale linearly inside the wall
                        end do
                      else !floor
                        facT(n, nfaclyrs+1) = flrT !inner most layer has the same temperature as the ground
                        do j = 2,nfaclyrs
                          facT(n, j) = Tfacinit(n)-(Tfacinit(n)-flrT)/nfaclyrs*(j-1) !scale linearly inside the wall
                        end do
                      end if
                    end do

                 end if ! lfacTlyrs

                 ! water columns start isothermal at the anchor temperature
                 if (waterT < 0.) waterT = flrT
                 do n = 1, nfcts
                    if (facwater(n)) then
                       facT(n, :) = waterT
                    end if
                 end do

                 ! initial saturation humidity and (green roofs / water) relative humidity
                 do n = 1, nfcts
                    facqsat(n) = facet_saturation_humidity(n)
                    if (faclGR(n)) then
                       fachurel(n) = 0.5*(1. - cos(3.14159*wsoil/wfc))
                    else if (facwater(n)) then
                       fachurel(n) = 1. !open water: saturated surface
                    end if
                 end do
                end if ! warm start with lreadfacT

             end if !((lEB) .or. (iwalltemp == 2) .or. (iwallmoist==2))

            end if !(myid .eq. 0)

            call MPI_BCAST(facz0(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(facz0h(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(faca(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(facets, nfcts, MPI_Integer, 0, comm3d, mpierr)
            call MPI_BCAST(facnorm, nfcts*3, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(faclGR(1:nfcts), nfcts, mpi_logical, 0, comm3d, mpierr)
            call MPI_BCAST(facwater(1:nfcts), nfcts, mpi_logical, 0, comm3d, mpierr)
            call MPI_BCAST(facfluxset, nfcts, mpi_logical, 0, comm3d, mpierr)
            call MPI_BCAST(facfluxh, nfcts, MY_REAL, 0, comm3d, mpierr)
            call MPI_BCAST(facfluxq, nfcts, MY_REAL, 0, comm3d, mpierr)

            !call MPI_BCAST(facalb(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
            !call MPI_BCAST(facem(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
            !call MPI_BCAST(facd(1:nfcts,1:nfaclyrs),nfcts*nfaclyrs, MY_REAL, 0, comm3d, mpierr)
            !call MPI_BCAST(faccp(1:nfcts, 1:nfaclyrs), nfcts*nfaclyrs, MY_REAL, 0, comm3d, mpierr)
            !call MPI_BCAST(faclam(1:nfcts, 1:nfaclyrs), nfcts*nfaclyrs, MY_REAL, 0, comm3d, mpierr)
            !call MPI_BCAST(fackappa(1:nfcts, 1:nfaclyrs+1), nfcts*(nfaclyrs+1), MY_REAL, 0, comm3d, mpierr)

            if (lEB) then
              ! no need to broadcast - only used by rank 0
              !call MPI_BCAST(svf(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(netsw(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              ! no need to broadcast - not dependent on input files
              !call MPI_BCAST(facTdash(1:nfcts, 1:nfaclyrs+1), (nfcts)*(nfaclyrs+1), MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(facef(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(facefi(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(facefsum(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(fachf(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(fachfi(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(fachfsum(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(facwsoil(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
              !call MPI_BCAST(facf(1:nfcts, 1:5), nfcts*5, MY_REAL, 0, comm3d, mpierr)
            end if

            if ((lEB) .or. (iwalltemp == 2) .or. (iwallmom == 2) .or. (iwallmoist == 2)) then
               call MPI_BCAST(facT(1:nfcts, 1:nfaclyrs+1), nfcts*(nfaclyrs+1), MY_REAL, 0, comm3d, mpierr)
               !call MPI_BCAST(Tfacinit(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(fachurel(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
               call MPI_BCAST(facqsat(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
               if (myid==0) then
                  deallocate(Tfacinit)
                  deallocate(Tfacinit_layers)
               end if
            end if

          end subroutine readfacetfiles

      !> Saturation specific humidity [kg/kg] at the skin of facet n: the model's saturation
      !! expression (modthermodynamics:saturation_humidity) at the facet temperature and the
      !! hydrostatic pressure of the level the facet exchanges with, presf(fack(n)). Before the
      !! first thermodynamics call (readfacetfiles) presf is not diagnosed yet and the surface
      !! pressure ps stands in; init_facet_qsat replaces that value once presf exists.
      real function facet_saturation_humidity(n)
         use modthermodynamics, only : saturation_humidity
         use modfields, only : presf
         use modbasestate, only : ps
         implicit none
         integer, intent(in) :: n
         real :: pressure
         pressure = ps
         if (allocated(presf)) then   ! not yet in the unit-test runmodes that read facets without fields
            if (presf(fack(n)) > 0.) pressure = presf(fack(n))
         end if
         facet_saturation_humidity = saturation_humidity(facT(n, 1), pressure)
      end function facet_saturation_humidity

      !> facqsat at the diagnosed hydrostatic pressure (program: after readinitfiles, which runs
      !! thermodynamics). readfacetfiles set it with the surface pressure as a stand-in. A warm
      !! start that restored the facet state (initf) keeps the facqsat of that file, the value
      !! the run it continues had: without lEB that is the one of its cold start, with lEB the
      !! one of its last energy-balance update.
      subroutine init_facet_qsat
         use modfields, only : presf
         use modglobal, only : lwarmstart, lreadfacT
         implicit none
         integer :: n
         if (.not. (allocated(facqsat) .and. allocated(presf))) return
         if (lwarmstart .and. lreadfacT) return
         do n = 1, nfcts
            if (presf(fack(n)) > 0.) facqsat(n) = facet_saturation_humidity(n)
         end do
      end subroutine init_facet_qsat

   end module initfac
