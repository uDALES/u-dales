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
      use modglobal, only : nfcts, libm, flrT, waterT, wsoil, wfc, &
                            nfaclyrs, lEB, nnz, lwritefac, lwarmstart, lreadfacT
      use modmpi,    only : myid, comm3d, mpierr, MY_REAL
      use ncinputschema
      use readncinputs, only : nc_open_input, nc_close_input, nc_group, nc_dimlen, &
                               nc_read, nc_read_r2_cols, nc_varid_r2, nc_read_r2_row, nc_fail
      implicit none
      public :: readfacetfiles,qsat,dqsatdT,netsw
      save

      !facet properties
      logical, allocatable :: faclGR(:) !logic array, is it a green (vegetated) facet?
      logical, allocatable :: facwater(:) !logic array, is it a water-body facet (walltype in (-30,-20])?
      real, allocatable    :: facz0(:) !roughness for momentum on facets
      real, allocatable    :: facz0h(:) !roughness for heat and moisture on facets
      real, allocatable    :: facalb(:) !facet shortwave albedo
      real, allocatable    :: facem(:) !facet longwave emissivity of all 5 faces of the blocks
      real, allocatable    :: facd(:,:) !facet thickness
      real, allocatable    :: faccp(:, :) !facet specific heat capacity
      real, allocatable    :: faclam(:, :) !facet heat conductivity
      real, allocatable    :: fackappa(:, :) !facet heat diffusivity (lambda/(rho cp))
      real, allocatable    :: faca(:) !facet area
      integer, allocatable :: facets(:) !facet orientation, walltype, block and building Nr
      real, allocatable    :: facnorm(:,:)
      !radiation
      real, allocatable    :: svf(:) !sky-viewfactor of facets
      real, allocatable    :: netsw(:) !net shortwave radiation on facets
      real, allocatable    :: facLWin(:) !incoming longwave on facets [W/m2]
      real, allocatable    :: vfsparse(:)
      integer, allocatable :: ivfsparse(:)
      integer, allocatable :: jvfsparse(:)
      !temperature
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

    contains

      subroutine readfacetfiles
        use modglobal, only: iwallmom, iwalltemp, iwallmoist
        implicit none

        integer :: ncid, grp, varid
        integer :: n, i, j, off, nmat, nmat_layers, nmat_nodes, ntotal_nodes, nt_sw, idmin, idmax
        character(len=256) :: fname
        character(len=64)  :: a, b
        integer, allocatable :: material_id(:), mat_lGR(:), mat_nlayers(:), matlyr_offset(:), matnode_offset(:)
        integer, allocatable :: typeloc(:), facnode_offset(:)
        real, allocatable    :: mat_z0(:), mat_z0h(:), mat_alb(:), mat_em(:)
        real, allocatable    :: mat_d(:), mat_cp(:), mat_lam(:), mat_kappa(:), facT_flat(:)

        if (.not.(nfcts > 0)) return

        ! used by LES solver - needed on every rank
        allocate (facets(nfcts)); facets = 0
        allocate (facnorm(nfcts,3)); facnorm = 0.
        allocate (facz0(1:nfcts)); facz0 = 0.
        allocate (facz0h(1:nfcts)); facz0h = 0.
        allocate (faca(1:nfcts)); faca = 0.
        allocate (faclGR(1:nfcts)); faclGR = .false.
        allocate (facwater(1:nfcts)); facwater = .false.

        ! only used by SEB
        if (myid==0) then
          allocate (facem(1:nfcts)); facem = 0.
          allocate (facd(1:nfcts, nfaclyrs)); facd = 0.
          allocate (faccp(1:nfcts, nfaclyrs)); faccp = 0.
          allocate (faclam(1:nfcts, nfaclyrs+1)); faclam = 0.
        end if

        ! quantities needed when temperature/humidity of facets is specified
        if (lEB .or. iwallmom==2 .or. iwalltemp==2 .or. iwallmoist==2) then
           allocate (facT(1:nfcts, nfaclyrs+1)); facT = 0.
           allocate (fachurel(1:nfcts)); fachurel = 0.
           allocate (facqsat(1:nfcts)); facqsat = 0.
           allocate (facf(1:nfcts, 5)); facf = 0.; facf(:,4) = 200.; facf(:,5) = 50. ! standard plant & soil resistance for grass (Manickathan2018) in s/m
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
             allocate (facwsoil(1:nfcts)); facwsoil = 0.
             allocate (svf(1:nfcts)); svf = 0.
             allocate (netsw(1:nfcts)); netsw = 0.
             allocate (facLWin(1:nfcts)); facLWin = 0.
             allocate (ivfsparse(1:nnz)); ivfsparse = 0
             allocate (jvfsparse(1:nnz)); jvfsparse = 0
             allocate (vfsparse(1:nnz)); vfsparse = 0.
          end if
        end if

        ! Read NetCDF inputs on rank 0
        if (myid == 0 .and. libm) then
          ! ---- geometry.nc.inp: /facets and (if lEB) /viewfactors
          call nc_open_input(STEM_GEOMETRY, ncid, fname)
          grp = nc_group(ncid, GRP_GEOMETRY_FACETS, fname, .true.)
          call nc_read(grp, VAR_GEOMETRY_FACETS_FACETS, fname, facets, DIM_NFCTS)
          call nc_read_r2_cols(grp, VAR_GEOMETRY_FACETS_FACNORM, fname, facnorm, DIMS_GEOMETRY_FACETS_FACNORM)
          if (lEB .or. lwritefac) then
            call nc_read(grp, VAR_GEOMETRY_FACETS_FACA, fname, faca, DIM_NFCTS)
          end if
          if (lEB) then
            call nc_read(grp, VAR_GEOMETRY_FACETS_SVF, fname, svf, DIM_NFCTS)
            grp = nc_group(ncid, GRP_GEOMETRY_VIEWFACTORS, fname, .true.)
            call nc_read(grp, VAR_GEOMETRY_VIEWFACTORS_VF_ROW, fname, ivfsparse, DIM_NNZ)
            call nc_read(grp, VAR_GEOMETRY_VIEWFACTORS_VF_COL, fname, jvfsparse, DIM_NNZ)
            call nc_read(grp, VAR_GEOMETRY_VIEWFACTORS_VF,     fname, vfsparse,  DIM_NNZ)
            do n = 1, nnz
              if (ivfsparse(n) < 1 .or. ivfsparse(n) > nfcts .or. &
                  jvfsparse(n) < 1 .or. jvfsparse(n) > nfcts) then
                write(a, '(I0)') n
                write(b, '(I0)') nfcts
                call nc_fail(fname, 'group '//GRP_GEOMETRY_VIEWFACTORS//' entry '//trim(a)// &
                             ': view factor index is outside 1..'//trim(b))
              end if
            end do
          end if
          call nc_close_input(ncid, fname)

          ! ---- seb.nc.inp: /materials and (if needed and not warmstart+lreadfacT) /init
          call nc_open_input(STEM_SEB, ncid, fname)
          grp = nc_group(ncid, GRP_SEB_MATERIALS, fname, .true.)
          nmat        = nc_dimlen(grp, DIM_NMATERIALS,  fname)
          nmat_layers = nc_dimlen(grp, DIM_NMAT_LAYERS, fname)
          nmat_nodes  = nc_dimlen(grp, DIM_NMAT_NODES,  fname)
          allocate(material_id(nmat), mat_lGR(nmat), mat_nlayers(nmat), &
                   matlyr_offset(nmat+1), matnode_offset(nmat+1), &
                   mat_z0(nmat), mat_z0h(nmat), mat_alb(nmat), mat_em(nmat), &
                   mat_d(nmat_layers), mat_cp(nmat_layers), mat_lam(nmat_layers), mat_kappa(nmat_nodes))
          call nc_read(grp, VAR_SEB_MATERIALS_MATERIAL_ID,    fname, material_id,    DIM_NMATERIALS)
          call nc_read(grp, VAR_SEB_MATERIALS_FACLGR,         fname, mat_lGR,        DIM_NMATERIALS)
          call nc_read(grp, VAR_SEB_MATERIALS_FACZ0,          fname, mat_z0,         DIM_NMATERIALS)
          call nc_read(grp, VAR_SEB_MATERIALS_FACZ0H,         fname, mat_z0h,        DIM_NMATERIALS)
          call nc_read(grp, VAR_SEB_MATERIALS_FACALB,         fname, mat_alb,        DIM_NMATERIALS)
          call nc_read(grp, VAR_SEB_MATERIALS_FACEM,          fname, mat_em,         DIM_NMATERIALS)
          call nc_read(grp, VAR_SEB_MATERIALS_NLAYERS,        fname, mat_nlayers,    DIM_NMATERIALS)
          call nc_read(grp, VAR_SEB_MATERIALS_MATLYR_OFFSET,  fname, matlyr_offset,  DIM_NMATERIALS_P1)
          call nc_read(grp, VAR_SEB_MATERIALS_MATNODE_OFFSET, fname, matnode_offset, DIM_NMATERIALS_P1)
          call nc_read(grp, VAR_SEB_MATERIALS_FACD,           fname, mat_d,          DIM_NMAT_LAYERS)
          call nc_read(grp, VAR_SEB_MATERIALS_FACCP,          fname, mat_cp,         DIM_NMAT_LAYERS)
          call nc_read(grp, VAR_SEB_MATERIALS_FACLAM,         fname, mat_lam,        DIM_NMAT_LAYERS)
          call nc_read(grp, VAR_SEB_MATERIALS_FACKAPPA,       fname, mat_kappa,      DIM_NMAT_NODES)

          ! Validate CSR offsets
          if (matlyr_offset(1) /= 0 .or. matlyr_offset(nmat+1) /= nmat_layers) &
            call nc_fail(fname, 'group '//GRP_SEB_MATERIALS//' variable '//VAR_SEB_MATERIALS_MATLYR_OFFSET// &
                         ' has invalid start/end offsets')
          if (matnode_offset(1) /= 0 .or. matnode_offset(nmat+1) /= nmat_nodes) &
            call nc_fail(fname, 'group '//GRP_SEB_MATERIALS//' variable '//VAR_SEB_MATERIALS_MATNODE_OFFSET// &
                         ' has invalid start/end offsets')
          do i = 1, nmat
            if (mat_nlayers(i) /= nfaclyrs) then
              write(a, '(I0)') i
              call nc_fail(fname, 'group '//GRP_SEB_MATERIALS//' variable '//VAR_SEB_MATERIALS_NLAYERS// &
                           ' mismatch at material '//trim(a))
            end if
            if (matlyr_offset(i+1) - matlyr_offset(i) /= mat_nlayers(i)) then
              write(a, '(I0)') i
              call nc_fail(fname, 'group '//GRP_SEB_MATERIALS//' variable '//VAR_SEB_MATERIALS_MATLYR_OFFSET// &
                           ' mismatch at material '//trim(a))
            end if
            if (matnode_offset(i+1) - matnode_offset(i) /= mat_nlayers(i) + 1) then
              write(a, '(I0)') i
              call nc_fail(fname, 'group '//GRP_SEB_MATERIALS//' variable '//VAR_SEB_MATERIALS_MATNODE_OFFSET// &
                           ' mismatch at material '//trim(a))
            end if
          end do

          ! Map material_id -> sequential index 1..nmat and unpack onto every facet
          idmin = minval(material_id)
          idmax = maxval(material_id)
          allocate(typeloc(idmin:idmax))
          typeloc = 0
          do i = 1, nmat
            typeloc(material_id(i)) = i
          end do

          do n = 1, nfcts
            if (facets(n) < idmin .or. facets(n) > idmax) then
              write(a, '(I0)') n; write(b, '(I0)') facets(n)
              call nc_fail(fname, 'facet '//trim(a)//' has material id '//trim(b)// &
                           ' not found in '//GRP_SEB_MATERIALS//'/'//VAR_SEB_MATERIALS_MATERIAL_ID)
            end if
            i = typeloc(facets(n))
            if (i == 0) then
              write(a, '(I0)') n; write(b, '(I0)') facets(n)
              call nc_fail(fname, 'facet '//trim(a)//' has material id '//trim(b)// &
                           ' not found in '//GRP_SEB_MATERIALS//'/'//VAR_SEB_MATERIALS_MATERIAL_ID)
            end if
            faclGR(n)   = (mat_lGR(i) /= 0)
            facwater(n) = (facets(n) <= -20) .and. (facets(n) > -30) !water bodies: reserved walltype band
            facz0(n)    = mat_z0(i)  !surface momentum roughness
            facz0h(n)   = mat_z0h(i) !surface heat & moisture roughness
            facem(n)    = mat_em(i)  !surface longwave emissivity

            if (facets(n) < -100) then !it's a bounding wall, or more generally a facet for which we don't want to model SEB
              do j = 1, nfaclyrs
                facd(n, j)   = 0.
                faclam(n, j) = 0.
                faccp(n, j)  = 0.
              end do
            else
              off = matlyr_offset(i)
              do j = 1, nfaclyrs !for all layers
                facd(n, j)  = mat_d(off + j)  !facet thickness of layer j
                faccp(n, j) = mat_cp(off + j) !specific heat capacity of layer j
              end do
              faclam(n, 1) = mat_lam(off + 1)
              do j = 2, nfaclyrs
                faclam(n, j) = (mat_lam(off + j - 1) + mat_lam(off + j)) / 2.
              end do
            end if
            faclam(n, nfaclyrs + 1) = faclam(n, nfaclyrs)
          end do

          deallocate(material_id, mat_lGR, mat_nlayers, matlyr_offset, matnode_offset, &
                     mat_z0, mat_z0h, mat_alb, mat_em, mat_d, mat_cp, mat_lam, mat_kappa, typeloc)

          if ((lEB) .or. (iwalltemp == 2) .or. (iwallmom == 2) .or. (iwallmoist == 2)) then
            if (lwarmstart .and. lreadfacT) then
              ! Warm start: the facet state (facT, facwsoil, facqsat, fachurel, facf) is
              ! restored from the initf restart file in readrestartfiles, so seb.nc.inp /init
              ! is not read and facT stays unset until then (it is not used in between).
              write(*,*) 'Warm start: facet state will be read from the initf restart file; '// &
                         STEM_SEB(1:len(STEM_SEB)-1)//' '//GRP_SEB_INIT//' not read'
            else
              grp = nc_group(ncid, GRP_SEB_INIT, fname, .true.)
              ntotal_nodes = nc_dimlen(grp, DIM_NTOTAL_NODES, fname)
              allocate(facnode_offset(nfcts + 1), facT_flat(ntotal_nodes))
              call nc_read(grp, VAR_SEB_INIT_FACNODE_OFFSET, fname, facnode_offset, DIM_NFCTS_P1)
              call nc_read(grp, VAR_SEB_INIT_FACT,           fname, facT_flat,      DIM_NTOTAL_NODES)
              if (facnode_offset(1) /= 0 .or. facnode_offset(nfcts + 1) /= ntotal_nodes) &
                call nc_fail(fname, 'group '//GRP_SEB_INIT//' variable '//VAR_SEB_INIT_FACNODE_OFFSET// &
                             ' has invalid start/end offsets')
              do n = 1, nfcts
                if (facnode_offset(n + 1) - facnode_offset(n) /= nfaclyrs + 1) then
                  write(a, '(I0)') n
                  call nc_fail(fname, 'group '//GRP_SEB_INIT//' variable '//VAR_SEB_INIT_FACNODE_OFFSET// &
                               ' mismatch at facet '//trim(a))
                end if
                facT(n, 1:nfaclyrs + 1) = facT_flat(facnode_offset(n) + 1 : facnode_offset(n + 1))
              end do
              deallocate(facnode_offset, facT_flat)

              ! water columns start isothermal at the anchor temperature
              if (waterT < 0.) waterT = flrT
              do n = 1, nfcts
                if (facwater(n)) then
                  facT(n, :) = waterT
                end if
              end do

              ! initial saturation humidity and (green roofs / water) relative humidity
              do n = 1, nfcts
                facqsat(n) = qsat(facT(n, 1))
                if (faclGR(n)) then
                  fachurel(n) = 0.5*(1. - cos(3.14159*wsoil/wfc))
                else if (facwater(n)) then
                  fachurel(n) = 1. !open water: saturated surface
                end if
              end do
            end if ! warm start with lreadfacT
          end if ! lEB .or. iwalltemp==2 .or. iwallmom==2 .or. iwallmoist==2
          call nc_close_input(ncid, fname)

          ! ---- seb_forcing.nc.inp: /sw (initial net shortwave when lEB)
          if (lEB) then
            call nc_open_input(STEM_SEB_FORCING, ncid, fname)
            grp = nc_group(ncid, GRP_SEB_FORCING_SW, fname, .true.)
            nt_sw = nc_dimlen(grp, DIM_TIME_SW, fname)
            varid = nc_varid_r2(grp, VAR_SEB_FORCING_SW_NETSW, fname, nt_sw, nfcts, DIMS_SEB_FORCING_SW_NETSW)
            if (nt_sw >= 1) then
              call nc_read_r2_row(grp, varid, VAR_SEB_FORCING_SW_NETSW, fname, 1, netsw)
            end if
            call nc_close_input(ncid, fname)

            do n = 1, nfcts
              if (faclGR(n)) then
                facwsoil(n) = wsoil
              end if
            end do
          end if ! lEB
        end if ! (myid == 0 .and. libm)

        call MPI_BCAST(facz0(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
        call MPI_BCAST(facz0h(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
        call MPI_BCAST(faca(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
        call MPI_BCAST(facets, nfcts, MPI_Integer, 0, comm3d, mpierr)
        call MPI_BCAST(facnorm, nfcts*3, MY_REAL, 0, comm3d, mpierr)
        call MPI_BCAST(faclGR(1:nfcts), nfcts, mpi_logical, 0, comm3d, mpierr)
        call MPI_BCAST(facwater(1:nfcts), nfcts, mpi_logical, 0, comm3d, mpierr)

        if ((lEB) .or. (iwalltemp == 2) .or. (iwallmom == 2) .or. (iwallmoist == 2)) then
          call MPI_BCAST(facT(1:nfcts, 1:nfaclyrs+1), nfcts*(nfaclyrs+1), MY_REAL, 0, comm3d, mpierr)
          call MPI_BCAST(fachurel(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
          call MPI_BCAST(facqsat(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
        end if

      end subroutine readfacetfiles

      real function qsat(T)
         implicit none
         real, intent(in) :: T
         real :: gres
         gres = 611.00*exp(17.27*(T - 273.15)/(T - 35.85)) ![Pa] Bolton 1980
         qsat = 0.62198*0.01*gres/(1000-0.01*gres) ![kg/kg] Murphy & Koop 2005 !1000 can be replaced with actual air pressure if desired
      end function qsat

      real function dqsatdT(T)
         implicit none
         real, intent(in) :: T
         dqsatdT = 0.1384832710e-2 + 0.7708409674e-4*(T - 300) + 0.2022064593e-5*(T - 300)**2 + 0.000000036561*(T - 300)**3 !expansion of qsat(T)
      end function dqsatdt

   end module initfac
