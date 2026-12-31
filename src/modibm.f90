!!> \file modibm.f90
!!!  adds forcing terms for immersed boundaries
!
!>
!!  \author Jasper Thomas TU Delft / Ivo Suter Imperial College London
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
module modibm
   use mpi
   use modibmdata
   !use wf_uno
   implicit none
   save
   public :: initibm, ibmnorm, ibmwallfun, bottom, lbottom, createmasks, &
             nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
             nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
             nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c, &
             mask_u, mask_v, mask_w, mask_c, wallfunheat, mo_facet_means, mo_cells_update

    abstract interface
      function interp_velocity(i,j,k)
        real :: interp_velocity(3)
        integer, intent(in) :: i, j, k
      end function interp_velocity
    end interface

    abstract interface
      real function interp_temperature(i,j,k)
        integer, intent(in) :: i, j, k
      end function interp_temperature
    end interface

    abstract interface
      real function interp_scalar(var,i,j,k)
        use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
        real, intent(in) :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
        integer, intent(in) :: i, j, k
      end function interp_scalar
    end interface

   logical :: lbottom = .false.
   logical :: lnorec = .false.

   ! read from namoptions
   integer :: nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
              nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
              nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c

   real, allocatable, target, dimension(:,:,:) :: mask_u, mask_v, mask_w, mask_c

   TYPE solid_info_type
     integer :: nsolpts
     integer, allocatable :: solpts(:,:)
     logical, allocatable :: lsolptsrank(:) !
     integer, allocatable :: solptsrank(:) ! indices of points on current rank
     integer :: nsolptsrank
     integer, allocatable :: solpts_loc(:,:)
   end TYPE solid_info_type

   type(solid_info_type) :: solid_info_u, solid_info_v, solid_info_w, solid_info_c

   TYPE bound_info_type
     integer :: nbndpts
     integer, allocatable :: bndpts(:,:) ! ijk location of fluid boundary point
     !real, allocatable    :: intpts(:,:) ! xyz location of boundary intercept point
     !real, allocatable    :: bndvec(:,:) ! vector from boundary to fluid point (normalised)
     real, allocatable    :: recpts(:,:) ! xyz location of reconstruction point
     integer, allocatable :: recids_u(:,:) ! ijk location of u grid cell that rec point is in
     integer, allocatable :: recids_v(:,:) ! ijk location of u grid cell that rec point is in
     integer, allocatable :: recids_w(:,:) ! ijk location of u grid cell that rec point is in
     integer, allocatable :: recids_c(:,:) ! ijk location of u grid cell that rec point is in
     real, allocatable    :: bnddst(:) ! distance between surface & bound point
     integer, allocatable :: bndptsrank(:) ! indices of points on current rank
     !integer, allocatable :: bndpts_loc(:,:) ! indices of points on current rank
     logical, allocatable :: lcomprec(:) ! Switch whether reconstruction point is a computational point
     logical, allocatable :: lskipsec(:) ! Switch whether to skip finding the shear stress at this point
     integer :: nbndptsrank
     integer, allocatable :: bndpts_loc(:,:) ! ijk location of fluid boundary point on rank

     integer :: nfctsecs
     integer, allocatable :: secbndptids(:)
     integer, allocatable :: secfacids(:)
     real,    allocatable :: secareas(:)
     integer, allocatable :: fctsecsrank(:)
     integer :: nfctsecsrank
     integer, allocatable :: secfacids_loc(:)
     real   , allocatable :: secareas_loc(:)
     integer, allocatable :: secbndpts_loc(:,:)
     real   , allocatable :: bnddst_loc(:)
     real   , allocatable :: recpts_loc(:,:)
     integer, allocatable :: recids_u_loc(:,:)
     integer, allocatable :: recids_v_loc(:,:)
     integer, allocatable :: recids_w_loc(:,:)
     integer, allocatable :: recids_c_loc(:,:)
     logical, allocatable :: lcomprec_loc(:)
     logical, allocatable :: lskipsec_loc(:)
     ! iwallmom = 4: local Monin-Obukhov state per section on this rank. mo_obl = 0 marks a
     ! section not visited yet (L is never 0); mo_tskin/mo_qskin are the diagnosed surface values.
     ! With iwalltemp = 2 (mo_section_tskin) also the transfer coefficient Cs, csu = Cs max(|U|, 0.1)
     ! (= 1/ra) and the upward-positive fluxes w'thl', w'qt' of the last update.
     real   , allocatable :: mo_obl(:), mo_tskin(:), mo_qskin(:), mo_ustar(:)
     real   , allocatable :: mo_cs(:), mo_csu(:), mo_wthl(:), mo_wqt(:)
   end TYPE bound_info_type

   type(bound_info_type) :: bound_info_u, bound_info_v, bound_info_w, bound_info_c

   !> iwallmom = 4: facet n uses Monin-Obukhov if facnorm(n,3) >= cos(mo_maxslope)
   logical, allocatable :: lfacmo(:)
   !> iwallmom = 4: the c-grid sections of horizontal Monin-Obukhov facets on this rank
   !> (indices into bound_info_c) and the first-level cell (modibmdata:mocell_*) of each
   integer :: nmosecs_c = 0
   integer, allocatable :: mosec_c(:), mosec_cell(:)
   !> a facet is horizontal if facnorm(n,3) >= 1 - mo_horizontal_tol (round-off of the normal)
   real, parameter :: mo_horizontal_tol = 1.e-6
   !> iwallmom = 4: lmocsec(sec) marks the c-grid sections in mosec_c, whose Monin-Obukhov state
   !> mo_cells_update computes before subgrid; with iwalltemp = 2 wallfunheat applies their fluxes
   logical, allocatable :: lmocsec(:)
   !> iwallmom = 4: area sums over the Monin-Obukhov c-grid sections of the last wallfunheat call,
   !> (w'thl' A, w'qt' A, A) with upward-positive fluxes; bldump wtheta, wq (mo_facet_means)
   real :: mo_flux_loc(3) = 0.
   !> vegetation fraction of the iwallmoist = 2 resistance law (moist_flux)
   real, parameter :: cveg_gr = 0.8
   !> iwallmom = 4: format version of the initm restart files (mo_write_restart)
   integer, parameter :: imorestartversion = 1
   !> iwallmom = 4 with loneeqn: the e120, e12m ghost planes kb - 1 read from the initm files
   !> (mo_read_restart), applied by modstartup:readinitfiles once the warm start has set the fields
   logical :: lmoe12ghost = .false.
   real, allocatable :: mo_e12ghost(:,:,:)

   integer :: nstatfac=7, ncidfac, nrecfac=0
   character(80), allocatable :: ncstatfac(:,:)
   character(80) :: facname = 'fac.xxx.nc'
   character(80),dimension(1,4) :: tncstatfac
   real, allocatable :: varsfac(:,:)
   real, allocatable :: fac_tau_x(:)
   real, allocatable :: fac_tau_y(:)
   real, allocatable :: fac_tau_z(:)
   real, allocatable :: fac_pres(:)
   real, allocatable :: fac_pres2(:)
   real, allocatable :: fac_htc(:)
   real, allocatable :: fac_cth(:)
   real, allocatable :: fac_tau_x_av(:)
   real, allocatable :: fac_tau_y_av(:)
   real, allocatable :: fac_tau_z_av(:)
   real, allocatable :: fac_pres_av(:)
   real, allocatable :: fac_pres2_av(:)
   real, allocatable :: fac_htc_av(:)
   real, allocatable :: fac_cth_av(:)

   contains

   subroutine initibm
     use modglobal, only : libm, xhat, yhat, zhat, vec0, &
                           ib, ie, ih, jb, je, jh, kb, ke, kh, nsv, &
                           iwallmom, lmoist, ltempeq, cexpnr, nfcts, lwritefac, iwallmom_mo
     use decomp_2d, only : exchange_halo_z
     use modmpi,    only : myid
     use modstat_nc,only: open_nc, define_nc, ncinfo, writestat_dims_nc

     real, allocatable :: rhs(:,:,:)

     if (.not. libm) return

     solid_info_u%nsolpts = nsolpts_u
     solid_info_v%nsolpts = nsolpts_v
     solid_info_w%nsolpts = nsolpts_w
     call initibmnorm('solid_u.txt', solid_info_u)
     call initibmnorm('solid_v.txt', solid_info_v)
     call initibmnorm('solid_w.txt', solid_info_w)

     ! Define (real) masks
     ! Hopefully this can be removed eventually if (integer) IIx halos can be communicated
     ! These are only used in modibm, to cancel subgrid term across solid boundaries
     allocate(mask_u(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)); mask_u = 1.
     allocate(mask_v(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)); mask_v = 1.
     allocate(mask_w(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)); mask_w = 1.
     mask_w(:,:,kb) = 0.     ! In future this shouldn't be needed?
     mask_u(:,:,kb-kh) = 0.
     mask_v(:,:,kb-kh) = 0.
     mask_w(:,:,kb-kh) = 0.

     allocate(rhs(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh))
     call solid(solid_info_u, mask_u, rhs, 0., ih, jh, kh)
     call solid(solid_info_v, mask_v, rhs, 0., ih, jh, kh)
     call solid(solid_info_w, mask_w, rhs, 0., ih, jh, kh)
     call exchange_halo_z(mask_u)!, opt_zlevel=(/ih,jh,0/))
     call exchange_halo_z(mask_v)!, opt_zlevel=(/ih,jh,0/))
     call exchange_halo_z(mask_w)!, opt_zlevel=(/ih,jh,0/))

     if (iwallmom > 1) then
       bound_info_u%nbndpts = nbndpts_u
       bound_info_v%nbndpts = nbndpts_v
       bound_info_w%nbndpts = nbndpts_w
       bound_info_u%nfctsecs = nfctsecs_u
       bound_info_v%nfctsecs = nfctsecs_v
       bound_info_w%nfctsecs = nfctsecs_w
       call initibmwallfun('fluid_boundary_u.txt', 'facet_sections_u.txt', xhat, bound_info_u)
       call initibmwallfun('fluid_boundary_v.txt', 'facet_sections_v.txt', yhat, bound_info_v)
       call initibmwallfun('fluid_boundary_w.txt', 'facet_sections_w.txt', zhat, bound_info_w)
       if (iwallmom == iwallmom_mo) call initibm_mo
     end if

     if (ltempeq .or. lmoist .or. nsv>0 .or. lwritefac) then
       solid_info_c%nsolpts = nsolpts_c
       call initibmnorm('solid_c.txt', solid_info_c)

       bound_info_c%nbndpts = nbndpts_c
       bound_info_c%nfctsecs = nfctsecs_c
       call initibmwallfun('fluid_boundary_c.txt', 'facet_sections_c.txt', vec0, bound_info_c)

       allocate(mask_c(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)); mask_c = 1.
       mask_c(:,:,kb-kh) = 0.
       call solid(solid_info_c, mask_c, rhs, 0., ih, jh, kh)
       call exchange_halo_z(mask_c)!, opt_zlevel=(/ih,jh,0/))
     end if
     if (iwallmom == iwallmom_mo) call initibm_mocells   ! needs the c-grid sections

     deallocate(rhs)

     ! write facet stresses and pressure to fac.xxx.nc
     if (lwritefac) then
       allocate(fac_tau_x(1:nfcts))
       allocate(fac_tau_y(1:nfcts))
       allocate(fac_tau_z(1:nfcts))
       allocate(fac_pres(1:nfcts))
       allocate(fac_pres2(1:nfcts))
       allocate(fac_htc(1:nfcts))
       allocate(fac_cth(1:nfcts))
       fac_tau_x = 0.
       fac_tau_y = 0.
       fac_tau_z = 0.
       fac_pres = 0.
       fac_pres2=0.
       fac_htc = 0.
       fac_cth = 0.
       allocate(fac_tau_x_av(1:nfcts))
       allocate(fac_tau_y_av(1:nfcts))
       allocate(fac_tau_z_av(1:nfcts))
       allocate(fac_pres_av(1:nfcts))
       allocate(fac_pres2_av(1:nfcts))
       allocate(fac_htc_av(1:nfcts))
       allocate(fac_cth_av(1:nfcts))
       fac_tau_x_av = 0.
       fac_tau_y_av = 0.
       fac_tau_z_av = 0.
       fac_pres_av = 0.
       fac_pres2_av=0.
       fac_htc_av = 0.
       fac_cth_av = 0.

       facname(5:7) = cexpnr
       allocate(ncstatfac(nstatfac,4))
       call ncinfo(tncstatfac(1,:),'t', 'Time', 's', 'time')
       call ncinfo(ncstatfac( 1,:),'tau_x', 'tau_x', 'm^2/s^2','ft')
       call ncinfo(ncstatfac( 2,:),'tau_y', 'tau_y', 'm^2/s^2','ft')
       call ncinfo(ncstatfac( 3,:),'tau_z', 'tau_z', 'm^2/s^2','ft')
       call ncinfo(ncstatfac( 4,:),'pres', 'pressure', 'm^2/s^2','ft')
       call ncinfo(ncstatfac( 5,:),'htc', 'heat transfer coefficient', '','ft')
       call ncinfo(ncstatfac( 6,:),'cth', 'heat transfer coefficient (Ivo)', '','ft')
       call ncinfo(ncstatfac( 7,:),'pres_flc', 'pressure variance', '','ft')

       if (myid==0) then
         call open_nc(facname, ncidfac, nrecfac, nfcts=nfcts)
         if (nrecfac==0) then
           call define_nc(ncidfac, 1, tncstatfac)
           call writestat_dims_nc(ncidfac)
         end if
         call define_nc(ncidfac, nstatfac, ncstatfac)
       end if
     end if

     call report_unprescribed_facets

   end subroutine initibm


   !> iwallmom = 4: select the Monin-Obukhov facets by the slope of their normal, check
   !> their roughness lengths and allocate the per-section MO state.
   subroutine initibm_mo
     use modglobal, only : nfcts, mo_maxslope, pi, iwalltemp
     use initfac,   only : facnorm, facz0, facz0h
     use modmpi,    only : myid, mpierr
     use modsave,   only : write_mo_restart
     integer :: n, nmo
     character(len=40) :: wf

     allocate(lfacmo(nfcts))
     do n = 1, nfcts
       lfacmo(n) = (facnorm(n,3) >= cos(mo_maxslope * pi / 180.))
       if (lfacmo(n) .and. ((facz0(n) <= 0.) .or. (facz0h(n) <= 0.))) then
         if (myid == 0) write(0, *) 'ERROR: iwallmom = 4: Monin-Obukhov facet ', n, &
                                    ' needs z0 > 0 and z0h > 0 (factypes columns 3 and 4)'
         call MPI_ABORT(MPI_COMM_WORLD, 1, mpierr)
       end if
     end do
     nmo = count(lfacmo)
     ! the other facets: wfuno with its stability correction if the facet temperature is known
     wf = 'the neutral wall function'
     if (iwalltemp == 2) wf = 'the stability-corrected wall function'
     if (myid == 0) write(*, '(a,i0,a,f5.1,a,i0,a,a)') ' iwallmom = 4: ', nmo, &
       ' facets use Monin-Obukhov (slope <= ', mo_maxslope, ' deg), ', nfcts - nmo, &
       ' use ', trim(wf)
     call alloc_mo_state(bound_info_u)
     call alloc_mo_state(bound_info_v)
     call alloc_mo_state(bound_info_w)
     write_mo_restart => mo_write_restart     ! modsave:writerestartfiles writes the initm files
   end subroutine initibm_mo

   !> iwallmom = 4: list the fluid cells that own a c-grid section of a horizontal
   !> Monin-Obukhov facet (normal +z), on this rank (at a roof edge this can be a cell beside
   !> the roof). In these cells the one-equation SGS TKE sources and dthvdz use the Monin-Obukhov
   !> surface-layer gradients, as DALES does at its first level (mo_cells_update).
   !> Sections with log(dist/max(z0,z0h)) <= 1 are left out, as in wallfunmom. Sloped Monin-Obukhov facets and all other walls get no such treatment.
   subroutine initibm_mocells
     use modglobal, only : ib, ie, jb, je, kb, ke, nfcts
     use initfac,   only : facnorm, facz0, facz0h
     use decomp_2d, only : zstart
     use modmpi,    only : myid, comm3d, mpierr, mpi_sum
     integer, allocatable :: cellid(:,:,:)
     integer :: sec, fac, i, j, k, nloc(1), nglob(1), nrej

     allocate(cellid(ib:ie,jb:je,kb:ke)); cellid = 0
     allocate(mosec_c(bound_info_c%nfctsecsrank), mosec_cell(bound_info_c%nfctsecsrank))
     allocate(lmocsec(bound_info_c%nfctsecsrank)); lmocsec = .false.
     nmosecs_c = 0
     nmocells = 0
     do sec = 1, bound_info_c%nfctsecsrank
       fac = bound_info_c%secfacids_loc(sec)
       if (.not. lfacmo(fac)) cycle
       if (facnorm(fac,3) < 1. - mo_horizontal_tol) cycle
       if (bound_info_c%lskipsec_loc(sec)) cycle
       if (log(bound_info_c%bnddst_loc(sec)/max(facz0(fac), facz0h(fac))) <= 1.) cycle
       i = bound_info_c%secbndpts_loc(sec,1) - zstart(1) + 1
       j = bound_info_c%secbndpts_loc(sec,2) - zstart(2) + 1
       k = bound_info_c%secbndpts_loc(sec,3) - zstart(3) + 1
       if (cellid(i,j,k) == 0) then
         nmocells = nmocells + 1
         cellid(i,j,k) = nmocells
       end if
       nmosecs_c = nmosecs_c + 1
       mosec_c(nmosecs_c) = sec
       lmocsec(sec) = .true.
       mosec_cell(nmosecs_c) = cellid(i,j,k)
     end do

     allocate(mocell_ijk(nmocells,3), mocell_dudz(nmocells), mocell_dvdz(nmocells), &
              mocell_dthldz(nmocells), mocell_dqtdz(nmocells), mocell_wsum(nmocells))
     mocell_dudz = 0.; mocell_dvdz = 0.; mocell_dthldz = 0.; mocell_dqtdz = 0.
     ! total section area of each cell, constant: the divisor of the area-weighted means
     mocell_wsum = 0.
     do sec = 1, nmosecs_c
       mocell_wsum(mosec_cell(sec)) = mocell_wsum(mosec_cell(sec)) + bound_info_c%secareas_loc(mosec_c(sec))
     end do
     do k = kb, ke
       do j = jb, je
         do i = ib, ie
           if (cellid(i,j,k) > 0) mocell_ijk(cellid(i,j,k),:) = (/ i, j, k /)
         end do
       end do
     end do
     deallocate(cellid)
     call alloc_mo_state(bound_info_c)

     nloc(1) = nmocells
     call MPI_ALLREDUCE(nloc, nglob, 1, MPI_INTEGER, MPI_SUM, comm3d, mpierr)
     lmocells = (nglob(1) > 0)
     ! facets that are almost, but not within mo_horizontal_tol, horizontal get no first-level treatment
     nrej = 0
     do fac = 1, nfcts
       if (lfacmo(fac) .and. (facnorm(fac,3) >= 1. - 1.e-3) .and. (facnorm(fac,3) < 1. - mo_horizontal_tol)) nrej = nrej + 1
     end do
     if ((myid == 0) .and. (nrej > 0)) write(0, '(a,i0,a,es8.1,a)') &
       ' WARNING: iwallmom = 4: ', nrej, ' Monin-Obukhov facets are within 1e-3 of horizontal but not within ', &
       mo_horizontal_tol, '; they get no first-level SGS treatment'
     if (myid == 0) write(*, '(a,i0,a)') ' iwallmom = 4: ', nglob(1), &
       ' cells above horizontal Monin-Obukhov facets use the surface-layer SGS treatment'
   end subroutine initibm_mocells

   subroutine alloc_mo_state(bound_info)
     type(bound_info_type), intent(inout) :: bound_info
     integer :: n
     n = bound_info%nfctsecsrank
     allocate(bound_info%mo_obl(n), bound_info%mo_tskin(n), bound_info%mo_qskin(n), bound_info%mo_ustar(n))
     allocate(bound_info%mo_cs(n), bound_info%mo_csu(n), bound_info%mo_wthl(n), bound_info%mo_wqt(n))
     bound_info%mo_obl = 0.
     bound_info%mo_tskin = 0.
     bound_info%mo_qskin = 0.
     bound_info%mo_ustar = 0.
     bound_info%mo_cs = 0.
     bound_info%mo_csu = 0.
     bound_info%mo_wthl = 0.
     bound_info%mo_wqt = 0.
   end subroutine alloc_mo_state

   !> Area means over the Monin-Obukhov facet sections of the u, v and w grids (bldump):
   !> friction velocity, Obukhov length as 1/mean(1/L), and the diagnosed surface thl and qt.
   !> Zero when no section has been visited. Also the area means of the heat and moisture
   !> fluxes applied on the Monin-Obukhov c-grid sections by the last wallfunheat call
   !> (upward-positive kinematic fluxes, the DALES tmser wtheta and wq). Collective: call on all ranks.
   subroutine mo_facet_means(ustar, obl, tskin, qskin, wtheta, wq)
     use modmpi, only : comm3d, mpierr, my_real, mpi_sum
     real, intent(out) :: ustar, obl, tskin, qskin, wtheta, wq
     real :: loc(8), glob(8)

     loc = 0.
     call add_sections(bound_info_u)
     call add_sections(bound_info_v)
     call add_sections(bound_info_w)
     loc(6:8) = mo_flux_loc
     call MPI_ALLREDUCE(loc, glob, 8, MY_REAL, MPI_SUM, comm3d, mpierr)
     if (glob(8) > 0.) then
       wtheta = glob(6) / glob(8)
       wq     = glob(7) / glob(8)
     else
       wtheta = 0.; wq = 0.
     end if
     if (glob(5) > 0.) then
       ustar = glob(1) / glob(5)
       if (glob(2) /= 0.) then
         obl = glob(5) / glob(2)
       else
         obl = 1.e6               ! mean stability exactly neutral: |L| cap of calc_obl_iter
       end if
       tskin = glob(3) / glob(5)
       qskin = glob(4) / glob(5)
     else
       ustar = 0.; obl = 0.; tskin = 0.; qskin = 0.
     end if

   contains

     subroutine add_sections(bound_info)
       type(bound_info_type), intent(in) :: bound_info
       integer :: sec
       real :: a
       if (.not. allocated(bound_info%mo_obl)) return
       do sec = 1, bound_info%nfctsecsrank
         if (bound_info%mo_obl(sec) == 0.) cycle
         a = bound_info%secareas_loc(sec)
         loc(1) = loc(1) + a * bound_info%mo_ustar(sec)
         loc(2) = loc(2) + a / bound_info%mo_obl(sec)
         loc(3) = loc(3) + a * bound_info%mo_tskin(sec)
         loc(4) = loc(4) + a * bound_info%mo_qskin(sec)
         loc(5) = loc(5) + a
       end do
     end subroutine add_sections
   end subroutine mo_facet_means

   !> iwallmom = 4: write the Monin-Obukhov state of this rank to the restart file name (the initm
   !> file of modsave:writerestartfiles, one per rank like initd: the sections are rank-local).
   !> Per section of the u, v, w and c grids: L (calc_obl_iter iterates from the previous L), tskin
   !> and qskin (the surface values of the next Richardson number; with iwalltemp = 2 qskin is the
   !> one diagnosed from the previous moisture flux), and u*, Cs, csu, w'thl', w'qt' of the last
   !> update, which bldump reads for a section that no update reached since (zero wind). Then the
   !> surface-layer gradients of the cells above horizontal Monin-Obukhov facets: calthv reads
   !> mocell_dthldz and mocell_dqtdz of the last substep, whose air state the end-of-step fields no
   !> longer hold, so they are stored rather than re-diagnosed (DALES writes dthldz, dqtdz too).
   !> With the one-equation closure also the e120, e12m ghost planes kb - 1 (with their halos):
   !> modibm:bottom sets them from the previous substep after subgrid has read them, so they are
   !> state that the end-of-step fields cannot reproduce. Header: version, the numbers of u, v, w, c
   !> sections and of first-level cells on the rank, and 1 if the e12 planes follow (else 0).
   subroutine mo_write_restart(name)
     use modglobal, only : ifoutput, timee, ib, ie, ih, jb, je, jh, kb
     use modfields, only : e120, e12m
     use modsubgriddata, only : loneeqn
     character(*), intent(in) :: name
     integer :: le12

     le12 = 0
     if (loneeqn) le12 = 1
     open(ifoutput, file=name, form='unformatted', status='replace')
     write(ifoutput) imorestartversion, bound_info_u%nfctsecsrank, bound_info_v%nfctsecsrank, &
                     bound_info_w%nfctsecsrank, bound_info_c%nfctsecsrank, nmocells, le12
     call write_sections(bound_info_u)
     call write_sections(bound_info_v)
     call write_sections(bound_info_w)
     call write_sections(bound_info_c)
     write(ifoutput) mocell_dudz, mocell_dvdz, mocell_dthldz, mocell_dqtdz
     if (loneeqn) then
       write(ifoutput) e120(ib-ih:ie+ih, jb-jh:je+jh, kb-1), e12m(ib-ih:ie+ih, jb-jh:je+jh, kb-1)
     end if
     write(ifoutput) timee
     close(ifoutput)

   contains

     subroutine write_sections(bound_info)
       type(bound_info_type), intent(in) :: bound_info
       write(ifoutput) bound_info%mo_obl, bound_info%mo_tskin, bound_info%mo_qskin, bound_info%mo_ustar, &
                       bound_info%mo_cs, bound_info%mo_csu, bound_info%mo_wthl, bound_info%mo_wqt
     end subroutine write_sections
   end subroutine mo_write_restart

   !> iwallmom = 4: read the Monin-Obukhov state of this rank from the initm restart file name
   !> (mo_write_restart). A file of another format version, or for another set of sections or cells
   !> (other geometry or decomposition), a truncated file, or one written at another time than the
   !> initd file aborts the run. Each rank reads its own file and aborts itself, as for initd.
   !> The e12 ghost planes are kept (lmoe12ghost) when the file holds them and this run uses the
   !> one-equation closure; a file without them (written with another closure) leaves the planes as
   !> the warm start sets them.
   subroutine mo_read_restart(name)
     use modglobal, only : ifinput, timee, ib, ie, ih, jb, je, jh
     use modmpi,    only : mpierr
     use modsubgriddata, only : loneeqn
     character(*), intent(in) :: name
     integer :: hdr(7), ios
     real :: timeefile

     open(ifinput, file=name, form='unformatted', status='old', iostat=ios)
     if (ios == 0) read(ifinput, iostat=ios) hdr
     if (ios /= 0) call fail('cannot be read')
     if (hdr(1) /= imorestartversion) call fail('has another format version')
     if (any(hdr(2:6) /= (/ bound_info_u%nfctsecsrank, bound_info_v%nfctsecsrank, bound_info_w%nfctsecsrank, &
                            bound_info_c%nfctsecsrank, nmocells /))) &
       call fail('holds other facet sections (geometry or decomposition differ)')
     call read_sections(bound_info_u)
     call read_sections(bound_info_v)
     call read_sections(bound_info_w)
     call read_sections(bound_info_c)
     if (ios == 0) read(ifinput, iostat=ios) mocell_dudz, mocell_dvdz, mocell_dthldz, mocell_dqtdz
     if ((ios == 0) .and. (hdr(7) == 1)) then
       allocate(mo_e12ghost(ib-ih:ie+ih, jb-jh:je+jh, 2))
       read(ifinput, iostat=ios) mo_e12ghost(:,:,1), mo_e12ghost(:,:,2)
       lmoe12ghost = loneeqn
     end if
     if (ios == 0) read(ifinput, iostat=ios) timeefile
     if (ios /= 0) call fail('is truncated or corrupt')
     close(ifinput)
     if (timeefile /= timee) call fail('was written at another time than the initd file')

   contains

     subroutine read_sections(bound_info)
       type(bound_info_type), intent(inout) :: bound_info
       if (ios /= 0) return
       read(ifinput, iostat=ios) bound_info%mo_obl, bound_info%mo_tskin, bound_info%mo_qskin, bound_info%mo_ustar, &
                                 bound_info%mo_cs, bound_info%mo_csu, bound_info%mo_wthl, bound_info%mo_wqt
     end subroutine read_sections

     subroutine fail(why)
       character(*), intent(in) :: why
       write(0, '(a)') 'ERROR: iwallmom = 4: Monin-Obukhov restart file '//trim(name)//' '//why
       flush(0)
       call MPI_ABORT(MPI_COMM_WORLD, 1, mpierr)
     end subroutine fail
   end subroutine mo_read_restart
   subroutine report_unprescribed_facets
     ! Prescribed facet fluxes (iwalltemp = 1, iwallmoist = 1) come from the facet type (factypeflux.inp) or, for the
     ! five grid-aligned directions, from bctf*/bcqf*. Any other facet gets zero flux in wallfunheat (#409);
     ! report how many when the corresponding prescribed fluxes are nonzero.
     use modglobal, only : xhat, yhat, zhat, nfcts, ltempeq, lmoist, iwalltemp, iwallmoist
     use modtimedep, only : ltimedepsurf
     use modibmdata, only : bctfxm, bctfxp, bctfym, bctfyp, bctfz, bcqfxm, bcqfxp, bcqfym, bcqfyp, bcqfz
     use initfac,   only : facnorm, facfluxh, facfluxq, facfluxset, faclGR, facwater
     use modmpi,    only : myid
     integer :: n, nh, nq
     logical :: lh, lq

     if (nfcts <= 0) return ! facet arrays are not allocated
     lh = ltempeq .and. iwalltemp == 1 .and. &
          (ltimedepsurf .or. any((/bctfxm, bctfxp, bctfym, bctfyp, bctfz/) /= 0.) .or. any(facfluxh /= 0.))
     lq = lmoist .and. iwallmoist == 1 .and. & ! ltimedepsurf varies bctf* only, not bcqf*
          (any((/bcqfxm, bcqfxp, bcqfym, bcqfyp, bcqfz/) /= 0.) .or. any(facfluxq /= 0.))
     if (.not. (lh .or. lq)) return

     nh = 0
     nq = 0
     do n = 1, nfcts
       if (facfluxset(n)) cycle
       if (is_equal(facnorm(n,:), xhat) .or. is_equal(facnorm(n,:), -xhat) .or. &
           is_equal(facnorm(n,:), yhat) .or. is_equal(facnorm(n,:), -yhat) .or. &
           is_equal(facnorm(n,:), zhat)) cycle
       nh = nh + 1
       if (faclGR(n) .or. facwater(n)) nq = nq + 1 ! green and water facets receive the prescribed moisture flux
     end do

     if (myid == 0) then
       if (lh .and. nh > 0) write(*,'(A,I0,A,I0,A)') 'Prescribed heat flux (iwalltemp = 1): ', nh, ' of ', nfcts, &
                  ' facets have no prescribed flux (no factypeflux.inp entry, not grid-aligned or facing down): zero flux'
       if (lq .and. nq > 0) write(*,'(A,I0,A,I0,A)') 'Prescribed moisture flux (iwallmoist = 1): ', nq, ' of ', nfcts, &
                  ' facets have no prescribed flux (no factypeflux.inp entry, not grid-aligned or facing down): zero flux'
     end if

   end subroutine report_unprescribed_facets

   !> iwallmom = 4, iwalltemp = 1: the prescribed kinematic heat flux of Monin-Obukhov facet fac, positive
   !> into the surface, the flux its surface layer assumes whatever the facet slope: the value of its facet
   !> type (factypeflux.inp, facfluxset) if given, else bctfz.
   real function mo_presc_hflux(fac)
     use initfac,    only : facfluxh, facfluxset
     use modibmdata, only : bctfz
     integer, intent(in) :: fac
     mo_presc_hflux = bctfz
     if (facfluxset(fac)) mo_presc_hflux = facfluxh(fac)
   end function mo_presc_hflux

   !> iwallmom = 4, iwallmoist = 1: the prescribed kinematic moisture flux of Monin-Obukhov facet fac,
   !> positive into the surface: the value of its facet type (factypeflux.inp, facfluxset) if given, else
   !> bcqfz, on green (lGR) and water facets with lmoist; zero on the other facets (as in wallfunheat).
   real function mo_presc_qflux(fac)
     use modglobal,  only : lmoist
     use initfac,    only : facfluxq, facfluxset, faclGR, facwater
     use modibmdata, only : bcqfz
     integer, intent(in) :: fac
     mo_presc_qflux = 0.
     if (.not. (lmoist .and. (faclGR(fac) .or. facwater(fac)))) return
     mo_presc_qflux = bcqfz
     if (facfluxset(fac)) mo_presc_qflux = facfluxq(fac)
   end function mo_presc_qflux


   subroutine initibmnorm(fname, solid_info)
     use readsparsefiles, only : read_sparse_ijk

     character(11), intent(in) :: fname

     type(solid_info_type), intent(inout) :: solid_info

     integer, allocatable :: ids_loc(:), pts_loc(:,:)

     ! Use generic read_sparse_ijk to read and distribute solid points
     call read_sparse_ijk(fname, solid_info%nsolpts, solid_info%nsolptsrank, ids_loc, pts_loc)
     
     ! Transfer ownership of arrays (no copying, no conversion needed)
     call move_alloc(ids_loc, solid_info%solptsrank)
     call move_alloc(pts_loc, solid_info%solpts_loc)

     !write(*,*) "rank ", myid, " has ", solid_info%nsolptsrank, " solid points from ", fname

   end subroutine initibmnorm


   subroutine initibmwallfun(fname_bnd, fname_sec, dir, bound_info)
     use modglobal, only : ifinput, ib, itot, ih, jb, jtot, jh, kb, ke, ktot, kh, &
                           xf, yf, zf, xh, yh, zh, dx, dy, xhat, yhat, zhat, eps1
     use modmpi,    only : myid, comm3d, MY_REAL, mpierr
     use initfac,   only : facnorm, facz0, facz0h, fack
     use decomp_2d, only : zstart, zend
     use readsparsefiles, only : read_sparse_ijk

     character(20), intent(in) :: fname_bnd, fname_sec
     real, allocatable :: facksum(:), facasum(:)
     type(bound_info_type) :: bound_info
     real, intent(in), dimension(3) :: dir
     real, dimension(ib:itot+ih) :: xgrid
     real, dimension(jb:jtot+jh) :: ygrid
     real, dimension(kb:ktot+kh) :: zgrid
     logical, dimension(bound_info%nfctsecs) :: lfctsecsrank
     integer, parameter :: nchunk = 262144   ! sections per broadcast chunk (~20 MB of buffers)
     integer :: c0, nc, nn
     integer, allocatable :: ibuf1(:), ibuf2(:), ibufu(:,:), ibufv(:,:), ibufw(:,:), ibufc(:,:)
     real,    allocatable :: rbuf1(:), rbuf2(:), rbuf3(:,:)
     logical, allocatable :: lbuf1(:), lbuf2(:)
     logical, dimension(:), allocatable :: lbndptsrank
     real, dimension(3) :: norm, p0, p1, pxl, pxu, pyl, pyu, pzl, pzu
     integer, dimension(6) :: check
     integer, dimension(1) :: pos_min_dist
     real, dimension(6,3) :: inter
     real, dimension(6) :: inter_dists
     real :: xc, yc, zc, xl, yl, zl, xu, yu, zu
     integer n, m, norm_align, dir_align, pos, p, kc
     character(80) :: chmess

     integer, dimension(:), allocatable :: ids_loc
     integer, dimension(:,:), allocatable :: pts_loc

     ! Read boundary points using generic read_sparse_ijk routine (skips 1 header line)
     ! Request both local and global arrays since sections need global indices
     call read_sparse_ijk(fname_bnd, bound_info%nbndpts, bound_info%nbndptsrank, ids_loc, pts_loc, nskip=1, pts_glob_out=bound_info%bndpts)
    
     ! Transfer ownership of local arrays (no copying, no conversion needed)
     call move_alloc(ids_loc, bound_info%bndptsrank)
     call move_alloc(pts_loc, bound_info%bndpts_loc)

     ! Build lbndptsrank lookup array for determining which sections are on this rank
     allocate(lbndptsrank(bound_info%nbndpts))
     lbndptsrank = .false.
     allocate(ibuf1(nchunk), ibuf2(nchunk), rbuf1(nchunk), rbuf2(nchunk), rbuf3(nchunk,3), &
              ibufu(nchunk,3), ibufv(nchunk,3), ibufw(nchunk,3), ibufc(nchunk,3), lbuf1(nchunk), lbuf2(nchunk))
     do m = 1, bound_info%nbndptsrank
       lbndptsrank(bound_info%bndptsrank(m)) = .true.
     end do

     ! The global (all-sections) arrays are needed only on rank 0, which reads the file
     ! and does the reconstruction geometry; they are then handed out in chunks so that
     ! the other ranks never hold nfctsecs-sized arrays (about 1 GB per rank for a
     ! city-scale case, and the start-up memory peak of the model).
     if (myid == 0) then
       allocate(bound_info%secfacids(bound_info%nfctsecs))
       allocate(bound_info%secareas(bound_info%nfctsecs))
       allocate(bound_info%secbndptids(bound_info%nfctsecs))
       allocate(bound_info%bnddst(bound_info%nfctsecs))
       allocate(bound_info%recpts(bound_info%nfctsecs,3))
       allocate(bound_info%recids_u(bound_info%nfctsecs,3))
       allocate(bound_info%recids_v(bound_info%nfctsecs,3))
       allocate(bound_info%recids_w(bound_info%nfctsecs,3))
       allocate(bound_info%recids_c(bound_info%nfctsecs,3))
       allocate(bound_info%lcomprec(bound_info%nfctsecs))
       allocate(bound_info%lskipsec(bound_info%nfctsecs))
     end if

     dir_align = alignment(dir)
     select case(dir_align)
     case(1)
       xgrid = xh
       ygrid = yf
       zgrid = zf
     case(2)
       xgrid = xf
       ygrid = yh
       zgrid = zf
     case(3)
       xgrid = xf
       ygrid = yf
       zgrid = zh
     case(0)
       xgrid = xf
       ygrid = yf
       zgrid = zf
     end select

     if (myid == 0) then
       open (ifinput, file=fname_sec)
       read (ifinput, '(a80)') chmess
       do n = 1, bound_info%nfctsecs
         read (ifinput, *) bound_info%secfacids(n), bound_info%secareas(n), bound_info%secbndptids(n), bound_info%bnddst(n)
                           !bound_info%intpts(n,1),  bound_info%intpts(n,2), bound_info%intpts(n,3)
       end do
       close (ifinput)

       ! The facet arrays run from 1 to nfcts, so a facet id outside that range would be
       ! read out of bounds by the wall functions. Reject it here with a clear message.
       do n = 1, bound_info%nfctsecs
         if ((bound_info%secfacids(n) < 1) .or. (bound_info%secfacids(n) > ubound(facz0, 1))) then
           write (0, *) 'ERROR: ', trim(fname_sec), ' line ', n + 1, ': facet id ', bound_info%secfacids(n), &
             ' is outside 1..', ubound(facz0, 1)
           call MPI_ABORT(MPI_COMM_WORLD, 1, mpierr)
         end if
       end do

       ! c-grid sections: the level each facet exchanges with (initfac:fack) is the area-weighted
       ! mean level of its boundary points, rounded. It selects the hydrostatic pressure and
       ! density of the facet (initfac:facet_saturation_humidity, modEB). Facets without
       ! sections keep kb.
       if (dir_align == 0 .and. allocated(fack)) then
         allocate(facksum(size(fack)), facasum(size(fack)))
         facksum = 0.
         facasum = 0.
         do n = 1, bound_info%nfctsecs
           m = bound_info%secfacids(n)
           facksum(m) = facksum(m) + bound_info%secareas(n)*bound_info%bndpts(bound_info%secbndptids(n), 3)
           facasum(m) = facasum(m) + bound_info%secareas(n)
         end do
         where (facasum > 0.) fack = min(max(nint(facksum/facasum), kb), ke)
         deallocate(facksum, facasum)
       end if

       do n = 1,bound_info%nfctsecs
         m = bound_info%secbndptids(n)
         !bound_info%bndvec(n,1) = xgrid(bound_info%bndpts(m,1)) - bound_info%intpts(n,1)
         !bound_info%bndvec(n,2) = ygrid(bound_info%bndpts(m,2)) - bound_info%intpts(n,2)
         !bound_info%bndvec(n,3) = zgrid(bound_info%bndpts(m,3)) - bound_info%intpts(n,3)
         !bound_info%bnddst(n) = norm2(bound_info%bndvec(n,:))
         !write(*,*) bound_info%bnddst(n)
         !bound_info%bndvec(n,:) = bound_info%bndvec(n,:) / bound_info%bnddst(n)

         norm = facnorm(bound_info%secfacids(n),:)
         norm_align = alignment(norm)

         if ((dir_align /= 0 .and. dir_align == norm_align) .or. (facz0(bound_info%secfacids(n)) < eps1)) then
           ! (for velocities) if the facet is aligned with the grid AND in the same direction as the current velocity grid direction
           ! therefore no tangential component, don't need to calculate shear stress
           bound_info%lskipsec(n) = .true.
           cycle
         else
            bound_info%lskipsec(n) = .false.
         end if

         if (log(bound_info%bnddst(n)/facz0(bound_info%secfacids(n))) > 1. .or. lnorec) then ! the wall function is well-defined
            bound_info%lcomprec(n) = .true. ! do simple reconstruction
         else ! need to reconstruct
           bound_info%lcomprec(n) = .false.
           ! Find reconstruction point
           ! cell centre (of current grid)
           xc = xgrid(bound_info%bndpts(m,1))
           yc = ygrid(bound_info%bndpts(m,2))
           zc = zgrid(bound_info%bndpts(m,3))

           ! cell edges
           xl = xc - dx/2.
           xu = xc + dx/2.
           yl = yc - dy/2.
           yu = yc + dy/2.
           ! vertical edges from the grid itself, so that stretched grids are handled:
           ! a cell centred on zf(kc) spans zh(kc)..zh(kc+1); one centred on zh(kc) spans zf(kc-1)..zf(kc)
           kc = bound_info%bndpts(m,3)
           if (dir_align == 3) then
             if (kc > kb) then
               zl = zf(kc-1)
             else
               zl = 2.*zh(kb) - zf(kb) ! mirror image of zf(kb) below the bottom face
             end if
             zu = zf(kc)
           else
             zl = zh(kc)
             zu = zh(kc+1)
           end if

           ! points on planes
           pxl = (/xl, yc, zc/)
           pxu = (/xu, yc, zc/)
           pyl = (/xc, yl, zc/)
           pyu = (/xc, yu, zc/)
           pzl = (/xc, yc, zl/)
           pzu = (/xc, yc, zu/)

           p0 = (/xc, yc, zc/)
           ! segment as long as the cell diagonal, so it always leaves the cell. This is never shorter
           ! than the former sqrt(3)*(dx*dy*dz)**(1/3), so intersections found before are unchanged.
           p1 = p0 + norm * sqrt(dx**2 + dy**2 + (zu - zl)**2)

           call plane_line_intersection(xhat, pxl, p0, p1, inter(1,:), check(1), inter_dists(1))
           call plane_line_intersection(xhat, pxu, p0, p1, inter(2,:), check(2), inter_dists(2))
           call plane_line_intersection(yhat, pyl, p0, p1, inter(3,:), check(3), inter_dists(3))
           call plane_line_intersection(yhat, pyu, p0, p1, inter(4,:), check(4), inter_dists(4))
           call plane_line_intersection(zhat, pzl, p0, p1, inter(5,:), check(5), inter_dists(5))
           call plane_line_intersection(zhat, pzu, p0, p1, inter(6,:), check(6), inter_dists(6))

           pos_min_dist = minloc(inter_dists, mask=check==1)
           pos = pos_min_dist(1)

           if (pos == 0) then
             write(*,*) "ERROR: no intersection found"
             stop 1
           else
             bound_info%recpts(n,:) = inter(pos,:) ! x y z
           end if

           ! find which cell the point lies in
           bound_info%recids_u(n,1) = findloc(bound_info%recpts(n,1) >= xh, .true., 1, back=.true.)
           bound_info%recids_u(n,2) = findloc(bound_info%recpts(n,2) >= yf, .true., 1, back=.true.)
           bound_info%recids_u(n,3) = findloc(bound_info%recpts(n,3) >= zf, .true., 1, back=.true.)

           bound_info%recids_v(n,1) = findloc(bound_info%recpts(n,1) >= xf, .true., 1, back=.true.)
           bound_info%recids_v(n,2) = findloc(bound_info%recpts(n,2) >= yh, .true., 1, back=.true.)
           bound_info%recids_v(n,3) = findloc(bound_info%recpts(n,3) >= zf, .true., 1, back=.true.)

           bound_info%recids_w(n,1) = findloc(bound_info%recpts(n,1) >= xf, .true., 1, back=.true.)
           bound_info%recids_w(n,2) = findloc(bound_info%recpts(n,2) >= yf, .true., 1, back=.true.)
           bound_info%recids_w(n,3) = findloc(bound_info%recpts(n,3) >= zh, .true., 1, back=.true.)

           bound_info%recids_c(n,1) = findloc(bound_info%recpts(n,1) >= xf, .true., 1, back=.true.)
           bound_info%recids_c(n,2) = findloc(bound_info%recpts(n,2) >= yf, .true., 1, back=.true.)
           bound_info%recids_c(n,3) = findloc(bound_info%recpts(n,3) >= zf, .true., 1, back=.true.)

           ! check to see if recids is inside the domain
           if (bound_info%recids_u(n,1) < ib .or. bound_info%recids_u(n,1)+1 > itot+ih .or. &
               bound_info%recids_u(n,2) < jb .or. bound_info%recids_u(n,2)+1 > jtot+jh .or. &
               bound_info%recids_u(n,3) < kb .or. bound_info%recids_u(n,3)+1 > ke+kh) then
               ! if (myid == 0) then
               !   write(*,*) "DEBUG: skipping section n=", n, "- u-velocity reconstruction index out of bounds:", bound_info%recids_u(n,1), bound_info%recids_u(n,1)+1, bound_info%recids_u(n,2), bound_info%recids_u(n,2)+1, bound_info%recids_u(n,3), bound_info%recids_u(n,3)+1
               ! end if
               bound_info%lskipsec(n) = .true.
               cycle
           end if
           if (bound_info%recids_v(n,1) < ib .or. bound_info%recids_v(n,1)+1 > itot+ih .or. &
               bound_info%recids_v(n,2) < jb .or. bound_info%recids_v(n,2)+1 > jtot+jh .or. &
               bound_info%recids_v(n,3) < kb .or. bound_info%recids_v(n,3)+1 > ke+kh) then
               ! if (myid == 0) then
               !   write(*,*) "DEBUG: skipping section n=", n, "- v-velocity reconstruction index out of bounds:", bound_info%recids_v(n,1), bound_info%recids_v(n,1)+1, bound_info%recids_v(n,2), bound_info%recids_v(n,2)+1, bound_info%recids_v(n,3), bound_info%recids_v(n,3)+1
               ! end if
               bound_info%lskipsec(n) = .true.
             cycle
           end if
           if (bound_info%recids_w(n,1) < ib .or. bound_info%recids_w(n,1)+1 > itot+ih .or. &
               bound_info%recids_w(n,2) < jb .or. bound_info%recids_w(n,2)+1 > jtot+jh .or. &
               bound_info%recids_w(n,3) < kb .or. bound_info%recids_w(n,3)+1 > ke+kh) then
               ! if (myid == 0) then
               !   write(*,*) "DEBUG: skipping section n=", n, "- w-velocity reconstruction index out of bounds:", bound_info%recids_w(n,1), bound_info%recids_w(n,1)+1, bound_info%recids_w(n,2), bound_info%recids_w(n,2)+1, bound_info%recids_w(n,3), bound_info%recids_w(n,3)+1
               ! end if
               bound_info%lskipsec(n) = .true.
               cycle
           end if
           if (bound_info%recids_c(n,1) < ib .or. bound_info%recids_c(n,1)+1 > itot+ih .or. &
               bound_info%recids_c(n,2) < jb .or. bound_info%recids_c(n,2)+1 > jtot+jh .or. &
               bound_info%recids_c(n,3) < kb .or. bound_info%recids_c(n,3)+1 > ke+kh) then
               ! if (myid == 0) then
               !   write(*,*) "DEBUG: skipping section n=", n, "- c-velocity index out of bounds:", bound_info%recids_c(n,1), bound_info%recids_c(n,1)+1, bound_info%recids_c(n,2), bound_info%recids_c(n,2)+1, bound_info%recids_c(n,3), bound_info%recids_c(n,3)+1
               ! end if
               bound_info%lskipsec(n) = .true.
             cycle
           end if

           !check recpts is inside the box defined by the corners
           ! u
           if ((bound_info%recpts(n,1) < xh(bound_info%recids_u(n,1))) .or. &
               (bound_info%recpts(n,1) > xh(bound_info%recids_u(n,1)+1))) then
             write(*,*) "ERROR: x out of bounds"
             stop 1
           end if
           if ((bound_info%recpts(n,2) < yf(bound_info%recids_u(n,2))) .or. &
               (bound_info%recpts(n,2) > yf(bound_info%recids_u(n,2)+1))) then
             write(*,*) "ERROR: y out of bounds"
             stop 1
           end if
           if ((bound_info%recpts(n,3) < zf(bound_info%recids_u(n,3))) .or. &
               (bound_info%recpts(n,3) > zf(bound_info%recids_u(n,3)+1))) then
             write(*,*) "ERROR: z out of bounds"
             stop 1
           end if

           ! v
           if ((bound_info%recpts(n,1) < xf(bound_info%recids_v(n,1))) .or. &
               (bound_info%recpts(n,1) > xf(bound_info%recids_v(n,1)+1))) then
             write(*,*) "ERROR: x out of bounds"
             stop 1
           end if
           if ((bound_info%recpts(n,2) < yh(bound_info%recids_v(n,2))) .or. &
               (bound_info%recpts(n,2) > yh(bound_info%recids_v(n,2)+1))) then
             write(*,*) "ERROR: y out of bounds"
             stop 1
           end if
           if ((bound_info%recpts(n,3) < zf(bound_info%recids_v(n,3))) .or. &
               (bound_info%recpts(n,3) > zf(bound_info%recids_v(n,3)+1))) then
             write(*,*) "ERROR: z out of bounds"
             stop 1
           end if

           ! w
           if ((bound_info%recpts(n,1) < xf(bound_info%recids_w(n,1))) .or. &
               (bound_info%recpts(n,1) > xf(bound_info%recids_w(n,1)+1))) then
             write(*,*) "ERROR: x out of bounds"
             stop 1
           end if
           if ((bound_info%recpts(n,2) < yf(bound_info%recids_w(n,2))) .or. &
               (bound_info%recpts(n,2) > yf(bound_info%recids_w(n,2)+1))) then
             write(*,*) "ERROR: y out of bounds"
             stop 1
           end if
           if ((bound_info%recpts(n,3) < zh(bound_info%recids_w(n,3))) .or. &
               (bound_info%recpts(n,3) > zh(bound_info%recids_w(n,3)+1))) then
             write(*,*) "ERROR: z out of bounds"
             stop 1
           end if
         end if
       end do
     end if ! myid==0
     if (dir_align == 0 .and. allocated(fack)) call MPI_BCAST(fack, size(fack), MPI_INTEGER, 0, comm3d, mpierr)

     ! Pass 1: hand out the section -> boundary-point ids in chunks; a section belongs to
     ! this rank when its boundary point does. (lfctsecsrank is a logical per section.)
     bound_info%nfctsecsrank = 0
     do c0 = 1, bound_info%nfctsecs, nchunk
       nc = min(nchunk, bound_info%nfctsecs - c0 + 1)
       if (myid == 0) ibuf1(1:nc) = bound_info%secbndptids(c0:c0+nc-1)
       call MPI_BCAST(ibuf1, nc, MPI_INTEGER, 0, comm3d, mpierr)
       do n = 1, nc
         if (lbndptsrank(ibuf1(n))) then
           lfctsecsrank(c0+n-1) = .true.
           bound_info%nfctsecsrank = bound_info%nfctsecsrank + 1
         else
           lfctsecsrank(c0+n-1) = .false.
         end if
       end do
     end do
     allocate(bound_info%fctsecsrank(bound_info%nfctsecsrank))
     allocate(bound_info%secfacids_loc(bound_info%nfctsecsrank))
     allocate(bound_info%secareas_loc(bound_info%nfctsecsrank))
     allocate(bound_info%secbndpts_loc(bound_info%nfctsecsrank,3))
     allocate(bound_info%bnddst_loc(bound_info%nfctsecsrank))
     allocate(bound_info%recpts_loc(bound_info%nfctsecsrank,3))
     allocate(bound_info%recids_u_loc(bound_info%nfctsecsrank,3))
     allocate(bound_info%recids_v_loc(bound_info%nfctsecsrank,3))
     allocate(bound_info%recids_w_loc(bound_info%nfctsecsrank,3))
     allocate(bound_info%recids_c_loc(bound_info%nfctsecsrank,3))
     allocate(bound_info%lcomprec_loc(bound_info%nfctsecsrank))
     allocate(bound_info%lskipsec_loc(bound_info%nfctsecsrank))
     ! Pass 2: hand out all section data in the same chunks; each rank keeps its own rows
     ! in ascending section order, exactly as the former full-array selection did.
     m = 0
     p = 0  ! counter for sections overridden to simple reconstruction
     do c0 = 1, bound_info%nfctsecs, nchunk
       nc = min(nchunk, bound_info%nfctsecs - c0 + 1)
       if (myid == 0) then
         ibuf1(1:nc)   = bound_info%secfacids(c0:c0+nc-1)
         ibuf2(1:nc)   = bound_info%secbndptids(c0:c0+nc-1)
         rbuf1(1:nc)   = bound_info%secareas(c0:c0+nc-1)
         rbuf2(1:nc)   = bound_info%bnddst(c0:c0+nc-1)
         rbuf3(1:nc,:) = bound_info%recpts(c0:c0+nc-1,:)
         ibufu(1:nc,:) = bound_info%recids_u(c0:c0+nc-1,:)
         ibufv(1:nc,:) = bound_info%recids_v(c0:c0+nc-1,:)
         ibufw(1:nc,:) = bound_info%recids_w(c0:c0+nc-1,:)
         ibufc(1:nc,:) = bound_info%recids_c(c0:c0+nc-1,:)
         lbuf1(1:nc)   = bound_info%lcomprec(c0:c0+nc-1)
         lbuf2(1:nc)   = bound_info%lskipsec(c0:c0+nc-1)
       end if
       call MPI_BCAST(ibuf1, nc,          MPI_INTEGER, 0, comm3d, mpierr)
       call MPI_BCAST(ibuf2, nc,          MPI_INTEGER, 0, comm3d, mpierr)
       call MPI_BCAST(rbuf1, nc,          MY_REAL,     0, comm3d, mpierr)
       call MPI_BCAST(rbuf2, nc,          MY_REAL,     0, comm3d, mpierr)
       call MPI_BCAST(rbuf3, size(rbuf3), MY_REAL,     0, comm3d, mpierr)
       call MPI_BCAST(ibufu, size(ibufu), MPI_INTEGER, 0, comm3d, mpierr)
       call MPI_BCAST(ibufv, size(ibufv), MPI_INTEGER, 0, comm3d, mpierr)
       call MPI_BCAST(ibufw, size(ibufw), MPI_INTEGER, 0, comm3d, mpierr)
       call MPI_BCAST(ibufc, size(ibufc), MPI_INTEGER, 0, comm3d, mpierr)
       call MPI_BCAST(lbuf1, nc,          MPI_LOGICAL, 0, comm3d, mpierr)
       call MPI_BCAST(lbuf2, nc,          MPI_LOGICAL, 0, comm3d, mpierr)
       do nn = 1, nc
         n = c0 + nn - 1
         if (.not. lfctsecsrank(n)) cycle
         m = m + 1
         bound_info%fctsecsrank(m) = n
         bound_info%secfacids_loc(m) = ibuf1(nn) ! facet id
         bound_info%secareas_loc(m) = rbuf1(nn)
         bound_info%secbndpts_loc(m,:) = bound_info%bndpts(ibuf2(nn),:) ! boundary point location (in global coordinates)
         if (bound_info%bndpts(ibuf2(nn),1) < zstart(1) .or. bound_info%bndpts(ibuf2(nn),1) > zend(1)) then
           write(*,*) "problem in x boundary points on : ", myid, n, ibuf2(nn), bound_info%bndpts(ibuf2(nn),1), zstart(1), zend(1)
         end if
         if (bound_info%bndpts(ibuf2(nn),2) < zstart(2) .or. bound_info%bndpts(ibuf2(nn),2) > zend(2)) then
            write(*,*) "problem in y boundary points on rank: ", myid, n, ibuf2(nn), bound_info%bndpts(ibuf2(nn),2), zstart(2), zend(2)
         end if
         bound_info%bnddst_loc(m) = rbuf2(nn)
         bound_info%recpts_loc(m,:) = rbuf3(nn,:)
         bound_info%recids_u_loc(m,:) = ibufu(nn,:)
         bound_info%recids_v_loc(m,:) = ibufv(nn,:)
         bound_info%recids_w_loc(m,:) = ibufw(nn,:)
         bound_info%recids_c_loc(m,:) = ibufc(nn,:)
         bound_info%lcomprec_loc(m) = lbuf1(nn)
         if (.not. bound_info%lcomprec_loc(m) .and. .not. lbuf2(nn)) then
           if (bound_info%recids_u_loc(m,1) < zstart(1)-1 .or. bound_info%recids_u_loc(m,1) > zend(1)+1 .or. &
               bound_info%recids_u_loc(m,2) < zstart(2)-1 .or. bound_info%recids_u_loc(m,2) > zend(2)+1 .or. &
               bound_info%recids_v_loc(m,1) < zstart(1)-1 .or. bound_info%recids_v_loc(m,1) > zend(1)+1 .or. &
               bound_info%recids_v_loc(m,2) < zstart(2)-1 .or. bound_info%recids_v_loc(m,2) > zend(2)+1 .or. &
               bound_info%recids_w_loc(m,1) < zstart(1)-1 .or. bound_info%recids_w_loc(m,1) > zend(1)+1 .or. &
               bound_info%recids_w_loc(m,2) < zstart(2)-1 .or. bound_info%recids_w_loc(m,2) > zend(2)+1 .or. &
               bound_info%recids_c_loc(m,1) < zstart(1)-1 .or. bound_info%recids_c_loc(m,1) > zend(1)+1 .or. &
               bound_info%recids_c_loc(m,2) < zstart(2)-1 .or. bound_info%recids_c_loc(m,2) > zend(2)+1) then
             bound_info%lcomprec_loc(m) = .true.
             p = p + 1
           end if
         end if
         bound_info%lskipsec_loc(m) = lbuf2(nn)
       end do
     end do
     if (p > 0) then
       write(*,*) "WARNING initibmwallfun: MPI rank", myid, "overrode", p, &
                  "facet section(s) to simple reconstruction because reconstruction cell falls outside halo range."
     end if

     deallocate(bound_info%bndpts)
     if (myid == 0) then
       deallocate(bound_info%secfacids)
       deallocate(bound_info%secbndptids)
       deallocate(bound_info%bnddst)
       deallocate(bound_info%recpts)
       deallocate(bound_info%recids_u)
       deallocate(bound_info%recids_v)
       deallocate(bound_info%recids_w)
       deallocate(bound_info%recids_c)
       deallocate(bound_info%lcomprec)
       deallocate(bound_info%lskipsec)
     end if
     deallocate(lbndptsrank)
     deallocate(ibuf1, ibuf2, rbuf1, rbuf2, rbuf3, ibufu, ibufv, ibufw, ibufc, lbuf1, lbuf2)

   end subroutine initibmwallfun


   subroutine plane_line_intersection(norm, V0, P0, P1, I, check, dist)
     use modglobal, only : vec0, eps1
     implicit none
     ! determines the intersection of a plane and a line segment
     ! norm: plane normal
     ! V0: point on the plane
     ! P0: start of line segment
     ! P1: end of line segment
     ! I: intersection point
     ! dist: distance from P0 to intersection point
     ! check: 0 if no intersection
     !        1 if unique intersection
     !        2 if line segment is in the plane
     !        3 if intersection is outside line segment
     real, intent(in),  dimension(3) :: norm, V0, P0, P1
     real, intent(out), dimension(3) :: I
     integer, intent(out) :: check
     real, intent(out) :: dist
     real, dimension(3) :: u, w
     real :: D, N, sI

     I = vec0
     w = P0 - V0
     u = P1 - P0
     D = dot_product(norm, u)
     N =-dot_product(norm, w)

     if (abs(D) < eps1) then ! line orthogonal to plane normal -> segment parallel to plane
       if (abs(N) < eps1) then ! start point is on the plane -> segment lies in the plane
         check = 2
         return
       else
         check = 0
         return
       end if
     end if

     sI = N / D
     I = P0 + sI * u
     dist = norm2(I - P0)

     if ((sI < 0.) .or. (sI > 1.)) then
       check = 3
     else
       check = 1
     end if

   end subroutine plane_line_intersection


   subroutine ibmnorm
     use modglobal,   only : ih, jh, kh, ihc, jhc, khc, nsv, dzf, zh, kb, ke, kh, nsv, libm, ltempeq, lmoist, iadv_sv, iadv_cd2, iadv_thl, lconservativeibm
     use modfields,   only : um, vm, wm, thlm, qtm, svm, up, vp, wp, thlp, qtp, svp, thl0, qt0, sv0, thl0av
     use modboundary, only : halos

     integer n

     if (.not. libm) return

     ! Set internal velocities to zero
     call solid(solid_info_u, um, up, 0., ih, jh, kh)
     call solid(solid_info_v, vm, vp, 0., ih, jh, kh)
     call solid(solid_info_w, wm, wp, 0., ih, jh, kh)

     ! Scalars
     ! Solid value does not matter when using second order scheme
     ! Set interior to a constant and boundary to average of fluid neighbours
     if (ltempeq) then
        call solid(solid_info_c, thlm, thlp, sum(thl0av(kb:ke)*dzf(kb:ke))/zh(ke+1), ih, jh, kh, mask_c)
        if (iadv_thl == iadv_cd2) then
          if (lconservativeibm) then
            call advecc2nd_corr_conservative(thl0, thlp)
          else
            call advecc2nd_corr_liberal(thl0, thlp)
          end if
        end if
     end if

     if (lmoist) then
       call solid(solid_info_c, qtm, qtp, 0., ih, jh, kh, mask_c)
       if (lconservativeibm) then
         call advecc2nd_corr_conservative(qt0, qtp)
       else
         call advecc2nd_corr_liberal(qt0, qtp)
       end if
     end if

     do n=1,nsv
        call solid(solid_info_c, svm(:,:,:,n), svp(:,:,:,n), 0., ihc, jhc, khc, mask_c)
        if (iadv_sv(n) == iadv_cd2) then
          if (lconservativeibm) then
            call advecc2nd_corr_conservative(sv0(:,:,:,n), svp(:,:,:,n))
          else
            call advecc2nd_corr_liberal(sv0(:,:,:,n), svp(:,:,:,n))
          end if
        end if
     end do

   end subroutine ibmnorm


   subroutine solid(solid_info, var, rhs, val, hi, hj, hk, mask)
     use modglobal, only : ib, ie, jb, je, kb, ke, ih, jh, kh, eps1

     type(solid_info_type), intent(in) :: solid_info
     integer, intent(in) :: hi, hj, hk
     real, intent(inout) :: var(ib-hi:ie+hi,jb-hj:je+hj,kb-hk:ke+hk)
     real, intent(inout) :: rhs(ib-hi:ie+hi,jb-hj:je+hj,kb   :ke+hk)
     real, intent(in) :: val
     real, intent(in), optional :: mask(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     real :: count
     integer :: i, j, k, n

     if (present(mask) .eqv. .false.) then
        do n=1,solid_info%nsolptsrank
           !n = solid_info%solptsrank(m)
           i = solid_info%solpts_loc(n,1)
           j = solid_info%solpts_loc(n,2)
           k = solid_info%solpts_loc(n,3)
           var(i,j,k) = val
           rhs(i,j,k) = 0.
        end do

     else
        do n=1,solid_info%nsolptsrank
           !n = solid_info%solptsrank(m)
           i = solid_info%solpts_loc(n,1)
           j = solid_info%solpts_loc(n,2)
           k = solid_info%solpts_loc(n,3)
           var(i,j,k) = val
           rhs(i,j,k) = 0.
           count = 0

           ! Attempt to set zero flux BC
           if (abs(mask(i,j+1,k) - 1.) < eps1) then ! fluid neighbour
             count = count + 1
             var(i,j,k) = var(i,j,k) + var(i,j+1,k)
             rhs(i,j,k) = rhs(i,j,k) + rhs(i,j+1,k)
          end if

          if (abs(mask(i,j-1,k) - 1.) < eps1) then
             count = count + 1
             var(i,j,k) = var(i,j,k) + var(i,j-1,k)
             rhs(i,j,k) = rhs(i,j,k) + rhs(i,j-1,k)
          end if

          if (abs(mask(i,j,k+1) - 1.) < eps1) then
             count = count + 1
             var(i,j,k) = var(i,j,k) + var(i,j,k+1)
             rhs(i,j,k) = rhs(i,j,k) + rhs(i,j,k+1)
          end if

          if (abs(mask(i,j,k-1) - 1.) < eps1) then
             count = count + 1
             var(i,j,k) = var(i,j,k) + var(i,j,k-1)
             rhs(i,j,k) = rhs(i,j,k) + rhs(i,j,k-1)
          end if

          if (abs(mask(i+1,j,k) - 1.) < eps1) then
             count = count + 1
             var(i,j,k) = var(i,j,k) + var(i+1,j,k)
             rhs(i,j,k) = rhs(i,j,k) + rhs(i+1,j,k)
          end if

          if (abs(mask(i-1,j,k) - 1.) < eps1) then
             count = count + 1
             var(i,j,k) = var(i,j,k) + var(i-1,j,k)
             rhs(i,j,k) = rhs(i,j,k) + rhs(i-1,j,k)
          end if

          if (count > 0) then
             var(i,j,k) = (var(i,j,k) - val) / count
             rhs(i,j,k) = rhs(i,j,k) / count
          end if

       end do

   end if

   end subroutine solid


   ! subroutine solid_boundary(bound_info, mask, var, rhs, hi, hj, hk)
   !   use modglobal, only : eps1, ib, ie, ih, jb, je, jh, kb, ke, kh
   !   use decomp_2d, only : zstart
   !   ! uDALES 1 approach
   !   ! Not truly conservative
   !   type(bound_info_type), intent(in) :: bound_info
   !   integer, intent(in) :: hi, hj, hk
   !   real, intent(in)    :: mask(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
   !   real, intent(inout) :: var(ib-hi:ie+hi,jb-hj:je+hj,kb-hk:ke+hk)
   !   real, intent(inout) :: rhs(ib-hi:ie+hi,jb-hj:je+hj,kb   :ke+hk)
   !
   !   integer i, j, k, n, m
   !
   !   do m = 1,bound_info%nbndptsrank
   !     n = bound_info%bndptsrank(m)
   !     i = bound_info%bndpts(n,1) - zstart(1) + 1
   !     j = bound_info%bndpts(n,2) - zstart(2) + 1
   !     k = bound_info%bndpts(n,3) - zstart(3) + 1
   !
   !     if (abs(mask(i,j+1,k)) < eps1) then
   !       ! rhs(i,j+1,k) = 0.
   !       rhs(i,j+1,k) = rhs(i,j,k)
   !       var(i,j+1,k) = var(i,j,k)
   !     end if
   !
   !     if (abs(mask(i,j-1,k)) < eps1) then
   !       ! rhs(i,j-1,k) = 0.
   !       rhs(i,j-1,k) = rhs(i,j,k)
   !       var(i,j-1,k) = var(i,j,k)
   !     end if
   !
   !     if (abs(mask(i,j,k+1)) < eps1) then
   !       ! rhs(i,j,k+1) = 0.
   !       rhs(i,j,k+1) = rhs(i,j,k)
   !       var(i,j,k+1) = var(i,j,k)
   !     end if
   !
   !     if (abs(mask(i,j,k-1)) < eps1) then
   !       ! rhs(i,j,k-1) = 0.
   !       rhs(i,j,k-1) = rhs(i,j,k)
   !       var(i,j,k-1) = var(i,j,k)
   !     end if
   !
   !     if (abs(mask(i+1,j,k)) < eps1) then
   !       ! rhs(i+1,j,k) = 0.
   !       rhs(i+1,j,k) = rhs(i,j,k)
   !       var(i+1,j,k) = var(i,j,k)
   !     end if
   !
   !     if (abs(mask(i-1,j,k)) < eps1) then
   !       ! rhs(i-1,j,k) = 0.
   !       rhs(i-1,j,k) = rhs(i,j,k)
   !       var(i-1,j,k) = var(i,j,k)
   !     end if
   !
   !   end do
   !
   ! end subroutine


   subroutine advecc2nd_corr_conservative(var, rhs)
     ! Removes the advection contribution from solid velocities, which should be
     ! close to zero but are not necessarily due to pressure correction.
     ! Has a fairly drastic effect on the initial flow, but the scalar is
     ! conserved throughout the simulation.
     use modglobal,      only : eps1, ib, ie, ih, jb, je, jh, kb, ke, kh, &
                                dxi5, dyi5, dzf, dzhi, dzfi5
     use modfields,      only : u0, v0, w0
     real, intent(in)    :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     real, intent(inout) :: rhs(ib-ih:ie+ih,jb-jh:je+jh,kb   :ke+kh)
     integer :: i, j, k, n

     do n = 1,bound_info_c%nbndptsrank
      !n = bound_info_c%bndptsrank(m)
         i = bound_info_c%bndpts_loc(n,1)
         j = bound_info_c%bndpts_loc(n,2)
         k = bound_info_c%bndpts_loc(n,3)

         if ((abs(mask_u(i+1,j,k)) < eps1) .or. (abs(mask_c(i+1,j,k)) < eps1)) then
           rhs(i,j,k) = rhs(i,j,k) + u0(i+1,j,k)*(var(i+1,j,k) + var(i,j,k))*dxi5
         end if

         if ((abs(mask_u(i,j,k)) < eps1) .or. (abs(mask_c(i-1,j,k)) < eps1)) then
           rhs(i,j,k) = rhs(i,j,k) - u0(i,j,k)*(var(i-1,j,k) + var(i,j,k))*dxi5
         end if

         if ((abs(mask_v(i,j+1,k)) < eps1) .or. (abs(mask_c(i,j+1,k)) < eps1)) then
           rhs(i,j,k) = rhs(i,j,k) + v0(i,j+1,k)*(var(i,j+1,k) + var(i,j,k))*dyi5
         end if

         if ((abs(mask_v(i,j,k)) < eps1) .or. (abs(mask_c(i,j-1,k)) < eps1)) then
           rhs(i,j,k) = rhs(i,j,k) - v0(i,j,k)*(var(i,j-1,k) + var(i,j,k))*dyi5
         end if

         if ((abs(mask_w(i,j,k+1)) < eps1) .or. (abs(mask_c(i,j,k+1)) < eps1)) then
           rhs(i,j,k) = rhs(i,j,k) + w0(i,j,k+1)*(var(i,j,k+1)*dzf(k) + var(i,j,k)*dzf(k+1))*dzhi(k+1)*dzfi5(k)
         end if

         if ((abs(mask_w(i,j,k)) < eps1) .or. (abs(mask_c(i,j,k-1)) < eps1)) then
           rhs(i,j,k) = rhs(i,j,k) - w0(i,j,k)*(var(i,j,k-1)*dzf(k) + var(i,j,k)*dzf(k-1))*dzhi(k)*dzfi5(k)
         end if

     end do

   end subroutine advecc2nd_corr_conservative


   subroutine advecc2nd_corr_liberal(var, rhs)
     ! Removes the advection contribution from solid scalar points as calculated
     ! by the 2nd order scheme, and replaces it with a contribution in which the
     ! value inside the solid is equal to the value outside, thereby modelling
     ! a zero (advective) flux condition.
     ! Due to potentially nonzero solid velocities due to the pressure correction,
     ! the IBM will not be conservative.
     use modglobal,      only : eps1, ib, ie, ih, jb, je, jh, kb, ke, kh, &
                                dxi5, dyi5, dzf, dzhi, dzfi5
     use modfields,      only : u0, v0, w0
     real, intent(in)    :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     real, intent(inout) :: rhs(ib-ih:ie+ih,jb-jh:je+jh,kb   :ke+kh)
     integer :: i, j, k, n

     do n = 1,bound_info_c%nbndptsrank
      !n = bound_info_c%bndptsrank(m)
         i = bound_info_c%bndpts_loc(n,1)
         j = bound_info_c%bndpts_loc(n,2)
         k = bound_info_c%bndpts_loc(n,3)

         if (abs(mask_c(i+1,j,k)) < eps1) then ! var(i+1) is solid
           rhs(i,j,k) = rhs(i,j,k) + u0(i+1,j,k)*(var(i+1,j,k) + var(i,j,k))*dxi5 & ! negate contribution added in advection using var(i+1)
                                   - u0(i+1,j,k)*(var(i  ,j,k) + var(i,j,k))*dxi5   ! add corresponding contribution with var(i+1) = var(i)
         end if

         if (abs(mask_c(i-1,j,k)) < eps1) then ! var(i-1) is solid
           rhs(i,j,k) = rhs(i,j,k) - u0(i,j,k)*(var(i-1,j,k) + var(i,j,k))*dxi5 & ! negate contribution added in advection using var(i-1)
                                   + u0(i,j,k)*(var(i  ,j,k) + var(i,j,k))*dxi5   ! add corresponding contribution with var(i-1) = var(i)
         end if

         if (abs(mask_c(i,j+1,k)) < eps1) then ! var(j+1) is solid
           rhs(i,j,k) = rhs(i,j,k) + v0(i,j+1,k)*(var(i,j+1,k) + var(i,j,k))*dyi5 & ! negate contribution added in advection using var(j+1)
                                   - v0(i,j+1,k)*(var(i,j  ,k) + var(i,j,k))*dyi5   ! add corresponding contribution with var(j+1) = var(j)
         end if

         if (abs(mask_c(i,j-1,k)) < eps1) then ! var(j-1) is solid
           rhs(i,j,k) = rhs(i,j,k) - v0(i,j,k)*(var(i,j-1,k) + var(i,j,k))*dyi5 & ! negate contribution added in advection using var(j-1)
                                   + v0(i,j,k)*(var(i,j  ,k) + var(i,j,k))*dyi5   ! add corresponding contribution with var(j-1) = var(j)
         end if

         if (abs(mask_c(i,j,k+1)) < eps1) then ! var(k+1) is solid
           rhs(i,j,k) = rhs(i,j,k) + w0(i,j,k+1)*(var(i,j,k+1)*dzf(k) + var(i,j,k)*dzf(k+1))*dzhi(k+1)*dzfi5(k) & ! negate contribution added in advection using var(k+1)
                                   - w0(i,j,k+1)*(var(i,j,k  )*dzf(k) + var(i,j,k)*dzf(k+1))*dzhi(k+1)*dzfi5(k)   ! add corresponding contribution with var(k+1) = var(k)
         end if

         if (abs(mask_c(i,j,k-1)) < eps1) then ! var(k-1) is solid
           rhs(i,j,k) = rhs(i,j,k) - w0(i,j,k)*(var(i,j,k-1)*dzf(k) + var(i,j,k)*dzf(k-1))*dzhi(k)*dzfi5(k) & ! negate contribution added in advection using var(k-1)
                                   + w0(i,j,k)*(var(i,j,k  )*dzf(k) + var(i,j,k)*dzf(k-1))*dzhi(k)*dzfi5(k)   ! add corresponding contribution with var(k-1) = var(k)
         end if

     end do
   end subroutine advecc2nd_corr_liberal


   subroutine diffu_corr
     ! Negate subgrid rhs contributions from solid points (added by diffu in modsubgrid)
     use modglobal,      only : eps1, &
                                dy2i, dzf, dzfi, dzhi, dzhiq
     use modfields,      only : u0, up
     use modsubgriddata, only : ekm
     real :: empo, emmo, emop, emom
     integer :: i, j, k, n

     do n = 1,bound_info_u%nbndptsrank
      !n = bound_info_u%bndptsrank(m)
         i = bound_info_u%bndpts_loc(n,1)
         j = bound_info_u%bndpts_loc(n,2)
         k = bound_info_u%bndpts_loc(n,3)

         if (abs(mask_u(i,j+1,k)) < eps1) then
           empo = 0.25 * ((ekm(i,j,k) + ekm(i,j+1,k)) + (ekm(i-1,j,k) + ekm(i-1,j+1,k)))
           up(i,j,k) = up(i,j,k) - empo * (u0(i,j+1,k) - u0(i,j,k))*dy2i
         end if

         if (abs(mask_u(i,j-1,k)) < eps1) then
           emmo = 0.25 * ((ekm(i,j,k) + ekm(i,j-1,k)) + (ekm(i-1,j-1,k) + ekm(i-1,j,k)))
           up(i,j,k) = up(i,j,k) + emmo * (u0(i,j,k) - u0(i,j-1,k))*dy2i
         end if

         if (abs(mask_u(i,j,k+1)) < eps1) then
           emop = (dzf(k+1) * ( ekm(i,j,k)   + ekm(i-1,j,k  ))  + &
                   dzf(k)   * ( ekm(i,j,k+1) + ekm(i-1,j,k+1))) * dzhiq(k+1)
           up(i,j,k) = up(i,j,k) - emop * (u0(i,j,k+1) - u0(i,j,k))*dzhi(k+1)*dzfi(k)
         end if

         if (abs(mask_u(i,j,k-1)) < eps1) then
           emom = (dzf(k-1) * (ekm(i,j,k  ) + ekm(i-1,j,k  ))  + &
                   dzf(k)   * (ekm(i,j,k-1) + ekm(i-1,j,k-1))) * dzhiq(k)
           up(i,j,k) = up(i,j,k) + emom * (u0(i,j,k) - u0(i,j,k-1))*dzhi(k)*dzfi(k)
         end if

     end do


   end subroutine diffu_corr


   subroutine diffv_corr
     ! Negate subgrid rhs contributions from solid points (added by diffv in modsubgrid)
     use modglobal,      only : eps1, &
                                dx2i, dzf, dzfi, dzhi, dzhiq
     use modfields,      only : v0, vp
     use modsubgriddata, only : ekm
     real :: epmo, emmo, eomp, eomm
     integer :: i, j, k, n

     do n = 1,bound_info_v%nbndptsrank
      !n = bound_info_v%bndptsrank(m)
         i = bound_info_v%bndpts_loc(n,1)
         j = bound_info_v%bndpts_loc(n,2)
         k = bound_info_v%bndpts_loc(n,3)

         if (abs(mask_v(i+1,j,k)) < eps1) then
           epmo = 0.25 * (ekm(i,j,k) + ekm(i,j-1,k) + ekm(i+1,j-1,k) + ekm(i+1,j,k))
           vp(i,j,k) = vp(i,j,k) - epmo * (v0(i+1,j,k) - v0(i,j,k))*dx2i
         end if

         if (abs(mask_v(i-1,j,k)) < eps1) then
           emmo = 0.25 * (ekm(i,j,k) + ekm(i,j-1,k) + ekm(i-1,j-1,k) + ekm(i-1,j,k))
           vp(i,j,k) = vp(i,j,k) + emmo * (v0(i,j,k) - v0(i-1,j,k))*dx2i
         end if

         if (abs(mask_v(i,j,k+1)) < eps1) then
           eomp = ( dzf(k+1) * ( ekm(i,j,k)   + ekm(i,j-1,k)  )  + &
                    dzf(k  ) * ( ekm(i,j,k+1) + ekm(i,j-1,k+1))) * dzhiq(k+1)
           vp(i,j,k) = vp(i,j,k) - eomp * (v0(i,j,k+1) - v0(i,j,k))*dzhi(k+1)*dzfi(k)
         end if

         if (abs(mask_v(i,j,k-1)) < eps1) then
           eomm = ( dzf(k-1) * ( ekm(i,j,k  )  + ekm(i,j-1,k)   ) + &
                    dzf(k)   * ( ekm(i,j,k-1)  + ekm(i,j-1,k-1))) * dzhiq(k)
           vp(i,j,k) = vp(i,j,k) + eomm * (v0(i,j,k) - v0(i,j,k-1))*dzhi(k)*dzfi(k)
         end if

     end do

   end subroutine diffv_corr


   subroutine diffw_corr
     ! Negate subgrid rhs contributions from solid points (added by diffw in modsubgrid)
     use modglobal,      only : eps1, &
                                dx2i, dy2i, dzf, dzhiq
     use modfields,      only : w0, wp
     use modsubgriddata, only : ekm
     real :: epom, emom, eopm, eomm
     integer :: i, j, k, n

     do n = 1,bound_info_w%nbndptsrank
      !n = bound_info_w%bndptsrank(m)
         i = bound_info_w%bndpts_loc(n,1)
         j = bound_info_w%bndpts_loc(n,2)
         k = bound_info_w%bndpts_loc(n,3)

         ! Account for solid w points
         if (abs(mask_w(i+1,j,k)) < eps1) then
           epom = ( dzf(k-1) * ( ekm(i,j,k  ) + ekm(i+1,j,k  ))    + &
                    dzf(k  ) * ( ekm(i,j,k-1) + ekm(i+1,j,k-1))) * dzhiq(k)
           wp(i,j,k) = wp(i,j,k) - epom * (w0(i+1,j,k) - w0(i,j,k))*dx2i
         end if

         if (abs(mask_w(i-1,j,k)) < eps1) then
           emom = ( dzf(k-1) * ( ekm(i,j,k  ) + ekm(i-1,j,k  ))  + &
                    dzf(k  ) * ( ekm(i,j,k-1) + ekm(i-1,j,k-1))) * dzhiq(k)
           wp(i,j,k) = wp(i,j,k) + emom * (w0(i,j,k) - w0(i-1,j,k))*dx2i
         end if

         if (abs(mask_w(i,j+1,k)) < eps1) then
           eopm = ( dzf(k-1) * ( ekm(i,j,k  ) + ekm(i,j+1,k  ))  + &
                    dzf(k  ) * ( ekm(i,j,k-1) + ekm(i,j+1,k-1))) * dzhiq(k)
           wp(i,j,k) = wp(i,j,k) - eopm * (w0(i,j+1,k) - w0(i,j,k))*dy2i
         end if

         if (abs(mask_w(i,j-1,k)) < eps1) then
           eomm = ( dzf(k-1) * ( ekm(i,j,k  ) + ekm(i,j-1,k  ))  + &
                    dzf(k  ) * ( ekm(i,j,k-1) + ekm(i,j-1,k-1))) * dzhiq(k)
           wp(i,j,k) = wp(i,j,k) + eomm * (w0(i,j,k) - w0(i,j-1,k))*dy2i
         end if

     end do

   end subroutine diffw_corr


   subroutine diffc_corr(var, rhs, hi, hj, hk)
     ! Negate subgrid rhs contributions from solid points (added by diffc in modsubgrid)
     use modglobal,      only : eps1, ib, ie, jb, je, kb, ke, &
                                dx2i, dy2i, dzf, dzh2i, dzfi
     use modsubgriddata, only : ekh
     integer, intent(in) :: hi, hj, hk
     real, intent(in)    :: var(ib-hi:ie+hi,jb-hj:je+hj,kb-hk:ke+hk)
     real, intent(inout) :: rhs(ib-hi:ie+hi,jb-hj:je+hj,kb   :ke+hk)
     integer :: i, j, k, n

     do n = 1,bound_info_c%nbndptsrank
      !n = bound_info_c%bndptsrank(m)
         i = bound_info_c%bndpts_loc(n,1)
         j = bound_info_c%bndpts_loc(n,2)
         k = bound_info_c%bndpts_loc(n,3)

         if (abs(mask_c(i+1,j,k)) < eps1) then
           rhs(i,j,k) = rhs(i,j,k) - 0.5 * (ekh(i+1,j,k) + ekh(i,j,k)) * (var(i+1,j,k) - var(i,j,k))*dx2i
         end if

         if (abs(mask_c(i-1,j,k)) < eps1) then
           rhs(i,j,k) = rhs(i,j,k) + 0.5 * (ekh(i,j,k) + ekh(i-1,j,k)) * (var(i,j,k) - var(i-1,j,k))*dx2i
         end if

         if (abs(mask_c(i,j+1,k)) < eps1) then
           rhs(i,j,k) = rhs(i,j,k) - 0.5 * (ekh(i,j+1,k) + ekh(i,j,k)) * (var(i,j+1,k) - var(i,j,k))*dy2i
         end if

         if (abs(mask_c(i,j-1,k)) < eps1) then
           rhs(i,j,k) = rhs(i,j,k) + 0.5 * (ekh(i,j,k) + ekh(i,j-1,k)) * (var(i,j,k) - var(i,j-1,k))*dy2i
         end if

         if (abs(mask_c(i,j,k+1)) < eps1) then
           rhs(i,j,k) = rhs(i,j,k) - 0.5 * (dzf(k+1)*ekh(i,j,k) + dzf(k)*ekh(i,j,k+1)) &
                                         * (var(i,j,k+1) - var(i,j,k))*dzh2i(k+1)*dzfi(k)
         end if

         if (abs(mask_c(i,j,k-1)) < eps1) then
           rhs(i,j,k) = rhs(i,j,k) + 0.5 * (dzf(k-1)*ekh(i,j,k) + dzf(k)*ekh(i,j,k-1)) &
                                         * (var(i,j,k) - var(i,j,k-1))*dzh2i(k)*dzfi(k)
         end if

     end do

   end subroutine diffc_corr


   subroutine ibmwallfun
     use modglobal, only : libm, iwallmom, xhat, yhat, zhat, ltempeq, lmoist, &
                           ih, ihc, jh, jhc, kh, khc, nsv, totheatflux, totqflux, nfcts, rk3step, timee, lwritefac, dt, dtfac, tfac, tnextfac
     use modfields, only : thl0, qt0, sv0, up, vp, wp, thlp, qtp, svp
     use modmpi, only : myid
     use modstat_nc, only : writestat_nc, writestat_1D_nc, writestat_2D_nc

     integer n

      if (.not. libm) return

      ! The former whole-field snapshot/diff bookkeeping (rhs = up; wallfun;
      ! tau_x += up - rhs: ~16 full-grid sweeps + a heap allocation per substep)
      ! is gone: the wall functions now accumulate their stress/flux deltas
      ! directly into tau_x/tau_y/tau_z/thl_flux at the facet sections they
      ! modify, gated on lfielddump (the only consumer; see #330).
      if (iwallmom > 1) then
        call wallfunmom(xhat, up, bound_info_u)
        call wallfunmom(yhat, vp, bound_info_v)
        call wallfunmom(zhat, wp, bound_info_w)

        ! mom_flux_sum = sum(tau_x(ib:ie,jb:je,kb+1:ke) + tau_y(ib:ie,jb:je,kb+1:ke) + tau_z(ib:ie,jb:je,kb+1:ke))
        ! call MPI_ALLREDUCE(mom_flux_sum, mom_flux_tot, 1, MY_REAL, MPI_SUM, comm3d, mpierr)
        ! if (myid == 0) then
        !    if (rk3step == 3) then
        !         inquire(file="mom_flux.txt", exist=mom_flux_file_exists)
        !         if (mom_flux_file_exists) then
        !           open(12, file="mom_flux.txt", status="old", position="append", action="write")
        !         else
        !           open(12, file="mom_flux.txt", status="new", action="write")
        !         end if
        !         write(12, *) timee, -mom_flux_tot
        !         close(12)
        !    end if
        ! end if
      end if

      call diffu_corr
      call diffv_corr
      call diffw_corr

      if (ltempeq .or. lmoist .or. lwritefac) then
        totheatflux = 0 ! Reset total heat flux to zero so we only account for that in this step.
        totqflux = 0
        call wallfunheat
        if (ltempeq) call diffc_corr(thl0, thlp, ih, jh, kh)
        if (lmoist)  call diffc_corr(qt0, qtp, ih, jh, kh)

        ! thl_flux_sum = sum(thl_flux(ib:ie,jb:je,kb+1:ke))
        ! call MPI_ALLREDUCE(thl_flux_sum, thl_flux_tot, 1, MY_REAL, MPI_SUM, comm3d, mpierr)
        ! if (myid == 0) then
        !    if (rk3step == 3) then
        !         inquire(file="thl_flux.txt", exist=thl_flux_file_exists)
        !         if (thl_flux_file_exists) then
        !           open(12, file="thl_flux.txt", status="old", position="append", action="write")
        !         else
        !           open(12, file="thl_flux.txt", status="new", action="write")
        !         end if
        !         write(12, *) timee, thl_flux_tot
        !         close(12)
        !    end if
        ! end if
      end if

      do n = 1,nsv
        call diffc_corr(sv0(:,:,:,n), svp(:,:,:,n), ihc, jhc, khc)
      end do

      if (lwritefac .and. rk3step==3) then
        if (myid == 0) then
            fac_tau_x_av = fac_tau_x_av + dt*fac_tau_x
            fac_tau_y_av = fac_tau_y_av + dt*fac_tau_y
            fac_tau_z_av = fac_tau_z_av + dt*fac_tau_z
            fac_pres_av = fac_pres_av + dt*fac_pres
            fac_pres2_av = fac_pres2_av + dt*fac_pres2
            fac_htc_av = fac_htc_av + dt*fac_htc
            fac_cth_av = fac_cth_av + dt*fac_cth

            if (timee >= tnextfac) then
               tfac = timee - tfac
               allocate(varsfac(nfcts,nstatfac))
               varsfac(:,1) = fac_tau_x_av(1:nfcts)/tfac
               varsfac(:,2) = fac_tau_y_av(1:nfcts)/tfac
               varsfac(:,3) = fac_tau_z_av(1:nfcts)/tfac
               varsfac(:,4) = fac_pres_av(1:nfcts)/tfac
               varsfac(:,5) = fac_htc_av(1:nfcts)/tfac
               varsfac(:,6) = fac_cth_av(1:nfcts)/tfac
               varsfac(:,7) = fac_pres2_av(1:nfcts)/tfac - (fac_pres_av(1:nfcts)/tfac)**2
               call writestat_nc(ncidfac,1,tncstatfac,(/timee/),nrecfac,.true.)
               call writestat_1D_nc(ncidfac,nstatfac,ncstatfac,varsfac,nrecfac,nfcts)
               deallocate(varsfac)

               tfac = timee
               if (dtfac > 0.) then
                  do while (tnextfac <= timee)
                     tnextfac = tnextfac + dtfac
                  end do
               end if

               fac_tau_x_av = 0.
               fac_tau_y_av = 0.
               fac_tau_z_av = 0.
               fac_pres_av = 0.
               fac_pres2_av= 0.
               fac_htc_av = 0.
               fac_cth_av = 0.
            end if
        end if !myid
      end if
   end subroutine ibmwallfun


   !> iwallmom = 4 with iwalltemp = 2: Monin-Obukhov update of one facet section with the facet
   !> temperature facT(fac,1) as the surface temperature, the DALES dev 075ac4e isurf = 2 sequence
   !> (modsurface:mo_presc_tskin_update), and its fluxes as DALES calc_surface_flux (upward positive):
   !>   w'thl' = Cs U (Tfacet - Tair),   U = max(|U|, 0.1), 1/ra = Cs U
   !>   w'qt'  = -bcqfz (iwallmoist = 1) or -moist_flux(resa = 1/(Cs U)) (iwallmoist = 2), on facets
   !>            with lGR = 1 when lmoist; 0 otherwise.
   !> qskin of the Richardson number: on moisture-exchanging facets the value diagnosed from the
   !> previous moisture flux, qskin = qt + w'qt'/(Cs U) (bounded as DALES calc_surface_scalars; DALES
   !> isurf 2 likewise uses the qskin of its previous qtsurf call), on the others the air qt (no flux).
   !> Tair, qtair, horv and dist are the air state at the section reference point and its distance.
   !> First visit (mo_obl = 0): the DALES cold start, L = -0.1 and qskin = qtair, then one update;
   !> lextra adds the regular update of this call (as wallfunmom does for iwalltemp = 1).
   subroutine mo_section_tskin(bound_info, sec, fac, Tair, qtair, horv, dist, lextra)
     use modglobal,  only : lmoist, iwallmoist, ustin
     use initfac,    only : facT, facz0, facz0h, faclGR, facwater, facqsat, fachurel, facf
     use modsurface, only : mo_presc_tskin_update, dqskin_max
     type(bound_info_type), intent(inout) :: bound_info
     integer, intent(in) :: sec, fac
     real,    intent(in) :: Tair, qtair, horv, dist
     logical, intent(in) :: lextra
     logical :: lqfac

     lqfac = lmoist .and. (faclGR(fac) .or. facwater(fac))
     if (bound_info%mo_obl(sec) == 0.) then
       bound_info%mo_obl(sec)   = -0.1
       bound_info%mo_qskin(sec) = qtair
       call section_update
       if (lextra) call section_update
     else
       call section_update
     end if

   contains

     subroutine section_update
       real :: tskin, qskin, ustar, cs, csu, wthl_up, wqt_up
       tskin = facT(fac,1)
       qskin = qtair
       if (lqfac) qskin = bound_info%mo_qskin(sec)
       call mo_presc_tskin_update(Tair, qtair, horv, dist, facz0(fac), facz0h(fac), tskin, qskin, ustin, &
                                  bound_info%mo_obl(sec), ustar, cs, csu)
       wthl_up = csu * (tskin - Tair)
       wqt_up  = 0.
       if (lqfac) then
         if (iwallmoist == 2) then
           if (facwater(fac)) then
             ! open water: saturated surface, aerodynamic resistance only (as in wallfunheat)
             wqt_up = -moist_flux(0., 1./csu, qtair, facqsat(fac), 1., 0., 0.)
           else
             wqt_up = -moist_flux(cveg_gr, 1./csu, qtair, facqsat(fac), fachurel(fac), facf(fac,4), facf(fac,5))
           end if
         else
           wqt_up = -mo_presc_qflux(fac)
         end if
         qskin = min(max(wqt_up / csu, -dqskin_max), dqskin_max) + qtair
       end if
       bound_info%mo_tskin(sec) = tskin
       bound_info%mo_qskin(sec) = qskin
       bound_info%mo_ustar(sec) = ustar
       bound_info%mo_cs(sec)    = cs
       bound_info%mo_csu(sec)   = csu
       bound_info%mo_wthl(sec)  = wthl_up
       bound_info%mo_wqt(sec)   = wqt_up
     end subroutine section_update
   end subroutine mo_section_tskin


   !> iwallmom = 4: Monin-Obukhov state of the cells above horizontal Monin-Obukhov facets
   !> (initibm_mocells) and their surface-layer gradients, the DALES dev 075ac4e first level:
   !> per c-grid section the per-column surface of lmostlocal (mo_local_update) on the cell-centre
   !> thl, qt and horizontal wind, with the section distance as z1, then calc_surface_gradients
   !>   du/dz = u* phim(z1/L) / (kappa z1) * uc/|U|,  dthl/dz = -w'thl' / u* phih(z1/L) / (kappa z1)
   !> (uc the cell-centre component, |U| floored at 0.1 m/s, fluxes upward-positive), area-averaged
   !> over the sections of a cell. Used by modsubgrid:sources (one-equation TKE sources) and
   !> modthermodynamics:calthv (dthvdz). Called before subgrid, as DALES calls its surface before
   !> subgrid, and once at a cold start before the start-up thermodynamics (DALES readinitfiles).
   !> lstart: the start-up call. A section's first visit is the DALES cold start (tskin = thl,
   !> qskin = qt, L = -0.1, one surface call); outside the start-up call (warm start) it is followed
   !> by the regular call, as in wallfunmom.
   !> iwalltemp = 1: prescribed facet fluxes (mo_local_update, DALES isurf 3/4). iwalltemp = 2: the
   !> facet temperature (mo_section_tskin, DALES isurf 2); wallfunheat then applies the fluxes of
   !> this state on these sections (lmocsec), so the heat flux and the gradients come from one update.
   subroutine mo_cells_update(lstart)
     use modglobal,  only : lmoist, ustin, fkar, iwalltemp
     use modfields,  only : u0, v0, thl0, qt0
     use initfac,    only : facz0, facz0h, faclGR
     use modsurface, only : mo_local_update, phim, phih, min_horv
     logical, intent(in) :: lstart
     integer :: m, sec, fac, c, i, j, k
     real :: upcu, vpcv, horv, horvf, dist, wthl_up, wqt_up, ustar, a, scaling

     if (nmocells == 0) return
     mocell_dudz = 0.; mocell_dvdz = 0.; mocell_dthldz = 0.; mocell_dqtdz = 0.
     do m = 1, nmosecs_c
       sec = mosec_c(m)
       c   = mosec_cell(m)
       fac = bound_info_c%secfacids_loc(sec)
       i = mocell_ijk(c,1); j = mocell_ijk(c,2); k = mocell_ijk(c,3)
       dist = bound_info_c%bnddst_loc(sec)
       upcu = 0.5 * (u0(i,j,k) + u0(i+1,j,k))
       vpcv = 0.5 * (v0(i,j,k) + v0(i,j+1,k))
       horv = sqrt(upcu**2 + vpcv**2)
       if (iwalltemp == 2) then
         ! facet temperature: DALES isurf 2; fluxes from the Monin-Obukhov state
         call mo_section_tskin(bound_info_c, sec, fac, thl0(i,j,k), qt0(i,j,k), horv, dist, .not. lstart)
         ustar   = bound_info_c%mo_ustar(sec)
         wthl_up = bound_info_c%mo_wthl(sec)
         wqt_up  = bound_info_c%mo_wqt(sec)
       else
         ! prescribed facet fluxes, positive into the surface (as in wallfunmom)
         wthl_up = -mo_presc_hflux(fac)
         wqt_up  = -mo_presc_qflux(fac)
         if (bound_info_c%mo_obl(sec) == 0.) then
           bound_info_c%mo_tskin(sec) = thl0(i,j,k)
           bound_info_c%mo_qskin(sec) = qt0(i,j,k)
           bound_info_c%mo_obl(sec)   = -0.1
           call cell_surface
           if (.not. lstart) call cell_surface   ! warm start: the regular call of this substep
         else
           call cell_surface
         end if
       end if
       horvf = max(horv, min_horv)
       scaling = 1. / (fkar * dist)
       a = bound_info_c%secareas_loc(sec)
       mocell_dudz(c)   = mocell_dudz(c)   + a * ustar * phim(dist / bound_info_c%mo_obl(sec)) * scaling * upcu / horvf
       mocell_dvdz(c)   = mocell_dvdz(c)   + a * ustar * phim(dist / bound_info_c%mo_obl(sec)) * scaling * vpcv / horvf
       mocell_dthldz(c) = mocell_dthldz(c) - a * wthl_up / ustar * phih(dist / bound_info_c%mo_obl(sec)) * scaling
       mocell_dqtdz(c)  = mocell_dqtdz(c)  - a * wqt_up  / ustar * phih(dist / bound_info_c%mo_obl(sec)) * scaling
     end do
     mocell_dudz   = mocell_dudz   / mocell_wsum
     mocell_dvdz   = mocell_dvdz   / mocell_wsum
     mocell_dthldz = mocell_dthldz / mocell_wsum
     mocell_dqtdz  = mocell_dqtdz  / mocell_wsum

   contains

     subroutine cell_surface
       call mo_local_update(thl0(i,j,k), qt0(i,j,k), horv, dist, facz0(fac), facz0h(fac), wthl_up, wqt_up, &
                            ustin, bound_info_c%mo_obl(sec), bound_info_c%mo_tskin(sec), &
                            bound_info_c%mo_qskin(sec), ustar)
       bound_info_c%mo_ustar(sec) = ustar
     end subroutine cell_surface
   end subroutine mo_cells_update


   subroutine wallfunmom(dir, rhs, bound_info)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, xf, yf, zf, xh, yh, zh, &
                           dx, dy, dzf, dzh, iwallmom, xhat, yhat, zhat, vec0, nfcts, lwritefac, rk3step, &
                           lfielddump, iwallmom_mo, lmoist, ustin, iwalltemp
     use modfields, only : u0, v0, w0, thl0, qt0, tau_x, tau_y, tau_z
     use initfac,   only : facT, facz0, facz0h, facnorm, faca, faclGR
     use modsurface, only : mo_local_update
     use decomp_2d, only : zstart
     use modmpi,    only : comm3d, mpi_sum, mpierr, my_real

     real, intent(in)    :: dir(3)
     real, intent(inout) :: rhs(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
     type(bound_info_type) :: bound_info

     integer i, j, k, sec, fac
     real dist, stress, stress_dir, area, vol, momvol, Tair, qtair, &
          utan, ctm, a, a_is, a_xn, a_yn, a_zn, stress_ix, stress_iy, stress_iz, xrec, yrec, zrec, &
          wthl_up, wqt_up, ustar
     real, dimension(3) :: uvec, norm, strm, span, stressvec
     logical :: valid, lwgrid, lmosec, lstab
     real    :: z0guard
     real, dimension(:,:,:), pointer :: tau
     real, dimension(1:nfcts) :: fac_tau_loc, fac_tau
     !real, dimension(:), allocatable :: fac_tau, fac_pres

     procedure(interp_velocity), pointer :: interp_velocity_ptr => null()
     procedure(interp_temperature), pointer :: interp_temperature_ptr => null()
     procedure(interp_scalar), pointer :: interp_scalar_ptr => null()

     select case(alignment(dir))
     case(1)
       interp_velocity_ptr => interp_velocity_u
       interp_temperature_ptr => interp_temperature_u
       interp_scalar_ptr => interp_scalar_u
       tau => tau_x
     case(2)
       interp_velocity_ptr => interp_velocity_v
       interp_temperature_ptr => interp_temperature_v
       interp_scalar_ptr => interp_scalar_v
       tau => tau_y
     case(3)
       interp_velocity_ptr => interp_velocity_w
       interp_temperature_ptr => interp_temperature_w
       interp_scalar_ptr => interp_scalar_w
       tau => tau_z
     end select

     ! w lives on zh(k), so its control volume is dzh(k) thick; u and v live on zf(k) (dzf(k)).
     lwgrid = (alignment(dir) == 3)
     ! the stability-corrected wall function (wfuno): iwallmom = 2, and the facets of iwallmom = 4
     ! steeper than mo_maxslope when the facet temperature is known (iwalltemp = 2); with
     ! iwalltemp = 1 those stay neutral, as master turns iwallmom = 2 into 3 there (modstartup)
     lstab = (iwallmom == 2) .or. ((iwallmom == iwallmom_mo) .and. (iwalltemp == 2))

     fac_tau_loc = 0.

     do sec = 1,bound_info%nfctsecsrank
       !sec = bound_info%fctsecsrank(m) ! index of section
       !n = bound_info%secbndptids(sec) ! index of boundary point
       area = bound_info%secareas_loc(sec) ! area of section
       fac = bound_info%secfacids_loc(sec) ! index of facet
       norm = facnorm(fac,:) ! facet normal

       if (bound_info%lskipsec_loc(sec)) cycle
       !if (facz0(fac) < eps1) cycle
       lmosec = .false.
       if (iwallmom == iwallmom_mo) lmosec = lfacmo(fac)

       ! i = bound_info%bndpts(n,1) - zstart(1) + 1
       ! j = bound_info%bndpts(n,2) - zstart(2) + 1
       ! k = bound_info%bndpts(n,3) - zstart(3) + 1
       i = bound_info%secbndpts_loc(sec,1) - zstart(1) + 1 ! should be on this rank!
       j = bound_info%secbndpts_loc(sec,2) - zstart(2) + 1 ! should be on this rank!
       k = bound_info%secbndpts_loc(sec,3) - zstart(3) + 1 ! should be on this rank!

       if ((i < ib) .or. (i > ie) .or. (j < jb) .or. (j > je)) then
          write(*,*) "problem in wallfunmom", alignment(dir),  bound_info%secbndpts_loc(sec,1), bound_info%secbndpts_loc(sec,2)
          stop 1
       end if

       if (bound_info%lcomprec_loc(sec) .or. lnorec) then
         uvec = interp_velocity_ptr(i, j, k)
         if (lstab .or. lmosec) Tair  = interp_temperature_ptr(i, j, k)
         if (lmosec)            qtair = interp_scalar_ptr(qt0, i, j, k)
         dist = bound_info%bnddst_loc(sec)
       else
         xrec = bound_info%recpts_loc(sec,1)
         yrec = bound_info%recpts_loc(sec,2)
         zrec = bound_info%recpts_loc(sec,3)
         uvec(1) = trilinear_interp_var(u0, bound_info%recids_u_loc(sec,:), xh, yf, zf, xrec, yrec, zrec)
         uvec(2) = trilinear_interp_var(v0, bound_info%recids_v_loc(sec,:), xf, yh, zf, xrec, yrec, zrec)
         uvec(3) = trilinear_interp_var(w0, bound_info%recids_w_loc(sec,:), xf, yf, zh, xrec, yrec, zrec)
         if (lstab .or. lmosec) Tair  = trilinear_interp_var(thl0, bound_info%recids_c_loc(sec,:), xf, yf, zf, xrec, yrec, zrec)
         if (lmosec) qtair = trilinear_interp_var(qt0, bound_info%recids_c_loc(sec,:), xf, yf, zf, xrec, yrec, zrec)
         dist = bound_info%bnddst_loc(sec) + norm2((/xrec - xf(bound_info%secbndpts_loc(sec,1)), &
                                                     yrec - yf(bound_info%secbndpts_loc(sec,2)), &
                                                     zrec - zf(bound_info%secbndpts_loc(sec,3))/))
       end if

       ! Monin-Obukhov sections also divide by log(dist/z0h), so z0h enters the same guard
       z0guard = facz0(fac)
       if (lmosec) z0guard = max(facz0(fac), facz0h(fac))
       if (log(dist/z0guard) <= 1.) then
          cycle ! ideally would set a value for dist that gives a resonable (large) flux
          !dist = facz0(fac)+facz0h(fac)
       end if

       if (is_equal(uvec, vec0)) cycle

       call local_coords(uvec, norm, span, strm, valid)
       if (.not. valid) cycle

       utan = dot_product(uvec, strm)
       !utan = max(0.01, utan) ! uDALES 1

       if (lmosec .and. (iwalltemp == 2)) then
         ! iwallmom = 4, iwalltemp = 2: local Monin-Obukhov from the facet temperature (DALES isurf 2;
         ! lmostlocal), stress u*^2. The fluxes of this state are not applied here (wallfunheat does
         ! that on the c-grid sections); first visit: the cold start and one extra update, as below.
         call mo_section_tskin(bound_info, sec, fac, Tair, qtair, utan, dist, .true.)
         stress = bound_info%mo_ustar(sec)**2
       elseif (lmosec) then
         ! iwallmom = 4: local Monin-Obukhov (DALES isurf 4, or 3 with ustin; lmostlocal), stress u*^2,
         ! from the prescribed facet fluxes (positive into the surface, so negated to upward-positive)
         wthl_up = -mo_presc_hflux(fac)
         wqt_up  = -mo_presc_qflux(fac)
         if (bound_info%mo_obl(sec) == 0.) then
           ! first visit: the DALES cold start (modstartup readinitfiles, isurf 3/4): surface values
           ! from the first level, L = -0.1, and one surface call before the first time step
           bound_info%mo_tskin(sec) = Tair
           bound_info%mo_qskin(sec) = qtair
           bound_info%mo_obl(sec)   = -0.1
           call mo_local_update(Tair, qtair, utan, dist, facz0(fac), facz0h(fac), wthl_up, wqt_up, ustin, &
                                bound_info%mo_obl(sec), bound_info%mo_tskin(sec), bound_info%mo_qskin(sec), ustar)
         end if
         call mo_local_update(Tair, qtair, utan, dist, facz0(fac), facz0h(fac), wthl_up, wqt_up, ustin, &
                              bound_info%mo_obl(sec), bound_info%mo_tskin(sec), bound_info%mo_qskin(sec), ustar)
         bound_info%mo_ustar(sec) = ustar
         stress = ustar**2
       else
         ! calcualate momentum transfer coefficient
         ! make into interface somehow? because iwallmom doesn't change in the loop
         if (lstab) then ! stability included: iwallmom = 2, and the steep facets of iwallmom = 4 with iwalltemp = 2
           ctm = mom_transfer_coef_stability(utan, dist, facz0(fac), facz0h(fac), Tair, facT(fac,1))
         else ! neutral: iwallmom = 3, and the steep facets of iwallmom = 4 with iwalltemp = 1
           ctm = mom_transfer_coef_neutral(dist, facz0(fac))
         end if

         stress = ctm * utan**2
       end if

       if (bound_info%lcomprec_loc(sec)) then
         a = dot_product(dir, strm)
         stress_dir = a * stress
       else
         ! Rotation from local (strm,span,norm) to global (xhat,yhat,zhat) basis
         ! \tau'_ij = a_ip a_jq \tau_pq
         ! \tau_pq in local coordinates is something like \tau \delta_13, because we only have \tau_{strm,norm})
         a_is = dot_product(dir, strm)
         a_xn = dot_product(xhat, norm)
         a_yn = dot_product(yhat, norm)
         a_zn = dot_product(zhat, norm)

         stress_ix = a_is * a_xn * stress
         stress_iy = a_is * a_yn * stress
         stress_iz = a_is * a_zn * stress

         stressvec(1) = stress_ix
         stressvec(2) = stress_iy
         stressvec(3) = stress_iz
         stress_dir = norm2(stressvec)
       end if

       stress_dir = sign(stress_dir, dot_product(uvec, dir))

       if (lwgrid) then
         vol = dx*dy*dzh(k)
       else
         vol = dx*dy*dzf(k)
       end if
       momvol = stress_dir * area / vol
       rhs(i,j,k) = rhs(i,j,k) - momvol
       if (lfielddump) tau(i,j,k) = tau(i,j,k) - momvol ! stress delta for fielddump (see #330)
       fac_tau_loc(fac) = fac_tau_loc(fac) + stress_dir * area ! output stresses on facets
     end do

     if (lwritefac .and. rk3step==3) then
        fac_tau_loc(1:nfcts) = fac_tau_loc(1:nfcts) / faca(1:nfcts)
        call MPI_ALLREDUCE(fac_tau_loc(1:nfcts), fac_tau(1:nfcts), nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)

        select case(alignment(dir))
        case(1)
           fac_tau_x = fac_tau
        case(2)
           fac_tau_y = fac_tau
        case(3)
           fac_tau_z = fac_tau
        end select
     end if

     ! Do time-averaging like in modEB

   end subroutine wallfunmom


   subroutine wallfunheat
     use modglobal, only : ib, ie, jb, je, xf, yf, zf, xh, yh, zh, dx, dy, dzf, &
                           xhat, yhat, zhat, vec0, ltempeq, lmoist, iwalltemp, iwallmoist, lEB, lwritefac, nfcts, rk3step, totheatflux, totqflux, &
                           lfielddump, iwallmom, iwallmom_mo
     use modfields, only : u0, v0, w0, thl0, thlp, qt0, qtp, pres0, thl_flux
     use initfac,   only : facT, facz0, facz0h, facnorm, facfluxh, facfluxq, facfluxset, fachf, facef, facqsat, fachurel, facf, faclGR, facwater, faca
     use modmpi,    only : comm3d, mpi_sum, mpierr, my_real
     use modibmdata, only : bctfxm, bctfxp, bctfym, bctfyp, bctfz
     use modsurface, only : min_horv
     use decomp_2d, only : zstart

     integer i, j, k, sec, fac
     real :: dist, hflux, qflux, area, Tair, utan, cth, htc, cveg, hurel, qtair, qwall, resa, resc, ress, xrec, yrec, zrec
     real, dimension(3) :: uvec, norm, span, strm
     real, dimension(1:nfcts) :: fac_htc_loc, fac_cth_loc, fac_pres_loc, fac_pres2_loc
     logical :: valid, lmofac
     real    :: z0guard

     fac_htc_loc = 0.
     fac_cth_loc = 0.
     fac_pres_loc = 0.
     fac_pres2_loc = 0.
     mo_flux_loc = 0.

     do sec = 1,bound_info_c%nfctsecsrank
       ! sec = bound_info_c%fctsecsrank(m) ! index of section
       !n =   bound_info_c%secbndptids(sec) ! index of boundary point
       fac = bound_info_c%secfacids_loc(sec) ! index of facet
       area = bound_info_c%secareas_loc(sec) ! area
       norm = facnorm(fac,:)

       ! i = bound_info_c%bndpts(n,1) - zstart(1) + 1 ! should be on this rank!
       ! j = bound_info_c%bndpts(n,2) - zstart(2) + 1 ! should be on this rank!
       ! k = bound_info_c%bndpts(n,3) - zstart(3) + 1 ! should be on this rank!
       i = bound_info_c%secbndpts_loc(sec,1) - zstart(1) + 1 ! should be on this rank!
       j = bound_info_c%secbndpts_loc(sec,2) - zstart(2) + 1 ! should be on this rank!
       k = bound_info_c%secbndpts_loc(sec,3) - zstart(3) + 1 ! should be on this rank!

       if ((i < ib) .or. (i > ie) .or. (j < jb) .or. (j > je)) then
          write(*,*) "problem in wallfunheat", i, j
          stop 1
        end if

       fac_pres_loc(fac) = fac_pres_loc(fac) + pres0(i,j,k) * area ! output pressure on facets
       fac_pres2_loc(fac) = fac_pres2_loc(fac) +  pres0(i,j,k)* pres0(i,j,k) * area

       if (bound_info_c%lskipsec_loc(sec)) cycle
       !if (facz0(fac) < eps1) cycle
       ! iwallmom = 4: with iwalltemp = 1 a Monin-Obukhov facet takes its facet-type flux or bctfz (and bcqfz)
       ! whatever its slope, the fluxes its surface layer assumes; the other facets keep the per-direction values.
       ! With iwalltemp = 2 it takes the fluxes of its Monin-Obukhov state (mo_section_tskin).
       lmofac = .false.
       if (iwallmom == iwallmom_mo) lmofac = lfacmo(fac)

       if (bound_info_c%lcomprec_loc(sec) .or. lnorec) then ! section aligned with grid - use this cell's velocity
         uvec = interp_velocity_c(i, j, k)
         Tair = thl0(i,j,k)
         qtair = qt0(i,j,k)
         dist = bound_info_c%bnddst_loc(sec)

       else ! use velocity at reconstruction point
         xrec = bound_info_c%recpts_loc(sec,1)
         yrec = bound_info_c%recpts_loc(sec,2)
         zrec = bound_info_c%recpts_loc(sec,3)
         uvec(1) = trilinear_interp_var(u0, bound_info_c%recids_u_loc(sec,:), xh, yf, zf, xrec, yrec, zrec)
         uvec(2) = trilinear_interp_var(v0, bound_info_c%recids_v_loc(sec,:), xf, yh, zf, xrec, yrec, zrec)
         uvec(3) = trilinear_interp_var(w0, bound_info_c%recids_w_loc(sec,:), xf, yf, zh, xrec, yrec, zrec)
         Tair  = trilinear_interp_var(thl0, bound_info_c%recids_c_loc(sec,:), xf, yf, zf, xrec, yrec, zrec)
         qtair = trilinear_interp_var( qt0, bound_info_c%recids_c_loc(sec,:), xf, yf, zf, xrec, yrec, zrec)
         ! dist = bound_info_c%bnddst(sec) + norm2((/xrec - xf(bound_info_c%bndpts(n,1)), &
         !                                           yrec - yf(bound_info_c%bndpts(n,2)), &
         !                                           zrec - zf(bound_info_c%bndpts(n,3))/))
         dist = bound_info_c%bnddst_loc(sec) + norm2((/xrec - xf(bound_info_c%secbndpts_loc(sec,1)), &
                                                       yrec - yf(bound_info_c%secbndpts_loc(sec,2)), &
                                                       zrec - zf(bound_info_c%secbndpts_loc(sec,3))/))

       end if

       htc = 0.
       cth = 0.
       z0guard = facz0(fac)
       if (lmofac) z0guard = max(facz0(fac), facz0h(fac))   ! as in wallfunmom
       if (log(dist/z0guard) <= 1.) then
          cycle
          !dist = facz0(fac)+facz0h(fac)
       end if

       if (is_equal(uvec, vec0)) cycle

       call local_coords(uvec, norm, span, strm, valid)
       if (.not. valid) cycle
       utan = dot_product(uvec, strm)
       !utan = max(0.01, utan) ! uDALES 1

       ! Sensible heat
       hflux = 0. ! heat and moisture have separate flux variables: neither can leak into the other (#409)
       if (ltempeq) then
         if (iwalltemp == 1) then ! prescribed flux: per facet type if given, else by direction for grid-aligned facets, else 0
           if (lmofac) then
             hflux = mo_presc_hflux(fac)   ! the flux its surface layer assumes, whatever the slope
           elseif (facfluxset(fac)) then
             hflux = facfluxh(fac)
           elseif (is_equal(norm, xhat)) then
             hflux = bctfxp
           elseif (is_equal(norm, -xhat)) then
             hflux = bctfxm
           elseif (is_equal(norm, yhat)) then
             hflux = bctfyp
           elseif (is_equal(norm, -yhat)) then
             hflux = bctfym
           elseif (is_equal(norm, zhat)) then
             hflux = bctfz
           end if

         elseif (iwalltemp == 2) then
           if (lmofac) then
             ! Monin-Obukhov (DALES isurf 2): flux = Cs U (Tair - Tfacet), positive into the surface.
             ! The sections of horizontal facets (lmocsec) were updated by mo_cells_update in this
             ! substep (same u0, thl0); the others are updated here.
             if (.not. lmocsec(sec)) call mo_section_tskin(bound_info_c, sec, fac, Tair, qtair, utan, dist, .true.)
             hflux = -bound_info_c%mo_wthl(sec)
             ! cth: the Monin-Obukhov Cs; htc = flux / (|utan| dT) as for wfuno, = Cs max(|U|, 0.1)/|utan|,
             ! with |utan| floored as U (so htc = Cs below the wind floor)
             cth = bound_info_c%mo_cs(sec)
             htc = bound_info_c%mo_csu(sec) / max(abs(utan), min_horv)
           else
             call heat_transfer_coef_flux(utan, dist, facz0(fac), facz0h(fac), Tair, facT(fac, 1), cth, hflux, htc)
           end if
           fac_cth_loc(fac) = fac_cth_loc(fac) + cth * area ! output heat transfer coefficients on facets
           fac_htc_loc(fac) = fac_htc_loc(fac) + htc * area ! output heat transfer coefficients on facets
         end if
         if (lmofac) then
           mo_flux_loc(1) = mo_flux_loc(1) - hflux * area   ! bldump wtheta (upward positive)
           mo_flux_loc(3) = mo_flux_loc(3) + area
         end if

         ! hflux [Km/s]
         ! fluid volumetric sensible heat source/sink = hflux * area / volume [K/s]
         ! facet sensible heat flux = volumetric heat capacity of air * hflux * sectionarea / facetarea [W/m^2]
         ! volume of the scalar cell centred on zf(k) is dx*dy*dzf(k) (dzh(k) is the centre-to-centre distance)
         thlp(i,j,k) = thlp(i,j,k) - hflux * area / (dx*dy*dzf(k))
         if (lfielddump) thl_flux(i,j,k) = thl_flux(i,j,k) - hflux * area / (dx*dy*dzf(k)) ! flux delta for fielddump (see #330)

         totheatflux = totheatflux + hflux*area ! [Km^3s^-1] This sums the flux over all facets (unconditional, mirrors totqflux; decouples periodicEBcorr from lEB)

         if (lEB) then
           fachf(fac) = fachf(fac) + hflux * area ! [Km^2/s] (will be divided by facetarea(fac) in modEB)
         end if !fachf=[Km/s]
       end if

       ! Latent heat
       qflux = 0.
       if (lmoist .and. (faclGR(fac) .or. facwater(fac))) then
         if (lmofac .and. (iwalltemp == 2)) then
           ! Monin-Obukhov state: the prescribed flux (iwallmoist = 1) or moist_flux with resa = 1/(Cs U) (iwallmoist = 2)
           qflux = -bound_info_c%mo_wqt(sec)
         elseif (iwallmoist == 1) then ! prescribed flux: per facet type if given, else by direction for grid-aligned facets, else 0
           if (lmofac) then
             qflux = mo_presc_qflux(fac)   ! the flux its surface layer assumes, whatever the slope
           elseif (facfluxset(fac)) then
             qflux = facfluxq(fac)
           elseif (is_equal(norm, xhat)) then
             qflux = bcqfxp
           elseif (is_equal(norm, -xhat)) then
             qflux = bcqfxm
           elseif (is_equal(norm, yhat)) then
             qflux = bcqfyp
           elseif (is_equal(norm, -yhat)) then
             qflux = bcqfym
           elseif (is_equal(norm, zhat)) then
             qflux = bcqfz
           end if

         elseif (iwallmoist == 2) then ! htc is set above (checkinitvalues requires iwalltemp = 2); zero flux where htc*utan is zero
            if (abs(htc*abs(utan)) > 0.) then
               qwall = facqsat(fac) ! saturation humidity
               resa = 1./(htc*abs(utan)) ! aerodynamic resistance
               if (facwater(fac)) then
                  ! open water: saturated surface, aerodynamic resistance only
                  qflux = moist_flux(0., resa, qtair, qwall, 1., 0., 0.)
               else
                  hurel = fachurel(fac) ! relative humidity
                  resc = facf(fac,4) ! canopy resistance
                  ress = facf(fac,5) ! soil resistance
                  cveg = cveg_gr ! vegetation fraction
                  qflux = moist_flux(cveg, resa, qtair, qwall, hurel, resc, ress)
               end if
            end if
         end if

         ! qflux [kg/kg m/s]
         ! fluid volumetric latent heat source/sink = qflux * area / volume [kg/kg / s]
         ! facet latent heat flux = volumetric heat capacity of air * qflux * sectionarea / facetarea [W/m^2]
         totqflux = totqflux + qflux*area ! [Km^3s^-1] This sums the flux over all facets
         if (lmofac) mo_flux_loc(2) = mo_flux_loc(2) - qflux * area   ! bldump wq (upward positive)
         qtp(i,j,k) = qtp(i,j,k) - qflux * area / (dx*dy*dzf(k))

         if (lEB) then
           facef(fac) = facef(fac) + qflux * area ! [Km^2/s] (will be divided by facetarea(fac) in modEB)
         end if
       end if

     end do

     if (lwritefac .and. rk3step==3) then
        fac_cth_loc(1:nfcts) = fac_cth_loc(1:nfcts) / faca(1:nfcts)
        fac_htc_loc(1:nfcts) = fac_htc_loc(1:nfcts) / faca(1:nfcts)
        fac_pres_loc(1:nfcts) = fac_pres_loc(1:nfcts) / faca(1:nfcts)
        fac_pres2_loc(1:nfcts) = fac_pres2_loc(1:nfcts) / faca(1:nfcts)
        
        call MPI_ALLREDUCE(fac_cth_loc(1:nfcts), fac_cth(1:nfcts), nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
        call MPI_ALLREDUCE(fac_htc_loc(1:nfcts), fac_htc(1:nfcts), nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
        call MPI_ALLREDUCE(fac_pres_loc(1:nfcts), fac_pres(1:nfcts), nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
        call MPI_ALLREDUCE(fac_pres2_loc(1:nfcts), fac_pres2(1:nfcts), nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
     end if

   end subroutine wallfunheat


   real function trilinear_interp_var(var, cell, xgrid, ygrid, zgrid, x, y, z)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, itot, jtot, ktot
     use decomp_2d, only : zstart
     implicit none
     real, intent(in)    :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     integer, intent(in) :: cell(3) ! GLOBAL indices of cell containing the point
     real, intent(in), dimension(ib:itot+ih) :: xgrid
     real, intent(in), dimension(jb:jtot+jh) :: ygrid
     real, intent(in), dimension(kb:ktot+kh) :: zgrid
     real,    intent(in) :: x, y, z ! location of point to interpolate at
     real, dimension(8)  :: corners(8)
     real :: x0, y0, z0, x1, y1, z1
     integer :: i, j, k

     i = cell(1) - zstart(1) + 1
     j = cell(2) - zstart(2) + 1
     k = cell(3) - zstart(3) + 1
     if ((i < ib-1) .or. (i > ie+1) .or. (j < jb-1) .or. (j > je+1)) then
       write(*,*) "problem in trilinear_interp_var", i, j, k
       stop 1
     end if
     corners = eval_corners(var, i, j, k)

     x0 = xgrid(cell(1))
     y0 = ygrid(cell(2))
     z0 = zgrid(cell(3))
     x1 = xgrid(cell(1)+1)
     y1 = ygrid(cell(2)+1)
     z1 = zgrid(cell(3)+1)

     trilinear_interp_var = trilinear_interp(x, y, z, x0, y0, z0, x1, y1, z1, corners)

   end function trilinear_interp_var

   function eval_corners(var, i, j, k)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
     integer, intent(in) :: i, j, k ! LOCAL indices
     real, intent(in)    :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     real, dimension(8)  :: eval_corners(8)

     eval_corners(1) = var(i  ,j  ,k  ) !c000
     eval_corners(2) = var(i+1,j  ,k  ) !c100
     eval_corners(3) = var(i  ,j+1,k  ) !c010
     eval_corners(4) = var(i+1,j+1,k  ) !c110
     eval_corners(5) = var(i  ,j  ,k+1) !c001
     eval_corners(6) = var(i+1,j  ,k+1) !c101
     eval_corners(7) = var(i  ,j+1,k+1) !c011
     eval_corners(8) = var(i+1,j+1,k+1) !c111

   end function eval_corners


   real function trilinear_interp(x, y, z, x0, y0, z0, x1, y1, z1, corners)
     real, intent(in) :: x, y, z, x0, y0, z0, x1, y1, z1, corners(8)
     real :: xd, yd, zd

     xd = (x - x0) / (x1 - x0)
     yd = (y - y0) / (y1 - y0)
     zd = (z - z0) / (z1 - z0)
     ! check all positive

     trilinear_interp = corners(1) * (1-xd)*(1-yd)*(1-zd) + & ! c000
                        corners(2) * (  xd)*(1-yd)*(1-zd) + & ! c100
                        corners(3) * (1-xd)*(  yd)*(1-zd) + & ! c010
                        corners(4) * (  xd)*(  yd)*(1-zd) + & ! c110
                        corners(5) * (1-xd)*(1-yd)*(  zd) + & ! c001
                        corners(6) * (  xd)*(1-yd)*(  zd) + & ! c101
                        corners(7) * (1-xd)*(  yd)*(  zd) + & ! c011
                        corners(8) * (  xd)*(  yd)*(  zd)     ! c111

   end function trilinear_interp


   integer function alignment(n)
     ! returns an integer determining whether a unit vector n is aligned with the
     ! coordinates axes.
     use modglobal, only : xhat, yhat, zhat
     implicit none
     real, dimension(3), intent(in) :: n ! must be unit vector

     if     (is_equal(n, xhat)) then
       alignment = 1
     elseif (is_equal(n, yhat)) then
       alignment = 2
     elseif (is_equal(n, zhat)) then
       alignment = 3
     elseif (is_equal(n, -xhat)) then
       alignment = -1
     elseif (is_equal(n, -yhat)) then
       alignment = -2
     elseif (is_equal(n, -zhat)) then
       alignment = -3
     else
       alignment = 0
     end if

   end function alignment

   ! overload this with real dimension(1)
   ! could put somewhere else because not specific to ibm
   logical function is_equal(a,b)
     ! determines whether two vectors are equal to each other within a tolerance of eps1
     use modglobal, only : eps1
     implicit none
     real, dimension(3), intent(in) :: a, b

     if (all(abs(a - b) < eps1)) then
       is_equal = .true.
     else
       is_equal = .false.
     end if

   end function is_equal


   function cross_product(a,b)
     ! Calculate the cross product (a x b)
     implicit none
     real, dimension(3) :: cross_product
     real, dimension(3), intent(in) :: a, b

     cross_product(1) = a(2)*b(3) - a(3)*b(2)
     cross_product(2) = a(3)*b(1) - a(1)*b(3)
     cross_product(3) = a(1)*b(2) - a(2)*b(1)

   end function cross_product


   function interp_velocity_u(i, j, k)
     ! interpolates the velocity at u-grid location i,j,k
     use modfields, only :  u0, v0, w0
     real ::  interp_velocity_u(3)
     integer, intent(in) :: i, j, k

     interp_velocity_u(1) = u0(i,j,k)
     interp_velocity_u(2) = 0.25 * (v0(i,j,k) + v0(i,j+1,k) + v0(i-1,j,k) + v0(i-1,j+1,k))
     interp_velocity_u(3) = 0.25 * (w0(i,j,k) + w0(i,j,k+1) + w0(i-1,j,k) + w0(i-1,j,k+1)) ! zf(k) is the midpoint of zh(k), zh(k+1): exact on any grid

     return
   end function interp_velocity_u


   function interp_velocity_v(i, j, k)
     ! interpolates the velocity at v-grid location i,j,k
     use modfields, only :  u0, v0, w0
     real ::  interp_velocity_v(3)
     integer, intent(in) :: i, j, k

     interp_velocity_v(1) = 0.25 * (u0(i,j,k) + u0(i+1,j,k) + u0(i,j-1,k) + u0(i+1,j-1,k))
     interp_velocity_v(2) = v0(i,j,k)
     interp_velocity_v(3) = 0.25 * (w0(i,j,k) + w0(i,j,k+1) + w0(i,j-1,k) + w0(i,j-1,k+1)) ! zf(k) is the midpoint of zh(k), zh(k+1): exact on any grid

     return
   end function interp_velocity_v


   function interp_velocity_w(i, j, k)
     ! interpolates the velocity at w-grid location i,j,k
     use modglobal, only :  dzf, dzh
     use modfields, only :  u0, v0, w0
     real ::  interp_velocity_w(3)
     integer, intent(in) :: i, j, k

     ! zh(k) is not midway between zf(k-1) and zf(k) on a stretched grid: linear
     ! interpolation weights level k by dzf(k-1) and level k-1 by dzf(k) (sum 2*dzh(k))
     interp_velocity_w(1) = 0.5 * ((u0(i,j,k  ) + u0(i+1,j,k  ))*dzf(k-1) &
                                 + (u0(i,j,k-1) + u0(i+1,j,k-1))*dzf(k  )) / (2.*dzh(k))
     interp_velocity_w(2) = 0.5 * ((v0(i,j,k  ) + v0(i,j+1,k  ))*dzf(k-1) &
                                 + (v0(i,j,k-1) + v0(i,j+1,k-1))*dzf(k  )) / (2.*dzh(k))
     interp_velocity_w(3) = w0(i,j,k)

     return
   end function interp_velocity_w


   function interp_velocity_c(i, j, k)
     ! interpolates the velocity at c-grid location i,j,k
     use modfields, only :  u0, v0, w0
     real ::  interp_velocity_c(3)
     integer, intent(in) :: i, j, k

     interp_velocity_c(1) = 0.5 * (u0(i,j,k) + u0(i+1,j,k))
     interp_velocity_c(2) = 0.5 * (v0(i,j,k) + v0(i,j+1,k))
     interp_velocity_c(3) = 0.5 * (w0(i,j,k) + w0(i,j,k+1))

     return
   end function interp_velocity_c


   real function interp_temperature_u(i, j, k)
     ! interpolates the temperature at u-grid location i,j,k
     use modfields, only :  thl0
     integer, intent(in) :: i, j, k

     interp_temperature_u = interp_scalar_u(thl0, i, j, k)
   end function interp_temperature_u


   real function interp_temperature_v(i, j, k)
     ! interpolates the temperature at v-grid location i,j,k
     use modfields, only :  thl0
     integer, intent(in) :: i, j, k

     interp_temperature_v = interp_scalar_v(thl0, i, j, k)
   end function interp_temperature_v


   real function interp_temperature_w(i, j, k)
     ! interpolates the temperature at w-grid location i,j,k
     use modfields, only :  thl0
     integer, intent(in) :: i, j, k

     interp_temperature_w = interp_scalar_w(thl0, i, j, k)
   end function interp_temperature_w


   real function interp_scalar_u(var, i, j, k)
     ! interpolates a cell-centred scalar at u-grid location i,j,k
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
     real, intent(in) :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     integer, intent(in) :: i, j, k

     !interp_scalar_u = 0.5 * (var(i,j,k) + var(i-1,j,k))
     interp_scalar_u = 0.5 * (var(i  ,j,k)*mask_c(i  ,j,k)*(2.-mask_c(i-1,j,k)) &
                           +  var(i-1,j,k)*mask_c(i-1,j,k)*(2.-mask_c(i  ,j,k)))

     return
   end function interp_scalar_u


   real function interp_scalar_v(var, i, j, k)
     ! interpolates a cell-centred scalar at v-grid location i,j,k
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
     real, intent(in) :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     integer, intent(in) :: i, j, k

     !interp_scalar_v = 0.5 * (var(i,j,k) + var(i,j-1,k))
     interp_scalar_v = 0.5 * (var(i,j  ,k)*mask_c(i,j  ,k)*(2.-mask_c(i,j-1,k)) &
                            + var(i,j-1,k)*mask_c(i,j-1,k)*(2.-mask_c(i,j  ,k)))

     return
   end function interp_scalar_v


   real function interp_scalar_w(var, i, j, k)
     ! interpolates a cell-centred scalar at w-grid location i,j,k
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, dzf
     real, intent(in) :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     integer, intent(in) :: i, j, k
     real :: wk, wkm

     ! linear interpolation between zf(k-1) and zf(k) to zh(k) weights level k by
     ! dzf(k-1) and level k-1 by dzf(k); a solid neighbour (mask_c = 0) drops out and
     ! the fluid value is used on its own, as before
     wk  = dzf(k-1)*mask_c(i,j,k  )
     wkm = dzf(k  )*mask_c(i,j,k-1)
     if (wk + wkm > 0.) then
       interp_scalar_w = (var(i,j,k)*wk + var(i,j,k-1)*wkm) / (wk + wkm)
     else
       interp_scalar_w = 0.
     end if

     return
   end function interp_scalar_w


   subroutine local_coords(uvec, norm, span, strm, valid)
     ! returns the local streamwise (strm) and spanwise vectors (span) in the
     ! plane normal to (norm) containing the velocity vector (uvec)
     use modglobal, only : vec0
     real, intent(in),  dimension(3) :: uvec, norm
     real, intent(out), dimension(3) :: span, strm
     logical, intent(out) :: valid

     span = cross_product(norm, uvec)
     !if (is_equal(span, (/0.,0.,0./))) then
     ! velocity is pointing into or outof the surface
     if (is_equal(span, vec0)) then
       strm = 0.
       valid = .false.
     else
       span = span / norm2(span)
       valid = .true.
     end if
     strm = cross_product(span, norm)

   end subroutine local_coords


   real function mom_transfer_coef_stability(utan, dist, z0, z0h, Tair, Tsurf)
     ! By Ivo Suter. calculates the momentum transfer coefficient based on the
     ! surface tangential velocity 'utan' at a distance 'dist' from the surface,
     ! for a surface with momentum roughness length z0 and heat roughness length z0h.
     ! Stability are included using the air temperature Tair and surface temperature Tsurf.
     use modglobal, only : grav, fkar, prandtlturb

      implicit none
      real, intent(in) :: dist, z0, z0h, Tsurf, Tair, utan
      real, parameter :: b1 = 9.4 !parameters from uno1995
      real, parameter :: b2 = 4.7
      real, parameter :: dm = 7.4
      real, parameter :: dh = 5.3
      real :: dT, Ribl0, logdz, logdzh, logzh, sqdz, fkar2, Ribl1, Fm, Fh, cm, ch, M

      dT = Tair - Tsurf
      Ribl0 = grav * dist * dT / (Tsurf * utan**2) !Eq. 6, guess initial Ri

      logdz = LOG(dist/z0)
      logdzh = LOG(dist/z0h)
      logzh = LOG(z0/z0h)
      sqdz = SQRT(dist/z0)
      fkar2 = fkar**2

      IF (Ribl0 > 0.) THEN !0.25 approx critical for bulk Richardson number  => stable
         Fm = 1./(1. + b2*Ribl0)**2 !Eq. 4
         Fh = Fm !Eq. 4
      ELSE ! => unstable
         cm = (dm*fkar2)/(logdz**2)*b1*sqdz !Eq. 5
         ch = (dh*fkar2)/(logdz**2)*b1*sqdz !Eq. 5
         Fm = 1. - (b1*Ribl0)/(1. + cm*SQRT(ABS(Ribl0))) !Eq. 3
         Fh = 1. - (b1*Ribl0)/(1. + ch*SQRT(ABS(Ribl0))) !Eq. 3
      END IF

      M = prandtlturb*logdz*SQRT(Fm)/Fh !Eq. 14

      Ribl1 = Ribl0 - Ribl0*prandtlturb*logzh/(prandtlturb*logzh + M) !Eq. 17

      !interate to get new Richardson number
      IF (Ribl1 > 0.) THEN !0.25 approx critical for bulk Richardson number  => stable
         Fm = 1./(1. + b2*Ribl1)**2 !Eq. 4
      ELSE ! => unstable
         cm = (dm*fkar2)/(logdz**2)*b1*sqdz !Eq. 5
         Fm = 1. - (b1*Ribl1)/(1. + cm*SQRT(ABS(Ribl1))) !Eq. 3
      END IF

      mom_transfer_coef_stability = fkar2/(logdz**2)*Fm !Eq. 7

   end function mom_transfer_coef_stability


   real function mom_transfer_coef_neutral(dist, z0)
     ! calculates the heat transfer coefficient based on the (neutral) log law,
     ! for a distance 'dist' and a momentum roughness length 'z0'.
     use modglobal, only : fkar

     implicit none
     real, intent(in) :: dist, z0

     mom_transfer_coef_neutral = (fkar / log(dist / z0))**2

   end function mom_transfer_coef_neutral


   subroutine heat_transfer_coef_flux(utan, dist, z0, z0h, Tair, Tsurf, cth, flux, htc)
     use modglobal, only : grav, fkar, prandtlturb

      implicit none
      real, intent(in)  :: dist, z0, z0h, Tsurf, Tair, utan
      real, intent(out) :: cth, flux, htc
      real, parameter :: b1 = 9.4 !parameters from Uno1995
      real, parameter :: b2 = 4.7
      real, parameter :: dm = 7.4
      real, parameter :: dh = 5.3
      !real :: Pr
      real :: dT, Ribl0, logdz, logdzh, logzh, sqdz, fkar2, Ribl1, Fm, Fh, cm, ch, M, dTrough

      !Pr = 1.
      !Pr = prandtlmol
      dT = Tair - Tsurf
      Ribl0 = grav * dist * dT / (Tsurf * utan**2) !Eq. 6, guess initial Ri

      logdz = log(dist/z0)
      logdzh = log(dist/z0h)
      logzh = log(z0/z0h)
      sqdz = sqrt(dist/z0)
      fkar2 = fkar**2

      cth = 0.
      flux = 0.
      if (Ribl0 > 0.) then
         Fm = 1./(1. + b2*Ribl0)**2 !Eq. 4
         Fh = Fm !Eq. 4
      else ! => unstable
         cm = (dm*fkar2)/(logdz**2)*b1*sqdz !Eq. 5
         ch = (dh*fkar2)/(logdz**2)*b1*sqdz !Eq. 5
         Fm = 1. - (b1*Ribl0)/(1. + cm*sqrt(abs(Ribl0))) !Eq. 3
         Fh = 1. - (b1*Ribl0)/(1. + ch*sqrt(abs(Ribl0))) !Eq. 3
      end if

      M = prandtlturb*logdz*sqrt(Fm)/Fh !Eq. 14
      Ribl1 = Ribl0 - Ribl0*prandtlturb*logzh/(prandtlturb*logzh + M) !Eq. 17

      !interate to get new Richardson number
      if (Ribl1 > 0.) then
         Fm = 1./(1. + b2*Ribl1)**2 !Eq. 4
         Fh = Fm !Eq. 4
      else ! => unstable
         cm = (dm*fkar2)/(logdz**2)*b1*sqdz !Eq. 5
         ch = (dh*fkar2)/(logdz**2)*b1*sqdz !Eq. 5
         Fm = 1. - (b1*Ribl1)/(1. + cm*sqrt(abs(Ribl1))) !Eq. 3
         Fh = 1. - (b1*Ribl1)/(1. + ch*sqrt(abs(Ribl1))) !Eq. 3
      end if

      ! Uno (2)
      M = prandtlturb*logdz*sqrt(Fm)/Fh !Eq. 14
      dTrough = dT*1./(prandtlturb*logzh/M + 1.) !Eq. 13a
      cth = fkar2/(logdz*logdz)*Fh/prandtlturb ! Ivo's heat transfer coefficient
      flux = abs(utan)*cth*dTrough

      if (abs(abs(utan)*dT) > 0.) then
         htc = flux / (abs(utan)*dT)
      else
         htc = 0.
      end if

      ! ! Uno (8)
      ! cth = abs(utan)*fkar2/(logdz*logdzh)*Fh/prandtlturb !Eq. 8
      ! flux = cth*dT !Eq. 2, Eq. 8

   end subroutine heat_transfer_coef_flux


   real function moist_flux(cveg, resa, qtair, qwall, hurel, resc, ress)
     real, intent(in) :: cveg, resa, qtair, qwall, hurel, resc, ress

     moist_flux = min(0., cveg * (qtair - qwall)         / (resa + resc) + &
                     (1 - cveg)* (qtair - qwall * hurel) / (resa + ress))

   end function moist_flux


   subroutine bottom
     ! By Ivo Suter.
      !kind of obsolete when road facets are being used
      !vegetated floor not added (could simply be copied from vegetated horizontal facets)
      use modwallfunctions, only:wfuno, wfmneutral
      use modglobal, only:ib, ie, ih, jh, kb, kh, jb, je, nsv, &
         dzf, dzfi, ltempeq, lmoist, BCbotT, BCbotq, BCbotm, BCbots, dzh2i, lfielddump
      use modfields, only : u0,v0,e120,e12m,thl0,qt0,sv0,up,vp,thlp,qtp,svp,momfluxb,tfluxb,tau_x,tau_y,tau_z,thl_flux
      use modsurfdata, only:wtsurf, wqsurf, thls, z0, z0h
      use modsubgriddata, only:ekh
      implicit none
      integer :: i, j, m

      e120(:, :, kb - 1) = e120(:, :, kb)
      e12m(:, :, kb - 1) = e12m(:, :, kb)
      ! wm(:, :, kb) = 0. ! SO moved to modboundary
      ! w0(:, :, kb) = 0.

      ! tau_*/thl_flux are per-substep stress/flux deltas consumed only by
      ! fielddump; ibmwallfun accumulates into them after this reset. The
      ! bottom wall functions modify the kb plane only, so the former 8
      ! full-field snapshot/diff sweeps reduce to plane copies (#330).
      if (lfielddump) then
         tau_x = 0.
         tau_y = 0.
         tau_z = 0.
         thl_flux = 0.
         if (lbottom) then
            tau_x(:,:,kb) = up(:,:,kb)
            tau_y(:,:,kb) = vp(:,:,kb)
            thl_flux(:,:,kb) = thlp(:,:,kb)
         end if
      end if

      !if (.not.(libm)) then
      if (lbottom) then
      !momentum
      if (BCbotm.eq.2) then
      call wfuno(ih, jh, kh, up, vp, thlp, momfluxb, tfluxb, bcTfluxA, u0, v0, thl0, thls, z0, z0h, 91)
      elseif (BCbotm.eq.3) then
      call wfmneutral(ih, jh, kh, up, vp, momfluxb, u0, v0, z0, 91)
      else
      write(0, *) "ERROR: bottom boundary type for momentum undefined"
      stop 1
      end if


      ! wtsurf, wqsurf (like wttop, wqtop, bctf*): prescribed fluxes, positive in -z (downward)
      if (ltempeq) then
         if (BCbotT.eq.1) then !neumann/fixed flux bc for temperature
            do j = jb, je
               do i = ib, ie
                  thlp(i, j, kb) = thlp(i, j, kb) &
                                   + ( &
                                   0.5*(dzf(kb - 1)*ekh(i, j, kb) + dzf(kb)*ekh(i, j, kb - 1)) &
                                   *(thl0(i, j, kb) - thl0(i, j, kb - 1)) &
                                   *dzh2i(kb) &
                                   - wtsurf &
                                   )*dzfi(kb)
               end do
            end do
         else if (BCbotT.eq.2) then !wall function bc for temperature (fixed temperature)
            call wfuno(ih, jh, kh, up, vp, thlp, momfluxb, tfluxb, bcTfluxA, u0, v0, thl0, thls, z0, z0h, 92)
         else
         write(0, *) "ERROR: bottom boundary type for temperature undefined"
         stop 1
         end if
      end if ! ltempeq

      if (lmoist) then
         if (BCbotq.eq.1) then !neumann/fixed flux bc for moisture
            do j = jb, je
               do i = ib, ie
                  qtp(i, j, kb) = qtp(i, j, kb) + ( &
                                  0.5*(dzf(kb - 1)*ekh(i, j, kb) + dzf(kb)*ekh(i, j, kb - 1)) &
                                  *(qt0(i, j, kb) - qt0(i, j, kb - 1)) &
                                  *dzh2i(kb) &
                                  - wqsurf &
                                  )*dzfi(kb)
               end do
            end do
         else
          write(0, *) "ERROR: bottom boundary type for moisture undefined"
          stop 1
         end if !
      end if !lmoist

      if (nsv>0) then
         if (BCbots.eq.1) then !neumann/fixed flux bc for moisture
            do j = jb, je
               do i = ib, ie
                  do m = 1, nsv
                      svp(i, j, kb, m) = svp(i, j, kb, m) + ( &
                                      0.5*(dzf(kb - 1)*ekh(i, j, kb) + dzf(kb)*ekh(i, j, kb - 1)) &
                                     *(sv0(i, j, kb, m) - sv0(i, j, kb - 1, m)) &
                                     *dzh2i(kb) &
                                     + 0. &
                                     )*dzfi(kb)
                  end do
               end do
            end do
         else
          write(0, *) "ERROR: bottom boundary type for scalars undefined"
          stop 1
         end if !
      end if

      end if

      if (lfielddump .and. lbottom) then
         tau_x(:,:,kb) = up(:,:,kb) - tau_x(:,:,kb)
         tau_y(:,:,kb) = vp(:,:,kb) - tau_y(:,:,kb)
         thl_flux(:,:,kb) = thlp(:,:,kb) - thl_flux(:,:,kb)
      end if

      return
   end subroutine bottom


   subroutine createmasks
      use modglobal, only : libm, ib, ie, jb, je, kb, ke, khc, jtot, rslabs
      use modfields, only : IIc,  IIu,  IIv,  IIw,  IIuw,  IIvw,  IIuv,  &
                            IIcs, IIus, IIvs, IIws, IIuws, IIvws, IIuvs, &
                            IIct, IIut, IIvt, IIwt, IIuwt
      use modmpi,    only : comm3d, mpierr
      ! use decomp_2d, only : exchange_halo_z

      integer :: IIcl(kb:ke + khc), IIul(kb:ke + khc), IIvl(kb:ke + khc), IIwl(kb:ke + khc), IIuwl(kb:ke + khc), IIvwl(kb:ke + khc), IIuvl(kb:ke + khc)
      integer :: IIcd(ib:ie, kb:ke)
      integer :: IIwd(ib:ie, kb:ke)
      integer :: IIuwd(ib:ie, kb:ke)
      integer :: IIud(ib:ie, kb:ke)
      integer :: IIvd(ib:ie, kb:ke)
      integer :: i, j, k, n

      ! II*l needn't be defined up to ke_khc, but for now would require large scale changes in modstatsdump so if works leave as is ! tg3315 04/07/18

      if (.not. libm) then
         IIc(:, :, :) = 1
         IIu(:, :, :) = 1
         IIv(:, :, :) = 1
         IIw(:, :, :) = 1
         IIuw(:, :, :) = 1
         IIvw(:, :, :) = 1
         IIuv(:, :, :) = 1
         IIcs(:) = nint(rslabs)
         IIus(:) = nint(rslabs)
         IIvs(:) = nint(rslabs)
         IIws(:) = nint(rslabs)
         IIuws(:) = nint(rslabs)
         IIvws(:) = nint(rslabs)
         IIuvs(:) = nint(rslabs)
         IIct(:, :) = jtot
         IIut(:, :) = jtot
         IIvt(:, :) = jtot
         IIwt(:, :) = jtot
         IIuwt(:, :) = jtot
         return
      end if
      ! Create masking matrices
      IIc = 1; IIu = 1; IIv = 1; IIct = 1; IIw = 1; IIuw = 1; IIvw = 1; IIuv = 1; IIwt = 1; IIut = 1; IIvt = 1; IIuwt = 1; IIcs = 1; IIus = 1; IIvs = 1; IIws = 1; IIuws = 1; IIvws = 1; IIuvs = 1

      do n = 1,solid_info_u%nsolptsrank
       !n = solid_info_u%solptsrank(m)
          i = solid_info_u%solpts_loc(n,1)
          j = solid_info_u%solpts_loc(n,2)
          k = solid_info_u%solpts_loc(n,3)
          IIu(i,j,k) = 0
      end do

      do n = 1,solid_info_v%nsolptsrank
       !n = solid_info_v%solptsrank(m)
          i = solid_info_v%solpts_loc(n,1)
          j = solid_info_v%solpts_loc(n,2)
          k = solid_info_v%solpts_loc(n,3)
          IIv(i,j,k) = 0
      end do

      do n = 1,solid_info_w%nsolptsrank
       !n = solid_info_w%solptsrank(m)
          i = solid_info_w%solpts_loc(n,1)
          j = solid_info_w%solpts_loc(n,2)
          k = solid_info_w%solpts_loc(n,3)
          IIw(i,j,k) = 0
      end do

      do n = 1,solid_info_c%nsolptsrank
       !n = solid_info_c%solptsrank(m)
          i = solid_info_c%solpts_loc(n,1)
          j = solid_info_c%solpts_loc(n,2)
          k = solid_info_c%solpts_loc(n,3)
          IIc(i,j,k) = 0
      end do

      IIw(:, :, kb) = 0; IIuw(:, :, kb) = 0; IIvw(:, :, kb) = 0

      do i=ib,ie
        do j=jb,je
          IIuv(i,j,kb) = IIu(i,j,kb) * IIu(i,j-1,kb) * IIv(i,j,kb) * IIv(i-1,j,kb)
          do k=kb+1,ke
            ! Classed as solid (set to zero) unless ALL points in the stencil are fluid
            IIuv(i,j,k) = IIu(i,j,k) * IIu(i,j-1,k) * IIv(i,j,k) * IIv(i-1,j,k)
            IIuw(i,j,k) = IIu(i,j,k) * IIu(i,j,k-1) * IIw(i,j,k) * IIw(i-1,j,k)
            IIvw(i,j,k) = IIv(i,j,k) * IIv(i,j,k-1) * IIw(i,j,k) * IIw(i,j-1,k)
          end do
        end do
      end do

      ! Can't do this because no interface for integers
      ! call exchange_halo_z(IIuv, opt_zlevel=(/ihc,jhc,0/))
      ! call exchange_halo_z(IIuv, opt_zlevel=(/ihc,jhc,0/))
      ! call exchange_halo_z(IIvw, opt_zlevel=(/ihc,jhc,0/))

      do k = kb, ke + khc
         IIcl(k) = sum(IIc(ib:ie, jb:je, k))
         IIul(k) = sum(IIu(ib:ie, jb:je, k))
         IIvl(k) = sum(IIv(ib:ie, jb:je, k))
         IIwl(k) = sum(IIw(ib:ie, jb:je, k))
         IIuwl(k) = sum(IIuw(ib:ie, jb:je, k))
         IIvwl(k) = sum(IIvw(ib:ie, jb:je, k))
         IIuvl(k) = sum(IIuv(ib:ie, jb:je, k))
      enddo

      call MPI_ALLREDUCE(IIcl, IIcs, ke + khc - kb + 1, MPI_INTEGER, &
                         MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIul, IIus, ke + khc - kb + 1, MPI_INTEGER, &
                         MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIvl, IIvs, ke + khc - kb + 1, MPI_INTEGER, &
                         MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIwl, IIws, ke + khc - kb + 1, MPI_INTEGER, &
                         MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIuwl, IIuws, ke + khc - kb + 1, MPI_INTEGER, &
                         MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIvwl, IIvws, ke + khc - kb + 1, MPI_INTEGER, &
                         MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIuvl, IIuvs, ke + khc - kb + 1, MPI_INTEGER, &
                         MPI_SUM, comm3d, mpierr)

      IIcd(ib:ie, kb:ke) = sum(IIc(ib:ie, jb:je, kb:ke), DIM=2)
      IIwd(ib:ie, kb:ke) = sum(IIw(ib:ie, jb:je, kb:ke), DIM=2)
      IIuwd(ib:ie, kb:ke) = sum(IIuw(ib:ie, jb:je, kb:ke), DIM=2)
      IIud(ib:ie, kb:ke) = sum(IIu(ib:ie, jb:je, kb:ke), DIM=2)
      IIvd(ib:ie, kb:ke) = sum(IIv(ib:ie, jb:je, kb:ke), DIM=2)

      call MPI_ALLREDUCE(IIwd(ib:ie, kb:ke), IIwt(ib:ie, kb:ke), (ke - kb + 1)*(ie - ib + 1), MPI_INTEGER, MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIcd(ib:ie, kb:ke), IIct(ib:ie, kb:ke), (ke - kb + 1)*(ie - ib + 1), MPI_INTEGER, MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIuwd(ib:ie, kb:ke), IIuwt(ib:ie, kb:ke), (ke - kb + 1)*(ie - ib + 1), MPI_INTEGER, MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIud(ib:ie, kb:ke), IIut(ib:ie, kb:ke), (ke - kb + 1)*(ie - ib + 1), MPI_INTEGER, MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(IIvd(ib:ie, kb:ke), IIvt(ib:ie, kb:ke), (ke - kb + 1)*(ie - ib + 1), MPI_INTEGER, MPI_SUM, comm3d, mpierr)

   end subroutine createmasks

end module modibm
