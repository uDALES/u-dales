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
#if defined(_GPU)
   use modcuda, only : facT1_d, fachf_d, facef_d, fac_tau_d, &
                       fac_htc_d, fac_cth_d, fac_pres_d, fac_pres2_d, fac_stage, &
                       facqsat_d, fachurel_d, facf_d, fachfi_d, facefi_d, &
                       facnorm_d, facz0_d, facz0h_d, faclGR_d, facwater_d, &
                       facfluxh_d, facfluxq_d, facfluxset_d
#endif
   use modibmdata
   !use wf_uno
   implicit none
   save
   public :: initibm, ibmnorm, ibmwallfun, bottom, createmasks, cell_index, &
             nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
             nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
             nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c, &
             mask_u, mask_v, mask_w, mask_c
   ! The host wall functions and the geometry they read, exposed so that both
   ! tests.f90 (which checks them against independent expectations on the CPU)
   ! and tests_cuda.f90 (which checks the device port against them) can drive
   ! them directly.
#if !defined(_GPU) || defined(UDALES_DEBUG)
   public :: wallfunmom, wallfunheat, local_coords, check_wallfun_cache, &
             diffu_corr, diffv_corr, diffw_corr, diffc_corr, &
             solid, advecc2nd_corr_conservative, advecc2nd_corr_liberal, &
             fac_tau_raw, fac_htc_raw, fac_cth_raw, fac_pres_raw, fac_pres2_raw
#endif
   public :: stress_diag_wanted, hflux_diag_wanted
#if defined(_GPU) && defined(UDALES_DEBUG)
   ! For tests_cuda.f90::test_stress_gate, which drives both kernels directly
   ! to pin that the wanted-flags are honoured inside them.
   public :: bottom_set_tau_cuda, bottom_update_tau_cuda
#endif
   public :: bound_info_type, bound_info_u, bound_info_v, bound_info_w, bound_info_c
   public :: solid_info_type, solid_info_u, solid_info_v, solid_info_w, solid_info_c
#if defined(_GPU)
   ! Re-exported from modcuda so that the self-tests can reach them by their
   ! usual name.
   public :: fac_tau_d, fac_htc_d, fac_cth_d, fac_pres_d, fac_pres2_d, fachf_d, facef_d
   ! The Monin-Obukhov section state mirrors, for the wall-function self-tests to save and
   ! put back (both wall functions advance that state).
   public :: u_mo_d, v_mo_d, w_mo_d, c_mo_d
   public :: mask_u_d, mask_v_d, mask_w_d, mask_c_d, &
             bndpts_u_d, bndpts_v_d, bndpts_w_d, bndpts_c_d, &
             solpts_u_d, solpts_v_d, solpts_w_d, solpts_c_d, &
             solid_device, solid_masked_device, &
             advecc2nd_corr_conservative_device, advecc2nd_corr_liberal_device, &
             init_ibm_device, &
             diffu_corr_device, diffv_corr_device, diffw_corr_device, diffc_corr_device, &
             wallfunmom_dir_device, &
             wallfunheat_dir_device, check_ibm_section_cache, &
             mo_cells_update_device, pullMOStateHost
#endif
   ! iwallmom = 4 (Monin-Obukhov facets): read by modbldiag, program.f90 and modstartup.
   public :: mo_facet_means, mo_cells_update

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

   logical :: lnorec = .false.
   
   ! read from namoptions
   integer :: nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
              nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
              nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c

   real, allocatable, target, dimension(:,:,:) :: mask_u, mask_v, mask_w, mask_c

   ! Column layout of the two per-section caches build_wallfun_cache fills.
   ! Both the host wall functions and, through mirror_sections, the device
   ! kernels index them with these.
   integer, parameter :: RECW_U = 1, RECW_V = 4, RECW_W = 7, RECW_C = 10, RECW_N = 12
   integer, parameter :: WFC_LOGDZ = 1, WFC_LOGZH = 2, WFC_COEF = 3, &
                         WFC_CM = 4, WFC_CH = 5, WFC_CTMNEU = 6, WFC_LOGDZH = 7, WFC_N = 7

#if defined(_GPU)
   ! Device mirrors of the IBM geometry. All of it is built once in initibm and
   ! never changes afterwards, so a single transfer is enough - there is no
   ! per-step counterpart to this. The transfer is init_ibm_device, which
   ! program.f90 calls right after initCUDA, together with the other device
   ! initialisation.
   real,    device, allocatable :: mask_u_d(:,:,:), mask_v_d(:,:,:), mask_w_d(:,:,:), mask_c_d(:,:,:)
   ! The boundary-point lists live in bound_info_type, whose allocatable
   ! components a kernel cannot reach, so they are mirrored as flat arrays in
   ! the same way heatpump mirrors idhppts_local.
   integer, device, allocatable :: bndpts_u_d(:,:), bndpts_v_d(:,:), bndpts_w_d(:,:), bndpts_c_d(:,:)
   ! Solid points, one list per staggered location. ibmnorm pins the field
   ! inside the solid at these, so the lists are mirrored once alongside the
   ! boundary points they complement.
   integer, device, allocatable :: solpts_u_d(:,:), solpts_v_d(:,:), solpts_w_d(:,:), solpts_c_d(:,:)

   ! Facet-section geometry, one set per staggered direction. The prefix is the
   ! section set; recids_<x> is the cell on the <x> grid that the reconstruction
   ! point falls in, so u_recids_v_d is "for the u sections, the v-grid cell".
   !
   ! None of this changes once the facet files are read, so the arrays hold the
   ! precomputed form the kernels use rather than the form the host keeps. See
   ! mirror_sections, which builds them, for what each one holds. recpts is not
   ! mirrored at all: it is only needed to build _secdist_d and _recw_d.
   !
   real,    device, allocatable :: u_secareas_d(:), u_secdist_d(:)
   real,    device, allocatable :: u_recw_d(:,:), u_wfc_d(:,:)
   integer, device, allocatable :: u_secfacids_d(:), u_secbndloc_d(:,:)
   integer, device, allocatable :: u_recids_u_d(:,:), u_recids_v_d(:,:), u_recids_w_d(:,:), u_recids_c_d(:,:)
   logical, device, allocatable :: u_lskipsec_d(:), u_lcomprec_d(:)

   real,    device, allocatable :: v_secareas_d(:), v_secdist_d(:)
   real,    device, allocatable :: v_recw_d(:,:), v_wfc_d(:,:)
   integer, device, allocatable :: v_secfacids_d(:), v_secbndloc_d(:,:)
   integer, device, allocatable :: v_recids_u_d(:,:), v_recids_v_d(:,:), v_recids_w_d(:,:), v_recids_c_d(:,:)
   logical, device, allocatable :: v_lskipsec_d(:), v_lcomprec_d(:)

   real,    device, allocatable :: w_secareas_d(:), w_secdist_d(:)
   real,    device, allocatable :: w_recw_d(:,:), w_wfc_d(:,:)
   integer, device, allocatable :: w_secfacids_d(:), w_secbndloc_d(:,:)
   integer, device, allocatable :: w_recids_u_d(:,:), w_recids_v_d(:,:), w_recids_w_d(:,:), w_recids_c_d(:,:)
   logical, device, allocatable :: w_lskipsec_d(:), w_lcomprec_d(:)

   real,    device, allocatable :: c_secareas_d(:), c_secdist_d(:)
   real,    device, allocatable :: c_recw_d(:,:), c_wfc_d(:,:)
   integer, device, allocatable :: c_secfacids_d(:), c_secbndloc_d(:,:)
   integer, device, allocatable :: c_recids_u_d(:,:), c_recids_v_d(:,:), c_recids_w_d(:,:), c_recids_c_d(:,:)
   logical, device, allocatable :: c_lskipsec_d(:), c_lcomprec_d(:)

   ! Everything indexed by facet (facnorm_d, facz0_d, facz0h_d, faclGR_d,
   ! facT1_d, the green-roof properties and the accumulators) is declared and
   ! transferred in modcuda - see initFacetsDevice there - so that all facet
   ! transfers are in one place and happen after readinitfiles.
   ! Per-section moisture tendency increment, scattered into qtp in a second
   ! pass. Keeping it out of the main kernel means that kernel never takes qtp
   ! as an argument, which matters because qtp_d does not exist when lmoist is
   ! off - and passing an unallocated device array faults the kernel even where
   ! no branch reads it.
   real, device, allocatable :: qflux_sec_d(:), hflux_sec_d(:)

   ! Scratch copy of a tendency taken before a wall function runs, so that its
   ! contribution alone can be added to tau_x/tau_y/tau_z or thl_flux.
   real, device, allocatable :: rhs_ibm_d(:,:,:)

   ! iwallmom = 4: the Monin-Obukhov state of the sections of each grid, the eight bound_info
   ! mo_* arrays as the columns of one array (MO_OBL ... MO_WQT). Mirrored by init_ibm_device
   ! from the host arrays, which by then hold the cold-start zeros or the initm restart state,
   ! and pulled back by pullMOStateHost for bldump and the restart file. Allocated whenever the
   ! grid has sections, under every iwallmom, so that the wall-function kernels can take them
   ! as arguments: an unallocated device dummy faults the kernel even where no branch reads it.
   integer, parameter :: MO_OBL = 1, MO_TSKIN = 2, MO_QSKIN = 3, MO_USTAR = 4, &
                         MO_CS = 5, MO_CSU = 6, MO_WTHL = 7, MO_WQT = 8, MO_N = 8
   real,    device, allocatable :: u_mo_d(:,:), v_mo_d(:,:), w_mo_d(:,:), c_mo_d(:,:)
   logical, device, allocatable :: lfacmo_d(:)                 ! per facet; .false. unless iwallmom = 4
   logical, device, allocatable :: lmocsec_d(:)                ! per c section: updated by mo_cells_update_device
   integer, device, allocatable :: mosec_c_d(:), mosec_cell_d(:)
   real,    device, allocatable :: c_bnddst_d(:)               ! boundary-point distance (mo_cells_update)
#endif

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

     ! Per-section quantities that follow from the geometry alone, built once by
     ! build_wallfun_cache. The host wall functions read these directly and the
     ! device mirrors are a straight copy of them, so there is one derivation
     ! rather than two that have to be kept in step.
     real   , allocatable :: secdist_loc(:)   ! wall distance, reconstruction offset included
     integer, allocatable :: bndloc_loc(:,:)  ! boundary point, rank-local ijk
     integer, allocatable :: recloc_u(:,:)    ! reconstruction cells, rank-local ijk
     integer, allocatable :: recloc_v(:,:)
     integer, allocatable :: recloc_w(:,:)
     integer, allocatable :: recloc_c(:,:)
     real   , allocatable :: recw_loc(:,:)    ! trilinear offsets, RECW_N columns
     real   , allocatable :: wfc_loc(:,:)     ! roughness terms, WFC_N columns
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
#if !defined(_GPU) || defined(UDALES_DEBUG)
   ! Per-facet totals as the host wall functions accumulate them, before the
   ! area normalisation and MPI reduction that only happen under lwritefac.
   ! They exist so the tests have something to compare against, so they follow
   ! the host routines out of a GPU release build.
   real, allocatable :: fac_tau_raw(:)
   real, allocatable :: fac_htc_raw(:), fac_cth_raw(:), fac_pres_raw(:), fac_pres2_raw(:)
#endif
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

   !> Index of the cell containing coordinate p on a monotonically increasing grid.
   !!
   !! Returns the position (1-based, as the grid arrays all start at index 1) of the
   !! last element of `grid` that p is greater than or equal to, and 0 when p lies
   !! below grid(1). This is the same result as
   !!     findloc(p >= grid, .true., 1, back=.true.)
   !! which is how it used to be written. Because `grid` is monotonically increasing,
   !! the mask (p >= grid) is .true. for a leading run of elements only, so the last
   !! .true. position is simply the number of .true. values and count() is exact.
   !!
   !! count() is used rather than findloc() because the NVHPC runtime does not
   !! implement FINDLOC for logical arrays - a GPU build aborts at run time with
   !! "FINDLOC: unimplemented for data type" the first time this line is reached.
   !! That only happens for geometries with facet sections close enough to a wall to
   !! need full reconstruction, which is why it went unnoticed on grid-aligned cases.
   !!
   !! The monotonicity requirement is asserted by tests_ibm_cell_lookup.
   pure integer function cell_index(p, grid)
     real, intent(in) :: p
     real, intent(in) :: grid(:)

     cell_index = count(p >= grid)

   end function cell_index

   subroutine initibm
     use modglobal, only : libm, xhat, yhat, zhat, vec0, &
                           ib, ie, ih, jb, je, jh, kb, ke, kh, nsv, &
                           iwallmom, lmoist, ltempeq, cexpnr, nfcts, lwritefac, iwallmom_mo
     use modmpi,    only : myid
#if defined(_GPU)
     use modmpi,    only : halo_exchange_device
#else
     use m_halo,    only : halo_exchange
#endif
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
#if defined(_GPU)
     ! Exchanged on the device through the packed routine (see modmpi); the
     ! 2DECOMP datatype exchange cost ~3 s per mask on a 256^3 case split in x.
     !$acc data create(mask_u, mask_v, mask_w)
     !$acc update device(mask_u, mask_v, mask_w)
     !$acc host_data use_device(mask_u, mask_v, mask_w)
     call halo_exchange_device(mask_u, ih, jh)
     call halo_exchange_device(mask_v, ih, jh)
     call halo_exchange_device(mask_w, ih, jh)
     !$acc end host_data
     !$acc update host(mask_u, mask_v, mask_w)
     !$acc end data
#else
     call halo_exchange(mask_u, 3)
     call halo_exchange(mask_v, 3)
     call halo_exchange(mask_w, 3)
#endif

#if !defined(_GPU) || defined(UDALES_DEBUG)
     if (iwallmom > 1) allocate(fac_tau_raw(1:nfcts))
     if (ltempeq .or. lmoist .or. lwritefac) then
       allocate(fac_htc_raw(1:nfcts), fac_cth_raw(1:nfcts))
       allocate(fac_pres_raw(1:nfcts), fac_pres2_raw(1:nfcts))
     end if
#endif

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
#if defined(_GPU)
       !$acc data create(mask_c)
       !$acc update device(mask_c)
       !$acc host_data use_device(mask_c)
       call halo_exchange_device(mask_c, ih, jh)
       !$acc end host_data
       !$acc update host(mask_c)
       !$acc end data
#else
       call halo_exchange(mask_c, 3)
#endif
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

#if defined(_GPU)
   !> Mirror the IBM geometry onto the device.
   !!
   !! Which of these arrays exist depends on iwallmom, ltempeq, lmoist, nsv and
   !! lwritefac. Rather than restating those conditions - and drifting from them
   !! later - this mirrors whatever initibm actually allocated.
   !!
   !! Geometry only. The facet state (temperatures, green-roof properties,
   !! accumulators) is mirrored by modcuda::initFacetsDevice, because it is
   !! not final until readinitfiles has run - a warm start restores it there -
   !! and this routine used to run before that, from inside initibm. It is now
   !! called from program.f90, after initCUDA, so that every device
   !! initialisation happens in one place and after all host initialisation.
   subroutine init_ibm_device
     use modglobal, only : libm, ib, ie, ih, jb, je, jh, kb, ke, kh, iwallmom, nfcts
     implicit none

     if (.not. libm) return

     ! Bounds are stated explicitly, as everywhere else device memory is
     ! allocated, so that the halo-relative extents the kernels index from
     ! (ib-ih, kb-kh) are visible here rather than inherited from the host
     ! array. test_ibm_device_geometry asserts they match.
     if (allocated(mask_u)) then
       allocate(mask_u_d(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh))
       mask_u_d = mask_u
     end if
     if (allocated(mask_v)) then
       allocate(mask_v_d(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh))
       mask_v_d = mask_v
     end if
     if (allocated(mask_w)) then
       allocate(mask_w_d(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh))
       mask_w_d = mask_w
     end if
     if (allocated(mask_c)) then
       allocate(mask_c_d(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh))
       mask_c_d = mask_c
     end if

     ! The point lists are 1-based on the host, so these bounds match directly.
     if (allocated(solid_info_u%solpts_loc) .and. solid_info_u%nsolptsrank > 0) then
       allocate(solpts_u_d(solid_info_u%nsolptsrank,3))
       solpts_u_d = solid_info_u%solpts_loc
     end if
     if (allocated(solid_info_v%solpts_loc) .and. solid_info_v%nsolptsrank > 0) then
       allocate(solpts_v_d(solid_info_v%nsolptsrank,3))
       solpts_v_d = solid_info_v%solpts_loc
     end if
     if (allocated(solid_info_w%solpts_loc) .and. solid_info_w%nsolptsrank > 0) then
       allocate(solpts_w_d(solid_info_w%nsolptsrank,3))
       solpts_w_d = solid_info_w%solpts_loc
     end if
     if (allocated(solid_info_c%solpts_loc) .and. solid_info_c%nsolptsrank > 0) then
       allocate(solpts_c_d(solid_info_c%nsolptsrank,3))
       solpts_c_d = solid_info_c%solpts_loc
     end if

     if (allocated(bound_info_u%bndpts_loc) .and. bound_info_u%nbndptsrank > 0) then
       allocate(bndpts_u_d(bound_info_u%nbndptsrank,3))
       bndpts_u_d = bound_info_u%bndpts_loc
     end if
     if (allocated(bound_info_v%bndpts_loc) .and. bound_info_v%nbndptsrank > 0) then
       allocate(bndpts_v_d(bound_info_v%nbndptsrank,3))
       bndpts_v_d = bound_info_v%bndpts_loc
     end if
     if (allocated(bound_info_w%bndpts_loc) .and. bound_info_w%nbndptsrank > 0) then
       allocate(bndpts_w_d(bound_info_w%nbndptsrank,3))
       bndpts_w_d = bound_info_w%bndpts_loc
     end if
     if (allocated(bound_info_c%bndpts_loc) .and. bound_info_c%nbndptsrank > 0) then
       allocate(bndpts_c_d(bound_info_c%nbndptsrank,3))
       bndpts_c_d = bound_info_c%bndpts_loc
     end if

     if (iwallmom > 1) then
     call mirror_sections(bound_info_u, u_secareas_d, u_secdist_d, u_recw_d, u_wfc_d, &
                          u_secfacids_d, u_secbndloc_d, &
                          u_recids_u_d, u_recids_v_d, u_recids_w_d, u_recids_c_d, &
                          u_lskipsec_d, u_lcomprec_d)
     call mirror_sections(bound_info_v, v_secareas_d, v_secdist_d, v_recw_d, v_wfc_d, &
                          v_secfacids_d, v_secbndloc_d, &
                          v_recids_u_d, v_recids_v_d, v_recids_w_d, v_recids_c_d, &
                          v_lskipsec_d, v_lcomprec_d)
     call mirror_sections(bound_info_w, w_secareas_d, w_secdist_d, w_recw_d, w_wfc_d, &
                          w_secfacids_d, w_secbndloc_d, &
                          w_recids_u_d, w_recids_v_d, w_recids_w_d, w_recids_c_d, &
                          w_lskipsec_d, w_lcomprec_d)

       call mirror_mo_state(bound_info_u, u_mo_d)
       call mirror_mo_state(bound_info_v, v_mo_d)
       call mirror_mo_state(bound_info_w, w_mo_d)

       allocate(rhs_ibm_d(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh))

     end if

     ! The per-facet Monin-Obukhov flag the wall functions test for every section:
     ! all false unless iwallmom = 4 (initibm_mo allocates lfacmo only then).
     if (nfcts > 0) then
       allocate(lfacmo_d(nfcts))
       if (allocated(lfacmo)) then
         lfacmo_d = lfacmo
       else
         lfacmo_d = .false.
       end if
     end if

     ! The heat wall function works on the cell-centred sections, which exist
     ! under a different condition from the momentum ones.
     if (allocated(bound_info_c%secareas_loc) .and. bound_info_c%nfctsecsrank > 0) then
       call mirror_sections(bound_info_c, c_secareas_d, c_secdist_d, c_recw_d, c_wfc_d, &
                            c_secfacids_d, c_secbndloc_d, &
                            c_recids_u_d, c_recids_v_d, c_recids_w_d, c_recids_c_d, &
                            c_lskipsec_d, c_lcomprec_d)

       if (bound_info_c%nfctsecsrank > 0) then
         allocate(qflux_sec_d(bound_info_c%nfctsecsrank))
         allocate(hflux_sec_d(bound_info_c%nfctsecsrank))

         call mirror_mo_state(bound_info_c, c_mo_d)
         allocate(c_bnddst_d(bound_info_c%nfctsecsrank)); c_bnddst_d = bound_info_c%bnddst_loc
         ! the c sections mo_cells_update_device updates (initibm_mocells); none unless iwallmom = 4
         allocate(lmocsec_d(bound_info_c%nfctsecsrank))
         if (allocated(lmocsec)) then
           lmocsec_d = lmocsec
         else
           lmocsec_d = .false.
         end if
         if (nmosecs_c > 0) then
           allocate(mosec_c_d(nmosecs_c));    mosec_c_d    = mosec_c(1:nmosecs_c)
           allocate(mosec_cell_d(nmosecs_c)); mosec_cell_d = mosec_cell(1:nmosecs_c)
         end if
       end if
     end if

   end subroutine init_ibm_device

   !> Mirror the eight Monin-Obukhov state arrays of one grid (alloc_mo_state) as the columns
   !! of one device array; zeros when the host has none (iwallmom /= 4). Nothing on a rank
   !! without sections, as mirror_sections.
   subroutine mirror_mo_state(bi, mo)
     implicit none
     type(bound_info_type), intent(in) :: bi
     real, device, allocatable, intent(out) :: mo(:,:)
     real, allocatable :: tmp(:,:)
     integer :: n

     n = bi%nfctsecsrank
     if (n < 1) return
     allocate(tmp(n,MO_N))
     tmp = 0.
     if (allocated(bi%mo_obl)) then
       tmp(:,MO_OBL)   = bi%mo_obl
       tmp(:,MO_TSKIN) = bi%mo_tskin
       tmp(:,MO_QSKIN) = bi%mo_qskin
       tmp(:,MO_USTAR) = bi%mo_ustar
       tmp(:,MO_CS)    = bi%mo_cs
       tmp(:,MO_CSU)   = bi%mo_csu
       tmp(:,MO_WTHL)  = bi%mo_wthl
       tmp(:,MO_WQT)   = bi%mo_wqt
     end if
     allocate(mo(n,MO_N)); mo = tmp
     deallocate(tmp)
   end subroutine mirror_mo_state

   !> Bring the Monin-Obukhov state of every grid back to the host bound_info arrays, with
   !! the first-level cell gradients (modcuda), for bldump (mo_facet_means) and the initm
   !! restart file (mo_write_restart).
   subroutine pullMOStateHost
     use modcuda, only : pullMOCellsHost
     implicit none
     call pull_grid(bound_info_u, u_mo_d)
     call pull_grid(bound_info_v, v_mo_d)
     call pull_grid(bound_info_w, w_mo_d)
     call pull_grid(bound_info_c, c_mo_d)
     call pullMOCellsHost

   contains

     subroutine pull_grid(bi, mo)
       type(bound_info_type), intent(inout) :: bi
       real, device, allocatable, intent(in) :: mo(:,:)
       real, allocatable :: tmp(:,:)
       if (.not. allocated(mo)) return
       if (.not. allocated(bi%mo_obl)) return
       allocate(tmp(bi%nfctsecsrank,MO_N))
       tmp = mo
       bi%mo_obl   = tmp(:,MO_OBL)
       bi%mo_tskin = tmp(:,MO_TSKIN)
       bi%mo_qskin = tmp(:,MO_QSKIN)
       bi%mo_ustar = tmp(:,MO_USTAR)
       bi%mo_cs    = tmp(:,MO_CS)
       bi%mo_csu   = tmp(:,MO_CSU)
       bi%mo_wthl  = tmp(:,MO_WTHL)
       bi%mo_wqt   = tmp(:,MO_WQT)
       deallocate(tmp)
     end subroutine pull_grid
   end subroutine pullMOStateHost

   !> Copy one bound_info's per-rank section arrays onto the device.
   !!
   !! Everything the kernels need in a derived form - the wall distance, the
   !! rank-local indices, the trilinear offsets and the roughness terms - is
   !! built once by build_wallfun_cache, which the host wall functions read as
   !! well. Nothing is recomputed here, so the two paths cannot drift apart.
   subroutine mirror_sections(bi, areas, dst, recw, wfc, facids, bndloc, &
                              rids_u, rids_v, rids_w, rids_c, skip, comp)
     implicit none
     type(bound_info_type), intent(in) :: bi
     real,    device, allocatable, intent(out) :: areas(:), dst(:), recw(:,:), wfc(:,:)
     integer, device, allocatable, intent(out) :: facids(:), bndloc(:,:)
     integer, device, allocatable, intent(out) :: rids_u(:,:), rids_v(:,:), rids_w(:,:), rids_c(:,:)
     logical, device, allocatable, intent(out) :: skip(:), comp(:)
     integer :: n

     n = bi%nfctsecsrank

     ! A rank can own no sections at all. Allocating zero bytes on the device is
     ! a fatal error under nvfortran, so leave these unallocated and let the
     ! callers skip the direction entirely.
     if (n < 1) return

     allocate(areas(n));       areas  = bi%secareas_loc
     allocate(dst(n));         dst    = bi%secdist_loc
     allocate(recw(n,RECW_N)); recw   = bi%recw_loc
     allocate(wfc(n,WFC_N));   wfc    = bi%wfc_loc
     allocate(facids(n));      facids = bi%secfacids_loc
     allocate(bndloc(n,3));    bndloc = bi%bndloc_loc
     allocate(rids_u(n,3));    rids_u = bi%recloc_u
     allocate(rids_v(n,3));    rids_v = bi%recloc_v
     allocate(rids_w(n,3));    rids_w = bi%recloc_w
     allocate(rids_c(n,3));    rids_c = bi%recloc_c
     allocate(skip(n));        skip   = bi%lskipsec_loc
     allocate(comp(n));        comp   = bi%lcomprec_loc

   end subroutine mirror_sections


   !> Check that the device mirrors carry the host cache unchanged.
   !!
   !! The cache itself is checked against the expressions it replaced by
   !! check_wallfun_cache, which is host code and runs on a CPU build too. All
   !! that is left here is that mirror_sections copied it faithfully.
   subroutine check_ibm_section_cache(problem)
     implicit none
     character(len=*), intent(out) :: problem

     call check_wallfun_cache(problem)
     if (problem /= '') return

     if (allocated(u_secdist_d)) &
       call check_one('u', bound_info_u, bound_info_u%nfctsecsrank, &
                      u_secdist_d, u_recw_d, u_wfc_d, u_secbndloc_d, &
                      u_recids_u_d, u_recids_v_d, u_recids_w_d, u_recids_c_d)
     if (allocated(v_secdist_d)) &
       call check_one('v', bound_info_v, bound_info_v%nfctsecsrank, &
                      v_secdist_d, v_recw_d, v_wfc_d, v_secbndloc_d, &
                      v_recids_u_d, v_recids_v_d, v_recids_w_d, v_recids_c_d)
     if (allocated(w_secdist_d)) &
       call check_one('w', bound_info_w, bound_info_w%nfctsecsrank, &
                      w_secdist_d, w_recw_d, w_wfc_d, w_secbndloc_d, &
                      w_recids_u_d, w_recids_v_d, w_recids_w_d, w_recids_c_d)
     if (allocated(c_secdist_d)) &
       call check_one('c', bound_info_c, bound_info_c%nfctsecsrank, &
                      c_secdist_d, c_recw_d, c_wfc_d, c_secbndloc_d, &
                      c_recids_u_d, c_recids_v_d, c_recids_w_d, c_recids_c_d)

   contains

     subroutine check_one(tag, bi, n, dst, recw, wfc, bndloc, ru, rv, rw, rc)
       implicit none
       character(len=*), intent(in) :: tag
       type(bound_info_type), intent(in) :: bi
       integer, intent(in) :: n
       real,    device, intent(in) :: dst(n), recw(n,RECW_N), wfc(n,WFC_N)
       integer, device, intent(in) :: bndloc(n,3)
       integer, device, intent(in) :: ru(n,3), rv(n,3), rw(n,3), rc(n,3)

       real,    allocatable :: dst_b(:), recw_b(:,:), wfc_b(:,:)
       integer, allocatable :: bnd_b(:,:), ru_b(:,:), rv_b(:,:), rw_b(:,:), rc_b(:,:)

       if (problem /= '') return
       if (n < 1) return

       allocate(dst_b(n), recw_b(n,RECW_N), wfc_b(n,WFC_N))
       allocate(bnd_b(n,3), ru_b(n,3), rv_b(n,3), rw_b(n,3), rc_b(n,3))
       dst_b = dst; recw_b = recw; wfc_b = wfc
       bnd_b = bndloc; ru_b = ru; rv_b = rv; rw_b = rw; rc_b = rc

       if (any(dst_b  /= bi%secdist_loc)) call flag(tag, 'wall distance mirror')
       if (any(recw_b /= bi%recw_loc))    call flag(tag, 'trilinear offset mirror')
       if (any(wfc_b  /= bi%wfc_loc))     call flag(tag, 'roughness term mirror')
       if (any(bnd_b  /= bi%bndloc_loc))  call flag(tag, 'boundary point mirror')
       if (any(ru_b   /= bi%recloc_u))    call flag(tag, 'u reconstruction cell mirror')
       if (any(rv_b   /= bi%recloc_v))    call flag(tag, 'v reconstruction cell mirror')
       if (any(rw_b   /= bi%recloc_w))    call flag(tag, 'w reconstruction cell mirror')
       if (any(rc_b   /= bi%recloc_c))    call flag(tag, 'c reconstruction cell mirror')

       deallocate(dst_b, recw_b, wfc_b, bnd_b, ru_b, rv_b, rw_b, rc_b)

     end subroutine check_one

     subroutine flag(tag, what)
       implicit none
       character(len=*), intent(in) :: tag, what

       if (problem == '') problem = 'ibm section cache ('//tag//'): '//what
     end subroutine flag

   end subroutine check_ibm_section_cache



   !> Device counterpart of wallfunmom, for one staggered direction.
   !!
   !! align is 1, 2 or 3 for the u, v and w sections, and replaces the procedure
   !! pointers the host version uses to pick an interpolation stencil: those
   !! cannot be called from a kernel. Because the host passes dir = xhat, yhat
   !! or zhat, every dot_product with dir reduces to a single component, which
   !! is what align indexes here. Those reductions are exact, not approximate:
   !! multiplying by an exact 0 or 1 and summing changes no bits.
   !!
   !! Both scatters need atomics. Several facet sections can share one boundary
   !! point, and many share a facet, so neither rhs nor fac_tau is written by a
   !! single iteration only.
   !!
   !! Everything the host recomputes per section from fixed geometry - the local
   !! indices, the wall distance, the trilinear offsets and the roughness terms
   !! - is read from the caches mirror_sections builds. What is left depends on
   !! the solution: the interpolation, the local frame and the stress.
   subroutine wallfunmom_device(align, rhs, nsec, nfct, &
                                secareas, secfacids, secbndloc, secdist, recw, wfc, &
                                recids_u, recids_v, recids_w, recids_c, &
                                lskipsec, lcomprec, fac_tau, mo)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, &
                           iwallmom, eps1, grav, prandtlturb, &
                           iwallmom_mo, iwalltemp, iwallmoist, ustin, fkar, lmoist, rv, rd
     use modcuda,   only : u0_d, v0_d, w0_d, thl0_d, qt0_d, dxdydzfi_d, dxdydzhi_d, dzf_d, dzh_d
     use modibmdata, only : bctfz, bcqfz
     use modsurface, only : mo_local_update_dev, dqskin_max
     implicit none

     integer, intent(in) :: align, nsec, nfct
     real,    device, intent(inout) :: rhs(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
     real,    device, intent(in)    :: secareas(nsec), secdist(nsec)
     real,    device, intent(in)    :: recw(nsec,RECW_N), wfc(nsec,WFC_N)
     integer, device, intent(in)    :: secfacids(nsec), secbndloc(nsec,3)
     integer, device, intent(in)    :: recids_u(nsec,3), recids_v(nsec,3)
     integer, device, intent(in)    :: recids_w(nsec,3), recids_c(nsec,3)
     logical, device, intent(in)    :: lskipsec(nsec), lcomprec(nsec)
     real,    device, intent(inout) :: fac_tau(nfct)
     real,    device, intent(inout) :: mo(nsec,MO_N)

     integer :: sec, fac, i, j, k, iwm, iwt, iwq
     logical :: norec, lstab, lmo, lmosec, lneedT, lmoi, lqfac
     real    :: area, dist, stress, stress_dir, momvol, Tair, qtair, utan, ctm, wk, wkm
     real    :: ux, uy, uz, nx, ny, nz, sx, sy, sz, tx, ty, tz, smagi
     real    :: a_is, sig, logdz
     real    :: ustin_l, fkar_l, grav_l, rv_l, rd_l, bctfz_l, bcqfz_l, cveg_l, dqmax_l
     real    :: obl, tskin, qskin, ustar, cs, csu, wthl, wqt, wthl_up, wqt_up
     real    :: Tfac_l, z0_l, z0h_l   ! facet properties copied out of the device arrays for the acc routines
     logical :: lwater_l
     real    :: qsat, hurel, resc, ress, presc_q

     if (nsec < 1) return

     ! Hoisted: reading these from inside the region would pull whole modules,
     ! and bound_info in particular, into the kernel parameter space.
     norec = lnorec
     iwm = iwallmom
     iwt = iwalltemp
     iwq = iwallmoist
     lmo = (iwm == iwallmom_mo)
     lmoi = lmoist
     ! the stability-corrected wall function (wfuno): iwallmom = 2, and the facets of iwallmom = 4
     ! steeper than mo_maxslope when the facet temperature is known (iwalltemp = 2), as the host
     lstab = (iwm == 2) .or. (lmo .and. (iwt == 2))
     ustin_l = ustin
     fkar_l  = fkar
     grav_l  = grav
     rv_l    = rv
     rd_l    = rd
     bctfz_l = bctfz
     bcqfz_l = bcqfz
     cveg_l  = cveg_gr
     dqmax_l = dqskin_max

     !$acc parallel loop default(present) &
     !$acc   private(fac, i, j, k, area, dist, stress, stress_dir, momvol, &
     !$acc           Tair, qtair, utan, ctm, ux, uy, uz, nx, ny, nz, sx, sy, sz, &
     !$acc           tx, ty, tz, smagi, a_is, sig, logdz, wk, wkm, lmosec, lneedT, lqfac, &
     !$acc           obl, tskin, qskin, ustar, cs, csu, wthl, wqt, wthl_up, wqt_up, &
     !$acc           qsat, hurel, resc, ress, presc_q, Tfac_l, z0_l, z0h_l, lwater_l) &
     !$acc   firstprivate(norec, iwm, iwt, iwq, lmo, lmoi, lstab, ustin_l, fkar_l, grav_l, rv_l, rd_l, &
     !$acc                bctfz_l, bcqfz_l, cveg_l, dqmax_l)
     do sec = 1, nsec
       if (lskipsec(sec)) cycle

       ! log(dist/z0) is fixed geometry, so it is read rather than computed, and
       ! the test it gates is hoisted above the interpolation: the host tests it
       ! afterwards, but the interpolation has no side effect, so a section that
       ! fails here skips the whole gather instead of only the stress.
       logdz = wfc(sec,WFC_LOGDZ)
       if (logdz <= 1.) cycle

       area = secareas(sec)
       fac  = secfacids(sec)
       nx   = facnorm_d(fac,1)
       ny   = facnorm_d(fac,2)
       nz   = facnorm_d(fac,3)

       ! iwallmom = 4: a Monin-Obukhov facet section. Its guard divides by log(dist/z0h) too
       ! (host: log(dist/max(z0,z0h)) = min(logdz, WFC_LOGDZH)); tested here, before the
       ! gather, for the same reason as logdz.
       lmosec = lmo .and. lfacmo_d(fac)
       if (lmosec .and. (wfc(sec,WFC_LOGDZH) <= 1.)) cycle
       lneedT = lstab .or. lmosec

       i = secbndloc(sec,1)
       j = secbndloc(sec,2)
       k = secbndloc(sec,3)

       dist = secdist(sec)
       Tair = 0.
       qtair = 0.
       if (lcomprec(sec) .or. norec) then
         ! Velocity at the boundary point itself.
         select case (align)
         case (1)
           ux = u0_d(i,j,k)
           uy = 0.25 * (v0_d(i,j,k) + v0_d(i,j+1,k) + v0_d(i-1,j,k) + v0_d(i-1,j+1,k))
           uz = 0.25 * (w0_d(i,j,k) + w0_d(i,j,k+1) + w0_d(i-1,j,k) + w0_d(i-1,j,k+1))
           if (lneedT) Tair = 0.5 * (thl0_d(i  ,j,k)*mask_c_d(i  ,j,k)*(2.-mask_c_d(i-1,j,k)) &
                                  +  thl0_d(i-1,j,k)*mask_c_d(i-1,j,k)*(2.-mask_c_d(i  ,j,k)))
           if (lmosec) qtair = 0.5 * (qt0_d(i  ,j,k)*mask_c_d(i  ,j,k)*(2.-mask_c_d(i-1,j,k)) &
                                   +  qt0_d(i-1,j,k)*mask_c_d(i-1,j,k)*(2.-mask_c_d(i  ,j,k)))
         case (2)
           ux = 0.25 * (u0_d(i,j,k) + u0_d(i+1,j,k) + u0_d(i,j-1,k) + u0_d(i+1,j-1,k))
           uy = v0_d(i,j,k)
           uz = 0.25 * (w0_d(i,j,k) + w0_d(i,j,k+1) + w0_d(i,j-1,k) + w0_d(i,j-1,k+1))
           if (lneedT) Tair = 0.5 * (thl0_d(i,j  ,k)*mask_c_d(i,j  ,k)*(2.-mask_c_d(i,j-1,k)) &
                                   + thl0_d(i,j-1,k)*mask_c_d(i,j-1,k)*(2.-mask_c_d(i,j  ,k)))
           if (lmosec) qtair = 0.5 * (qt0_d(i,j  ,k)*mask_c_d(i,j  ,k)*(2.-mask_c_d(i,j-1,k)) &
                                    + qt0_d(i,j-1,k)*mask_c_d(i,j-1,k)*(2.-mask_c_d(i,j  ,k)))
         case default
           ! Same expressions as the host's interp_velocity_w / interp_scalar_w:
           ! zh(k) is not midway between zf(k-1) and zf(k) on a stretched grid, so
           ! level k is weighted by dzf(k-1) and level k-1 by dzf(k); a solid
           ! neighbour (mask_c = 0) drops out of the scalar interpolation.
           ux = 0.5 * ((u0_d(i,j,k  ) + u0_d(i+1,j,k  ))*dzf_d(k-1) &
                     + (u0_d(i,j,k-1) + u0_d(i+1,j,k-1))*dzf_d(k  )) / (2.*dzh_d(k))
           uy = 0.5 * ((v0_d(i,j,k  ) + v0_d(i,j+1,k  ))*dzf_d(k-1) &
                     + (v0_d(i,j,k-1) + v0_d(i,j+1,k-1))*dzf_d(k  )) / (2.*dzh_d(k))
           uz = w0_d(i,j,k)
           if (lneedT) then
             wk  = dzf_d(k-1)*mask_c_d(i,j,k  )
             wkm = dzf_d(k  )*mask_c_d(i,j,k-1)
             if (wk + wkm > 0.) then
               Tair = (thl0_d(i,j,k)*wk + thl0_d(i,j,k-1)*wkm) / (wk + wkm)
               if (lmosec) qtair = (qt0_d(i,j,k)*wk + qt0_d(i,j,k-1)*wkm) / (wk + wkm)
             else
               Tair = 0.
               qtair = 0.
             end if
           end if
         end select
       else
         ux = trilinear_device(u0_d, recids_u(sec,1), recids_u(sec,2), recids_u(sec,3), &
                               recw(sec,RECW_U), recw(sec,RECW_U+1), recw(sec,RECW_U+2))
         uy = trilinear_device(v0_d, recids_v(sec,1), recids_v(sec,2), recids_v(sec,3), &
                               recw(sec,RECW_V), recw(sec,RECW_V+1), recw(sec,RECW_V+2))
         uz = trilinear_device(w0_d, recids_w(sec,1), recids_w(sec,2), recids_w(sec,3), &
                               recw(sec,RECW_W), recw(sec,RECW_W+1), recw(sec,RECW_W+2))
         if (lneedT) &
           Tair = trilinear_device(thl0_d, recids_c(sec,1), recids_c(sec,2), recids_c(sec,3), &
                                   recw(sec,RECW_C), recw(sec,RECW_C+1), recw(sec,RECW_C+2))
         if (lmosec) &
           qtair = trilinear_device(qt0_d, recids_c(sec,1), recids_c(sec,2), recids_c(sec,3), &
                                    recw(sec,RECW_C), recw(sec,RECW_C+1), recw(sec,RECW_C+2))
       end if

       if (abs(ux) < eps1 .and. abs(uy) < eps1 .and. abs(uz) < eps1) cycle

       ! local_coords: span = norm x uvec, normalised; strm = span x norm.
       ! One reciprocal and three multiplies rather than three divisions, which
       ! is what local_coords does on the host too - in double precision on a
       ! 1:64 FP64 device a division is not a cheap operation.
       sx = ny*uz - nz*uy
       sy = nz*ux - nx*uz
       sz = nx*uy - ny*ux
       if (abs(sx) < eps1 .and. abs(sy) < eps1 .and. abs(sz) < eps1) cycle
       smagi = 1./sqrt(sx*sx + sy*sy + sz*sz)
       sx = sx * smagi
       sy = sy * smagi
       sz = sz * smagi
       tx = sy*nz - sz*ny
       ty = sz*nx - sx*nz
       tz = sx*ny - sy*nx

       utan = ux*tx + uy*ty + uz*tz

       if (lmosec .and. (iwt == 2)) then
         ! iwallmom = 4, iwalltemp = 2: local Monin-Obukhov from the facet temperature (DALES isurf 2;
         ! lmostlocal), stress u*^2 (host: mo_section_tskin). The fluxes of this state are not
         ! applied here (wallfunheat does that on the c-grid sections).
         lqfac = lmoi .and. (faclGR_d(fac) .or. facwater_d(fac))
         qsat = 0.; hurel = 0.; resc = 0.; ress = 0.; presc_q = 0.
         if (lqfac) then
           if (iwq == 2) then
             qsat  = facqsat_d(fac)
             hurel = fachurel_d(fac)
             resc  = facf_d(fac,4)
             ress  = facf_d(fac,5)
           else
             presc_q = bcqfz_l
             if (facfluxset_d(fac)) presc_q = facfluxq_d(fac)
           end if
         end if
         obl   = mo(sec,MO_OBL)
         tskin = mo(sec,MO_TSKIN)
         qskin = mo(sec,MO_QSKIN)
         ustar = mo(sec,MO_USTAR)
         cs    = mo(sec,MO_CS)
         csu   = mo(sec,MO_CSU)
         wthl  = mo(sec,MO_WTHL)
         wqt   = mo(sec,MO_WQT)
         Tfac_l = facT1_d(fac); z0_l = facz0_d(fac); z0h_l = facz0h_d(fac); lwater_l = facwater_d(fac)
         call mo_section_tskin_dev(obl, tskin, qskin, ustar, cs, csu, wthl, wqt, &
                                   Tair, qtair, utan, dist, Tfac_l, z0_l, z0h_l, &
                                   lqfac, iwq, lwater_l, qsat, hurel, resc, ress, presc_q, .true., &
                                   ustin_l, fkar_l, grav_l, rv_l, rd_l, cveg_l, dqmax_l)
         mo(sec,MO_OBL)   = obl
         mo(sec,MO_TSKIN) = tskin
         mo(sec,MO_QSKIN) = qskin
         mo(sec,MO_USTAR) = ustar
         mo(sec,MO_CS)    = cs
         mo(sec,MO_CSU)   = csu
         mo(sec,MO_WTHL)  = wthl
         mo(sec,MO_WQT)   = wqt
         stress = ustar**2
       else if (lmosec) then
         ! iwallmom = 4: local Monin-Obukhov (DALES isurf 4, or 3 with ustin; lmostlocal), stress u*^2,
         ! from the prescribed facet fluxes (positive into the surface, so negated to upward-positive)
         wthl_up = -bctfz_l
         if (facfluxset_d(fac)) wthl_up = -facfluxh_d(fac)
         wqt_up = 0.
         if (lmoi .and. (faclGR_d(fac) .or. facwater_d(fac))) then
           wqt_up = -bcqfz_l
           if (facfluxset_d(fac)) wqt_up = -facfluxq_d(fac)
         end if
         obl   = mo(sec,MO_OBL)
         tskin = mo(sec,MO_TSKIN)
         qskin = mo(sec,MO_QSKIN)
         z0_l = facz0_d(fac); z0h_l = facz0h_d(fac)
         if (obl == 0.) then
           ! first visit: the DALES cold start (modstartup readinitfiles, isurf 3/4): surface values
           ! from the first level, L = -0.1, and one surface call before the first time step
           tskin = Tair
           qskin = qtair
           obl   = -0.1
           call mo_local_update_dev(Tair, qtair, utan, dist, z0_l, z0h_l, wthl_up, wqt_up, &
                                    ustin_l, obl, tskin, qskin, ustar, fkar_l, grav_l, rv_l, rd_l)
         end if
         call mo_local_update_dev(Tair, qtair, utan, dist, z0_l, z0h_l, wthl_up, wqt_up, &
                                  ustin_l, obl, tskin, qskin, ustar, fkar_l, grav_l, rv_l, rd_l)
         mo(sec,MO_OBL)   = obl
         mo(sec,MO_TSKIN) = tskin
         mo(sec,MO_QSKIN) = qskin
         mo(sec,MO_USTAR) = ustar
         stress = ustar**2
       else
         if (lstab) then ! stability included: iwallmom = 2, and the steep facets of iwallmom = 4 with iwalltemp = 2
           ctm = mom_transfer_coef_stability_device(utan, dist, Tair, facT1_d(fac), &
                                                    logdz, wfc(sec,WFC_LOGZH), wfc(sec,WFC_COEF), &
                                                    wfc(sec,WFC_CM), wfc(sec,WFC_CH), &
                                                    grav_l, prandtlturb)
         else ! neutral: iwallmom = 3, and the steep facets of iwallmom = 4 with iwalltemp = 1
           ctm = wfc(sec,WFC_CTMNEU)
         end if

         stress = ctm * utan**2
       end if

       ! dir is a unit axis vector, so dot_product(dir, strm) is strm(align) and
       ! dot_product(xhat, norm) is norm(1), and so on.
       if (align == 1) then
         a_is = tx
         sig  = ux
       else if (align == 2) then
         a_is = ty
         sig  = uy
       else
         a_is = tz
         sig  = uz
       end if

       if (lcomprec(sec)) then
         stress_dir = a_is * stress
       else
         stress_dir = sqrt((a_is*nx*stress)**2 + (a_is*ny*stress)**2 + (a_is*nz*stress)**2)
       end if

       stress_dir = sign(stress_dir, sig)

       ! w lives on zh(k), so its control volume is dzh(k) thick; u and v live on zf(k)
       if (align == 3) then
         momvol = stress_dir * area * dxdydzhi_d(k)
       else
         momvol = stress_dir * area * dxdydzfi_d(k)
       end if

       !$acc atomic update
       rhs(i,j,k) = rhs(i,j,k) - momvol

       !$acc atomic update
       fac_tau(fac) = fac_tau(fac) + stress_dir * area
     end do
     !$acc end parallel loop

   end subroutine wallfunmom_device
   !> Trilinear interpolation of a device field at a reconstruction point.
   !!
   !! i, j, k are the rank-local indices of the containing cell and xd, yd, zd
   !! the normalised offsets within it. Both are precomputed per section, so
   !! this is an eight-point gather and nothing else: the grid arrays, the
   !! global-to-local shift and the three divisions the offsets cost are all
   !! resolved once, at initialisation.
   real function trilinear_device(var, i, j, k, xd, yd, zd)
     !$acc routine seq
     use modcuda, only : ib_d, ie_d, jb_d, je_d, kb_d, ke_d, ih_d, jh_d, kh_d
     implicit none

     real, device, intent(in) :: var(ib_d-ih_d:ie_d+ih_d, jb_d-jh_d:je_d+jh_d, kb_d-kh_d:ke_d+kh_d)
     integer, value, intent(in) :: i, j, k
     real,    value, intent(in) :: xd, yd, zd

     trilinear_device = var(i  ,j  ,k  ) * (1-xd)*(1-yd)*(1-zd) + &
                        var(i+1,j  ,k  ) * (  xd)*(1-yd)*(1-zd) + &
                        var(i  ,j+1,k  ) * (1-xd)*(  yd)*(1-zd) + &
                        var(i+1,j+1,k  ) * (  xd)*(  yd)*(1-zd) + &
                        var(i  ,j  ,k+1) * (1-xd)*(1-yd)*(  zd) + &
                        var(i+1,j  ,k+1) * (  xd)*(1-yd)*(  zd) + &
                        var(i  ,j+1,k+1) * (1-xd)*(  yd)*(  zd) + &
                        var(i+1,j+1,k+1) * (  xd)*(  yd)*(  zd)

   end function trilinear_device

   !> Device copy of mom_transfer_coef_stability.
   !!
   !! The roughness terms are passed in already evaluated, from the per-section
   !! cache built at initialisation: logdz = log(dist/z0), logzh = log(z0/z0h),
   !! coef = fkar2/logdz**2, and cmfac, chfac the two (d*fkar2)/logdz**2*b1*sqdz
   !! products. None of them depends on the solution, and together they are the
   !! only logarithms and the only square root the original routine evaluated.
   !! The remaining module constants are passed rather than used, so the routine
   !! carries no module state into the kernel.
   real function mom_transfer_coef_stability_device(utan, dist, Tair, Tsurf, &
                                                    logdz, logzh, coef, cmfac, chfac, &
                                                    grav_in, prandtlturb_in)
     !$acc routine seq
     implicit none
     real, value, intent(in) :: utan, dist, Tair, Tsurf
     real, value, intent(in) :: logdz, logzh, coef, cmfac, chfac
     real, value, intent(in) :: grav_in, prandtlturb_in

     real, parameter :: b1 = 9.4
     real, parameter :: b2 = 4.7
     real :: dT, Ribl0, Ribl1, Fm, Fh, M

     dT = Tair - Tsurf
     Ribl0 = grav_in * dist * dT / (Tsurf * utan**2)

     if (Ribl0 > 0.) then
        Fm = 1./(1. + b2*Ribl0)**2
        Fh = Fm
     else
        Fm = 1. - (b1*Ribl0)/(1. + cmfac*sqrt(abs(Ribl0)))
        Fh = 1. - (b1*Ribl0)/(1. + chfac*sqrt(abs(Ribl0)))
     end if

     M = prandtlturb_in*logdz*sqrt(Fm)/Fh

     Ribl1 = Ribl0 - Ribl0*prandtlturb_in*logzh/(prandtlturb_in*logzh + M)

     if (Ribl1 > 0.) then
        Fm = 1./(1. + b2*Ribl1)**2
     else
        Fm = 1. - (b1*Ribl1)/(1. + cmfac*sqrt(abs(Ribl1)))
     end if

     mom_transfer_coef_stability_device = coef*Fm

   end function mom_transfer_coef_stability_device

   !> Run wallfunmom_device for one direction: 1 = u, 2 = v, 3 = w.
   !!
   !! fac_tau_d is zeroed here rather than by the caller, matching the host
   !! version where fac_tau_loc is a local reset on entry.
   subroutine wallfunmom_dir_device(dirsel, rhs)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, nfcts
     implicit none

     integer, intent(in) :: dirsel
     real, device, intent(inout) :: rhs(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)

     select case (dirsel)
     case (1)
       if (.not. allocated(u_secareas_d)) return
     case (2)
       if (.not. allocated(v_secareas_d)) return
     case (3)
       if (.not. allocated(w_secareas_d)) return
     end select

     fac_tau_d = 0.

     select case (dirsel)
     case (1)
       call wallfunmom_device(1, rhs, bound_info_u%nfctsecsrank, nfcts, &
                              u_secareas_d, u_secfacids_d, u_secbndloc_d, u_secdist_d, &
                              u_recw_d, u_wfc_d, &
                              u_recids_u_d, u_recids_v_d, u_recids_w_d, u_recids_c_d, &
                              u_lskipsec_d, u_lcomprec_d, fac_tau_d, u_mo_d)
     case (2)
       call wallfunmom_device(2, rhs, bound_info_v%nfctsecsrank, nfcts, &
                              v_secareas_d, v_secfacids_d, v_secbndloc_d, v_secdist_d, &
                              v_recw_d, v_wfc_d, &
                              v_recids_u_d, v_recids_v_d, v_recids_w_d, v_recids_c_d, &
                              v_lskipsec_d, v_lcomprec_d, fac_tau_d, v_mo_d)
     case (3)
       call wallfunmom_device(3, rhs, bound_info_w%nfctsecsrank, nfcts, &
                              w_secareas_d, w_secfacids_d, w_secbndloc_d, w_secdist_d, &
                              w_recw_d, w_wfc_d, &
                              w_recids_u_d, w_recids_v_d, w_recids_w_d, w_recids_c_d, &
                              w_lskipsec_d, w_lcomprec_d, fac_tau_d, w_mo_d)
     end select

   end subroutine wallfunmom_dir_device


   !> Device counterpart of wallfunheat.
   !!
   !! Structured like wallfunmom_device: the cell-centred sections, atomics on
   !! every per-facet and per-cell scatter, and the two whole-domain sums taken
   !! as loop reductions rather than running totals.
   !!
   !! flux, htc and cth are reset at the top of each section. On the host they
   !! are procedure-local and therefore survive between iterations, which the
   !! code relies on in configurations it does not really support: with
   !! iwalltemp = 1 and a facet normal matching none of the five axis cases,
   !! flux keeps the previous section's value, and the moisture branch reads htc
   !! from the sensible-heat block that only runs under ltempeq. Neither is
   !! reproducible in a parallel loop. Where the host is well defined - ltempeq
   !! with iwalltemp = 2, which sets both every iteration - the two agree; where
   !! it is not, this contributes zero instead of an arbitrary carried value.
   subroutine wallfunheat_device(nsec, nfct, hflux_sec, qflux_sec, &
                                 secareas, secfacids, secbndloc, secdist, recw, wfc, &
                                 recids_u, recids_v, recids_w, recids_c, &
                                 lskipsec, lcomprec, mo, lmocsec_dev, &
                                 f_htc, f_cth, f_pres, f_pres2, f_hf, f_ef, &
                                 totheat_out, totq_out, mo_wthl_out, mo_wq_out, mo_area_out)
     use modglobal,  only : ib, ie, ih, jb, je, jh, kb, ke, kh, &
                            eps1, grav, prandtlturb, &
                            ltempeq, lmoist, iwalltemp, iwallmoist, lEB, &
                            iwallmom, iwallmom_mo, ustin, fkar, rv, rd
     use modcuda,    only : u0_d, v0_d, w0_d, thl0_d, qt0_d, pres0_d, dxdydzfi_d
     use modibmdata, only : bctfxm, bctfxp, bctfym, bctfyp, bctfz, &
                            bcqfxm, bcqfxp, bcqfyp, bcqfym, bcqfz
     use modsurface, only : min_horv, dqskin_max
     implicit none

     integer, intent(in) :: nsec, nfct
     real,    device, intent(out)   :: hflux_sec(nsec), qflux_sec(nsec)
     real,    device, intent(in)    :: secareas(nsec), secdist(nsec)
     real,    device, intent(in)    :: recw(nsec,RECW_N), wfc(nsec,WFC_N)
     integer, device, intent(in)    :: secfacids(nsec), secbndloc(nsec,3)
     integer, device, intent(in)    :: recids_u(nsec,3), recids_v(nsec,3)
     integer, device, intent(in)    :: recids_w(nsec,3), recids_c(nsec,3)
     logical, device, intent(in)    :: lskipsec(nsec), lcomprec(nsec)
     real,    device, intent(inout) :: mo(nsec,MO_N)
     logical, device, intent(in)    :: lmocsec_dev(nsec)
     real,    device, intent(inout) :: f_htc(nfct), f_cth(nfct), f_pres(nfct), f_pres2(nfct)
     real,    device, intent(inout) :: f_hf(nfct), f_ef(nfct)
     real,    intent(out) :: totheat_out, totq_out, mo_wthl_out, mo_wq_out, mo_area_out

     integer :: sec, fac, i, j, k, iwt, iwq
     logical :: norec, ltemp, lmoi, leb_l, lmo, lmofac, lqfac
     real    :: area, dist, Tair, qtair, utan, cth, htc, hflux, qflux
     real    :: ux, uy, uz, nx, ny, nz, sx, sy, sz, tx, ty, tz, smagi
     real    :: p0
     real    :: cveg, hurel, qwall, resa, resc, ress
     real    :: dT, Ribl0, Ribl1, logdz, logzh, coef, cmfac, chfac
     real    :: Fm, Fh, Mst, dTrough
     real    :: totheat, totq, mo_wthl_sum, mo_wq_sum, mo_area_sum
     real    :: ustin_l, fkar_l, grav_l, rv_l, rd_l, bctfz_l, bcqfz_l, cveg_l, dqmax_l, minhorv_l
     real    :: obl, tskin, qskin, ustar, cs, csu, wthl, wqt, qsat, presc_q
     real    :: Tfac_l, z0_l, z0h_l
     logical :: lwater_l

     real, parameter :: b1 = 9.4
     real, parameter :: b2 = 4.7

     totheat_out = 0.
     totq_out    = 0.
     mo_wthl_out = 0.
     mo_wq_out   = 0.
     mo_area_out = 0.
     if (nsec < 1) return

     norec = lnorec
     iwt   = iwalltemp
     iwq   = iwallmoist
     ltemp = ltempeq
     lmoi  = lmoist
     leb_l = lEB
     lmo   = (iwallmom == iwallmom_mo)
     ustin_l   = ustin
     fkar_l    = fkar
     grav_l    = grav
     rv_l      = rv
     rd_l      = rd
     bctfz_l   = bctfz
     bcqfz_l   = bcqfz
     cveg_l    = cveg_gr
     dqmax_l   = dqskin_max
     minhorv_l = min_horv

     totheat = 0.
     totq    = 0.
     mo_wthl_sum = 0.
     mo_wq_sum   = 0.
     mo_area_sum = 0.

     !$acc parallel loop default(present)
     do sec = 1, nsec
       hflux_sec(sec) = 0.
       qflux_sec(sec) = 0.
     end do
     !$acc end parallel loop

     !$acc parallel loop default(present) reduction(+:totheat,totq,mo_wthl_sum,mo_wq_sum,mo_area_sum) &
     !$acc   private(fac, i, j, k, area, dist, Tair, qtair, utan, cth, htc, hflux, qflux, &
     !$acc           ux, uy, uz, nx, ny, nz, sx, sy, sz, tx, ty, tz, smagi, &
     !$acc           p0, cveg, hurel, qwall, resa, resc, ress, &
     !$acc           dT, Ribl0, Ribl1, logdz, logzh, coef, cmfac, chfac, &
     !$acc           Fm, Fh, Mst, dTrough, lmofac, lqfac, &
     !$acc           obl, tskin, qskin, ustar, cs, csu, wthl, wqt, qsat, presc_q, &
     !$acc           Tfac_l, z0_l, z0h_l, lwater_l) &
     !$acc   firstprivate(norec, iwt, iwq, ltemp, lmoi, leb_l, lmo, ustin_l, fkar_l, grav_l, rv_l, rd_l, &
     !$acc                bctfz_l, bcqfz_l, cveg_l, dqmax_l, minhorv_l)
     do sec = 1, nsec
       fac  = secfacids(sec)
       area = secareas(sec)

       i = secbndloc(sec,1)
       j = secbndloc(sec,2)
       k = secbndloc(sec,3)

       ! Accumulated for every section, including the skipped ones, as on the host.
       p0 = pres0_d(i,j,k)
       !$acc atomic update
       f_pres(fac) = f_pres(fac) + p0 * area
       !$acc atomic update
       f_pres2(fac) = f_pres2(fac) + p0 * p0 * area

       if (lskipsec(sec)) cycle

       ! log(dist/z0) is fixed geometry, so it is read rather than computed, and
       ! the test it gates is hoisted above the interpolation: the host tests it
       ! afterwards, but the interpolation has no side effect, so a section that
       ! fails here skips the whole gather instead of only the flux.
       logdz = wfc(sec,WFC_LOGDZ)
       if (logdz <= 1.) cycle

       ! iwallmom = 4: a Monin-Obukhov facet; its log(dist/z0h) guard as in wallfunmom_device
       lmofac = lmo .and. lfacmo_d(fac)
       if (lmofac .and. (wfc(sec,WFC_LOGDZH) <= 1.)) cycle

       nx = facnorm_d(fac,1)
       ny = facnorm_d(fac,2)
       nz = facnorm_d(fac,3)

       dist  = secdist(sec)
       Tair  = 0.
       qtair = 0.
       if (lcomprec(sec) .or. norec) then
         ux = 0.5 * (u0_d(i,j,k) + u0_d(i+1,j,k))
         uy = 0.5 * (v0_d(i,j,k) + v0_d(i,j+1,k))
         uz = 0.5 * (w0_d(i,j,k) + w0_d(i,j,k+1))
         ! Guarded because thl0_d exists only when ltempeq is set and qt0_d only
         ! when ltempeq or lmoist is, while the host arrays are always allocated
         ! and so are read unconditionally there. Tair and qtair are used only
         ! inside the ltemp / lmoi branches and by the Monin-Obukhov facets
         ! (which require ltempeq), so the two still agree. Without the ltemp
         ! guard a dry IBM run with lwritefac or nsv > 0 reads an unallocated
         ! device array (uDALES #428).
         if (ltemp) Tair  = thl0_d(i,j,k)
         if (ltemp .or. lmoi) qtair = qt0_d(i,j,k)
       else
         ux = trilinear_device(u0_d, recids_u(sec,1), recids_u(sec,2), recids_u(sec,3), &
                               recw(sec,RECW_U), recw(sec,RECW_U+1), recw(sec,RECW_U+2))
         uy = trilinear_device(v0_d, recids_v(sec,1), recids_v(sec,2), recids_v(sec,3), &
                               recw(sec,RECW_V), recw(sec,RECW_V+1), recw(sec,RECW_V+2))
         uz = trilinear_device(w0_d, recids_w(sec,1), recids_w(sec,2), recids_w(sec,3), &
                               recw(sec,RECW_W), recw(sec,RECW_W+1), recw(sec,RECW_W+2))
         if (ltemp) &
           Tair = trilinear_device(thl0_d, recids_c(sec,1), recids_c(sec,2), recids_c(sec,3), &
                                   recw(sec,RECW_C), recw(sec,RECW_C+1), recw(sec,RECW_C+2))
         if (ltemp .or. lmoi) &
           qtair = trilinear_device(qt0_d, recids_c(sec,1), recids_c(sec,2), recids_c(sec,3), &
                                    recw(sec,RECW_C), recw(sec,RECW_C+1), recw(sec,RECW_C+2))
       end if

       if (abs(ux) < eps1 .and. abs(uy) < eps1 .and. abs(uz) < eps1) cycle

       sx = ny*uz - nz*uy
       sy = nz*ux - nx*uz
       sz = nx*uy - ny*ux
       if (abs(sx) < eps1 .and. abs(sy) < eps1 .and. abs(sz) < eps1) cycle
       smagi = 1./sqrt(sx*sx + sy*sy + sz*sz)
       sx = sx * smagi
       sy = sy * smagi
       sz = sz * smagi
       tx = sy*nz - sz*ny
       ty = sz*nx - sx*nz
       tz = sx*ny - sy*nx

       utan = ux*tx + uy*ty + uz*tz

       ! Heat and moisture have separate flux variables, as on the host (#409):
       ! a facet that matches no prescribed direction contributes zero, and a
       ! heat flux can never leak into the moisture tendency.
       hflux = 0.
       qflux = 0.
       htc  = 0.
       cth  = 0.

       if (ltemp) then
         if (iwt == 1) then
           ! prescribed hflux: per facet type if given, else by direction for
           ! grid-aligned facets, else 0. iwallmom = 4: a Monin-Obukhov facet takes
           ! its facet-type flux or bctfz whatever its slope (host: mo_presc_hflux).
           if (lmofac) then
             hflux = bctfz_l
             if (facfluxset_d(fac)) hflux = facfluxh_d(fac)
           else if (facfluxset_d(fac)) then
             hflux = facfluxh_d(fac)
           else if (abs(nx-1.) < eps1 .and. abs(ny) < eps1 .and. abs(nz) < eps1) then
             hflux = bctfxp
           else if (abs(nx+1.) < eps1 .and. abs(ny) < eps1 .and. abs(nz) < eps1) then
             hflux = bctfxm
           else if (abs(ny-1.) < eps1 .and. abs(nx) < eps1 .and. abs(nz) < eps1) then
             hflux = bctfyp
           else if (abs(ny+1.) < eps1 .and. abs(nx) < eps1 .and. abs(nz) < eps1) then
             hflux = bctfym
           else if (abs(nz-1.) < eps1 .and. abs(nx) < eps1 .and. abs(ny) < eps1) then
             hflux = bctfz
           end if
         else if (iwt == 2) then
           if (lmofac) then
             ! Monin-Obukhov (DALES isurf 2): flux = Cs U (Tair - Tfacet), positive into the surface.
             ! The sections of horizontal facets (lmocsec) were updated by mo_cells_update_device
             ! in this substep (same u0, thl0); the others are updated here (host: mo_section_tskin).
             obl   = mo(sec,MO_OBL)
             tskin = mo(sec,MO_TSKIN)
             qskin = mo(sec,MO_QSKIN)
             ustar = mo(sec,MO_USTAR)
             cs    = mo(sec,MO_CS)
             csu   = mo(sec,MO_CSU)
             wthl  = mo(sec,MO_WTHL)
             wqt   = mo(sec,MO_WQT)
             if (.not. lmocsec_dev(sec)) then
               lqfac = lmoi .and. (faclGR_d(fac) .or. facwater_d(fac))
               qsat = 0.; hurel = 0.; resc = 0.; ress = 0.; presc_q = 0.
               if (lqfac) then
                 if (iwq == 2) then
                   qsat  = facqsat_d(fac)
                   hurel = fachurel_d(fac)
                   resc  = facf_d(fac,4)
                   ress  = facf_d(fac,5)
                 else
                   presc_q = bcqfz_l
                   if (facfluxset_d(fac)) presc_q = facfluxq_d(fac)
                 end if
               end if
               Tfac_l = facT1_d(fac); z0_l = facz0_d(fac); z0h_l = facz0h_d(fac); lwater_l = facwater_d(fac)
               call mo_section_tskin_dev(obl, tskin, qskin, ustar, cs, csu, wthl, wqt, &
                                         Tair, qtair, utan, dist, Tfac_l, z0_l, z0h_l, &
                                         lqfac, iwq, lwater_l, qsat, hurel, resc, ress, presc_q, .true., &
                                         ustin_l, fkar_l, grav_l, rv_l, rd_l, cveg_l, dqmax_l)
               mo(sec,MO_OBL)   = obl
               mo(sec,MO_TSKIN) = tskin
               mo(sec,MO_QSKIN) = qskin
               mo(sec,MO_USTAR) = ustar
               mo(sec,MO_CS)    = cs
               mo(sec,MO_CSU)   = csu
               mo(sec,MO_WTHL)  = wthl
               mo(sec,MO_WQT)   = wqt
             end if
             hflux = -wthl
             ! cth: the Monin-Obukhov Cs; htc = flux / (|utan| dT) as for wfuno, = Cs max(|U|, 0.1)/|utan|,
             ! with |utan| floored as U (so htc = Cs below the wind floor)
             cth = cs
             htc = csu / max(abs(utan), minhorv_l)
           else
             ! heat_transfer_coef_flux, inlined. It returns three values, which is
             ! awkward to carry across a routine seq boundary, and it has a single
             ! call site. The four roughness terms below are read from wfc rather
             ! than rebuilt: they cost two logarithms, a square root and three
             ! divisions, and none of them depends on the solution.
             logzh = wfc(sec,WFC_LOGZH)
             coef  = wfc(sec,WFC_COEF)
             cmfac = wfc(sec,WFC_CM)
             chfac = wfc(sec,WFC_CH)

             dT = Tair - facT1_d(fac)
             Ribl0 = grav * dist * dT / (facT1_d(fac) * utan**2)
             if (Ribl0 > 0.) then
               Fm = 1./(1. + b2*Ribl0)**2
               Fh = Fm
             else
               Fm = 1. - (b1*Ribl0)/(1. + cmfac*sqrt(abs(Ribl0)))
               Fh = 1. - (b1*Ribl0)/(1. + chfac*sqrt(abs(Ribl0)))
             end if
             Mst = prandtlturb*logdz*sqrt(Fm)/Fh
             Ribl1 = Ribl0 - Ribl0*prandtlturb*logzh/(prandtlturb*logzh + Mst)
             if (Ribl1 > 0.) then
               Fm = 1./(1. + b2*Ribl1)**2
               Fh = Fm
             else
               Fm = 1. - (b1*Ribl1)/(1. + cmfac*sqrt(abs(Ribl1)))
               Fh = 1. - (b1*Ribl1)/(1. + chfac*sqrt(abs(Ribl1)))
             end if
             Mst = prandtlturb*logdz*sqrt(Fm)/Fh
             dTrough = dT*1./(prandtlturb*logzh/Mst + 1.)
             cth = coef*Fh/prandtlturb
             hflux = abs(utan)*cth*dTrough
             if (abs(abs(utan)*dT) > 0.) then
               htc = hflux / (abs(utan)*dT)
             else
               htc = 0.
             end if
           end if

           !$acc atomic update
           f_cth(fac) = f_cth(fac) + cth * area
           !$acc atomic update
           f_htc(fac) = f_htc(fac) + htc * area
         end if
         if (lmofac) then
           mo_wthl_sum = mo_wthl_sum - hflux * area   ! bldump wtheta (upward positive)
           mo_area_sum = mo_area_sum + area
         end if

         hflux_sec(sec) = hflux * area * dxdydzfi_d(k)   ! scalar cell volume dx*dy*dzf(k), as the host

         totheat = totheat + hflux*area

         if (leb_l) then
           !$acc atomic update
           f_hf(fac) = f_hf(fac) + hflux * area
         end if
       end if

       if (lmoi) then
         if (faclGR_d(fac) .or. facwater_d(fac)) then
           if (lmofac .and. (iwt == 2)) then
             ! Monin-Obukhov state: the prescribed flux (iwallmoist = 1) or moist_flux with resa = 1/(Cs U) (iwallmoist = 2)
             qflux = -mo(sec,MO_WQT)
           else if (iwq == 1) then
             if (lmofac) then
               qflux = bcqfz_l   ! the flux its surface layer assumes, whatever the slope (host: mo_presc_qflux)
               if (facfluxset_d(fac)) qflux = facfluxq_d(fac)
             else if (facfluxset_d(fac)) then
               qflux = facfluxq_d(fac)
             else if (abs(nx-1.) < eps1 .and. abs(ny) < eps1 .and. abs(nz) < eps1) then
               qflux = bcqfxp
             else if (abs(nx+1.) < eps1 .and. abs(ny) < eps1 .and. abs(nz) < eps1) then
               qflux = bcqfxm
             else if (abs(ny-1.) < eps1 .and. abs(nx) < eps1 .and. abs(nz) < eps1) then
               qflux = bcqfyp
             else if (abs(ny+1.) < eps1 .and. abs(nx) < eps1 .and. abs(nz) < eps1) then
               qflux = bcqfym
             else if (abs(nz-1.) < eps1 .and. abs(nx) < eps1 .and. abs(ny) < eps1) then
               qflux = bcqfz
             end if
           else if (iwq == 2) then
             if (abs(htc*abs(utan)) > 0.) then
               qwall = facqsat_d(fac)
               resa  = 1./(htc*abs(utan))
               if (facwater_d(fac)) then
                 qflux  = min(0., (qtair - qwall) / resa)
               else
                 hurel = fachurel_d(fac)
                 resc  = facf_d(fac,4)
                 ress  = facf_d(fac,5)
                 cveg  = 0.8
                 qflux  = min(0., cveg * (qtair - qwall)         / (resa + resc) + &
                             (1 - cveg)* (qtair - qwall * hurel) / (resa + ress))
               end if
             end if
           end if

           totq = totq + qflux*area
           if (lmofac) mo_wq_sum = mo_wq_sum - qflux * area   ! bldump wq (upward positive)

           qflux_sec(sec) = qflux * area * dxdydzfi_d(k)

           if (leb_l) then
             !$acc atomic update
             f_ef(fac) = f_ef(fac) + qflux * area
           end if
         end if
       end if
     end do
     !$acc end parallel loop

     totheat_out = totheat
     totq_out    = totq
     mo_wthl_out = mo_wthl_sum
     mo_wq_out   = mo_wq_sum
     mo_area_out = mo_area_sum

   end subroutine wallfunheat_device

   !> Scatter per-section tendency increments into a field.
   !!
   !! A separate pass so that wallfunheat_device is handed neither thlp nor qtp.
   !! Neither exists on the device unless its own switch is set, and passing an
   !! unallocated device array faults the kernel even where no branch reads it.
   subroutine scatter_flux_device(nsec, qtp_dev, qflux_sec, secbndloc)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
     implicit none

     integer, intent(in) :: nsec
     real,    device, intent(inout) :: qtp_dev(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
     real,    device, intent(in)    :: qflux_sec(nsec)
     integer, device, intent(in)    :: secbndloc(nsec,3)

     integer :: sec, i, j, k

     if (nsec < 1) return

     !$acc parallel loop default(present) private(i, j, k)
     do sec = 1, nsec
       if (qflux_sec(sec) == 0.) cycle
       i = secbndloc(sec,1)
       j = secbndloc(sec,2)
       k = secbndloc(sec,3)
       !$acc atomic update
       qtp_dev(i,j,k) = qtp_dev(i,j,k) - qflux_sec(sec)
     end do
     !$acc end parallel loop

   end subroutine scatter_flux_device


   !> Run wallfunheat_device against the cell-centred sections.
   !!
   !! Zeroes the per-call accumulators, runs the kernel and folds the two
   !! whole-domain sums into their host counterparts, so the caller sees the
   !! same state the host wallfunheat would leave behind.
   subroutine wallfunheat_dir_device
     use modglobal, only : nfcts, totheatflux, totqflux, lmoist, ltempeq
     use modcuda,   only : thlp_d, qtp_d
     implicit none

     real :: totheat, totq, mo_wthl, mo_wq, mo_area

     if (.not. allocated(c_secareas_d)) return

     fac_htc_d = 0.
     fac_cth_d = 0.
     fac_pres_d = 0.
     fac_pres2_d = 0.
     ! fachf_d and facef_d are deliberately not reset here: modEB consumes them
     ! once per time step, so they accumulate across the Runge-Kutta stages and
     ! updateFacFluxHost zeroes them when it hands them over.

     call wallfunheat_device(bound_info_c%nfctsecsrank, nfcts, hflux_sec_d, qflux_sec_d, &
                             c_secareas_d, c_secfacids_d, c_secbndloc_d, c_secdist_d, &
                             c_recw_d, c_wfc_d, &
                             c_recids_u_d, c_recids_v_d, c_recids_w_d, c_recids_c_d, &
                             c_lskipsec_d, c_lcomprec_d, c_mo_d, lmocsec_d, &
                             fac_htc_d, fac_cth_d, fac_pres_d, fac_pres2_d, fachf_d, facef_d, &
                             totheat, totq, mo_wthl, mo_wq, mo_area)

     if (ltempeq) call scatter_flux_device(bound_info_c%nfctsecsrank, thlp_d, &
                                          hflux_sec_d, c_secbndloc_d)
     if (lmoist)  call scatter_flux_device(bound_info_c%nfctsecsrank, qtp_d, &
                                          qflux_sec_d, c_secbndloc_d)

     totheatflux = totheatflux + totheat
     totqflux    = totqflux + totq
     ! the per-call Monin-Obukhov flux sums bldump averages (host: wallfunheat resets and accumulates)
     mo_flux_loc(1) = mo_wthl
     mo_flux_loc(2) = mo_wq
     mo_flux_loc(3) = mo_area

   end subroutine wallfunheat_dir_device

   !> Device copy of moist_flux.
   real function moist_flux_dev(cveg, resa, qtair, qwall, hurel, resc, ress)
     !$acc routine seq
     implicit none
     real, intent(in) :: cveg, resa, qtair, qwall, hurel, resc, ress
     moist_flux_dev = min(0., cveg * (qtair - qwall)         / (resa + resc) + &
                         (1 - cveg)* (qtair - qwall * hurel) / (resa + ress))
   end function moist_flux_dev

   !> Device copy of mo_section_tskin (iwallmom = 4, iwalltemp = 2) for one section. The
   !! section state arrives and leaves as scalars (the eight mo columns), the facet properties
   !! and the switches as values: qsat, hurel, resc, ress are read only with lqfac and
   !! iwq = 2, presc_q only with lqfac and iwq = 1, so the caller may pass zeros otherwise.
   !! Same sequence as the host: first visit (obl = 0) sets L = -0.1 and qskin = qtair and
   !! runs the update once, twice with lextra; otherwise one update.
   subroutine mo_section_tskin_dev(obl, tskin, qskin, ustar, cs, csu, wthl, wqt, &
                                   Tair, qtair, horv, dist, Tfac, z0, z0h, lqfac, iwq, lwater, &
                                   qsat, hurel, resc, ress, presc_q, lextra, &
                                   ustin, fkar, grav, rv, rd, cveg, dqmax)
     !$acc routine seq
     use modsurface, only : mo_presc_tskin_update_dev
     implicit none
     real,    intent(inout) :: obl, tskin, qskin, ustar, cs, csu, wthl, wqt
     real,    intent(in)    :: Tair, qtair, horv, dist, Tfac, z0, z0h
     logical, intent(in)    :: lqfac, lwater, lextra
     integer, intent(in)    :: iwq
     real,    intent(in)    :: qsat, hurel, resc, ress, presc_q
     real,    intent(in)    :: ustin, fkar, grav, rv, rd, cveg, dqmax
     integer :: nupd, m
     real :: tsk, qsk, us, c, cu, wthl_up, wqt_up

     nupd = 1
     if (obl == 0.) then
       obl   = -0.1
       qskin = qtair
       if (lextra) nupd = 2
     end if
     do m = 1, nupd
       tsk = Tfac
       qsk = qtair
       if (lqfac) qsk = qskin
       call mo_presc_tskin_update_dev(Tair, qtair, horv, dist, z0, z0h, tsk, qsk, ustin, obl, us, c, cu, &
                                      fkar, grav, rv, rd)
       wthl_up = cu * (tsk - Tair)
       wqt_up  = 0.
       if (lqfac) then
         if (iwq == 2) then
           if (lwater) then
             ! open water: saturated surface, aerodynamic resistance only (as in wallfunheat)
             wqt_up = -moist_flux_dev(0., 1./cu, qtair, qsat, 1., 0., 0.)
           else
             wqt_up = -moist_flux_dev(cveg, 1./cu, qtair, qsat, hurel, resc, ress)
           end if
         else
           wqt_up = -presc_q
         end if
         qsk = min(max(wqt_up / cu, -dqmax), dqmax) + qtair
       end if
       tskin = tsk
       qskin = qsk
       ustar = us
       cs    = c
       csu   = cu
       wthl  = wthl_up
       wqt   = wqt_up
     end do
   end subroutine mo_section_tskin_dev

   !> Device counterpart of mo_cells_update: the Monin-Obukhov state of the c-grid sections of
   !! horizontal Monin-Obukhov facets and the area-weighted surface-layer gradients of the cells
   !! above them (modcuda mocell_*_d), before subgrid. One thread per section; several sections
   !! of one cell add into the cell's gradients with atomics, so the sum order differs from the
   !! host's (round-off). The state columns of the sections are written by their own thread only.
   subroutine mo_cells_update_device(lstart)
     use modibmdata, only : nmocells
     implicit none
     logical, intent(in) :: lstart

     if (nmocells == 0) return
     ! The section arrays of this module that mirror_sections and mirror_mo_state fill
     ! through allocatable dummies keep a stale (null) device-side descriptor under
     ! nvfortran 23.7 when a kernel names the module variable directly (the arrays
     ! allocated by name are fine): every kernel of this module takes them as
     ! explicit-shape dummies instead, and so does this one.
     call mo_cells_kernel(bound_info_c%nfctsecsrank, nmosecs_c, nmocells, &
                          mosec_c_d, mosec_cell_d, c_secfacids_d, c_secareas_d, c_bnddst_d, c_mo_d, lstart)
   end subroutine mo_cells_update_device

   !> The kernel of mo_cells_update_device: nsec c-grid sections on this rank, of which the
   !! nsecs listed in mosec_c belong to the ncells first-level cells (mosec_cell).
   subroutine mo_cells_kernel(nsec, nsecs, ncells, mosec_c, mosec_cell, secfacids, secareas, bnddst, mo, lstart)
     use modglobal,  only : lmoist, ustin, fkar, iwalltemp, iwallmoist, grav, rv, rd
     use modcuda,    only : u0_d, v0_d, thl0_d, qt0_d, mocell_ijk_d, mocell_dudz_d, mocell_dvdz_d, &
                            mocell_dthldz_d, mocell_dqtdz_d, mocell_wsum_d
     use modibmdata, only : bctfz, bcqfz
     use modsurface, only : mo_local_update_dev, phim_dev, phih_dev, min_horv, dqskin_max
     implicit none
     integer, intent(in) :: nsec, nsecs, ncells
     integer, device, intent(in)    :: mosec_c(nsecs), mosec_cell(nsecs)
     integer, device, intent(in)    :: secfacids(nsec)
     real,    device, intent(in)    :: secareas(nsec), bnddst(nsec)
     real,    device, intent(inout) :: mo(nsec,MO_N)
     logical, intent(in) :: lstart
     integer :: m, n, sec, fac, c, i, j, k, iwt, iwq
     logical :: lmoi, lqfac
     real    :: upcu, vpcv, horv, horvf, dist, wthl_up, wqt_up, a, scaling
     real    :: obl, tskin, qskin, ustar, cs, csu, wthl, wqt, qsat, hurel, resc, ress, presc_q
     real    :: thl_l, qt_l, Tfac_l, z0_l, z0h_l
     logical :: lwater_l
     real    :: ustin_l, fkar_l, grav_l, rv_l, rd_l, bctfz_l, bcqfz_l, cveg_l, dqmax_l, minhorv_l
     real    :: dudz, dvdz, dthldz, dqtdz


     iwt  = iwalltemp
     iwq  = iwallmoist
     lmoi = lmoist
     ustin_l   = ustin
     fkar_l    = fkar
     grav_l    = grav
     rv_l      = rv
     rd_l      = rd
     bctfz_l   = bctfz
     bcqfz_l   = bcqfz
     cveg_l    = cveg_gr
     dqmax_l   = dqskin_max
     minhorv_l = min_horv

     !$acc parallel loop default(present)
     do n = 1, ncells
       mocell_dudz_d(n)   = 0.
       mocell_dvdz_d(n)   = 0.
       mocell_dthldz_d(n) = 0.
       mocell_dqtdz_d(n)  = 0.
     end do
     !$acc end parallel loop

     !$acc parallel loop default(present) &
     !$acc   private(sec, fac, c, i, j, k, lqfac, upcu, vpcv, horv, horvf, dist, wthl_up, wqt_up, a, scaling, &
     !$acc           obl, tskin, qskin, ustar, cs, csu, wthl, wqt, qsat, hurel, resc, ress, presc_q, &
     !$acc           dudz, dvdz, dthldz, dqtdz, thl_l, qt_l, Tfac_l, z0_l, z0h_l, lwater_l) &
     !$acc   firstprivate(iwt, iwq, lmoi, lstart, ustin_l, fkar_l, grav_l, rv_l, rd_l, bctfz_l, bcqfz_l, &
     !$acc                cveg_l, dqmax_l, minhorv_l)
     do m = 1, nsecs
       sec = mosec_c(m)
       c   = mosec_cell(m)
       fac = secfacids(sec)
       i = mocell_ijk_d(c,1); j = mocell_ijk_d(c,2); k = mocell_ijk_d(c,3)
       dist = bnddst(sec)
       upcu = 0.5 * (u0_d(i,j,k) + u0_d(i+1,j,k))
       vpcv = 0.5 * (v0_d(i,j,k) + v0_d(i,j+1,k))
       horv = sqrt(upcu**2 + vpcv**2)
       thl_l = thl0_d(i,j,k); qt_l = qt0_d(i,j,k)
       z0_l = facz0_d(fac); z0h_l = facz0h_d(fac)
       ! facT1_d exists only when the host has facT (iwalltemp = 2 among others): read it there only
       Tfac_l = 0.; lwater_l = .false.

       obl   = mo(sec,MO_OBL)
       tskin = mo(sec,MO_TSKIN)
       qskin = mo(sec,MO_QSKIN)
       ustar = mo(sec,MO_USTAR)
       cs    = mo(sec,MO_CS)
       csu   = mo(sec,MO_CSU)
       wthl  = mo(sec,MO_WTHL)
       wqt   = mo(sec,MO_WQT)

       if (iwt == 2) then
         ! facet temperature: DALES isurf 2; fluxes from the Monin-Obukhov state
         Tfac_l = facT1_d(fac); lwater_l = facwater_d(fac)
         lqfac = lmoi .and. (faclGR_d(fac) .or. lwater_l)
         qsat = 0.; hurel = 0.; resc = 0.; ress = 0.; presc_q = 0.
         if (lqfac) then
           if (iwq == 2) then
             qsat  = facqsat_d(fac)
             hurel = fachurel_d(fac)
             resc  = facf_d(fac,4)
             ress  = facf_d(fac,5)
           else
             presc_q = bcqfz_l
             if (facfluxset_d(fac)) presc_q = facfluxq_d(fac)
           end if
         end if
         call mo_section_tskin_dev(obl, tskin, qskin, ustar, cs, csu, wthl, wqt, &
                                   thl_l, qt_l, horv, dist, Tfac_l, z0_l, z0h_l, &
                                   lqfac, iwq, lwater_l, qsat, hurel, resc, ress, presc_q, .not. lstart, &
                                   ustin_l, fkar_l, grav_l, rv_l, rd_l, cveg_l, dqmax_l)
         wthl_up = wthl
         wqt_up  = wqt
       else
         ! prescribed facet fluxes, positive into the surface (as in wallfunmom)
         wthl_up = -bctfz_l
         if (facfluxset_d(fac)) wthl_up = -facfluxh_d(fac)
         wqt_up = 0.
         if (lmoi .and. (faclGR_d(fac) .or. facwater_d(fac))) then
           wqt_up = -bcqfz_l
           if (facfluxset_d(fac)) wqt_up = -facfluxq_d(fac)
         end if
         if (obl == 0.) then
           tskin = thl_l
           qskin = qt_l
           obl   = -0.1
           call mo_local_update_dev(thl_l, qt_l, horv, dist, z0_l, z0h_l, &
                                    wthl_up, wqt_up, ustin_l, obl, tskin, qskin, ustar, fkar_l, grav_l, rv_l, rd_l)
           if (.not. lstart) &   ! warm start: the regular call of this substep
             call mo_local_update_dev(thl_l, qt_l, horv, dist, z0_l, z0h_l, &
                                      wthl_up, wqt_up, ustin_l, obl, tskin, qskin, ustar, fkar_l, grav_l, rv_l, rd_l)
         else
           call mo_local_update_dev(thl_l, qt_l, horv, dist, z0_l, z0h_l, &
                                    wthl_up, wqt_up, ustin_l, obl, tskin, qskin, ustar, fkar_l, grav_l, rv_l, rd_l)
         end if
       end if

       mo(sec,MO_OBL)   = obl
       mo(sec,MO_TSKIN) = tskin
       mo(sec,MO_QSKIN) = qskin
       mo(sec,MO_USTAR) = ustar
       mo(sec,MO_CS)    = cs
       mo(sec,MO_CSU)   = csu
       mo(sec,MO_WTHL)  = wthl
       mo(sec,MO_WQT)   = wqt

       horvf = max(horv, minhorv_l)
       scaling = 1. / (fkar_l * dist)
       a = secareas(sec)
       dudz   =   a * ustar * phim_dev(dist / obl) * scaling * upcu / horvf
       dvdz   =   a * ustar * phim_dev(dist / obl) * scaling * vpcv / horvf
       dthldz = - a * wthl_up / ustar * phih_dev(dist / obl) * scaling
       dqtdz  = - a * wqt_up  / ustar * phih_dev(dist / obl) * scaling
       !$acc atomic update
       mocell_dudz_d(c)   = mocell_dudz_d(c)   + dudz
       !$acc atomic update
       mocell_dvdz_d(c)   = mocell_dvdz_d(c)   + dvdz
       !$acc atomic update
       mocell_dthldz_d(c) = mocell_dthldz_d(c) + dthldz
       !$acc atomic update
       mocell_dqtdz_d(c)  = mocell_dqtdz_d(c)  + dqtdz
     end do
     !$acc end parallel loop

     !$acc parallel loop default(present)
     do n = 1, ncells
       mocell_dudz_d(n)   = mocell_dudz_d(n)   / mocell_wsum_d(n)
       mocell_dvdz_d(n)   = mocell_dvdz_d(n)   / mocell_wsum_d(n)
       mocell_dthldz_d(n) = mocell_dthldz_d(n) / mocell_wsum_d(n)
       mocell_dqtdz_d(n)  = mocell_dqtdz_d(n)  / mocell_wsum_d(n)
     end do
     !$acc end parallel loop

   end subroutine mo_cells_kernel


   !> dst = src over the tendency extent.
   subroutine copy_tendency_device(dst, src)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
     implicit none
     real, device, intent(out) :: dst(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
     real, device, intent(in)  :: src(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
     integer :: i, j, k

     !$acc parallel loop collapse(3) default(present)
     do k = kb, ke+kh
       do j = jb-jh, je+jh
         do i = ib-ih, ie+ih
           dst(i,j,k) = src(i,j,k)
         end do
       end do
     end do
     !$acc end parallel loop

   end subroutine copy_tendency_device

   !> acc = acc + (cur - prev), over the same k range the host slices.
   subroutine accumulate_delta_device(acc, cur, prev)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
     implicit none
     real, device, intent(inout) :: acc(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     real, device, intent(in)    :: cur(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
     real, device, intent(in)    :: prev(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
     integer :: i, j, k

     !$acc parallel loop collapse(3) default(present)
     do k = kb, ke+kh
       do j = jb-jh, je+jh
         do i = ib-ih, ie+ih
           acc(i,j,k) = acc(i,j,k) + (cur(i,j,k) - prev(i,j,k))
         end do
       end do
     end do
     !$acc end parallel loop

   end subroutine accumulate_delta_device

   !> Facet-stress output for one direction, mirroring the tail of wallfunmom.
   subroutine reduce_fac_tau_device(dirsel)
     use modglobal, only : nfcts, lwritefac, rk3step
     use initfac,   only : faca
     use modmpi,    only : comm3d, mpi_sum, mpierr, my_real
     implicit none

     integer, intent(in) :: dirsel
     real :: tot(1:nfcts)

     if (.not. (lwritefac .and. rk3step == 3)) return

     fac_stage = fac_tau_d
     fac_stage = fac_stage / faca(1:nfcts)
     call MPI_ALLREDUCE(fac_stage, tot, nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)

     select case (dirsel)
     case (1)
       fac_tau_x = tot
     case (2)
       fac_tau_y = tot
     case (3)
       fac_tau_z = tot
     end select

   end subroutine reduce_fac_tau_device

   !> Facet heat output, mirroring the tail of wallfunheat, plus the energy
   !! balance accumulators, which are added on every call rather than only at
   !! the last Runge-Kutta stage.
   subroutine reduce_fac_heat_device
     use modglobal, only : nfcts, lwritefac, rk3step
     use initfac,   only : faca
     use modmpi,    only : comm3d, mpi_sum, mpierr, my_real
     implicit none

     real :: tot(1:nfcts)

     ! The energy balance accumulators are handed over by updateFacFluxHost, in
     ! modcuda, so that every loop-time transfer is declared in one place.
     if (.not. (lwritefac .and. rk3step == 3)) return

     fac_stage = fac_cth_d
     fac_stage = fac_stage / faca(1:nfcts)
     call MPI_ALLREDUCE(fac_stage, tot, nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
     fac_cth = tot

     fac_stage = fac_htc_d
     fac_stage = fac_stage / faca(1:nfcts)
     call MPI_ALLREDUCE(fac_stage, tot, nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
     fac_htc = tot

     fac_stage = fac_pres_d
     fac_stage = fac_stage / faca(1:nfcts)
     call MPI_ALLREDUCE(fac_stage, tot, nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
     fac_pres = tot

     fac_stage = fac_pres2_d
     fac_stage = fac_stage / faca(1:nfcts)
     call MPI_ALLREDUCE(fac_stage, tot, nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
     fac_pres2 = tot

   end subroutine reduce_fac_heat_device


   !> Device counterparts of diffu_corr, diffv_corr, diffw_corr and diffc_corr.
   !!
   !! Each cancels the subgrid tendency that modsubgrid added across a solid
   !! boundary, at this rank's fluid boundary points for one staggered location.
   !!
   !! The scatter into the tendency uses no atomics. That is only sound because
   !! the entries of a bndpts list are distinct cells, so no two iterations of
   !! the loop touch the same (i,j,k). Were a cell listed twice, the host loop
   !! would apply both corrections and the device loop would lose one.
   !! test_ibm_diff_corr asserts the distinctness rather than trusting it.
   subroutine diffu_corr_device
     use modglobal, only : eps1, dy2i
     use modcuda,   only : up_d, u0_d, ekm_d, dzf_d, dzfi_d, dzhi_d, dzhiq_d
     implicit none

     real    :: empo, emmo, emop, emom
     integer :: i, j, k, n, npts

     ! Held in a local: referencing bound_info_u%nbndptsrank inside the region
     ! pulls the whole derived type, allocatable descriptors and all, into the
     ! kernel parameter space and overflows its 4096-byte limit.
     if (.not. allocated(bndpts_u_d)) return
     npts = bound_info_u%nbndptsrank
     if (npts < 1) return

     !$acc parallel loop default(present) private(i, j, k, empo, emmo, emop, emom)
     do n = 1, npts
        i = bndpts_u_d(n,1)
        j = bndpts_u_d(n,2)
        k = bndpts_u_d(n,3)

        if (abs(mask_u_d(i,j+1,k)) < eps1) then
          empo = 0.25 * ((ekm_d(i,j,k) + ekm_d(i,j+1,k)) + (ekm_d(i-1,j,k) + ekm_d(i-1,j+1,k)))
          up_d(i,j,k) = up_d(i,j,k) - empo * (u0_d(i,j+1,k) - u0_d(i,j,k))*dy2i
        end if

        if (abs(mask_u_d(i,j-1,k)) < eps1) then
          emmo = 0.25 * ((ekm_d(i,j,k) + ekm_d(i,j-1,k)) + (ekm_d(i-1,j-1,k) + ekm_d(i-1,j,k)))
          up_d(i,j,k) = up_d(i,j,k) + emmo * (u0_d(i,j,k) - u0_d(i,j-1,k))*dy2i
        end if

        if (abs(mask_u_d(i,j,k+1)) < eps1) then
          emop = (dzf_d(k+1) * ( ekm_d(i,j,k)   + ekm_d(i-1,j,k  ))  + &
                  dzf_d(k)   * ( ekm_d(i,j,k+1) + ekm_d(i-1,j,k+1))) * dzhiq_d(k+1)
          up_d(i,j,k) = up_d(i,j,k) - emop * (u0_d(i,j,k+1) - u0_d(i,j,k))*dzhi_d(k+1)*dzfi_d(k)
        end if

        if (abs(mask_u_d(i,j,k-1)) < eps1) then
          emom = (dzf_d(k-1) * (ekm_d(i,j,k  ) + ekm_d(i-1,j,k  ))  + &
                  dzf_d(k)   * (ekm_d(i,j,k-1) + ekm_d(i-1,j,k-1))) * dzhiq_d(k)
          up_d(i,j,k) = up_d(i,j,k) + emom * (u0_d(i,j,k) - u0_d(i,j,k-1))*dzhi_d(k)*dzfi_d(k)
        end if
     end do
     !$acc end parallel loop

   end subroutine diffu_corr_device

   subroutine diffv_corr_device
     use modglobal, only : eps1, dx2i
     use modcuda,   only : vp_d, v0_d, ekm_d, dzf_d, dzfi_d, dzhi_d, dzhiq_d
     implicit none

     real    :: epmo, emmo, eomp, eomm
     integer :: i, j, k, n, npts

     ! Held in a local: referencing bound_info_v%nbndptsrank inside the region
     ! pulls the whole derived type, allocatable descriptors and all, into the
     ! kernel parameter space and overflows its 4096-byte limit.
     if (.not. allocated(bndpts_v_d)) return
     npts = bound_info_v%nbndptsrank
     if (npts < 1) return

     !$acc parallel loop default(present) private(i, j, k, epmo, emmo, eomp, eomm)
     do n = 1, npts
        i = bndpts_v_d(n,1)
        j = bndpts_v_d(n,2)
        k = bndpts_v_d(n,3)

        if (abs(mask_v_d(i+1,j,k)) < eps1) then
          epmo = 0.25 * (ekm_d(i,j,k) + ekm_d(i,j-1,k) + ekm_d(i+1,j-1,k) + ekm_d(i+1,j,k))
          vp_d(i,j,k) = vp_d(i,j,k) - epmo * (v0_d(i+1,j,k) - v0_d(i,j,k))*dx2i
        end if

        if (abs(mask_v_d(i-1,j,k)) < eps1) then
          emmo = 0.25 * (ekm_d(i,j,k) + ekm_d(i,j-1,k) + ekm_d(i-1,j-1,k) + ekm_d(i-1,j,k))
          vp_d(i,j,k) = vp_d(i,j,k) + emmo * (v0_d(i,j,k) - v0_d(i-1,j,k))*dx2i
        end if

        if (abs(mask_v_d(i,j,k+1)) < eps1) then
          eomp = ( dzf_d(k+1) * ( ekm_d(i,j,k)   + ekm_d(i,j-1,k)  )  + &
                   dzf_d(k  ) * ( ekm_d(i,j,k+1) + ekm_d(i,j-1,k+1))) * dzhiq_d(k+1)
          vp_d(i,j,k) = vp_d(i,j,k) - eomp * (v0_d(i,j,k+1) - v0_d(i,j,k))*dzhi_d(k+1)*dzfi_d(k)
        end if

        if (abs(mask_v_d(i,j,k-1)) < eps1) then
          eomm = ( dzf_d(k-1) * ( ekm_d(i,j,k  )  + ekm_d(i,j-1,k)   ) + &
                   dzf_d(k)   * ( ekm_d(i,j,k-1)  + ekm_d(i,j-1,k-1))) * dzhiq_d(k)
          vp_d(i,j,k) = vp_d(i,j,k) + eomm * (v0_d(i,j,k) - v0_d(i,j,k-1))*dzhi_d(k)*dzfi_d(k)
        end if
     end do
     !$acc end parallel loop

   end subroutine diffv_corr_device

   subroutine diffw_corr_device
     use modglobal, only : eps1, dx2i, dy2i
     use modcuda,   only : wp_d, w0_d, ekm_d, dzf_d, dzhiq_d
     implicit none

     real    :: epom, emom, eopm, eomm
     integer :: i, j, k, n, npts

     ! Held in a local: referencing bound_info_w%nbndptsrank inside the region
     ! pulls the whole derived type, allocatable descriptors and all, into the
     ! kernel parameter space and overflows its 4096-byte limit.
     if (.not. allocated(bndpts_w_d)) return
     npts = bound_info_w%nbndptsrank
     if (npts < 1) return

     !$acc parallel loop default(present) private(i, j, k, epom, emom, eopm, eomm)
     do n = 1, npts
        i = bndpts_w_d(n,1)
        j = bndpts_w_d(n,2)
        k = bndpts_w_d(n,3)

        if (abs(mask_w_d(i+1,j,k)) < eps1) then
          epom = ( dzf_d(k-1) * ( ekm_d(i,j,k  ) + ekm_d(i+1,j,k  ))    + &
                   dzf_d(k  ) * ( ekm_d(i,j,k-1) + ekm_d(i+1,j,k-1))) * dzhiq_d(k)
          wp_d(i,j,k) = wp_d(i,j,k) - epom * (w0_d(i+1,j,k) - w0_d(i,j,k))*dx2i
        end if

        if (abs(mask_w_d(i-1,j,k)) < eps1) then
          emom = ( dzf_d(k-1) * ( ekm_d(i,j,k  ) + ekm_d(i-1,j,k  ))  + &
                   dzf_d(k  ) * ( ekm_d(i,j,k-1) + ekm_d(i-1,j,k-1))) * dzhiq_d(k)
          wp_d(i,j,k) = wp_d(i,j,k) + emom * (w0_d(i,j,k) - w0_d(i-1,j,k))*dx2i
        end if

        if (abs(mask_w_d(i,j+1,k)) < eps1) then
          eopm = ( dzf_d(k-1) * ( ekm_d(i,j,k  ) + ekm_d(i,j+1,k  ))  + &
                   dzf_d(k  ) * ( ekm_d(i,j,k-1) + ekm_d(i,j+1,k-1))) * dzhiq_d(k)
          wp_d(i,j,k) = wp_d(i,j,k) - eopm * (w0_d(i,j+1,k) - w0_d(i,j,k))*dy2i
        end if

        if (abs(mask_w_d(i,j-1,k)) < eps1) then
          eomm = ( dzf_d(k-1) * ( ekm_d(i,j,k  ) + ekm_d(i,j-1,k  ))  + &
                   dzf_d(k  ) * ( ekm_d(i,j,k-1) + ekm_d(i,j-1,k-1))) * dzhiq_d(k)
          wp_d(i,j,k) = wp_d(i,j,k) + eomm * (w0_d(i,j,k) - w0_d(i,j-1,k))*dy2i
        end if
     end do
     !$acc end parallel loop

   end subroutine diffw_corr_device

   !> Scalar counterpart. var and rhs are device arrays; hi/hj/hk are their halo
   !! widths, which differ between thl/qt (ih,jh,kh) and sv (ihc,jhc,khc).
   subroutine diffc_corr_device(var, rhs, hi, hj, hk)
     use modglobal, only : eps1, ib, ie, jb, je, kb, ke, dx2i, dy2i
     use modcuda,   only : ekh_d, dzf_d, dzfi_d, dzh2i_d
     implicit none

     integer, intent(in) :: hi, hj, hk
     real, device, intent(in)    :: var(ib-hi:ie+hi,jb-hj:je+hj,kb-hk:ke+hk)
     real, device, intent(inout) :: rhs(ib-hi:ie+hi,jb-hj:je+hj,kb   :ke+hk)

     integer :: i, j, k, n, npts

     if (.not. allocated(bndpts_c_d)) return
     npts = bound_info_c%nbndptsrank
     if (npts < 1) return

     !$acc parallel loop default(present) private(i, j, k)
     do n = 1, npts
        i = bndpts_c_d(n,1)
        j = bndpts_c_d(n,2)
        k = bndpts_c_d(n,3)

        if (abs(mask_c_d(i+1,j,k)) < eps1) then
          rhs(i,j,k) = rhs(i,j,k) - 0.5 * (ekh_d(i+1,j,k) + ekh_d(i,j,k)) * (var(i+1,j,k) - var(i,j,k))*dx2i
        end if

        if (abs(mask_c_d(i-1,j,k)) < eps1) then
          rhs(i,j,k) = rhs(i,j,k) + 0.5 * (ekh_d(i,j,k) + ekh_d(i-1,j,k)) * (var(i,j,k) - var(i-1,j,k))*dx2i
        end if

        if (abs(mask_c_d(i,j+1,k)) < eps1) then
          rhs(i,j,k) = rhs(i,j,k) - 0.5 * (ekh_d(i,j+1,k) + ekh_d(i,j,k)) * (var(i,j+1,k) - var(i,j,k))*dy2i
        end if

        if (abs(mask_c_d(i,j-1,k)) < eps1) then
          rhs(i,j,k) = rhs(i,j,k) + 0.5 * (ekh_d(i,j,k) + ekh_d(i,j-1,k)) * (var(i,j,k) - var(i,j-1,k))*dy2i
        end if

        if (abs(mask_c_d(i,j,k+1)) < eps1) then
          rhs(i,j,k) = rhs(i,j,k) - 0.5 * (dzf_d(k+1)*ekh_d(i,j,k) + dzf_d(k)*ekh_d(i,j,k+1)) &
                                        * (var(i,j,k+1) - var(i,j,k))*dzh2i_d(k+1)*dzfi_d(k)
        end if

        if (abs(mask_c_d(i,j,k-1)) < eps1) then
          rhs(i,j,k) = rhs(i,j,k) + 0.5 * (dzf_d(k-1)*ekh_d(i,j,k) + dzf_d(k)*ekh_d(i,j,k-1)) &
                                        * (var(i,j,k) - var(i,j,k-1))*dzh2i_d(k)*dzfi_d(k)
        end if
     end do
     !$acc end parallel loop

   end subroutine diffc_corr_device
#endif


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
#if defined(_GPU)
     use modcuda, only : pull_e120, pull_e12m
#endif
     character(*), intent(in) :: name
     integer :: le12

#if defined(_GPU)
     ! The section state and the cell gradients live on the device; the e12 ghost
     ! planes are part of the device fields (pull_e120 is a no-op after
     ! updateHostForRestart, pull_e12m is not pulled anywhere else).
     call pullMOStateHost
     if (loneeqn) then
       call pull_e120
       call pull_e12m
     end if
#endif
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
     use initfac,   only : facnorm, facz0, facz0h
     use decomp_2d, only : zstart, zend
     use readsparsefiles, only : read_sparse_ijk

     character(20), intent(in) :: fname_bnd, fname_sec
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
           bound_info%recids_u(n,1) = cell_index(bound_info%recpts(n,1), xh)
           bound_info%recids_u(n,2) = cell_index(bound_info%recpts(n,2), yf)
           bound_info%recids_u(n,3) = cell_index(bound_info%recpts(n,3), zf)

           bound_info%recids_v(n,1) = cell_index(bound_info%recpts(n,1), xf)
           bound_info%recids_v(n,2) = cell_index(bound_info%recpts(n,2), yh)
           bound_info%recids_v(n,3) = cell_index(bound_info%recpts(n,3), zf)

           bound_info%recids_w(n,1) = cell_index(bound_info%recpts(n,1), xf)
           bound_info%recids_w(n,2) = cell_index(bound_info%recpts(n,2), yf)
           bound_info%recids_w(n,3) = cell_index(bound_info%recpts(n,3), zh)

           bound_info%recids_c(n,1) = cell_index(bound_info%recpts(n,1), xf)
           bound_info%recids_c(n,2) = cell_index(bound_info%recpts(n,2), yf)
           bound_info%recids_c(n,3) = cell_index(bound_info%recpts(n,3), zf)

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

     call build_wallfun_cache(bound_info)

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


   !> Derive, once, everything the wall functions would otherwise recompute per
   !! section per Runge-Kutta stage.
   !!
   !! The facet section geometry is fixed as soon as the facet files are read,
   !! so none of the following depends on the solution:
   !!
   !!   secdist_loc  the wall distance. For a reconstructed section the offset
   !!                from the boundary point to the reconstruction point costs a
   !!                square root and three grid lookups.
   !!   bndloc_loc   the boundary point as rank-local (i,j,k), and recloc_* the
   !!                reconstruction cells likewise, so zstart is applied here
   !!                rather than per section.
   !!   recw_loc     the trilinear offsets xd, yd, zd for the u, v, w and c
   !!                stencils: three divisions and six grid lookups each.
   !!   wfc_loc      the roughness terms - log(dist/z0), log(z0/z0h),
   !!                fkar2/logdz**2, the two b1*sqdz products the unstable
   !!                branch needs, and the whole neutral coefficient
   !!                (fkar/logdz)**2. Between them these are every logarithm
   !!                and every square root the transfer coefficients evaluated.
   !!
   !! Both the host wall functions and the device kernels read this, the latter
   !! through mirror_sections, which only copies. Deriving it in one place is
   !! what keeps them bit-identical: the alternative, deriving it twice, is what
   !! the earlier device-only version did and it made every change here a choice
   !! between speed on one side and agreement between the two.
   !!
   !! The expressions are written as the wall functions wrote them, in the same
   !! association, so building them here changes no bits.
   subroutine build_wallfun_cache(bi)
     use modglobal, only : ib, ie, jb, je, xf, yf, zf, xh, yh, zh, eps1, fkar, fkar2
     use initfac,   only : facz0, facz0h
     use decomp_2d, only : zstart
     use modmpi,    only : myid
     implicit none
     type(bound_info_type), intent(inout) :: bi

     real, parameter :: b1 = 9.4
     real, parameter :: dm = 7.4
     real, parameter :: dh = 5.3

     integer :: n, sec, fac, i, j
     real    :: d, z0, z0h, logdz, sqdz

     n = bi%nfctsecsrank
     if (n < 1) return

     allocate(bi%secdist_loc(n))
     allocate(bi%bndloc_loc(n,3))
     allocate(bi%recloc_u(n,3), bi%recloc_v(n,3), bi%recloc_w(n,3), bi%recloc_c(n,3))
     allocate(bi%recw_loc(n,RECW_N))
     allocate(bi%wfc_loc(n,WFC_N))

     bi%recw_loc = 0.
     bi%wfc_loc  = 0.

     do sec = 1, n
       fac = bi%secfacids_loc(sec)

       bi%bndloc_loc(sec,1) = bi%secbndpts_loc(sec,1) - zstart(1) + 1
       bi%bndloc_loc(sec,2) = bi%secbndpts_loc(sec,2) - zstart(2) + 1
       bi%bndloc_loc(sec,3) = bi%secbndpts_loc(sec,3) - zstart(3) + 1

       bi%recloc_u(sec,:) = bi%recids_u_loc(sec,:) - zstart + 1
       bi%recloc_v(sec,:) = bi%recids_v_loc(sec,:) - zstart + 1
       bi%recloc_w(sec,:) = bi%recids_w_loc(sec,:) - zstart + 1
       bi%recloc_c(sec,:) = bi%recids_c_loc(sec,:) - zstart + 1

       ! The wall functions used to test this on every section on every stage,
       ! and a kernel cannot stop. Both conditions are on fixed indices, so they
       ! are settled here instead.
       i = bi%bndloc_loc(sec,1)
       j = bi%bndloc_loc(sec,2)
       if ((i < ib) .or. (i > ie) .or. (j < jb) .or. (j > je)) then
         write(*,*) 'problem in wallfunmom ', myid, bi%secbndpts_loc(sec,1), bi%secbndpts_loc(sec,2)
         stop 1
       end if

       if (bi%lcomprec_loc(sec) .or. lnorec .or. bi%lskipsec_loc(sec)) then
         ! The reconstruction point is not used, and recids_* may never have
         ! been set, so the offsets are left at zero. A skipped section never
         ! reaches the wall function either: initibmwallfun flags it before
         ! choosing the reconstruction, or because its reconstruction cell lies
         ! outside the domain, so its recids_* are unset or out of range.
         d = bi%bnddst_loc(sec)
       else
         call validate_reconstruction_cell('sec', bi%recids_u_loc(sec,:))
         call validate_reconstruction_cell('sec', bi%recids_v_loc(sec,:))
         call validate_reconstruction_cell('sec', bi%recids_w_loc(sec,:))
         call validate_reconstruction_cell('sec', bi%recids_c_loc(sec,:))

         d = bi%bnddst_loc(sec) + norm2((/bi%recpts_loc(sec,1) - xf(bi%secbndpts_loc(sec,1)), &
                                          bi%recpts_loc(sec,2) - yf(bi%secbndpts_loc(sec,2)), &
                                          bi%recpts_loc(sec,3) - zf(bi%secbndpts_loc(sec,3))/))

         call cell_offsets(bi%recids_u_loc(sec,:), xh, yf, zf, bi%recpts_loc(sec,:), &
                           bi%recw_loc(sec,RECW_U:RECW_U+2))
         call cell_offsets(bi%recids_v_loc(sec,:), xf, yh, zf, bi%recpts_loc(sec,:), &
                           bi%recw_loc(sec,RECW_V:RECW_V+2))
         call cell_offsets(bi%recids_w_loc(sec,:), xf, yf, zh, bi%recpts_loc(sec,:), &
                           bi%recw_loc(sec,RECW_W:RECW_W+2))
         call cell_offsets(bi%recids_c_loc(sec,:), xf, yf, zf, bi%recpts_loc(sec,:), &
                           bi%recw_loc(sec,RECW_C:RECW_C+2))
       end if
       bi%secdist_loc(sec) = d

       ! Skipped sections never reach the wall function, and lskipsec already
       ! covers facz0 < eps1, so the logarithm below is always well defined.
       if (bi%lskipsec_loc(sec)) cycle
       z0 = facz0(fac)
       if (z0 < eps1) cycle

       logdz = log(d/z0)
       bi%wfc_loc(sec,WFC_LOGDZ) = logdz
       ! The wall functions test logdz > 1. before touching anything else, so
       ! for a section that fails it the rest of the row stays zero.
       if (logdz <= 1.) cycle

       ! Only the stability paths read logzh, and a zero heat roughness makes it
       ! non-finite there in any case; left at zero rather than propagating an
       ! infinity out of initialisation.
       z0h = facz0h(fac)
       if (z0h > 0.) then
         bi%wfc_loc(sec,WFC_LOGZH)  = log(z0/z0h)
         ! log(dist/z0h): with logdz it gives the Monin-Obukhov guard log(dist/max(z0,z0h))
         ! = min(logdz, logdzh) of iwallmom = 4 (initibm_mocells applies the same test)
         bi%wfc_loc(sec,WFC_LOGDZH) = log(d/z0h)
       end if

       sqdz = sqrt(d/z0)
       bi%wfc_loc(sec,WFC_COEF)   = fkar2/(logdz**2)
       bi%wfc_loc(sec,WFC_CM)     = (dm*fkar2)/(logdz**2)*b1*sqdz
       bi%wfc_loc(sec,WFC_CH)     = (dh*fkar2)/(logdz**2)*b1*sqdz
       ! mom_transfer_coef_neutral in full. Its own column rather than a reuse
       ! of WFC_COEF: the two are the same number mathematically but not
       ! bitwise, one squaring a rounded quotient and the other dividing by a
       ! rounded square.
       bi%wfc_loc(sec,WFC_CTMNEU) = (fkar/logdz)**2
     end do

   end subroutine build_wallfun_cache


   !> Normalised offsets of a point within its containing grid cell.
   !!
   !! cell holds global indices and the grid arrays are indexed by them; the
   !! expression is the one trilinear_interp used to evaluate per call.
   subroutine cell_offsets(cell, xgrid, ygrid, zgrid, p, d)
     use modglobal, only : ib, jb, kb, itot, jtot, ktot, ih, jh, kh
     implicit none
     integer, intent(in)  :: cell(3)
     real,    intent(in)  :: xgrid(ib:itot+ih), ygrid(jb:jtot+jh), zgrid(kb:ktot+kh)
     real,    intent(in)  :: p(3)
     real,    intent(out) :: d(3)

     d(1) = (p(1) - xgrid(cell(1))) / (xgrid(cell(1)+1) - xgrid(cell(1)))
     d(2) = (p(2) - ygrid(cell(2))) / (ygrid(cell(2)+1) - ygrid(cell(2)))
     d(3) = (p(3) - zgrid(cell(3))) / (zgrid(cell(3)+1) - zgrid(cell(3)))

   end subroutine cell_offsets


   subroutine validate_reconstruction_cell(tag, cell)
     use modglobal, only : ib, ie, jb, je
     use decomp_2d, only : zstart
     implicit none
     character(len=*), intent(in) :: tag
     integer, intent(in) :: cell(3)
     integer :: i, j, k

     i = cell(1) - zstart(1) + 1
     j = cell(2) - zstart(2) + 1
     k = cell(3) - zstart(3) + 1
     if ((i < ib-1) .or. (i > ie+1) .or. (j < jb-1) .or. (j > je+1)) then
       write(*,*) 'problem in trilinear_interp_var ', tag, i, j, k
       stop 1
     end if

   end subroutine validate_reconstruction_cell


   !> Compare the per-section cache against the expressions it replaced.
   !!
   !! Everything build_wallfun_cache precomputes was, until it was hoisted out
   !! of the time loop, evaluated inside the wall functions on every Runge-Kutta
   !! stage. The expressions below are those, written out again here rather than
   !! shared with the producer, so that the two can disagree: a swapped stencil
   !! grid, a mislabelled cache column or an index left global then shows up as
   !! a mismatch instead of as a quietly wrong wall stress. They are compared
   !! exactly, because both sides evaluate the same expression on the same host.
   !!
   !! problem comes back empty when everything agrees, and otherwise names the
   !! section set and the quantity that did not.
   subroutine check_wallfun_cache(problem)
     implicit none
     character(len=*), intent(out) :: problem

     problem = ''
     call check_one('u', bound_info_u)
     call check_one('v', bound_info_v)
     call check_one('w', bound_info_w)
     call check_one('c', bound_info_c)

   contains

     subroutine check_one(tag, bi)
       use modglobal, only : xf, yf, zf, xh, yh, zh, eps1, fkar, fkar2
       use initfac,   only : facz0, facz0h
       use decomp_2d, only : zstart
       implicit none
       character(len=*), intent(in) :: tag
       type(bound_info_type), intent(in) :: bi

       real, parameter :: b1 = 9.4
       real, parameter :: dm = 7.4
       real, parameter :: dh = 5.3

       integer :: n, sec, fac
       real    :: d, z0, z0h, logdz, sqdz, want(WFC_N), wantw(RECW_N)

       if (problem /= '') return
       if (.not. allocated(bi%wfc_loc)) return
       n = bi%nfctsecsrank
       if (n < 1) return

       do sec = 1, n
         fac = bi%secfacids_loc(sec)

         if (any(bi%bndloc_loc(sec,:) /= bi%secbndpts_loc(sec,:) - zstart + 1)) &
           call flag(tag, 'boundary point')
         if (any(bi%recloc_u(sec,:) /= bi%recids_u_loc(sec,:) - zstart + 1)) call flag(tag, 'u reconstruction cell')
         if (any(bi%recloc_v(sec,:) /= bi%recids_v_loc(sec,:) - zstart + 1)) call flag(tag, 'v reconstruction cell')
         if (any(bi%recloc_w(sec,:) /= bi%recids_w_loc(sec,:) - zstart + 1)) call flag(tag, 'w reconstruction cell')
         if (any(bi%recloc_c(sec,:) /= bi%recids_c_loc(sec,:) - zstart + 1)) call flag(tag, 'c reconstruction cell')

         wantw = 0.
         if (bi%lcomprec_loc(sec) .or. lnorec .or. bi%lskipsec_loc(sec)) then
           d = bi%bnddst_loc(sec)
         else
           d = bi%bnddst_loc(sec) + norm2((/bi%recpts_loc(sec,1) - xf(bi%secbndpts_loc(sec,1)), &
                                            bi%recpts_loc(sec,2) - yf(bi%secbndpts_loc(sec,2)), &
                                            bi%recpts_loc(sec,3) - zf(bi%secbndpts_loc(sec,3))/))
           ! The grid each stencil is staggered on, restated.
           wantw(RECW_U:RECW_U+2) = offsets(bi%recids_u_loc(sec,:), xh, yf, zf, bi%recpts_loc(sec,:))
           wantw(RECW_V:RECW_V+2) = offsets(bi%recids_v_loc(sec,:), xf, yh, zf, bi%recpts_loc(sec,:))
           wantw(RECW_W:RECW_W+2) = offsets(bi%recids_w_loc(sec,:), xf, yf, zh, bi%recpts_loc(sec,:))
           wantw(RECW_C:RECW_C+2) = offsets(bi%recids_c_loc(sec,:), xf, yf, zf, bi%recpts_loc(sec,:))
         end if
         if (bi%secdist_loc(sec) /= d) call flag(tag, 'wall distance')
         if (any(bi%recw_loc(sec,:) /= wantw)) call flag(tag, 'trilinear offsets')

         want = 0.
         z0 = facz0(fac)
         if (.not. bi%lskipsec_loc(sec) .and. z0 >= eps1) then
           logdz = log(d/z0)
           want(WFC_LOGDZ) = logdz
           if (logdz > 1.) then
             z0h = facz0h(fac)
             if (z0h > 0.) then
               want(WFC_LOGZH)  = log(z0/z0h)
               want(WFC_LOGDZH) = log(d/z0h)
             end if
             sqdz = sqrt(d/z0)
             want(WFC_COEF)   = fkar2/(logdz**2)
             want(WFC_CM)     = (dm*fkar2)/(logdz**2)*b1*sqdz
             want(WFC_CH)     = (dh*fkar2)/(logdz**2)*b1*sqdz
             want(WFC_CTMNEU) = (fkar/logdz)**2
           end if
         end if
         if (any(bi%wfc_loc(sec,:) /= want)) call flag(tag, 'roughness terms')

         if (problem /= '') exit
       end do

     end subroutine check_one

     !> Normalised offsets within the containing cell, as trilinear_interp had them.
     function offsets(cell, xgrid, ygrid, zgrid, p)
       use modglobal, only : ib, jb, kb, itot, jtot, ktot, ih, jh, kh
       implicit none
       integer, intent(in) :: cell(3)
       real,    intent(in) :: xgrid(ib:itot+ih), ygrid(jb:jtot+jh), zgrid(kb:ktot+kh)
       real,    intent(in) :: p(3)
       real :: offsets(3)

       offsets(1) = (p(1) - xgrid(cell(1))) / (xgrid(cell(1)+1) - xgrid(cell(1)))
       offsets(2) = (p(2) - ygrid(cell(2))) / (ygrid(cell(2)+1) - ygrid(cell(2)))
       offsets(3) = (p(3) - zgrid(cell(3))) / (zgrid(cell(3)+1) - zgrid(cell(3)))
     end function offsets

     subroutine flag(tag, what)
       implicit none
       character(len=*), intent(in) :: tag, what

       if (problem == '') problem = 'wall function cache ('//tag//'): '//what
     end subroutine flag

   end subroutine check_wallfun_cache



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


#if defined(_GPU)
   !> Device counterpart of solid without a mask.
   !!
   !! Pins the field and kills the tendency inside the solid. One thread per
   !! solid point, and the points are distinct, so nothing races.
   subroutine solid_device(solpts, npts, var, rhs, val, hi, hj, hk)
     use modglobal, only : ib, ie, jb, je, kb, ke
     implicit none

     integer, intent(in) :: npts, hi, hj, hk
     integer, device, intent(in)    :: solpts(npts,3)
     real   , device, intent(inout) :: var(ib-hi:ie+hi,jb-hj:je+hj,kb-hk:ke+hk)
     real   , device, intent(inout) :: rhs(ib-hi:ie+hi,jb-hj:je+hj,kb   :ke+hk)
     real   ,         intent(in)    :: val

     integer :: i, j, k, n

     if (npts < 1) return

     !$acc parallel loop default(present) private(i, j, k)
     do n = 1, npts
       i = solpts(n,1)
       j = solpts(n,2)
       k = solpts(n,3)
       var(i,j,k) = val
       rhs(i,j,k) = 0.
     end do
     !$acc end parallel loop

   end subroutine solid_device


   !> Device counterpart of solid with a mask.
   !!
   !! Same as solid_device, except that a solid point with fluid neighbours
   !! takes their mean instead of val, which is the zero-flux condition the
   !! second-order scalar advection needs. Only fluid neighbours are read, and
   !! the loop writes solid points alone, so the neighbour values cannot change
   !! underneath it however the points are ordered - which is what lets the
   !! host's sequential loop become a parallel one.
   !!
   !! The sums are accumulated in registers in the host's order, so the two
   !! branches agree bit for bit rather than merely closely.
   subroutine solid_masked_device(solpts, npts, var, rhs, val, hi, hj, hk)
     use modglobal, only : ib, ie, jb, je, kb, ke, eps1
     implicit none

     integer, intent(in) :: npts, hi, hj, hk
     integer, device, intent(in)    :: solpts(npts,3)
     real   , device, intent(inout) :: var(ib-hi:ie+hi,jb-hj:je+hj,kb-hk:ke+hk)
     real   , device, intent(inout) :: rhs(ib-hi:ie+hi,jb-hj:je+hj,kb   :ke+hk)
     real   ,         intent(in)    :: val

     integer :: i, j, k, n
     real    :: vsum, rsum, count

     if (npts < 1) return

     !$acc parallel loop default(present) private(i, j, k, vsum, rsum, count)
     do n = 1, npts
       i = solpts(n,1)
       j = solpts(n,2)
       k = solpts(n,3)

       vsum  = val
       rsum  = 0.
       count = 0

       ! Attempt to set zero flux BC
       if (abs(mask_c_d(i,j+1,k) - 1.) < eps1) then ! fluid neighbour
         count = count + 1
         vsum = vsum + var(i,j+1,k)
         rsum = rsum + rhs(i,j+1,k)
       end if

       if (abs(mask_c_d(i,j-1,k) - 1.) < eps1) then
         count = count + 1
         vsum = vsum + var(i,j-1,k)
         rsum = rsum + rhs(i,j-1,k)
       end if

       if (abs(mask_c_d(i,j,k+1) - 1.) < eps1) then
         count = count + 1
         vsum = vsum + var(i,j,k+1)
         rsum = rsum + rhs(i,j,k+1)
       end if

       if (abs(mask_c_d(i,j,k-1) - 1.) < eps1) then
         count = count + 1
         vsum = vsum + var(i,j,k-1)
         rsum = rsum + rhs(i,j,k-1)
       end if

       if (abs(mask_c_d(i+1,j,k) - 1.) < eps1) then
         count = count + 1
         vsum = vsum + var(i+1,j,k)
         rsum = rsum + rhs(i+1,j,k)
       end if

       if (abs(mask_c_d(i-1,j,k) - 1.) < eps1) then
         count = count + 1
         vsum = vsum + var(i-1,j,k)
         rsum = rsum + rhs(i-1,j,k)
       end if

       if (count > 0) then
         var(i,j,k) = (vsum - val) / count
         rhs(i,j,k) = rsum / count
       else
         var(i,j,k) = vsum
         rhs(i,j,k) = rsum
       end if
     end do
     !$acc end parallel loop

   end subroutine solid_masked_device


   !> Device counterpart of advecc2nd_corr_conservative.
   subroutine advecc2nd_corr_conservative_device(var, rhs)
     use modglobal, only : eps1, ib, ie, ih, jb, je, jh, kb, ke, kh, dxi5, dyi5
     use modcuda,   only : u0_d, v0_d, w0_d, dzf_d, dzhi_d, dzfi5_d
     implicit none

     real, device, intent(in)    :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     real, device, intent(inout) :: rhs(ib-ih:ie+ih,jb-jh:je+jh,kb   :ke+kh)

     integer :: i, j, k, n, npts

     if (.not. allocated(bndpts_c_d)) return
     npts = bound_info_c%nbndptsrank
     if (npts < 1) return

     !$acc parallel loop default(present) private(i, j, k)
     do n = 1, npts
       i = bndpts_c_d(n,1)
       j = bndpts_c_d(n,2)
       k = bndpts_c_d(n,3)

       if ((abs(mask_u_d(i+1,j,k)) < eps1) .or. (abs(mask_c_d(i+1,j,k)) < eps1)) then
         rhs(i,j,k) = rhs(i,j,k) + u0_d(i+1,j,k)*(var(i+1,j,k) + var(i,j,k))*dxi5
       end if

       if ((abs(mask_u_d(i,j,k)) < eps1) .or. (abs(mask_c_d(i-1,j,k)) < eps1)) then
         rhs(i,j,k) = rhs(i,j,k) - u0_d(i,j,k)*(var(i-1,j,k) + var(i,j,k))*dxi5
       end if

       if ((abs(mask_v_d(i,j+1,k)) < eps1) .or. (abs(mask_c_d(i,j+1,k)) < eps1)) then
         rhs(i,j,k) = rhs(i,j,k) + v0_d(i,j+1,k)*(var(i,j+1,k) + var(i,j,k))*dyi5
       end if

       if ((abs(mask_v_d(i,j,k)) < eps1) .or. (abs(mask_c_d(i,j-1,k)) < eps1)) then
         rhs(i,j,k) = rhs(i,j,k) - v0_d(i,j,k)*(var(i,j-1,k) + var(i,j,k))*dyi5
       end if

       if ((abs(mask_w_d(i,j,k+1)) < eps1) .or. (abs(mask_c_d(i,j,k+1)) < eps1)) then
         rhs(i,j,k) = rhs(i,j,k) + w0_d(i,j,k+1)*(var(i,j,k+1)*dzf_d(k) + var(i,j,k)*dzf_d(k+1))*dzhi_d(k+1)*dzfi5_d(k)
       end if

       if ((abs(mask_w_d(i,j,k)) < eps1) .or. (abs(mask_c_d(i,j,k-1)) < eps1)) then
         rhs(i,j,k) = rhs(i,j,k) - w0_d(i,j,k)*(var(i,j,k-1)*dzf_d(k) + var(i,j,k)*dzf_d(k-1))*dzhi_d(k)*dzfi5_d(k)
       end if
     end do
     !$acc end parallel loop

   end subroutine advecc2nd_corr_conservative_device


   !> Device counterpart of advecc2nd_corr_liberal.
   subroutine advecc2nd_corr_liberal_device(var, rhs)
     use modglobal, only : eps1, ib, ie, ih, jb, je, jh, kb, ke, kh, dxi5, dyi5
     use modcuda,   only : u0_d, v0_d, w0_d, dzf_d, dzhi_d, dzfi5_d
     implicit none

     real, device, intent(in)    :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     real, device, intent(inout) :: rhs(ib-ih:ie+ih,jb-jh:je+jh,kb   :ke+kh)

     integer :: i, j, k, n, npts

     if (.not. allocated(bndpts_c_d)) return
     npts = bound_info_c%nbndptsrank
     if (npts < 1) return

     !$acc parallel loop default(present) private(i, j, k)
     do n = 1, npts
       i = bndpts_c_d(n,1)
       j = bndpts_c_d(n,2)
       k = bndpts_c_d(n,3)

       if (abs(mask_c_d(i+1,j,k)) < eps1) then ! var(i+1) is solid
         rhs(i,j,k) = rhs(i,j,k) + u0_d(i+1,j,k)*(var(i+1,j,k) + var(i,j,k))*dxi5 &
                                 - u0_d(i+1,j,k)*(var(i  ,j,k) + var(i,j,k))*dxi5
       end if

       if (abs(mask_c_d(i-1,j,k)) < eps1) then ! var(i-1) is solid
         rhs(i,j,k) = rhs(i,j,k) - u0_d(i,j,k)*(var(i-1,j,k) + var(i,j,k))*dxi5 &
                                 + u0_d(i,j,k)*(var(i  ,j,k) + var(i,j,k))*dxi5
       end if

       if (abs(mask_c_d(i,j+1,k)) < eps1) then ! var(j+1) is solid
         rhs(i,j,k) = rhs(i,j,k) + v0_d(i,j+1,k)*(var(i,j+1,k) + var(i,j,k))*dyi5 &
                                 - v0_d(i,j+1,k)*(var(i,j  ,k) + var(i,j,k))*dyi5
       end if

       if (abs(mask_c_d(i,j-1,k)) < eps1) then ! var(j-1) is solid
         rhs(i,j,k) = rhs(i,j,k) - v0_d(i,j,k)*(var(i,j-1,k) + var(i,j,k))*dyi5 &
                                 + v0_d(i,j,k)*(var(i,j  ,k) + var(i,j,k))*dyi5
       end if

       if (abs(mask_c_d(i,j,k+1)) < eps1) then ! var(k+1) is solid
         rhs(i,j,k) = rhs(i,j,k) + w0_d(i,j,k+1)*(var(i,j,k+1)*dzf_d(k) + var(i,j,k)*dzf_d(k+1))*dzhi_d(k+1)*dzfi5_d(k) &
                                 - w0_d(i,j,k+1)*(var(i,j,k  )*dzf_d(k) + var(i,j,k)*dzf_d(k+1))*dzhi_d(k+1)*dzfi5_d(k)
       end if

       if (abs(mask_c_d(i,j,k-1)) < eps1) then ! var(k-1) is solid
         rhs(i,j,k) = rhs(i,j,k) - w0_d(i,j,k)*(var(i,j,k-1)*dzf_d(k) + var(i,j,k)*dzf_d(k-1))*dzhi_d(k)*dzfi5_d(k) &
                                 + w0_d(i,j,k)*(var(i,j,k  )*dzf_d(k) + var(i,j,k)*dzf_d(k-1))*dzhi_d(k)*dzfi5_d(k)
       end if
     end do
     !$acc end parallel loop

   end subroutine advecc2nd_corr_liberal_device
#endif


   subroutine ibmnorm
     use modglobal,   only : ih, jh, kh, ihc, jhc, khc, nsv, dzf, zh, kb, ke, kh, nsv, libm, ltempeq, lmoist, iadv_sv, iadv_cd2, iadv_thl, lconservativeibm
     use modfields,   only : thl0av
#if defined(_GPU)
     use modcuda,     only : um_d, vm_d, wm_d, thlm_d, qtm_d, svm_d, &
                             up_d, vp_d, wp_d, thlp_d, qtp_d, svp_d, &
                             thl0_d, qt0_d, sv0_d
#else
     use modfields,   only : um, vm, wm, thlm, qtm, svm, up, vp, wp, thlp, qtp, svp, thl0, qt0, sv0
#endif

     integer n
     real    solid_thl

     if (.not. libm) return

     ! The interior temperature the solid points are pinned to. A column mean
     ! over host arrays either way: thl0av is a k-profile the host owns, so
     ! there is nothing here for the device to do.
     solid_thl = sum(thl0av(kb:ke)*dzf(kb:ke))/zh(ke+1)

#if defined(_GPU)
     ! Set internal velocities to zero
     call solid_device(solpts_u_d, solid_info_u%nsolptsrank, um_d, up_d, 0., ih, jh, kh)
     call solid_device(solpts_v_d, solid_info_v%nsolptsrank, vm_d, vp_d, 0., ih, jh, kh)
     call solid_device(solpts_w_d, solid_info_w%nsolptsrank, wm_d, wp_d, 0., ih, jh, kh)

     if (ltempeq) then
        call solid_masked_device(solpts_c_d, solid_info_c%nsolptsrank, thlm_d, thlp_d, solid_thl, ih, jh, kh)
        if (iadv_thl == iadv_cd2) then
          if (lconservativeibm) then
            call advecc2nd_corr_conservative_device(thl0_d, thlp_d)
          else
            call advecc2nd_corr_liberal_device(thl0_d, thlp_d)
          end if
        end if
     end if

     if (lmoist) then
       call solid_masked_device(solpts_c_d, solid_info_c%nsolptsrank, qtm_d, qtp_d, 0., ih, jh, kh)
       if (lconservativeibm) then
         call advecc2nd_corr_conservative_device(qt0_d, qtp_d)
       else
         call advecc2nd_corr_liberal_device(qt0_d, qtp_d)
       end if
     end if

     do n=1,nsv
        call solid_masked_device(solpts_c_d, solid_info_c%nsolptsrank, svm_d(:,:,:,n), svp_d(:,:,:,n), 0., ihc, jhc, khc)
        if (iadv_sv(n) == iadv_cd2) then
          if (lconservativeibm) then
            call advecc2nd_corr_conservative_device(sv0_d(:,:,:,n), svp_d(:,:,:,n))
          else
            call advecc2nd_corr_liberal_device(sv0_d(:,:,:,n), svp_d(:,:,:,n))
          end if
        end if
     end do
#else
     ! Set internal velocities to zero
     call solid(solid_info_u, um, up, 0., ih, jh, kh)
     call solid(solid_info_v, vm, vp, 0., ih, jh, kh)
     call solid(solid_info_w, wm, wp, 0., ih, jh, kh)

     ! Scalars
     ! Solid value does not matter when using second order scheme
     ! Set interior to a constant and boundary to average of fluid neighbours
     if (ltempeq) then
        call solid(solid_info_c, thlm, thlp, solid_thl, ih, jh, kh, mask_c)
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
#endif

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


#if !defined(_GPU) || defined(UDALES_DEBUG)
! The host wall functions below, and the helpers only they use, are the CPU
! implementation that the device port mirrors. A GPU release build has no use
! for them, so they are compiled out of it. A GPU debug build keeps them,
! because tests_cuda.f90 verifies the port by running both on the same state.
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
#endif


   !> Does the wall-stress diagnostic have a reader this run?
   !!
   !! tau_x, tau_y and tau_z exist for exactly one consumer: fielddump, when
   !! fieldvars names tx, ty or tz. Nothing else reads them - not statsdump,
   !! not the restart, not the facet outputs, which accumulate their own
   !! fac_tau on the sections. Yet building them costs real bandwidth every
   !! Runge-Kutta stage: bottom snapshots the three tendencies before its wall
   !! function and diffs them after, and ibmwallfun does the same around each
   !! momentum direction - about forty full-field passes per stage between
   !! them, roughly 2 s of a 75 s run at 256^3, spent producing numbers nothing
   !! reads in a run that does not dump stresses.
   !!
   !! So every producer asks this first, on the host and device branches alike
   !! - gating only one side would make the parity comparison dump a computed
   !! field against a stale one. Both sides of the guard are exercised
   !! end to end: fielddump-stress-fields and -partial in the GPU matrix run
   !! with it true, every other case with it false, and
   !! tests_cuda.f90::test_stress_gate pins that the kernels honour the flags.
   !!
   !! Any of the three components requests all three. They travel through one
   !! snapshot kernel, and a run that wants tx but not ty is not a case worth
   !! a per-component guard - the pulls stay per-component regardless.
   logical function stress_diag_wanted()
     use modglobal, only : fielddump_wants
     implicit none
     stress_diag_wanted = fielddump_wants('tx') .or. fielddump_wants('ty') &
                          .or. fielddump_wants('tz')
   end function stress_diag_wanted

   !> The same question for the wall heat flux diagnostic, thl_flux.
   logical function hflux_diag_wanted()
     use modglobal, only : fielddump_wants
     implicit none
     hflux_diag_wanted = fielddump_wants('hf')
   end function hflux_diag_wanted

   subroutine ibmwallfun
     use modglobal, only : libm, iwallmom, xhat, yhat, zhat, ltempeq, lmoist, &
                           ib, ie, ih, ihc, jb, je, jh, jhc, kb, ke, kh, khc, nsv, totheatflux, totqflux, nfcts, rk3step, timee, lwritefac, dt, dtfac, tfac, tnextfac
     use modfields, only : thl0, qt0, sv0, up, vp, wp, thlp, qtp, svp, &
                           tau_x, tau_y, tau_z, thl_flux
     use modmpi, only : myid
     use modstat_nc, only : writestat_nc, writestat_1D_nc, writestat_2D_nc
#if defined(_GPU)
     use modcuda, only : up_d, vp_d, wp_d, thlp_d, qtp_d, svp_d, &
                         thl0_d, qt0_d, sv0_d, tau_x_d, tau_y_d, tau_z_d, thl_flux_d
#endif

     real, allocatable :: rhs(:,:,:)
     integer n
     logical :: ltau, lhf

      if (.not. libm) return

      ! See stress_diag_wanted: the snapshot/delta pairs around each wall
      ! function exist only to feed fielddump's stress fields, and they cost
      ! full-field passes every stage. The wall functions themselves, the
      ! facet reductions and the diffusion corrections are physics and run
      ! regardless.
      ltau = stress_diag_wanted()
      lhf  = hflux_diag_wanted()

#if defined(_GPU)
      if (iwallmom > 1) then
        if (ltau) call copy_tendency_device(rhs_ibm_d, up_d)
        call wallfunmom_dir_device(1, up_d)
        if (ltau) call accumulate_delta_device(tau_x_d, up_d, rhs_ibm_d)
        call reduce_fac_tau_device(1)

        if (ltau) call copy_tendency_device(rhs_ibm_d, vp_d)
        call wallfunmom_dir_device(2, vp_d)
        if (ltau) call accumulate_delta_device(tau_y_d, vp_d, rhs_ibm_d)
        call reduce_fac_tau_device(2)

        if (ltau) call copy_tendency_device(rhs_ibm_d, wp_d)
        call wallfunmom_dir_device(3, wp_d)
        if (ltau) call accumulate_delta_device(tau_z_d, wp_d, rhs_ibm_d)
        call reduce_fac_tau_device(3)
      end if

      call diffu_corr_device
      call diffv_corr_device
      call diffw_corr_device

      if (ltempeq .or. lmoist .or. lwritefac) then
        if (ltempeq .and. lhf) call copy_tendency_device(rhs_ibm_d, thlp_d)
        totheatflux = 0.
        totqflux = 0.
        call wallfunheat_dir_device
        if (ltempeq .and. lhf) call accumulate_delta_device(thl_flux_d, thlp_d, rhs_ibm_d)
        if (ltempeq) call diffc_corr_device(thl0_d, thlp_d, ih, jh, kh)
        if (lmoist)  call diffc_corr_device(qt0_d, qtp_d, ih, jh, kh)
        call reduce_fac_heat_device
      end if

      do n = 1,nsv
        call diffc_corr_device(sv0_d(:,:,:,n), svp_d(:,:,:,n), ihc, jhc, khc)
      end do
#else

      if (ltau .or. lhf) allocate(rhs(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh))

      if (iwallmom > 1) then
        if (ltau) rhs = up
        call wallfunmom(xhat, up, bound_info_u)
        if (ltau) tau_x(:,:,kb:ke+kh) = tau_x(:,:,kb:ke+kh) + (up - rhs)

        if (ltau) rhs = vp
        call wallfunmom(yhat, vp, bound_info_v)
        if (ltau) tau_y(:,:,kb:ke+kh) = tau_y(:,:,kb:ke+kh) + (vp - rhs)

        if (ltau) rhs = wp
        call wallfunmom(zhat, wp, bound_info_w)
        if (ltau) tau_z(:,:,kb:ke+kh) = tau_z(:,:,kb:ke+kh) + (wp - rhs)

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
        if (lhf) rhs = thlp
        totheatflux = 0 ! Reset total heat flux to zero so we only account for that in this step.
        totqflux = 0
        call wallfunheat
        if (lhf) thl_flux(:,:,kb:ke+kh) = thl_flux(:,:,kb:ke+kh) + (thlp - rhs)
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

      if (allocated(rhs)) deallocate(rhs)
#endif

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


#if !defined(_GPU) || defined(UDALES_DEBUG)
   subroutine wallfunmom(dir, rhs, bound_info)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, &
                           dxdydzfi, dxdydzhi, iwallmom, xhat, yhat, zhat, vec0, nfcts, lwritefac, rk3step, &
                           iwallmom_mo, ustin, iwalltemp
     use modfields, only : u0, v0, w0, thl0, qt0
     use initfac,   only : facT, facz0, facz0h, facnorm, faca
     use modsurface, only : mo_local_update
     use modmpi,    only : comm3d, mpi_sum, mpierr, my_real

     real, intent(in)    :: dir(3)
     real, intent(inout) :: rhs(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
     type(bound_info_type) :: bound_info

     integer i, j, k, sec, fac
     real dist, stress, stress_dir, area, momvol, Tair, qtair, logdz, &
          utan, ctm, a, a_is, a_xn, a_yn, a_zn, stress_ix, stress_iy, stress_iz, &
          wthl_up, wqt_up, ustar
     real, dimension(3) :: uvec, norm, strm, span, stressvec
     logical :: valid, lwgrid, lmosec, lstab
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
     case(2)
       interp_velocity_ptr => interp_velocity_v
       interp_temperature_ptr => interp_temperature_v
       interp_scalar_ptr => interp_scalar_v
     case(3)
       interp_velocity_ptr => interp_velocity_w
       interp_temperature_ptr => interp_temperature_w
       interp_scalar_ptr => interp_scalar_w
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

       ! Fixed geometry, so read rather than computed; see build_wallfun_cache.
       ! The test is made before the interpolation rather than after it, as it
       ! once was: the interpolation has no side effect, so a section that fails
       ! here can skip the whole stencil instead of only the stress.
       logdz = bound_info%wfc_loc(sec,WFC_LOGDZ)
       if (logdz <= 1.) cycle

       i = bound_info%bndloc_loc(sec,1)
       j = bound_info%bndloc_loc(sec,2)
       k = bound_info%bndloc_loc(sec,3)

       dist = bound_info%secdist_loc(sec)
       if (bound_info%lcomprec_loc(sec) .or. lnorec) then
         uvec = interp_velocity_ptr(i, j, k)
         if (lstab .or. lmosec) Tair  = interp_temperature_ptr(i, j, k)
         if (lmosec)            qtair = interp_scalar_ptr(qt0, i, j, k)
       else
         uvec(1) = trilinear_interp_cached(u0, bound_info%recloc_u(sec,:), &
                                           bound_info%recw_loc(sec,RECW_U:RECW_U+2))
         uvec(2) = trilinear_interp_cached(v0, bound_info%recloc_v(sec,:), &
                                           bound_info%recw_loc(sec,RECW_V:RECW_V+2))
         uvec(3) = trilinear_interp_cached(w0, bound_info%recloc_w(sec,:), &
                                           bound_info%recw_loc(sec,RECW_W:RECW_W+2))
         if (lstab .or. lmosec) &
           Tair = trilinear_interp_cached(thl0, bound_info%recloc_c(sec,:), &
                                          bound_info%recw_loc(sec,RECW_C:RECW_C+2))
         if (lmosec) &
           qtair = trilinear_interp_cached(qt0, bound_info%recloc_c(sec,:), &
                                           bound_info%recw_loc(sec,RECW_C:RECW_C+2))
       end if

       ! Monin-Obukhov sections also divide by log(dist/z0h), so z0h enters the same guard:
       ! log(dist/max(z0,z0h)) = min(logdz, log(dist/z0h)), the latter cached as WFC_LOGDZH
       if (lmosec .and. (bound_info%wfc_loc(sec,WFC_LOGDZH) <= 1.)) cycle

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
           ctm = mom_transfer_coef_stability(utan, dist, Tair, facT(fac,1), &
                                             logdz, bound_info%wfc_loc(sec,WFC_LOGZH), &
                                             bound_info%wfc_loc(sec,WFC_COEF), &
                                             bound_info%wfc_loc(sec,WFC_CM), &
                                             bound_info%wfc_loc(sec,WFC_CH))
         else ! neutral: iwallmom = 3, and the steep facets of iwallmom = 4 with iwalltemp = 1
           ctm = bound_info%wfc_loc(sec,WFC_CTMNEU)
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

       ! dxdydzfi is 1/(dx*dy*dzf(k)), formed once in initglobal. The device
       ! kernel multiplies by the same array, so the two stay bit-identical.
       ! w lives on zh(k), so its control volume is dzh(k) thick; u and v live on zf(k)
       if (lwgrid) then
         momvol = stress_dir * area * dxdydzhi(k)
       else
         momvol = stress_dir * area * dxdydzfi(k)
       end if
       rhs(i,j,k) = rhs(i,j,k) - momvol
       fac_tau_loc(fac) = fac_tau_loc(fac) + stress_dir * area ! output stresses on facets
     end do

     if (allocated(fac_tau_raw)) fac_tau_raw = fac_tau_loc(1:nfcts)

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
     use modglobal, only : dxdydzfi, &
                           xhat, yhat, zhat, vec0, ltempeq, lmoist, iwalltemp, iwallmoist, lEB, lwritefac, nfcts, rk3step, totheatflux, totqflux, &
                           iwallmom, iwallmom_mo
     use modfields, only : u0, v0, w0, thl0, thlp, qt0, qtp, pres0
     use initfac,   only : facT, facz0, facz0h, facnorm, facfluxh, facfluxq, facfluxset, fachf, facef, facqsat, fachurel, facf, faclGR, facwater, faca
     use modmpi,    only : comm3d, mpi_sum, mpierr, my_real
     use modibmdata, only : bctfxm, bctfxp, bctfym, bctfyp, bctfz
     use modsurface, only : min_horv

     integer i, j, k, sec, fac
     real :: dist, hflux, qflux, area, Tair, utan, cth, htc, logdz, cveg, hurel, qtair, qwall, resa, resc, ress
     real, dimension(3) :: uvec, norm, span, strm
     real, dimension(1:nfcts) :: fac_htc_loc, fac_cth_loc, fac_pres_loc, fac_pres2_loc
     logical :: valid, lmofac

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

       i = bound_info_c%bndloc_loc(sec,1)
       j = bound_info_c%bndloc_loc(sec,2)
       k = bound_info_c%bndloc_loc(sec,3)

       fac_pres_loc(fac) = fac_pres_loc(fac) + pres0(i,j,k) * area ! output pressure on facets
       fac_pres2_loc(fac) = fac_pres2_loc(fac) +  pres0(i,j,k)* pres0(i,j,k) * area

       if (bound_info_c%lskipsec_loc(sec)) cycle
       !if (facz0(fac) < eps1) cycle
       ! iwallmom = 4: with iwalltemp = 1 a Monin-Obukhov facet takes its facet-type flux or bctfz (and bcqfz)
       ! whatever its slope, the fluxes its surface layer assumes; the other facets keep the per-direction values.
       ! With iwalltemp = 2 it takes the fluxes of its Monin-Obukhov state (mo_section_tskin).
       lmofac = .false.
       if (iwallmom == iwallmom_mo) lmofac = lfacmo(fac)

       htc = 0.
       cth = 0.
       ! Fixed geometry; see build_wallfun_cache. Tested before the
       ! interpolation rather than after it, which is free of side effects.
       logdz = bound_info_c%wfc_loc(sec,WFC_LOGDZ)
       if (logdz <= 1.) cycle

       dist = bound_info_c%secdist_loc(sec)
       if (bound_info_c%lcomprec_loc(sec) .or. lnorec) then ! section aligned with grid - use this cell's velocity
         uvec = interp_velocity_c(i, j, k)
         Tair = thl0(i,j,k)
         qtair = qt0(i,j,k)
       else ! use velocity at reconstruction point
         uvec(1) = trilinear_interp_cached(u0, bound_info_c%recloc_u(sec,:), &
                                           bound_info_c%recw_loc(sec,RECW_U:RECW_U+2))
         uvec(2) = trilinear_interp_cached(v0, bound_info_c%recloc_v(sec,:), &
                                           bound_info_c%recw_loc(sec,RECW_V:RECW_V+2))
         uvec(3) = trilinear_interp_cached(w0, bound_info_c%recloc_w(sec,:), &
                                           bound_info_c%recw_loc(sec,RECW_W:RECW_W+2))
         Tair  = trilinear_interp_cached(thl0, bound_info_c%recloc_c(sec,:), &
                                         bound_info_c%recw_loc(sec,RECW_C:RECW_C+2))
         qtair = trilinear_interp_cached( qt0, bound_info_c%recloc_c(sec,:), &
                                         bound_info_c%recw_loc(sec,RECW_C:RECW_C+2))
       end if

       ! as in wallfunmom: log(dist/max(z0,z0h)) <= 1 skips a Monin-Obukhov section
       if (lmofac .and. (bound_info_c%wfc_loc(sec,WFC_LOGDZH) <= 1.)) cycle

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
             call heat_transfer_coef_flux(utan, dist, Tair, facT(fac, 1), &
                                          logdz, bound_info_c%wfc_loc(sec,WFC_LOGZH), &
                                          bound_info_c%wfc_loc(sec,WFC_COEF), &
                                          bound_info_c%wfc_loc(sec,WFC_CM), &
                                          bound_info_c%wfc_loc(sec,WFC_CH), &
                                          cth, hflux, htc)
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
         thlp(i,j,k) = thlp(i,j,k) - hflux * area * dxdydzfi(k)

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
         qtp(i,j,k) = qtp(i,j,k) - qflux * area * dxdydzfi(k)

         if (lEB) then
           facef(fac) = facef(fac) + qflux * area ! [Km^2/s] (will be divided by facetarea(fac) in modEB)
         end if
       end if

     end do

     ! Published before the area normalisation, so that the device port has the
     ! raw accumulators to be compared against. See fac_tau_raw.
     if (allocated(fac_htc_raw)) then
       fac_htc_raw   = fac_htc_loc(1:nfcts)
       fac_cth_raw   = fac_cth_loc(1:nfcts)
       fac_pres_raw  = fac_pres_loc(1:nfcts)
       fac_pres2_raw = fac_pres2_loc(1:nfcts)
     end if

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


   !> Trilinear interpolation of a field at a reconstruction point.
   !!
   !! cell holds rank-local indices and d the normalised offsets within it, both
   !! precomputed per section by build_wallfun_cache. What is left is an
   !! eight-point gather: the grid arrays, the global-to-local shift and the
   !! three divisions the offsets cost are all settled at initialisation, as is
   !! the off-rank check this used to make on every call.
   real function trilinear_interp_cached(var, cell, d)
     use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
     implicit none
     real,    intent(in) :: var(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
     integer, intent(in) :: cell(3)
     real,    intent(in) :: d(3)
     real, dimension(8)  :: corners
     real :: xd, yd, zd

     corners = eval_corners(var, cell(1), cell(2), cell(3))
     xd = d(1); yd = d(2); zd = d(3)

     trilinear_interp_cached = corners(1) * (1-xd)*(1-yd)*(1-zd) + & ! c000
                               corners(2) * (  xd)*(1-yd)*(1-zd) + & ! c100
                               corners(3) * (1-xd)*(  yd)*(1-zd) + & ! c010
                               corners(4) * (  xd)*(  yd)*(1-zd) + & ! c110
                               corners(5) * (1-xd)*(1-yd)*(  zd) + & ! c001
                               corners(6) * (  xd)*(1-yd)*(  zd) + & ! c101
                               corners(7) * (1-xd)*(  yd)*(  zd) + & ! c011
                               corners(8) * (  xd)*(  yd)*(  zd)     ! c111

   end function trilinear_interp_cached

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
#endif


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


#if !defined(_GPU) || defined(UDALES_DEBUG)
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
       ! One reciprocal and three multiplies rather than three divisions; the
       ! device kernel normalises the same way, so the two agree bit for bit.
       span = span * (1./norm2(span))
       valid = .true.
     end if
     strm = cross_product(span, norm)

   end subroutine local_coords


   real function mom_transfer_coef_stability(utan, dist, Tair, Tsurf, &
                                             logdz, logzh, coef, cmfac, chfac)
     ! By Ivo Suter. calculates the momentum transfer coefficient based on the
     ! surface tangential velocity 'utan' at a distance 'dist' from the surface.
     ! Stability are included using the air temperature Tair and surface temperature Tsurf.
     !
     ! The roughness terms arrive already evaluated, from the per-section cache
     ! build_wallfun_cache fills: logdz = log(dist/z0), logzh = log(z0/z0h),
     ! coef = fkar2/logdz**2 and cmfac, chfac the two (d*fkar2)/logdz**2*b1*sqdz
     ! products. None of them depends on the solution, and together they were
     ! every logarithm and the square root this routine evaluated per call. The
     ! neutral coefficient (fkar/logdz)**2 is cached whole, so the routine
     ! mom_transfer_coef_neutral used to provide it is gone.
     use modglobal, only : grav, prandtlturb

      implicit none
      real, intent(in) :: dist, Tsurf, Tair, utan
      real, intent(in) :: logdz, logzh, coef, cmfac, chfac
      real, parameter :: b1 = 9.4 !parameters from uno1995
      real, parameter :: b2 = 4.7
      real :: dT, Ribl0, Ribl1, Fm, Fh, M

      dT = Tair - Tsurf
      Ribl0 = grav * dist * dT / (Tsurf * utan**2) !Eq. 6, guess initial Ri

      IF (Ribl0 > 0.) THEN !0.25 approx critical for bulk Richardson number  => stable
         Fm = 1./(1. + b2*Ribl0)**2 !Eq. 4
         Fh = Fm !Eq. 4
      ELSE ! => unstable
         Fm = 1. - (b1*Ribl0)/(1. + cmfac*SQRT(ABS(Ribl0))) !Eq. 3
         Fh = 1. - (b1*Ribl0)/(1. + chfac*SQRT(ABS(Ribl0))) !Eq. 3
      END IF

      M = prandtlturb*logdz*SQRT(Fm)/Fh !Eq. 14

      Ribl1 = Ribl0 - Ribl0*prandtlturb*logzh/(prandtlturb*logzh + M) !Eq. 17

      !interate to get new Richardson number
      IF (Ribl1 > 0.) THEN !0.25 approx critical for bulk Richardson number  => stable
         Fm = 1./(1. + b2*Ribl1)**2 !Eq. 4
      ELSE ! => unstable
         Fm = 1. - (b1*Ribl1)/(1. + cmfac*SQRT(ABS(Ribl1))) !Eq. 3
      END IF

      mom_transfer_coef_stability = coef*Fm !Eq. 7

   end function mom_transfer_coef_stability


   subroutine heat_transfer_coef_flux(utan, dist, Tair, Tsurf, &
                                      logdz, logzh, coef, cmfac, chfac, cth, flux, htc)
     ! The roughness terms arrive already evaluated; see
     ! mom_transfer_coef_stability for what they are and why.
     use modglobal, only : grav, prandtlturb

      implicit none
      real, intent(in)  :: dist, Tsurf, Tair, utan
      real, intent(in)  :: logdz, logzh, coef, cmfac, chfac
      real, intent(out) :: cth, flux, htc
      real, parameter :: b1 = 9.4 !parameters from Uno1995
      real, parameter :: b2 = 4.7
      !real :: Pr
      real :: dT, Ribl0, Ribl1, Fm, Fh, M, dTrough

      !Pr = 1.
      !Pr = prandtlmol
      dT = Tair - Tsurf
      Ribl0 = grav * dist * dT / (Tsurf * utan**2) !Eq. 6, guess initial Ri

      cth = 0.
      flux = 0.
      if (Ribl0 > 0.) then
         Fm = 1./(1. + b2*Ribl0)**2 !Eq. 4
         Fh = Fm !Eq. 4
      else ! => unstable
         Fm = 1. - (b1*Ribl0)/(1. + cmfac*sqrt(abs(Ribl0))) !Eq. 3
         Fh = 1. - (b1*Ribl0)/(1. + chfac*sqrt(abs(Ribl0))) !Eq. 3
      end if

      M = prandtlturb*logdz*sqrt(Fm)/Fh !Eq. 14
      Ribl1 = Ribl0 - Ribl0*prandtlturb*logzh/(prandtlturb*logzh + M) !Eq. 17

      !interate to get new Richardson number
      if (Ribl1 > 0.) then
         Fm = 1./(1. + b2*Ribl1)**2 !Eq. 4
         Fh = Fm !Eq. 4
      else ! => unstable
         Fm = 1. - (b1*Ribl1)/(1. + cmfac*sqrt(abs(Ribl1))) !Eq. 3
         Fh = 1. - (b1*Ribl1)/(1. + chfac*sqrt(abs(Ribl1))) !Eq. 3
      end if

      ! Uno (2)
      M = prandtlturb*logdz*sqrt(Fm)/Fh !Eq. 14
      dTrough = dT*1./(prandtlturb*logzh/M + 1.) !Eq. 13a
      cth = coef*Fh/prandtlturb ! Ivo's heat transfer coefficient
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
#endif

   ! Compiled on every build: the host mo_section_tskin (iwallmom = 4) above the wall-function block
   ! calls it, and a GPU Release build compiles that routine too.
   real function moist_flux(cveg, resa, qtair, qwall, hurel, resc, ress)
     real, intent(in) :: cveg, resa, qtair, qwall, hurel, resc, ress

     moist_flux = min(0., cveg * (qtair - qwall)         / (resa + resc) + &
                     (1 - cveg)* (qtair - qwall * hurel) / (resa + ress))

   end function moist_flux


#if defined(_GPU)
   !> The flags arrive as arguments because the e12 bottom-plane copy in here
   !! is physics and the tau snapshot is diagnostics: the kernel always runs,
   !! and the two wanted-flags decide whether the snapshot loops inside it do.
   !! See stress_diag_wanted.
   attributes(global) subroutine bottom_set_tau_cuda(ltau, lhf)
      use modcuda, only : ih_d, jh_d, kh_d, ie_d, je_d, kb_d, ke_d, &
                          loneeqn_d, ltempeq_d, &
                          e120_d, e12m_d, up_d, vp_d, wp_d, thlp_d, &
                          tau_x_d, tau_y_d, tau_z_d, thl_flux_d, &
                          tidandstride
      implicit none

      logical, value, intent(in) :: ltau, lhf
      integer :: i, j, k, tidx, tidy, tidz, stridex, stridey, stridez

      call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

      if (loneeqn_d) then
         if (tidz == kb_d) then
            do j = tidy - jh_d, je_d + jh_d, stridey
               do i = tidx - ih_d, ie_d + ih_d, stridex
                  e120_d(i, j, kb_d - 1) = e120_d(i, j, kb_d)
                  e12m_d(i, j, kb_d - 1) = e12m_d(i, j, kb_d)
               end do
            end do
         end if
      end if

      if (ltau) then
         do k = tidz, ke_d + kh_d, stridez
            do j = tidy - jh_d, je_d + jh_d, stridey
               do i = tidx - ih_d, ie_d + ih_d, stridex
                  tau_x_d(i,j,k) = up_d(i,j,k)
                  tau_y_d(i,j,k) = vp_d(i,j,k)
                  tau_z_d(i,j,k) = wp_d(i,j,k)
               end do
            end do
         end do
      end if

      if (ltempeq_d .and. lhf) then
         do k = tidz, ke_d + kh_d, stridez
            do j = tidy - jh_d, je_d + jh_d, stridey
               do i = tidx - ih_d, ie_d + ih_d, stridex
                  thl_flux_d(i,j,k) = thlp_d(i,j,k)
               end do
            end do
         end do
      end if
   end subroutine bottom_set_tau_cuda

   attributes(global) subroutine bottom_update_thlp_cuda(wtsurf)
      use modcuda, only : ie_d, je_d, kb_d, dzf_d, dzfi_d, dzh2i_d, &
                          ekh_d, thl0_d, thlp_d, &
                          tidandstride
      implicit none
      real, value, intent(in) :: wtsurf
      integer :: i, j, tidx, tidy, tidz, stridex, stridey, stridez

      call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

      if (tidz == kb_d) then
         do j = tidy, je_d, stridey
            do i = tidx, ie_d, stridex
               thlp_d(i, j, kb_d) = thlp_d(i, j, kb_d) + ( &
                                    0.5*(dzf_d(kb_d - 1)*ekh_d(i, j, kb_d) + dzf_d(kb_d)*ekh_d(i, j, kb_d - 1)) &
                                    *(thl0_d(i, j, kb_d) - thl0_d(i, j, kb_d - 1)) &
                                    *dzh2i_d(kb_d) &
                                    - wtsurf &
                                    )*dzfi_d(kb_d)
            end do
         end do
     end if
   end subroutine bottom_update_thlp_cuda

   attributes(global) subroutine bottom_update_qtp_cuda(wqsurf)
      use modcuda, only : ie_d, je_d, kb_d, dzf_d, dzfi_d, dzh2i_d, &
                          ekh_d, qt0_d, qtp_d, &
                          tidandstride
      implicit none
      real, value, intent(in) :: wqsurf
      integer :: i, j, tidx, tidy, tidz, stridex, stridey, stridez

      call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

      if (tidz == kb_d) then  
         do j = tidy, je_d, stridey
            do i = tidx, ie_d, stridex
               qtp_d(i, j, kb_d) = qtp_d(i, j, kb_d) + ( &
                                   0.5*(dzf_d(kb_d - 1)*ekh_d(i, j, kb_d) + dzf_d(kb_d)*ekh_d(i, j, kb_d - 1)) &
                                   *(qt0_d(i, j, kb_d) - qt0_d(i, j, kb_d - 1)) &
                                   *dzh2i_d(kb_d) &
                                   - wqsurf &
                                   )*dzfi_d(kb_d)
            end do
         end do
      end if
   end subroutine bottom_update_qtp_cuda

   attributes(global) subroutine bottom_update_svp_cuda(m)
      use modcuda, only : ie_d, je_d, kb_d, dzf_d, dzfi_d, dzh2i_d, &
                          ekh_d, sv0_d, svp_d, &
                          tidandstride
      implicit none
      integer, value, intent(in) :: m
      integer :: i, j, tidx, tidy, tidz, stridex, stridey, stridez

      call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

      if (tidz == kb_d) then
         do j = tidy, je_d, stridey
            do i = tidx, ie_d, stridex
               svp_d(i, j, kb_d, m) = svp_d(i, j, kb_d, m) + ( &
                                      0.5*(dzf_d(kb_d - 1)*ekh_d(i, j, kb_d) + dzf_d(kb_d)*ekh_d(i, j, kb_d - 1)) &
                                      *(sv0_d(i, j, kb_d, m) - sv0_d(i, j, kb_d - 1, m)) &
                                      *dzh2i_d(kb_d) &
                                      + 0. &
                                      )*dzfi_d(kb_d)
            end do
         end do
      end if
   end subroutine bottom_update_svp_cuda

   attributes(global) subroutine bottom_update_tau_cuda(ltau, lhf)
      use modcuda, only : ih_d, jh_d, kh_d, ie_d, je_d, ke_d, &
                          ltempeq_d, &
                          up_d, vp_d, wp_d, thlp_d, &
                          tau_x_d, tau_y_d, tau_z_d, thl_flux_d, &
                          tidandstride
      implicit none

      logical, value, intent(in) :: ltau, lhf
      integer :: i, j, k, tidx, tidy, tidz, stridex, stridey, stridez

      call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

      if (ltau) then
         do k = tidz, ke_d + kh_d, stridez
            do j = tidy - jh_d, je_d + jh_d, stridey
               do i = tidx - ih_d, ie_d + ih_d, stridex
                  tau_x_d(i,j,k) = up_d(i,j,k) - tau_x_d(i,j,k)
                  tau_y_d(i,j,k) = vp_d(i,j,k) - tau_y_d(i,j,k)
                  tau_z_d(i,j,k) = wp_d(i,j,k) - tau_z_d(i,j,k)
               end do
            end do
         end do
      end if

      if (ltempeq_d .and. lhf) then
         do k = tidz, ke_d + kh_d, stridez
            do j = tidy - jh_d, je_d + jh_d, stridey
               do i = tidx - ih_d, ie_d + ih_d, stridex
                  thl_flux_d(i,j,k) = thlp_d(i,j,k) - thl_flux_d(i,j,k)
               end do
            end do
         end do
      end if
   end subroutine bottom_update_tau_cuda
#endif

   subroutine bottom
      ! By Ivo Suter.
      !kind of obsolete when road facets are being used
      !vegetated floor not added (could simply be copied from vegetated horizontal facets)
      use modglobal,   only: ih, jh, kh, lbottom, ltempeq, lmoist, nsv, BCbotm, BCbotT, BCbotq, BCbots
      use modsurfdata, only: thls, z0, z0h, wtsurf, wqsurf
#if defined(_GPU)
      use cudafor
      use modcuda,              only: griddim, blockdim, checkCUDA, u0_d, v0_d, thl0_d, up_d, vp_d, thlp_d, &
                                      momfluxb_d, tfluxb_d, bcTfluxA_d
      use modwallfunctions,     only: wfmneutral_cuda, wfuno_cuda
#else
      use modglobal,            only: ib, ie, jb, je, kb, ke, dzf, dzfi, dzh2i
      use modfields,            only: u0, v0, e120, thl0, qt0, sv0, e12m, up, vp, wp, thlp, qtp, svp, &
                                      momfluxb, tfluxb, tau_x, tau_y, tau_z, thl_flux
      use modsubgriddata,       only: ekh
      use modwallfunctions,     only: wfmneutral, wfuno
#endif
      implicit none
      integer :: i, j, m
      logical :: ltau, lhf

      ! Both branches ask, so a run that dumps stresses computes them on both
      ! sides of the parity comparison and a run that does not skips them on
      ! both. See stress_diag_wanted.
      ltau = stress_diag_wanted()
      lhf  = hflux_diag_wanted()

#if defined(_GPU)
      call bottom_set_tau_cuda<<<griddim,blockdim>>>(ltau, lhf)
      call checkCUDA( cudaGetLastError(), 'bottom_set_tau_cuda' )
#else
      e120(:, :, kb - 1) = e120(:, :, kb)
      e12m(:, :, kb - 1) = e12m(:, :, kb)
      ! wm(:, :, kb) = 0. ! SO moved to modboundary
      ! w0(:, :, kb) = 0.
      if (ltau) then
         tau_x(:,:,kb:ke+kh) = up
         tau_y(:,:,kb:ke+kh) = vp
         tau_z(:,:,kb:ke+kh) = wp
      end if
      if (lhf) thl_flux(:,:,kb:ke+kh) = thlp
#endif

      if (lbottom) then
         !momentum
         if (BCbotm.eq.2) then
#if defined(_GPU)
            bcTfluxA_d = 0.
            call wfuno_cuda<<<griddim,blockdim>>>(ih, jh, kh, up_d, vp_d, thlp_d, &
                                                  momfluxb_d, tfluxb_d, bcTfluxA_d, &
                                                  u0_d, v0_d, thl0_d, thls, z0, z0h, 91)
            call checkCUDA( cudaGetLastError(), 'wfuno_cuda under BCbotm' )
            bcTfluxA = bcTfluxA_d
#else
            call wfuno(ih, jh, kh, up, vp, thlp, momfluxb, tfluxb, bcTfluxA, &
                       u0, v0, thl0, thls, z0, z0h, 91)
#endif
         elseif (BCbotm.eq.3) then
#if defined(_GPU)
            call wfmneutral_cuda<<<griddim,blockdim>>>(ih, jh, kh, up_d, vp_d, momfluxb_d, u0_d, v0_d, z0, 91)
            call checkCUDA( cudaGetLastError(), 'wfmneutral_cuda' )
#else
            call wfmneutral(ih, jh, kh, up, vp, momfluxb, u0, v0, z0, 91)
#endif
         else
            write(0, *) "ERROR: bottom boundary type for momentum undefined"
            stop 1
         end if


         if (ltempeq) then
            if (BCbotT.eq.1) then !neumann/fixed flux bc for temperature
#if defined(_GPU)
               call bottom_update_thlp_cuda<<<griddim,blockdim>>>(wtsurf)
               call checkCUDA( cudaGetLastError(), 'bottom_update_thlp_cuda' )
#else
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
#endif
            else if (BCbotT.eq.2) then !wall function bc for temperature (fixed temperature)
#if defined(_GPU)
               bcTfluxA_d = 0.
               call wfuno_cuda<<<griddim,blockdim>>>(ih, jh, kh, up_d, vp_d, thlp_d, &
                                                     momfluxb_d, tfluxb_d, bcTfluxA_d, &
                                                     u0_d, v0_d, thl0_d, thls, z0, z0h, 92)
               call checkCUDA( cudaGetLastError(), 'wfuno_cuda under BCbotT' )
               bcTfluxA = bcTfluxA_d
#else
               call wfuno(ih, jh, kh, up, vp, thlp, momfluxb, tfluxb, bcTfluxA, &
                          u0, v0, thl0, thls, z0, z0h, 92)
#endif
            else
               write(0, *) "ERROR: bottom boundary type for temperature undefined"
               stop 1
            end if
         end if ! ltempeq

         if (lmoist) then
            if (BCbotq.eq.1) then !neumann/fixed flux bc for moisture
#if defined(_GPU)
               call bottom_update_qtp_cuda<<<griddim,blockdim>>>(wqsurf)
               call checkCUDA( cudaGetLastError(), 'bottom_update_qtp_cuda' )
#else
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
#endif
            else
               write(0, *) "ERROR: bottom boundary type for moisture undefined"
               stop 1
            end if
         end if !lmoist

         if (nsv>0) then
            if (BCbots.eq.1) then !neumann/fixed flux bc for moisture
               do m = 1, nsv
#if defined(_GPU)
                  call bottom_update_svp_cuda<<<griddim,blockdim>>>(m)
                  call checkCUDA( cudaGetLastError(), 'bottom_update_svp_cuda' )
#else
                  do j = jb, je
                     do i = ib, ie
                        svp(i, j, kb, m) = svp(i, j, kb, m) + ( &
                                           0.5*(dzf(kb - 1)*ekh(i, j, kb) + dzf(kb)*ekh(i, j, kb - 1)) &
                                           *(sv0(i, j, kb, m) - sv0(i, j, kb - 1, m)) &
                                           *dzh2i(kb) &
                                           + 0. &
                                           )*dzfi(kb)
                     end do
                  end do
#endif
               end do
            else
               write(0, *) "ERROR: bottom boundary type for scalars undefined"
               stop 1
            end if
         end if

      end if

#if defined(_GPU)
      call bottom_update_tau_cuda<<<griddim,blockdim>>>(ltau, lhf)
      call checkCUDA( cudaGetLastError(), 'bottom_update_tau_cuda' )
#else
      if (ltau) then
         tau_x(:,:,kb:ke+kh) = up - tau_x(:,:,kb:ke+kh)
         tau_y(:,:,kb:ke+kh) = vp - tau_y(:,:,kb:ke+kh)
         tau_z(:,:,kb:ke+kh) = wp - tau_z(:,:,kb:ke+kh)
      end if
      if (lhf) thl_flux(:,:,kb:ke+kh) = thlp - thl_flux(:,:,kb:ke+kh)
#endif

      return
   end subroutine bottom


   subroutine createmasks
      use modglobal, only : libm, ib, ie, jb, je, kb, ke, khc, jtot, rslabs
      use modfields, only : IIc,  IIu,  IIv,  IIw,  IIuw,  IIvw,  IIuv,  &
                            IIcs, IIus, IIvs, IIws, IIuws, IIvws, IIuvs, &
                            IIct, IIut, IIvt, IIwt, IIuwt
      use modmpi,    only : comm3d, mpierr
      ! use m_halo,    only : halo_exchange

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
      ! call halo_exchange(IIuv, 3, opt_zlevel=(/ihc,jhc,0/))
      ! call halo_exchange(IIuv, 3, opt_zlevel=(/ihc,jhc,0/))
      ! call halo_exchange(IIvw, 3, opt_zlevel=(/ihc,jhc,0/))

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
