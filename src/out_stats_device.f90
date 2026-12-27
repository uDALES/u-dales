!> \file out_stats_device.f90
!! Device-side accumulation of the time-averaged statistics of out_stats.
!!
!! On the GPU build the time averages of out_stats (stats_t, its slices,
!! stats_xyt, stats_yt) are accumulated on the device: the sample of every
!! tsample seconds is formed from the prognostic device fields with the same
!! interpolations, SGS fluxes and running-mean update as the host routines of
!! out_stats, into device copies of the host accumulators. Nothing comes down
!! to the host until a dump, when the accumulators are copied once into the
!! host arrays that the unchanged write routines of out_stats then read.
!!
!! This replaces, per sample, a copy of every field the statistics read plus
!! about a hundred single-core passes over the subdomain on the host. The
!! device accumulators cost one field of device memory each; when they do
!! not fit next to the solver (stats_device_init measures the free memory),
!! the run falls back to the host path and says so.
!!
!! The arithmetic is the host arithmetic, operation for operation; the two
!! paths agree to round-off (the Debug self-test in out_stats holds this at
!! 1e-10 of the field scale). The host path stays available as the fallback
!! and as the CPU build.
!!
!! \author Dipanjan Majumdar, Imperial College London
!!
!  This file is part of uDALES.
!
!  uDALES is free software: you can redistribute it and/or modify
!  it under the terms of the GNU General Public License as published by
!  the Free Software Foundation, either version 3 of the License, or
!  (at your option) any later version.
!
!  uDALES is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU General Public License for more details.
!
!  You should have received a copy of the GNU General Public License
!  along with uDALES.  If not, see <http://www.gnu.org/licenses/>.
!
module stats_device
#if defined(_GPU)
  use cudafor
  use modglobal, only : ib, ie, jb, je, kb, ke, ih, jh, kh, nsv, k1, JNO2, &
                        rlvocp, rd, rv, es0, at, bt, tmelt, dyi, lstats_on_device
  use modcuda,   only : um_d, vm_d, wm_d, pres0_d, ekm_d, ekh_d, thlm_d, qtm_d, ql0_d, svm_d, &
                        exnf_d, presf_d, IIc_d, dxf_d, dxhi_d, dzf_d, dzhi_d, dzh2i_d, dzhiq_d, dzfi_d, &
                        checkCUDA
  use modmpi,    only : myid
  implicit none
  private
  public :: stats_device_init, stats_device_exit, stats_device_sample, stats_device_reset
  public :: stats_device_download_vel, stats_device_download_temp, stats_device_download_moist, &
            stats_device_download_rh, stats_device_download_scalar, stats_device_download_pss, &
            stats_device_download_ws
  save

  !> Which groups of accumulators live on the device (set by stats_device_init
  !! from the switches out_stats derives; all false until then).
  logical :: lvel = .false., ltemp = .false., lmoi = .false., lrhum = .false., lpss = .false., lws = .false.
  integer :: nsvd = 0      !< scalars accumulated (nsv when out_stats accumulates scalars, else 0)
  integer :: nwh  = 0      !< pedestrian wind heights

  ! The device copies of the out_stats accumulators, same names with _d,
  ! same bounds (ib:ie,jb:je,kb:ke+kh).
  real, device, allocatable :: ut_d(:,:,:), vt_d(:,:,:), wt_d(:,:,:), pt_d(:,:,:)
  real, device, allocatable :: utik_d(:,:,:), wtik_d(:,:,:), uwtik_d(:,:,:)
  real, device, allocatable :: vtjk_d(:,:,:), wtjk_d(:,:,:), vwtjk_d(:,:,:)
  real, device, allocatable :: utij_d(:,:,:), vtij_d(:,:,:), uvtij_d(:,:,:)
  real, device, allocatable :: utc_d(:,:,:), vtc_d(:,:,:), wtc_d(:,:,:)
  real, device, allocatable :: uutc_d(:,:,:), vvtc_d(:,:,:), wwtc_d(:,:,:)
  real, device, allocatable :: usgst_d(:,:,:), vsgst_d(:,:,:), wsgst_d(:,:,:)
  real, device, allocatable :: thlt_d(:,:,:), tempt_d(:,:,:), thlti_d(:,:,:), thltj_d(:,:,:), thltk_d(:,:,:)
  real, device, allocatable :: uthlti_d(:,:,:), vthltj_d(:,:,:), wthltk_d(:,:,:), thlthlt_d(:,:,:), thlsgst_d(:,:,:)
  real, device, allocatable :: qtt_d(:,:,:), qlt_d(:,:,:), qttk_d(:,:,:), wqttk_d(:,:,:), qtqtt_d(:,:,:), qtsgst_d(:,:,:)
  real, device, allocatable :: rht_d(:,:,:)
  real, device, allocatable :: svt_d(:,:,:,:), svti_d(:,:,:,:), svtj_d(:,:,:,:), svtk_d(:,:,:,:)
  real, device, allocatable :: usvti_d(:,:,:,:), vsvtj_d(:,:,:,:), wsvtk_d(:,:,:,:), svsvt_d(:,:,:,:), svsgst_d(:,:,:,:)
  !> PSS is a state, not an accumulator: out_stats updates it only where the
  !! NO concentration is non-negligible and keeps the previous value elsewhere.
  real, device, allocatable :: PSS_d(:,:,:), PSSt_d(:,:,:)
  ! Pedestrian wind: the 2-D accumulators, the validity masks (1 where the
  ! bracketing cells are fluid) and the vertical brackets per height.
  real,    device, allocatable :: ws_localt_d(:,:,:), ws_10t_d(:,:)
  integer, device, allocatable :: ws_valid_d(:,:,:), ws10_valid_d(:,:)
  integer, allocatable :: ws_klo(:), ws_khi(:)
  real,    allocatable :: ws_wgt(:)
  logical, allocatable :: ws_avail(:)
  integer :: ws10_klo = 0, ws10_khi = 0
  real    :: ws10_wgt = 0.
  logical :: ws10_avail = .false.

contains

  !> Allocate the device accumulators for the groups out_stats accumulates,
  !! or decide against it when they would not fit next to the solver.
  !!
  !! Sets modglobal::lstats_on_device, which the GPU pull before stats_main
  !! (modglobal::stats_wants) and the debug check after it read, so a decision
  !! taken here moves both at once. Called from stats_prepare, after every
  !! other device allocation of the run has happened.
  subroutine stats_device_init(ltempeq_in, lmoist_in, lrh_in, nsv_in, lpss_in, &
                               lws_in, nwh_in, klo, khi, wgt, avail, valid, &
                               klo10, khi10, wgt10, avail10, valid10)
    implicit none
    logical, intent(in) :: ltempeq_in, lmoist_in, lrh_in, lpss_in, lws_in
    integer, intent(in) :: nsv_in, nwh_in
    integer, intent(in) :: klo(nwh_in), khi(nwh_in)
    real,    intent(in) :: wgt(nwh_in)
    logical, intent(in) :: avail(nwh_in)
    logical, intent(in) :: valid(ib:ie,jb:je,nwh_in)
    integer, intent(in) :: klo10, khi10
    real,    intent(in) :: wgt10
    logical, intent(in) :: avail10
    logical, intent(in) :: valid10(ib:ie,jb:je)

    integer(kind=cuda_count_kind) :: free, total
    integer(kind=8) :: nfields, fieldbytes, need, margin
    integer :: istat, h
    integer, allocatable :: ivalid(:,:,:), ivalid10(:,:)

    if (lvel) call stats_device_exit   ! re-entry (self-test): start from nothing

    lstats_on_device = .false.

    ! What would be allocated: one field per accumulator, PSS and its mean.
    nfields = 22
    if (ltempeq_in) nfields = nfields + 10
    if (lmoist_in)  nfields = nfields + 6
    if (lrh_in)     nfields = nfields + 1
    nfields = nfields + 9*nsv_in
    if (lpss_in)    nfields = nfields + 2
    fieldbytes = int(ie-ib+1, 8)*int(je-jb+1, 8)*int(ke+kh-kb+1, 8)*8_8
    need = nfields*fieldbytes

    istat = cudaMemGetInfo(free, total)
    call checkCUDA(istat, 'cudaMemGetInfo in stats_device_init')
    ! Leave the solver its working headroom: a twentieth of the card, and
    ! never less than a gigabyte, stays free after the accumulators.
    margin = max(int(total, 8)/20_8, 1073741824_8)
    if (int(free, 8) - need < margin) then
      write(*,'(A,I0,A,F7.2,A,F7.2,A)') 'stats: rank ', myid, &
        ' keeps the time-averaged statistics on the host: the device accumulators need ', &
        real(need)/2.**30, ' GiB and ', real(free)/2.**30, ' GiB are free.'
      return
    end if

    lvel = .true. ; ltemp = ltempeq_in ; lmoi = lmoist_in ; lrhum = lrh_in
    nsvd = nsv_in ; lpss = lpss_in ; lws = lws_in ; nwh = nwh_in

    allocate(ut_d(ib:ie,jb:je,kb:ke+kh), vt_d(ib:ie,jb:je,kb:ke+kh), wt_d(ib:ie,jb:je,kb:ke+kh), pt_d(ib:ie,jb:je,kb:ke+kh))
    allocate(utik_d(ib:ie,jb:je,kb:ke+kh), wtik_d(ib:ie,jb:je,kb:ke+kh), uwtik_d(ib:ie,jb:je,kb:ke+kh))
    allocate(vtjk_d(ib:ie,jb:je,kb:ke+kh), wtjk_d(ib:ie,jb:je,kb:ke+kh), vwtjk_d(ib:ie,jb:je,kb:ke+kh))
    allocate(utij_d(ib:ie,jb:je,kb:ke+kh), vtij_d(ib:ie,jb:je,kb:ke+kh), uvtij_d(ib:ie,jb:je,kb:ke+kh))
    allocate(utc_d(ib:ie,jb:je,kb:ke+kh), vtc_d(ib:ie,jb:je,kb:ke+kh), wtc_d(ib:ie,jb:je,kb:ke+kh))
    allocate(uutc_d(ib:ie,jb:je,kb:ke+kh), vvtc_d(ib:ie,jb:je,kb:ke+kh), wwtc_d(ib:ie,jb:je,kb:ke+kh))
    allocate(usgst_d(ib:ie,jb:je,kb:ke+kh), vsgst_d(ib:ie,jb:je,kb:ke+kh), wsgst_d(ib:ie,jb:je,kb:ke+kh))
    if (ltemp) then
      allocate(thlt_d(ib:ie,jb:je,kb:ke+kh), tempt_d(ib:ie,jb:je,kb:ke+kh), thlti_d(ib:ie,jb:je,kb:ke+kh))
      allocate(thltj_d(ib:ie,jb:je,kb:ke+kh), thltk_d(ib:ie,jb:je,kb:ke+kh), uthlti_d(ib:ie,jb:je,kb:ke+kh))
      allocate(vthltj_d(ib:ie,jb:je,kb:ke+kh), wthltk_d(ib:ie,jb:je,kb:ke+kh), thlthlt_d(ib:ie,jb:je,kb:ke+kh))
      allocate(thlsgst_d(ib:ie,jb:je,kb:ke+kh))
    end if
    if (lmoi) then
      allocate(qtt_d(ib:ie,jb:je,kb:ke+kh), qlt_d(ib:ie,jb:je,kb:ke+kh), qttk_d(ib:ie,jb:je,kb:ke+kh))
      allocate(wqttk_d(ib:ie,jb:je,kb:ke+kh), qtqtt_d(ib:ie,jb:je,kb:ke+kh), qtsgst_d(ib:ie,jb:je,kb:ke+kh))
    end if
    if (lrhum) allocate(rht_d(ib:ie,jb:je,kb:ke+kh))
    if (nsvd > 0) then
      allocate(svt_d(ib:ie,jb:je,kb:ke+kh,nsvd), svti_d(ib:ie,jb:je,kb:ke+kh,nsvd), svtj_d(ib:ie,jb:je,kb:ke+kh,nsvd))
      allocate(svtk_d(ib:ie,jb:je,kb:ke+kh,nsvd), usvti_d(ib:ie,jb:je,kb:ke+kh,nsvd), vsvtj_d(ib:ie,jb:je,kb:ke+kh,nsvd))
      allocate(wsvtk_d(ib:ie,jb:je,kb:ke+kh,nsvd), svsvt_d(ib:ie,jb:je,kb:ke+kh,nsvd), svsgst_d(ib:ie,jb:je,kb:ke+kh,nsvd))
    end if
    if (lpss) then
      allocate(PSS_d(ib:ie,jb:je,kb:ke+kh), PSSt_d(ib:ie,jb:je,kb:ke+kh))
      PSS_d = 0.
    end if
    if (lws) then
      allocate(ws_localt_d(ib:ie,jb:je,nwh), ws_10t_d(ib:ie,jb:je))
      allocate(ws_valid_d(ib:ie,jb:je,nwh), ws10_valid_d(ib:ie,jb:je))
      allocate(ws_klo(nwh), ws_khi(nwh), ws_wgt(nwh), ws_avail(nwh))
      allocate(ivalid(ib:ie,jb:je,nwh), ivalid10(ib:ie,jb:je))
      ws_klo = klo ; ws_khi = khi ; ws_wgt = wgt ; ws_avail = avail
      ws10_klo = klo10 ; ws10_khi = khi10 ; ws10_wgt = wgt10 ; ws10_avail = avail10
      ivalid = 0
      do h = 1, nwh
        where (valid(:,:,h)) ivalid(:,:,h) = 1
      end do
      ivalid10 = 0
      where (valid10) ivalid10 = 1
      ws_valid_d = ivalid ; ws10_valid_d = ivalid10
      deallocate(ivalid, ivalid10)
    end if

    call stats_device_reset
    lstats_on_device = .true.

    if (myid == 0) write(*,'(A,I0,A,F7.2,A)') 'stats: time-averaged statistics accumulate on the device (', &
                                           nfields, ' fields, ', real(need)/2.**30, ' GiB per rank).'
  end subroutine stats_device_init

  !> Release the device accumulators.
  subroutine stats_device_exit
    implicit none
    if (.not. lvel) return
    deallocate(ut_d, vt_d, wt_d, pt_d, utik_d, wtik_d, uwtik_d, vtjk_d, wtjk_d, vwtjk_d)
    deallocate(utij_d, vtij_d, uvtij_d, utc_d, vtc_d, wtc_d, uutc_d, vvtc_d, wwtc_d, usgst_d, vsgst_d, wsgst_d)
    if (ltemp) deallocate(thlt_d, tempt_d, thlti_d, thltj_d, thltk_d, uthlti_d, vthltj_d, wthltk_d, thlthlt_d, thlsgst_d)
    if (lmoi)  deallocate(qtt_d, qlt_d, qttk_d, wqttk_d, qtqtt_d, qtsgst_d)
    if (lrhum) deallocate(rht_d)
    if (nsvd > 0) deallocate(svt_d, svti_d, svtj_d, svtk_d, usvti_d, vsvtj_d, wsvtk_d, svsvt_d, svsgst_d)
    if (lpss)  deallocate(PSS_d, PSSt_d)
    if (lws)   deallocate(ws_localt_d, ws_10t_d, ws_valid_d, ws10_valid_d, ws_klo, ws_khi, ws_wgt, ws_avail)
    lvel = .false. ; ltemp = .false. ; lmoi = .false. ; lrhum = .false. ; lpss = .false. ; lws = .false.
    nsvd = 0 ; nwh = 0
    lstats_on_device = .false.
  end subroutine stats_device_exit

  !> Zero the accumulators, as the stats_reset_* routines of out_stats do for
  !! the host ones after a dump. PSS keeps its state, as on the host.
  subroutine stats_device_reset
    implicit none
    ut_d = 0. ; vt_d = 0. ; wt_d = 0. ; pt_d = 0.
    utik_d = 0. ; wtik_d = 0. ; uwtik_d = 0.
    vtjk_d = 0. ; wtjk_d = 0. ; vwtjk_d = 0.
    utij_d = 0. ; vtij_d = 0. ; uvtij_d = 0.
    utc_d = 0. ; vtc_d = 0. ; wtc_d = 0.
    uutc_d = 0. ; vvtc_d = 0. ; wwtc_d = 0.
    usgst_d = 0. ; vsgst_d = 0. ; wsgst_d = 0.
    if (ltemp) then
      thlt_d = 0. ; tempt_d = 0. ; thlti_d = 0. ; thltj_d = 0. ; thltk_d = 0.
      uthlti_d = 0. ; vthltj_d = 0. ; wthltk_d = 0. ; thlthlt_d = 0. ; thlsgst_d = 0.
    end if
    if (lmoi) then
      qtt_d = 0. ; qlt_d = 0. ; qttk_d = 0. ; wqttk_d = 0. ; qtqtt_d = 0. ; qtsgst_d = 0.
    end if
    if (lrhum) rht_d = 0.
    if (nsvd > 0) then
      svt_d = 0. ; svti_d = 0. ; svtj_d = 0. ; svtk_d = 0.
      usvti_d = 0. ; vsvtj_d = 0. ; wsvtk_d = 0. ; svsvt_d = 0. ; svsgst_d = 0.
    end if
    if (lpss) PSSt_d = 0.
    if (lws) then
      ws_localt_d = 0. ; ws_10t_d = 0.
    end if
  end subroutine stats_device_reset

  !> One sample: the running-mean update of every accumulator with the
  !! present prognostic fields, (acc*(tstatsdumpp-tsamplep) + x*tsamplep)*tstatsdumppi
  !! as stats_compute_tavg does it on the host.
  subroutine stats_device_sample(tsamplep, tstatsdumpp, tstatsdumppi)
    implicit none
    real, intent(in) :: tsamplep, tstatsdumpp, tstatsdumppi
    real    :: a, b, c
    integer :: n

    a = tstatsdumpp - tsamplep
    b = tsamplep
    c = tstatsdumppi

    call sample_vel(a, b, c)
    if (ltemp) call sample_temp(a, b, c)
    if (lmoi)  call sample_moist(a, b, c)
    if (lrhum) call sample_rh(a, b, c)
    do n = 1, nsvd
      call sample_scalar(n, a, b, c)
    end do
    if (lpss) call sample_pss(a, b, c)
    if (lws)  call sample_ws(a, b, c)
    call checkCUDA(cudaGetLastError(), 'statistics sample kernels in stats_device_sample')
  end subroutine stats_device_sample

  !> Velocities and pressure: the face/centre interpolations and the SGS
  !! momentum fluxes of stats_interpolate_and_sgs_vel, then the 22 means of
  !! stats_compute_tavg_vel.
  subroutine sample_vel(a, b, c)
    implicit none
    real, intent(in) :: a, b, c
    integer :: i, j, k
    real :: uik, wik, vjk, wjk, uij, vij, uc, vc, wc, usgs, vsgs, wsgs, emom
    real :: dyi_l

    dyi_l = dyi
    !$acc parallel loop collapse(3) default(present) &
    !$acc   private(uik, wik, vjk, wjk, uij, vij, uc, vc, wc, usgs, vsgs, wsgs, emom)
    do k = kb, ke+kh
      do j = jb, je
        do i = ib, ie
          uik = 0.5*dzhi_d(k)*(um_d(i,j,k)*dzf_d(k-1) + um_d(i,j,k-1)*dzf_d(k))
          wik = 0.5*dxhi_d(i)*(wm_d(i,j,k)*dxf_d(i-1) + wm_d(i-1,j,k)*dxf_d(i))
          vjk = 0.5*dzhi_d(k)*(vm_d(i,j,k)*dzf_d(k-1) + vm_d(i,j,k-1)*dzf_d(k))
          wjk = 0.5*(wm_d(i,j,k) + wm_d(i,j-1,k))
          uij = 0.5*(um_d(i,j,k) + um_d(i,j-1,k))
          vij = 0.5*dxhi_d(i)*(vm_d(i,j,k)*dxf_d(i-1) + vm_d(i-1,j,k)*dxf_d(i))
          uc  = 0.5*(um_d(i+1,j,k) + um_d(i,j,k))
          vc  = 0.5*(vm_d(i,j+1,k) + vm_d(i,j,k))
          if (k == ke+kh) then
            wc = 0.5*(wm_d(i,j,k) + wm_d(i,j,k-1))   ! the host copies wc(k-1) up
          else
            wc = 0.5*(wm_d(i,j,k+1) + wm_d(i,j,k))
          end if
          ! ekm to the uw corner
          emom = ( dzf_d(k-1) * ( ekm_d(i,j,k)*dxf_d(i-1)   + ekm_d(i-1,j,k)*dxf_d(i) )  + &
                   dzf_d(k)   * ( ekm_d(i,j,k-1)*dxf_d(i-1) + ekm_d(i-1,j,k-1)*dxf_d(i) ) )*dxhi_d(i) * dzhiq_d(k)
          usgs = -emom * ( (um_d(i,j,k)-um_d(i,j,k-1)) *dzhi_d(k) &
                          +(wm_d(i,j,k)-wm_d(i-1,j,k)) *dxhi_d(i))
          ! ekm to the vw corner
          emom = ( dzf_d(k-1) * ( ekm_d(i,j,k)   + ekm_d(i,j-1,k) )  + &
                   dzf_d(k)   * ( ekm_d(i,j,k-1) + ekm_d(i,j-1,k-1) ) ) * dzhiq_d(k)
          vsgs = -emom * ( (vm_d(i,j,k)-vm_d(i,j,k-1)) *dzhi_d(k) &
                          +(wm_d(i,j,k)-wm_d(i,j-1,k)) *dyi_l)
          if (k <= ke) then
            wsgs = -2. * ekm_d(i,j,k) * (wm_d(i,j,k+1)-wm_d(i,j,k)) * dzfi_d(k)
          else
            wsgs = 0.
          end if

          ut_d(i,j,k)    = ( ut_d(i,j,k)*a    + um_d(i,j,k)*b )*c
          vt_d(i,j,k)    = ( vt_d(i,j,k)*a    + vm_d(i,j,k)*b )*c
          wt_d(i,j,k)    = ( wt_d(i,j,k)*a    + wm_d(i,j,k)*b )*c
          pt_d(i,j,k)    = ( pt_d(i,j,k)*a    + pres0_d(i,j,k)*b )*c
          utik_d(i,j,k)  = ( utik_d(i,j,k)*a  + uik*b )*c
          wtik_d(i,j,k)  = ( wtik_d(i,j,k)*a  + wik*b )*c
          uwtik_d(i,j,k) = ( uwtik_d(i,j,k)*a + (wik*uik)*b )*c
          vtjk_d(i,j,k)  = ( vtjk_d(i,j,k)*a  + vjk*b )*c
          wtjk_d(i,j,k)  = ( wtjk_d(i,j,k)*a  + wjk*b )*c
          vwtjk_d(i,j,k) = ( vwtjk_d(i,j,k)*a + (vjk*wjk)*b )*c
          utij_d(i,j,k)  = ( utij_d(i,j,k)*a  + uij*b )*c
          vtij_d(i,j,k)  = ( vtij_d(i,j,k)*a  + vij*b )*c
          uvtij_d(i,j,k) = ( uvtij_d(i,j,k)*a + (uij*vij)*b )*c
          utc_d(i,j,k)   = ( utc_d(i,j,k)*a   + uc*b )*c
          vtc_d(i,j,k)   = ( vtc_d(i,j,k)*a   + vc*b )*c
          wtc_d(i,j,k)   = ( wtc_d(i,j,k)*a   + wc*b )*c
          uutc_d(i,j,k)  = ( uutc_d(i,j,k)*a  + (uc*uc)*b )*c
          vvtc_d(i,j,k)  = ( vvtc_d(i,j,k)*a  + (vc*vc)*b )*c
          wwtc_d(i,j,k)  = ( wwtc_d(i,j,k)*a  + (wc*wc)*b )*c
          usgst_d(i,j,k) = ( usgst_d(i,j,k)*a + usgs*b )*c
          vsgst_d(i,j,k) = ( vsgst_d(i,j,k)*a + vsgs*b )*c
          wsgst_d(i,j,k) = ( wsgst_d(i,j,k)*a + wsgs*b )*c
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine sample_vel

  !> Temperature: stats_interpolate_and_sgs_temp, stats_calculate_air_temperature
  !! and stats_compute_tavg_temp.
  subroutine sample_temp(a, b, c)
    implicit none
    real, intent(in) :: a, b, c
    integer :: i, j, k
    real :: thli, thlj, thlk, thlsgs, tempnow, rlvocp_l

    rlvocp_l = rlvocp
    !$acc parallel loop collapse(3) default(present) private(thli, thlj, thlk, thlsgs, tempnow)
    do k = kb, ke+kh
      do j = jb, je
        do i = ib, ie
          thli = 0.5*dxhi_d(i)*(thlm_d(i,j,k)*dxf_d(i-1) + thlm_d(i-1,j,k)*dxf_d(i))
          thlj = 0.5*(thlm_d(i,j,k) + thlm_d(i,j-1,k))
          thlk = 0.5*dzhi_d(k)*(thlm_d(i,j,k)*dzf_d(k-1) + thlm_d(i,j,k-1)*dzf_d(k))
          thlsgs = -0.5 * (dzf_d(k-1)*ekh_d(i,j,k) + dzf_d(k)*ekh_d(i,j,k-1)) &
                        * (thlm_d(i,j,k)-thlm_d(i,j,k-1)) * dzh2i_d(k)
          tempnow = thlm_d(i,j,k)*exnf_d(k) + rlvocp_l*ql0_d(i,j,k)

          thlt_d(i,j,k)    = ( thlt_d(i,j,k)*a    + thlm_d(i,j,k)*b )*c
          tempt_d(i,j,k)   = ( tempt_d(i,j,k)*a   + tempnow*b )*c
          thlti_d(i,j,k)   = ( thlti_d(i,j,k)*a   + thli*b )*c
          thltj_d(i,j,k)   = ( thltj_d(i,j,k)*a   + thlj*b )*c
          thltk_d(i,j,k)   = ( thltk_d(i,j,k)*a   + thlk*b )*c
          uthlti_d(i,j,k)  = ( uthlti_d(i,j,k)*a  + (um_d(i,j,k)*thli)*b )*c
          vthltj_d(i,j,k)  = ( vthltj_d(i,j,k)*a  + (vm_d(i,j,k)*thlj)*b )*c
          wthltk_d(i,j,k)  = ( wthltk_d(i,j,k)*a  + (wm_d(i,j,k)*thlk)*b )*c
          thlthlt_d(i,j,k) = ( thlthlt_d(i,j,k)*a + (thlm_d(i,j,k)*thlm_d(i,j,k))*b )*c
          thlsgst_d(i,j,k) = ( thlsgst_d(i,j,k)*a + thlsgs*b )*c
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine sample_temp

  !> Moisture: stats_interpolate_and_sgs_moist and stats_compute_tavg_moist.
  subroutine sample_moist(a, b, c)
    implicit none
    real, intent(in) :: a, b, c
    integer :: i, j, k
    real :: qtk, qtsgs

    !$acc parallel loop collapse(3) default(present) private(qtk, qtsgs)
    do k = kb, ke+kh
      do j = jb, je
        do i = ib, ie
          qtk = 0.5*dzhi_d(k)*(qtm_d(i,j,k)*dzf_d(k-1) + qtm_d(i,j,k-1)*dzf_d(k))
          qtsgs = -0.5 * (dzf_d(k-1)*ekh_d(i,j,k) + dzf_d(k)*ekh_d(i,j,k-1)) &
                       * (qtm_d(i,j,k)-qtm_d(i,j,k-1)) * dzh2i_d(k)

          qtt_d(i,j,k)    = ( qtt_d(i,j,k)*a    + qtm_d(i,j,k)*b )*c
          qlt_d(i,j,k)    = ( qlt_d(i,j,k)*a    + ql0_d(i,j,k)*b )*c
          qttk_d(i,j,k)   = ( qttk_d(i,j,k)*a   + qtk*b )*c
          wqttk_d(i,j,k)  = ( wqttk_d(i,j,k)*a  + (wm_d(i,j,k)*qtk)*b )*c
          qtqtt_d(i,j,k)  = ( qtqtt_d(i,j,k)*a  + (qtm_d(i,j,k)*qtm_d(i,j,k))*b )*c
          qtsgst_d(i,j,k) = ( qtsgst_d(i,j,k)*a + qtsgs*b )*c
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine sample_moist

  !> Relative humidity: stats_calculate_relative_humidity (with the air
  !! temperature it takes) and stats_compute_tavg_relative_humidity.
  subroutine sample_rh(a, b, c)
    implicit none
    real, intent(in) :: a, b, c
    integer :: i, j, k
    real :: tempnow, epsilon, qv, vapor_pressure, saturation_vapor_pressure, rhnow
    real :: rlvocp_l, es0_l, at_l, bt_l, tmelt_l

    rlvocp_l = rlvocp ; es0_l = es0 ; at_l = at ; bt_l = bt ; tmelt_l = tmelt
    epsilon = rd/rv
    !$acc parallel loop collapse(3) default(present) &
    !$acc   private(tempnow, qv, vapor_pressure, saturation_vapor_pressure, rhnow)
    do k = kb, ke+kh
      do j = jb, je
        do i = ib, ie
          tempnow = thlm_d(i,j,k)*exnf_d(k) + rlvocp_l*ql0_d(i,j,k)
          qv = qtm_d(i,j,k) - ql0_d(i,j,k)
          vapor_pressure = qv*presf_d(k)/(epsilon + (1.0-epsilon)*qv)
          saturation_vapor_pressure = es0_l*exp(at_l*(tempnow-tmelt_l)/(tempnow-bt_l))
          rhnow = 100.0*vapor_pressure/saturation_vapor_pressure
          rht_d(i,j,k) = ( rht_d(i,j,k)*a + rhnow*b )*c
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine sample_rh

  !> One scalar: stats_interpolate_and_sgs_scalar and stats_compute_tavg_scalar.
  subroutine sample_scalar(n, a, b, c)
    implicit none
    integer, intent(in) :: n
    real, intent(in) :: a, b, c
    integer :: i, j, k
    real :: svi, svj, svk, svsgs

    !$acc parallel loop collapse(3) default(present) private(svi, svj, svk, svsgs)
    do k = kb, ke+kh
      do j = jb, je
        do i = ib, ie
          svi = 0.5*dxhi_d(i)*(svm_d(i,j,k,n)*dxf_d(i-1) + svm_d(i-1,j,k,n)*dxf_d(i))
          svj = 0.5*(svm_d(i,j,k,n) + svm_d(i,j-1,k,n))
          svk = 0.5*dzhi_d(k)*(svm_d(i,j,k,n)*dzf_d(k-1) + svm_d(i,j,k-1,n)*dzf_d(k))
          svsgs = -0.5 * (dzf_d(k-1)*ekh_d(i,j,k) + dzf_d(k)*ekh_d(i,j,k-1)) &
                       * (svm_d(i,j,k,n)-svm_d(i,j,k-1,n)) * dzh2i_d(k)

          svt_d(i,j,k,n)    = ( svt_d(i,j,k,n)*a    + svm_d(i,j,k,n)*b )*c
          svti_d(i,j,k,n)   = ( svti_d(i,j,k,n)*a   + svi*b )*c
          svtj_d(i,j,k,n)   = ( svtj_d(i,j,k,n)*a   + svj*b )*c
          svtk_d(i,j,k,n)   = ( svtk_d(i,j,k,n)*a   + svk*b )*c
          usvti_d(i,j,k,n)  = ( usvti_d(i,j,k,n)*a  + (um_d(i,j,k)*svi)*b )*c
          vsvtj_d(i,j,k,n)  = ( vsvtj_d(i,j,k,n)*a  + (vm_d(i,j,k)*svj)*b )*c
          wsvtk_d(i,j,k,n)  = ( wsvtk_d(i,j,k,n)*a  + (wm_d(i,j,k)*svk)*b )*c
          svsvt_d(i,j,k,n)  = ( svsvt_d(i,j,k,n)*a  + (svm_d(i,j,k,n)*svm_d(i,j,k,n))*b )*c
          svsgst_d(i,j,k,n) = ( svsgst_d(i,j,k,n)*a + svsgs*b )*c
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine sample_scalar

  !> Photostationary-state defect: stats_compute_tavg_PSS. As on the host the
  !! field is cleared before each sample, so only fluid cells with non-zero NO2
  !! carry a value and every other cell contributes 0 to the time average.
  subroutine sample_pss(a, b, c)
    implicit none
    real, intent(in) :: a, b, c
    integer :: i, j, k
    real :: k1_l, jno2_l

    k1_l = k1 ; jno2_l = JNO2
    !$acc parallel loop collapse(3) default(present)
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          if ((ABS(svm_d(i,j,k,2)) .gt. 1.e-40) .and. (IIc_d(i,j,k)==1)) then
            PSS_d(i,j,k) = ( ( (k1_l*(svm_d(i,j,k,1)/30.)*(svm_d(i,j,k,3)/48.))/(jno2_l*(svm_d(i,j,k,2)/46.)) ) - 1 ) * 100
          else
            PSS_d(i,j,k) = 0.
          end if
        end do
      end do
    end do
    !$acc end parallel loop
    !$acc parallel loop collapse(3) default(present)
    do k = kb, ke+kh
      do j = jb, je
        do i = ib, ie
          PSSt_d(i,j,k) = ( PSSt_d(i,j,k)*a + PSS_d(i,j,k)*b )*c
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine sample_pss

  !> Pedestrian wind: stats_compute_tavg_pedestrian_wind, the horizontal speed
  !! from the cell-centred velocities at the bracketing levels where the
  !! bracket is fluid, zero elsewhere, then its running mean.
  subroutine sample_ws(a, b, c)
    implicit none
    real, intent(in) :: a, b, c
    integer :: h

    do h = 1, nwh
      if (.not. ws_avail(h)) cycle
      call ws_tavg(h, ws_klo(h), ws_khi(h), ws_wgt(h), a, b, c)
    end do
    if (ws10_avail) call ws10_tavg(ws10_klo, ws10_khi, ws10_wgt, a, b, c)
  end subroutine sample_ws

  subroutine ws_tavg(h, klo, khi, weight, a, b, c)
    implicit none
    integer, intent(in) :: h, klo, khi
    real, intent(in) :: weight, a, b, c
    integer :: i, j
    real :: uheight, vheight, speed

    !$acc parallel loop collapse(2) default(present) private(uheight, vheight, speed)
    do j = jb, je
      do i = ib, ie
        speed = 0.
        if (ws_valid_d(i,j,h) == 1) then
          if (klo == khi) then
            uheight = 0.5*(um_d(i+1,j,klo) + um_d(i,j,klo))
            vheight = 0.5*(vm_d(i,j+1,klo) + vm_d(i,j,klo))
          else
            uheight = (1.-weight)*(0.5*(um_d(i+1,j,klo) + um_d(i,j,klo))) + weight*(0.5*(um_d(i+1,j,khi) + um_d(i,j,khi)))
            vheight = (1.-weight)*(0.5*(vm_d(i,j+1,klo) + vm_d(i,j,klo))) + weight*(0.5*(vm_d(i,j+1,khi) + vm_d(i,j,khi)))
          end if
          speed = sqrt(uheight*uheight + vheight*vheight)
        end if
        ws_localt_d(i,j,h) = ( ws_localt_d(i,j,h)*a + speed*b )*c
      end do
    end do
    !$acc end parallel loop
  end subroutine ws_tavg

  subroutine ws10_tavg(klo, khi, weight, a, b, c)
    implicit none
    integer, intent(in) :: klo, khi
    real, intent(in) :: weight, a, b, c
    integer :: i, j
    real :: uheight, vheight, speed

    !$acc parallel loop collapse(2) default(present) private(uheight, vheight, speed)
    do j = jb, je
      do i = ib, ie
        speed = 0.
        if (ws10_valid_d(i,j) == 1) then
          if (klo == khi) then
            uheight = 0.5*(um_d(i+1,j,klo) + um_d(i,j,klo))
            vheight = 0.5*(vm_d(i,j+1,klo) + vm_d(i,j,klo))
          else
            uheight = (1.-weight)*(0.5*(um_d(i+1,j,klo) + um_d(i,j,klo))) + weight*(0.5*(um_d(i+1,j,khi) + um_d(i,j,khi)))
            vheight = (1.-weight)*(0.5*(vm_d(i,j+1,klo) + vm_d(i,j,klo))) + weight*(0.5*(vm_d(i,j+1,khi) + vm_d(i,j,khi)))
          end if
          speed = sqrt(uheight*uheight + vheight*vheight)
        end if
        ws_10t_d(i,j) = ( ws_10t_d(i,j)*a + speed*b )*c
      end do
    end do
    !$acc end parallel loop
  end subroutine ws10_tavg

  ! ---- the dump: device accumulators into the host arrays, one copy each ----

  subroutine stats_device_download_vel(ut, vt, wt, pt, utik, wtik, uwtik, vtjk, wtjk, vwtjk, &
                                       utij, vtij, uvtij, utc, vtc, wtc, uutc, vvtc, wwtc, usgst, vsgst, wsgst)
    implicit none
    real, intent(out), dimension(ib:ie,jb:je,kb:ke+kh) :: ut, vt, wt, pt, utik, wtik, uwtik, vtjk, wtjk, vwtjk, &
                                                        utij, vtij, uvtij, utc, vtc, wtc, uutc, vvtc, wwtc, usgst, vsgst, wsgst
    ut = ut_d ; vt = vt_d ; wt = wt_d ; pt = pt_d
    utik = utik_d ; wtik = wtik_d ; uwtik = uwtik_d
    vtjk = vtjk_d ; wtjk = wtjk_d ; vwtjk = vwtjk_d
    utij = utij_d ; vtij = vtij_d ; uvtij = uvtij_d
    utc = utc_d ; vtc = vtc_d ; wtc = wtc_d
    uutc = uutc_d ; vvtc = vvtc_d ; wwtc = wwtc_d
    usgst = usgst_d ; vsgst = vsgst_d ; wsgst = wsgst_d
  end subroutine stats_device_download_vel

  subroutine stats_device_download_temp(thlt, tempt, thlti, thltj, thltk, uthlti, vthltj, wthltk, thlthlt, thlsgst)
    implicit none
    real, intent(out), dimension(ib:ie,jb:je,kb:ke+kh) :: thlt, tempt, thlti, thltj, thltk, uthlti, vthltj, wthltk, thlthlt, thlsgst
    thlt = thlt_d ; tempt = tempt_d ; thlti = thlti_d ; thltj = thltj_d ; thltk = thltk_d
    uthlti = uthlti_d ; vthltj = vthltj_d ; wthltk = wthltk_d ; thlthlt = thlthlt_d ; thlsgst = thlsgst_d
  end subroutine stats_device_download_temp

  subroutine stats_device_download_moist(qtt, qlt, qttk, wqttk, qtqtt, qtsgst)
    implicit none
    real, intent(out), dimension(ib:ie,jb:je,kb:ke+kh) :: qtt, qlt, qttk, wqttk, qtqtt, qtsgst
    qtt = qtt_d ; qlt = qlt_d ; qttk = qttk_d ; wqttk = wqttk_d ; qtqtt = qtqtt_d ; qtsgst = qtsgst_d
  end subroutine stats_device_download_moist

  subroutine stats_device_download_rh(rht)
    implicit none
    real, intent(out) :: rht(ib:ie,jb:je,kb:ke+kh)
    rht = rht_d
  end subroutine stats_device_download_rh

  subroutine stats_device_download_scalar(svt, svti, svtj, svtk, usvti, vsvtj, wsvtk, svsvt, svsgst)
    implicit none
    real, intent(out), dimension(ib:ie,jb:je,kb:ke+kh,nsvd) :: svt, svti, svtj, svtk, usvti, vsvtj, wsvtk, svsvt, svsgst
    svt = svt_d ; svti = svti_d ; svtj = svtj_d ; svtk = svtk_d
    usvti = usvti_d ; vsvtj = vsvtj_d ; wsvtk = wsvtk_d ; svsvt = svsvt_d ; svsgst = svsgst_d
  end subroutine stats_device_download_scalar

  subroutine stats_device_download_pss(PSSt)
    implicit none
    real, intent(out) :: PSSt(ib:ie,jb:je,kb:ke+kh)
    PSSt = PSSt_d
  end subroutine stats_device_download_pss

  subroutine stats_device_download_ws(ws_localt, ws_10t)
    implicit none
    real, intent(out) :: ws_localt(ib:ie,jb:je,nwh), ws_10t(ib:ie,jb:je)
    ws_localt = ws_localt_d ; ws_10t = ws_10t_d
  end subroutine stats_device_download_ws

#else
  implicit none
#endif
end module stats_device
