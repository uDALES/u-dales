!> Exact 3-D TKE and MKE budgets (see docs/udales-tkestats.md).
!! Samples are the stage-3 input fields; fluctuations are about the per-point
!! window mean. Every product is formed on the face where both factors live and
!! only then averaged to the cell centre.
module tkestats
  use decomp_2d,    only : alloc_z
  use tkestats_ops, only : halo_xy
  implicit none
  private
  public :: tkestats_init, tkestats_start_sample, tkestats_capture, tkestats_sample_sgs, &
            tkestats_main, tkestats_exit
  public :: TKE_ADV, TKE_SPBC, TKE_SGS, TKE_WBOT, TKE_COR, TKE_BUOY, TKE_LST, TKE_NUDGE, &
            TKE_WIBM, TKE_MCOR, TKE_IBMN, TKE_HPUMP, TKE_VEG, TKE_DAMP, TKE_PRES, TKE_PURIF, &
            TKE_TOTAL

  integer, parameter :: TKE_ADV = 1, TKE_SPBC = 2, TKE_SGS = 3, TKE_WBOT = 4, TKE_COR = 5, &
                        TKE_BUOY = 6, TKE_LST = 7, TKE_NUDGE = 8, TKE_WIBM = 9, TKE_MCOR = 10, &
                        TKE_IBMN = 11, TKE_HPUMP = 12, TKE_VEG = 13, TKE_DAMP = 14, &
                        TKE_PRES = 15, TKE_PURIF = 16, TKE_TOTAL = 17
  integer, parameter :: NTERM = 17
  character(len=8), parameter :: tname(NTERM) = [character(len=8) :: &
       'adv', 'spbc', 'sgs', 'wbot', 'cor', 'buoy', 'lst', 'nudge', 'wibm', 'mcor', &
       'ibmn', 'hpump', 'veg', 'damp', 'pres', 'purif', 'closure']
  character(len=48), parameter :: tlong(NTERM) = [character(len=48) :: &
       'advection (total)', 'shifted periodic BCs', 'SGS diffusion (total)', &
       'bottom wall function', 'Coriolis', 'buoyancy and uniform forcing', &
       'large-scale tendencies', 'nudging', 'IBM wall function', &
       'mass-flow and free-stream corrections', 'IBM normal forcing', 'heat pump', &
       'vegetation drag', 'gravity-wave damping', 'pressure', 'purifiers', &
       'closure check: total stage-3 tendency']

  type term_acc
    logical :: active = .false.
    real, allocatable :: c(:,:,:)            !< <sum_i face-avg(u_i*T_i)> at centres
    real, allocatable :: tu(:,:,:), tv(:,:,:), tw(:,:,:)   !< <T_i> on faces
  end type term_acc
  type(term_acc) :: acc(NTERM)

  logical :: lsampling = .false.
  integer :: nsamp = 0
  real    :: tsamplep = 0., tstatsdumpp = 0.

  ! window sums (halo-inclusive box ib-1:ie+1, jb-1:je+1, kb-1:ke+1)
  real, allocatable :: su(:,:,:), sv(:,:,:), sw(:,:,:)
  real, allocatable :: suu(:,:,:), svv(:,:,:), sww(:,:,:)
  ! neighbour-product sums: direction 1,2,3 = x,y,z (same-component); 4 edge pairings (see tkestats_ops)
  real, allocatable :: puu(:,:,:,:), pvv(:,:,:,:), pww(:,:,:,:)
  real, allocatable :: puv(:,:,:,:), puw(:,:,:,:), pvw(:,:,:,:)
  ! snapshot of u0,v0,w0 taken when the sample starts (purifiers/heat pump overwrite u0 mid-step)
  real, allocatable :: us0(:,:,:), vs0(:,:,:), ws0(:,:,:)
  ! work: previous tendencies (up shape) and alloc_z scratch
  real, allocatable :: wprev_u(:,:,:), wprev_v(:,:,:), wprev_w(:,:,:)
  real, allocatable :: wu(:,:,:), wv(:,:,:), ww(:,:,:), wc(:,:,:)
  real, allocatable :: gu(:,:,:), gv(:,:,:), gw(:,:,:)   ! up-shape scratch for pres0_tend
  ! SGS window sums: <tau> (6 fields) and <F> (3 face fluxes); wt** hold tau during sampling/dump
  real, allocatable :: st11(:,:,:), st22(:,:,:), st33(:,:,:), st12(:,:,:), st13(:,:,:), st23(:,:,:)
  real, allocatable :: sfx(:,:,:), sfy(:,:,:), sfz(:,:,:)
  real, allocatable :: wt11(:,:,:), wt22(:,:,:), wt33(:,:,:), wt12(:,:,:), wt13(:,:,:), wt23(:,:,:)

  ! output
  integer :: ncid = 0, nrec = 0, nvar = 0
  integer, parameter :: MAXVAR = 80
  character(len=80) :: vars(MAXVAR, 4)
  character(len=80) :: filename
  ! plane-averaged (fluid only) profiles: tke_xyt.<expnr>.nc, written by rank 0
  integer :: ncidxyt = 0, nrecxyt = 0
  character(len=80) :: varsxy(MAXVAR, 4)
  character(len=80) :: filenamexyt
  real, allocatable :: zero3(:,:,:)     !< zero pressure for the MKE advection call

contains

  subroutine tkestats_init
    use modglobal, only : ltkedump, ltkeclosure, tstatsgap, ds, lcoriol, lprofforc, lnudge, lnudgevel, lfan_hp, libm, &
                          luoutflowr, lvoutflowr, luvolflowr, lvvolflowr, ifixuinf, &
                          lheatpump, ltempeq, ltrees, igrw_damp, lpurif, tsample, &
                          ib, ie, ih, jb, je, jh, kb, ke, kh, BCxm, BCym, BCxm_periodic, BCym_periodic
    use modmpi,    only : myid, abort_all_ranks
    use modibm,    only : lbottom
    integer :: n
    if (.not. ltkedump) return
    if (tstatsgap > 0.) then
      ! every rank evaluates the same condition, so the barrier in abort_all_ranks is safe
      if (myid == 0) write(0,*) 'ERROR: ltkedump does not support tstatsgap > 0 (tkestats v1)'
      call abort_all_ranks(1)
    end if
    if (myid == 0 .and. (BCxm /= BCxm_periodic .or. BCym /= BCym_periodic)) &
      write(0,*) 'WARNING: ltkedump with non-periodic x/y boundaries: the budgets of the ', &
                 'outermost cells are approximate (halos are not wrapped; inflow-face ', &
                 'overwrites bypass up); see docs/udales-tkestats.md'
    acc(:)%active = .true.
    acc(TKE_SPBC)%active  = (ds > 0.)
    ! bottom writes up/vp only inside `if (lbottom)` (modibm.f90)
    acc(TKE_WBOT)%active  = lbottom
    ! coriolis writes up under lcoriol, and under its elseif (lprofforc) branch
    acc(TKE_COR)%active   = lcoriol .or. lprofforc
    ! nudge returns unless lnudge; it writes up/vp only under lnudgevel
    acc(TKE_NUDGE)%active = lnudge .and. lnudgevel
    acc(TKE_WIBM)%active  = libm
    acc(TKE_IBMN)%active  = libm
    ! masscorr writes up/vp under luoutflowr/luvolflowr (u) and lvoutflowr/lvvolflowr (v)
    acc(TKE_MCOR)%active  = luoutflowr .or. lvoutflowr .or. luvolflowr .or. lvvolflowr .or. (ifixuinf > 0)
    ! heatpump writes wp (fan face) only when lfan_hp; thlp is not captured
    acc(TKE_HPUMP)%active = lheatpump .and. ltempeq .and. lfan_hp
    acc(TKE_VEG)%active   = ltrees
    acc(TKE_DAMP)%active  = (igrw_damp /= 0)
    acc(TKE_PURIF)%active = lpurif
    acc(TKE_TOTAL)%active = ltkeclosure
    do n = 1, NTERM
      if (.not. acc(n)%active) cycle
      call alloc_z(acc(n)%c);  acc(n)%c  = 0.
      call alloc_z(acc(n)%tu); acc(n)%tu = 0.
      call alloc_z(acc(n)%tv); acc(n)%tv = 0.
      call alloc_z(acc(n)%tw); acc(n)%tw = 0.
    end do
    call alloc_z(su);  su = 0.;  call alloc_z(sv);  sv = 0.;  call alloc_z(sw);  sw = 0.
    call alloc_z(suu); suu = 0.; call alloc_z(svv); svv = 0.; call alloc_z(sww); sww = 0.
    allocate(puu(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,3))
    allocate(pvv, pww, mold=puu)
    allocate(puv(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,4))
    allocate(puw, pvw, mold=puv)
    puu = 0.; pvv = 0.; pww = 0.; puv = 0.; puw = 0.; pvw = 0.
    call alloc_z(us0); call alloc_z(vs0); call alloc_z(ws0)
    us0 = 0.; vs0 = 0.; ws0 = 0.
    call alloc_z(zero3); zero3 = 0.
    call alloc_z(wu); call alloc_z(wv); call alloc_z(ww); call alloc_z(wc)
    wu = 0.; wv = 0.; ww = 0.; wc = 0.
    allocate(wprev_u(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh))
    allocate(wprev_v, wprev_w, gu, gv, gw, mold=wprev_u)
    wprev_u = 0.; wprev_v = 0.; wprev_w = 0.; gu = 0.; gv = 0.; gw = 0.
    call alloc_z(st11); call alloc_z(st22); call alloc_z(st33)
    call alloc_z(st12); call alloc_z(st13); call alloc_z(st23)
    call alloc_z(sfx); call alloc_z(sfy); call alloc_z(sfz)
    call alloc_z(wt11); call alloc_z(wt22); call alloc_z(wt33)
    call alloc_z(wt12); call alloc_z(wt13); call alloc_z(wt23)
    st11 = 0.; st22 = 0.; st33 = 0.; st12 = 0.; st13 = 0.; st23 = 0.
    sfx = 0.; sfy = 0.; sfz = 0.
    wt11 = 0.; wt22 = 0.; wt33 = 0.; wt12 = 0.; wt13 = 0.; wt23 = 0.
    tsamplep = tsample            ! first eligible stage-3 step samples
    call tkestats_define_output
  end subroutine tkestats_init

  !> Called right after tstep_update. Decides whether this stage-3 is sampled and,
  !! if so, accumulates means and products of the stage-3 input fields.
  subroutine tkestats_start_sample
    use modglobal, only : ltkedump, rk3step, timee, tstatstart, tsample
    use modfields, only : up, vp, wp, u0, v0, w0
    lsampling = .false.
    if (.not. ltkedump) return
    if (rk3step /= 3 .or. timee < tstatstart) return
    if (tsamplep < tsample) return
    lsampling = .true.
    wprev_u = up; wprev_v = vp; wprev_w = wp
    us0 = u0; vs0 = v0; ws0 = w0
    call sample_fields
  end subroutine tkestats_start_sample

  subroutine sample_fields
    use modglobal, only : ib, ie, jb, je, kb, ke
    use tkestats_ops, only : raw_products
    integer :: i, j, k
    do k = kb-1, ke+1
      do j = jb-1, je+1
        do i = ib-1, ie+1
          su(i,j,k)  = su(i,j,k)  + us0(i,j,k)
          sv(i,j,k)  = sv(i,j,k)  + vs0(i,j,k)
          sw(i,j,k)  = sw(i,j,k)  + ws0(i,j,k)
          suu(i,j,k) = suu(i,j,k) + us0(i,j,k)*us0(i,j,k)
          svv(i,j,k) = svv(i,j,k) + vs0(i,j,k)*vs0(i,j,k)
          sww(i,j,k) = sww(i,j,k) + ws0(i,j,k)*ws0(i,j,k)
        end do
      end do
    end do
    call raw_products(us0, vs0, ws0, puu, pvv, pww, puv, puw, pvw)
  end subroutine sample_fields

  !> Delta = up - up_prev is the tendency added by the process that just ran.
  !! On TKE_ADV the pres0 gradient is moved to TKE_PRES; TKE_TOTAL uses up itself.
  subroutine tkestats_capture(term)
    use mpi
    use modglobal, only : ib, ie, jb, je, kb, ke, kh
    use modfields, only : up, vp, wp, pres0
    use tkestats_ops, only : pres0_tend
    integer, intent(in) :: term
    integer :: ierr
    if (.not. lsampling) return
    if (term == TKE_TOTAL) then
      if (.not. acc(TKE_TOTAL)%active) return
      call load_delta(up, vp, wp, .false.)
      call accumulate(TKE_TOTAL)
      return
    end if
    if (.not. acc(term)%active) then
      ! guard only: the interior change is enough, no halo exchange needed
      if (maxval(abs(up(ib:ie,jb:je,kb:ke) - wprev_u(ib:ie,jb:je,kb:ke))) &
          + maxval(abs(vp(ib:ie,jb:je,kb:ke) - wprev_v(ib:ie,jb:je,kb:ke))) &
          + maxval(abs(wp(ib:ie,jb:je,kb:ke+kh) - wprev_w(ib:ie,jb:je,kb:ke+kh))) > 0.) then
        write(0,*) 'ERROR: tkestats term ', trim(tname(term)), &
                   ' is marked inactive but changed up/vp/wp; fix the activity table in tkestats_init'
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)   ! not abort_all_ranks: it barriers, and only this rank is here
      end if
    else if (term == TKE_ADV) then
      call load_delta(up, vp, wp, .true.)
      ! advec?_2nd also add -grad(pres0): move it to TKE_PRES.
      call pres0_tend(pres0, gu, gv, gw)
      wu(:,:,kb:ke+kh) = wu(:,:,kb:ke+kh) - gu
      wv(:,:,kb:ke+kh) = wv(:,:,kb:ke+kh) - gv
      ww(:,:,kb:ke+kh) = ww(:,:,kb:ke+kh) - gw
      call halo_xy(wu); call halo_xy(wv)        ! gu/gv have zero halos: refill
      call accumulate(TKE_ADV)
      wu = 0.; wv = 0.; ww = 0.
      wu(:,:,kb:ke+kh) = gu; wv(:,:,kb:ke+kh) = gv; ww(:,:,kb:ke+kh) = gw
      call halo_xy(wu); call halo_xy(wv)
      call accumulate(TKE_PRES)
    else
      call load_delta(up, vp, wp, .true.)
      call accumulate(term)
    end if
    wprev_u = up; wprev_v = vp; wprev_w = wp
  end subroutine tkestats_capture

  !> wu,wv,ww (alloc_z) := up - prev (or up itself), zero outside kb:ke+kh, x/y halos exchanged.
  subroutine load_delta(tu, tv, tw, ldiff)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    real, intent(in) :: tu(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh), tv(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh), &
                        tw(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
    logical, intent(in) :: ldiff
    wu = 0.; wv = 0.; ww = 0.
    if (ldiff) then
      wu(:,:,kb:ke+kh) = tu - wprev_u; wv(:,:,kb:ke+kh) = tv - wprev_v; ww(:,:,kb:ke+kh) = tw - wprev_w
    else
      wu(:,:,kb:ke+kh) = tu; wv(:,:,kb:ke+kh) = tv; ww(:,:,kb:ke+kh) = tw
    end if
    ! halo values of up/vp are not tendencies: rebuild them from the neighbours
    wu(ib-ih:ib-1,:,:) = 0.; wu(ie+1:ie+ih,:,:) = 0.; wu(:,jb-jh:jb-1,:) = 0.; wu(:,je+1:je+jh,:) = 0.
    wv(ib-ih:ib-1,:,:) = 0.; wv(ie+1:ie+ih,:,:) = 0.; wv(:,jb-jh:jb-1,:) = 0.; wv(:,je+1:je+jh,:) = 0.
    ww(ib-ih:ib-1,:,:) = 0.; ww(ie+1:ie+ih,:,:) = 0.; ww(:,jb-jh:jb-1,:) = 0.; ww(:,je+1:je+jh,:) = 0.
    call halo_xy(wu); call halo_xy(wv)
  end subroutine load_delta

  !> <u.T> on faces -> centre (product on the face first), and <T> on faces.
  subroutine accumulate(term)
    use tkestats_ops, only : face_dot_centre
    integer, intent(in) :: term
    call face_dot_centre(us0, wu, vs0, wv, ws0, ww, wc)
    acc(term)%c  = acc(term)%c  + wc
    acc(term)%tu = acc(term)%tu + wu
    acc(term)%tv = acc(term)%tv + wv
    acc(term)%tw = acc(term)%tw + ww
  end subroutine accumulate

  !> Right after the subgrid capture: ekm is the stage-3 value from closure. The sampled
  !! velocities are the snapshot us0/vs0/ws0 (u0/w0 may be overwritten mid-step).
  subroutine tkestats_sample_sgs
    use modglobal,  only : lles, numol
    use modsubgrid, only : sgs_stress
    use modsubgriddata, only : ekm
    use tkestats_ops, only : sgs_flux
    if (.not. lsampling) return
    if (lles) then
      call sgs_stress(us0, vs0, ws0, ekm, wt11, wt22, wt33, wt12, wt13, wt23)
    else
      wc = numol
      call sgs_stress(us0, vs0, ws0, wc, wt11, wt22, wt33, wt12, wt13, wt23)
    end if
    st11 = st11 + wt11; st22 = st22 + wt22; st33 = st33 + wt33
    st12 = st12 + wt12; st13 = st13 + wt13; st23 = st23 + wt23
    call sgs_flux(us0, vs0, ws0, wt11, wt22, wt33, wt12, wt13, wt23, wu, wv, ww)
    sfx = sfx + wu; sfy = sfy + wv; sfz = sfz + ww
  end subroutine tkestats_sample_sgs

  !> Called where stats_main is (after the step). Advances the clock; dumps.
  subroutine tkestats_main
    use modglobal, only : ltkedump, rk3step, timee, tstatstart, dt, tstatsdump
    if (.not. ltkedump) return
    if (rk3step /= 3 .or. timee < tstatstart) return
    if (lsampling) then
      nsamp = nsamp + 1
      tsamplep = dt
    else
      tsamplep = tsamplep + dt
    end if
    lsampling = .false.
    tstatsdumpp = tstatsdumpp + dt
    if (tstatsdumpp >= tstatsdump .and. nsamp > 0) then
      call tkestats_dump
      call reset_window
      tstatsdumpp = 0.
    end if
  end subroutine tkestats_main

  subroutine reset_window
    integer :: n
    nsamp = 0
    su = 0.; sv = 0.; sw = 0.; suu = 0.; svv = 0.; sww = 0.
    do n = 1, NTERM
      if (.not. acc(n)%active) cycle
      acc(n)%c = 0.; acc(n)%tu = 0.; acc(n)%tv = 0.; acc(n)%tw = 0.
    end do
    puu = 0.; pvv = 0.; pww = 0.; puv = 0.; puw = 0.; pvw = 0.
    st11 = 0.; st22 = 0.; st33 = 0.; st12 = 0.; st13 = 0.; st23 = 0.
    sfx = 0.; sfy = 0.; sfz = 0.
  end subroutine reset_window

  subroutine tkestats_dump
    use modglobal, only : ltkeclosure
    use modglobal, only : kb, ke, kh
    use modsubgrid, only : sgs_div
    use modadvection, only : advecu_2nd, advecv_2nd, advecw_2nd
    use tkestats_ops, only : face_dot_centre, face_to_centre, pair_u, pair_v, pair_w, sgs_flux, div_centre
    real, allocatable :: fbx(:,:,:), fby(:,:,:), fbz(:,:,:), t_sgs(:,:,:), t_sgstr(:,:,:), t_sgsds(:,:,:)
    real, allocatable :: fu_m(:,:,:), fv_m(:,:,:), fw_m(:,:,:), fu_p(:,:,:), fv_p(:,:,:), fw_p(:,:,:)
    real, allocatable :: wu_s(:,:,:), wv_s(:,:,:), ww_s(:,:,:), t_madv(:,:,:), t_prod(:,:,:), t_ttr(:,:,:)
    real, allocatable :: ub(:,:,:), vb(:,:,:), wb(:,:,:), tk(:,:,:), mk(:,:,:), tsum(:,:,:), msum(:,:,:)
    real, allocatable :: tclos(:,:,:), mclos(:,:,:)
    real, allocatable :: mk_adv(:,:,:), mk_sgs(:,:,:), m_madv(:,:,:), m_rsw(:,:,:), m_exch(:,:,:), &
                         m_rstr(:,:,:), m_sgstr(:,:,:), m_sgsds(:,:,:)
    real :: rn
    integer :: n
    rn = 1./real(nsamp)
    call alloc_z(ub); call alloc_z(vb); call alloc_z(wb)
    call alloc_z(tk); call alloc_z(mk); call alloc_z(tsum); call alloc_z(msum)
    call alloc_z(tclos); tclos = 0.; call alloc_z(mclos); mclos = 0.
    call alloc_z(fu_m); call alloc_z(fv_m); call alloc_z(fw_m)
    call alloc_z(fu_p); call alloc_z(fv_p); call alloc_z(fw_p)
    call alloc_z(wu_s); call alloc_z(wv_s); call alloc_z(ww_s)
    call alloc_z(t_madv); call alloc_z(t_prod); call alloc_z(t_ttr)
    call alloc_z(fbx); call alloc_z(fby); call alloc_z(fbz)
    call alloc_z(t_sgs); call alloc_z(t_sgstr); call alloc_z(t_sgsds)
    call alloc_z(mk_adv); call alloc_z(mk_sgs); call alloc_z(m_madv); call alloc_z(m_rsw)
    call alloc_z(m_exch); call alloc_z(m_rstr); call alloc_z(m_sgstr); call alloc_z(m_sgsds)
    ub = su*rn; vb = sv*rn; wb = sw*rn
    ! tke = 1/2 sum_i face-avg(<u_i'^2>), mke = 1/2 sum_i face-avg(ub_i^2)
    wu_s = suu*rn - ub*ub; wv_s = svv*rn - vb*vb; ww_s = sww*rn - wb*wb
    call face_to_centre(wu_s, wv_s, ww_s, tk); tk = 0.5*tk
    call face_dot_centre(ub, ub, vb, vb, wb, wb, mk); mk = 0.5*mk
    call begin_record
    call put_var('tke', tk); call put_var('mke', mk)
    tsum = 0.; msum = 0.
    do n = 1, NTERM
      if (.not. acc(n)%active) cycle
      call process_term(n, ub, vb, wb, rn, tk, mk)      ! tk,mk reused as outputs
      if (n == TKE_TOTAL) then
        call put_var('tke_closure', tk); call put_var('mke_closure', mk)
        tclos = tk; mclos = mk
        cycle
      end if
      call put_var('tke_'//trim(tname(n)), tk); call put_var('mke_'//trim(tname(n)), mk)
      if (n == TKE_ADV) mk_adv = mk
      if (n == TKE_SGS) mk_sgs = mk
      if (n == TKE_SGS) then
        t_sgs = tk
        ! F-bar from ub and <tau>
        wt11 = st11*rn; wt22 = st22*rn; wt33 = st33*rn; wt12 = st12*rn; wt13 = st13*rn; wt23 = st23*rn
        call sgs_flux(ub, vb, wb, wt11, wt22, wt33, wt12, wt13, wt23, fbx, fby, fbz)
        ! turbulent flux <F> - F-bar
        wu = sfx*rn - fbx; wv = sfy*rn - fby; ww = sfz*rn - fbz
        call halo_xy(wu); call halo_xy(wv)
        call div_centre(wu, wv, ww, t_sgstr)
        t_sgsds = t_sgs - t_sgstr
        call put_var('tke_sgstr', t_sgstr); call put_var('tke_sgsds', t_sgsds)
        ! independent check: sgs_div(<tau>) == captured <T_SGS> face by face
        if (ltkeclosure) then
          gu = 0.; gv = 0.; gw = 0.
          call sgs_div(wt11, wt22, wt33, wt12, wt13, wt23, gu, gv, gw)
          wu = 0.; wu(:,:,kb:ke+kh) = gu
          call report_check('sgs_resample', wu, acc(TKE_SGS)%tu*rn)
          wu = 0.; wu(:,:,kb:ke+kh) = gv
          call report_check('sgs_resample_v', wu, acc(TKE_SGS)%tv*rn)
          wu = 0.; wu(:,:,kb:ke+kh) = gw
          call report_check('sgs_resample_w', wu, acc(TKE_SGS)%tw*rn)
        end if
        tsum = tsum + t_sgstr + t_sgsds
      else if (n == TKE_ADV) then
        ! pair-form split of the total advection tk (tk_adv): mean advection + production + transport
        call covariances(ub, vb, wb, rn)    ! overwrites puu..pvw by covariances; reset_window follows
        call pair_u(ub, vb, wb, wu_s, puu, puv, puw, fu_m, fu_p)
        call pair_v(ub, vb, wb, wv_s, pvv, puv, pvw, fv_m, fv_p)
        call pair_w(ub, vb, wb, ww_s, pww, puw, pvw, fw_m, fw_p)
        call halo_xy(fu_m); call halo_xy(fv_m)
        call halo_xy(fu_p); call halo_xy(fv_p)
        call face_to_centre(fu_m, fv_m, fw_m, t_madv)
        call face_to_centre(fu_p, fv_p, fw_p, t_prod)
        t_ttr = tk - t_madv - t_prod
        call put_var('tke_madv', t_madv); call put_var('tke_prod', t_prod); call put_var('tke_ttr', t_ttr)
        tsum = tsum + t_madv + t_prod + t_ttr
      else
        tsum = tsum + tk
      end if
      if (n /= TKE_ADV .and. n /= TKE_SGS) msum = msum + mk   ! those two enter below, split
    end do
    ! MKE advection split. mke_madv = sum_i face-avg(ub_i * (-A_i(ub;ub))), pressure excluded
    ! (zero3). advec?_2nd write the up-shaped tendency: use gu/gv/gw, then copy to alloc_z faces.
    gu = 0.; gv = 0.; gw = 0.
    call advecu_2nd(ub, gu, ub, vb, wb, zero3)
    call advecv_2nd(vb, gv, ub, vb, wb, zero3)
    call advecw_2nd(wb, gw, ub, vb, wb, zero3)
    fu_m = 0.; fv_m = 0.; fw_m = 0.
    fu_m(:,:,kb:ke+kh) = gu; fv_m(:,:,kb:ke+kh) = gv; fw_m(:,:,kb:ke+kh) = gw
    call halo_xy(fu_m); call halo_xy(fv_m)
    call face_dot_centre(ub, fu_m, vb, fv_m, wb, fw_m, m_madv)
    m_rsw  = mk_adv - m_madv           ! mean-flow work of the Reynolds stresses
    m_exch = -t_prod                   ! exchange with TKE
    m_rstr = m_rsw - m_exch            ! Reynolds-stress transport (remainder)
    call put_var('mke_madv', m_madv); call put_var('mke_rsw', m_rsw); call put_var('mke_exch', m_exch)
    call put_var('mke_rstr', m_rstr)
    ! MKE SGS: transport = div(ub.F-bar); ub.div<tau> is formed on the faces, then averaged
    call halo_xy(fbx); call halo_xy(fby)
    call div_centre(fbx, fby, fbz, m_sgstr)
    gu = 0.; gv = 0.; gw = 0.
    call sgs_div(wt11, wt22, wt33, wt12, wt13, wt23, gu, gv, gw)
    wu = 0.; wv = 0.; ww = 0.
    wu(:,:,kb:ke+kh) = gu; wv(:,:,kb:ke+kh) = gv; ww(:,:,kb:ke+kh) = gw
    call halo_xy(wu); call halo_xy(wv)
    call face_dot_centre(ub, wu, vb, wv, wb, ww, m_sgsds)
    m_sgsds = m_sgsds - m_sgstr
    call put_var('mke_sgstr', m_sgstr); call put_var('mke_sgsds', m_sgsds)
    if (ltkeclosure) call report_check('mke_sgs_split', m_sgstr + m_sgsds, mk_sgs)
    msum = msum + m_madv + m_exch + m_rstr + m_sgstr + m_sgsds
    call put_var('tke_sum', tsum); call put_var('mke_sum', msum)
    if (ltkeclosure) then
      call report_check('tke_closure', tsum, tclos)
      call report_check('mke_closure', msum, mclos)
    end if
    deallocate(ub, vb, wb, tk, mk, tsum, msum, tclos, mclos)
    deallocate(mk_adv, mk_sgs, m_madv, m_rsw, m_exch, m_rstr, m_sgstr, m_sgsds)
    deallocate(fbx, fby, fbz, t_sgs, t_sgstr, t_sgsds)
    deallocate(fu_m, fv_m, fw_m, fu_p, fv_p, fw_p, wu_s, wv_s, ww_s, t_madv, t_prod, t_ttr)
  end subroutine tkestats_dump

  ! covariances turns the window sums (<ab>) into covariances in place (<ab> - <a><b>):
  ! it overwrites them, so it must be followed by reset_window before the next window.
  subroutine covariances(ub, vb, wb, rn)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    real, intent(in), dimension(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh) :: ub, vb, wb
    real, intent(in) :: rn
    integer :: i, j, k
    do k = kb-1, ke+1
      do j = jb-1, je+1
        do i = ib-1, ie+1
          if (i <= ie) then
            puu(i,j,k,1) = puu(i,j,k,1)*rn - ub(i,j,k)*ub(i+1,j,k)
            pvv(i,j,k,1) = pvv(i,j,k,1)*rn - vb(i,j,k)*vb(i+1,j,k)
            pww(i,j,k,1) = pww(i,j,k,1)*rn - wb(i,j,k)*wb(i+1,j,k)
          end if
          if (j <= je) then
            puu(i,j,k,2) = puu(i,j,k,2)*rn - ub(i,j,k)*ub(i,j+1,k)
            pvv(i,j,k,2) = pvv(i,j,k,2)*rn - vb(i,j,k)*vb(i,j+1,k)
            pww(i,j,k,2) = pww(i,j,k,2)*rn - wb(i,j,k)*wb(i,j+1,k)
          end if
          if (k <= ke) then
            puu(i,j,k,3) = puu(i,j,k,3)*rn - ub(i,j,k)*ub(i,j,k+1)
            pvv(i,j,k,3) = pvv(i,j,k,3)*rn - vb(i,j,k)*vb(i,j,k+1)
            pww(i,j,k,3) = pww(i,j,k,3)*rn - wb(i,j,k)*wb(i,j,k+1)
          end if
          if (i >= ib .and. j >= jb) then
            puv(i,j,k,1) = puv(i,j,k,1)*rn - ub(i,j,k)  *vb(i,j,k)
            puv(i,j,k,2) = puv(i,j,k,2)*rn - ub(i,j,k)  *vb(i-1,j,k)
            puv(i,j,k,3) = puv(i,j,k,3)*rn - ub(i,j-1,k)*vb(i,j,k)
            puv(i,j,k,4) = puv(i,j,k,4)*rn - ub(i,j-1,k)*vb(i-1,j,k)
          end if
          if (i >= ib .and. k >= kb) then
            puw(i,j,k,1) = puw(i,j,k,1)*rn - ub(i,j,k)  *wb(i,j,k)
            puw(i,j,k,2) = puw(i,j,k,2)*rn - ub(i,j,k)  *wb(i-1,j,k)
            puw(i,j,k,3) = puw(i,j,k,3)*rn - ub(i,j,k-1)*wb(i,j,k)
            puw(i,j,k,4) = puw(i,j,k,4)*rn - ub(i,j,k-1)*wb(i-1,j,k)
          end if
          if (j >= jb .and. k >= kb) then
            pvw(i,j,k,1) = pvw(i,j,k,1)*rn - vb(i,j,k)  *wb(i,j,k)
            pvw(i,j,k,2) = pvw(i,j,k,2)*rn - vb(i,j,k)  *wb(i,j-1,k)
            pvw(i,j,k,3) = pvw(i,j,k,3)*rn - vb(i,j,k-1)*wb(i,j,k)
            pvw(i,j,k,4) = pvw(i,j,k,4)*rn - vb(i,j,k-1)*wb(i,j-1,k)
          end if
        end do
      end do
    end do
  end subroutine covariances

  !> Rank 0 prints "TKECHECK <label> <max|a-b| / max|b|>" over interior fluid cells.
  !! Used by the integration tests: NetCDF output is single precision.
  subroutine report_check(label, a, b)
    use mpi
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    use modfields, only : IIc
    use modmpi,    only : myid, comm3d, mpierr, MY_REAL
    character(*), intent(in) :: label
    real, intent(in), dimension(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh) :: a, b
    real :: v(2)
    v(1) = maxval(abs(a(ib:ie,jb:je,kb:ke) - b(ib:ie,jb:je,kb:ke)), mask=IIc(ib:ie,jb:je,kb:ke) == 1)
    v(2) = maxval(abs(b(ib:ie,jb:je,kb:ke)), mask=IIc(ib:ie,jb:je,kb:ke) == 1)
    v = max(v, 0.)          ! maxval over an empty mask is -huge
    call MPI_ALLREDUCE(MPI_IN_PLACE, v, 2, MY_REAL, MPI_MAX, comm3d, mpierr)
    if (myid == 0) write(*,'(A,1X,A,1X,ES12.4)') 'TKECHECK', trim(label), v(1)/max(v(2), tiny(1.))
  end subroutine report_check

  !> tke_p = <u.T>/N - sum_i face-avg(ub_i <T_i>);  mke_p = sum_i face-avg(ub_i <T_i>).
  subroutine process_term(n, ub, vb, wb, rn, tk, mk)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    use tkestats_ops, only : face_dot_centre
    integer, intent(in) :: n
    real, intent(in), dimension(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh) :: ub, vb, wb
    real, intent(in) :: rn
    real, intent(inout), dimension(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh) :: tk, mk
    wu = acc(n)%tu*rn; wv = acc(n)%tv*rn; ww = acc(n)%tw*rn
    call halo_xy(wu); call halo_xy(wv)
    call face_dot_centre(ub, wu, vb, wv, wb, ww, mk)
    tk = acc(n)%c*rn - mk
  end subroutine process_term

  subroutine tkestats_define_output
    use modglobal, only : cexpnr, ie, ib, jtot, ke, kb
    use modmpi,    only : cmyidx, myidy, myid
    use modstat_nc, only : ncinfo, open_nc, define_nc, writestat_dims_nc
    integer :: n
    character(80) :: tvar(1,4)
    nvar = 0
    call add_var('tke', 'turbulent kinetic energy', 'm^2/s^2')
    call add_var('mke', 'mean kinetic energy', 'm^2/s^2')
    do n = 1, NTERM
      if (.not. acc(n)%active) cycle
      if (n == TKE_TOTAL) then
        call add_var('tke_closure', 'TKE closure check: <u''.(total tendency)>', 'm^2/s^3')
        call add_var('mke_closure', 'MKE closure check', 'm^2/s^3')
      else
        call add_var('tke_'//trim(tname(n)), 'TKE budget: '//trim(tlong(n)), 'm^2/s^3')
        call add_var('mke_'//trim(tname(n)), 'MKE budget: '//trim(tlong(n)), 'm^2/s^3')
      end if
    end do
    call add_var('tke_madv', 'TKE budget: advection of TKE by the mean flow', 'm^2/s^3')
    call add_var('tke_prod', 'TKE budget: shear production', 'm^2/s^3')
    call add_var('tke_ttr',  'TKE budget: turbulent transport (remainder)', 'm^2/s^3')
    call add_var('tke_sgstr', 'TKE budget: SGS flux transport', 'm^2/s^3')
    call add_var('tke_sgsds', 'TKE budget: SGS dissipation', 'm^2/s^3')
    call add_var('mke_madv', 'MKE budget: advection of MKE by the mean flow', 'm^2/s^3')
    call add_var('mke_rsw',  'MKE budget: work of the Reynolds stresses (exchange + transport)', 'm^2/s^3')
    call add_var('mke_exch', 'MKE budget: exchange with TKE (-production)', 'm^2/s^3')
    call add_var('mke_rstr', 'MKE budget: Reynolds-stress transport (remainder)', 'm^2/s^3')
    call add_var('mke_sgstr', 'MKE budget: SGS flux transport', 'm^2/s^3')
    call add_var('mke_sgsds', 'MKE budget: SGS dissipation (mean-flow part)', 'm^2/s^3')
    call add_var('tke_sum', 'TKE budget: sum of all terms', 'm^2/s^3')
    call add_var('mke_sum', 'MKE budget: sum of all terms', 'm^2/s^3')
    filename = 'tke_t.xxx.xxx.nc'
    filename(7:9)   = cmyidx
    filename(11:13) = cexpnr
    nrec = 0
    if (myidy == 0) then
      call open_nc(filename, ncid, nrec, n1=ie-ib+1, n2=jtot, n3=ke-kb+1)
      if (nrec == 0) then
        call ncinfo(tvar(1,:), 'time', 'Time', 's', 'time')
        call define_nc(ncid, 1, tvar)
        call writestat_dims_nc(ncid)
      end if
      call define_nc(ncid, nvar, vars(1:nvar,:))
    end if
    filenamexyt = 'tke_xyt.xxx.nc'
    filenamexyt(9:11) = cexpnr
    nrecxyt = 0
    if (myid == 0) then
      call open_nc(filenamexyt, ncidxyt, nrecxyt, n3=ke-kb+1)
      if (nrecxyt == 0) then
        call ncinfo(tvar(1,:), 'time', 'Time', 's', 'time')
        call define_nc(ncidxyt, 1, tvar)
        call writestat_dims_nc(ncidxyt)
      end if
      call define_nc(ncidxyt, nvar, varsxy(1:nvar,:))
    end if
  end subroutine tkestats_define_output

  subroutine add_var(name, longname, units)
    use modstat_nc, only : ncinfo
    use modmpi,     only : myid, abort_all_ranks
    character(*), intent(in) :: name, longname, units
    nvar = nvar + 1
    if (nvar > MAXVAR) then     ! all ranks define the same variables: collective abort is safe
      if (myid == 0) write(0,*) 'ERROR: tkestats: increase MAXVAR'
      call abort_all_ranks(1)
    end if
    call ncinfo(vars(nvar,:), name, longname, units, 'tttt')
    call ncinfo(varsxy(nvar,:), name, longname, units, 'tt')
  end subroutine add_var

  subroutine begin_record
    use modglobal, only : timee
    use modmpi,    only : myidy, myid
    use modstat_nc, only : writestat_nc
    if (myidy == 0) call writestat_nc(ncid, 'time', timee, nrec, .true.)
    if (myid == 0) call writestat_nc(ncidxyt, 'time', timee, nrecxyt, .true.)
  end subroutine begin_record

  !> Solid cells (IIc = 0) get the fill value, as in stats_t.
  subroutine put_var(name, f)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    use modfields, only : IIc, IIcs
    use modmpi,    only : myid, spatial_avg
    use modstat_nc, only : writeoffset, writestat_nc, nc_fillvalue
    character(*), intent(in) :: name
    real, intent(in) :: f(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh)   ! explicit shape: keeps the alloc_z indices
    real, allocatable :: g(:,:,:), prof(:)
    ! fluid-only plane average, the same call as out_stats (stats_compute_xytavg_vel)
    allocate(prof(kb:ke+kh))
    call spatial_avg(prof, f(ib:ie,jb:je,kb:ke+kh), kb, ke, IIc(ib:ie,jb:je,kb:ke+kh), IIcs(kb:ke+kh), .true.)
    if (myid == 0) call writestat_nc(ncidxyt, name, prof(kb:ke), nrecxyt, ke-kb+1)
    deallocate(prof)
    allocate(g(ib:ie,jb:je,kb:ke))
    g = f(ib:ie,jb:je,kb:ke)
    where (IIc(ib:ie,jb:je,kb:ke) == 0) g = real(nc_fillvalue)
    call writeoffset(ncid, name, g, nrec, ie-ib+1, je-jb+1, ke-kb+1)
    deallocate(g)
  end subroutine put_var

  subroutine tkestats_exit
    use modglobal, only : ltkedump
    use modmpi,    only : myidy, myid
    use modstat_nc, only : exitstat_nc
    integer :: n
    if (.not. ltkedump) return
    if (myidy == 0) call exitstat_nc(ncid)
    if (myid == 0) call exitstat_nc(ncidxyt)
    do n = 1, NTERM
      if (allocated(acc(n)%c)) deallocate(acc(n)%c, acc(n)%tu, acc(n)%tv, acc(n)%tw)
    end do
    deallocate(puu, pvv, pww, puv, puw, pvw, us0, vs0, ws0)
    deallocate(st11, st22, st33, st12, st13, st23, sfx, sfy, sfz)
    deallocate(wt11, wt22, wt33, wt12, wt13, wt23)
    deallocate(zero3, su, sv, sw, suu, svv, sww, wu, wv, ww, wc, wprev_u, wprev_v, wprev_w, gu, gv, gw)
  end subroutine tkestats_exit

end module tkestats
