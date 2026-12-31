!> Parametrised longwave radiation, ported from DALES dev 075ac4e
!> src/modradiation.f90 (radiation, radpar longwave branch). Case-specific
!> terms (DYCOMS free troposphere) are case hooks, see modcases.
module modradiation
  use mpi   ! explicit MPI interfaces: gfortran rejects MPI_BCAST calls of different types in one file otherwise
  use modraddata, only : irad_none, irad_par, iradiation, timerad, rad_longw, rad_shortw, rad_ls, &
                         rad_absorber, rad_absorber_sv, rka, dlwtop, dlwbot, thlprad, lwd, lwu
  implicit none
  private
  public :: initradiation, radiation, exitradiation

  real :: tnextrad = 0.   !< time of the next radiation update [s]

contains

  subroutine initradiation
    use modglobal, only : ifnamopt, fname_options, ib, ie, jb, je, kb, ke
    use modmpi,    only : myid, comm3d, mpierr, my_real, mpi_logical, mpi_integer, mpi_character
    implicit none
    integer :: ierr
    character(160) :: msg
    namelist/NAMRADIATION/ iradiation, timerad, rad_longw, rad_shortw, rad_ls, &
         rad_absorber, rad_absorber_sv, rka, dlwtop, dlwbot

    if (myid == 0) then
      open(ifnamopt, file=fname_options, status='old', iostat=ierr)
      read (ifnamopt, NAMRADIATION, iostat=ierr)
      if (ierr > 0) then
        write(msg, '(a,i0)') 'Problem in namoptions NAMRADIATION, iostat = ', ierr
      end if
      close(ifnamopt)
    end if
    call MPI_BCAST(ierr, 1, MPI_INTEGER, 0, comm3d, mpierr)   ! all ranks abort together
    if (ierr > 0) call fail(msg)
    call MPI_BCAST(iradiation,  1, MPI_INTEGER, 0, comm3d, mpierr)
    call MPI_BCAST(timerad,     1, MY_REAL,     0, comm3d, mpierr)
    call MPI_BCAST(rad_longw,   1, MPI_LOGICAL, 0, comm3d, mpierr)
    call MPI_BCAST(rad_shortw,  1, MPI_LOGICAL, 0, comm3d, mpierr)
    call MPI_BCAST(rad_ls,      1, MPI_LOGICAL, 0, comm3d, mpierr)
    call MPI_BCAST(rad_absorber, len(rad_absorber), MPI_CHARACTER, 0, comm3d, mpierr)
    call MPI_BCAST(rad_absorber_sv, 1, MPI_INTEGER, 0, comm3d, mpierr)
    call MPI_BCAST(rka,         1, MY_REAL,     0, comm3d, mpierr)
    call MPI_BCAST(dlwtop,      1, MY_REAL,     0, comm3d, mpierr)
    call MPI_BCAST(dlwbot,      1, MY_REAL,     0, comm3d, mpierr)

    rad_absorber = adjustl(rad_absorber)

    if (iradiation == irad_none) then
      if (myid == 0 .and. (rka /= 0. .or. dlwtop /= 0. .or. dlwbot /= 0. .or. rad_absorber_sv /= 0 &
                           .or. trim(rad_absorber) /= 'ql')) &
        write(0, '(a)') 'WARNING: &NAMRADIATION settings ignored: iradiation = 0'
      return
    end if
    ! allocated only when the scheme is on: with iradiation = 0 nothing reads these arrays
    ! (radiation and bldiag are guarded by iradiation; exitradiation tests allocated)
    allocate(thlprad(ib:ie,jb:je,kb:ke)); thlprad = 0.
    allocate(lwd(ib:ie,jb:je,kb:ke+1));   lwd = 0.
    allocate(lwu(ib:ie,jb:je,kb:ke+1));   lwu = 0.
    call check_radiation_options
  end subroutine initradiation

  !> Configuration checks for iradiation /= 0 (all ranks; rank 0 reports).
  subroutine check_radiation_options
    use modglobal, only : nsv, lmoist, ltempeq
    use modmpi,    only : myid
    implicit none
    character(160) :: msg

    if (iradiation /= irad_par) then
      write(msg, '(a,i0)') 'iradiation must be 0 (none) or 2 (parametrised); got ', iradiation
      call fail(msg)
    end if
    if (rad_shortw) call fail('rad_shortw is not supported in uDALES')
    if (.not. ltempeq) call fail('iradiation = 2 requires ltempeq = .true.')
    if (timerad < 0.) then
      write(msg, '(a,es12.4)') '&NAMRADIATION timerad must be >= 0; got ', timerad
      call fail(msg)
    end if
    if (dlwtop < 0. .or. dlwbot < 0.) then
      write(msg, '(a,2es12.4)') '&NAMRADIATION dlwtop and dlwbot must be >= 0; got ', dlwtop, dlwbot
      call fail(msg)
    end if
    if (rka <= 0. .or. (dlwtop <= 0. .and. dlwbot <= 0.)) then
      write(msg, '(a,3es12.4)') '&NAMRADIATION: iradiation = 2 requires rka > 0 and dlwtop > 0 or dlwbot > 0'// &
                                ' (no defaults); got rka, dlwtop, dlwbot =', rka, dlwtop, dlwbot
      call fail(msg)
    end if
    select case (trim(rad_absorber))
    case ('ql')
      if (.not. lmoist) call fail("rad_absorber = 'ql' (liquid water) requires lmoist = .true.")
      if (rad_absorber_sv /= 0) call fail("rad_absorber_sv is set but rad_absorber = 'ql'; set rad_absorber = 'sv'")
    case ('sv')
      if (rad_absorber_sv < 1 .or. rad_absorber_sv > nsv) then
        write(msg, '(a,i0)') "rad_absorber = 'sv' requires 1 <= rad_absorber_sv <= nsv; got ", rad_absorber_sv
        call fail(msg)
      end if
    case default
      call fail("rad_absorber must be 'ql' or 'sv'; got '" // trim(rad_absorber) // "'")
    end select
    if (rad_ls .and. myid == 0) then
      write(0, *) 'WARNING: rad_ls ignored; the thlpcar column of lscale.inp is always applied in forces'
    end if
  end subroutine check_radiation_options

  !> Abort on all ranks with one message from rank 0.
  subroutine fail(msg)
    use modmpi, only : myid, abort_all_ranks
    implicit none
    character(*), intent(in) :: msg
    if (myid == 0) write(0, '(2a)') 'ERROR: ', trim(msg)
    call abort_all_ranks(1)
  end subroutine fail

  !> Recompute thlprad at the first RK substep when due (generic radpar, then the
  !> case hooks); add it to thlp every substep.
  subroutine radiation
    use modglobal, only : ib, ie, jb, je, kb, ke, timee, rk3step
    use modfields, only : thlp
    use modcases,  only : call_hooks_radiation
#if defined(_GPU)
    use modcases,  only : has_radiation_hooks
    use modcuda,   only : pull_qt0, pullRadiationHost, pushRadiationDevice
#endif
    implicit none
    if (iradiation == irad_none) return
    ! timee accumulates dt, so it can fall an ulp short of a grid time k timerad: both the test
    ! and the grid index allow a relative tolerance (1e-6 of timerad; 0 for timerad = 0, every step)
    if (rk3step == 1 .and. timee >= tnextrad - 1.e-6 * timerad) then
      ! the next update on the timerad grid (multiples of timerad) after timee: a warm start
      ! (tnextrad = 0) updates at its first step, thlprad not being in the restart files, and then
      ! rejoins the grid of the run it continues instead of updating at every step until tnextrad
      ! has caught up with timee
      if (timerad > 0.) tnextrad = timerad * (1. + floor(timee / timerad + 1.e-6))
#if defined(_GPU)
      call zero_thlprad_device
      if (rad_longw) call radpar_device
      ! The case hooks are host code: they read host fields (dycoms_rf01: qt0 and the
      ! static IIc) and add to the host thlprad. So, on the steps a hook is registered,
      ! the fields it reads come down, the hooks run, and the sum goes back up. Nothing
      ! crosses when no hook is registered.
      if (has_radiation_hooks()) then
        call pull_qt0
        call pullRadiationHost
        call call_hooks_radiation
        call pushRadiationDevice
      end if
#else
      thlprad = 0.
      if (rad_longw) call radpar
      call call_hooks_radiation
#endif
    end if
#if defined(_GPU)
    call add_thlprad_device
#else
    thlp(ib:ie,jb:je,kb:ke) = thlp(ib:ie,jb:je,kb:ke) + thlprad
#endif
  end subroutine radiation

  !> DALES dev 075ac4e modradiation.f90:radpar, longwave branch.
  subroutine radpar
    use modglobal, only : ib, ie, jb, je, kb, ke, cp, dzf
    use modfields, only : ql0, sv0, rhof, exnf, IIc
    implicit none
    real :: lwpt(kb:ke+1), lwpb(kb:ke+1), absorber(kb:ke)
    integer :: i, j, k

    do j = jb, je
      do i = ib, ie
        if (trim(rad_absorber) == 'sv') then
          absorber = sv0(i,j,kb:ke,rad_absorber_sv) * IIc(i,j,kb:ke)
        else
          absorber = ql0(i,j,kb:ke) * IIc(i,j,kb:ke)
        end if
        lwpt(ke+1) = 0.
        do k = ke, kb, -1
          lwpt(k) = lwpt(k+1) + rhof(k) * absorber(k) * dzf(k)
        end do
        lwpb(kb) = 0.
        ! DALES writes rhof(k)*absorber(k-1)*dzf(k-1); rhof(k-1) is the consistent
        ! density of the cell whose path is added (deliberate, tiny difference).
        do k = kb + 1, ke + 1
          lwpb(k) = lwpb(k-1) + rhof(k-1) * absorber(k-1) * dzf(k-1)
        end do
        do k = kb, ke + 1
          lwd(i,j,k) = dlwtop * exp(-rka * lwpt(k))
          lwu(i,j,k) = dlwbot * exp(-rka * lwpb(k))
        end do
        do k = kb, ke
          thlprad(i,j,k) = - ((lwd(i,j,k+1) + lwu(i,j,k+1)) - (lwd(i,j,k) + lwu(i,j,k))) &
                           / (rhof(k) * cp * exnf(k) * dzf(k))
        end do

        thlprad(i,j,kb:ke) = thlprad(i,j,kb:ke) * IIc(i,j,kb:ke)
      end do
    end do
  end subroutine radpar

#if defined(_GPU)
  !> thlprad_d = 0, before the update.
  subroutine zero_thlprad_device
    use modglobal, only : ib, ie, jb, je, kb, ke
    use modcuda,   only : thlprad_d
    implicit none
    integer :: i, j, k
    !$acc parallel loop collapse(3) default(present)
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          thlprad_d(i,j,k) = 0.
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine zero_thlprad_device

  !> thlp_d = thlp_d + thlprad_d over the interior, every substep (host: radiation).
  subroutine add_thlprad_device
    use modglobal, only : ib, ie, jb, je, kb, ke
    use modcuda,   only : thlp_d, thlprad_d
    implicit none
    integer :: i, j, k
    !$acc parallel loop collapse(3) default(present)
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          thlp_d(i,j,k) = thlp_d(i,j,k) + thlprad_d(i,j,k)
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine add_thlprad_device

  !> Device counterpart of radpar. The absorber field is handed over with its
  !> bounds so that one kernel serves ql0_d (scalar halo ih) and a component of
  !> sv0_d (halo ihc); the other is never referenced, which matters because a
  !> run without scalars has no sv0_d at all.
  subroutine radpar_device
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, ihc, jhc, khc
    use modcuda,   only : ql0_d, sv0_d
    implicit none
    if (trim(rad_absorber) == 'sv') then
      call radpar_columns_device(sv0_d(:,:,:,rad_absorber_sv), ib-ihc, ie+ihc, jb-jhc, je+jhc, kb-khc, ke+khc)
    else
      call radpar_columns_device(ql0_d, ib-ih, ie+ih, jb-jh, je+jh, kb-kh, ke+kh)
    end if
  end subroutine radpar_device

  !> One column per thread, the host radpar per column in the same order: the
  !> liquid-water (or scalar) paths from the top and from the bottom as running
  !> sums, the two flux terms, then the tendency, masked by IIc as the host.
  subroutine radpar_columns_device(absorber, ilo, ihi, jlo, jhi, klo, khi)
    use modglobal, only : ib, ie, jb, je, kb, ke, cp
    use modcuda,   only : IIc_d, rhof_d, exnf_d, dzf_d, thlprad_d, lwd_d, lwu_d
    implicit none
    integer, intent(in) :: ilo, ihi, jlo, jhi, klo, khi
    real, device, intent(in) :: absorber(ilo:ihi, jlo:jhi, klo:khi)
    integer :: i, j, k
    real :: lwp, absk, cp_l, rka_l, dlwtop_l, dlwbot_l

    cp_l     = cp
    rka_l    = rka
    dlwtop_l = dlwtop
    dlwbot_l = dlwbot

    !$acc parallel loop collapse(2) default(present) private(k, lwp, absk) &
    !$acc   firstprivate(cp_l, rka_l, dlwtop_l, dlwbot_l)
    do j = jb, je
      do i = ib, ie
        ! lwpt(ke+1) = 0, then downward: lwpt(k) = lwpt(k+1) + rhof(k) absorber(k) dzf(k)
        lwp = 0.
        lwd_d(i,j,ke+1) = dlwtop_l * exp(-rka_l * lwp)
        do k = ke, kb, -1
          absk = absorber(i,j,k) * IIc_d(i,j,k)
          lwp  = lwp + rhof_d(k) * absk * dzf_d(k)
          lwd_d(i,j,k) = dlwtop_l * exp(-rka_l * lwp)
        end do
        ! lwpb(kb) = 0, then upward: lwpb(k) = lwpb(k-1) + rhof(k-1) absorber(k-1) dzf(k-1)
        lwp = 0.
        lwu_d(i,j,kb) = dlwbot_l * exp(-rka_l * lwp)
        do k = kb + 1, ke + 1
          absk = absorber(i,j,k-1) * IIc_d(i,j,k-1)
          lwp  = lwp + rhof_d(k-1) * absk * dzf_d(k-1)
          lwu_d(i,j,k) = dlwbot_l * exp(-rka_l * lwp)
        end do
        do k = kb, ke
          thlprad_d(i,j,k) = - ((lwd_d(i,j,k+1) + lwu_d(i,j,k+1)) - (lwd_d(i,j,k) + lwu_d(i,j,k))) &
                             / (rhof_d(k) * cp_l * exnf_d(k) * dzf_d(k))
          thlprad_d(i,j,k) = thlprad_d(i,j,k) * IIc_d(i,j,k)
        end do
      end do
    end do
    !$acc end parallel loop
  end subroutine radpar_columns_device
#endif

  subroutine exitradiation
    implicit none
    if (allocated(thlprad)) deallocate(thlprad, lwd, lwu)
  end subroutine exitradiation

end module modradiation
