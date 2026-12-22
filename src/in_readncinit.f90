!> \file in_readncinit.f90
!!  Initial profiles, scalar profiles and large-scale forcing from udales.nc.inp (issue #437)

!>
!! uDALES: Urbanized Dutch Atmospheric Large-Eddy Simulation
!>
!! Replaces the text reads of prof.inp, scalar.inp and lscale.inp:
!!
!!   /init     zt, thl, qt, u, v, tke (zt)   <- prof.inp ; sv(nsv, zt)  <- scalar.inp
!!   udales_forcing.nc.inp /largescale  ug vg pgx pgy wfls dqtdxls dqtdyls dqtdtls thlpcar (time_largescale, zt)  <- lscale.inp
!!             (optional: an absent group or variable means zero)
!!
!! All routines run on rank 0 only; the caller broadcasts.  They take plain arrays of
!! length ktot (the callers pass the section kb:ke), so this module does not depend on
!! modglobal: modglobal reads zf through it.
!!
!!  \author uDALES contributors
!
!  This file is part of uDALES.
!
! uDALES is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! uDALES is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
module readncinit
  use netcdf
  use ncinputschema
  use readncinputs
  implicit none
  private

  public :: read_zf, read_profiles, read_scalar_profiles, read_forcing

contains

  !> Cell-centre heights zt of /init (the first column of prof.inp).
  subroutine read_zf(zf)
    real, intent(out) :: zf(:)
    integer :: ncid, grp
    character(len=256) :: fname
    call open_init(ncid, grp, fname)
    call nc_read(grp, VAR_UDALES_INIT_ZT, fname, zf, DIM_ZT)
    call nc_close_input(ncid, fname)
  end subroutine read_zf

  !> Columns 1-6 of prof.inp.  height = zt.  The values are as stored; the caller clips e12.
  subroutine read_profiles(thl, qt, u, v, tke, height)
    real, intent(out) :: thl(:), qt(:), u(:), v(:), tke(:), height(:)
    integer :: ncid, grp
    character(len=256) :: fname
    call open_init(ncid, grp, fname)
    call nc_read(grp, VAR_UDALES_INIT_ZT,  fname, height, DIM_ZT)
    call nc_read(grp, VAR_UDALES_INIT_THL, fname, thl,    DIM_ZT)
    call nc_read(grp, VAR_UDALES_INIT_QT,  fname, qt,     DIM_ZT)
    call nc_read(grp, VAR_UDALES_INIT_U,   fname, u,      DIM_ZT)
    call nc_read(grp, VAR_UDALES_INIT_V,   fname, v,      DIM_ZT)
    call nc_read(grp, VAR_UDALES_INIT_TKE, fname, tke,    DIM_ZT)
    call nc_close_input(ncid, fname)
  end subroutine read_profiles

  !> scalar.inp: sv(nsv, zt) of /init into svprof(zt, nsv) (the Fortran file shape).
  subroutine read_scalar_profiles(svprof)
    real, intent(out) :: svprof(:,:)
    integer :: ncid, grp
    character(len=256) :: fname
    call open_init(ncid, grp, fname)
    call nc_read_r2(grp, VAR_UDALES_INIT_SV, fname, svprof, DIMS_UDALES_INIT_SV)
    call nc_close_input(ncid, fname)
  end subroutine read_scalar_profiles

  !> lscale.inp: group /largescale of udales_forcing.nc.inp, optional; the variables are
  !! (time_largescale, zt) with time_largescale = 1 (constant), read at time index 1.  Every array
  !! is set to zero first; an absent variable stays zero.
  subroutine read_forcing(ug, vg, pgx, pgy, wfls, dqtdxls, dqtdyls, dqtdtls, thlpcar)
    real, intent(out) :: ug(:), vg(:), pgx(:), pgy(:), wfls(:), dqtdxls(:), dqtdyls(:), &
                         dqtdtls(:), thlpcar(:)
    integer :: ncid, grp
    character(len=256) :: fname

    ug = 0.; vg = 0.; pgx = 0.; pgy = 0.; wfls = 0.
    dqtdxls = 0.; dqtdyls = 0.; dqtdtls = 0.; thlpcar = 0.

    call nc_open_input(STEM_UDALES_FORCING, ncid, fname)
    grp = nc_group(ncid, GRP_UDALES_FORCING_LARGESCALE, fname, .false.)
    if (grp >= 0) then
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_UG,      ug,      DIMS_UDALES_FORCING_LARGESCALE_UG)
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_VG,      vg,      DIMS_UDALES_FORCING_LARGESCALE_VG)
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_PGX,     pgx,     DIMS_UDALES_FORCING_LARGESCALE_PGX)
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_PGY,     pgy,     DIMS_UDALES_FORCING_LARGESCALE_PGY)
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_WFLS,    wfls,    DIMS_UDALES_FORCING_LARGESCALE_WFLS)
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_DQTDXLS, dqtdxls, DIMS_UDALES_FORCING_LARGESCALE_DQTDXLS)
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_DQTDYLS, dqtdyls, DIMS_UDALES_FORCING_LARGESCALE_DQTDYLS)
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_DQTDTLS, dqtdtls, DIMS_UDALES_FORCING_LARGESCALE_DQTDTLS)
      call opt_var(VAR_UDALES_FORCING_LARGESCALE_THLPCAR, thlpcar, DIMS_UDALES_FORCING_LARGESCALE_THLPCAR)
      call warn_unknown(grp)
    else
      write(*, '(A)') 'INFO: no '//GRP_UDALES_FORCING_LARGESCALE//' group in '//trim(fname)//': large-scale forcing is zero'
    end if
    call nc_close_input(ncid, fname)
  contains
    subroutine opt_var(name, a, pydims)
      character(len=*), intent(in) :: name, pydims
      real, intent(inout)          :: a(:)
      real :: t1(size(a), 1)    ! Fortran file shape (zt, time_largescale = 1)
      if (.not. nc_has_var(grp, name)) return
      call nc_read_r2(grp, name, fname, t1, pydims)
      a = t1(:, 1)
    end subroutine opt_var
  end subroutine read_forcing

  !> One warning line for the variables of /largescale that the solver does not know (e.g. a
  !! misspelt name); they are ignored.
  subroutine warn_unknown(grp)
    integer, intent(in) :: grp
    character(len=*), parameter :: KNOWN = ' '//VAR_UDALES_FORCING_LARGESCALE_TIME_LARGESCALE//' '// &
      VAR_UDALES_FORCING_LARGESCALE_UG//' '//VAR_UDALES_FORCING_LARGESCALE_VG//' '// &
      VAR_UDALES_FORCING_LARGESCALE_PGX//' '//VAR_UDALES_FORCING_LARGESCALE_PGY//' '// &
      VAR_UDALES_FORCING_LARGESCALE_WFLS//' '//VAR_UDALES_FORCING_LARGESCALE_DQTDXLS//' '// &
      VAR_UDALES_FORCING_LARGESCALE_DQTDYLS//' '//VAR_UDALES_FORCING_LARGESCALE_DQTDTLS//' '// &
      VAR_UDALES_FORCING_LARGESCALE_THLPCAR//' '
    character(len=NF90_MAX_NAME) :: vn
    character(len=1024) :: list
    integer :: nvar, i, status

    list = ''
    status = nf90_inquire(grp, nvariables=nvar)
    if (status /= nf90_noerr) return
    do i = 1, nvar
      status = nf90_inquire_variable(grp, i, name=vn)
      if (status /= nf90_noerr) cycle
      if (index(KNOWN, ' '//trim(vn)//' ') > 0) cycle
      if (len_trim(list) > 0) then
        list = trim(list)//', '//trim(vn)
      else
        list = vn
      end if
    end do
    if (len_trim(list) > 0) &
      write(*, '(A)') 'WARNING: '//GRP_UDALES_FORCING_LARGESCALE//' of '//trim(nc_input_name(STEM_UDALES_FORCING))// &
                      ': unknown variable(s) '//trim(list)//' ignored (known: '// &
                      VAR_UDALES_FORCING_LARGESCALE_UG//', '//VAR_UDALES_FORCING_LARGESCALE_VG//', '// &
                      VAR_UDALES_FORCING_LARGESCALE_PGX//', '//VAR_UDALES_FORCING_LARGESCALE_PGY//', '// &
                      VAR_UDALES_FORCING_LARGESCALE_WFLS//', '//VAR_UDALES_FORCING_LARGESCALE_DQTDXLS//', '// &
                      VAR_UDALES_FORCING_LARGESCALE_DQTDYLS//', '//VAR_UDALES_FORCING_LARGESCALE_DQTDTLS//', '// &
                      VAR_UDALES_FORCING_LARGESCALE_THLPCAR//')'
  end subroutine warn_unknown

  subroutine open_init(ncid, grp, fname)
    integer, intent(out)          :: ncid, grp
    character(len=*), intent(out) :: fname
    call nc_open_input(STEM_UDALES, ncid, fname)
    grp = nc_group(ncid, GRP_UDALES_INIT, fname, .true.)
  end subroutine open_init

end module readncinit
