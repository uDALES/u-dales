!> \file in_readncinit.f90
!!  Initial profiles, scalar profiles and large-scale forcing from udales.nc.inp (issue #437)

!>
!! uDALES: Urbanized Dutch Atmospheric Large-Eddy Simulation
!>
!! Replaces the text reads of prof.inp, scalar.inp and lscale.inp:
!!
!!   /init     zt, thl, qt, u, v, tke (zt)   <- prof.inp ; sv(nsv, zt)  <- scalar.inp
!!   /forcing  ug vg pgx pgy wfls dqtdxls dqtdyls dqtdtls thlpcar (zt)  <- lscale.inp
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
    call nc_read(grp, 'zt', fname, zf, 'zt')
    call nc_close_input(ncid, fname)
  end subroutine read_zf

  !> Columns 1-6 of prof.inp.  height = zt.  The values are as stored; the caller clips e12.
  subroutine read_profiles(thl, qt, u, v, tke, height)
    real, intent(out) :: thl(:), qt(:), u(:), v(:), tke(:), height(:)
    integer :: ncid, grp
    character(len=256) :: fname
    call open_init(ncid, grp, fname)
    call nc_read(grp, 'zt',  fname, height, 'zt')
    call nc_read(grp, 'thl', fname, thl, 'zt')
    call nc_read(grp, 'qt',  fname, qt,  'zt')
    call nc_read(grp, 'u',   fname, u,   'zt')
    call nc_read(grp, 'v',   fname, v,   'zt')
    call nc_read(grp, 'tke', fname, tke, 'zt')
    call nc_close_input(ncid, fname)
  end subroutine read_profiles

  !> scalar.inp: sv(nsv, zt) of /init into svprof(zt, nsv) (the Fortran file shape).
  subroutine read_scalar_profiles(svprof)
    real, intent(out) :: svprof(:,:)
    integer :: ncid, grp
    character(len=256) :: fname
    call open_init(ncid, grp, fname)
    call nc_read_r2(grp, 'sv', fname, svprof, 'nsv,zt')
    call nc_close_input(ncid, fname)
  end subroutine read_scalar_profiles

  !> lscale.inp: group /forcing, optional.  Every array is set to zero first; an absent
  !! variable stays zero.
  subroutine read_forcing(ug, vg, pgx, pgy, wfls, dqtdxls, dqtdyls, dqtdtls, thlpcar)
    real, intent(out) :: ug(:), vg(:), pgx(:), pgy(:), wfls(:), dqtdxls(:), dqtdyls(:), &
                         dqtdtls(:), thlpcar(:)
    integer :: ncid, grp
    character(len=256) :: fname

    ug = 0.; vg = 0.; pgx = 0.; pgy = 0.; wfls = 0.
    dqtdxls = 0.; dqtdyls = 0.; dqtdtls = 0.; thlpcar = 0.

    call nc_open_input(STEM_UDALES, ncid, fname)
    grp = nc_group(ncid, '/forcing', fname, .false.)
    if (grp >= 0) then
      call opt_var('ug', ug);           call opt_var('vg', vg)
      call opt_var('pgx', pgx);         call opt_var('pgy', pgy)
      call opt_var('wfls', wfls)
      call opt_var('dqtdxls', dqtdxls); call opt_var('dqtdyls', dqtdyls)
      call opt_var('dqtdtls', dqtdtls); call opt_var('thlpcar', thlpcar)
    end if
    call nc_close_input(ncid, fname)
  contains
    subroutine opt_var(name, a)
      character(len=*), intent(in) :: name
      real, intent(inout)          :: a(:)
      if (nc_has_var(grp, name)) call nc_read(grp, name, fname, a, 'zt')
    end subroutine opt_var
  end subroutine read_forcing

  subroutine open_init(ncid, grp, fname)
    integer, intent(out)          :: ncid, grp
    character(len=*), intent(out) :: fname
    call nc_open_input(STEM_UDALES, ncid, fname)
    grp = nc_group(ncid, '/init', fname, .true.)
  end subroutine open_init

end module readncinit
