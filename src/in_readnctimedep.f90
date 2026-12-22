!> \file in_readnctimedep.f90
!!  Time-dependent surface fluxes and nudging profiles from udales_forcing.nc.inp (issue #437)

!>
!! uDALES: Urbanized Dutch Atmospheric Large-Eddy Simulation
!>
!! Replaces the text reads of timedepsurf.inp and timedepnudge.inp:
!!
!!   /surf   time_surf, bctfxm bctfxp bctfym bctfyp bctfz (time_surf)      <- timedepsurf.inp
!!   /nudge  time_nudge, thl qt u v (time_nudge, zt)                       <- timedepnudge.inp
!!
!! Rank 0 only; the caller broadcasts.  The files are written by udprep / bin/ud_inp2nc, which
!! raise on short text files, so the series always hold exactly the n rows the solver expects.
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
module readnctimedep
  use readncinputs
  implicit none
  private

  public :: read_timedep_surf, read_timedep_nudge

contains

  !> /surf of udales_forcing.nc.inp into the arrays of length n = time_surf.
  subroutine read_timedep_surf(time, bctfxm, bctfxp, bctfym, bctfyp, bctfz)
    real, intent(out) :: time(:), bctfxm(:), bctfxp(:), bctfym(:), bctfyp(:), bctfz(:)
    integer :: ncid, grp
    character(len=256) :: fname

    call nc_open_input(STEM_UDALES_FORCING, ncid, fname)
    grp = nc_group(ncid, '/surf', fname, .true.)
    call nc_read(grp, 'time_surf', fname, time,   'time_surf')
    call nc_read(grp, 'bctfxm',    fname, bctfxm, 'time_surf')
    call nc_read(grp, 'bctfxp',    fname, bctfxp, 'time_surf')
    call nc_read(grp, 'bctfym',    fname, bctfym, 'time_surf')
    call nc_read(grp, 'bctfyp',    fname, bctfyp, 'time_surf')
    call nc_read(grp, 'bctfz',     fname, bctfz,  'time_surf')
    call nc_close_input(ncid, fname)
  end subroutine read_timedep_surf

  !> /nudge of udales_forcing.nc.inp.  thl, qt, u, v are (time_nudge, zt) in the file and go to
  !! the (zt, time) arrays one time level at a time (no transposed temporary).  The arrays are the
  !! sections kb:ke of the solver's profile history; their size(.,1) is ktot = zt.
  subroutine read_timedep_nudge(time, thl, qt, u, v)
    real, intent(out) :: time(:), thl(:,:), qt(:,:), u(:,:), v(:,:)
    integer :: ncid, grp, t, n, nz, id_thl, id_qt, id_u, id_v
    character(len=256) :: fname

    n = size(time)
    nz = size(thl, 1)
    call nc_open_input(STEM_UDALES_FORCING, ncid, fname)
    grp = nc_group(ncid, '/nudge', fname, .true.)
    call nc_read(grp, 'time_nudge', fname, time, 'time_nudge')
    ! check the four variables once, also when the series is empty
    id_thl = nc_varid_r2(grp, 'thl', fname, n, nz, 'time_nudge,zt')
    id_qt  = nc_varid_r2(grp, 'qt',  fname, n, nz, 'time_nudge,zt')
    id_u   = nc_varid_r2(grp, 'u',   fname, n, nz, 'time_nudge,zt')
    id_v   = nc_varid_r2(grp, 'v',   fname, n, nz, 'time_nudge,zt')
    do t = 1, n
      call nc_read_r2_row(grp, id_thl, 'thl', fname, t, thl(:, t))
      call nc_read_r2_row(grp, id_qt,  'qt',  fname, t, qt(:, t))
      call nc_read_r2_row(grp, id_u,   'u',   fname, t, u(:, t))
      call nc_read_r2_row(grp, id_v,   'v',   fname, t, v(:, t))
    end do
    call nc_close_input(ncid, fname)
  end subroutine read_timedep_nudge

end module readnctimedep
