!> \file in_readnctimedep.f90
!!  Time-dependent surface fluxes, nudging profiles, and SEB radiation forcing from NetCDF inputs (issues #437, #438)

!>
!! uDALES: Urbanized Dutch Atmospheric Large-Eddy Simulation
!>
!! Replaces the text reads of timedepsurf.inp, timedepnudge.inp, timedeplw.inp, and timedepsw.inp:
!!
!!   udales_forcing.nc.inp /surf   time_surf, bctfxm bctfxp bctfym bctfyp bctfz (time_surf) <- timedepsurf.inp
!!   udales_forcing.nc.inp /nudge  time_nudge, thl qt u v (time_nudge, zt)                  <- timedepnudge.inp
!!   seb_forcing.nc.inp    /lw     time_lw, skyLW (time_lw)                                 <- timedeplw.inp
!!   seb_forcing.nc.inp    /sw     time_sw, netsw (time_sw, nfcts)                          <- timedepsw.inp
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
  use ncinputschema
  use readncinputs
  implicit none
  private

  public :: read_timedep_surf, read_timedep_nudge, read_timedep_lw, read_timedep_sw

contains

  !> /surf of udales_forcing.nc.inp into the arrays of length n = time_surf.
  subroutine read_timedep_surf(time, bctfxm, bctfxp, bctfym, bctfyp, bctfz)
    real, intent(out) :: time(:), bctfxm(:), bctfxp(:), bctfym(:), bctfyp(:), bctfz(:)
    integer :: ncid, grp
    character(len=256) :: fname

    call nc_open_input(STEM_UDALES_FORCING, ncid, fname)
    grp = nc_group(ncid, GRP_UDALES_FORCING_SURF, fname, .true.)
    call nc_read(grp, VAR_UDALES_FORCING_SURF_TIME_SURF, fname, time,   DIM_TIME_SURF)
    call nc_read(grp, VAR_UDALES_FORCING_SURF_BCTFXM,    fname, bctfxm, DIM_TIME_SURF)
    call nc_read(grp, VAR_UDALES_FORCING_SURF_BCTFXP,    fname, bctfxp, DIM_TIME_SURF)
    call nc_read(grp, VAR_UDALES_FORCING_SURF_BCTFYM,    fname, bctfym, DIM_TIME_SURF)
    call nc_read(grp, VAR_UDALES_FORCING_SURF_BCTFYP,    fname, bctfyp, DIM_TIME_SURF)
    call nc_read(grp, VAR_UDALES_FORCING_SURF_BCTFZ,     fname, bctfz,  DIM_TIME_SURF)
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
    grp = nc_group(ncid, GRP_UDALES_FORCING_NUDGE, fname, .true.)
    call nc_read(grp, VAR_UDALES_FORCING_NUDGE_TIME_NUDGE, fname, time, DIM_TIME_NUDGE)
    ! check the four variables once, also when the series is empty
    id_thl = nc_varid_r2(grp, VAR_UDALES_FORCING_NUDGE_THL, fname, n, nz, DIMS_UDALES_FORCING_NUDGE_THL)
    id_qt  = nc_varid_r2(grp, VAR_UDALES_FORCING_NUDGE_QT,  fname, n, nz, DIMS_UDALES_FORCING_NUDGE_QT)
    id_u   = nc_varid_r2(grp, VAR_UDALES_FORCING_NUDGE_U,   fname, n, nz, DIMS_UDALES_FORCING_NUDGE_U)
    id_v   = nc_varid_r2(grp, VAR_UDALES_FORCING_NUDGE_V,   fname, n, nz, DIMS_UDALES_FORCING_NUDGE_V)
    do t = 1, n
      call nc_read_r2_row(grp, id_thl, VAR_UDALES_FORCING_NUDGE_THL, fname, t, thl(:, t))
      call nc_read_r2_row(grp, id_qt,  VAR_UDALES_FORCING_NUDGE_QT,  fname, t, qt(:, t))
      call nc_read_r2_row(grp, id_u,   VAR_UDALES_FORCING_NUDGE_U,   fname, t, u(:, t))
      call nc_read_r2_row(grp, id_v,   VAR_UDALES_FORCING_NUDGE_V,   fname, t, v(:, t))
    end do
    call nc_close_input(ncid, fname)
  end subroutine read_timedep_nudge

  !> /lw of seb_forcing.nc.inp into the arrays of length n = time_lw.
  subroutine read_timedep_lw(time, skyLW)
    real, intent(out) :: time(:), skyLW(:)
    integer :: ncid, grp
    character(len=256) :: fname

    call nc_open_input(STEM_SEB_FORCING, ncid, fname)
    grp = nc_group(ncid, GRP_SEB_FORCING_LW, fname, .true.)
    call nc_read(grp, VAR_SEB_FORCING_LW_TIME_LW, fname, time,  DIM_TIME_LW)
    call nc_read(grp, VAR_SEB_FORCING_LW_SKYLW,   fname, skyLW, DIM_TIME_LW)
    call nc_close_input(ncid, fname)
  end subroutine read_timedep_lw

  !> /sw of seb_forcing.nc.inp.  netsw is (time_sw, nfcts) in the file and goes into
  !! netswt(nfcts, time_sw) one time level at a time (no transposed temporary).
  subroutine read_timedep_sw(time, netswt)
    real, intent(out) :: time(:), netswt(:,:)
    integer :: ncid, grp, t, n, nf, id_sw
    character(len=256) :: fname

    n = size(time)
    nf = size(netswt, 1)
    call nc_open_input(STEM_SEB_FORCING, ncid, fname)
    grp = nc_group(ncid, GRP_SEB_FORCING_SW, fname, .true.)
    call nc_read(grp, VAR_SEB_FORCING_SW_TIME_SW, fname, time, DIM_TIME_SW)
    id_sw = nc_varid_r2(grp, VAR_SEB_FORCING_SW_NETSW, fname, n, nf, DIMS_SEB_FORCING_SW_NETSW)
    do t = 1, n
      call nc_read_r2_row(grp, id_sw, VAR_SEB_FORCING_SW_NETSW, fname, t, netswt(:, t))
    end do
    call nc_close_input(ncid, fname)
  end subroutine read_timedep_sw

end module readnctimedep
