!> \file modstatsdump.f90
!! Dumps statistics of various fields
!>
!
!! \author Tom Grylls, ICL, May 2016
!! \par Revision list
!!   Dipanjan Majumdar, ICL (2024-2025)
!! \todo Documentation
!
! This file is part of uDALES (https://github.com/uDALES/u-dales).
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
! Copyright (C) 2016- the uDALES Team, Imperial College London.
!
module modstatsdump

  use mpi
  use modglobal, only : dt,lmintdump
  implicit none
  private
  PUBLIC :: initstatsdump,statsdump,exitstatsdump
  save

  !NetCDF variables
  integer :: ncidmint,nrecmint=0,nstatmint=6
  character(80) :: mintname = 'mintdump.xxx.xxx.xxx.nc'
  character(80),dimension(1,4) :: tncstatmint

  integer :: klow,khigh
  real    :: tsamplep,tstatsdumpp

  contains

  subroutine initstatsdump
    use modmpi,     only : cmyidx,cmyidy
    use modglobal,  only : imax,jmax,cexpnr,kb,ke
    use modstat_nc, only : ncinfo,open_nc,define_nc,writestat_dims_nc
    use modfields,  only : ncstatmint
    implicit none

    allocate(ncstatmint(nstatmint,4))

    klow=kb
    khigh=ke

    if (lmintdump) then
      mintname(10:12) = cmyidx
      mintname(14:16) = cmyidy
      mintname(18:20) = cexpnr
      call ncinfo(tncstatmint(1,:),'time'      ,'Time'                        ,'s'      ,'time')
      call ncinfo(ncstatmint( 1,:),'ut'        ,'Streamwise velocity'         ,'m/s'    ,'mttt'  )
      call ncinfo(ncstatmint( 2,:),'vt'        ,'Spanwise velocity'           ,'m/s'    ,'tmtt'  )
      call ncinfo(ncstatmint( 3,:),'wt'        ,'Vertical velocity'           ,'m/s'    ,'ttmt'  )
      call ncinfo(ncstatmint( 4,:),'thlt'      ,'Temperature'                 ,'K'      ,'tttt'  )
      call ncinfo(ncstatmint( 5,:),'qtt'       ,'Moisture'                    ,'kg/kg'  ,'tttt'  )
      call ncinfo(ncstatmint( 6,:),'pt'        ,'Pressure'                    ,'m^2/s^2','tttt'  )

      call open_nc(mintname, ncidmint, nrecmint, n1=imax, n2=jmax, n3=khigh-klow+1)
      if (nrecmint==0) then
        call define_nc( ncidmint, 1, tncstatmint)
        call writestat_dims_nc(ncidmint)
      end if
      call define_nc( ncidmint, nstatmint, ncstatmint)
    end if

    !> Set times to zero so works for warm starts... could have issues with warmstarts here...
    tsamplep = 0.
    tstatsdumpp = 0.

  end subroutine initstatsdump

  !-------------------------
  !> Generate and write statistics into NetCDF file format
  !-------------------------

  subroutine statsdump
    use modfields,  only : um,vm,wm,qtm,thlm,pres0,ncstatmint,&
                           umt,vmt,wmt,thlt,qtt,pt
    use modglobal,  only : ib,ie,jb,je,kb,ke,kh,imax,jmax,rk3step,&
                           timee,tsample,tstatsdump,tstatstart,&
                           ltempeq,lmoist
    use modstat_nc, only : writestat_nc
    implicit none

    real, allocatable :: varsmint(:,:,:,:)
    real              :: tstatsdumppi

    if (timee < tstatstart) return

    if (.not. lmintdump) return

    if (.not. rk3step==3)  return

  ! For one-timestep diagnostics with dump intervals no larger than dt,
  ! treat the just-completed step as a valid first sample immediately
  ! instead of waiting for a second call to statsdump.
  if (tsamplep == 0. .and. tsample <= dt) tsamplep = dt
  if (tstatsdumpp == 0. .and. tsample <= dt) tstatsdumpp = dt

    if (tsamplep >= tsample) then

      if (lmintdump) then

        tstatsdumppi = 1./tstatsdumpp

        !!>> CALCS FOR TIME DEPENDANT (AVERAGED) STATS
        ! Average 3-D fields in time
        umt(ib:ie,jb:je,kb:ke+kh) = (umt(ib:ie,jb:je,kb:ke+kh)*(tstatsdumpp-tsamplep) + um(ib:ie,jb:je,kb:ke+kh)*tsamplep)*tstatsdumppi
        vmt(ib:ie,jb:je,kb:ke+kh) = (vmt(ib:ie,jb:je,kb:ke+kh)*(tstatsdumpp-tsamplep) + vm(ib:ie,jb:je,kb:ke+kh)*tsamplep)*tstatsdumppi
        wmt(ib:ie,jb:je,kb:ke+kh) = (wmt(ib:ie,jb:je,kb:ke+kh)*(tstatsdumpp-tsamplep) + wm(ib:ie,jb:je,kb:ke+kh)*tsamplep)*tstatsdumppi
        pt(ib:ie,jb:je,kb:ke+kh) = (pt(ib:ie,jb:je,kb:ke+kh)*(tstatsdumpp-tsamplep) + pres0(ib:ie,jb:je,kb:ke+kh)*tsamplep)*tstatsdumppi

        if (ltempeq) then
          thlt(ib:ie,jb:je,kb:ke+kh) = (thlt(ib:ie,jb:je,kb:ke+kh)*(tstatsdumpp-tsamplep) + thlm(ib:ie,jb:je,kb:ke+kh)*tsamplep)*tstatsdumppi
        end if

        if (lmoist) then
          qtt(ib:ie,jb:je,kb:ke+kh) = (qtt(ib:ie,jb:je,kb:ke+kh)*(tstatsdumpp-tsamplep) + qtm(ib:ie,jb:je,kb:ke+kh)*tsamplep)*tstatsdumppi
        end if

      end if ! lmintdump

      tsamplep = dt
    else !tsamplep < tsample

      tsamplep = tsamplep + dt

    endif

  if (tstatsdumpp >= tstatsdump) then

      ! Write t-averaged statistics every tsample
      if (lmintdump) then
        allocate(varsmint(imax,jmax,khigh-klow+1,nstatmint))
        call writestat_nc(ncidmint,1,tncstatmint,(/timee/),nrecmint,.true.)
        varsmint(:,:,:,1)  = umt(ib:ie,jb:je,kb:ke)
        varsmint(:,:,:,2)  = vmt(ib:ie,jb:je,kb:ke)
        varsmint(:,:,:,3)  = wmt(ib:ie,jb:je,kb:ke)
        varsmint(:,:,:,4)  = thlt(ib:ie,jb:je,kb:ke)
        varsmint(:,:,:,5)  = qtt(ib:ie,jb:je,kb:ke)
        varsmint(:,:,:,6)  = pt(ib:ie,jb:je,kb:ke)
        call writestat_nc(ncidmint,nstatmint,ncstatmint,varsmint,nrecmint,imax,jmax,khigh-klow+1)
        deallocate(varsmint)
      end if !lmintdump

      tstatsdumpp = dt

    else !tstatsdumpp < tstatsdump

      tstatsdumpp = tstatsdumpp + dt

    endif

  end subroutine statsdump

  !-------------------------
  !> Clean up when leaving the run
  !------------------------

  subroutine exitstatsdump
    implicit none
  end subroutine exitstatsdump


end module modstatsdump
