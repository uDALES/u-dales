!> \file modforces.f90
!!  Calculates the other forces and sources in the equations.

!>
!!  Calculates the other forces and sources in the equations.
!>
!!  This includes the large scale forcings, the coriolis and the subsidence
!!  \author Jasper Tomas, TU Delft  March 31 2014
!!  \author Pier Siebesma, K.N.M.I.
!!  \author Stephan de Roode,TU Delft
!!  \author Chiel van Heerwaarden, Wageningen U.R.
!!  \author Thijs Heus,MPI-M
!!  \par Revision list
!!  Only the routine 'forces' is used
!!  \todo Documentation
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



module modforces
  !Calculates additional forces and large scale tendencies
  implicit none
  save
  private
  public :: forces, coriolis, lstend,fixuinf1,fixuinf2,fixthetainf,&
            detfreestream,detfreestrtmp,nudge,&
            masscorr,uoutletarea,voutletarea,fluidvolume,calcfluidvolumes,shiftedPBCs, periodicEBcorr
  contains

#if defined(_GPU)
  attributes(global) subroutine forces_cuda(lbuoyancy, ltempeq, grav)
     use modcuda,   only : ie_d, je_d, ke_d, kb_d, &
                           up_d, vp_d, wp_d, thlp_d, &
                           dpdxl_d, dpdyl_d, thv0h_d, thvh_d, thlpcar_d, &
                           tidandstride
     implicit none

     logical, value, intent(in) :: lbuoyancy, ltempeq
     real   , value, intent(in) :: grav

     integer :: tidx, tidy, tidz, stridex, stridey, stridez
     integer :: i, j, k

     call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

     do k = tidz, ke_d, stridez
        do j = tidy, je_d, stridey
           do i = tidx, ie_d, stridex

              up_d(i,j,k) = up_d(i,j,k) - dpdxl_d(k)

              vp_d(i,j,k) = vp_d(i,j,k) - dpdyl_d(k)

              if (k == kb_d) then
                 wp_d(i,j,k) = 0.0
              else
                 if (lbuoyancy .and. ltempeq) then
                    wp_d(i,j,k) = wp_d(i,j,k) + grav * (thv0h_d(i,j,k)-thvh_d(k))/thvh_d(k)
                 end if
              end if

              if (ltempeq) then
                 thlp_d(i,j,k) = thlp_d(i,j,k)+thlpcar_d(k)
              end if

           end do
        end do
     end do
  end subroutine forces_cuda
#endif

  subroutine forces
    !-----------------------------------------------------------------|
    !                                                                 |
    !      Hans Cuijpers   I.M.A.U.                                   |
    !      Pier Siebesma   K.N.M.I.     06/01/1995                    |
    !                                                                 |
    !     purpose.                                                    |
    !     --------                                                    |
    !                                                                 |
    !      Calculates all other terms in the N-S equation,            |
    !      except for the diffusion and advection terms.              |
    !                                                                 |
    !**   interface.                                                  |
    !     ----------                                                  |
    !                                                                 |
    !     *forces* is called from *program*.                          |
    !                                                                 |
    !-----------------------------------------------------------------|

    use modglobal, only : lbuoyancy, grav, ltempeq
#if defined(_GPU)
    use cudafor
    use modcuda, only: griddim, blockdim, checkCUDA
#else
    use modglobal, only : ib,ie,jb,je,kb,ke
    use modfields, only : up,vp,wp,thv0h,dpdxl,dpdyl,thlp,thlpcar,thvh
#endif
    implicit none

    integer :: i, j, k

#if defined(_GPU)
    call forces_cuda<<<griddim,blockdim>>>(lbuoyancy, ltempeq, grav)
    call checkCUDA( cudaGetLastError(), 'forces_cuda' )
#else
    if (lbuoyancy .and. ltempeq) then

       do k=kb+1,ke
          do j=jb,je
             do i=ib,ie
                up(i,j,k) = up(i,j,k) - dpdxl(k)
                vp(i,j,k) = vp(i,j,k) - dpdyl(k)
                wp(i,j,k) = wp(i,j,k) + grav * (thv0h(i,j,k)-thvh(k))/thvh(k)
             end do
          end do
       end do

    else

       do k=kb+1,ke
          do j=jb,je
             do i=ib,ie
                up(i,j,k) = up(i,j,k) - dpdxl(k)
                vp(i,j,k) = vp(i,j,k) - dpdyl(k)
                ! IS+HJ      wp(i,j,k) = wp(i,j,k)
             end do
          end do
       end do
    end if

    !     ----------------------------------------------
    !     add radiative heating to potential temperature
    !     ----------------------------------------------
    do k=kb,ke
       do j=jb,je
          do i=ib,ie
             thlp(i,j,k) = thlp(i,j,k)+thlpcar(k)
          end do
       end do
    end do

    !     --------------------------------------------
    !     special treatment for lowest full level: k=1
    !     --------------------------------------------

    do j=jb,je
       do i=ib,ie

          up(i,j,kb) = up(i,j,kb) - dpdxl(kb)

          vp(i,j,kb) = vp(i,j,kb) - dpdyl(kb)

          wp(i,j,kb) = 0.0

       end do
    end do
    !     ----------------------------------------------end i,j-loop
#endif
  end subroutine forces

  subroutine detfreestream(freestream)
    use modglobal, only : ke, lvinf
    use modfields, only : u0av, v0av
    implicit none
    real, intent(out) :: freestream

    if (lvinf) then
        freestream = v0av(ke)
    else
        freestream = u0av(ke)
    end if

  end subroutine detfreestream

  subroutine detfreestrtmp(freestrtmp)
    use modglobal, only : ib, ie, jb, je, ke, dxf, xh
    use modfields, only : thl0
    use modmpi,    only : comm3d, mpierr, mpi_sum, my_real, nprocs
    implicit none

    real, intent(out) :: freestrtmp
    real :: ttop
    integer :: i, j

    ttop = 0.
    do j = jb, je
      do i = ib, ie
        ttop = ttop + thl0(i,j,ke)*dxf(i)
      end do
    end do
    ttop = ttop / ((je-jb+1)*(xh(ie+1)-xh(ib)))
    call MPI_ALLREDUCE(ttop, freestrtmp, 1, my_real, MPI_SUM, comm3d, mpierr)
    freestrtmp = freestrtmp / nprocs
  end subroutine detfreestrtmp

  subroutine fixuinf2
    use modglobal, only : dt, Uinf, ifixuinf, tscale, rk3step, inletav, freestreamav
    use modfields, only : dgdt
    implicit none

    real :: freestream

    if ((ifixuinf == 2) .and. (rk3step == 3)) then
      call detfreestream(freestream)
      freestreamav = freestream*dt/inletav + (1.-dt/inletav)*freestreamav
      dgdt = (freestreamav - Uinf) / tscale
    end if
  end subroutine fixuinf2

  subroutine fixuinf1
    use modglobal, only : ib, ie, jb, je, kb, ke, dt, &
                          Uinf, Vinf, ifixuinf, rk3step, lvinf
#if defined(_GPU)
    use modcuda,   only : up_d, vp_d, u0av_d, v0av_d
#else
    use modfields, only : up, vp, u0av, v0av
#endif
    ! use modglobal, only : dxf,xh,timee,rk3coef
    ! use modfields, only : u0, dpdxl, dpdx
    ! use modmpi, only    : myid,comm3d,mpierr,mpi_sum,my_real,nprocs
    implicit none

    ! real    :: utop, freestream
    integer :: i, j, k

    ! utop = 0.

    if ((ifixuinf==1) .and. (rk3step==3)) then

      ! do j =jb,je
      !   do i =ib,ie
      !     utop = utop + 0.5*(u0(i,j,ke)+u0(i+1,j,ke))*dxf(i)
      !   end do
      ! end do
      ! utop = utop / ( (je-jb+1)*(xh(ie+1)-xh(ib) ) )
      ! call MPI_ALLREDUCE(utop,    freestream,1,MY_REAL,MPI_SUM,comm3d,mpierr)
      ! freestream = freestream / nprocs

      ! Write some statistics to monitoring file
      ! if (myid==0 .and. rk3step==3) then

      ! ! dpdxl(:) = dpdx + (1./rk3coef) * (freestream - Uinf)
      ! dpdxl(:) = dpdx + (1./dt) * (freestream - Uinf)
      !call detfreestream(freestream)
      ! write(*,*) "freestream",freestream

      if (lvinf) then
        !$acc kernels default(present)
        do k=kb,ke
          do j=jb,je
            do i=ib,ie
#if defined(_GPU)
              vp_d(i,j,k) = vp_d(i,j,k) - (1./dt) * (v0av_d(ke) - Vinf)
#else
              vp(i,j,k) = vp(i,j,k) - (1./dt) * (v0av(ke) - Vinf)
#endif
            enddo
          enddo
        enddo
        !$acc end kernels
      end if
      !else
        !$acc kernels default(present)
        do k=kb,ke
          do j=jb,je
            do i=ib,ie
#if defined(_GPU)
              up_d(i,j,k) = up_d(i,j,k) - (1./dt) * (u0av_d(ke) - Uinf)
#else
              up(i,j,k) = up(i,j,k) - (1./dt) * (u0av(ke) - Uinf)
#endif
            enddo
          enddo
        enddo
        !$acc end kernels
      !endif

      ! if (myid==0) then
      !   write(*,*), "freestream", freestream
      !   write(*,*), "Uinf", Uinf
      !   open(unit=11,file='freestr.txt',position='append')
      !   write(11,3003) timee,freestream
      !   3003    format (13(6e20.12))
      !   close(11)

      !   open(unit=11,file='dpdx___.txt',position='append')
      !   write(11,3002) timee,dpdxl(kb),dpdxl(kb)-dpdx
      !   3002    format (13(6e20.12))
      !   close(11)
      ! endif

    end if

  end subroutine fixuinf1

  subroutine fixthetainf
    implicit none
    ! Reserved for the freestream potential-temperature controller.
  end subroutine fixthetainf

#if defined(_GPU)
  !> var(ib:ie,jb:je,kb:ke) += delta, matching the host correction loop.
  subroutine add_uniform_device(var, delta)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    implicit none

    real, device, intent(inout) :: var(ib-ih:ie+ih,jb-jh:je+jh,kb:ke+kh)
    real,         intent(in)    :: delta

    integer :: i, j, k

    !$acc parallel loop collapse(3) default(present)
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          var(i,j,k) = var(i,j,k) + delta
        end do
      end do
    end do
    !$acc end parallel loop

  end subroutine add_uniform_device
#endif

  subroutine masscorr
    !> correct the velocities to get prescribed flow rate

    use modglobal, only : ib,ie,jb,je,kb,ke,kh,dzf,dxf,dy,zh,&
                          uflowrate,vflowrate,linoutflow,&
                          luoutflowr,lvoutflowr,luvolflowr,lvvolflowr,&
                          rk3coef,rk3coefi
    use modfields, only : udef,vdef,uouttot,&
                          uoutarea,voutarea,IIus,IIvs
#if defined(_GPU)
    use modcuda,   only : um_d,up_d,vm_d,vp_d,IIu_d,IIv_d, &
                          avexy_ibm_device,sumy_ibm_column_device,sumx_ibm_column_device
#else
    use modfields, only : um,up,vm,vp,IIu,IIv
    use modmpi,    only : sumy_ibm,sumx_ibm,avexy_ibm !, myid, nprocs
#endif
    implicit none

    real, dimension(kb:ke+kh)     :: uvol
    real, dimension(kb:ke+kh)     :: vvol
    real, dimension(kb:ke+kh)     :: uvolold
    real, dimension(kb:ke+kh)     :: vvolold
    real, dimension(kb:ke)        :: uout
    real, dimension(kb:ke)        :: vout
    real, dimension(kb:ke)        :: uoutold
    real, dimension(kb:ke)        :: voutold

    real                          uoutflow,voutflow,&
                                  uflowrateold,vflowrateold
    integer                       k
#if !defined(_GPU)
    integer                       i,j
#endif

    if ((.not.linoutflow) .and. (luoutflowr)) then

      ! Assumes ie=itot
      udef = 0.
      uout = 0.
      uoutflow = 0.
      uoutold = 0.

      ! integrate u fixed at outlet ie along y
#if defined(_GPU)
      call sumy_ibm_column_device(uout,    up_d, lbound(up_d,3), IIu_d, ie, dy)  ! u tendency at previous time step
      call sumy_ibm_column_device(uoutold, um_d, lbound(um_d,3), IIu_d, ie, dy)  ! u at previous time step
#else
      call sumy_ibm(uout,up(ie,jb:je,kb:ke)*dy,ie,ie,jb,je,kb,ke,IIu(ie,jb:je,kb:ke))  ! u tendency at previous time step
      call sumy_ibm(uoutold,um(ie,jb:je,kb:ke)*dy,ie,ie,jb,je,kb,ke,IIu(ie,jb:je,kb:ke))  ! u at previous time step
#endif

      ! integrate u in z
      do k=kb,ke
         uout(k) = rk3coef*uout(k)*dzf(k)
         uoutold(k) = uoutold(k)*dzf(k)
      end do

      uoutflow = sum(uout(kb:ke))
      uflowrateold = sum(uoutold(kb:ke))

      ! average over outflow area
      uoutflow = uoutflow/uoutarea
      uflowrateold = uflowrateold/uoutarea

      ! flow correction to match outflow rate
      udef = uflowrate - (uoutflow + uflowrateold)

      call correct_u(udef*rk3coefi)

      ! bss116 calculate uouttot which is used in modboundary.
      ! this really should be in the routine directly!
      uouttot = sum(uout(kb:ke))  ! mass flow rate at outlet

    elseif ((.not.linoutflow) .and. (luvolflowr)) then

      udef = 0.
      uoutflow = 0.
      uvol = 0.
      uvolold = 0.

      ! Assumes equidistant grid
#if defined(_GPU)
      call avexy_ibm_device(uvol(kb:ke+kh),    up_d, lbound(up_d,3), IIu_d, IIus(kb:ke+kh), .false.)
      call avexy_ibm_device(uvolold(kb:ke+kh), um_d, lbound(um_d,3), IIu_d, IIus(kb:ke+kh), .false.)
#else
      call avexy_ibm(uvol(kb:ke+kh),up(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIu(ib:ie,jb:je,kb:ke+kh),IIus(kb:ke+kh),.false.)
      call avexy_ibm(uvolold(kb:ke+kh),um(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIu(ib:ie,jb:je,kb:ke+kh),IIus(kb:ke+kh),.false.)
#endif

      ! average over fluid volume
      uoutflow = rk3coef*sum(uvol(kb:ke)*dzf(kb:ke)) / zh(ke+1)
      uflowrateold =  sum(uvolold(kb:ke)*dzf(kb:ke)) / zh(ke+1)

      ! flow correction to match outflow rate
      udef = uflowrate - (uoutflow + uflowrateold)

      call correct_u(udef*rk3coefi)

    end if

    if ((.not.linoutflow) .and. (lvoutflowr)) then

      ! Assumes je=jtot
      vdef = 0.
      vout = 0.
      voutflow = 0.
      voutold = 0.

      ! integrate v fixed at outlet je along x
      ! if (myid==nprocs-1) then
      !    do k=kb,ke
      !       vout(k) = sum(vp(ib:ie,je,k)*IIv(ib:ie,je,k)*dxf(ib:ie))  ! v tendency at previous time step
      !       voutold(k) = sum(vm(ib:ie,je,k)*IIv(ib:ie,je,k)*dxf(ib:ie))  ! v at previous time step
      !    end do
      ! end if
      ! The outlet plane for v is a row of constant j, so this sums over i.
      ! voutletarea, which produces the voutarea below, sums the same way.
#if defined(_GPU)
      call sumx_ibm_column_device(vout,    vp_d, lbound(vp_d,3), IIv_d, je, dxf(1))  ! v tendency at previous time step
      call sumx_ibm_column_device(voutold, vm_d, lbound(vm_d,3), IIv_d, je, dxf(1))  ! v at previous time step
#else
      call sumx_ibm(vout,vp(ib:ie,je,kb:ke)*dxf(1),ib,ie,je,je,kb,ke,IIv(ib:ie,je,kb:ke))  ! v tendency at previous time step
      call sumx_ibm(voutold,vm(ib:ie,je,kb:ke)*dxf(1),ib,ie,je,je,kb,ke,IIv(ib:ie,je,kb:ke))  ! v at previous time step
#endif

      ! integrate v in z
      do k=kb,ke
         vout(k) = rk3coef*vout(k)*dzf(k)
         voutold(k) = voutold(k)*dzf(k)
      end do

      voutflow = sum(vout(kb:ke))
      vflowrateold = sum(voutold(kb:ke))

      ! average over outflow area
      voutflow = voutflow/voutarea
      vflowrateold = vflowrateold/voutarea

      ! flow correction to match outflow rate
      vdef = vflowrate - (voutflow + vflowrateold)

      call correct_v(vdef*rk3coefi)

    elseif ((.not.linoutflow) .and. (lvvolflowr)) then

      vdef = 0.
      voutflow = 0.
      vvol = 0.
      vvolold = 0.

      ! Assumes equidistant grid
#if defined(_GPU)
      call avexy_ibm_device(vvol(kb:ke+kh),    vp_d, lbound(vp_d,3), IIv_d, IIvs(kb:ke+kh), .false.)
      call avexy_ibm_device(vvolold(kb:ke+kh), vm_d, lbound(vm_d,3), IIv_d, IIvs(kb:ke+kh), .false.)
#else
      call avexy_ibm(vvol(kb:ke+kh),vp(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIv(ib:ie,jb:je,kb:ke+kh),IIvs(kb:ke+kh),.false.)
      call avexy_ibm(vvolold(kb:ke+kh),vm(ib:ie,jb:je,kb:ke+kh),ib,ie,jb,je,kb,ke,kh,IIv(ib:ie,jb:je,kb:ke+kh),IIvs(kb:ke+kh),.false.)
#endif

      ! average over fluid volume
      voutflow = rk3coef*sum(vvol(kb:ke)*dzf(kb:ke)) / zh(ke+1)
      vflowrateold =  sum(vvolold(kb:ke)*dzf(kb:ke)) / zh(ke+1)

      ! flow correction to match outflow rate
      vdef = vflowrate - (voutflow + vflowrateold)

      call correct_v(vdef*rk3coefi)

    end if

  contains

    !> Apply the same defect to every interior u cell.
    subroutine correct_u(delta)
      real, intent(in) :: delta

#if defined(_GPU)
      call add_uniform_device(up_d, delta)
#else
      do k = kb,ke
        do j = jb,je
            do i = ib,ie
              up(i,j,k) = up(i,j,k) + delta
            end do
        end do
      end do
#endif

    end subroutine correct_u

    !> Apply the same defect to every interior v cell.
    subroutine correct_v(delta)
      real, intent(in) :: delta

#if defined(_GPU)
      call add_uniform_device(vp_d, delta)
#else
      do k = kb,ke
        do j = jb,je
            do i = ib,ie
              vp(i,j,k) = vp(i,j,k) + delta
            end do
        end do
      end do
#endif

    end subroutine correct_v

  end subroutine masscorr

  subroutine uoutletarea(area)
    ! calculates outlet area of domain for u-velocity excluding blocks

    use modglobal, only   : ie,jb,je,kb,ke,dy,dzf
    use modfields, only   : IIc
    use modmpi, only      : sumy_ibm

    implicit none
    real, intent(out)       :: area
    real, dimension(kb:ke)  :: sumy
    integer                    k

    sumy = 0.
    ! integrate fluid area at outflow plane in y
    ! Assumes ie=itot
    call sumy_ibm(sumy,IIc(ie,jb:je,kb:ke)*dy,ie,ie,jb,je,kb,ke,IIc(ie,jb:je,kb:ke))

    ! integrate fluid area at outflow plane in z
    do k=kb,ke
      sumy(k) = sumy(k)*dzf(k)
    end do
    area = sum(sumy(kb:ke))

  end subroutine uoutletarea

  subroutine voutletarea(area)
    ! calculates outlet area of domain for v-velocity excluding blocks

    use modglobal, only : ib,ie,je,kb,ke,dxf,dzf
    use modfields, only : IIc
    use modmpi,    only : sumx_ibm

    implicit none
    real, intent(out)       :: area
    real, dimension(kb:ke)  :: sumx
    integer                    k

    sumx = 0.
    ! integrate fluid area at outflow plane in x
    ! Assumes je=jtot
    call sumx_ibm(sumx,IIc(ib:ie,je,kb:ke)*dxf(1),ib,ie,je,je,kb,ke,IIc(ib:ie,je,kb:ke))

    ! integrate fluid area at outflow plane in z
    do k=kb,ke
      sumx(k) = sumx(k)*dzf(k)
    end do
    area = sum(sumx(kb:ke))

  end subroutine voutletarea

  subroutine fluidvolume(volume)
    ! calculates fluid volume of domain excluding blocks

    use modglobal, only   : ib,ie,jb,je,kb,ke,kh,dy,dxf,dzf
    use modfields, only   : IIc, IIcs
    use modmpi, only      : sumy_ibm, avexy_ibm

    implicit none
    real, intent(out)             :: volume
    real, dimension(ib:ie,kb:ke)  :: sumy
    real, dimension(kb:ke+kh)        :: sumxy

    sumy = 0.
    sumxy = 0.

    ! ! integrate fluid volume in y
    ! call sumy_ibm(sumy,IIc(ib:ie,jb:je,kb:ke)*dy,ib,ie,jb,je,kb,ke,IIc(ib:ie,jb:je,kb:ke))
    !
    ! ! integrate fluid area in x
    ! do k=kb,ke
    !   sumxy(k) = sum(sumy(ib:ie,k)*dxf(ib:ie))
    ! end do

    ! Equidistant x
    call avexy_ibm(sumxy(kb:ke+kh),IIc(ib:ie,jb:je,kb:ke+kh)*dxf(1)*dy,ib,ie,jb,je,kb,ke,kh,IIc(ib:ie,jb:je,kb:ke+kh),IIcs(kb:ke+kh),.false.)

    ! integrate fluid area in z
    volume = sum(sumxy(kb:ke)*dzf(kb:ke))

  end subroutine fluidvolume

  subroutine calcfluidvolumes
    !> calculates fluid volume and outlet areas, excluding blocks
    !> and saves it to variables from modfields

    use modfields, only : uoutarea, voutarea, fluidvol
    implicit none
    real :: volume

    ! calculate outlet area
    call uoutletarea(volume)
    uoutarea = volume
    ! calculate outlet area
    call voutletarea(volume)
    voutarea = volume
    ! calculate fluid volume
    call fluidvolume(volume)
    fluidvol = volume

  end subroutine calcfluidvolumes

#if defined(_GPU)
  attributes(global) subroutine coriolis_cuda(om22, om23)
     use modcuda,   only : ie_d, je_d, ke_d, kb_d, dzf_d, dzhi_d, &
                           u0_d, v0_d, w0_d, up_d, vp_d, wp_d, &
                           tidandstride
     implicit none

     real, value, intent(in) :: om22, om23

     integer :: tidx, tidy, tidz, stridex, stridey, stridez
     integer :: i, j, k, im, ip, jm, jp, km, kp

     call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

     do k = tidz, ke_d, stridez
        km = k - 1
        kp = k + 1
        do j = tidy, je_d, stridey
           jm = j - 1
           jp = j + 1
           do i = tidx, ie_d, stridex
              im = i - 1
              ip = i + 1

              up_d(i,j,k) = up_d(i,j,k)  &
                           +(v0_d(i,j,k)+v0_d(i,jp,k)+v0_d(im,j,k)+v0_d(im,jp,k))*om23*0.25 &
                           -(w0_d(i,j,k)+w0_d(i,j,kp)+w0_d(im,j,kp)+w0_d(im,j,k))*om22*0.25

              vp_d(i,j,k) = vp_d(i,j,k) &
                           -(u0_d(i,j,k)+u0_d(i,jm,k)+u0_d(ip,jm,k)+u0_d(ip,j,k))*om23*0.25

              if (k == kb_d) then
                 wp_d(i,j,k) = 0.0
              else
                 wp_d(i,j,k) = wp_d(i,j,k) &
                             + ( ( ( dzf_d(km) * ( u0_d(i,j,k)  + u0_d(ip,j,k) )    &
                                   + dzf_d(k)  * ( u0_d(i,j,km) + u0_d(ip,j,km) ) ) * dzhi_d(k) ) &
                               * om22*0.25 )
              end if

           end do
        end do
     end do
  end subroutine coriolis_cuda

  attributes(global) subroutine profforc_cuda(om23)
     use modcuda,   only : ie_d, je_d, ke_d, u0_d, up_d, ug_d, tidandstride
     implicit none

     real, value, intent(in) :: om23
     
     integer :: tidx, tidy, tidz, stridex, stridey, stridez
     integer :: i, j, k

     call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

     do k = tidz, ke_d, stridez
        do j = tidy, je_d, stridey
           do i = tidx, ie_d, stridex
              up_d(i,j,k) = up_d(i,j,k) + om23*(ug_d(k) - u0_d(i,j,k))
           end do
        end do
     end do
  end subroutine profforc_cuda
#endif

  subroutine coriolis

    !-----------------------------------------------------------------|
    !                                                                 |
    !      Thijs Heus TU Delft                                        |
    !                                                                 |
    !     purpose.                                                    |
    !     --------                                                    |
    !                                                                 |
    !      Calculates the Coriolis force.                             |
    !                                                                 |
    !**   interface.                                                  |
    !     ----------                                                  |
    !                                                                 |
    !     *coriolis* is called from *program*.                        |
    !                                                                 |
    !-----------------------------------------------------------------|

    use modglobal, only : om22,om23,lcoriol,lprofforc
#if defined(_GPU)
    use cudafor
    use modcuda,   only : griddim, blockdim, checkCUDA
#else
    use modglobal, only : ib,ie,jb,je,kb,ke,kh,dzh,dzf
    use modfields, only : u0,v0,w0,up,vp,wp,ug
    ! use modmpi, only : myid
#endif
    implicit none

#if !defined(_GPU)
    integer :: i, j, k, jm, jp, km, kp
    real, dimension(kb:ke+kh) :: ugg
    real :: om23g
#endif

    if (lcoriol) then

#if defined(_GPU)
       call coriolis_cuda<<<griddim,blockdim>>>(om22, om23)
       call checkCUDA( cudaGetLastError(), 'coriolis_cuda' )
#else
       ! if (myid==0) then
       !   write(*,*) "up before coriol",up(3,3,ke)
       ! end if
       do k=kb+1,ke
          kp=k+1
          km=k-1
          do j=jb,je
             jp=j+1
             jm=j-1
             do i=ib,ie

                up(i,j,k) = up(i,j,k)  &
                           +((v0(i,j,k)+v0(i,jp,k)+v0(i-1,j,k)+v0(i-1,jp,k))*om23*0.25) &
                           -((w0(i,j,k)+w0(i,j,kp)+w0(i-1,j,kp)+w0(i-1,j,k))*om22*0.25)

                vp(i,j,k) = vp(i,j,k)  &
                           -((u0(i,j,k)+u0(i,jm,k)+u0(i+1,jm,k)+u0(i+1,j,k))*om23*0.25)

                wp(i,j,k) = wp(i,j,k) &
                          + ( ( ( dzf(km) * ( u0(i,j,k)  + u0(i+1,j,k) )    &
                                + dzf(k)  * ( u0(i,j,km) + u0(i+1,j,km) ) ) / dzh(k) ) &
                            * om22*0.25 )

             end do
          end do
          ! -------------------------------------------end i&j-loop
       end do
       ! -------------------------------------------end k-loop

       ! --------------------------------------------
       ! special treatment for lowest full level: k=1
       ! --------------------------------------------

       do j=jb,je
          jp = j+1
          jm = j-1
          do i=ib,ie

             up(i,j,kb) = up(i,j,kb)  &
                         +(v0(i,j,kb)+v0(i,jp,kb)+v0(i-1,j,kb)+v0(i-1,jp,kb))*om23*0.25 &
                         -(w0(i,j,kb)+w0(i,j ,kb+1)+w0(i-1,j,kb+1)+w0(i-1,j ,kb))*om22*0.25

             vp(i,j,kb) = vp(i,j,kb) &
                         -(u0(i,j,kb)+u0(i,jm,kb)+u0(i+1,jm,kb)+u0(i+1,j,kb))*om23*0.25

             wp(i,j,kb) = 0.0

          end do
       end do
       ! ----------------------------------------------end i,j-loop
       ! if (myid==0) then
       !   write(*,*) "up after coriol",up(3,3,ke)
       ! end if
#endif

    elseif (lprofforc) then

#if defined(_GPU)
       call profforc_cuda<<<griddim,blockdim>>>(om23)
       call checkCUDA( cudaGetLastError(), 'profforc_cuda' )
#else
       ugg(:) = ug(:)
       om23g = om23

       do k=kb+1,ke
          do j=jb,je
             do i=ib,ie

                up(i,j,k) = up(i,j,k) + om23g*(ugg(k) - u0(i,j,k))

             end do
          end do
       end do

       ! --------------------------------------------
       ! special treatment for lowest full level: k=1
       ! --------------------------------------------

       do j=jb,je
          jp = j+1
          jm = j-1
          do i=ib,ie

             up(i,j,kb) = up(i,j,kb) + om23g*(ugg(kb) - u0(i,j,kb))

          end do
       end do
       ! if (myid==0) then
       !   write(*,*) "up after profforc",up(3,3,ke)
       ! end if
#endif

    endif !lcoriol and lprofforc

  end subroutine coriolis

#if defined(_GPU)
    attributes(global) subroutine lstend_cuda(lmomsubs, ltempeq, lmoist, nsv)
      use modcuda,   only : ie_d, je_d, ke_d, kb_d, dzhi_d, &
                            up_d, vp_d, thlp_d, qtp_d, svp_d, &
                            whls_d, u0av_d, v0av_d, thl0av_d, qt0av_d, sv0av_d, &
                            dudxls_d, dudyls_d, dvdxls_d, dvdyls_d, dthldxls_d, dthldyls_d, dqtdxls_d, dqtdyls_d, dqtdtls_d, &
                            tidandstride
      implicit none

      logical, value, intent(in) :: lmomsubs, ltempeq, lmoist
      integer, value, intent(in) :: nsv

      integer :: tidx, tidy, tidz, stridex, stridey, stridez
      integer :: i, j, k, n

      real :: subs_u, subs_v, subs_thl, subs_qt, subs_sv

      call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

      subs_u   = 0.
      subs_v   = 0.
      subs_thl = 0.
      subs_qt  = 0.
      subs_sv  = 0.

      do k = tidz, ke_d, stridez

        if (lmomsubs) then
          if ( whls_d(k+1) .lt. 0 ) then
            subs_u = whls_d(k+1) * (u0av_d(k+1) - u0av_d(k))*dzhi_d(k+1)
            subs_v = whls_d(k+1) * (v0av_d(k+1) - v0av_d(k))*dzhi_d(k+1)
          elseif (k .gt. kb_d) then
            subs_u = whls_d(k) * (u0av_d(k) - u0av_d(k-1))*dzhi_d(k)
            subs_v = whls_d(k) * (v0av_d(k) - v0av_d(k-1))*dzhi_d(k)
          end if
        end if

        do j = tidy, je_d, stridey
          do i = tidx, ie_d, stridex            
            up_d(i,j,k) = up_d(i,j,k) - u0av_d(k)*dudxls_d(k) - v0av_d(k)*dudyls_d(k) - subs_u
            vp_d(i,j,k) = vp_d(i,j,k) - u0av_d(k)*dvdxls_d(k) - v0av_d(k)*dvdyls_d(k) - subs_v
          end do
        end do

      end do

      if (ltempeq) then
        do k = tidz, ke_d, stridez

          if ( whls_d(k+1) .lt. 0 ) then
            subs_thl = whls_d(k+1) * (thl0av_d(k+1) - thl0av_d(k))*dzhi_d(k+1)
          elseif (k .gt. kb_d) then
            subs_thl = whls_d(k) * (thl0av_d(k) - thl0av_d(k-1))*dzhi_d(k)
          end if

          do j = tidy, je_d, stridey
            do i = tidx, ie_d, stridex
              thlp_d(i,j,k) = thlp_d(i,j,k) - u0av_d(k)*dthldxls_d(k) - v0av_d(k)*dthldyls_d(k) - subs_thl
            end do
          end do

        end do
      end if

      if (lmoist) then
        do k = tidz, ke_d, stridez

          if ( whls_d(k+1) .lt. 0 ) then
            subs_qt = whls_d(k+1) * (qt0av_d(k+1) - qt0av_d(k))*dzhi_d(k+1)
          elseif (k .gt. kb_d) then
            subs_qt = whls_d(k) * (qt0av_d(k) - qt0av_d(k-1))*dzhi_d(k)
          end if

          do j = tidy, je_d, stridey
            do i = tidx, ie_d, stridex
              qtp_d(i,j,k)  = qtp_d(i,j,k) - u0av_d(k)*dqtdxls_d(k) - v0av_d(k)*dqtdyls_d(k) - subs_qt + dqtdtls_d(k)
            end do
          end do

        end do
      end if

      do n = 1, nsv
        do k = tidz, ke_d, stridez

          if ( whls_d(k+1) .lt. 0 ) then
            subs_sv = whls_d(k+1) * (sv0av_d(k+1,n) - sv0av_d(k,n))*dzhi_d(k+1)
          elseif (k .gt. kb_d) then
            subs_sv = whls_d(k) * (sv0av_d(k,n) - sv0av_d(k-1,n))*dzhi_d(k)
          end if

          do j = tidy, je_d, stridey
            do i = tidx, ie_d, stridex
              svp_d(i,j,k,n) = svp_d(i,j,k,n) - subs_sv
            end do
          end do

        end do
      end do

    end subroutine lstend_cuda
#endif

  subroutine lstend

    !-----------------------------------------------------------------|
    !                                                                 |
    !*** *lstend*  calculates large-scale tendencies                  |
    !                                                                 |
    !      Pier Siebesma   K.N.M.I.     06/01/1995                    |
    !                                                                 |
    !     purpose.                                                    |
    !     --------                                                    |
    !                                                                 |
    !     calculates and adds large-scale tendencies due to           |
    !     large scale advection and subsidence.                       |
    !                                                                 |
    !**   interface.                                                  |
    !     ----------                                                  |
    !                                                                 |
    !             *lstend* is called from *program*.                  |
    !                                                                 |
    !-----------------------------------------------------------------|

    use modglobal, only : lmomsubs, nsv
#if defined(_GPU)
    use modglobal, only : ltempeq, lmoist
    use cudafor
    use modcuda, only: griddim, blockdim, checkCUDA
#else
    use modglobal, only : ib,ie,jb,je,kb,ke,dzh
    use modfields, only : up,vp,thlp,qtp,svp,&
                          whls, u0av,v0av,thl0av,qt0av,sv0av,&
                          dudxls,dudyls,dvdxls,dvdyls,dthldxls,dthldyls,dqtdxls,dqtdyls,dqtdtls
#endif
    implicit none

#if !defined(_GPU)
    integer k,n
    real subs_thl,subs_qt,subs_u,subs_v,subs_sv
#endif

#if defined(_GPU)
    call lstend_cuda<<<griddim,blockdim>>>(lmomsubs, ltempeq, lmoist, nsv)
    call checkCUDA( cudaGetLastError(), 'lstend_cuda' )
#else
    ! if (ltimedep) then
    !   ! call ls
    ! end if
    ! if (myid==0) then
    !   write(*,*) "up before lstend",up(3,3,ke)
    ! end if


    ! 1. DETERMINE LARGE SCALE TENDENCIES
    !    --------------------------------

    ! 1.1 lowest model level above surface : only downward component

    subs_u   = 0.
    subs_v   = 0.
    subs_thl = 0.
    subs_qt  = 0.
    subs_sv  = 0.

    k = kb
    if (whls(k+1).lt.0) then !neglect effect of mean ascending on tendencies at the lowest full level
      subs_thl     = whls(k+1)  *(thl0av(k+1)-thl0av(k))/dzh(k+1) ! tg3315 ils13 bss116 31/07/18 Dales 4.0 multiplies these by 0.5. To reduce subsidence towards the ground? Have removed
      subs_qt      = whls(k+1)  *(qt0av (k+1)-qt0av(k) )/dzh(k+1)
      if(lmomsubs) then
        subs_u  = whls(k+1)  *(u0av  (k+1)-u0av(k)  )/dzh(k+1)
        subs_v  = whls(k+1)  *(v0av  (k+1)-v0av(k)  )/dzh(k+1)
      endif
      do n=1,nsv
        subs_sv =  whls(k+1)  *(sv0av(k+1,n)-sv0av(k,n)  )/dzh(k+1)
        svp(ib:ie,jb:je,kb,n) = svp(ib:ie,jb:je,kb,n)-subs_sv
      enddo
    endif

    thlp(ib:ie,jb:je,k) = thlp(ib:ie,jb:je,k) -u0av(k)*dthldxls(k)-v0av(k)*dthldyls(k)-subs_thl
    qtp(ib:ie,jb:je,k)  = qtp (ib:ie,jb:je,k) -u0av(k)*dqtdxls (k)-v0av(k)*dqtdyls (k)-subs_qt +dqtdtls(k)
    up(ib:ie,jb:je,k)   = up  (ib:ie,jb:je,k) -u0av(k)*dudxls(k)  -v0av(k)*dudyls  (k)-subs_u
    vp(ib:ie,jb:je,k)   = vp  (ib:ie,jb:je,k) -u0av(k)*dvdxls(k)  -v0av(k)*dvdyls  (k)-subs_v


    ! 1.2 other model levels twostream
    do k=kb+1,ke

      if (whls(k+1).lt.0) then   !downwind scheme for subsidence
        subs_thl    = whls(k+1) * (thl0av(k+1) - thl0av(k))/dzh(k+1)
        subs_qt     = whls(k+1) * (qt0av (k+1) - qt0av (k))/dzh(k+1)
        do n=1,nsv
          subs_sv   = whls(k+1)  *(sv0av(k+1,n) - sv0av(k,n))/dzh(k+1)
          svp(ib:ie,jb:je,k,n) = svp(ib:ie,jb:je,k,n)-subs_sv
        enddo
        if(lmomsubs) then
          subs_u   = whls(k+1) * (u0av  (k+1) - u0av  (k))/dzh(k+1)
          subs_v   = whls(k+1) * (v0av  (k+1) - v0av  (k))/dzh(k+1)
        endif
      else !downwind scheme for mean upward motions
        subs_thl    = whls(k) * (thl0av(k) - thl0av(k-1))/dzh(k)
        subs_qt     = whls(k) * (qt0av (k) - qt0av (k-1))/dzh(k)
        do n=1,nsv
          subs_sv   = whls(k) * (sv0av(k,n) - sv0av(k-1,n))/dzh(k)
          svp(ib:ie,jb:je,k,n) = svp(ib:ie,jb:je,k,n)-subs_sv
        enddo
        if(lmomsubs) then
          subs_u   = whls(k) * (u0av  (k) - u0av  (k-1))/dzh(k)
          subs_v   = whls(k) * (v0av  (k) - v0av  (k-1))/dzh(k)
        endif
      endif

      thlp(ib:ie,jb:je,k) = thlp(ib:ie,jb:je,k)-u0av(k)*dthldxls(k)-v0av(k)*dthldyls(k)-subs_thl
      qtp (ib:ie,jb:je,k) = qtp (ib:ie,jb:je,k)-u0av(k)*dqtdxls (k)-v0av(k)*dqtdyls (k)-subs_qt+dqtdtls(k)
      up  (ib:ie,jb:je,k) = up  (ib:ie,jb:je,k)-u0av(k)*dudxls  (k)-v0av(k)*dudyls  (k)-subs_u
      vp  (ib:ie,jb:je,k) = vp  (ib:ie,jb:je,k)-u0av(k)*dvdxls  (k)-v0av(k)*dvdyls  (k)-subs_v

    enddo
#endif
  end subroutine lstend

  !> Relax the upper cells of the domain towards the prescribed profiles.
  subroutine nudge
    use modglobal,  only : kb,ke,lmoist,ltempeq,lnudge,lnudgevel,tnudge,nnudge,nsv
#if defined(_GPU)
    use modglobal,  only : ib,ie,ih,ihc,jb,je,jh,jhc
    use modcuda,    only : up_d,vp_d,thlp_d,qtp_d,svp_d, &
                           u0av_d,v0av_d,thl0av_d,qt0av_d,sv0av_d, &
                           uprof_d,vprof_d,thlprof_d,qtprof_d,svprof_d
#else
    use modfields,  only : thlp,qtp,svp,sv0av,thl0av,qt0av,up,vp,u0av,v0av,uprof,vprof,thlprof,qtprof,svprof
#endif
    implicit none
    integer :: k, n
#if defined(_GPU)
    integer :: i, j
#endif

    if (lnudge .eqv. .false.) return

#if defined(_GPU)
    if (lnudgevel) then
      !$acc parallel loop collapse(3) default(present)
      do k = kb+nnudge, ke
        do j = jb-jh, je+jh
          do i = ib-ih, ie+ih
            up_d(i,j,k) = up_d(i,j,k) - (u0av_d(k) - uprof_d(k)) / tnudge
            vp_d(i,j,k) = vp_d(i,j,k) - (v0av_d(k) - vprof_d(k)) / tnudge
          end do
        end do
      end do
      !$acc end parallel loop
    end if

    if (nsv > 0) then
      !$acc parallel loop collapse(4) default(present)
      do n = 1, nsv
        do k = kb+nnudge, ke
          do j = jb-jhc, je+jhc
            do i = ib-ihc, ie+ihc
              svp_d(i,j,k,n) = svp_d(i,j,k,n) - (sv0av_d(k,n) - svprof_d(k,n)) / tnudge
            end do
          end do
        end do
      end do
      !$acc end parallel loop
    end if

    if (ltempeq) then
      !$acc parallel loop collapse(3) default(present)
      do k = kb+nnudge, ke
        do j = jb-jh, je+jh
          do i = ib-ih, ie+ih
            thlp_d(i,j,k) = thlp_d(i,j,k) - (thl0av_d(k) - thlprof_d(k)) / tnudge
          end do
        end do
      end do
      !$acc end parallel loop
    end if

    if (lmoist) then
      !$acc parallel loop collapse(3) default(present)
      do k = kb+nnudge, ke
        do j = jb-jh, je+jh
          do i = ib-ih, ie+ih
            qtp_d(i,j,k) = qtp_d(i,j,k) - (qt0av_d(k) - qtprof_d(k)) / tnudge
          end do
        end do
      end do
      !$acc end parallel loop
    end if
#else
    if (lnudgevel) then
      do k=kb+nnudge,ke
         up(:,:,k) = up(:,:,k) - (u0av(k) - uprof(k)) / tnudge
         vp(:,:,k) = vp(:,:,k) - (v0av(k) - vprof(k)) / tnudge
      end do
    end if

    do n=1,nsv
      do k=kb+nnudge,ke
        svp(:,:,k,n) = svp(:,:,k,n) - (sv0av(k,n) - svprof(k,n)) / tnudge
      end do
    end do

    if (ltempeq) then
      do k=kb+nnudge,ke
       thlp(:,:,k) = thlp(:,:,k) - (thl0av(k) - thlprof(k)) / tnudge
      end do
    end if !ltempeq

    if (lmoist) then
      do k=kb+nnudge,ke
        qtp(:,:,k) = qtp(:,:,k) - (qt0av(k) - qtprof(k)) / tnudge
      end do
    end if !lmoist
#endif

  end subroutine nudge

  subroutine periodicEBcorr
  ! added by cew216
! ! use a volume sink to counter a  heat/moisture flux from the SEB
! ! sink acts above buildings
  !
  ! use initfac, only :  max_height_index
  !use modglobal, only: ltempeq, lperiodicEBcorr, ib, ie, jb, je, kb, ke, imax, jtot
  use modglobal, only : ltempeq, lmoist, lperiodicEBcorr, ib, ie, jb, je, ke, itot, jtot,&
                          totheatflux,sinkbase, totqflux, &
                          zh, fraction,xlen,ylen,dzf, eps1, &
                          BCtopT, BCtopq, BCtopT_flux, BCtopq_flux
  use modsurfdata, only : wttop, wqtop
#if defined(_GPU)
  use modcuda, only : thlp_d, qtp_d
#else
  use modfields, only : thlp, qtp
#endif
  use modmpi, only : comm3d, mpierr, MY_REAL, MPI_SUM
  !
  integer :: i, j, k
  real :: tot_Tflux, tot_qflux, latent_heat_out,R_theta,R_q, H_proj, E_proj, R_theta_scaled,R_q_scaled, abl_height,phi_theta_t,phi_q_t,sink_depth  !, !tot_qflux !, sink_points
  !
  !write(*,*) 'lperiodicEBcorr ', lperiodicEBcorr
  !write(*,*) 'fraction', fraction
  if (lperiodicEBcorr .eqv. .false.) return

  ! The scalar preamble stays on the host in both builds. totheatflux and
  ! totqflux are host scalars in a GPU run as well - wallfunheat_dir_device
  ! folds the device reduction into them - so the MPI_ALLREDUCE below needs
  ! neither a device pointer nor a CUDA-aware MPI. Only the tendency loops,
  ! which touch whole fields, have anything to gain from the device.
  !
  !call MPI_ALLREDUCE(bctfluxsum,   tot_Tflux,1,MY_REAL,MPI_SUM,comm3d,mpierr)
  !call MPI_ALLREDUCE(bcqfluxsum,   tot_qflux,1,MY_REAL,MPI_SUM,comm3d,mpierr)
  call MPI_ALLREDUCE(totheatflux,tot_Tflux,1,MY_REAL,MPI_SUM,comm3d,mpierr)
  call MPI_ALLREDUCE(totqflux,tot_qflux,1,MY_REAL,MPI_SUM,comm3d,mpierr)
  ! Grylls 2021;  R=(phitop-phibot)/l= -phibot/hABL
  ! Since tot_Tflux = phibot/LxLydeltaV
  ! according to  M if use new tot_Tflux then we have phibot = tot_heatflux/lxly
  ! then define phitop = (1-frac)phibot
  ! R = frac*(phitop-phibot)/l
  ! then needs scaling because of the sink based! code this and comment it.
  !name sinkbase with a k so we now its a vertical index
  !!!! The point is to define phitop phibot and R above the loop so the stuff in the loop looks like the eqns.
  ! Do the same for humidity
  ! This follows the work in Grylls 2021
  H_proj = tot_Tflux/(xlen*ylen) ! [Kms^-1]This is total heat flux in divided by the domain cross section.
  E_proj = tot_qflux/(xlen*ylen)
  sink_depth = zh(ke+1) - zh(sinkbase+1)
  if (abs(fraction) > eps1) then
    abl_height = zh(ke+1)/fraction ! We reverse engineer the ABL height from domain height and fraction
    R_theta = H_proj/abl_height ![Ks^-1] This is the forcing F\theta from Grylls 2021
    R_q = E_proj/abl_height
    ! R is only applied above the canopy, between zh(sinkbase+1) and zh(ke+1), so it is scaled up
    ! by (domain depth)/(sink-layer depth) to keep its vertical integral equal to fraction*H_proj.
    ! This is a ratio of heights, not of level counts: the two agree (ke/(ke-sinkbase)) only on an
    ! equidistant grid, and the level count over- or under-removes heat on a stretched grid.
    R_theta_scaled = R_theta * zh(ke+1)/sink_depth ! [Ks^-1]
    R_q_scaled = R_q * zh(ke+1)/sink_depth
  else
    R_theta_scaled = 0.
    R_q_scaled = 0.
  end if
  !phi_theta_t = 0 ! For debugging the flux profile !(1-fraction)*H_proj! The heat flux out the top of the domain.
  phi_theta_t = (1-fraction)*tot_Tflux/(xlen*ylen*dzf(ke)) ![Ks^-1]
  phi_q_t = (1-fraction)*tot_qflux/(xlen*ylen*dzf(ke))
  ! When a lid flux is active in &BC (BCtopT/BCtopq = flux with non-zero wttop/wqtop), the (1-fraction) share
  ! leaves through the top boundary condition (fluxtop, Grylls 2020 / Wilson 2025 eq. 4.5) and must not be
  ! removed again as a volume term in the top cell.
  if (BCtopT == BCtopT_flux .and. abs(wttop) > eps1) phi_theta_t = 0.
  if (BCtopq == BCtopq_flux .and. abs(wqtop) > eps1) phi_q_t = 0.
  !phi_theta_t = (1-fraction)*H_proj
  !phi_q_t = (1-fraction)*E_proj

   if (ltempeq) then
#if defined(_GPU)
     ! Same two accumulations in the same order as the host branch, so the top
     ! level still receives R_theta_scaled before phi_theta_t.
     !$acc parallel loop collapse(3) default(present)
     do k = sinkbase +1, ke
       do j = jb, je
         do i = ib, ie
           thlp_d(i,j,k) = thlp_d(i,j,k) + R_theta_scaled
         end do
       end do
     end do
     !$acc end parallel loop

     !$acc parallel loop collapse(2) default(present)
     do j = jb, je
       do i = ib, ie
         thlp_d(i,j,ke) = thlp_d(i,j,ke) + phi_theta_t
       end do
     end do
     !$acc end parallel loop
#else
     do k = sinkbase +1 , ke ! Only apply the correction over the volume above the buildings
       do j = jb,je
         do i = ib,ie
           !thlp(i,j,k) = thlp(i,j,k) + fraction*tot_Tflux*(zh(k+1)-zh(k))/(imax*jtot*(zh(ke+1) - zh(max_height_index+1)))
           !thlp(i,j,k) = thlp(i,j,k) - fraction*tot_Tflux/(itot*jtot*(ke-sinkbase)) ! Most recent working version pre M changes cew216 20240112
           thlp(i,j,k) = thlp(i,j,k) + R_theta_scaled
         end do
       end do
     end do
   !end if
  !sensible_heat_out = (1-fraction)*tot_Tflux/(itot*jtot)
    do j = jb,je
      do i = ib,ie
        thlp(i,j,ke) = thlp(i,j,ke) + phi_theta_t
      end do
    end do
#endif
  end if
  !
  !
  !
  if (lmoist) then
#if defined(_GPU)
    !$acc parallel loop collapse(3) default(present)
    do k = sinkbase +1, ke
      do j = jb, je
        do i = ib, ie
          qtp_d(i,j,k) = qtp_d(i,j,k) + R_q_scaled
        end do
      end do
    end do
    !$acc end parallel loop

    !$acc parallel loop collapse(2) default(present)
    do j = jb, je
      do i = ib, ie
        qtp_d(i,j,ke) = qtp_d(i,j,ke) + phi_q_t
      end do
    end do
    !$acc end parallel loop
#else
    ! i innermost (column-major; see #330)
    do k = sinkbase +1,ke ! Only apply the correction over the volume above the buidlings
      do j = jb,je
        do i = ib,ie
          !qtp(i,j,k) = qtp(i,j,k) + fraction*tot_qflux*(zh(k+1)-zh(k))/(imax*jtot*(zh(ke+1) - zh(max_height_index+1)))
          !qtp(i,j,k) = qtp(i,j,k) - fraction*tot_qflux/(itot*jtot*(ke-sinkbase))
          qtp(i,j,k) = qtp(i,j,k) + R_q_scaled
        end do
      end do
    end do
    latent_heat_out = (1-fraction)*tot_qflux/(itot*jtot*(zh(ke+1)-zh(ke)))
    do j = jb,je
      do i = ib,ie
        qtp(i,j,ke) = qtp(i,j,ke) + phi_q_t
      end do
    end do
#endif
  end if
  !
  !write(*,*) 'fraction', fraction
  end subroutine periodicEBcorr


#if defined(_GPU)
  attributes(global) subroutine shiftedPBCs_cuda(ds, itot, xlen, pi)
     use modcuda,   only : ie_d, je_d, ke_d, zstart_d, dyi_d, xh_d, &
                           u0_d, v0_d, w0_d, u0av_d, up_d, vp_d, wp_d, &
                           tidandstride
     implicit none

     integer, value, intent(in) :: itot
     real   , value, intent(in) :: ds, xlen, pi

     integer :: tidx, tidy, tidz, stridex, stridey, stridez
     integer :: i, j, k, ig
     real    :: vs

     call tidandstride(tidx, tidy, tidz, stridex, stridey, stridez)

     do i = tidx, ie_d, stridex
        ig = i + zstart_d(1) - 1 ! global i position
        if (ig > int(itot/2)) then
           do j = tidy, je_d, stridey
              do k = tidz, ke_d, stridez
                 vs = 0.5 * pi * ds / (0.5*xlen) * u0av_d(k) * sin(pi*(xh_d(ig)-xh_d(int(itot/2))) / (0.5*xlen))
                 up_d(i,j,k) = up_d(i,j,k) - vs * (u0_d(i,j,k) - u0_d(i,j-1,k)) * dyi_d
                 vp_d(i,j,k) = vp_d(i,j,k) - vs * (v0_d(i,j,k) - v0_d(i,j-1,k)) * dyi_d
                 wp_d(i,j,k) = wp_d(i,j,k) - vs * (w0_d(i,j,k) - w0_d(i,j-1,k)) * dyi_d
              end do
           end do
        end if
     end do
  end subroutine shiftedPBCs_cuda
#endif

  subroutine shiftedPBCs        ! Nudge the flow in a region near the outlet
      use modglobal, only : ds, itot, xlen, pi
#if defined(_GPU)
      use cudafor
      use modcuda,   only : griddim, blockdim, checkCUDA
#else
      use modglobal, only : ib, ie, jb, je, kb, ke, xh, dyi
      use modfields, only : u0, v0, w0, u0av, up, vp, wp
      use decomp_2d, only : zstart
#endif
      implicit none
      integer :: i, j, k, ig
#if !defined(_GPU)
      integer :: il
      real :: vs
      real, dimension(ib:ie) :: sinfac
#endif

      if (ds > 0) then

#if defined(_GPU)
         call shiftedPBCs_cuda<<<griddim,blockdim>>>(ds, itot, xlen, pi)
         call checkCUDA( cudaGetLastError(), 'shiftedPBCs_cuda' )
#else
         ! ig > itot/2 selects a contiguous local range il..ie; precompute the
         ! i-dependent sine once per column and run i innermost (see #330)
         il = max(ib, int(itot/2) - zstart(1) + 2)
         do i = il,ie
            ig = i + zstart(1) - 1 ! global i position
            sinfac(i) = sin(pi*(xh(ig)-xh(int(itot/2))) / (0.5*xlen))
         end do
         do k = kb,ke
            do j = jb,je
               do i = il,ie
                  vs = 0.5 * pi * ds / (0.5*xlen) * u0av(k) * sinfac(i)
                  up(i,j,k) = up(i,j,k) - vs * (u0(i,j,k) - u0(i,j-1,k)) * dyi
                  vp(i,j,k) = vp(i,j,k) - vs * (v0(i,j,k) - v0(i,j-1,k)) * dyi
                  wp(i,j,k) = wp(i,j,k) - vs * (w0(i,j,k) - w0(i,j-1,k)) * dyi
               end do
            end do
         end do
#endif

      end if
   end subroutine shiftedPBCs

end module modforces
