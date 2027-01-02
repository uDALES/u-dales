!> \file modbasestate.f90
!! Hydrostatic base state of the thermodynamics, derived from the initial profiles and ps.
!>
!! A fixed column (thl_b, qt_b, thv_b, pressure and Exner function), built once per start
!! (cold, warm and lstratstart) from the thl and qt profiles of prof.inp and the pressure ps.
!! It is the first guess of the Exner function in modthermodynamics:diagfld, and the value
!! that slab means take at levels without fluid cells, where a horizontal average does not
!! exist. The evolving slab means carry the state of the run everywhere else.
!!
!! ps is the pressure at zh(kps), the bottom of the lowest level that holds fluid cells.
!! kps = kb and zh(kb) = 0 unless solid geometry covers the whole domain floor.
!!
!! See docs/udales-base-state.md.
!  This file is part of uDALES.
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
module modbasestate
   implicit none
   save
   private
   public :: initbasestate, exitbasestate
   public :: ps, kps, thl_b, qt_b, thv_b, thvh_b, pf_b, ph_b, exnf_b, exnh_b

   real              :: ps = 101325. !< pressure at the bottom face of level kps (&PHYSICS) [Pa]
   integer           :: kps = 1    !< level of the pressure anchor: the lowest level with fluid cells
   real, allocatable :: thl_b(:)   !< base-state liquid water potential temperature, full levels [K]
   real, allocatable :: qt_b(:)    !< base-state total specific humidity, full levels [kg/kg]
   real, allocatable :: thv_b(:)   !< base-state virtual potential temperature, full levels [K]
   real, allocatable :: thvh_b(:)  !< base-state virtual potential temperature, half levels [K]
   real, allocatable :: pf_b(:)    !< base-state hydrostatic pressure, full levels [Pa]
   real, allocatable :: ph_b(:)    !< base-state hydrostatic pressure, half levels [Pa]
   real, allocatable :: exnf_b(:)  !< base-state Exner function, full levels [-]
   real, allocatable :: exnh_b(:)  !< base-state Exner function, half levels [-]

contains

   !> Build the base state from the thl and qt profiles at the full levels kb:ke.
   !! The discrete hydrostatic integration is that of modthermodynamics:fromztop, so a run
   !! whose slab means equal these profiles has this pressure column.
   subroutine initbasestate(thlprof, qtprof)
      use modglobal,   only : kb, ke, kh, zf, zh, dzf, dzh, grav, cp, rd, rv, pref0
      use modfields,   only : IIcs
      use modmpi,      only : myid
      implicit none
      real, intent(in) :: thlprof(kb:ke), qtprof(kb:ke)
      real    :: rdocp, thlh, qth
      integer :: k

      rdocp = rd/cp

      if (.not. allocated(thl_b)) then
         allocate (thl_b(kb:ke+kh), qt_b(kb:ke+kh), thv_b(kb:ke+kh), thvh_b(kb:ke+kh))
         allocate (pf_b(kb:ke+kh), ph_b(kb:ke+kh), exnf_b(kb:ke+kh), exnh_b(kb:ke+kh))
      end if

      thl_b(kb:ke) = thlprof
      qt_b(kb:ke)  = qtprof
      thl_b(ke+1:ke+kh) = thlprof(ke)
      qt_b(ke+1:ke+kh)  = qtprof(ke)
      thv_b = thl_b*(1.+(rv/rd - 1.)*qt_b)   ! no liquid water in the base state

      ! half levels as in fromztop: thl and qt interpolated, then thv
      thvh_b(kb) = thv_b(kb)
      do k = kb + 1, ke + kh
         thlh = (thl_b(k)*dzf(k-1) + thl_b(k-1)*dzf(k))/(2.*dzh(k))
         qth  = (qt_b(k)*dzf(k-1) + qt_b(k-1)*dzf(k))/(2.*dzh(k))
         thvh_b(k) = thlh*(1.+(rv/rd - 1.)*qth)
      end do

      ! The anchor is the lowest level with fluid cells. Without the fluid-cell counts (unit
      ! tests that run before initfields) it is the domain bottom.
      kps = kb
      if (allocated(IIcs)) then
         do k = kb, ke
            if (IIcs(k) > 0) then
               kps = k
               exit
            end if
         end do
      end if

      ! ps at zh(kps); upward from there. p**(rd/cp) is linear in height over a layer of
      ! constant thv, so each step is exact for the piecewise-constant profile.
      ph_b(kps) = ps
      pf_b(kps) = (ps**rdocp - grav*(pref0**rdocp)*(zf(kps) - zh(kps))/(cp*thv_b(kps)))**(1./rdocp)
      do k = kps + 1, ke + kh
         pf_b(k) = (pf_b(k-1)**rdocp - grav*(pref0**rdocp)*dzh(k)/(cp*thvh_b(k)))**(1./rdocp)
         ph_b(k) = (ph_b(k-1)**rdocp - grav*(pref0**rdocp)*dzf(k-1)/(cp*thv_b(k-1)))**(1./rdocp)
      end do

      ! Levels below the anchor hold no fluid. The same steps taken downward continue the
      ! column there; nothing in the flow depends on these values.
      do k = kps - 1, kb, -1
         pf_b(k) = (pf_b(k+1)**rdocp + grav*(pref0**rdocp)*dzh(k+1)/(cp*thvh_b(k+1)))**(1./rdocp)
         ph_b(k) = (ph_b(k+1)**rdocp + grav*(pref0**rdocp)*dzf(k)/(cp*thv_b(k)))**(1./rdocp)
      end do

      exnf_b = (pf_b/pref0)**rdocp
      exnh_b = (ph_b/pref0)**rdocp

      if (myid == 0) then
         write (*, '(A,F8.3,A,F10.1,A,F9.3,A,I0,A)') ' Base state: thv = ', thv_b(kps), &
            ' K, ps = ', ps, ' Pa at z = ', zh(kps), ' m (k = ', kps, ', lowest level with fluid cells)'
      end if
   end subroutine initbasestate

   subroutine exitbasestate
      implicit none
      if (allocated(thl_b)) deallocate (thl_b, qt_b, thv_b, thvh_b, pf_b, ph_b, exnf_b, exnh_b)
   end subroutine exitbasestate

end module modbasestate
