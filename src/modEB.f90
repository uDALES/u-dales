!!> \file modEB.f90
!!!  Energy balance on facets
!
!>
!!  \author Ivo Suter
!
!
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
!  Copyright 2006-2021 the uDALES Team.
!
module modEB
  use modglobal
  use mpi

  implicit none
  public :: EB, initEB, intqH, updateGR

  integer :: nstatT=2, nstatEB=8, ncidT, ncidEB, nrecT=0, nrecEB=0
  character(80), allocatable :: ncstatT(:,:), ncstatEB(:,:)
  character(80) :: Tname = "facT.xxx.nc", EBname = 'facEB.xxx.nc'
  character(80),dimension(1,4) :: tncstatT, tncstatEB
  real, allocatable :: varsT(:,:,:), varsEB(:,:)
  real, allocatable :: lwemis(:), lwradj(:), lwirr(:), lwirrold(:) !calclw work arrays
  real, allocatable :: faclwlin(:) !EB: linearised extra emission 4 eps sigma T_n^3 (T_n+1 - T_n) [W/m2]
  logical :: lwwarm = .false. !calclw: facLWin holds a previous solution to start from
  real :: lwrho = -1.
  integer :: lwsteps = 1  !passes over which the calclw iteration contracts by lwrho
  integer, parameter :: radmaxsteps = 16
  integer, parameter :: radmaxiter = 100  !calclw passes before it continues with a WARNING !calclw: contraction factor of the radiosity iteration (set on first call)
  !convergence of the facet radiation exchange, common to longwave (calclw) and
  !shortwave (udprep net_shortwave_reflections): the error of the returned
  !irradiance is below rad_atol + rad_rtol*|irradiance| on every facet
  real, parameter :: rad_rtol = 1.e-3, rad_atol = 0.1 ![-], [W/m2]
  real, parameter :: hcnom = 20. !nominal heat transfer coefficient for the dtEB warning [W/m2K]

  save

contains
  !functions to invert matrices
  pure function matinv3(A) result(B) !pure makes sure that no variable outside the function can possibly be changed
    !! calculates the inverse of a 3×3 matrix.
    real, intent(in) :: A(3, 3) !! matrix
    real             :: B(3, 3) !! inverse matrix
    real             :: detinv

    !inverse determinant of the matrix
    detinv = 1/(A(1, 1)*A(2, 2)*A(3, 3) - A(1, 1)*A(2, 3)*A(3, 2) &
    - A(1, 2)*A(2, 1)*A(3, 3) + A(1, 2)*A(2, 3)*A(3, 1) &
    + A(1, 3)*A(2, 1)*A(3, 2) - A(1, 3)*A(2, 2)*A(3, 1))

    !inverse of the matrix
    B(1, 1) = +detinv*(A(2, 2)*A(3, 3) - A(2, 3)*A(3, 2))
    B(2, 1) = -detinv*(A(2, 1)*A(3, 3) - A(2, 3)*A(3, 1))
    B(3, 1) = +detinv*(A(2, 1)*A(3, 2) - A(2, 2)*A(3, 1))
    B(1, 2) = -detinv*(A(1, 2)*A(3, 3) - A(1, 3)*A(3, 2))
    B(2, 2) = +detinv*(A(1, 1)*A(3, 3) - A(1, 3)*A(3, 1))
    B(3, 2) = -detinv*(A(1, 1)*A(3, 2) - A(1, 2)*A(3, 1))
    B(1, 3) = +detinv*(A(1, 2)*A(2, 3) - A(1, 3)*A(2, 2))
    B(2, 3) = -detinv*(A(1, 1)*A(2, 3) - A(1, 3)*A(2, 1))
    B(3, 3) = +detinv*(A(1, 1)*A(2, 2) - A(1, 2)*A(2, 1))
  end function

  pure function matinv4(A) result(B)
    !! calculates the inverse of a 4×4 matrix.
    real, intent(in) :: A(4, 4) !! matrix
    real             :: B(4, 4) !! inverse matrix
    real             :: detinv

    !inverse determinant of the matrix
    detinv = &
    1/(A(1,1)*(A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,2) &
     - A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))) &
     - A(1,2)*(A(2,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,1) &
     - A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1))) &
     + A(1,3)*(A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(2,2)*(A(3,4)*A(4,1) &
     - A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))) &
     - A(1,4)*(A(2,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))+A(2,2)*(A(3,3)*A(4,1) &
     - A(3,1)*A(4,3))+A(2,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))))

    !inverse of the matrix
    B(1,1) = detinv*(A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,2) &
                            -A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2)))
    B(2,1) = detinv*(A(2,1)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))+A(2,3)*(A(3,1)*A(4,4) &
                            -A(3,4)*A(4,1))+A(2,4)*(A(3,3)*A(4,1)-A(3,1)*A(4,3)))
    B(3,1) = detinv*(A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(2,2)*(A(3,4)*A(4,1) &
                            -A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))
    B(4,1) = detinv*(A(2,1)*(A(3,3)*A(4,2)-A(3,2)*A(4,3))+A(2,2)*(A(3,1)*A(4,3) &
                            -A(3,3)*A(4,1))+A(2,3)*(A(3,2)*A(4,1)-A(3,1)*A(4,2)))
    B(1,2) = detinv*(A(1,2)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))+A(1,3)*(A(3,2)*A(4,4) &
                            -A(3,4)*A(4,2))+A(1,4)*(A(3,3)*A(4,2)-A(3,2)*A(4,3)))
    B(2,2) = detinv*(A(1,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(1,3)*(A(3,4)*A(4,1) &
                            -A(3,1)*A(4,4))+A(1,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1)))
    B(3,2) = detinv*(A(1,1)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(1,2)*(A(3,1)*A(4,4) &
                            -A(3,4)*A(4,1))+A(1,4)*(A(3,2)*A(4,1)-A(3,1)*A(4,2)))
    B(4,2) = detinv*(A(1,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))+A(1,2)*(A(3,3)*A(4,1) &
                            -A(3,1)*A(4,3))+A(1,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))
    B(1,3) = detinv*(A(1,2)*(A(2,3)*A(4,4)-A(2,4)*A(4,3))+A(1,3)*(A(2,4)*A(4,2) &
                            -A(2,2)*A(4,4))+A(1,4)*(A(2,2)*A(4,3)-A(2,3)*A(4,2)))
    B(2,3) = detinv*(A(1,1)*(A(2,4)*A(4,3)-A(2,3)*A(4,4))+A(1,3)*(A(2,1)*A(4,4) &
                            -A(2,4)*A(4,1))+A(1,4)*(A(2,3)*A(4,1)-A(2,1)*A(4,3)))
    B(3,3) = detinv*(A(1,1)*(A(2,2)*A(4,4)-A(2,4)*A(4,2))+A(1,2)*(A(2,4)*A(4,1) &
                            -A(2,1)*A(4,4))+A(1,4)*(A(2,1)*A(4,2)-A(2,2)*A(4,1)))
    B(4,3) = detinv*(A(1,1)*(A(2,3)*A(4,2)-A(2,2)*A(4,3))+A(1,2)*(A(2,1)*A(4,3) &
                            -A(2,3)*A(4,1))+A(1,3)*(A(2,2)*A(4,1)-A(2,1)*A(4,2)))
    B(1,4) = detinv*(A(1,2)*(A(2,4)*A(3,3)-A(2,3)*A(3,4))+A(1,3)*(A(2,2)*A(3,4) &
                            -A(2,4)*A(3,2))+A(1,4)*(A(2,3)*A(3,2)-A(2,2)*A(3,3)))
    B(2,4) = detinv*(A(1,1)*(A(2,3)*A(3,4)-A(2,4)*A(3,3))+A(1,3)*(A(2,4)*A(3,1) &
                            -A(2,1)*A(3,4))+A(1,4)*(A(2,1)*A(3,3)-A(2,3)*A(3,1)))
    B(3,4) = detinv*(A(1,1)*(A(2,4)*A(3,2)-A(2,2)*A(3,4))+A(1,2)*(A(2,1)*A(3,4) &
                            -A(2,4)*A(3,1))+A(1,4)*(A(2,2)*A(3,1)-A(2,1)*A(3,2)))
    B(4,4) = detinv*(A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))+A(1,2)*(A(2,3)*A(3,1) &
                            -A(2,1)*A(3,3))+A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1)))
  end function

  function gaussji(c,d,n) result(a)
    !Linear equation solution by Gauss-Jordan elimination, used to find inverse of matrix c.
    !possibly slow for large "c" (LAPACK better?)
    !c needs to be square and have dimension n
    !c(1:n,1:n) is an input matrix stored in an array of physical dimensions n by n.
    !d(1:n,1:n) is an input matrix containing the n by n identity matrix.
    !On  output, a(1:n,1:n) (and b(1:n,1:n)) are the inverse of c
    !Parameter: NMAX is  the  largest  anticipated  value  of n.

    integer :: n
    real, intent(in) :: c(n,n) !WILL BE OVERWRITTEN!!
    real, intent(in) :: d(n, n)
    real :: a(n,n),b(n,n)
    integer, parameter :: NMAX = 50
    integer :: m, i, icol, irow, j, k, l, ll, indxc(NMAX), indxr(NMAX), ipiv(NMAX)
    !The integer arrays ipiv, indxr, and indxc are  used for bookkeeping  on the pivoting.
    REAL :: big, dum, pivinv
    a=c
    b=d
    m=n
    do j = 1, n
      ipiv(j) = 0
    end do
    do i = 1, n !This  is  the  main  loop  over  the  columns  to  be  reduced.
      big = 0.
      do j = 1, n !This  is  the  outer  loop  of  the  search  for  a  pivot  element.
        if (ipiv(j) .ne. 1) then
          do k = 1, n
            if (ipiv(k) .eq. 0) then
              if (abs(a(j, k)) .ge. big) then
                big = abs(a(j, k))
                irow = j
                icol = k
              endif
              !else if (ipiv(k).gt.1) then
              !pause 'singular matrix in gaussj'
            end if
          end do
        end if
      end do
      ipiv(icol) = ipiv(icol) + 1
      !We  now  have  the  pivot  element,  so  we  interchange  rows,  if  needed,  to  put  the  pivot
      !element  on  the  diagonal.  The  columns  are  not  physically  interchanged,  only  relabeled:
      !indxc(i), the column of the ith pivot element, is the ith column that is reduced, while
      !indxr(i) is  the  row in  which  that  pivot  element  was  originally  located.  If
      !indxr(i) /= indxc(i) there  is  an  implied  column  interchange.  With  this  form  of  bookkeeping,  the
      !solution b's  will  end  up  in  the  correct  order,  and  the  inverse  matrix  will  be  scrambled by  columns
      if (irow .ne. icol) then
        do l = 1, n
          dum = a(irow, l)
          a(irow, l) = a(icol, l)
          a(icol, l) = dum
        end do
        do l = 1, m
          dum = b(irow, l)
          b(irow, l) = b(icol, l)
          b(icol, l) = dum
        enddo
      endif
      !We are now ready to divide the pivot row by the pivot element, located at irow and icol.
      indxr(i) = irow
      indxc(i) = icol
      !if (a(icol,icol).eq.0.) pause 'singular matrix in gaussj'
      pivinv = 1./a(icol, icol)
      a(icol, icol) = 1.
      do l = 1, n
        a(icol, l) = a(icol, l)*pivinv
      end do
      do l = 1, m
        b(icol, l) = b(icol, l)*pivinv
      end do
      do ll = 1, n
        !Next,  we  reduce  the  rows, except for the  pivot  one, of course.
        if (ll .ne. icol) then
          dum = a(ll, icol)
          a(ll, icol) = 0.
          do l = 1, n
            a(ll, l) = a(ll, l) - a(icol, l)*dum
          end do
          do l = 1, m
            b(ll, l) = b(ll, l) - b(icol, l)*dum
          end do
        end if
      end do
    end do
    !This is the end of the main loop over columns of the reduction.
    do l = n, 1, -1
      !It  only  remains  to  unscramble  the  solution  in  view
      !of  the  column  interchanges.  We  do  this  by  in-
      !terchanging pairs of columns in the reverse order
      !that the permutation was built  up.
      if (indxr(l) .ne. indxc(l)) then
        do k = 1, n
          dum = a(k, indxr(l))
          a(k, indxr(l)) = a(k, indxc(l))
          a(k, indxc(l)) = dum
        end do
      end if
    end do
    return
    !And  we  are  done.
  end function gaussji

  subroutine intqH !time integration of heat and latent heat from facets
    use modglobal, only:nfcts, dt, rk3step, lEB
    use initfac, only:fachfsum, fachf, fachfi, facef, facefi, facefsum
    use modmpi, only:myid, comm3d, mpierr, mpi_sum, my_real
    integer :: n

    if (.not. lEB) return

    if (rk3step .eq. 3) then
      !sum over all processors since a facet can be split onto more than one processor
      fachfsum = 0.
      facefsum = 0.
      call MPI_ALLREDUCE(fachf(1:nfcts), fachfsum(1:nfcts), nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)
      call MPI_ALLREDUCE(facef(1:nfcts), facefsum(1:nfcts), nfcts, MY_REAL, MPI_SUM, comm3d, mpierr)

      if (myid == 0) then
        !time summation of total facet heatlux (will be divided by dtEB in EB to get time mean flux)
        do n = 1, nfcts
          fachfi(n) = fachfi(n) + dt*fachfsum(n) !sum up the fluxes over time
          facefi(n) = facefi(n) + dt*facefsum(n)
        end do
      end if
    end if
    fachf = 0.
    fachfsum = 0.
    facefsum = 0.
    facef = 0.
  end subroutine intqH

  subroutine initEB
    !initialise everything necessary to calculate the energy balance
    use modglobal, only:AM, BM,CM,DM,EM,FM,GM, HM, IDM, inAM, bb,w,dumv,Tdash, nfcts,nfaclyrs
    use modmpi, only:myid, comm3d, mpierr, abort_all_ranks
    use modstat_nc,only: open_nc, define_nc,ncinfo,writestat_dims_nc
    use initfac, only: facem, facalb, facets, faccp, facd
    use netcdf, only: nf90_redef, nf90_enddef, nf90_put_att, nf90_get_att, nf90_inq_varid, nf90_global, nf90_noerr
    integer :: j,m,n,nbadem,iret,varid
    logical :: oldfile
    logical :: badem
    character(80) :: convention

    if (.not. lEB) return

    !checks on the facet radiation parameters (facet data live on rank 0)
    badem = .false.
    if (myid == 0) then
      nbadem = count(facem(1:nfcts) < 0. .or. facem(1:nfcts) > 1.)
      if (nbadem > 0) then
        n = findloc(facem(1:nfcts) < 0. .or. facem(1:nfcts) > 1., .true., dim=1)
        write(0, '(A,I0,A,I0,A,I0,A,ES12.4,A)') 'ERROR: ', nbadem, ' facets have a longwave emissivity '// &
          'outside [0, 1] in factypes.inp (first: facet ', n, ', type ', facets(n), ', emissivity ', facem(n), ')'
        badem = .true.
      end if
      !the column scheme needs heat capacity in the outer layer
      nbadem = count(facets(1:nfcts) >= -100 .and. (faccp(1:nfcts, 1) <= 0. .or. facd(1:nfcts, 1) <= 0.))
      if (nbadem > 0) then
        n = findloc(facets(1:nfcts) >= -100 .and. (faccp(1:nfcts, 1) <= 0. .or. facd(1:nfcts, 1) <= 0.), &
                    .true., dim=1)
        write(0, '(A,I0,A,I0,A,I0,A)') 'ERROR: ', nbadem, ' facets with an energy balance have an outer '// &
          'layer without heat capacity (heat capacity or thickness <= 0) in factypes.inp (first: facet ', n, ', type ', facets(n), ')'
        badem = .true.
      end if
      !the albedo turns the absorbed shortwave netsw into Kin and Kout
      nbadem = count(facalb(1:nfcts) < 0. .or. facalb(1:nfcts) > 1.)
      if (nbadem > 0) then
        n = findloc(facalb(1:nfcts) < 0. .or. facalb(1:nfcts) > 1., .true., dim=1)
        write(0, '(A,I0,A,I0,A,I0,A,ES12.4,A)') 'ERROR: ', nbadem, ' facets have a shortwave albedo '// &
          'outside [0, 1] in factypes.inp (first: facet ', n, ', type ', facets(n), ', albedo ', facalb(n), ')'
        badem = .true.
      end if
    end if
    call MPI_BCAST(badem, 1, MPI_LOGICAL, 0, comm3d, mpierr)
    if (badem) call abort_all_ranks(1)
    if (myid == 0) then
      allocate(faclwlin(1:nfcts)); faclwlin = 0.
      call checkdtEB
    end if

    allocate(AM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(inAM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(CM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(bb(1:nfaclyrs+1))
    allocate(BM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(DM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(EM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(FM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(GM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(HM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(IDM(1:nfaclyrs+1,1:nfaclyrs+1))
    allocate(w(1:nfaclyrs+1))
    allocate(dumv(1:nfaclyrs+1))
    allocate(Tdash(1:nfaclyrs+1))

    BM=0.;DM=0.;EM=0.;FM=0.;GM=0.;HM=0.;w=0.;dumv=0.;Tdash=0.;
    AM=0.;inAM=0.;CM=0.;IDM=0.;bb=0.
    do j=1,nfaclyrs+1
      IDM(j,j)=1.0
    end do
    !Fortran is column major, i.e. left dimensions should be iterated first
    ! e.g.  (1,1)->(2,1)->(3,1)->(1,2)->... since they are next to each other on memory
    !first index moves "up and down" second "left and right" (as always)
    m=1; !position along columns
    do j=2,nfaclyrs+1
      AM(j,m)=0.5
      AM(j,m+1)=0.5
      m=m+1
    end do
    AM(1,1)=1.0
    if (nfaclyrs == 3) then
      inAM = matinv4(AM)
      !!alternatively
      !inAM=matinv3(AM)
      !!or
    else
      inAM=gaussji(AM,IDM,nfaclyrs+1)
    end if

    ! write facet temperatures to facT.xxx.nc, and energies to facEB.xxx.nc
    if (lwriteEBfiles) then
      Tname(6:8) = cexpnr
      EBname(7:9) = cexpnr

      allocate(ncstatT(nstatT,4))
      call ncinfo(tncstatT(1,:),'t', 'Time', 's', 'time')
      call ncinfo(ncstatT( 1,:),'T' ,'Temperature', 'K','flt')
      call ncinfo(ncstatT( 2,:),'dTdz','Temperature gradient','K/m','flt' )

      allocate(ncstatEB(nstatEB,4))
      call ncinfo(tncstatEB(1,:),'t', 'Time', 's', 'time')
      !facet radiation in the K_down, K_up, L_down, L_up convention: incident and
      !outgoing fluxes, so K* = Kin - Kout = netsw and L* = LWin - LWout. The
      !terms are those applied over the EB interval ending at the record time:
      !hf, ef are interval means, LWin is evaluated from the facet temperatures
      !at the start of the interval (the previous facT record), and LWout is what
      !the facet itself lost, with its emission linearised about that temperature:
      !eps sigma T_n^4 + 4 eps sigma T_n^3 (T_n+1 - T_n) + (1 - eps) LWin. The
      !other facets received it without the second term (see EB).
      call ncinfo(ncstatEB( 1,:),'netsw', 'Net shortwave', 'W/m^2','ft')
      call ncinfo(ncstatEB( 2,:),'LWin', 'Incoming longwave', 'W/m^2','ft')
      call ncinfo(ncstatEB( 3,:),'LWout', 'Outgoing longwave (emitted + reflected)', 'W/m^2','ft')
      call ncinfo(ncstatEB( 4,:),'hf', 'Sensible heat', 'W/m^2','ft')
      call ncinfo(ncstatEB( 5,:),'ef', 'Latent heat', 'W/m^2','ft')
      call ncinfo(ncstatEB( 6,:),'WGR','Water content', '?','ft')
      call ncinfo(ncstatEB( 7,:),'Kin', 'Incoming shortwave', 'W/m^2','ft')
      call ncinfo(ncstatEB( 8,:),'Kout', 'Outgoing (reflected) shortwave', 'W/m^2','ft')


      if (myid==0) then
        call open_nc(Tname, ncidT, nrecT, nfcts=nfcts, nlyrs=nfaclyrs+1)
        call open_nc(EBname, ncidEB, nrecEB, nfcts=nfcts)
        !an existing file from before uDALES #445 (LWin defined, no convention
        !attribute) holds absorbed longwave without reflections in LWin and
        !emission in LWout: warn, and leave it unstamped so readers can tell
        oldfile = .false.
        if (nf90_inq_varid(ncidEB, 'LWin', varid) == nf90_noerr) then
          iret = nf90_get_att(ncidEB, nf90_global, 'radiation_convention', convention)
          oldfile = (iret /= nf90_noerr)
          if (oldfile) then
            write(*, '(A)') 'WARNING: '//trim(EBname)//' was written before uDALES #445; the records '// &
              'appended now use the Kdown/Kup/Ldown/Lup convention (LWin incoming, LWout emitted + '// &
              'reflected), but the file stays marked as old: udbase and udcomf reject it. '// &
              'Rerun the case from the start, or move the old file aside, to get usable output.'
          end if
        end if
        if (nrecT==0) then
          call define_nc( ncidT, 1, tncstatT)
          call writestat_dims_nc(ncidT)
        end if
        if (nrecEB==0) then
          call define_nc( ncidEB, 1, tncstatEB)
          call writestat_dims_nc(ncidEB)
        end if
        call define_nc( ncidT, nstatT, ncstatT)
        call define_nc( ncidEB, nstatEB, ncstatEB)
        if (.not. oldfile) then
          iret = nf90_redef(ncidEB)
          iret = nf90_put_att(ncidEB, nf90_global, 'radiation_convention', 'Kdown_Kup_Ldown_Lup')
          iret = nf90_enddef(ncidEB)
        end if
      endif !myid==0
    end if

  end subroutine initEB

  subroutine checkdtEB
    !Warn (rank 0) if dtEB exceeds the thermal relaxation time of the outer layer,
    !  tau = C1 d1/(2 (4 eps sigma T^3 + hcnom)).
    !Emission is implicit, but the sensible heat flux from the LES is explicit, so
    !facet temperatures can oscillate when dtEB is well above tau. dtEB is not changed.
    use modglobal, only: nfcts, boltz, dtEB
    use initfac, only: facem, faccp, facd, facT, facets
    integer :: n, nabove, nmin
    real :: tau, taumin

    nabove = 0
    nmin = 0
    taumin = huge(taumin)
    do n = 1, nfcts
      if (facets(n) < -100) cycle
      tau = faccp(n, 1)*facd(n, 1)/(2.*(4.*facem(n)*boltz*facT(n, 1)**3 + hcnom))
      if (dtEB > tau) nabove = nabove + 1
      if (tau < taumin) then
        taumin = tau
        nmin = n
      end if
    end do
    if (nabove > 0) then
      write(*, '(A,G0.4,A,I0,A,G0.4,A,I0,A,I0,A)') 'WARNING: dtEB = ', dtEB, ' s exceeds the thermal relaxation '// &
        'time of the outer layer on ', nabove, ' facets (shortest: ', taumin, ' s, facet ', nmin, ', type ', facets(nmin), ')'
      write(*, '(A)') '         The sensible heat flux is explicit: facet temperatures can oscillate. Consider a smaller dtEB.'
    end if
  end subroutine checkdtEB

  subroutine calclw
    !Longwave exchange between facets and the sky, including multiple reflections.
    !
    !Facets are grey, diffuse (Lambertian) surfaces. The incident longwave
    !(irradiance) L_down and outgoing longwave (radiosity) L_up of facet n satisfy
    !
    !   L_up_n   = eps_n sigma T_n^4 + (1 - eps_n) L_down_n
    !   L_down_n = svf_n L_sky + sum_m F_nm L_up_m
    !
    !with F_nm the view factor from n to m. This is solved by Jacobi iteration
    !L_down <- svf L_sky + F (eps sigma T^4 + M L_down), M = F diag(1 - eps).
    !With rho = max_n (M^p 1)_n < 1 for the smallest p <= radmaxsteps (p = 1
    !unless a facet without sky sees only perfect reflectors), the error is at
    !most rho/(1-rho) times the largest change over the last p passes. It stops
    !when that bound is below rad_atol + rad_rtol*L_down_n on every facet (the
    !criterion udprep uses for shortwave), starting from the previous solution,
    !which changes little between EB steps. It aborts if the reflections do not
    !decay (rho >= 1 for every p). If the bound is not met in radmaxiter passes
    !it continues with the last iterate and prints a WARNING with the bound.
    !On exit facLWin = L_down and facLWout = L_up, so the net longwave of a facet
    !is L* = facLWin - facLWout = eps_n (L_down_n - sigma T_n^4) to within the
    !convergence criterion. EB replaces the facet's own emission in it by its
    !linearisation about T_n; the exchange between facets is always at T_n.
    !Given reciprocity (A_n F_nm = A_m F_mn) and closure (sum_m F_nm + svf_n = 1),
    !   sum_n A_n L*_n = sum_n A_n svf_n (L_sky - L_up_n),
    !i.e. the net longwave gain of the surface is exactly its exchange with the
    !sky. Uniform T with L_sky = sigma T^4 gives L* = 0 on every facet, to
    !within the convergence criterion.
    use modglobal, only:nfcts, boltz, skyLW, nnz, timee
    use initfac, only:facem, svf, facT, facLWin, facLWout, vfsparse, ivfsparse, jvfsparse
    real :: change, bound
    integer :: it, iret, n, nworst
    logical :: converged

    if (.not. allocated(lwemis)) then
      allocate(lwemis(nfcts), lwradj(nfcts), lwirr(nfcts), lwirrold(nfcts))
      !contraction factor rho = max(M^p 1) for the smallest p that gives rho < 1
      lwirr = 1.
      do lwsteps = 1, radmaxsteps
        lwradj = (1. - facem(1:nfcts))*lwirr
        call reflected(lwradj, lwirr)
        lwrho = maxval(lwirr)
        if (lwrho < 1.) exit
      end do
      if (lwrho >= 1.) then
        n = maxloc(lwirr, dim=1)
        write(0, '(A,I0,A,F8.5,A,I0,A)') 'ERROR: calclw: longwave reflections do not decay: facet ', n, &
          ' keeps a fraction ', lwrho, ' after ', radmaxsteps, ' reflections (perfect reflectors, '// &
          'emissivity 0, that see no sky or absorbers)'
        flush(0)
        call MPI_ABORT(MPI_COMM_WORLD, 1, iret)
      end if
    end if

    lwemis = facem(1:nfcts)*boltz*facT(1:nfcts, 1)**4

    if (lwwarm) then
      lwirr = facLWin(1:nfcts)
    else
      call irradiance(lwemis, lwirr)
    end if
    converged = .false.
    change = 0.
    nworst = 1
    lwirrold = lwirr  !iterate lwsteps passes back
    do it = 1, radmaxiter
      lwradj = lwemis + (1. - facem(1:nfcts))*lwirr
      call irradiance(lwradj, lwirr)
      if (mod(it, lwsteps) /= 0) cycle
      nworst = maxloc(abs(lwirr - lwirrold), dim=1)
      change = abs(lwirr(nworst) - lwirrold(nworst))
      lwirrold = lwirr
      bound = lwrho/(1. - lwrho)*change
      if (bound <= rad_atol + rad_rtol*minval(abs(lwirr))) then
        converged = .true.
        exit
      end if
    end do
    if (.not. converged) then
      write(*, '(A,F12.2,A,I0,A,ES10.3,A,I0,A)') 'WARNING: calclw at t = ', timee, &
        ' s: longwave radiosity not converged after ', radmaxiter, ' iterations; error bound ', &
        bound, ' W/m2, largest change on facet ', nworst, '; continuing'
    end if

    !One more pass: L_up from the converged L_down, then L_down from exactly
    !that L_up. Each facet then receives exactly what the others send, so the
    !facet-sky budget closes to round-off whatever the tolerance, and both
    !stay within the criterion of the exact solution.
    lwradj = lwemis + (1. - facem(1:nfcts))*lwirr
    call irradiance(lwradj, lwirr)
    facLWin(1:nfcts) = lwirr
    facLWout(1:nfcts) = lwradj
    lwwarm = .true.

  contains

    subroutine irradiance(j, i)
      !irradiance I = svf L_sky + F J
      real, intent(in) :: j(:)
      real, intent(out) :: i(:)

      call reflected(j, i)
      i = i + svf(1:nfcts)*skyLW
    end subroutine irradiance

    subroutine reflected(j, i)
      !irradiance from the facets alone, I = F J
      real, intent(in) :: j(:)
      real, intent(out) :: i(:)
      integer :: n

      i = 0.
      do n = 1, nnz
        i(ivfsparse(n)) = i(ivfsparse(n)) + vfsparse(n)*j(jvfsparse(n))
      end do
    end subroutine reflected

  end subroutine calclw


  subroutine updateGR
    !updates soil and vegetation resistance to evaporation
    !updates soil moisture
    !
    ! based on ERA40 surface scheme
    ! van den Hurk 2000
    ! plants
    ! E = max(0,vegetation% * rhoa * (qa-qsat(TGR)) * 1/(rc+ra)) !no dew!!
    ! rc=rsmin/LAI*f1(K)*f2(WGS)*f3(D)*f4(T)
    ! ra,qa,qsat
    ! f3(D) is 1 for small plants
    ! bare soil
    ! E = max(0,(1-vegetation%) * rhoa * (qa-qsat(TGR)*hu) * (1/(rs+ra))

    use modglobal, only:nfcts, rlv, rlvi, wfc, wwilt, rsmin, GRLAI, tEB, rsmax, lconstW
    use modfields, only:rhof
    use initfac, only:netSW, fachurel, faclGR, facwater, facwsoil, facf, facT, facefi, facqsat, facd, faca, fack, &
                      facet_saturation_humidity

    integer :: n
    do n = 1, nfcts

      if (faclGR(n)) then
        !facefi is actually the accumulated moisture flux, has to be converted to energy flux to calculate temperature
        !yet actually the moisture flux is needed for water budget, i.e. currently many operations cancel each other e.g. X*Lv/Lv
        !facefi is the sum over all gridcells of a facet, thus has to be averaged by dividing by number of cells in that facet
        !units of facefi are kgW/kgA*m/s; the air density is that of the level the facet exchanges with (rhof(fack))
        facefi(n) = facefi(n)/tEB/faca(n)*rhof(fack(n))*rlv !mean heat flux since last EB calculation (time average)

        if (.not. lconstW) then !remove water from soil
          facwsoil(n) = max(facwsoil(n) + facefi(n)*tEB*rlvi/facd(n, 1), 0.) !ils13, careful this assumes water only being present in the first layer!!!
        end if

        !update canopy resistance used in wf_gr
        fachurel(n) = max(min(1.0, 0.5*(1.0 - cos(3.14159*facwsoil(n)/wfc))), 0.) !relative humidity above soil
        facf(n, 1) = 1./min(1.0, (0.004*netSW(n) + 0.05)/(0.81*(0.004*netSW(n) + 1))) !f1
        facf(n, 2) = 1./min(max(0.001, (facwsoil(n) - wwilt)/(wfc - wwilt)), 1.0) !f2
        !f3 drops out because it is for high vegetation only
        facf(n, 3) = 1./max((1 - 0.0016*(298-facT(n, 1))**2), 0.001) !f4
        !store resistance for plants
        facf(n, 4) = min(rsmin/GRLAI*facf(n, 1)*facf(n, 2)*facf(n, 3), rsmax)
        !store resistance for soil
        facf(n, 5) = min(rsmin*facf(n, 2), rsmax)
        facqsat(n) = facet_saturation_humidity(n)

      else if (facwater(n)) then
        !water body: same conversion of the accumulated moisture flux to a mean
        !energy flux; the surface stays saturated at the current skin
        !temperature and needs no resistance or soil-moisture bookkeeping
        facefi(n) = facefi(n)/tEB/faca(n)*rhof(fack(n))*rlv
        facqsat(n) = facet_saturation_humidity(n)
      end if
    end do

  end subroutine updateGR

  subroutine EB
    !calculates the energy balance for every facet
    use modglobal, only: nfcts, boltz, tEB, BM,CM,DM,EM,FM,GM,HM, inAM, bb,w, dumv, timee, dtEB, tnextEB, rk3step, cp, lEB, lwriteEBfiles,nfaclyrs
    use modfields, only: rhof
    use initfac, only: faclam, faccp, facem, netsw, fachfi, facT, facLWin, facLWout, facalb, faca,facefi,facf,facets,facTdash,facqsat,facwsoil,facf,fachurel,facd,fack
    use modmpi, only: myid, comm3d, mpierr, MY_REAL
    use modstat_nc, only : writestat_nc, writestat_1D_nc, writestat_2D_nc
    real  :: ca = 0., cb = 0.
    real  :: dlw, Tn !d(emission)/dT at Tn [W/m2K], surface temperature at the start of the step
    integer :: n, m,i,j

    if (.not. (lEB)) return
    !calculate latent heat flux from vegetation and soil
    call intqH
    !calculate energy balance, update facet temperature and soil moisture
    if ((rk3step .eq. 3) .and. (timee .ge. tnextEB)) then

      if (myid .eq. 0) then
        tEB = timee - tEB !time since last calculation of energy balance
        !write (*, *) "doing EB, time since last EB:", tEB

        !calculate time mean, facet area mean latent heat flux and update green roof
        !ILS13 02.05.18 ABOUT updateGR: convert latent heatflux E properly should be done before temperature calculatation. BUT the rest of updateGR should be done after!
        !update green roof
        call updateGR

        !get longwave fluxes for all facets
        call calclw

        !get time mean, facet area mean sensible heat flux
        do n = 1, nfcts
          fachfi(n) = fachfi(n)/tEB/faca(n)*rhof(fack(n))*cp !mean heat flux since last EB calculation (time average)
          !since fachf is the sum over all cells making up a facet we need to divide by the number of cells; the air density
          !of the level the facet exchanges with (rhof(fack)) converts to W/m2
        end do

        !solve the system:
        !see Suter 2018
        !A * T'= bb + B * T,   where T' = dT/dz
        !C * d/dtT + D d/dtT'= e * T'
        !
        !-> T(n+1)=(F-G*dt)^-1*(F*T+w*dt)
        !where F=(C + D*A^-1*B), G=(E*A^-1*B), w=(E*A^-1*bb)
        !
        !The first row of A*T' = bb + B*T is the surface energy balance
        !  -lambda T'_1 = K* + eps L_down - eps sigma T_n+1^4 + H + E.
        !Backward Euler with the facet's own emission linearised about the surface
        !temperature T_n at the start of the step (Taylor expansion),
        !  eps sigma T_n+1^4 ~ eps sigma T_n^4 + 4 eps sigma T_n^3 (T_n+1 - T_n)
        !                    = -3 eps sigma T_n^4 + 4 eps sigma T_n^3 T_n+1,
        !and with facLWin - facLWout = eps L_down - eps sigma T_n^4 from calclw:
        !  bb(1)   = -(K* + facLWin - facLWout + 4 eps sigma T_n^4 + H + E)/lambda
        !  BM(1,1) =  4 eps sigma T_n^3/lambda
        !(facLWin - facLWout + eps sigma T_n^4 is the absorbed longwave eps L_down,
        !the other 3 eps sigma T_n^4 the constant part of the linearised emission).
        !BM(1,1) enters G and T'(n+1), not F: F*T is the heat stored in the column,
        !which leaves out the change of T'_1 for all surface fluxes. Including it
        !for the emission alone adds a spurious heat capacity, of order the
        !radiative Biot number 4 eps sigma T^3 d/lambda, that does not vanish for
        !small time steps.
        !
        !Accepted imbalance: the other facets and the sky receive eps sigma T_n^4
        !(calclw), but the facet loses faclwlin = 4 eps sigma T_n^3 (T_n+1 - T_n)
        !more. The net longwave of all facets therefore differs from their exchange
        !with the sky by sum_n A_n faclwlin_n in each step.
        !Absorbed longwave, H (from the LES) and E stay explicit.


        do n = 1, nfcts
          if (facets(n) < -100) cycle

          !calculate wallflux and update surface temperature
          !! define time dependent fluxes
          !part of the net surface flux that does not depend on T_n+1 (see above)
          Tn = facT(n, 1)
          dlw = 4.*facem(n)*boltz*Tn**3
          bb(1) = -(netsw(n) + facLWin(n) - facLWout(n) + dlw*Tn + fachfi(n) + facefi(n))/faclam(n, 1)

          !!define the matrices to solve wall heat flux
          !! CREATE MATRICES BASED ON WALL PROPERTIES
          i=1;m=0; !position along columns, placeholder for layerindex since only 3 layers implemented (initfac.f90)
          do j=1,nfaclyrs
            m=j  !!CARE!!! ONLY 3 LAYERS ARE CURRENTLY BEING READ FROM INPUT FILES. PROPERTIES OF LAYER 3 ARE USED FOR SUBSEQUENT LAYERS!!!
            ca=1./facd(n,m)
            BM(j+1,i)=-ca
            BM(j+1,i+1)=ca
            EM(j,i)=-faclam(n,m)
            EM(j,i+1)=faclam(n,m+1)
            cb=faccp(n,m)*facd(n,m)/2.
            CM(j,i)=cb
            CM(j,i+1)=cb
            ca=faccp(n,m)*facd(n,m)**2/12.
            DM(j,i)=ca
            DM(j,i+1)=-ca
            i=i+1
          end do
          CM(nfaclyrs+1,nfaclyrs+1)=1.
          BM(1,1) = 0. !not in the storage matrix F, see above


          w = matmul(EM, matmul(inAM,bb))*tEB !easier than loop and sum
          HM = matmul(inAM,BM)
          FM = CM + matmul(DM,HM)
          BM(1,1) = dlw/faclam(n, 1) !implicit part of the linearised emission
          GM = matmul(EM,matmul(inAM,BM))
          HM = FM-GM*tEB
          if (nfaclyrs == 3) then
            GM = matinv4(HM)
          else
            GM = gaussji(HM,IDM,nfaclyrs+1)
          end if
          !instead of inverting matrix HM and multiplying by GM (=HM^-1) it would be waster to do a  left matrix division HM\x is faster than (HM^-1)*x
          dumv = matmul(GM, (matmul(FM,facT(n,:))+w))

          facT(n, :) = dumv
          faclwlin(n) = dlw*(facT(n, 1) - Tn)
          !calculate Temperature gradient dT/dz=>Tdash so we can output it
          !ground heat flux = lambda dT/dz
          w = matmul(BM, dumv)
          facTdash(n, :) = matmul(inAM, (bb + w))

          !end if
        end do

        if (lwriteEBfiles) then
          if (myid == 0) then
            allocate(varsT(nfcts,nfaclyrs+1,nstatT))
            varsT(:,:,1) = facT(1:nfcts,1:nfaclyrs+1)
            varsT(:,:,2) = facTdash(1:nfcts,1:nfaclyrs+1)
            call writestat_nc(ncidT,1,tncstatT,(/timee/),nrecT,.true.)
            call writestat_2D_nc(ncidT,nstatT,ncstatT,varsT,nrecT,nfcts,nfaclyrs+1)
            deallocate(varsT)

            allocate(varsEB(nfcts,nstatEB))
            varsEB(:,1) = netsw(1:nfcts)
            varsEB(:,2) = facLWin(1:nfcts)
            varsEB(:,3) = facLWout(1:nfcts) + faclwlin(1:nfcts) !lost by the facet
            varsEB(:,4) = fachfi(1:nfcts)
            varsEB(:,5) = facefi(1:nfcts)
            varsEB(:,6) = facwsoil(1:nfcts)
            !incident and reflected shortwave from the absorbed netsw = (1-alb) K_down
            where (facalb(1:nfcts) < 1.)
              varsEB(:,7) = netsw(1:nfcts)/(1. - facalb(1:nfcts))
            elsewhere
              varsEB(:,7) = 0.
            end where
            varsEB(:,8) = varsEB(:,7) - netsw(1:nfcts)
            call writestat_nc(ncidEB,1,tncstatEB,(/timee/),nrecEB,.true.)
            call writestat_1D_nc(ncidEB,nstatEB,ncstatEB,varsEB,nrecEB,nfcts)
            deallocate(varsEB)

          end if !myid
        end if

        tEB = timee !set time of last calculation of energy balance to current time
        tnextEB = NINT((timee + dtEB))*1.0  !rounded to nearest integer  (e.g. if current time is 10.013s and dtEb=10s, then the next energy balance will be calculated at t>=20s)
        !write (*, *) "time, time next EB", timee, tnextEB

        do n = 1, nfcts
          fachfi(n) = 0.
          facefi(n) = 0.
        end do
      end if !myid==0

      !write (*, *) "bcasting facT"
      call MPI_BCAST(facT(1:nfcts, 1:nfaclyrs+1), (nfaclyrs+1)*nfcts, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(tnextEB, 1, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(facqsat(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(facf(1:nfcts, 1:5), nfcts*5, MY_REAL, 0, comm3d, mpierr)
      call MPI_BCAST(fachurel(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
      !call MPI_BCAST(facwsoil(1:nfcts), nfcts, MY_REAL, 0, comm3d, mpierr)
    end if !time>tnextEB

  end subroutine EB

end module modEB
