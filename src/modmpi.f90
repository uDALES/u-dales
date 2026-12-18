!> \file modmpi.f90
!!  Layer to deal with the parallelization.

!>
!!  Layer to deal with the parallelization.
!>
!!  \author Matthieu Pourquie, TU Delft
!!  \par Revision list
!!  \todo Documentation
!!  \todo 2D/3D parallelization
!!  \todo Include interfaces for MPI_ALLREDUCE, MPI_ALLTOALL, MPI_BCAST,
!! MPI_SENDRECV to get rid of pure mpi calls in the code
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



module modmpi
use mpi
implicit none
save
  integer comm3d
  !integer nbrtop
  integer nbrnorth
  !integer nbrbottom
  integer nbrsouth
  integer nbreast
  integer nbrwest
  integer myid
  integer myidx
  integer myidy
  integer nprocs ! Remove
  integer nprocx
  integer nprocy
  integer mpierr
  integer my_real
  real    CPU_program    !end time
  real    CPU_program0   !start time
  logical :: timer_started = .false.
  character(3) :: cmyid
  character(3) :: cmyidx
  character(3) :: cmyidy

#if defined(_GPU)
  !! Device buffers for halo_exchange_device (see there). Grown on demand and
  !! kept for the run: a cudaMalloc per exchange would cost more than the
  !! exchange itself.
  real, device, allocatable, private :: hx_send_e(:), hx_send_w(:), hx_recv_e(:), hx_recv_w(:)
  real, device, allocatable, private :: hy_send_n(:), hy_send_s(:), hy_recv_n(:), hy_recv_s(:)
  integer, private :: hx_capacity = 0, hy_capacity = 0
#endif

  integer            :: comm1dy,      &  ! 1D Cartesian communicator for y-dir
                        comm1dx,      &  ! 1D Cartesian communicator for x-dir
                        myid1dy,      &  ! my process number for comm1dy
                        myid1dx,      &  ! my process number for comm1dx
                        nbrboty,      &  ! my neighbor below in comm1d_y
                        nbrtopy,      &  ! my neighbor above in comm1d_y
                        nbrbotx,      &  ! my neighbor below in comm1d_x
                        nbrtopx          ! my neighbor above in comm1d_x

  integer, parameter :: nprocdims = 2
  integer            :: nproc_total       ! total number of processors

  interface spatial_avg
    module procedure spatial_avg_xy
    module procedure spatial_avg_y
  end interface spatial_avg

contains
  subroutine initmpi
    use decomp_2d_mpi, only : nrank, nproc
    implicit none
    ! integer dims(1)
    ! logical periods(1)
    ! integer periods2(1)

     ! Initialize CPU timer variables
     CPU_program = 0.0
     CPU_program0 = 0.0
     timer_started = .false.

     call MPI_INIT(mpierr)
     MY_REAL = MPI_DOUBLE_PRECISION  !MPI_REAL8 should be the same..
     comm3d = MPI_COMM_WORLD
     call MPI_COMM_RANK( MPI_COMM_WORLD, nrank, mpierr )
     call MPI_COMM_SIZE( MPI_COMM_WORLD, nproc, mpierr )
     myid = nrank
     nprocs = nproc
     write(cmyid,'(i3.3)') myid
! ! Specify the # procs in each direction.
! ! specifying a 0 means that MPI will try to find a useful # procs in
! ! the corresponding  direction,
!
! ! specifying 1 means only 1 processor in this direction, meaning that
! ! we have in fact a grid of (at most) 2 dimensions left. This is used
! ! when we want the array index range in 1 particular direction to be
! ! present on all processors in the grid
!
!     dims(1) = 0
!
!
! ! directions 1 and 2 are chosen periodic
!
!
!     periods(1) = .true.
! ! Soares 20080115
!     periods2(1) = 1
!
! ! find suitable # procs in each direction
!
!     call MPI_DIMS_CREATE( nprocs, 1, dims, mpierr )
!
! ! create the Cartesian communicator, denoted by the integer comm3d
!
!     ! BUG - Thijs, Harm
!     !call MPI_CART_CREATE(MPI_COMM_WORLD, 1, dims, periods,.false., &
!     !                    comm3d, ierr )
!
!     call MPI_CART_CREATE(MPI_COMM_WORLD, 1, dims, periods,.true., &
!                         comm3d, mpierr )
!
! ! Soares 20080115
! !     call MPI_CART_CREATE(MPI_COMM_WORLD, 1, dims, periods2,1, &
! !                         comm3d, mpierr )
!
! ! Get my processor number in this communicator
!
!     call MPI_COMM_RANK( comm3d, myid, mpierr )
!
!
! ! when applying boundary conditions, we need to know which processors
! ! are neighbours in all 3 directions
!
!
! ! these are determined with the aid of the MPI routine MPI_CART_SHIFT,
!
!     call MPI_CART_SHIFT( comm3d, 0,  1, nbrbottom, nbrtop,   mpierr )
!
! ! determine some useful MPI datatypes for sending/receiving data
!
!      write(cmyid,'(i3.3)') myid
!
     ! if(myid==0)then
     !   CPU_program0 = MPI_Wtime()
     ! end if
!
!     write(*,*)'nprocs = ', nprocs
  end subroutine initmpi

  subroutine starttimer

    if(myid==0)then
      CPU_program0 = MPI_Wtime()
      timer_started = .true.
    end if

  end subroutine starttimer

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine exitmpi
    use decomp_2d
    implicit none

    if(myid==0)then
      if (timer_started) then
        CPU_program = MPI_Wtime() - CPU_program0
        write(6,*)'TOTAL CPU time by main time loop = ', CPU_program
      end if
    end if

    !call MPI_Comm_free( comm3d, mpierr )
    !call MPI_FINALIZE(mpierr)
    call decomp_2d_finalize
    call MPI_FINALIZE(mpierr)
  end subroutine exitmpi

  subroutine barrou()
    implicit none
    call MPI_BARRIER(comm3d,mpierr)

  return
  end subroutine barrou

  !> Abort the run from every rank after an error message has been written.
  !!
  !! Call it from every rank, after the reporting rank (normally rank 0) has
  !! written its message to unit 0. The unit is flushed and all ranks meet at a
  !! barrier before MPI_ABORT, so a rank that reaches the abort first cannot kill
  !! the reporting rank before its message is out. Without this the message is
  !! lost whenever another rank wins that race, which happens routinely in
  !! Debug builds.
  subroutine abort_all_ranks(errorcode)
    implicit none
    integer, intent(in) :: errorcode
    flush(0)
    call MPI_BARRIER(comm3d, mpierr)
    call MPI_ABORT(MPI_COMM_WORLD, errorcode, mpierr)
  end subroutine abort_all_ranks


!   subroutine excj( a, sx, ex, sy, ey, sz,ez)
!     implicit none
!
!   integer sx, ex, sy, ey, sz, ez
!   real a(sx:ex, sy:ey, sz:ez)
!   integer iiget, status(MPI_STATUS_SIZE)
!   integer ii, i, k
!   real,allocatable, dimension(:) :: buffj1,buffj2,buffj3,buffj4
!   iiget = (ex - sx + 1)*(ez - sz + 1)
!
!   allocate( buffj1(iiget),&
!             buffj2(iiget),&
!             buffj3(iiget),&
!             buffj4(iiget))
!
!
!
!   if(nbrnorth/=MPI_PROC_NULL)then
!     do k=sz,ez
!     do i=sx,ex
!       ii = i - sx + 1 + (k - sz )*(ex - sx + 1)
!       buffj1(ii) = a(i,ey-1,k)
!     enddo
!     enddo
!   endif
!   call MPI_SENDRECV(  buffj1,  ii    , MY_REAL, nbrnorth, 4, &
!                       buffj2,  iiget , MY_REAL, nbrsouth,  4,      &
!                       comm3d, status, mpierr )
!   if(nbrsouth/=MPI_PROC_NULL)then
!     do k=sz,ez
!     do i=sx,ex
!       ii = i - sx + 1 + (k - sz )*(ex - sx + 1)
!       a(i,sy,k) = buffj2(ii)
!     enddo
!     enddo
!   endif
!
! !   call barrou()
!
!   if(nbrsouth/=MPI_PROC_NULL)then
!     do k=sz,ez
!     do i=sx,ex
!       ii = i - sx + 1 + (k - sz )*(ex - sx + 1)
!       buffj3(ii) = a(i,sy+1,k)
!     enddo
!     enddo
!   endif
!   call MPI_SENDRECV(  buffj3,  ii    , MY_REAL, nbrnorth,  5, &
!                           buffj4,  iiget , MY_REAL, nbrsouth, 5, &
!                           comm3d, status, mpierr )
!   if(nbrnorth/=MPI_PROC_NULL)then
!     do k=sz,ez
!     do i=sx,ex
!       ii = i - sx + 1 + (k - sz )*(ex - sx + 1)
!       a(i,ey,k) = buffj4(ii)
!     enddo
!     enddo
!   endif
!
! !   call barrou()
!   deallocate (buffj1,buffj2,buffj3,buffj4)
!
!   return
!   end subroutine excj

!   ! tg3315 - does some transfer of ghost cell information in the y-direction.
!   ! nbrbottom is cpu below and nbrtop is cpu above
!   ! MPI_PROC_NULL = -2???
!   subroutine excjs( a, sx, ex, sy, ey, sz,ez,ih,jh)
!     implicit none
!   integer sx, ex, sy, ey, sz, ez, ih, jh
!   real a(sx-ih:ex+ih, sy-jh:ey+jh, sz:ez)
!   integer status(MPI_STATUS_SIZE), iiget
!   integer ii, i, j, k
!   real,allocatable, dimension(:) :: buffj1,buffj2,buffj3,buffj4
!   iiget = jh*(ex - sx + 1 + 2*ih)*(ez - sz + 1)
!
!   allocate( buffj1(iiget),&
!             buffj2(iiget),&
!             buffj3(iiget),&
!             buffj4(iiget))
!
!   if(nbrtop/=MPI_PROC_NULL)then
!     ii = 0
!     do j=1,jh
!     do k=sz,ez
!     do i=sx-ih,ex+ih
!       ii = ii + 1
!       buffj1(ii) = a(i,ey-j+1,k) ! tg3315 buffj1 is je-jhc ghost cells on myid
!     enddo
!     enddo
!     enddo
!   endif
!
!   call MPI_SENDRECV(  buffj1,  ii    , MY_REAL, nbrtop, 4, &
!                            buffj2,  iiget , MY_REAL, nbrbottom,  4, &
!                            comm3d, status, mpierr )
!
!   ! tg3315 sends this to nbrtop and pulls buffj2 from nbrbottom! send and receive process that is good for executing chain shifts.
!
!   if(nbrbottom/=MPI_PROC_NULL)then
!     ii = 0
!     do j=1,jh
!     do k=sz,ez
!     do i=sx-ih,ex+ih
!       ii = ii + 1
!       a(i,sy-j,k) = buffj2(ii) ! set the previous ghost cells to buffj2 (last cells of nbrbottom I think)
!     enddo
!     enddo
!     enddo
!   endif
!
! !   call barrou()
!
!   ! repeats this process for other way round
!
!   if(nbrbottom/=MPI_PROC_NULL)then
!     ii = 0
!     do j=1,jh
!     do k=sz,ez
!     do i=sx-ih,ex+ih
!       ii = ii + 1
!       buffj3(ii) = a(i,sy+j-1,k)
!     enddo
!     enddo
!     enddo
!   endif
!   call MPI_SENDRECV(  buffj3,  ii    , MY_REAL, nbrbottom,  5, &
!                           buffj4,  iiget , MY_REAL, nbrtop, 5, &
!                           comm3d, status, mpierr )
!   if(nbrtop/=MPI_PROC_NULL)then
!     ii = 0
!     do j=1,jh
!     do k=sz,ez
!     do i=sx-ih,ex+ih
!       ii = ii + 1
!       a(i,ey+j,k) = buffj4(ii)
!     enddo
!     enddo
!     enddo
!   endif
!
! !   call barrou()
!   deallocate (buffj1,buffj2,buffj3,buffj4)
!
!   return
!   end subroutine excjs

! subroutine exci(a,sx,ex,sy,ey,sz,ez)
!   implicit none
!   integer sx, ex, sy, ey, sz, ez
!   real a(sx:ex, sy:ey, sz:ez)
!   integer status(MPI_STATUS_SIZE)
!   integer ii, i, j, k
!   integer reqe, reqw
!   integer ewsize
!   real,allocatable, dimension(:) :: sende,recve
!   real,allocatable, dimension(:) :: sendw,recvw

! !   Calculate buffer size
!   ewsize = (ey - sy + 1)*(ez - sz + 1)

! !   Allocate send / receive buffers
!   allocate(sende(ewsize),sendw(ewsize))
!   allocate(recve(ewsize),recvw(ewsize))

!   if(nprocx .gt. 1)then
!     !   Send east/west
!     ii = 0
!     do k=sz,ez
!     do j=sy,ey
!       ii = ii + 1
!       sende(ii) = a(ex-i+1,j,k)
!       sendw(ii) = a(sx+i-1,j,k)
!     enddo
!     enddo

!     call MPI_ISEND(sende, ewsize, MY_REAL, nbreast, 6, comm3d, reqe, mpierr)
!     call MPI_ISEND(sendw, ewsize, MY_REAL, nbrwest, 7, comm3d, reqw, mpierr)

!     !   Receive west/east
!     call MPI_RECV(recvw, ewsize, MY_REAL, nbrwest, 6, comm3d, status, mpierr)
!     call MPI_RECV(recve, ewsize, MY_REAL, nbreast, 7, comm3d, status, mpierr)

!     ii = 0
!     do k=sz,ez
!     do j=sy,ey
!       ii = ii + 1
!       a(sx-i,j,k) = recvw(ii)
!       a(ex+i,j,k) = recve(ii)
!     enddo
!     enddo
!   else
!     ! Single processor, make sure the field is periodic
!     do k=sz,ez
!     do j=sy,ey
!       a(sx-i,j,k) = a(ex-i+1,j,k)
!       a(ex+i,j,k) = a(sx+i-1,j,k)
!     enddo
!     enddo
!   endif

!   if(nprocx.gt.1)then
!     call MPI_WAIT(reqe, status, mpierr)
!     call MPI_WAIT(reqw, status, mpierr)
!   endif

!   deallocate (sende, sendw)
!   deallocate (recve, recvw)

!   return
! end subroutine exci

subroutine excis(a,sx,ex,sy,ey,sz,ez,ih,jh)
  implicit none
  integer sx, ex, sy, ey, sz, ez, ih, jh
  real a(sx-ih:ex+ih, sy-jh:ey+jh, sz:ez)
  integer status(MPI_STATUS_SIZE)
  integer ii, i, j, k
  integer reqe, reqw
  integer ewsize
  real,allocatable, dimension(:) :: sende,recve
  real,allocatable, dimension(:) :: sendw,recvw

!   Calculate buffer size
  ewsize = ih*(ey - sy + 1 + 2*jh)*(ez - sz + 1)

!   Allocate send / receive buffers
  allocate(sende(ewsize),sendw(ewsize))
  allocate(recve(ewsize),recvw(ewsize))

  if(nprocx .gt. 1)then
    !   Send east/west
    ii = 0
    do i=1,ih
    do k=sz,ez
    do j=sy-jh,ey+jh
      ii = ii + 1
      sende(ii) = a(ex-i+1,j,k)
      sendw(ii) = a(sx+i-1,j,k)
    enddo
    enddo
    enddo

    call MPI_ISEND(sende, ewsize, MY_REAL, nbreast, 6, comm3d, reqe, mpierr)
    call MPI_ISEND(sendw, ewsize, MY_REAL, nbrwest, 7, comm3d, reqw, mpierr)

    !   Receive west/east
    call MPI_RECV(recvw, ewsize, MY_REAL, nbrwest, 6, comm3d, status, mpierr)
    call MPI_RECV(recve, ewsize, MY_REAL, nbreast, 7, comm3d, status, mpierr)

    ii = 0
    do i=1,ih
    do k=sz,ez
    do j=sy-jh,ey+jh
      ii = ii + 1
      a(sx-i,j,k) = recvw(ii)
      a(ex+i,j,k) = recve(ii)
    enddo
    enddo
    enddo
  else
    ! Single processor, make sure the field is periodic
    do i=1,ih
    do k=sz,ez
    do j=sy-jh,ey+jh
      a(sx-i,j,k) = a(ex-i+1,j,k)
      a(ex+i,j,k) = a(sx+i-1,j,k)
    enddo
    enddo
    enddo
  endif

  if(nprocx.gt.1)then
    call MPI_WAIT(reqe, status, mpierr)
    call MPI_WAIT(reqw, status, mpierr)
  endif

  deallocate (sende, sendw)
  deallocate (recve, recvw)

  return
end subroutine excis

! subroutine excj(a,sx,ex,sy,ey,sz,ez)
!   implicit none
!   integer sx, ex, sy, ey, sz, ez
!   real a(sx:ex, sy:ey, sz:ez)
!   integer status(MPI_STATUS_SIZE)
!   integer ii, i, j, k
!   integer reqn, reqs
!   integer nssize
!   real,allocatable, dimension(:) :: sendn,recvn
!   real,allocatable, dimension(:) :: sends,recvs

! !   Calculate buffer size
!   nssize = (ex - sx + 1)*(ez - sz + 1)

! !   Allocate send / receive buffers
!   allocate(sendn(nssize),sends(nssize))
!   allocate(recvn(nssize),recvs(nssize))

!   if(nprocy .gt. 1)then
!     !   Send north/south
!     ii = 0
!     do k=sz,ez
!     do i=sx,ex
!       ii = ii + 1
!       sendn(ii) = a(i,ey-j+1,k)
!       sends(ii) = a(i,sy+j-1,k)
!     enddo
!     enddo

!     call MPI_ISEND(sendn, nssize, MY_REAL, nbrnorth, 4, comm3d, reqn, mpierr)
!     call MPI_ISEND(sends, nssize, MY_REAL, nbrsouth, 5, comm3d, reqs, mpierr)

!     !   Receive south/north
!     call MPI_RECV(recvs, nssize, MY_REAL, nbrsouth, 4, comm3d, status, mpierr)
!     call MPI_RECV(recvn, nssize, MY_REAL, nbrnorth, 5, comm3d, status, mpierr)

!     ii = 0
!     do k=sz,ez
!     do i=sx,ex
!       ii = ii + 1
!       a(i,sy-j,k) = recvs(ii)
!       a(i,ey+j,k) = recvn(ii)
!     enddo
!     enddo
!   else
!     ! Single processor, make sure the field is periodic
!     do k=sz,ez
!     do i=sx,ex
!       a(i,sy-j,k) = a(i,ey-j+1,k)
!       a(i,ey+j,k) = a(i,sy+j-1,k)
!     enddo
!     enddo
!   endif

!   if(nprocy.gt.1)then
!     call MPI_WAIT(reqn, status, mpierr)
!     call MPI_WAIT(reqs, status, mpierr)
!   endif

!   deallocate (sendn, sends)
!   deallocate (recvn, recvs)

!   return
!   end subroutine excj


subroutine excjs(a,sx,ex,sy,ey,sz,ez,ih,jh)
  implicit none
  integer sx, ex, sy, ey, sz, ez, ih, jh
  real a(sx-ih:ex+ih, sy-jh:ey+jh, sz:ez)
  integer status(MPI_STATUS_SIZE)
  integer ii, i, j, k
  integer reqn, reqs
  integer nssize
  real,allocatable, dimension(:) :: sendn,recvn
  real,allocatable, dimension(:) :: sends,recvs

!   Calculate buffer size
  nssize = jh*(ex - sx + 1 + 2*ih)*(ez - sz + 1)

!   Allocate send / receive buffers
  allocate(sendn(nssize),sends(nssize))
  allocate(recvn(nssize),recvs(nssize))

  if(nprocy .gt. 1)then
    !   Send north/south
    ii = 0
    do j=1,jh
    do k=sz,ez
    do i=sx-ih,ex+ih
      ii = ii + 1
      sendn(ii) = a(i,ey-j+1,k)
      sends(ii) = a(i,sy+j-1,k)
    enddo
    enddo
    enddo

    call MPI_ISEND(sendn, nssize, MY_REAL, nbrnorth, 4, comm3d, reqn, mpierr)
    call MPI_ISEND(sends, nssize, MY_REAL, nbrsouth, 5, comm3d, reqs, mpierr)

    !   Receive south/north
    call MPI_RECV(recvs, nssize, MY_REAL, nbrsouth, 4, comm3d, status, mpierr)
    call MPI_RECV(recvn, nssize, MY_REAL, nbrnorth, 5, comm3d, status, mpierr)

    ii = 0
    do j=1,jh
    do k=sz,ez
    do i=sx-ih,ex+ih
      ii = ii + 1
      a(i,sy-j,k) = recvs(ii)
      a(i,ey+j,k) = recvn(ii)
    enddo
    enddo
    enddo
  else
    ! Single processor, make sure the field is periodic
    do j=1,jh
    do k=sz,ez
    do i=sx-ih,ex+ih
      a(i,sy-j,k) = a(i,ey-j+1,k)
      a(i,ey+j,k) = a(i,sy+j-1,k)
    enddo
    enddo
    enddo
  endif

  if(nprocy.gt.1)then
    call MPI_WAIT(reqn, status, mpierr)
    call MPI_WAIT(reqs, status, mpierr)
  endif

  deallocate (sendn, sends)
  deallocate (recvn, recvs)

  return
  end subroutine excjs

  subroutine slabsum(aver,ks,kf,var,ib,ie,jb,je,kb,ke,ibs,ies,jbs,jes,kbs,kes)
    implicit none

    integer :: ks,kf
    integer :: ib,ie,jb,je,kb,ke,ibs,ies,jbs,jes,kbs,kes
    real    :: aver(ks:kf)
    real    :: var (ib:ie,jb:je,kb:ke)
    real    :: averl(ks:kf)
    real    :: avers(ks:kf)
    integer :: k

    averl       = 0.
    avers       = 0.

    do k=kbs,kes
      averl(k) = sum(var(ibs:ies,jbs:jes,k))
    enddo

    call MPI_ALLREDUCE(averl, avers, kf-ks+1,  MY_REAL, &
                          MPI_SUM, comm3d,mpierr)

    aver = aver + avers

    return
  end subroutine slabsum

  !> Fluid-cell mean of var over each xy plane, reduced across ranks.
  subroutine avexy_ibm(aver,var,ib,ie,jb,je,kb,ke,kh,II,IIs,lnan)
    implicit none

    integer :: ib,ie,jb,je,kb,ke,kh
    real    :: aver(kb:ke+kh)
    real    :: var(ib:ie,jb:je,kb:ke+kh)
    integer :: II(ib:ie,jb:je,kb:ke+kh)
    integer :: IIs(kb:ke+kh)
    real    :: averl(kb:ke+kh)
    real    :: averl_kb_nomask
    integer :: k
    logical :: lnan

    averl       = 0.

    do k=kb,ke+kh
      averl(k) = sum(var(ib:ie,jb:je,k)*II(ib:ie,jb:je,k))
    enddo

    ! Only avexy_ibm_finish uses this, and only when the lowest level is
    ! entirely solid, so it is formed only in that case - as it was when the
    ! substitution lived inside the reduction.
    averl_kb_nomask = 0.
    if ((.not. lnan) .and. (IIs(kb)==0)) then
      averl_kb_nomask = sum(var(ib:ie,jb:je,kb))
    end if

    call avexy_ibm_finish(aver,averl,averl_kb_nomask,kb,ke,kh,IIs,lnan)

    return
  end subroutine avexy_ibm

  !> Reduce per-rank column sums across ranks and divide by the fluid count.
  !!
  !! Split out of avexy_ibm so that the host and the GPU share one owner for
  !! the reduction and for the all-solid lowest level: the device path forms
  !! averl with an OpenACC reduction and then calls this unchanged, so the two
  !! cannot drift apart.
  subroutine avexy_ibm_finish(aver,averl,averl_kb_nomask,kb,ke,kh,IIs,lnan)
    implicit none

    integer :: kb,ke,kh
    real    :: aver(kb:ke+kh)
    real    :: averl(kb:ke+kh)
    real    :: averl_kb_nomask
    integer :: IIs(kb:ke+kh)
    integer :: IId(kb:ke+kh)
    real    :: avers(kb:ke+kh)
    logical :: lnan

    avers       = 0.

    IId = IIs

    ! tg3315 22.03.19 - if not calculating stats and all blocks on lowest layer...
    ! should not be necessary but value at kb is used in modthermo so reasonable value must
    ! be assigned. Potentially should leave as before and only account for in modthermo...
    if ((.not. lnan) .and. (IId(kb)==0)) then
      averl(kb) = averl_kb_nomask
      IId(kb) = IId(ke)
    end if

    call MPI_ALLREDUCE(averl, avers, ke+kh-kb+1,  MY_REAL, &
                          MPI_SUM, comm3d,mpierr)

    where (IId==0)
      aver = -999.
    elsewhere
      aver = avers/IId
    endwhere

    return
  end subroutine avexy_ibm_finish

  subroutine slabsumi(aver,iis,iif,var,ib,ie,jb,je,kb,ke,ibs,ies,jbs,jes,kbs,kes)
    implicit none

    integer :: iis,iif
    integer :: ib,ie,jb,je,kb,ke,ibs,ies,jbs,jes,kbs,kes
    real    :: aver(iis:iif)
    real    :: var (ib:ie,jb:je,kb:ke)
    real    :: averl(iis:iif)
    real    :: avers(iis:iif)
    integer :: i

    averl       = 0.
    avers       = 0.

    do i=ibs,ies
      averl(i) = sum(var(i,jbs:jes,kbs:kes))
    enddo

    call MPI_ALLREDUCE(averl, avers, iif-iis+1,  MY_REAL, &
                          MPI_SUM, comm3d,mpierr)

    aver = aver + avers

    return
  end subroutine slabsumi

  !Could make this so it has cases like if the input is 1,2 or 3D...
  subroutine avey_ibm(aver,var,ib,ie,jb,je,kb,ke,II,IIt)
  implicit none
  integer                 :: ib,ie,jb,je,kb,ke
  real                    :: aver(ib:ie,kb:ke)
  real                    :: avero(ib:ie,kb:ke)
  real                    :: var(ib:ie,jb:je,kb:ke)
  integer                 :: II(ib:ie,jb:je,kb:ke)
  integer                 :: IIt(ib:ie,kb:ke)

  avero = 0.
  aver  = 0.

  avero = sum(var(ib:ie,jb:je,kb:ke)*II(ib:ie,jb:je,kb:ke), DIM=2)

  call MPI_ALLREDUCE(avero(ib:ie,kb:ke), aver(ib:ie,kb:ke), (ke-kb+1)*(ie-ib+1), MY_REAL,MPI_SUM, comm3d,mpierr)

  where (IIt==0)
    aver = -999.
  elsewhere
    aver = aver/IIt
  endwhere

  end subroutine avey_ibm

  
  subroutine spatial_avg_xy(aver,var,kb,ke,II,IIs,lnan)
    implicit none

    real   , intent(out) :: aver(:)
    real   , intent(in)  :: var(:,:,:)
    integer, intent(in)  :: kb, ke
    integer, intent(in)  :: II(:,:,:)
    integer, intent(in)  :: IIs(:)
    logical, intent(in)  :: lnan

    integer, allocatable :: IId(:)
    real,    allocatable :: averl(:)
    real,    allocatable :: avers(:)
    integer :: k, nk
    
    nk = size(aver)

    allocate(averl(kb:nk), avers(kb:nk), IId(kb:nk))
    averl = 0.
    avers = 0.
    IId   = IIs

    do k = kb, nk
      averl(k) = sum(var(:,:,k)*II(:,:,k))
    enddo

    ! tg3315 22.03.19 - if not calculating stats and all blocks on lowest layer...
    ! should not be necessary but value at kb is used in modthermo so reasonable value must
    ! be assigned. Potentially should leave as before and only account for in modthermo...
    if ((.not. lnan) .and. (IId(kb)==0)) then
      averl(kb) = sum(var(:,:,kb))
      IId(kb) = IId(ke)
    end if

    call MPI_ALLREDUCE(averl, avers, nk, MY_REAL, MPI_SUM, comm3d, mpierr)

    where (IId==0)
      aver = -999.
    elsewhere
      aver = avers/IId
    endwhere

    deallocate(averl, avers, IId)
  end subroutine spatial_avg_xy

  subroutine spatial_avg_y(aver,var,II,IIt)
    implicit none
    real,    intent(out) :: aver(:,:)
    real,    intent(in)  :: var(:,:,:)
    integer, intent(in)  :: II(:,:,:)
    integer, intent(in)  :: IIt(:,:)
    real, allocatable    :: avero(:,:)
  
    allocate(avero(size(aver,1), size(aver,2)))
    avero = 0.
    aver  = 0.
  
    avero = sum(var*II, DIM=2)
  
    call MPI_ALLREDUCE(avero, aver, size(aver), MY_REAL, MPI_SUM, comm3d, mpierr)
  
    where (IIt==0)
      aver = -999.
    elsewhere
      aver = aver/IIt
    endwhere

    deallocate(avero)
  end subroutine spatial_avg_y


  subroutine sumy_ibm(sumy,var,ib,ie,jb,je,kb,ke,II)
    ! This routine sums up a variable over the y direction,
    ! only including the fluid cells.
    implicit none
    integer                 :: ib,ie,jb,je,kb,ke
    real                    :: sumy(ib:ie,kb:ke)
    real                    :: sumproc(ib:ie,kb:ke)
    real                    :: var(ib:ie,jb:je,kb:ke)
    integer                 :: II(ib:ie,jb:je,kb:ke)

    sumproc = 0.
    sumy  = 0.

    sumproc = sum(var(ib:ie,jb:je,kb:ke)*II(ib:ie,jb:je,kb:ke), DIM=2)

    call sum_ibm_reduce(sumy, sumproc, (ke-kb+1)*(ie-ib+1))

    end subroutine sumy_ibm

    !> All-reduce a rank-local plane sum over the whole communicator.
    !!
    !! sumy_ibm, sumx_ibm and the device paths in masscorr all end here, so the
    !! element count is written once rather than once per caller.
    subroutine sum_ibm_reduce(total, local, n)
      implicit none
      integer                 :: n
      real                    :: total(n)
      real                    :: local(n)

      call MPI_ALLREDUCE(local, total, n, MY_REAL, MPI_SUM, comm3d, mpierr)

    end subroutine sum_ibm_reduce


    subroutine sumx_ibm(sumx,var,ib,ie,jb,je,kb,ke,II)
     ! This routine sums up a variable over the x direction,
     ! only including the fluid cells.
     implicit none
     integer                 :: ib,ie,jb,je,kb,ke
     real                    :: sumx(jb:je,kb:ke)
     real                    :: sumproc(jb:je,kb:ke)
     real                    :: var(ib:ie,jb:je,kb:ke)
     integer                 :: II(ib:ie,jb:je,kb:ke)

     sumproc = 0.
     sumx  = 0.

     sumproc = sum(var(ib:ie,jb:je,kb:ke)*II(ib:ie,jb:je,kb:ke), DIM=1)

     call sum_ibm_reduce(sumx, sumproc, (ke-kb+1)*(je-jb+1))

     end subroutine sumx_ibm

#if defined(_GPU)
  !> Halo exchange for a device field, packed through contiguous device buffers.
  !!
  !! The GPU build used to hand its device fields to 2DECOMP's halo_exchange,
  !! which describes the halo slabs with MPI vector datatypes. OpenMPI's CUDA
  !! support has no device-side packing for such datatypes: for the x slabs of
  !! a z pencil, whose contiguous pieces are only ih values long, it copied
  !! every piece through the host on its own (24 million copies per step on a
  !! 256^3 case split in x, 120 s per step against 0.2 s on one GPU). Here the
  !! slabs are packed and unpacked on the device with OpenACC loops and the
  !! buffers cross MPI as single contiguous device messages, which CUDA-aware
  !! OpenMPI moves with one transfer each.
  !!
  !! Same contract as 2DECOMP's halo_exchange(a, 3) with levels (ihl, jhl, .):
  !! a is a z-pencil field with ihl halo columns in x and jhl halo rows in y;
  !! every k of the array takes part; x is exchanged first over the full y
  !! extent, then y over the full x extent so the corners are filled. With one
  !! rank in a direction nothing is sent: the periodic copies in modboundary
  !! cover that case, as before. At a non-periodic edge the neighbour is
  !! MPI_PROC_NULL and the halo is left alone, also as before.
  subroutine halo_exchange_device(a, ihl, jhl)
    implicit none
    real, device, intent(inout) :: a(:,:,:)
    integer, intent(in) :: ihl, jhl
    integer :: n1, n2, n3, i, j, k, m, ii, ewsize, nssize
    integer :: req(4), statuses(MPI_STATUS_SIZE, 4)

    n1 = size(a, 1); n2 = size(a, 2); n3 = size(a, 3)

    if (nprocx > 1) then
      ewsize = ihl*n2*n3
      if (ewsize > hx_capacity) then
        if (allocated(hx_send_e)) deallocate(hx_send_e, hx_send_w, hx_recv_e, hx_recv_w)
        allocate(hx_send_e(ewsize), hx_send_w(ewsize), hx_recv_e(ewsize), hx_recv_w(ewsize))
        hx_capacity = ewsize
      end if
      ! Interior columns ihl+1..n1-ihl. The last ihl go east, the first ihl west.
      !$acc parallel loop collapse(3) default(present) private(ii)
      do m = 1, ihl
        do k = 1, n3
          do j = 1, n2
            ii = ((m - 1)*n3 + (k - 1))*n2 + j
            hx_send_e(ii) = a(n1 - ihl - m + 1, j, k)
            hx_send_w(ii) = a(ihl + m, j, k)
          end do
        end do
      end do
      !$acc end parallel loop
      call MPI_IRECV(hx_recv_w, ewsize, MY_REAL, nbrwest, 6, comm3d, req(1), mpierr)
      call MPI_IRECV(hx_recv_e, ewsize, MY_REAL, nbreast, 7, comm3d, req(2), mpierr)
      call MPI_ISEND(hx_send_e, ewsize, MY_REAL, nbreast, 6, comm3d, req(3), mpierr)
      call MPI_ISEND(hx_send_w, ewsize, MY_REAL, nbrwest, 7, comm3d, req(4), mpierr)
      call MPI_WAITALL(4, req, statuses, mpierr)
      !$acc parallel loop collapse(3) default(present) private(ii)
      do m = 1, ihl
        do k = 1, n3
          do j = 1, n2
            ii = ((m - 1)*n3 + (k - 1))*n2 + j
            a(ihl + 1 - m, j, k) = hx_recv_w(ii)
            a(n1 - ihl + m, j, k) = hx_recv_e(ii)
          end do
        end do
      end do
      !$acc end parallel loop
    end if

    if (nprocy > 1) then
      nssize = jhl*n1*n3
      if (nssize > hy_capacity) then
        if (allocated(hy_send_n)) deallocate(hy_send_n, hy_send_s, hy_recv_n, hy_recv_s)
        allocate(hy_send_n(nssize), hy_send_s(nssize), hy_recv_n(nssize), hy_recv_s(nssize))
        hy_capacity = nssize
      end if
      ! Interior rows jhl+1..n2-jhl, over the full x extent including the
      ! x halos just received.
      !$acc parallel loop collapse(3) default(present) private(ii)
      do m = 1, jhl
        do k = 1, n3
          do i = 1, n1
            ii = ((m - 1)*n3 + (k - 1))*n1 + i
            hy_send_n(ii) = a(i, n2 - jhl - m + 1, k)
            hy_send_s(ii) = a(i, jhl + m, k)
          end do
        end do
      end do
      !$acc end parallel loop
      call MPI_IRECV(hy_recv_s, nssize, MY_REAL, nbrsouth, 4, comm3d, req(1), mpierr)
      call MPI_IRECV(hy_recv_n, nssize, MY_REAL, nbrnorth, 5, comm3d, req(2), mpierr)
      call MPI_ISEND(hy_send_n, nssize, MY_REAL, nbrnorth, 4, comm3d, req(3), mpierr)
      call MPI_ISEND(hy_send_s, nssize, MY_REAL, nbrsouth, 5, comm3d, req(4), mpierr)
      call MPI_WAITALL(4, req, statuses, mpierr)
      !$acc parallel loop collapse(3) default(present) private(ii)
      do m = 1, jhl
        do k = 1, n3
          do i = 1, n1
            ii = ((m - 1)*n3 + (k - 1))*n1 + i
            a(i, jhl + 1 - m, k) = hy_recv_s(ii)
            a(i, n2 - jhl + m, k) = hy_recv_n(ii)
          end do
        end do
      end do
      !$acc end parallel loop
    end if

  end subroutine halo_exchange_device
#endif

end module
