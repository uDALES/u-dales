!> Stateless stencils for the tkestats budgets. Every routine works on
!! alloc_z-shaped inputs; outputs follow the shape stated per routine.
module tkestats_ops
  implicit none
  private
  public :: pres0_tend, halo_xy
contains

  !> exchange_halo_z plus the periodic wrap that 2decomp skips when a direction has
  !! a single rank: modstartup.f90:100-110 sets periodic_bc only for nprocx/nprocy > 1,
  !! and the solver wraps by hand in modboundary halos (xm_periodic, ym_periodic).
  !! Every tkestats halo fill goes through this routine, never exchange_halo_z directly.
  subroutine halo_xy(a)
    use decomp_2d, only : exchange_halo_z
    use modglobal, only : ib, ie, ih, jb, je, jh, BCxm, BCym, BCxm_periodic, BCym_periodic, &
                          ibrank, ierank, jbrank, jerank
    real, allocatable, intent(inout) :: a(:,:,:)   ! allocatable: keeps the alloc_z bounds
    integer :: m
    call exchange_halo_z(a)
    if (ibrank .and. ierank .and. BCxm == BCxm_periodic) then
      do m = 1, ih
        a(ib-m,:,:) = a(ie+1-m,:,:)
        a(ie+m,:,:) = a(ib-1+m,:,:)
      end do
    end if
    if (jbrank .and. jerank .and. BCym == BCym_periodic) then
      do m = 1, jh
        a(:,jb-m,:) = a(:,je+1-m,:)
        a(:,je+m,:) = a(:,jb-1+m,:)
      end do
    end if
  end subroutine halo_xy

  !> tu,tv,tw (up shape, kb:ke+kh) := -grad p on the interior, as advec?_2nd add it.
  subroutine pres0_tend(p, tu, tv, tw)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, dxi, dyi, dzhi
    real, intent(in)  :: p (ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh)
    real, intent(out) :: tu(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh)
    real, intent(out) :: tv(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh)
    real, intent(out) :: tw(ib-ih:ie+ih, jb-jh:je+jh, kb:ke+kh)
    integer :: i, j, k
    tu = 0.; tv = 0.; tw = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          tu(i,j,k) = -((p(i,j,k) - p(i-1,j,k))*dxi)
          tv(i,j,k) = -((p(i,j,k) - p(i,j-1,k))*dyi)
        end do
      end do
    end do
    do k = kb+1, ke
      do j = jb, je
        do i = ib, ie
          tw(i,j,k) = -((p(i,j,k) - p(i,j,k-1))*dzhi(k))
        end do
      end do
    end do
  end subroutine pres0_tend

end module tkestats_ops
