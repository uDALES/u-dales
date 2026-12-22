!> Stateless stencils for the tkestats budgets. Every routine works on
!! alloc_z-shaped inputs; outputs follow the shape stated per routine.
module tkestats_ops
  implicit none
  private
  public :: pres0_tend, halo_xy, face_dot_centre, face_to_centre, &
            raw_products, pair_u, pair_v, pair_w, sgs_flux, div_centre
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

  !> c := sum over components of the face-to-centre average of the FACE PRODUCT a*b.
  !! The product is formed on the face (where a and b both live) and only then
  !! averaged: never interpolate a or b alone. Needs a,b valid at ie+1, je+1, ke+1.
  !! Explicit-shape dummies keep the alloc_z bounds (never assumed-shape).
  subroutine face_dot_centre(au, bu, av, bv, aw, bw, c)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    real, dimension(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh), intent(in)  :: au, bu, av, bv, aw, bw
    real, dimension(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh), intent(out) :: c
    integer :: i, j, k
    c = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          c(i,j,k) = 0.5*(au(i,j,k)*bu(i,j,k) + au(i+1,j,k)*bu(i+1,j,k)) &
                   + 0.5*(av(i,j,k)*bv(i,j,k) + av(i,j+1,k)*bv(i,j+1,k)) &
                   + 0.5*(aw(i,j,k)*bw(i,j,k) + aw(i,j,k+1)*bw(i,j,k+1))
        end do
      end do
    end do
  end subroutine face_dot_centre

  !> c := sum of face-to-centre averages of face fields fu, fv, fw.
  subroutine face_to_centre(fu, fv, fw, c)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    real, dimension(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh), intent(in)  :: fu, fv, fw
    real, dimension(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh), intent(out) :: c
    integer :: i, j, k
    c = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          c(i,j,k) = 0.5*(fu(i,j,k) + fu(i+1,j,k)) + 0.5*(fv(i,j,k) + fv(i,j+1,k)) &
                   + 0.5*(fw(i,j,k) + fw(i,j,k+1))
        end do
      end do
    end do
  end subroutine face_to_centre

  !> Neighbour products of one sample (ADDED to the sums). Box: ib-1:ie+1 etc.
  subroutine raw_products(u, v, w, puu, pvv, pww, puv, puw, pvw)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh
    real, intent(in) :: u(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh), v(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh), &
                        w(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh)
    real, intent(inout), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,3) :: puu, pvv, pww
    real, intent(inout), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,4) :: puv, puw, pvw
    integer :: i, j, k
    do k = kb-1, ke+1
      do j = jb-1, je+1
        do i = ib-1, ie+1
          if (i <= ie) then
            puu(i,j,k,1) = puu(i,j,k,1) + u(i,j,k)*u(i+1,j,k)
            pvv(i,j,k,1) = pvv(i,j,k,1) + v(i,j,k)*v(i+1,j,k)
            pww(i,j,k,1) = pww(i,j,k,1) + w(i,j,k)*w(i+1,j,k)
          end if
          if (j <= je) then
            puu(i,j,k,2) = puu(i,j,k,2) + u(i,j,k)*u(i,j+1,k)
            pvv(i,j,k,2) = pvv(i,j,k,2) + v(i,j,k)*v(i,j+1,k)
            pww(i,j,k,2) = pww(i,j,k,2) + w(i,j,k)*w(i,j+1,k)
          end if
          if (k <= ke) then
            puu(i,j,k,3) = puu(i,j,k,3) + u(i,j,k)*u(i,j,k+1)
            pvv(i,j,k,3) = pvv(i,j,k,3) + v(i,j,k)*v(i,j,k+1)
            pww(i,j,k,3) = pww(i,j,k,3) + w(i,j,k)*w(i,j,k+1)
          end if
          if (i >= ib .and. j >= jb) then          ! xy-edge (i,j)
            puv(i,j,k,1) = puv(i,j,k,1) + u(i,j,k)  *v(i,j,k)
            puv(i,j,k,2) = puv(i,j,k,2) + u(i,j,k)  *v(i-1,j,k)
            puv(i,j,k,3) = puv(i,j,k,3) + u(i,j-1,k)*v(i,j,k)
            puv(i,j,k,4) = puv(i,j,k,4) + u(i,j-1,k)*v(i-1,j,k)
          end if
          if (i >= ib .and. k >= kb) then          ! xz-edge (i,k)
            puw(i,j,k,1) = puw(i,j,k,1) + u(i,j,k)  *w(i,j,k)
            puw(i,j,k,2) = puw(i,j,k,2) + u(i,j,k)  *w(i-1,j,k)
            puw(i,j,k,3) = puw(i,j,k,3) + u(i,j,k-1)*w(i,j,k)
            puw(i,j,k,4) = puw(i,j,k,4) + u(i,j,k-1)*w(i-1,j,k)
          end if
          if (j >= jb .and. k >= kb) then          ! yz-edge (j,k)
            pvw(i,j,k,1) = pvw(i,j,k,1) + v(i,j,k)  *w(i,j,k)
            pvw(i,j,k,2) = pvw(i,j,k,2) + v(i,j,k)  *w(i,j-1,k)
            pvw(i,j,k,3) = pvw(i,j,k,3) + v(i,j,k-1)*w(i,j,k)
            pvw(i,j,k,4) = pvw(i,j,k,4) + v(i,j,k-1)*w(i,j-1,k)
          end if
        end do
      end do
    end do
  end subroutine raw_products

  subroutine pair_u(ub, vb, wb, s, cuu, cuv, cuw, madv, prod)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, dxiq, dyiq, dzf, dzfi5, dzhi
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: ub, vb, wb, s
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,3) :: cuu
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,4) :: cuv, cuw
    real, intent(out), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: madv, prod
    integer :: i, j, k
    real :: x, y, z, sc
    madv = 0.; prod = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          sc = s(i,j,k)
          ! x: identical in both pairings
          x = ( (sc + cuu(i,j,k,1))  *(ub(i,j,k) + ub(i+1,j,k)) &
              - (sc + cuu(i-1,j,k,1))*(ub(i,j,k) + ub(i-1,j,k)) )*dxiq
          ! mean advection: advected u', advecting mean
          y = ( (sc + cuu(i,j,k,2))  *(vb(i,j+1,k) + vb(i-1,j+1,k)) &
              - (sc + cuu(i,j-1,k,2))*(vb(i,j,k)   + vb(i-1,j,k)) )*dyiq
          z = ( (cuu(i,j,k,3)*dzf(k) + sc*dzf(k+1))*dzhi(k+1)*(wb(i,j,k+1) + wb(i-1,j,k+1)) &
              - (sc*dzf(k-1) + cuu(i,j,k-1,3)*dzf(k))*dzhi(k)*(wb(i,j,k) + wb(i-1,j,k)) )*0.5*dzfi5(k)
          madv(i,j,k) = -(x + y + z)
          ! production: advected mean, advecting u'
          y = ( (ub(i,j,k) + ub(i,j+1,k))*(cuv(i,j+1,k,3) + cuv(i,j+1,k,4)) &
              - (ub(i,j,k) + ub(i,j-1,k))*(cuv(i,j,k,1)   + cuv(i,j,k,2)) )*dyiq
          z = ( (ub(i,j,k+1)*dzf(k) + ub(i,j,k)*dzf(k+1))*dzhi(k+1)*(cuw(i,j,k+1,3) + cuw(i,j,k+1,4)) &
              - (ub(i,j,k)*dzf(k-1) + ub(i,j,k-1)*dzf(k))*dzhi(k)*(cuw(i,j,k,1) + cuw(i,j,k,2)) )*0.5*dzfi5(k)
          prod(i,j,k) = -(x + y + z)
        end do
      end do
    end do
  end subroutine pair_u

  subroutine pair_v(ub, vb, wb, s, cvv, cuv, cvw, madv, prod)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, dxiq, dyiq, dzf, dzfi5, dzhi
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: ub, vb, wb, s
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,3) :: cvv
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,4) :: cuv, cvw
    real, intent(out), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: madv, prod
    integer :: i, j, k
    real :: x, y, z, sc
    madv = 0.; prod = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          sc = s(i,j,k)
          y = ( (vb(i,j+1,k) + vb(i,j,k))*(sc + cvv(i,j,k,2)) &
              - (vb(i,j-1,k) + vb(i,j,k))*(sc + cvv(i,j-1,k,2)) )*dyiq
          ! mean advection
          x = ( (ub(i+1,j,k) + ub(i+1,j-1,k))*(sc + cvv(i,j,k,1)) &
              - (ub(i,j,k)   + ub(i,j-1,k))  *(sc + cvv(i-1,j,k,1)) )*dxiq
          z = ( (cvv(i,j,k,3)*dzf(k) + sc*dzf(k+1))*dzhi(k+1)*(wb(i,j,k+1) + wb(i,j-1,k+1)) &
              - (sc*dzf(k-1) + cvv(i,j,k-1,3)*dzf(k))*dzhi(k)*(wb(i,j,k) + wb(i,j-1,k)) )*0.5*dzfi5(k)
          madv(i,j,k) = -(x + y + z)
          ! production
          x = ( (cuv(i+1,j,k,2) + cuv(i+1,j,k,4))*(vb(i,j,k) + vb(i+1,j,k)) &
              - (cuv(i,j,k,1)   + cuv(i,j,k,3))  *(vb(i,j,k) + vb(i-1,j,k)) )*dxiq
          z = ( (vb(i,j,k+1)*dzf(k) + vb(i,j,k)*dzf(k+1))*dzhi(k+1)*(cvw(i,j,k+1,3) + cvw(i,j,k+1,4)) &
              - (vb(i,j,k)*dzf(k-1) + vb(i,j,k-1)*dzf(k))*dzhi(k)*(cvw(i,j,k,1) + cvw(i,j,k,2)) )*0.5*dzfi5(k)
          prod(i,j,k) = -(x + y + z)
        end do
      end do
    end do
  end subroutine pair_v

  subroutine pair_w(ub, vb, wb, s, cww, cuw, cvw, madv, prod)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, dxiq, dyiq, dzf, dzhi, dzhiq
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: ub, vb, wb, s
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,3) :: cww
    real, intent(in), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh,4) :: cuw, cvw
    real, intent(out), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: madv, prod
    integer :: i, j, k
    real :: x, y, z, sc
    madv = 0.; prod = 0.
    do k = kb+1, ke
      do j = jb, je
        do i = ib, ie
          sc = s(i,j,k)
          z = ( (sc + cww(i,j,k,3))  *(wb(i,j,k) + wb(i,j,k+1)) &
              - (sc + cww(i,j,k-1,3))*(wb(i,j,k) + wb(i,j,k-1)) )*dzhiq(k)
          ! mean advection
          x = ( (sc + cww(i,j,k,1))  *(dzf(k-1)*ub(i+1,j,k) + dzf(k)*ub(i+1,j,k-1)) &
              - (sc + cww(i-1,j,k,1))*(dzf(k-1)*ub(i,j,k)   + dzf(k)*ub(i,j,k-1)) )*dxiq*dzhi(k)
          y = ( (sc + cww(i,j,k,2))  *(dzf(k-1)*vb(i,j+1,k) + dzf(k)*vb(i,j+1,k-1)) &
              - (sc + cww(i,j-1,k,2))*(dzf(k-1)*vb(i,j,k)   + dzf(k)*vb(i,j,k-1)) )*dyiq*dzhi(k)
          madv(i,j,k) = -(x + y + z)
          ! production
          x = ( (wb(i+1,j,k) + wb(i,j,k))*(dzf(k-1)*cuw(i+1,j,k,2) + dzf(k)*cuw(i+1,j,k,4)) &
              - (wb(i,j,k) + wb(i-1,j,k))*(dzf(k-1)*cuw(i,j,k,1)   + dzf(k)*cuw(i,j,k,3)) )*dxiq*dzhi(k)
          y = ( (wb(i,j+1,k) + wb(i,j,k))*(dzf(k-1)*cvw(i,j+1,k,2) + dzf(k)*cvw(i,j+1,k,4)) &
              - (wb(i,j,k) + wb(i,j-1,k))*(dzf(k-1)*cvw(i,j,k,1)   + dzf(k)*cvw(i,j,k,3)) )*dyiq*dzhi(k)
          prod(i,j,k) = -(x + y + z)
        end do
      end do
    end do
  end subroutine pair_w


  !> SGS energy flux F_j (docs/udales-tkestats.md): fx on u-faces, fy on v-faces, fz on
  !! w-faces kb:ke+1; everything else 0. Products are formed on the face, edge values
  !! averaged onto it. With an open top (BCtopm == BCtopm_pressure) w /= 0 at ke+1, where
  !! the solver applies no SGS tendency to w (wp(ke+1) comes from the pressure alone);
  !! the equivalent stress there is t33(ke+1) = t33(ke), the value for which
  !! sgs_div's w-tendency stencil is zero.
  subroutine sgs_flux(u, v, w, t11, t22, t33, t12, t13, t23, fx, fy, fz)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, dzf, dzhi, BCtopm, BCtopm_pressure
    real, intent(in),  dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: u, v, w, t11, t22, t33, t12, t13, t23
    real, intent(out), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: fx, fy, fz
    integer :: i, j, k
    real :: a, t33k
    fx = 0.; fy = 0.; fz = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          fx(i,j,k) = u(i,j,k)*0.5*(t11(i-1,j,k) + t11(i,j,k)) &
            + 0.5*( 0.5*(v(i-1,j,k)   + v(i,j,k))  *t12(i,j,k) &
                  + 0.5*(v(i-1,j+1,k) + v(i,j+1,k))*t12(i,j+1,k) ) &
            + 0.5*( 0.5*(w(i-1,j,k)   + w(i,j,k))  *t13(i,j,k) &
                  + 0.5*(w(i-1,j,k+1) + w(i,j,k+1))*t13(i,j,k+1) )
          fy(i,j,k) = v(i,j,k)*0.5*(t22(i,j-1,k) + t22(i,j,k)) &
            + 0.5*( 0.5*(u(i,j-1,k)   + u(i,j,k))  *t12(i,j,k) &
                  + 0.5*(u(i+1,j-1,k) + u(i+1,j,k))*t12(i+1,j,k) ) &
            + 0.5*( 0.5*(w(i,j-1,k)   + w(i,j,k))  *t23(i,j,k) &
                  + 0.5*(w(i,j-1,k+1) + w(i,j,k+1))*t23(i,j,k+1) )
        end do
      end do
    end do
    do k = kb, ke+1
      do j = jb, je
        do i = ib, ie
          a = 0.5*dzhi(k)
          t33k = t33(i,j,k)
          if (k == ke+1 .and. BCtopm == BCtopm_pressure) t33k = t33(i,j,ke)
          fz(i,j,k) = w(i,j,k)*(t33(i,j,k-1)*dzf(k) + t33k*dzf(k-1))*a &
            + 0.5*( (u(i,j,k-1)*dzf(k)   + u(i,j,k)*dzf(k-1))  *a*t13(i,j,k) &
                  + (u(i+1,j,k-1)*dzf(k) + u(i+1,j,k)*dzf(k-1))*a*t13(i+1,j,k) ) &
            + 0.5*( (v(i,j,k-1)*dzf(k)   + v(i,j,k)*dzf(k-1))  *a*t23(i,j,k) &
                  + (v(i,j+1,k-1)*dzf(k) + v(i,j+1,k)*dzf(k-1))*a*t23(i,j+1,k) )
        end do
      end do
    end do
  end subroutine sgs_flux

  !> d = divergence of a face flux at cell centres (interior only). Needs fx(ie+1), fy(je+1).
  subroutine div_centre(fx, fy, fz, d)
    use modglobal, only : ib, ie, ih, jb, je, jh, kb, ke, kh, dxi, dyi, dzfi
    real, intent(in),  dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: fx, fy, fz
    real, intent(out), dimension(ib-ih:ie+ih,jb-jh:je+jh,kb-kh:ke+kh) :: d
    integer :: i, j, k
    d = 0.
    do k = kb, ke
      do j = jb, je
        do i = ib, ie
          d(i,j,k) = (fx(i+1,j,k) - fx(i,j,k))*dxi + (fy(i,j+1,k) - fy(i,j,k))*dyi &
                   + (fz(i,j,k+1) - fz(i,j,k))*dzfi(k)
        end do
      end do
    end do
  end subroutine div_centre
end module tkestats_ops
