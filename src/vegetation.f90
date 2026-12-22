!> Sparse vegetation module: reads per-cell vegetation properties from
!! veg.nc.inp (voxel indices, parameters) and veg_forcing.nc.inp (absorbed shortwave), builds face-averaged
!! drag coefficient lists for the staggered u/v/w grids, and applies
!! momentum drag, canopy energy balance, and scalar deposition forcing
!! each timestep.
module vegetation
  use mpi
  implicit none
  save

  ! Vegetation properties. 
  type veg_type
    integer :: npts = 0               ! number of sparse points on this rank
    integer, allocatable :: id(:)     ! vegetation ID / class label per point
    integer, allocatable :: gidx(:)   ! global index (position in the nvegpts arrays of veg.nc.inp)
    integer, allocatable :: ijk(:,:)  ! local grid indices (i,j,k)
    real,    allocatable :: lad(:)    ! leaf area density (m2/m3)
    real,    allocatable :: cd(:)     ! volumetric drag coefficient (-)
    real,    allocatable :: ud(:)     ! deposition velocity for scalars (m/s)
    real,    allocatable :: dec(:)    ! extinction coefficient
    real,    allocatable :: lsize(:)  ! characteristic leaf size (m)
    real,    allocatable :: rs(:)     ! stomatal resistance (s/m)
    real,    allocatable :: laiv(:)  ! cumulative LAI from domain top to top of this element
  end type veg_type

  type(veg_type) :: veg

  type vegp_type
    real, allocatable :: qt(:)        ! qt tendency contribution on vegetation cells
    real, allocatable :: qtR(:)       ! radiation-driven qt tendency contribution
    real, allocatable :: qtA(:)       ! aerodynamic qt tendency contribution
    real, allocatable :: thl(:)       ! thl tendency contribution on vegetation cells
    real, allocatable :: omega(:)     ! decoupling factor on vegetation cells
    real, allocatable :: sv(:,:)      ! scalar tendency contribution on vegetation cells
  end type vegp_type

  type(vegp_type) :: vegp

  logical :: has_sveg = .false.
  real, allocatable :: sveg(:)        ! absorbed shortwave on vegetation cells (W/m3)

  integer :: npts_u = 0, npts_v = 0, npts_w = 0
  integer, allocatable :: ijk_u(:,:), ijk_v(:,:), ijk_w(:,:)
  real, allocatable :: dcoef_u(:), dcoef_v(:), dcoef_w(:)
  real, allocatable :: veg_up(:), veg_vp(:), veg_wp(:)

  real, allocatable :: lad_3d(:,:,:)  ! cell-centered LAD with halos for face averaging
  real, allocatable :: dcoef_3d(:,:,:) ! cell-centered (lad*cd) with halos for face averaging

  logical :: vegetation_ready = .false.

  !> Global vegetation inputs as read, kept on rank 0 only for the input dump test (runmode TEST_DUMP_INPUTS;
  !! tests_dump_inputs); never allocated in a production run.
  type dump_veg_type
    integer, allocatable :: pts(:,:), id(:)
    real, allocatable    :: lad(:), cd(:), ud(:), dec(:), lsize(:), rs(:), sveg(:)
  end type dump_veg_type
  type(dump_veg_type) :: dump_veg
contains

  !> The voxel grid of veg.nc.inp (attributes grid_itot/jtot/ktot/dx/dy and variable zt) must be
  !! the solver's grid: itot, jtot, ktot exactly; dx, dy and zt to 1e-9 relative.  Rank 0.
  subroutine check_veg_grid(ncid, fname)
    use modglobal, only : itot, jtot, ktot, dx, dy, zf, kb
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use ncinputschema, only : ATT_GRID_ITOT, ATT_GRID_JTOT, ATT_GRID_KTOT, ATT_GRID_DX, ATT_GRID_DY, &
                              VAR_VEG_ROOT_ZT, DIM_ZT
    use readncinputs, only : nc_fail, nc_read, nc_cmp_att_int, nc_cmp_att_dbl
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: fname
    character(len=1024) :: msg
    real :: zt(ktot)
    integer :: k
    logical :: bad
    msg = ''
    call cmp_int(ATT_GRID_ITOT, itot)
    call cmp_int(ATT_GRID_JTOT, jtot)
    call cmp_int(ATT_GRID_KTOT, ktot)
    call cmp_dbl(ATT_GRID_DX, dx)
    call cmp_dbl(ATT_GRID_DY, dy)
    call nc_read(ncid, VAR_VEG_ROOT_ZT, fname, zt, DIM_ZT)
    do k = 1, ktot
      ! non-finite first: an ordered comparison with NaN/Inf signals under the debug FPE traps
      bad = .not. (ieee_is_finite(zt(k)) .and. ieee_is_finite(zf(kb+k-1)))
      if (.not. bad) bad = .not. (abs(zt(k) - zf(kb+k-1)) <= 1.e-9*max(abs(zt(k)), abs(zf(kb+k-1))))
      if (bad) then
        call append('zt('//trim(itoa(k))//') file='//trim(rtoa(zt(k)))//' solver zf='//trim(rtoa(zf(kb+k-1))))
        exit
      end if
    end do
    if (len_trim(msg) > 0) &
      call nc_fail(fname, 'voxel grid does not match the solver grid: '//trim(msg)// &
                   '. Rerun the preprocessing (udprep) for this case; if the old text inputs still exist, '// &
                   'bin/ud_inp2nc --force <dir> regenerates the NetCDF from them.')
  contains
    function itoa(i) result(r)
      integer, intent(in) :: i
      character(len=32) :: r
      write(r, '(I0)') i
    end function itoa
    function rtoa(x) result(r)
      real, intent(in) :: x
      character(len=32) :: r
      write(r, '(ES23.15)') x
      r = adjustl(r)
    end function rtoa
    subroutine append(t)
      character(len=*), intent(in) :: t
      if (len_trim(msg) > 0) then
        msg = trim(msg)//'; '//t
      else
        msg = t
      end if
    end subroutine append
    subroutine cmp_int(key, want)
      character(len=*), intent(in) :: key
      integer, intent(in) :: want
      character(len=256) :: d
      call nc_cmp_att_int(ncid, fname, key, want, 'solver', ' is not a single int in file', d)
      if (len_trim(d) > 0) call append(trim(d))
    end subroutine cmp_int
    subroutine cmp_dbl(key, want)
      character(len=*), intent(in) :: key
      real, intent(in) :: want
      character(len=256) :: d
      call nc_cmp_att_dbl(ncid, fname, key, want, 1.d-9, '(ES23.15)', 'solver', ' is not a single double in file', d)
      if (len_trim(d) > 0) call append(trim(d))
    end subroutine cmp_dbl
  end subroutine check_veg_grid

  !> Read sparse vegetation data, distribute across MPI ranks, build 3D
  !! LAD/drag fields with halo exchanges, and precompute staggered face
  !! lists used by vegetation_forcing.
  subroutine init_vegetation
    use modglobal,  only : ltrees,ltreedump,itree_mode,TREE_MODE_SVEG,TREE_MODE_LEGACY_SEB,ib,ie,jb,je,kb,ke,ih,jh,kh,nsv,dzf,dzh,ntrees,runmode,TEST_DUMP_INPUTS
    use modmpi,     only : myid,comm3d,mpierr,MY_REAL
    use ncinputschema, only : DIM_NVEGPTS, VAR_VEG_ROOT_I, VAR_VEG_ROOT_J, VAR_VEG_ROOT_K, &
                              VAR_VEG_ROOT_ID, VAR_VEG_ROOT_LAD, VAR_VEG_ROOT_CD, VAR_VEG_ROOT_UD, &
                              VAR_VEG_ROOT_DEC, VAR_VEG_ROOT_LSIZE, VAR_VEG_ROOT_R_S, &
                              GRP_VEG_FORCING_SW, VAR_VEG_FORCING_SW_SW, DIMS_VEG_FORCING_SW_SW
    use readsparsefiles, only : read_nc_sparse_ijk_vars, distribute_sparse_real
    use readncinputs, only : STEM_VEG, STEM_VEG_FORCING, nc_open_input, nc_close_input, nc_read, nc_read_r2, &
                             nc_group, nc_input_exists, nc_input_name
    use decomp_2d,  only : exchange_halo_x, exchange_halo_y, exchange_halo_z
    implicit none
    integer :: i,j,k,m
    integer :: npts
    integer, allocatable :: ids_loc(:)
    integer, allocatable :: pts_in(:,:), pts_glob(:,:)
    character(256) :: filename
    integer :: ncid, grp
    real, allocatable :: sveg_2d(:,:)
    integer, allocatable :: id_all(:)
    real, allocatable :: lad_all(:), cd_all(:), ud_all(:), dec_all(:), lsize_all(:), rs_all(:), sveg_all(:), sveg_loc(:)
    integer :: idx
    real, allocatable :: dcoef_f(:,:,:)
    logical, allocatable :: mask_f(:,:,:)
    logical :: sveg_exists

    if (.not. ltrees) then
      ltreedump = .false.
      return
    end if
    vegetation_ready = .false.
    has_sveg = .false.

    ! npts = the nvegpts dimension of veg.nc.inp (read_input_counts); the ntrees namelist key
    ! is accepted but ignored (it is overwritten by that count).
    npts = ntrees

    ! veg.nc.inp: rank 0 reads the point indices (below) and the parameters; the parameters are
    ! then broadcast, the points are distributed.
    if (allocated(id_all)) deallocate(id_all, lad_all, cd_all, ud_all, dec_all, lsize_all, rs_all)
    allocate(id_all(npts))
    allocate(lad_all(npts))
    allocate(cd_all(npts))
    allocate(ud_all(npts))
    allocate(dec_all(npts))
    allocate(lsize_all(npts))
    allocate(rs_all(npts))
    allocate(sveg_all(npts))
    sveg_all = 0.
    sveg_exists = .false.
    if (myid == 0) then
      call nc_open_input(STEM_VEG, ncid, filename)
      call nc_read(ncid, VAR_VEG_ROOT_ID,    filename, id_all,    DIM_NVEGPTS)
      call nc_read(ncid, VAR_VEG_ROOT_LAD,   filename, lad_all,   DIM_NVEGPTS)
      call nc_read(ncid, VAR_VEG_ROOT_CD,    filename, cd_all,    DIM_NVEGPTS)
      call nc_read(ncid, VAR_VEG_ROOT_UD,    filename, ud_all,    DIM_NVEGPTS)
      call nc_read(ncid, VAR_VEG_ROOT_DEC,   filename, dec_all,   DIM_NVEGPTS)
      call nc_read(ncid, VAR_VEG_ROOT_LSIZE, filename, lsize_all, DIM_NVEGPTS)
      call nc_read(ncid, VAR_VEG_ROOT_R_S,   filename, rs_all,    DIM_NVEGPTS)

      call check_veg_grid(ncid, filename)
      call nc_close_input(ncid, filename)

      ! absorbed shortwave: veg_forcing.nc.inp /sw/sw (read_input_counts has checked the file);
      ! the file existing means sveg exists, as sveg.inp did
      sveg_exists = nc_input_exists(STEM_VEG_FORCING)
      if (itree_mode /= TREE_MODE_SVEG) then
        if (sveg_exists) then
          write(*,'(A,A)') 'NOTE: Found optional vegetation shortwave file: ', trim(nc_input_name(STEM_VEG_FORCING))
        end if
      end if
      ! (itree_mode == TREE_MODE_SVEG without the file was refused by read_input_counts)
      if (sveg_exists) then
        allocate(sveg_2d(npts, 1))
        call nc_open_input(STEM_VEG_FORCING, ncid, filename)
        grp = nc_group(ncid, GRP_VEG_FORCING_SW, filename, .true.)
        call nc_read_r2(grp, VAR_VEG_FORCING_SW_SW, filename, sveg_2d, DIMS_VEG_FORCING_SW_SW)   ! (nvegpts, time_sw = 1)
        sveg_all = sveg_2d(:,1)
        deallocate(sveg_2d)
        call nc_close_input(ncid, filename)
      end if
    end if

    call MPI_BCAST(id_all, npts, MPI_INTEGER, 0, comm3d, mpierr)
    call MPI_BCAST(lad_all, npts, MY_REAL, 0, comm3d, mpierr)
    call MPI_BCAST(cd_all, npts, MY_REAL, 0, comm3d, mpierr)
    call MPI_BCAST(ud_all, npts, MY_REAL, 0, comm3d, mpierr)
    call MPI_BCAST(dec_all, npts, MY_REAL, 0, comm3d, mpierr)
    call MPI_BCAST(lsize_all, npts, MY_REAL, 0, comm3d, mpierr)
    call MPI_BCAST(rs_all, npts, MY_REAL, 0, comm3d, mpierr)
    call MPI_BCAST(sveg_exists, 1, MPI_LOGICAL, 0, comm3d, mpierr)

    ! points i, j, k: rank 0 reads them into the global array, then every rank keeps its own
    call read_nc_sparse_ijk_vars(STEM_VEG, VAR_VEG_ROOT_I, VAR_VEG_ROOT_J, VAR_VEG_ROOT_K, DIM_NVEGPTS, &
                                 npts, veg%npts, ids_loc, pts_in, pts_glob)
    if (sveg_exists) call distribute_sparse_real(sveg_all, npts, ids_loc, sveg_loc)

    ! input dump test (runmode TEST_DUMP_INPUTS): keep the global arrays as read, on rank 0 only
    if (runmode == TEST_DUMP_INPUTS .and. myid == 0) then
      dump_veg%pts = pts_glob
      dump_veg%id = id_all;     dump_veg%lad = lad_all;     dump_veg%cd = cd_all
      dump_veg%ud = ud_all;     dump_veg%dec = dec_all;     dump_veg%lsize = lsize_all
      dump_veg%rs = rs_all
      if (sveg_exists) dump_veg%sveg = sveg_all
    end if
    if (allocated(pts_glob)) deallocate(pts_glob)

    if (allocated(veg%id)) then
      deallocate(veg%id, veg%gidx, veg%ijk, veg%lad, veg%cd, veg%ud, veg%dec, veg%lsize, veg%rs, veg%laiv)
    end if
    if (allocated(sveg)) deallocate(sveg)
    if (allocated(vegp%qt)) deallocate(vegp%qt, vegp%qtR, vegp%qtA, vegp%thl, vegp%omega, vegp%sv)

    allocate(veg%id(veg%npts))
    allocate(veg%gidx(veg%npts))
    allocate(veg%ijk(veg%npts,3))
    allocate(veg%lad(veg%npts))
    allocate(veg%cd(veg%npts))
    allocate(veg%ud(veg%npts))
    allocate(veg%dec(veg%npts))
    allocate(veg%lsize(veg%npts))
    allocate(veg%rs(veg%npts))
    allocate(veg%laiv(veg%npts))
    allocate(sveg(veg%npts))
    allocate(vegp%qt(veg%npts))
    allocate(vegp%qtR(veg%npts))
    allocate(vegp%qtA(veg%npts))
    allocate(vegp%thl(veg%npts))
    allocate(vegp%omega(veg%npts))
    allocate(vegp%sv(veg%npts,max(1,nsv)))

    veg%ijk = 0
    veg%laiv = 0.
    sveg = 0.
    vegp%qt = 0.
    vegp%qtR = 0.
    vegp%qtA = 0.
    vegp%thl = 0.
    vegp%omega = 0.
    vegp%sv = 0.
    has_sveg = sveg_exists

    do m = 1, veg%npts
      veg%id(m)    = id_all(ids_loc(m))
      veg%gidx(m)  = ids_loc(m)
      veg%lad(m)   = lad_all(ids_loc(m))
      veg%cd(m)    = cd_all(ids_loc(m))
      veg%ud(m)    = ud_all(ids_loc(m))
      veg%dec(m)   = dec_all(ids_loc(m))
      veg%lsize(m) = lsize_all(ids_loc(m))
      veg%rs(m)    = rs_all(ids_loc(m))
      veg%ijk(m,1:3) = pts_in(m,1:3)
      if (has_sveg) sveg(m) = sveg_loc(m)
    end do

    call MPI_BARRIER(comm3d, mpierr)

    deallocate(ids_loc)
    deallocate(pts_in)
    if (allocated(sveg_loc)) deallocate(sveg_loc)
    deallocate(id_all, lad_all, cd_all, ud_all, dec_all, lsize_all, rs_all, sveg_all)

    if (allocated(lad_3d)) deallocate(lad_3d)
    if (allocated(dcoef_3d)) deallocate(dcoef_3d)
    allocate(lad_3d(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh))
    allocate(dcoef_3d(ib-ih:ie+ih, jb-jh:je+jh, kb-kh:ke+kh))
    lad_3d = 0.
    dcoef_3d = 0.

    ! Build 3D LAD and drag parameter fields from sparse vegetation points.
    do m = 1, veg%npts
      i = veg%ijk(m,1)
      j = veg%ijk(m,2)
      k = veg%ijk(m,3)
      lad_3d(i, j, k) = veg%lad(m)
      dcoef_3d(i, j, k) = veg%lad(m) * veg%cd(m)
    end do

    ! Exchange halos so face averaging has neighbor values (2D decomposition)
    call exchange_halo_z(lad_3d)
    call exchange_halo_z(dcoef_3d)

    if (itree_mode == TREE_MODE_LEGACY_SEB) then
      call init_vegetation_legacy
    end if

    ! ========================================================================
    ! Precompute face lists for staggered u/v/w points 
    ! ========================================================================
    if (allocated(ijk_u)) deallocate(ijk_u, dcoef_u, veg_up)
    if (allocated(ijk_v)) deallocate(ijk_v, dcoef_v, veg_vp)
    if (allocated(ijk_w)) deallocate(ijk_w, dcoef_w, veg_wp)
    npts_u = 0
    npts_v = 0
    npts_w = 0

    allocate(dcoef_f(ib:ie, jb:je, kb:ke))
    allocate(mask_f(ib:ie, jb:je, kb:ke))

    ! u-faces (i-1/i)
    dcoef_f = 0.5*(dcoef_3d(ib-1:ie-1, jb:je, kb:ke) + dcoef_3d(ib:ie, jb:je, kb:ke))
    mask_f = (dcoef_f > 0.0)

    npts_u = count(mask_f)
    if (npts_u > 0) then
      allocate(ijk_u(npts_u,3), dcoef_u(npts_u), veg_up(npts_u))
      idx = 0
      do k = kb, ke
        do j = jb, je
          do i = ib, ie
            if (mask_f(i,j,k)) then
              idx = idx + 1
              ijk_u(idx,1:3) = (/ i, j, k /)
              dcoef_u(idx) = dcoef_f(i,j,k)
            end if
          end do
        end do
      end do
      veg_up = 0.
    end if

    ! v-faces (j-1/j)
    dcoef_f = 0.5*(dcoef_3d(ib:ie, jb-1:je-1, kb:ke) + dcoef_3d(ib:ie, jb:je, kb:ke))
    mask_f = (dcoef_f > 0.0)
    npts_v = count(mask_f)
    if (npts_v > 0) then
      allocate(ijk_v(npts_v,3), dcoef_v(npts_v), veg_vp(npts_v))
      idx = 0
      do k = kb, ke
        do j = jb, je
          do i = ib, ie
            if (mask_f(i,j,k)) then
              idx = idx + 1
              ijk_v(idx,1:3) = (/ i, j, k /)
              dcoef_v(idx) = dcoef_f(i,j,k)
            end if
          end do
        end do
      end do
      veg_vp = 0.
    end if

    ! w-faces (k-1/k); no z-halos, so start at kb+1. zh(k) is not midway between
    ! zf(k-1) and zf(k) on a stretched grid: weight level k by dzf(k-1), k-1 by dzf(k)
    dcoef_f = 0.0
    do k = kb+1, ke
      dcoef_f(:,:,k) = (dcoef_3d(ib:ie, jb:je, k)*dzf(k-1) + dcoef_3d(ib:ie, jb:je, k-1)*dzf(k)) / (2.*dzh(k))
    end do
    mask_f = (dcoef_f > 0.0)
    npts_w = count(mask_f)
    if (npts_w > 0) then
      allocate(ijk_w(npts_w,3), dcoef_w(npts_w), veg_wp(npts_w))
      idx = 0
      do k = kb+1, ke
        do j = jb, je
          do i = ib, ie
            if (mask_f(i,j,k)) then
              idx = idx + 1
              ijk_w(idx,1:3) = (/ i, j, k /)
              dcoef_w(idx) = dcoef_f(i,j,k)
            end if
          end do
        end do
      end do
      veg_wp = 0.
    end if

    deallocate(dcoef_f, mask_f)

    vegetation_ready = .true.

  end subroutine init_vegetation

  !> Compute cumulative LAI from domain top for legacy SEB radiation extinction.
  subroutine init_vegetation_legacy
    use modglobal, only : ib, ie, jb, je, kb, ke, dzf
    implicit none
    integer :: i, j, k, m
    real, allocatable :: lai_3d(:,:,:)

    allocate(lai_3d(ib:ie, jb:je, kb:ke+1))
    lai_3d = 0.

    do k = ke, kb, -1
      lai_3d(:, :, k) = lai_3d(:, :, k+1) + lad_3d(ib:ie, jb:je, k) * dzf(k)
    end do

    do m = 1, veg%npts
      i = veg%ijk(m,1)
      j = veg%ijk(m,2)
      k = veg%ijk(m,3)
      veg%laiv(m) = lai_3d(i, j, k)
    end do

    deallocate(lai_3d)
  end subroutine init_vegetation_legacy

  !> Apply vegetation forcing: momentum drag on staggered faces, canopy
  !! energy balance (heat/moisture), and scalar deposition.  Called once
  !! per timestep from the main time loop.
  subroutine vegetation_forcing
    use modglobal,  only : lmoist,ltempeq,nsv,itree_mode,TREE_MODE_SVEG,TREE_MODE_LEGACY_SEB,dzf,dzh
    use modfields,  only : um,vm,wm,up,vp,wp,svp,svm
    implicit none
    integer :: i,j,k,m,n,npts
    integer :: mf
    real :: dcoefv, ladv, udv

    if (.not. vegetation_ready) return

    npts = veg%npts

    if (npts <= 0) return

    call reset_vegetation_sources()

    ! ========================================================================
    ! Loop 1: Momentum drag forces (precomputed staggered faces, no branching)
    ! ========================================================================
    do mf = 1, npts_u
      i = ijk_u(mf,1)
      j = ijk_u(mf,2)
      k = ijk_u(mf,3)
      dcoefv = dcoef_u(mf)
      veg_up(mf) = - dcoefv * um(i,j,k) * &
                         sqrt( um(i,j,k)**2 &
                         + (0.25*(vm(i,j,k) + vm(i,j+1,k) + vm(i-1,j,k) + vm(i-1,j+1,k)))**2 &
                         + (0.25*(wm(i,j,k) + wm(i,j,k+1) + wm(i-1,j,k) + wm(i-1,j,k+1)))**2 )
      up(i,j,k) = up(i,j,k) + veg_up(mf)
    end do

    do mf = 1, npts_v
      i = ijk_v(mf,1)
      j = ijk_v(mf,2)
      k = ijk_v(mf,3)
      dcoefv = dcoef_v(mf)
      veg_vp(mf) = - dcoefv * vm(i,j,k) * &
                         sqrt( vm(i,j,k)**2 &
                         + (0.25*(um(i,j,k) + um(i+1,j,k) + um(i,j-1,k) + um(i+1,j-1,k)))**2 &
                         + (0.25*(wm(i,j,k) + wm(i,j,k+1) + wm(i,j-1,k) + wm(i,j-1,k+1)))**2 )
      vp(i,j,k) = vp(i,j,k) + veg_vp(mf)
    end do

    do mf = 1, npts_w
      i = ijk_w(mf,1)
      j = ijk_w(mf,2)
      k = ijk_w(mf,3)
      dcoefv = dcoef_w(mf)
      ! u, v at the w face zh(k): weight level k by dzf(k-1) and level k-1 by dzf(k)
      veg_wp(mf) = - dcoefv * wm(i,j,k) * &
                         sqrt( wm(i,j,k)**2 &
                         + (0.5*((um(i,j,k) + um(i+1,j,k))*dzf(k-1) + (um(i,j,k-1) + um(i+1,j,k-1))*dzf(k))/(2.*dzh(k)))**2 &
                         + (0.5*((vm(i,j,k) + vm(i,j+1,k))*dzf(k-1) + (vm(i,j,k-1) + vm(i,j+1,k-1))*dzf(k))/(2.*dzh(k)))**2 )
      wp(i,j,k) = wp(i,j,k) + veg_wp(mf)
    end do

    ! ========================================================================
    ! Loop 2: Canopy energy balance (heat and moisture fluxes)
    ! ========================================================================
    if (lmoist .and. ltempeq) then
      if (itree_mode == TREE_MODE_LEGACY_SEB) then
        call vegetation_forcing_legacy
      else if (itree_mode == TREE_MODE_SVEG) then
        call vegetation_forcing_sveg
      end if
    end if

    ! ========================================================================
    ! Loop 3: Scalar deposition
    ! ========================================================================
    if (nsv > 0) then
      do m = 1, npts
        i = veg%ijk(m,1)
        j = veg%ijk(m,2)
        k = veg%ijk(m,3)

        ladv = veg%lad(m)
        udv  = veg%ud(m)

        do n = 1, nsv
          vegp%sv(m,n) = vegp%sv(m,n) - svm(i,j,k,n) * ladv * udv
          svp(i,j,k,n) = svp(i,j,k,n) + vegp%sv(m,n)
        end do
      end do
    end if

  end subroutine vegetation_forcing

  !> Legacy canopy energy balance using Beer-Lambert radiation extinction
  !! through cumulative LAI (Qstar-based).
  subroutine vegetation_forcing_legacy
    use modglobal, only : Qstar, dzf, pref0, rlv, cp, rv, rd, rhoa
    use modfields, only : thlm, qtm, qtp, thlp, um, vm, wm
    implicit none
    integer :: i, j, k, m
    real :: ladv, decv, clai, rn_top, rn_bot, q_av_leaf
    real :: e_sat, e_vap, d_vap, slope_sat, r_a, omega, qe, qh, gam
    real :: lsizev, rsv, wind2

    gam = (cp*pref0*rv)/(rlv*rd)
    do m = 1, veg%npts
      i = veg%ijk(m,1)
      j = veg%ijk(m,2)
      k = veg%ijk(m,3)

      ladv = veg%lad(m)
      decv = veg%dec(m)
      clai = veg%laiv(m)

      rn_top = Qstar * exp(-decv * (clai - ladv * dzf(k)))
      rn_bot = Qstar * exp(-decv * clai)
      q_av_leaf = (rn_top - rn_bot) / (dzf(k) * max(ladv, 1.0e-12))

      lsizev = max(veg%lsize(m), 1.0e-6)
      rsv = max(veg%rs(m), 1.0e-6)

      e_sat = 610.8*exp((17.27*(thlm(i,j,k)-273.15))/(thlm(i,j,k)-35.85))
      e_vap = (qtm(i,j,k) * pref0) / (0.378 * qtm(i,j,k) + 0.622)
      d_vap = max(e_sat - e_vap, 0.)
      slope_sat = (4098*e_sat)/((thlm(i,j,k)-35.85)**2)

      wind2 = max((0.5*(um(i,j,k)+um(i+1,j,k)))**2 &
                +(0.5*(vm(i,j,k)+vm(i,j+1,k)))**2 &
                +(0.5*(wm(i,j,k)+wm(i,j,k+1)))**2, 1.0e-12)
      r_a = 130*sqrt(lsizev / sqrt(wind2))

      omega = 1/(1 + 2*(gam/(slope_sat+2*gam)) * (rsv/r_a))
      qe = omega*(slope_sat/(slope_sat+2*gam))*q_av_leaf + (1-omega)*(1/(gam*rsv))*rhoa*cp*d_vap
      qh = q_av_leaf - qe

      vegp%omega(m) = omega
      vegp%qtR(m) = ladv*(omega*(slope_sat/(slope_sat+2*gam))*q_av_leaf)/(rhoa*rlv)
      vegp%qtA(m) = ladv*((1-omega)*(1/(gam*rsv))*rhoa*cp*d_vap)/(rhoa*rlv)
      vegp%qt(m) = vegp%qt(m) + ladv*qe/(rhoa*rlv)
      vegp%thl(m) = vegp%thl(m) + ladv*qh/(rhoa*cp)
      qtp(i,j,k) = qtp(i,j,k) + vegp%qt(m)
      thlp(i,j,k) = thlp(i,j,k) + vegp%thl(m)
    end do
  end subroutine vegetation_forcing_legacy

  !> Canopy energy balance using pre-computed absorbed shortwave radiation
  !! per vegetation cell (sveg.inp).
  subroutine vegetation_forcing_sveg
    use modglobal, only : pref0, rlv, cp, rv, rd, rhoa
    use modfields, only : thlm, qtm, qtp, thlp, um, vm, wm
    implicit none
    integer :: i, j, k, m
    real :: ladv, q_av_leaf
    real :: e_sat, e_vap, d_vap, slope_sat, r_a, omega, qe, qh, gam
    real :: lsizev, rsv, wind2

    gam = (cp*pref0*rv)/(rlv*rd)
    do m = 1, veg%npts
      i = veg%ijk(m,1)
      j = veg%ijk(m,2)
      k = veg%ijk(m,3)

      ladv = veg%lad(m)
      q_av_leaf = sveg(m) / max(ladv, 1.0e-12)

      lsizev = max(veg%lsize(m), 1.0e-6)
      rsv = max(veg%rs(m), 1.0e-6)

      e_sat = 610.8*exp((17.27*(thlm(i,j,k)-273.15))/(thlm(i,j,k)-35.85))
      e_vap = (qtm(i,j,k) * pref0) / (0.378 * qtm(i,j,k) + 0.622)
      d_vap = max(e_sat - e_vap, 0.)
      slope_sat = (4098*e_sat)/((thlm(i,j,k)-35.85)**2)

      wind2 = max((0.5*(um(i,j,k)+um(i+1,j,k)))**2 &
                +(0.5*(vm(i,j,k)+vm(i,j+1,k)))**2 &
                +(0.5*(wm(i,j,k)+wm(i,j,k+1)))**2, 1.0e-12)
      r_a = 130*sqrt(lsizev / sqrt(wind2))

      omega = 1/(1 + 2*(gam/(slope_sat+2*gam)) * (rsv/r_a))
      qe = omega*(slope_sat/(slope_sat+2*gam))*q_av_leaf + (1-omega)*(1/(gam*rsv))*rhoa*cp*d_vap
      qh = q_av_leaf - qe

      vegp%omega(m) = omega
      vegp%qtR(m) = ladv*(omega*(slope_sat/(slope_sat+2*gam))*q_av_leaf)/(rhoa*rlv)
      vegp%qtA(m) = ladv*((1-omega)*(1/(gam*rsv))*rhoa*cp*d_vap)/(rhoa*rlv)
      vegp%qt(m) = vegp%qt(m) + ladv*qe/(rhoa*rlv)
      vegp%thl(m) = vegp%thl(m) + ladv*qh/(rhoa*cp)
      qtp(i,j,k) = qtp(i,j,k) + vegp%qt(m)
      thlp(i,j,k) = thlp(i,j,k) + vegp%thl(m)
    end do
  end subroutine vegetation_forcing_sveg

  !> Zero all vegetation source/tendency arrays before accumulation.
  subroutine reset_vegetation_sources()
    if (allocated(veg_up)) veg_up = 0.
    if (allocated(veg_vp)) veg_vp = 0.
    if (allocated(veg_wp)) veg_wp = 0.
    if (allocated(vegp%qt)) vegp%qt = 0.
    if (allocated(vegp%qtR)) vegp%qtR = 0.
    if (allocated(vegp%qtA)) vegp%qtA = 0.
    if (allocated(vegp%thl)) vegp%thl = 0.
    if (allocated(vegp%omega)) vegp%omega = 0.
    if (allocated(vegp%sv)) vegp%sv = 0.
  end subroutine reset_vegetation_sources

end module vegetation
