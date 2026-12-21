module readsparsefiles
  !> Generic file input routines for uDALES
  !> Provides standardized reading of commonly-used input file formats
  use mpi
  use modglobal, only : ifinput
  use modmpi,    only : myid, comm3d, mpierr, MY_REAL
  use decomp_2d, only : zstart, zend
  use readncinputs, only : STEM_UDALES, nc_open_input, nc_close_input, nc_group, nc_read_i2_cols
  implicit none

  private

  public :: read_nc_sparse_ijk, distribute_sparse_ijk, read_sparse_real

contains

  !> Read a sparse i,j,k point list (Python (npts, ijk) integer variable `varname` of group
  !! `grp_path`, e.g. /ibm/u) of udales.nc.inp on rank 0, column by column straight into the
  !! global array, then distribute it (distribute_sparse_ijk).
  !!
  !! @param grp_path      group of udales.nc.inp, e.g. '/ibm/u'
  !! @param varname       'solid' or 'boundary'
  !! @param dimname       its point dimension, 'nsolpts' or 'nbndpts'
  !! @param npts          number of points (the dimension length, from read_input_counts)
  !! @param npts_loc      Output: number of points on this rank
  !! @param ids_loc       Output: indices of local points in global array (npts_loc)
  !! @param pts_loc       Output: local point coordinates remapped to local indices (npts_loc, 3)
  !! @param pts_glob_out  Optional output: the global array (all ranks)
  subroutine read_nc_sparse_ijk(grp_path, varname, dimname, npts, npts_loc, ids_loc, pts_loc, pts_glob_out)
    character(len=*), intent(in)              :: grp_path, varname, dimname
    integer, intent(in)                       :: npts
    integer, intent(out)                      :: npts_loc
    integer, allocatable, intent(out)         :: ids_loc(:)
    integer, allocatable, intent(out)         :: pts_loc(:,:)
    integer, allocatable, intent(out), optional :: pts_glob_out(:,:)

    integer, allocatable :: pts_glob(:,:)
    integer :: ncid, grp
    character(len=256) :: fname

    allocate(pts_glob(npts, 3))
    if (myid == 0) then
      call nc_open_input(STEM_UDALES, ncid, fname)
      grp = nc_group(ncid, grp_path, fname, .true.)
      call nc_read_i2_cols(grp, varname, fname, pts_glob, trim(dimname)//',ijk')
      call nc_close_input(ncid, fname)
    end if

    if (present(pts_glob_out)) then
      call distribute_sparse_ijk(pts_glob, npts, npts_loc, ids_loc, pts_loc, &
                                 trim(grp_path)//'/'//trim(varname), pts_glob_out)
    else
      call distribute_sparse_ijk(pts_glob, npts, npts_loc, ids_loc, pts_loc, &
                                 trim(grp_path)//'/'//trim(varname))
    end if
  end subroutine read_nc_sparse_ijk

  !> Broadcast the global sparse i,j,k array read on rank 0 and return only the points that
  !> belong to the current MPI rank.
  !>
  !> @param pts_glob      Global points (npts, 3): filled on rank 0, set on the other ranks by the
  !>                      broadcast.  Deallocated on return unless pts_glob_out is present.
  !> @param npts          Number of points
  !> @param npts_loc      Output: number of points on this rank
  !> @param ids_loc       Output: indices of local points in global array (npts_loc)
  !> @param pts_loc       Output: local point coordinates remapped to local indices (npts_loc, 3)
  !> @param label         Name of the input, for the error message
  subroutine distribute_sparse_ijk(pts_glob, npts, npts_loc, ids_loc, pts_loc, label, pts_glob_out)
    use modglobal, only : ib, ie, jb, je
    implicit none

    integer, allocatable, intent(inout)       :: pts_glob(:,:)
    integer, intent(in)                       :: npts
    integer, intent(out)                      :: npts_loc
    integer, allocatable, intent(out)         :: ids_loc(:)
    integer, allocatable, intent(out)         :: pts_loc(:,:)
    character(len=*), intent(in)              :: label
    integer, allocatable, intent(out), optional :: pts_glob_out(:,:)

    logical, allocatable :: lpts(:)
    integer :: n, m

    allocate(lpts(npts))

    ! Broadcast to all MPI ranks
    call MPI_BCAST(pts_glob, npts*3, MPI_INTEGER, 0, comm3d, mpierr)

    ! Determine whether points are on this rank and count them
    m = 0
    do n = 1, npts
      if ((pts_glob(n,1) >= zstart(1) .and. pts_glob(n,1) <= zend(1)) .and. &
          (pts_glob(n,2) >= zstart(2) .and. pts_glob(n,2) <= zend(2))) then
        lpts(n) = .true.
        m = m + 1
      else
        lpts(n) = .false.
      end if
    end do

    ! Pack local points into compact arrays
    npts_loc = m
    allocate(ids_loc(npts_loc))
    allocate(pts_loc(npts_loc, 3))
    
    m = 0
    do n = 1, npts
      if (lpts(n)) then
        m = m + 1
        ids_loc(m) = n
        ! Store global coordinates (no conversion)
        pts_loc(m,1) = pts_glob(n,1) - zstart(1) + 1
        pts_loc(m,2) = pts_glob(n,2) - zstart(2) + 1
        pts_loc(m,3) = pts_glob(n,3) - zstart(3) + 1

        if ((pts_loc(m,1) < ib) .or. (pts_loc(m,1) > ie) .or. (pts_loc(m,2) < jb) .or. (pts_loc(m,2) > je)) then
          write(*,*) "problem in ", label, ": ", n, pts_glob(n,1), pts_glob(n,2), pts_loc(m,1), pts_loc(m,2)
          stop 1
        end if

      end if
    end do

    ! Clean up or return temporary arrays
    if (present(pts_glob_out)) then
      ! Transfer ownership of global array to caller
      call move_alloc(pts_glob, pts_glob_out)
    else
      ! Clean up global array
      deallocate(pts_glob)
    end if
    deallocate(lpts)

  end subroutine distribute_sparse_ijk

  !> Read one real value per sparse-point row and return only the values
  !> corresponding to the local sparse-point ids from a companion coordinate file.
  !>
  !> This is intended for files aligned with a sparse coordinate list such as
  !> veg.inp / sveg.inp, where ordering provides the mapping.
  subroutine read_sparse_real(filename, npts, ids_loc, values_loc, nskip)
    implicit none

    character(len=*), intent(in)      :: filename
    integer, intent(in)               :: npts
    integer, intent(in)               :: ids_loc(:)
    real, allocatable, intent(out)    :: values_loc(:)
    integer, intent(in), optional     :: nskip

    real, allocatable :: values_glob(:)
    integer :: n, nh, ierr
    character(80) :: chmess

    nh = 1
    if (present(nskip)) nh = nskip

    allocate(values_glob(npts))
    values_glob = 0.

    if (myid == 0) then
      open(ifinput, file=filename, status='old', iostat=ierr)
      if (ierr /= 0) then
        write(*, '(A,A)') 'ERROR: Cannot open file: ', trim(filename)
        write(*, '(A,I0)') '  iostat error code: ', ierr
        stop 1
      end if

      do n = 1, nh
        read(ifinput, '(a80)', iostat=ierr) chmess
        if (ierr /= 0) then
          write(*, '(A,I0,A,A)') 'ERROR: Cannot read header line ', n, ' from ', trim(filename)
          stop 1
        end if
      end do

      do n = 1, npts
        read(ifinput, *, iostat=ierr) values_glob(n)
        if (ierr /= 0) then
          write(*, '(A,I0,A,A)') 'ERROR: Cannot read data line ', n, ' from ', trim(filename)
          write(*, '(A,I0)') '  iostat error code: ', ierr
          stop 1
        end if
      end do

      close(ifinput)
    end if

    call MPI_BCAST(values_glob, npts, MY_REAL, 0, comm3d, mpierr)

    allocate(values_loc(size(ids_loc)))
    do n = 1, size(ids_loc)
      values_loc(n) = values_glob(ids_loc(n))
    end do

    deallocate(values_glob)
  end subroutine read_sparse_real

end module readsparsefiles
