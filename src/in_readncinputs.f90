!> \file in_readncinputs.f90
!!  Helpers to read the NetCDF-4 input files of the solver (issue #437)

!>
!! uDALES: Urbanized Dutch Atmospheric Large-Eddy Simulation
!>
!! The solver reads its inputs from up to seven NetCDF-4 files, written by udprep or
!! bin/ud_inp2nc (the format is defined in docs/schemas/udales_input_schema.json).  The component
!! file describes the thing, the forcing file the scenario that drives it:
!!
!!   udales.nc.inp.NNN          /init, /ibm/{u,v,w,c}
!!   udales_forcing.nc.inp.NNN  /largescale, /surf, /nudge
!!   veg.nc.inp.NNN             root group, dimension nvegpts (voxels and their properties)
!!   veg_forcing.nc.inp.NNN     /sw (absorbed shortwave)
!!   geometry.nc.inp.NNN        /facets, /viewfactors
!!   seb.nc.inp.NNN             /materials, /init
!!   seb_forcing.nc.inp.NNN     /sw, /lw
!!
!! This module holds the low-level routines only; it depends on nothing but modmpi, modglobal
!! and netcdf, so that any reader (modibm, vegetation, modtimedep, ...) can use it.  The
!! routines run on rank 0; every error aborts through MPI_ABORT with a message that names the
!! file.  Rank 0 reads and the caller broadcasts, as the namelist reader does.
!!
!! Python dimensions (C order) are reversed in Fortran: a Python variable (n, m) is
!! a Fortran variable with shape (m, n) in the file.  nc_read_*_cols therefore reads each
!! Python column straight into one column a(:, c) of an (n, m) target with start/count, so
!! no transposed temporary exists.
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
module readncinputs
  use netcdf
  use mpi
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use modmpi, only : comm3d
  use ncinputschema, only : STEM_UDALES, STEM_UDALES_FORCING, STEM_VEG, STEM_VEG_FORCING, &
                            STEM_GEOMETRY, STEM_SEB, STEM_SEB_FORCING
  implicit none
  private

  !> Experiment number of the input files.  Not taken from modglobal: modglobal itself reads
  !! zf from udales.nc.inp (initglobal), so this module must not depend on it.  Set with
  !! nc_set_expnr (read_input_counts and initglobal do).
  integer, save :: nc_expnr = -1

  public :: STEM_UDALES, STEM_UDALES_FORCING, STEM_VEG, STEM_VEG_FORCING, &
            STEM_GEOMETRY, STEM_SEB, STEM_SEB_FORCING
  public :: nc_set_expnr, nc_fail, nc_open_input, nc_close_input, nc_group, nc_dimlen, &
            nc_has_var, nc_read, nc_read_r2, nc_read_i2_cols, nc_read_r2_cols, nc_read_r2_col, nc_read_r2_row, &
            nc_varid_r2, nc_var_dimlen, nc_case_dir, nc_input_name, nc_group_path, nc_input_exists, &
            nc_get_str_att, nc_get_grp_str_att, nc_cmp_att_int, nc_cmp_att_dbl

  !> Generic reader of 1-d variables (2-d readers are explicit, see 'Dimension order' below).
  !! A zero-length target is checked but not read.
  interface nc_read
    module procedure nc_read_r1, nc_read_i1
  end interface nc_read

contains

  !> Abort the run with a message naming the file; appends nf90_strerror when status /= 0.
  subroutine nc_fail(fname, what, status)
    character(len=*), intent(in)  :: fname, what
    integer, intent(in), optional :: status
    integer :: ierr

    if (present(status)) then
      if (status /= nf90_noerr) then
        write(0, '(3A)') 'ERROR: ', trim(fname)//' ', trim(what)//' ('//trim(nf90_strerror(status))//')'
        flush(0)
        call MPI_ABORT(comm3d, 1, ierr)
        stop 1
      end if
    end if
    write(0, '(3A)') 'ERROR: ', trim(fname)//' ', trim(what)
    flush(0)
    call MPI_ABORT(comm3d, 1, ierr)
    stop 1
  end subroutine nc_fail

  subroutine nc_set_expnr(expnr)
    integer, intent(in) :: expnr
    nc_expnr = expnr
  end subroutine nc_set_expnr

  !> Name of the input file with the given stem for the current experiment number.
  function nc_input_name(stem) result(fname)
    character(len=*), intent(in) :: stem
    character(len=len(stem)+3)   :: fname
    if (nc_expnr < 0) call nc_fail(stem, 'internal error: experiment number not set (nc_set_expnr)')
    write(fname, '(A,I3.3)') stem, nc_expnr
  end function nc_input_name

  !> Does the input file with the given stem exist for the current experiment number?
  logical function nc_input_exists(stem)
    character(len=*), intent(in) :: stem
    inquire(file=trim(nc_input_name(stem)), exist=nc_input_exists)
  end function nc_input_exists

  !> Global string attribute `key` of an open file.  Aborts naming the file if it is missing, is
  !! not a character attribute, or is longer than the result (256 characters; nf90_get_att would
  !! overflow the buffer).  With sigid = .true. it must be an input signature: exactly 64
  !! characters, lowercase hex (an empty or malformed id is refused).
  function nc_get_str_att(ncid, key, fname, sigid) result(val)
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: key, fname
    logical, intent(in), optional :: sigid
    character(len=256)           :: val
    integer :: status, xt, n, i
    character(len=32) :: sn

    val = ''
    status = nf90_inquire_attribute(ncid, nf90_global, key, xtype=xt, len=n)
    if (status /= nf90_noerr) call nc_fail(fname, 'global attribute '//key//' is missing', status)
    if (xt /= nf90_char) call nc_fail(fname, 'global attribute '//key//' is not a character string')
    if (n > len(val)) then
      write(sn, '(I0)') n
      call nc_fail(fname, 'global attribute '//key//' is '//trim(sn)//' characters long (more than the '// &
                   'accepted maximum); the file is corrupt')
    end if
    if (n > 0) then
      status = nf90_get_att(ncid, nf90_global, key, val)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot read global attribute '//key, status)
    end if
    if (present(sigid)) then
      if (sigid) then
        if (len_trim(val) /= 64) then
          write(sn, '(I0)') len_trim(val)
          call nc_fail(fname, 'global attribute '//key//' must be a 64-character signature id, found '// &
                       trim(sn)//' characters; the file is corrupt or not made by uDALES')
        end if
        do i = 1, 64
          if (index('0123456789abcdef', val(i:i)) == 0) &
            call nc_fail(fname, 'global attribute '//key//' is not lowercase hexadecimal (a signature id)')
        end do
      end if
    end if
  end function nc_get_str_att

  !> Group-level string attribute `key` of an open group `grpid`.  Same checks as nc_get_str_att;
  !! error messages name the group path.
  function nc_get_grp_str_att(grpid, key, fname, sigid) result(val)
    integer, intent(in)           :: grpid
    character(len=*), intent(in)  :: key, fname
    logical, intent(in), optional :: sigid
    character(len=256)            :: val
    integer :: status, xt, n, i
    character(len=32)  :: sn
    character(len=256) :: path

    val = ''
    path = nc_group_path(grpid)
    status = nf90_inquire_attribute(grpid, nf90_global, key, xtype=xt, len=n)
    if (status /= nf90_noerr) call nc_fail(fname, 'attribute '//key//' of group '//trim(path)//' is missing', status)
    if (xt /= nf90_char) call nc_fail(fname, 'attribute '//key//' of group '//trim(path)//' is not a character string')
    if (n > len(val)) then
      write(sn, '(I0)') n
      call nc_fail(fname, 'attribute '//key//' of group '//trim(path)//' is '//trim(sn)// &
                   ' characters long (more than the accepted maximum); the file is corrupt')
    end if
    if (n > 0) then
      status = nf90_get_att(grpid, nf90_global, key, val)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot read attribute '//key//' of group '//trim(path), status)
    end if
    if (present(sigid)) then
      if (sigid) then
        if (len_trim(val) /= 64) then
          write(sn, '(I0)') len_trim(val)
          call nc_fail(fname, 'attribute '//key//' of group '//trim(path)//' must be a 64-character signature id, found '// &
                       trim(sn)//' characters; the file is corrupt or not made by uDALES')
        end if
        do i = 1, 64
          if (index('0123456789abcdef', val(i:i)) == 0) &
            call nc_fail(fname, 'attribute '//key//' of group '//trim(path)//' is not lowercase hexadecimal (a signature id)')
        end do
      end if
    end if
  end function nc_get_grp_str_att

  !> The directory the solver runs in (as the user would pass it to bin/ud_inp2nc).
  subroutine nc_case_dir(dir)
    character(len=*), intent(out) :: dir
    integer :: st
    call get_environment_variable('PWD', dir, status=st)
    if (st /= 0 .or. len_trim(dir) == 0) dir = '.'
  end subroutine nc_case_dir

  !> Open the input file with the given stem for reading.  If it does not exist and legacy text
  !! inputs of that kind do, the message says how to convert them.
  subroutine nc_open_input(stem, ncid, fname)
    character(len=*), intent(in)  :: stem
    integer, intent(out)          :: ncid
    character(len=*), intent(out) :: fname
    character(len=4096) :: legacy, dir
    logical :: ex
    integer :: status

    fname = nc_input_name(stem)
    inquire(file=trim(fname), exist=ex)
    if (.not. ex) then
      call legacy_names(stem, nc_expnr, legacy)
      if (len_trim(legacy) > 0) then
        call nc_case_dir(dir)
        call nc_fail(fname, 'file not found, but found legacy text inputs ('//trim(legacy)// &
                     '); convert them with: bin/ud_inp2nc '//trim(dir))
      end if
      call nc_fail(fname, 'file not found (create it with udprep or bin/ud_inp2nc <case dir>)')
    end if
    status = nf90_open(trim(fname), nf90_nowrite, ncid)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot open as NetCDF-4', status)
  end subroutine nc_open_input

  subroutine nc_close_input(ncid, fname)
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: fname
    integer :: status
    status = nf90_close(ncid)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot close', status)
  end subroutine nc_close_input

  !> Comma separated list of the legacy text files, of the kind of file `stem`, that exist
  !! (the names bin/ud_inp2nc converts into it).
  subroutine legacy_names(stem, expnr, list)
    character(len=*), intent(in)  :: stem
    integer, intent(in)           :: expnr
    character(len=*), intent(out) :: list
    character(len=64) :: cand(40)
    character(len=3)  :: e
    character(len=1)  :: x
    integer :: n, i, g
    logical :: ex

    write(e, '(I3.3)') expnr
    n = 0
    select case (stem)
    case (STEM_UDALES)
      cand(1) = 'prof.inp.'//e; cand(2) = 'scalar.inp.'//e
      n = 2
      do g = 1, 4
        x = 'uvwc'(g:g)
        cand(n+1) = 'solid_'//x//'.txt'
        cand(n+2) = 'fluid_boundary_'//x//'.txt'
        cand(n+3) = 'facet_sections_'//x//'.txt'
        n = n + 3
      end do
    case (STEM_UDALES_FORCING)
      cand(1) = 'lscale.inp.'//e; cand(2) = 'timedepsurf.inp.'//e; cand(3) = 'timedepnudge.inp.'//e
      n = 3
    case (STEM_VEG)
      cand(1) = 'veg.inp.'//e; cand(2) = 'veg_params.inp.'//e
      n = 2
    case (STEM_VEG_FORCING)
      cand(1) = 'sveg.inp.'//e
      n = 1
    case (STEM_GEOMETRY)
      cand(1) = 'facets.inp.'//e; cand(2) = 'facetarea.inp.'//e; cand(3) = 'svf.inp.'//e
      cand(4) = 'vfsparse.inp.'//e; cand(5) = 'vf.nc.inp.'//e
      n = 5
    case (STEM_SEB)
      cand(1) = 'factypes.inp.'//e; cand(2) = 'Tfacinit.inp.'//e; cand(3) = 'Tfacinit_layers.inp.'//e
      n = 3
    case (STEM_SEB_FORCING)
      cand(1) = 'netsw.inp.'//e; cand(2) = 'timedepsw.inp.'//e; cand(3) = 'timedeplw.inp.'//e
      n = 3
    end select
    list = ''
    do i = 1, n
      inquire(file=trim(cand(i)), exist=ex)
      if (.not. ex) cycle
      if (len_trim(list) == 0) then
        list = trim(cand(i))
      else if (len_trim(list) + len_trim(cand(i)) + 3 < len(list)) then
        list = trim(list)//', '//trim(cand(i))
      end if
    end do
  end subroutine legacy_names

  !> Path of a group, e.g. /ibm/u (for messages).
  function nc_group_path(grpid) result(path)
    integer, intent(in) :: grpid
    character(len=256)  :: path
    integer :: status, n
    path = '?'
    status = nf90_inq_grpname_full(grpid, n, path)
    if (status /= nf90_noerr) path = '?'
  end function nc_group_path

  !> Id of the group with the given full path ("/ibm/u"; "/" is the root group).
  !! An absent group aborts if `required`, else returns -1.
  integer function nc_group(ncid, path, fname, required)
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: path, fname
    logical, intent(in)          :: required
    integer :: status, grp

    nc_group = ncid
    if (trim(path) == '/') return
    status = nf90_inq_grp_full_ncid(ncid, trim(path), grp)
    if (status /= nf90_noerr) then
      if (required) call nc_fail(fname, 'required group '//trim(path)//' is missing')
      nc_group = -1
    else
      nc_group = grp
    end if
  end function nc_group

  !> Compare the global integer attribute `key` of an open file with `want`.  `diff` is empty if
  !! they agree, else one clause for a stale-input message: "<key> missing in file, <who>=<want>",
  !! "<key><wrongtype>, <who>=<want>" (not one int) or "<key> file=<have> <who>=<want>".
  subroutine nc_cmp_att_int(ncid, fname, key, want, who, wrongtype, diff)
    integer, intent(in)           :: ncid, want
    character(len=*), intent(in)  :: fname, key, who, wrongtype
    character(len=*), intent(out) :: diff
    integer :: have, st, t, n
    character(len=64) :: a, b
    diff = ''
    write(b, '(I0)') want
    st = nf90_inquire_attribute(ncid, nf90_global, key, xtype=t, len=n)
    if (st /= nf90_noerr) then
      diff = key//' missing in file, '//who//'='//trim(b)
      return
    end if
    if (t /= nf90_int .or. n /= 1) then
      diff = key//wrongtype//', '//who//'='//trim(b)
      return
    end if
    st = nf90_get_att(ncid, nf90_global, key, have)
    if (st /= nf90_noerr) call nc_fail(fname, 'cannot read attribute '//key, st)
    write(a, '(I0)') have
    if (have /= want) diff = key//' file='//trim(a)//' '//who//'='//trim(b)
  end subroutine nc_cmp_att_int

  !> As nc_cmp_att_int for a double attribute.  Equal means |have-want| <= rtol*max(|have|,|want|)
  !! (rtol = 0: exactly).  Numbers are written with format `fmt` (e.g. '(G0)'), left-adjusted.
  subroutine nc_cmp_att_dbl(ncid, fname, key, want, rtol, fmt, who, wrongtype, diff)
    integer, intent(in)           :: ncid
    real, intent(in)              :: want
    real(kind=8), intent(in)      :: rtol
    character(len=*), intent(in)  :: fname, key, fmt, who, wrongtype
    character(len=*), intent(out) :: diff
    real(kind=8) :: have
    integer :: st, t, n
    character(len=64) :: a, b
    diff = ''
    write(b, fmt) want
    b = adjustl(b)
    st = nf90_inquire_attribute(ncid, nf90_global, key, xtype=t, len=n)
    if (st /= nf90_noerr) then
      diff = key//' missing in file, '//who//'='//trim(b)
      return
    end if
    if (t /= nf90_double .or. n /= 1) then
      diff = key//wrongtype//', '//who//'='//trim(b)
      return
    end if
    st = nf90_get_att(ncid, nf90_global, key, have)
    if (st /= nf90_noerr) call nc_fail(fname, 'cannot read attribute '//key, st)
    write(a, fmt) real(have)
    a = adjustl(a)
    ! A non-finite value must not reach the ordered comparison: it signals under -ffpe-trap=invalid / -fpe0.
    if (.not. ieee_is_finite(have) .or. .not. ieee_is_finite(real(want, 8))) then
      diff = key//' file='//trim(a)//' '//who//'='//trim(b)
    else if (.not. (abs(have - real(want, 8)) <= rtol*max(abs(have), abs(real(want, 8))))) then
      diff = key//' file='//trim(a)//' '//who//'='//trim(b)
    end if
  end subroutine nc_cmp_att_dbl

  logical function nc_has_var(grpid, name)
    integer, intent(in)          :: grpid
    character(len=*), intent(in) :: name
    integer :: varid
    nc_has_var = nf90_inq_varid(grpid, trim(name), varid) == nf90_noerr
  end function nc_has_var

  !> Length of dimension `name`, searched in the group and then its ancestors.  Aborts if absent.
  integer function nc_dimlen(grpid, name, fname)
    integer, intent(in)          :: grpid
    character(len=*), intent(in) :: name, fname
    integer :: dimid, status, n

    status = nf90_inq_dimid(grpid, trim(name), dimid)
    if (status /= nf90_noerr) &
      call nc_fail(fname, 'dimension '//trim(name)//' is missing in group '// &
                   trim(nc_group_path(grpid)), status)
    status = nf90_inquire_dimension(grpid, dimid, len=n)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot inquire dimension '//trim(name), status)
    nc_dimlen = n
  end function nc_dimlen

  ! ---------------------------------------------------------------- readers
  !
  ! Dimension order.  The files are written by netCDF4-python in C order; the Fortran API
  ! lists the dimensions of a variable in the REVERSE order.  Every reader below takes the
  ! expected dimension NAMES in the PYTHON (C) order as a comma separated string, e.g.
  ! 'time_nudge,zt', and checks names and lengths, so a square variable cannot be read
  ! transposed (a variable that uses the same dimension on both axes cannot be protected by
  ! names, since both orders read the same names):
  !
  !   Python (n, m)  <->  Fortran file shape (m, n)
  !   nc_read_r2        whole variable; the target a has the FORTRAN file shape, a(m, n)
  !                     (Python (time_nudge, zt) -> a(zt, time))
  !   nc_read_i2_cols   Python (n, m) variable into a(n, m): Python column c (all n rows) is
  !                     read with start/count straight into a(:, c); no transposed temporary
  !                     (Python (nsolpts, ijk) -> pts(nsolpts, 3))
  ! The 1-d readers take the dimension name optionally.

  !> Variable id after checking type, then the dimension names (Python order, comma separated;
  !! empty = names not checked) and the lengths.  `shp` is the expected Fortran file shape.
  integer function checked_varid(grpid, name, fname, xtype, shp, pydims)
    integer, intent(in)          :: grpid, xtype, shp(:)
    character(len=*), intent(in) :: name, fname, pydims
    integer :: status, varid, xt, nd, i, dimids(NF90_MAX_VAR_DIMS), n
    character(len=512) :: what, a, b, actual
    character(len=NF90_MAX_NAME) :: dn

    what = 'variable '//trim(name)//' in group '//trim(nc_group_path(grpid))
    status = nf90_inq_varid(grpid, trim(name), varid)
    if (status /= nf90_noerr) call nc_fail(fname, 'required '//trim(what)//' is missing')
    status = nf90_inquire_variable(grpid, varid, xtype=xt, ndims=nd, dimids=dimids)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot inquire '//trim(what), status)
    if (xt /= xtype) &
      call nc_fail(fname, trim(what)//' has type '//trim(xtype_name(xt))//', expected '//trim(xtype_name(xtype)))
    if (nd /= size(shp)) then
      write(a, '(I0)') nd; write(b, '(I0)') size(shp)
      call nc_fail(fname, trim(what)//' has '//trim(a)//' dimensions, expected '//trim(b))
    end if
    ! actual names, Python order = reverse of the Fortran order
    actual = ''
    do i = nd, 1, -1
      status = nf90_inquire_dimension(grpid, dimids(i), name=dn)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot inquire dimension of '//trim(what), status)
      if (len_trim(actual) > 0) then
        actual = trim(actual)//','//trim(dn)
      else
        actual = dn
      end if
    end do
    if (len_trim(pydims) == 0 .and. size(shp) > 1) &
      call nc_fail(fname, trim(what)//': internal error, a 2-d read needs the expected dimension names')
    if (len_trim(pydims) > 0) then
      if (trim(actual) /= trim(pydims)) &
        call nc_fail(fname, trim(what)//' has dimensions ('//trim(actual)//'), expected ('// &
                     trim(pydims)//')')
    end if
    do i = 1, nd
      status = nf90_inquire_dimension(grpid, dimids(i), len=n, name=dn)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot inquire dimension of '//trim(what), status)
      if (n /= shp(i)) then
        write(a, '(I0)') n; write(b, '(I0)') shp(i)
        call nc_fail(fname, trim(what)//': dimension '//trim(dn)//' has length '//trim(a)// &
                     ', expected '//trim(b))
      end if
    end do
    checked_varid = varid
  end function checked_varid

  function xtype_name(xt) result(s)
    integer, intent(in) :: xt
    character(len=16)   :: s
    select case (xt)
    case (nf90_byte);   s = 'byte'
    case (nf90_char);   s = 'char'
    case (nf90_short);  s = 'short'
    case (nf90_int);    s = 'int'
    case (nf90_float);  s = 'float'
    case (nf90_double); s = 'double'
    case (nf90_int64);  s = 'int64'
    case (nf90_string); s = 'string'
    case default;       write(s, '(A,I0)') 'type ', xt
    end select
  end function xtype_name

  !> Length of dimension `dname` of variable `name` (one of the dimensions of the variable
  !! itself, so a same-named dimension of another group cannot be picked up).
  integer function nc_var_dimlen(grpid, name, fname, dname)
    integer, intent(in)          :: grpid
    character(len=*), intent(in) :: name, fname, dname
    integer :: status, varid, nd, i, dimids(NF90_MAX_VAR_DIMS), n
    character(len=NF90_MAX_NAME) :: dn

    status = nf90_inq_varid(grpid, trim(name), varid)
    if (status /= nf90_noerr) &
      call nc_fail(fname, 'required variable '//trim(name)//' in group '//trim(nc_group_path(grpid))//' is missing')
    status = nf90_inquire_variable(grpid, varid, ndims=nd, dimids=dimids)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot inquire variable '//trim(name), status)
    do i = 1, nd
      status = nf90_inquire_dimension(grpid, dimids(i), name=dn, len=n)
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot inquire dimension of '//trim(name), status)
      if (trim(dn) == trim(dname)) then
        nc_var_dimlen = n
        return
      end if
    end do
    call nc_fail(fname, 'variable '//trim(name)//' in group '//trim(nc_group_path(grpid))// &
                 ' has no dimension '//trim(dname))
    nc_var_dimlen = -1
  end function nc_var_dimlen

  subroutine nc_read_r1(grpid, name, fname, a, pydims)
    integer, intent(in)          :: grpid
    character(len=*), intent(in) :: name, fname
    real, intent(out)            :: a(:)
    character(len=*), intent(in), optional :: pydims
    integer :: varid, status
    varid = checked_varid(grpid, name, fname, nf90_double, (/ size(a) /), opt(pydims))
    if (size(a) == 0) return
    status = nf90_get_var(grpid, varid, a)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot read '//trim(name), status)
  end subroutine nc_read_r1

  subroutine nc_read_i1(grpid, name, fname, a, pydims)
    integer, intent(in)          :: grpid
    character(len=*), intent(in) :: name, fname
    integer, intent(out)         :: a(:)
    character(len=*), intent(in), optional :: pydims
    integer :: varid, status
    varid = checked_varid(grpid, name, fname, nf90_int, (/ size(a) /), opt(pydims))
    if (size(a) == 0) return
    status = nf90_get_var(grpid, varid, a)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot read '//trim(name), status)
  end subroutine nc_read_i1

  function opt(s) result(r)
    character(len=*), intent(in), optional :: s
    character(len=256) :: r
    r = ''
    if (present(s)) r = s
  end function opt

  !> Whole 2-d variable into a(m, n) = the Fortran file shape; `pydims` = Python order, 'n_name,m_name'.
  subroutine nc_read_r2(grpid, name, fname, a, pydims)
    integer, intent(in)          :: grpid
    character(len=*), intent(in) :: name, fname, pydims
    real, intent(out)            :: a(:,:)
    integer :: varid, status
    varid = checked_varid(grpid, name, fname, nf90_double, (/ size(a,1), size(a,2) /), pydims)
    if (size(a) == 0) return
    status = nf90_get_var(grpid, varid, a)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot read '//trim(name), status)
  end subroutine nc_read_r2

  !> One column c (of ncols) of a Python (n, ncols) double variable into a(n); `pydims` = 'n_name,m_name'.
  subroutine nc_read_r2_col(grpid, name, fname, c, ncols, a, pydims)
    integer, intent(in)          :: grpid, c, ncols
    character(len=*), intent(in) :: name, fname, pydims
    real, intent(out)            :: a(:)
    integer :: varid, status, n
    n = size(a)
    varid = checked_varid(grpid, name, fname, nf90_double, (/ ncols, n /), pydims)
    if (n == 0) return
    status = nf90_get_var(grpid, varid, a, start=(/ c, 1 /), count=(/ 1, n /))
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot read '//trim(name), status)
  end subroutine nc_read_r2_col

  !> One row r (of nrows) of a Python (nrows, n) double variable into a(n); `pydims` = 'nrows_name,n_name'.
  !! (Python (time_nudge, zt), row = one time level -> a(zt).)
  !! `nc_varid_r2` checks the variable (type, shape, dimension names) once and returns its id,
  !! also when nrows or n is 0; `nc_read_r2_row` then reads one row of the checked variable.
  integer function nc_varid_r2(grpid, name, fname, nrows, n, pydims)
    integer, intent(in)          :: grpid, nrows, n
    character(len=*), intent(in) :: name, fname, pydims
    nc_varid_r2 = checked_varid(grpid, name, fname, nf90_double, (/ n, nrows /), pydims)
  end function nc_varid_r2

  subroutine nc_read_r2_row(grpid, varid, name, fname, r, a)
    integer, intent(in)          :: grpid, varid, r
    character(len=*), intent(in) :: name, fname
    real, intent(out)            :: a(:)
    integer :: status, n
    n = size(a)
    if (n == 0) return
    status = nf90_get_var(grpid, varid, a, start=(/ 1, r /), count=(/ n, 1 /))
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot read '//trim(name), status)
  end subroutine nc_read_r2_row

  subroutine nc_read_i2_cols(grpid, name, fname, a, pydims)
    integer, intent(in)          :: grpid
    character(len=*), intent(in) :: name, fname, pydims
    integer, intent(out)         :: a(:,:)
    integer :: varid, status, c, n, m
    n = size(a, 1); m = size(a, 2)
    varid = checked_varid(grpid, name, fname, nf90_int, (/ m, n /), pydims)
    if (n == 0 .or. m == 0) return
    do c = 1, m
      status = nf90_get_var(grpid, varid, a(:, c), start=(/ c, 1 /), count=(/ 1, n /))
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot read '//trim(name), status)
    end do
  end subroutine nc_read_i2_cols

  !> Python (n, m) double variable into a(n, m), read column by column (no transposed temporary).
  subroutine nc_read_r2_cols(grpid, name, fname, a, pydims)
    integer, intent(in)          :: grpid
    character(len=*), intent(in) :: name, fname, pydims
    real, intent(out)            :: a(:,:)
    integer :: varid, status, c, n, m
    n = size(a, 1); m = size(a, 2)
    varid = checked_varid(grpid, name, fname, nf90_double, (/ m, n /), pydims)
    if (n == 0 .or. m == 0) return
    do c = 1, m
      status = nf90_get_var(grpid, varid, a(:, c), start=(/ c, 1 /), count=(/ 1, n /))
      if (status /= nf90_noerr) call nc_fail(fname, 'cannot read '//trim(name), status)
    end do
  end subroutine nc_read_r2_cols

end module readncinputs
