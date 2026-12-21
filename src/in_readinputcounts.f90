!> \file in_readinputcounts.f90
!!  Counts from the dimensions of the NetCDF input files, and the stale-input checks (issue #437)

!>
!! uDALES: Urbanized Dutch Atmospheric Large-Eddy Simulation
!>
!! read_input_counts opens the NetCDF input files the case needs, checks that they belong to
!! the namoptions (input signature), checks that every group the solver reads is present, and
!! sets the derived counts from the file dimensions:
!!
!!   nsolpts_{u,v,w,c}, nbndpts_{u,v,w,c}, nfctsecs_{u,v,w,c}   (modibm)   /ibm/<grid> dimensions
!!   ntrees                                                     (modglobal) veg.nc.inp nvegpts
!!   ntimedep{surf,nudge}                                       (modtimedep) udales_forcing time_surf, time_nudge
!!
!! Files (rev. 4 layout): udales.nc.inp and udales_forcing.nc.inp always; veg.nc.inp iff ltrees;
!! veg_forcing.nc.inp iff ltrees and (itree_mode == TREE_MODE_SVEG or the file exists).  Each
!! forcing file records the signature_id of the component file it drives
!! (component_signature_id); a mismatch aborts naming both files.  zt (udales, udales_forcing)
!! and nvegpts (veg, veg_forcing) are checked across the pair.  time_largescale and time_sw must
!! be 1 (constant): time-dependent large-scale forcing / vegetation shortwave are not supported.
!! ntimedeplw and ntimedepsw (facet/SEB inputs, still text) remain namelist keys.
!!
!! The namelist keys of the same names are still accepted but ignored (one warning line).
!! It is a separate module from readncinputs because it uses modibm and modtimedep, which in
!! turn use the helpers of readncinputs.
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
module readinputcounts
  use netcdf
  use mpi
  use modmpi,        only : myid, comm3d, mpierr
  use readncinputs
  implicit none
  private

  public :: read_input_counts

  integer, parameter :: INPUT_FORMAT = 1
  character(len=1), parameter :: GRIDS(4) = (/ 'u', 'v', 'w', 'c' /)

contains

  !> Rank 0 reads the counts from the files; all ranks get them by MPI_BCAST.
  subroutine read_input_counts
    use modglobal, only : ntrees, ltrees, libm, nsv, ltempeq, lmoist, lwritefac, iwallmom, iexpnr, &
                          itree_mode, TREE_MODE_SVEG
    use modibm,    only : nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
                          nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
                          nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c
    use modtimedep, only : ltimedepsurf, ltimedepnudge, ntimedepsurf, ntimedepnudge

    integer, parameter :: NCNT = 15
    integer :: cnt(NCNT)   ! 1-4 nsolpts, 5-8 nbndpts, 9-12 nfctsecs (u,v,w,c), 13 nvegpts, 14-15 ntimedep(surf,nudge)
    integer :: nsol(4), nbnd(4), nsec(4)
    integer :: ncid, ncidf, g, grp, nz, nzf, nv, nvf, nt
    character(len=256) :: fname, fnamef, sig, csig
    character(len=1024) :: dir
    character(len=64)  :: a, b
    logical :: needc

    cnt = 0
    call nc_set_expnr(iexpnr)
    if (myid == 0) then
      call warn_deprecated_keys

      ! ---- udales.nc.inp: always
      call nc_open_input(STEM_UDALES, ncid, fname)
      call check_signature(ncid, fname, 'udales', .true.)
      call check_zt(ncid, fname)
      sig = nc_get_str_att(ncid, 'signature_id', fname, .true.)
      nz = nc_dimlen(ncid, 'zt', fname)
      grp = nc_group(ncid, '/init', fname, .true.)   ! required: aborts if absent

      nsol = 0; nbnd = 0; nsec = 0
      if (libm) then
        grp = nc_group(ncid, '/ibm', fname, .true.)
        needc = ltempeq .or. lmoist .or. nsv > 0 .or. lwritefac
        do g = 1, 4
          if (g < 4) then
            call ibm_counts(ncid, fname, GRIDS(g), .true., iwallmom > 1, nsol(g), nbnd(g), nsec(g))
          else
            call ibm_counts(ncid, fname, GRIDS(g), needc, .true., nsol(g), nbnd(g), nsec(g))
          end if
        end do
      end if
      call nc_close_input(ncid, fname)
      cnt(1:4) = nsol; cnt(5:8) = nbnd; cnt(9:12) = nsec

      ! ---- udales_forcing.nc.inp: always
      call nc_open_input(STEM_UDALES_FORCING, ncidf, fnamef)
      call check_signature(ncidf, fnamef, 'udales_forcing', .false.)
      csig = nc_get_str_att(ncidf, 'component_signature_id', fnamef, .true.)
      call check_component(fnamef, csig, fname, sig)
      nzf = nc_dimlen(ncidf, 'zt', fnamef)
      call check_same_dim('zt', fname, nz, fnamef, nzf)
      call check_zt(ncidf, fnamef)
      grp = nc_group(ncidf, '/largescale', fnamef, .false.)
      if (grp >= 0) then
        nt = nc_dimlen(grp, 'time_largescale', fnamef)
        if (nt > 1) then
          write(a, '(I0)') nt
          call nc_fail(fnamef, 'time_largescale = '//trim(a)//': time-dependent large-scale forcing is not supported yet '// &
                       '(a constant forcing has time_largescale = 1)')
        end if
      end if
      ! /surf and /nudge: the series lengths; they size the arrays that read_timedep_surf /
      ! read_timedep_nudge fill
      if (ltimedepsurf) then
        grp = nc_group(ncidf, '/surf', fnamef, .true.)
        cnt(14) = nc_dimlen(grp, 'time_surf', fnamef)
      end if
      if (ltimedepnudge) then
        grp = nc_group(ncidf, '/nudge', fnamef, .true.)
        cnt(15) = nc_dimlen(grp, 'time_nudge', fnamef)
        nzf = nc_dimlen(grp, 'zt', fnamef)
        if (nzf /= nz) then
          write(a, '(I0)') nzf; write(b, '(I0)') nz
          call nc_fail(fnamef, 'group /nudge dimension zt='//trim(a)//' differs from zt='//trim(b)//' of '// &
                       trim(fname)//'. '//rerun_hint())
        end if
      end if
      call nc_close_input(ncidf, fnamef)

      ! ---- veg.nc.inp: iff ltrees; veg_forcing.nc.inp iff ltrees and (itree_mode == SVEG or it exists)
      if (ltrees) then
        call nc_open_input(STEM_VEG, ncid, fname)
        call check_signature(ncid, fname, 'veg', .false.)
        sig = nc_get_str_att(ncid, 'signature_id', fname, .true.)
        nv = nc_dimlen(ncid, 'nvegpts', fname)
        cnt(13) = nv
        call nc_close_input(ncid, fname)

        if (itree_mode == TREE_MODE_SVEG .or. nc_input_exists(STEM_VEG_FORCING)) then
          if (.not. nc_input_exists(STEM_VEG_FORCING)) then
            call nc_case_dir(dir)
            call nc_fail(nc_input_name(STEM_VEG_FORCING), 'itree_mode = 2 needs the absorbed shortwave in '// &
                         'veg_forcing.nc.inp (group /sw), but the file is missing; convert sveg.inp.'// &
                         expnr_str(iexpnr)//' with: bin/ud_inp2nc '//trim(dir))
          end if
          call nc_open_input(STEM_VEG_FORCING, ncidf, fnamef)
          call check_signature(ncidf, fnamef, 'veg_forcing', .false.)
          csig = nc_get_str_att(ncidf, 'component_signature_id', fnamef, .true.)
          call check_component(fnamef, csig, fname, sig)
          nvf = nc_dimlen(ncidf, 'nvegpts', fnamef)
          call check_same_dim('nvegpts', fname, nv, fnamef, nvf)
          grp = nc_group(ncidf, '/sw', fnamef, .true.)
          nt = nc_dimlen(grp, 'time_sw', fnamef)
          if (nt > 1) then
            write(a, '(I0)') nt
            call nc_fail(fnamef, 'time_sw = '//trim(a)//': time-dependent vegetation shortwave is not supported yet '// &
                         '(a constant shortwave has time_sw = 1)')
          end if
          call nc_close_input(ncidf, fnamef)
        end if
      end if
    end if

    call MPI_BCAST(cnt, NCNT, MPI_INTEGER, 0, comm3d, mpierr)

    nsolpts_u = cnt(1);  nsolpts_v = cnt(2);  nsolpts_w = cnt(3);  nsolpts_c = cnt(4)
    nbndpts_u = cnt(5);  nbndpts_v = cnt(6);  nbndpts_w = cnt(7);  nbndpts_c = cnt(8)
    nfctsecs_u = cnt(9); nfctsecs_v = cnt(10); nfctsecs_w = cnt(11); nfctsecs_c = cnt(12)
    ntrees = cnt(13)
    ! only the series that are on were counted; the others keep their namelist value
    if (ltimedepsurf) ntimedepsurf = cnt(14)
    if (ltimedepnudge) ntimedepnudge = cnt(15)
  end subroutine read_input_counts

  function expnr_str(n) result(r)
    integer, intent(in) :: n
    character(len=3) :: r
    write(r, '(I3.3)') n
  end function expnr_str

  !> The forcing file must drive the component file it sits next to.
  subroutine check_component(fforcing, csig, fcomp, sig)
    character(len=*), intent(in) :: fforcing, csig, fcomp, sig
    if (trim(csig) /= trim(sig)) &
      call nc_fail(fforcing, 'component_signature_id '//trim(csig)//' does not match signature_id '// &
                   trim(sig)//' of '//trim(fcomp)//': the forcing file was built for another '// &
                   'version of '//trim(fcomp)//'. '//rerun_hint())
  end subroutine check_component

  !> A dimension shared by a component file and its forcing file must have one length.
  subroutine check_same_dim(dname, fcomp, ncomp, fforcing, nforcing)
    character(len=*), intent(in) :: dname, fcomp, fforcing
    integer, intent(in)          :: ncomp, nforcing
    character(len=64) :: a, b
    if (ncomp /= nforcing) then
      write(a, '(I0)') ncomp; write(b, '(I0)') nforcing
      call nc_fail(fforcing, 'dimension '//trim(dname)//'='//trim(b)//' differs from '//trim(dname)//'='// &
                   trim(a)//' of '//trim(fcomp)//'. '//rerun_hint())
    end if
  end subroutine check_same_dim

  !> One warning line, listing the deprecated count keys given in namoptions.
  subroutine warn_deprecated_keys
    use modglobal, only : ntrees
    use modibm,    only : nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
                          nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
                          nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c
    use modtimedep, only : ntimedepsurf, ntimedepnudge
    character(len=1024) :: list
    list = ''
    call add('nsolpts_u', nsolpts_u);   call add('nsolpts_v', nsolpts_v)
    call add('nsolpts_w', nsolpts_w);   call add('nsolpts_c', nsolpts_c)
    call add('nbndpts_u', nbndpts_u);   call add('nbndpts_v', nbndpts_v)
    call add('nbndpts_w', nbndpts_w);   call add('nbndpts_c', nbndpts_c)
    call add('nfctsecs_u', nfctsecs_u); call add('nfctsecs_v', nfctsecs_v)
    call add('nfctsecs_w', nfctsecs_w); call add('nfctsecs_c', nfctsecs_c)
    call add('ntrees', ntrees)
    call add('ntimedepsurf', ntimedepsurf);   call add('ntimedepnudge', ntimedepnudge)
    if (len_trim(list) > 0) &
      write(*, '(A)') 'WARNING: namoptions key(s) '//trim(list)//': deprecated and ignored; '// &
                      'the counts are taken from the dimensions of the NetCDF input files.'
  contains
    subroutine add(key, val)
      character(len=*), intent(in) :: key
      integer, intent(in) :: val
      if (val == -1) return
      if (len_trim(list) == 0) then
        list = key
      else
        list = trim(list)//', '//key
      end if
    end subroutine add
  end subroutine warn_deprecated_keys

  ! ---------------------------------------------------------------- signature

  !> Abort, listing every mismatch, if the file was not made for this namoptions.
  subroutine check_signature(ncid, fname, kind, full)
    use modglobal, only : itot, jtot, ktot, xlen, ylen, nsv, libm, iexpnr
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: fname, kind
    logical, intent(in)          :: full   !< also nsv and libm (udales.nc.inp)
    character(len=4096) :: msg
    character(len=256)  :: sval
    character(len=16)   :: nam
    integer :: status, ival, lval, xt, alen

    ! format version and kind (not namoptions-related: separate messages)
    status = nf90_inquire_attribute(ncid, nf90_global, 'udales_input_format', xtype=xt, len=alen)
    if (status /= nf90_noerr) call nc_fail(fname, 'global attribute udales_input_format is missing; '// &
                                           'not a uDALES input file')
    if (xt /= nf90_int .or. alen /= 1) &
      call nc_fail(fname, 'global attribute udales_input_format has the wrong type (expected one int)')
    status = nf90_get_att(ncid, nf90_global, 'udales_input_format', ival)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot read udales_input_format', status)
    if (ival /= INPUT_FORMAT) then
      write(sval, '(A,I0,A,I0,A)') 'udales_input_format is ', ival, ', this solver reads format ', &
                                   INPUT_FORMAT, '. '
      call nc_fail(fname, trim(sval)//rerun_hint())
    end if
    sval = nc_get_str_att(ncid, 'udales_input_kind', fname)
    if (trim(sval) /= kind) &
      call nc_fail(fname, 'udales_input_kind is "'//trim(sval)//'", expected "'//kind//'"')

    write(nam, '(A,I3.3)') 'namoptions.', iexpnr
    msg = ''
    call cmp_int('sig_itot', itot)
    call cmp_int('sig_jtot', jtot)
    call cmp_int('sig_ktot', ktot)
    ! Exact compare.  The converter stores float(namoptions text) (Python: correctly rounded
    ! decimal -> IEEE double); the solver's real is 8 bytes (-r8 / -fdefault-real-8) and the
    ! namelist read parses the same text.  Both agree exactly for tokens of up to 17
    ! significant digits.  On longer tokens carrying an exponent ifort 2023 can differ by one
    ! ulp from a correctly rounded parse; that would show up here as a mismatch, and the
    ! remedy is to write the length with at most 17 significant digits.
    call cmp_dbl('sig_xlen', xlen)
    call cmp_dbl('sig_ylen', ylen)
    if (full) then
      call cmp_int('sig_nsv', nsv)
      lval = 0
      if (libm) lval = 1
      call cmp_int('sig_libm', lval)
    end if
    if (len_trim(msg) > 0) &
      call nc_fail(fname, 'does not match '//trim(nam)//': '//trim(msg)// &
                   '. '//rerun_hint())
  contains
    subroutine append(s)
      character(len=*), intent(in) :: s
      if (len_trim(msg) + len_trim(s) + 2 >= len(msg)) return
      if (len_trim(msg) == 0) then
        msg = s
      else
        msg = trim(msg)//'; '//trim(s)
      end if
    end subroutine append

    subroutine cmp_int(key, want)
      character(len=*), intent(in) :: key
      integer, intent(in) :: want
      integer :: have, st, t, n
      character(len=64) :: a, b
      write(b, '(I0)') want
      st = nf90_inquire_attribute(ncid, nf90_global, key, xtype=t, len=n)
      if (st /= nf90_noerr) then
        call append(key//' missing in file, namoptions='//trim(b))
        return
      end if
      if (t /= nf90_int .or. n /= 1) then
        call append(key//' has the wrong type in file (expected one int), namoptions='//trim(b))
        return
      end if
      st = nf90_get_att(ncid, nf90_global, key, have)
      if (st /= nf90_noerr) call nc_fail(fname, 'cannot read attribute '//key, st)
      write(a, '(I0)') have
      if (have /= want) call append(key//' file='//trim(a)//' namoptions='//trim(b))
    end subroutine cmp_int

    subroutine cmp_dbl(key, want)
      character(len=*), intent(in) :: key
      real, intent(in) :: want
      real(kind=8) :: have
      integer :: st, t, n
      character(len=64) :: a, b
      write(b, '(G0)') want
      st = nf90_inquire_attribute(ncid, nf90_global, key, xtype=t, len=n)
      if (st /= nf90_noerr) then
        call append(key//' missing in file, namoptions='//trim(b))
        return
      end if
      if (t /= nf90_double .or. n /= 1) then
        call append(key//' has the wrong type in file (expected one double), namoptions='//trim(b))
        return
      end if
      st = nf90_get_att(ncid, nf90_global, key, have)
      if (st /= nf90_noerr) call nc_fail(fname, 'cannot read attribute '//key, st)
      write(a, '(G0)') have
      if (have /= real(want, 8)) call append(key//' file='//trim(a)//' namoptions='//trim(b))
    end subroutine cmp_dbl
  end subroutine check_signature

  !> Advice appended to every stale-input message, with the directory the solver runs in.
  function rerun_hint() result(h)
    character(len=1100) :: h
    character(len=1024) :: dir
    call nc_case_dir(dir)
    h = 'Rerun preprocessing or bin/ud_inp2nc --force '//trim(dir)//'.'
  end function rerun_hint

  !> The vertical dimension must be ktot.
  subroutine check_zt(ncid, fname)
    use modglobal, only : ktot
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: fname
    character(len=64) :: a, b
    integer :: n
    n = nc_dimlen(ncid, 'zt', fname)
    if (n /= ktot) then
      write(a, '(I0)') n; write(b, '(I0)') ktot
      call nc_fail(fname, 'dimension zt='//trim(a)//' differs from namoptions ktot='//trim(b)// &
                   '. '//rerun_hint())
    end if
  end subroutine check_zt

  ! ---------------------------------------------------------------- IBM

  !> Counts of one staggered grid from the dimensions of group /ibm/<grid>.
  !! `required`: the solver reads this grid (absent group aborts).  `need_bnd`: it reads
  !! boundary and sections too (absent variables abort).  This one routine serves all grids.
  subroutine ibm_counts(ncid, fname, grid, required, need_bnd, nsolpts, nbndpts, nfctsecs)
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: fname
    character(len=1), intent(in) :: grid
    logical, intent(in)          :: required, need_bnd
    integer, intent(out)         :: nsolpts, nbndpts, nfctsecs
    integer :: grp
    character(len=16) :: path

    nsolpts = 0; nbndpts = 0; nfctsecs = 0
    path = '/ibm/'//grid
    grp = nc_group(ncid, trim(path), fname, required)
    if (grp < 0) return
    ! counts are the lengths of the variables' own dimensions (names verified by nc_var_dimlen)
    if (required .and. .not. nc_has_var(grp, 'solid')) &
      call nc_fail(fname, 'required variable solid in group '//trim(path)//' is missing')
    if (nc_has_var(grp, 'solid')) nsolpts = nc_var_dimlen(grp, 'solid', fname, 'nsolpts')
    if (need_bnd .and. required) then
      if (.not. nc_has_var(grp, 'boundary')) &
        call nc_fail(fname, 'required variable boundary in group '//trim(path)//' is missing')
      if (.not. nc_has_var(grp, 'sections')) &
        call nc_fail(fname, 'required variable sections in group '//trim(path)//' is missing')
    end if
    if (nc_has_var(grp, 'boundary')) nbndpts  = nc_var_dimlen(grp, 'boundary', fname, 'nbndpts')
    if (nc_has_var(grp, 'sections')) nfctsecs = nc_var_dimlen(grp, 'sections', fname, 'nfctsecs')
  end subroutine ibm_counts

end module readinputcounts
