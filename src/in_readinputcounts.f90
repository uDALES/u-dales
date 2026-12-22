!> \file in_readinputcounts.f90
!!  Counts from the dimensions of the NetCDF input files, and the stale-input checks (issues #437, #438)

!>
!! uDALES: Urbanized Dutch Atmospheric Large-Eddy Simulation
!>
!! read_input_counts opens the NetCDF input files the case needs, checks that they belong to
!! the namoptions (input signature), checks that every group the solver reads is present, and
!! sets the derived counts from the file dimensions:
!!
!!   nsolpts_{u,v,w,c}, nbndpts_{u,v,w,c}, nfctsecs_{u,v,w,c}   (modibm)     udales.nc.inp /ibm/<grid>
!!   ntrees                                                     (modglobal)  veg.nc.inp nvegpts
!!   ntimedep{surf,nudge}                                       (modtimedep) udales_forcing.nc.inp time_surf, time_nudge
!!   nfcts, nnz                                                 (modglobal)  geometry.nc.inp nfcts, /viewfactors nnz
!!   nfaclyrs                                                   (modglobal)  seb.nc.inp /materials nlayers (or 3)
!!   ntimedep{lw,sw}                                            (modtimedep) seb_forcing.nc.inp time_lw, time_sw
!!
!! Files: udales.nc.inp and udales_forcing.nc.inp always; veg.nc.inp iff ltrees;
!! veg_forcing.nc.inp iff ltrees and (itree_mode == TREE_MODE_SVEG or the file exists);
!! geometry.nc.inp iff libm; seb.nc.inp iff libm and nfcts > 0; seb_forcing.nc.inp iff
!! (libm and lEB) or ltimedepsw or ltimedeplw.  Each forcing file records the signature_id of
!! the component file it drives (component_signature_id); a mismatch aborts naming both files.
!!
!! The namelist keys of the same names are still accepted but ignored (warning lines).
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
  use ncinputschema
  use readncinputs
  implicit none
  private

  public :: read_input_counts

contains

  !> Rank 0 reads the counts from the files; all ranks get them by MPI_BCAST.
  subroutine read_input_counts
    use modglobal, only : ntrees, ltrees, libm, nsv, ltempeq, lmoist, lwritefac, &
                          iwallmom, iwalltemp, iwallmoist, iexpnr, &
                          itree_mode, TREE_MODE_SVEG, lEB, lwarmstart, lreadfacT, &
                          nfcts, nnz, nfaclyrs
    use modibm,    only : nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
                          nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
                          nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c
    use modtimedep, only : ltimedepsurf, ltimedepnudge, ltimedeplw, ltimedepsw, &
                           ntimedepsurf, ntimedepnudge, ntimedeplw, ntimedepsw

    integer, parameter :: NCNT = 20
    ! 1-4 nsolpts, 5-8 nbndpts, 9-12 nfctsecs (u,v,w,c), 13 nvegpts, 14-15 ntimedep(surf,nudge),
    ! 16 nfcts, 17 nnz, 18 nfaclyrs, 19 ntimedeplw, 20 ntimedepsw
    integer :: cnt(NCNT)
    integer :: nsol(4), nbnd(4), nsec(4)
    integer :: ncid, ncidf, grp, nz, nzf, nv, nvf, nt
    integer :: nfcts_cnt, nnz_cnt, nfaclyrs_cnt, ntimedeplw_cnt, ntimedepsw_cnt
    integer :: nmat, i, np1, nf_sw
    integer, allocatable :: mat_nlayers(:)
    character(len=256) :: fname, fnamef, udales_fname, geom_fname, seb_fname
    character(len=256) :: sig, csig, geom_sig, vfsig, seb_sig
    character(len=256) :: udales_gfile, udales_gsha, geom_gfile, geom_gsha
    character(len=1024) :: dir
    character(len=64)  :: a, b
    logical :: needc, need_facT

    cnt = 0
    nfcts_cnt = 0; nnz_cnt = 0; nfaclyrs_cnt = 3
    ntimedeplw_cnt = 0; ntimedepsw_cnt = 0
    udales_fname = ''; geom_fname = ''; seb_fname = ''
    udales_gfile = ''; udales_gsha = ''; geom_sig = ''; seb_sig = ''
    call nc_set_expnr(iexpnr)
    if (myid == 0) then
      call warn_deprecated_keys

      ! ---- udales.nc.inp: always
      call nc_open_input(STEM_UDALES, ncid, fname)
      udales_fname = fname
      call check_signature(ncid, fname, KIND_UDALES, .true.)
      call check_zt(ncid, fname)
      sig = nc_get_str_att(ncid, ATT_SIGNATURE_ID, fname, .true.)
      if (libm) then
        udales_gfile = nc_get_str_att(ncid, ATT_SIG_GEOMETRY_FILE, fname)
        udales_gsha  = nc_get_str_att(ncid, ATT_SIG_GEOMETRY_SHA256, fname)
      end if
      nz = nc_dimlen(ncid, DIM_ZT, fname)
      grp = nc_group(ncid, GRP_UDALES_INIT, fname, .true.)   ! required: aborts if absent

      nsol = 0; nbnd = 0; nsec = 0
      if (libm) then
        grp = nc_group(ncid, GRP_UDALES_IBM, fname, .true.)
        needc = ltempeq .or. lmoist .or. nsv > 0 .or. lwritefac
        call ibm_counts(ncid, fname, GRP_UDALES_IBM_U, VAR_UDALES_IBM_U_SOLID, &
                        VAR_UDALES_IBM_U_BOUNDARY, VAR_UDALES_IBM_U_SECTIONS, &
                        .true., iwallmom > 1, nsol(1), nbnd(1), nsec(1))
        call ibm_counts(ncid, fname, GRP_UDALES_IBM_V, VAR_UDALES_IBM_V_SOLID, &
                        VAR_UDALES_IBM_V_BOUNDARY, VAR_UDALES_IBM_V_SECTIONS, &
                        .true., iwallmom > 1, nsol(2), nbnd(2), nsec(2))
        call ibm_counts(ncid, fname, GRP_UDALES_IBM_W, VAR_UDALES_IBM_W_SOLID, &
                        VAR_UDALES_IBM_W_BOUNDARY, VAR_UDALES_IBM_W_SECTIONS, &
                        .true., iwallmom > 1, nsol(3), nbnd(3), nsec(3))
        call ibm_counts(ncid, fname, GRP_UDALES_IBM_C, VAR_UDALES_IBM_C_SOLID, &
                        VAR_UDALES_IBM_C_BOUNDARY, VAR_UDALES_IBM_C_SECTIONS, &
                        needc, .true., nsol(4), nbnd(4), nsec(4))
      end if
      call nc_close_input(ncid, fname)
      cnt(1:4) = nsol; cnt(5:8) = nbnd; cnt(9:12) = nsec

      ! ---- udales_forcing.nc.inp: always
      call nc_open_input(STEM_UDALES_FORCING, ncidf, fnamef)
      call check_signature(ncidf, fnamef, KIND_UDALES_FORCING, .false.)
      csig = nc_get_str_att(ncidf, ATT_COMPONENT_SIGNATURE_ID, fnamef, .true.)
      call check_component(fnamef, csig, fname, sig)
      nzf = nc_dimlen(ncidf, DIM_ZT, fnamef)
      call check_same_dim(DIM_ZT, fname, nz, fnamef, nzf)
      call check_zt(ncidf, fnamef)
      grp = nc_group(ncidf, GRP_UDALES_FORCING_LARGESCALE, fnamef, .false.)
      if (grp >= 0) then
        nt = nc_dimlen(grp, DIM_TIME_LARGESCALE, fnamef)
        if (nt /= 1) then
          write(a, '(I0)') nt
          call nc_fail(fnamef, DIM_TIME_LARGESCALE//' = '//trim(a)//': the solver needs exactly one time level '// &
                       '(a constant forcing has '//DIM_TIME_LARGESCALE//' = 1; time-dependent large-scale forcing is not supported yet)')
        end if
      end if
      ! /surf and /nudge: the series lengths; they size the arrays that read_timedep_surf /
      ! read_timedep_nudge fill
      if (ltimedepsurf) then
        grp = nc_group(ncidf, GRP_UDALES_FORCING_SURF, fnamef, .true.)
        cnt(14) = nc_dimlen(grp, DIM_TIME_SURF, fnamef)
      end if
      if (ltimedepnudge) then
        grp = nc_group(ncidf, GRP_UDALES_FORCING_NUDGE, fnamef, .true.)
        cnt(15) = nc_dimlen(grp, DIM_TIME_NUDGE, fnamef)
        nzf = nc_dimlen(grp, DIM_ZT, fnamef)
        if (nzf /= nz) then
          write(a, '(I0)') nzf; write(b, '(I0)') nz
          call nc_fail(fnamef, 'group '//GRP_UDALES_FORCING_NUDGE//' dimension '//DIM_ZT//'='//trim(a)// &
                       ' differs from '//DIM_ZT//'='//trim(b)//' of '//trim(fname)//'. '//rerun_hint())
        end if
      end if
      call nc_close_input(ncidf, fnamef)

      ! ---- veg.nc.inp: iff ltrees; veg_forcing.nc.inp iff ltrees and (itree_mode == SVEG or it exists)
      if (ltrees) then
        call nc_open_input(STEM_VEG, ncid, fname)
        call check_signature(ncid, fname, KIND_VEG, .false.)
        sig = nc_get_str_att(ncid, ATT_SIGNATURE_ID, fname, .true.)
        nv = nc_dimlen(ncid, DIM_NVEGPTS, fname)
        cnt(13) = nv
        call nc_close_input(ncid, fname)

        if (itree_mode == TREE_MODE_SVEG .or. nc_input_exists(STEM_VEG_FORCING)) then
          if (.not. nc_input_exists(STEM_VEG_FORCING)) then
            call nc_case_dir(dir)
            call nc_fail(nc_input_name(STEM_VEG_FORCING), 'itree_mode = 2 needs the absorbed shortwave in '// &
                         trim(stem_label(STEM_VEG_FORCING))//' (group '//GRP_VEG_FORCING_SW// &
                         '), but the file is missing; convert sveg.inp.'// &
                         expnr_str(iexpnr)//' with: bin/ud_inp2nc '//trim(dir))
          end if
          call nc_open_input(STEM_VEG_FORCING, ncidf, fnamef)
          call check_signature(ncidf, fnamef, KIND_VEG_FORCING, .false.)
          csig = nc_get_str_att(ncidf, ATT_COMPONENT_SIGNATURE_ID, fnamef, .true.)
          call check_component(fnamef, csig, fname, sig)
          nvf = nc_dimlen(ncidf, DIM_NVEGPTS, fnamef)
          call check_same_dim(DIM_NVEGPTS, fname, nv, fnamef, nvf)
          grp = nc_group(ncidf, GRP_VEG_FORCING_SW, fnamef, .true.)
          nt = nc_dimlen(grp, DIM_TIME_SW, fnamef)
          if (nt /= 1) then
            write(a, '(I0)') nt
            call nc_fail(fnamef, DIM_TIME_SW//' = '//trim(a)//': the solver needs exactly one time level '// &
                         '(a constant shortwave has '//DIM_TIME_SW//' = 1; time-dependent vegetation shortwave is not supported yet)')
          end if
          call nc_close_input(ncidf, fnamef)
        end if
      end if

      ! ---- geometry.nc.inp, seb.nc.inp, seb_forcing.nc.inp
      ! Account for checkinitvalues downgrading iwallmom=2 -> 3 when .not. ltempeq or iwalltemp==1
      need_facT = lEB .or. iwalltemp == 2 .or. iwallmoist == 2 .or. &
                  (iwallmom == 2 .and. ltempeq .and. iwalltemp /= 1)

      if (libm) then
        call nc_open_input(STEM_GEOMETRY, ncid, fname)
        geom_fname = fname
        call check_signature(ncid, fname, KIND_GEOMETRY, .false.)
        geom_sig   = nc_get_str_att(ncid, ATT_SIGNATURE_ID, fname, .true.)
        geom_gfile = nc_get_str_att(ncid, ATT_SIG_GEOMETRY_FILE, fname)
        geom_gsha  = nc_get_str_att(ncid, ATT_SIG_GEOMETRY_SHA256, fname)
        if (trim(geom_gfile) /= trim(udales_gfile)) &
          call nc_fail(fname, ATT_SIG_GEOMETRY_FILE//' "'//trim(geom_gfile)//'" differs from "'// &
                       trim(udales_gfile)//'" of '//trim(udales_fname)//'. '//rerun_hint())
        if (len_trim(geom_gsha) > 0 .and. len_trim(udales_gsha) > 0) then
          if (trim(geom_gsha) /= trim(udales_gsha)) &
            call nc_fail(fname, ATT_SIG_GEOMETRY_SHA256//' "'//trim(geom_gsha)//'" differs from "'// &
                         trim(udales_gsha)//'" of '//trim(udales_fname)//'. '//rerun_hint())
        end if

        nfcts_cnt = nc_dimlen(ncid, DIM_NFCTS, fname)
        grp = nc_group(ncid, GRP_GEOMETRY_FACETS, fname, .true.)
        if (.not. nc_has_var(grp, VAR_GEOMETRY_FACETS_FACETS)) &
          call nc_fail(fname, 'required variable '//VAR_GEOMETRY_FACETS_FACETS//' in group '// &
                       GRP_GEOMETRY_FACETS//' is missing')
        if (.not. nc_has_var(grp, VAR_GEOMETRY_FACETS_FACNORM)) &
          call nc_fail(fname, 'required variable '//VAR_GEOMETRY_FACETS_FACNORM//' in group '// &
                       GRP_GEOMETRY_FACETS//' is missing')
        if ((lEB .or. lwritefac) .and. .not. nc_has_var(grp, VAR_GEOMETRY_FACETS_FACA)) &
          call nc_fail(fname, 'required variable '//VAR_GEOMETRY_FACETS_FACA//' in group '// &
                       GRP_GEOMETRY_FACETS//' is missing')
        if (lEB .and. .not. nc_has_var(grp, VAR_GEOMETRY_FACETS_SVF)) &
          call nc_fail(fname, 'required variable '//VAR_GEOMETRY_FACETS_SVF//' in group '// &
                       GRP_GEOMETRY_FACETS//' is missing')

        if (lEB) then
          grp = nc_group(ncid, GRP_GEOMETRY_VIEWFACTORS, fname, .true.)
          vfsig = nc_get_grp_str_att(grp, ATT_GEOMETRY_SIGNATURE_ID, fname, .true.)
          if (trim(vfsig) /= trim(geom_sig)) &
            call nc_fail(fname, 'group '//GRP_GEOMETRY_VIEWFACTORS//' attribute '//ATT_GEOMETRY_SIGNATURE_ID// &
                         ' '//trim(vfsig)//' does not match '//ATT_SIGNATURE_ID//' '//trim(geom_sig)// &
                         '. '//rerun_hint())
          nnz_cnt = nc_dimlen(grp, DIM_NNZ, fname)
        end if
        call nc_close_input(ncid, fname)

        if (nfcts_cnt > 0) then
          call nc_open_input(STEM_SEB, ncid, fname)
          seb_fname = fname
          call check_signature(ncid, fname, KIND_SEB, .false.)
          seb_sig = nc_get_str_att(ncid, ATT_SIGNATURE_ID, fname, .true.)
          if (trim(seb_sig) /= trim(geom_sig)) &
            call nc_fail(fname, ATT_SIGNATURE_ID//' '//trim(seb_sig)//' does not match '//ATT_SIGNATURE_ID//' '// &
                         trim(geom_sig)//' of '//trim(geom_fname)//': '//trim(fname)// &
                         ' was built for a different geometry/case. '//rerun_hint())

          grp = nc_group(ncid, GRP_SEB_MATERIALS, fname, .true.)
          nmat = nc_dimlen(grp, DIM_NMATERIALS, fname)
          if (nmat <= 0) &
            call nc_fail(fname, 'group '//GRP_SEB_MATERIALS//' dimension '//DIM_NMATERIALS//' must be > 0')
          allocate(mat_nlayers(nmat))
          call nc_read(grp, VAR_SEB_MATERIALS_NLAYERS, fname, mat_nlayers, DIM_NMATERIALS)
          if (mat_nlayers(1) < 1) then
            write(a, '(I0)') mat_nlayers(1)
            call nc_fail(fname, 'group '//GRP_SEB_MATERIALS//' variable '//VAR_SEB_MATERIALS_NLAYERS// &
                         ' must be >= 1, found '//trim(a))
          end if
          do i = 2, nmat
            if (mat_nlayers(i) /= mat_nlayers(1)) then
              write(a, '(I0)') mat_nlayers(1); write(b, '(I0)') mat_nlayers(i)
              call nc_fail(fname, 'group '//GRP_SEB_MATERIALS//' variable '//VAR_SEB_MATERIALS_NLAYERS// &
                           ' has non-uniform layer counts ('//trim(a)//' vs '//trim(b)// &
                           '): variable layer counts per material require issue #313 SEB solver work')
            end if
          end do
          nfaclyrs_cnt = mat_nlayers(1)
          deallocate(mat_nlayers)

          if (need_facT .and. .not. (lwarmstart .and. lreadfacT)) then
            grp = nc_group(ncid, GRP_SEB_INIT, fname, .true.)
            call check_seb_init_attrs(grp, fname)
            np1 = nc_dimlen(grp, DIM_NFCTS_P1, fname)
            if (np1 /= nfcts_cnt + 1) then
              write(a, '(I0)') np1; write(b, '(I0)') nfcts_cnt
              call nc_fail(fname, 'group '//GRP_SEB_INIT//' dimension '//DIM_NFCTS_P1//'='//trim(a)// &
                           ' does not match '//DIM_NFCTS//'='//trim(b)//' + 1 of '//trim(geom_fname)// &
                           '. '//rerun_hint())
            end if
          end if
          call nc_close_input(ncid, fname)
        else
          nfaclyrs_cnt = 3
        end if

        if (lEB .or. ltimedepsw .or. ltimedeplw) then
          call nc_open_input(STEM_SEB_FORCING, ncidf, fnamef)
          call check_signature(ncidf, fnamef, KIND_SEB_FORCING, .false.)
          if (nfcts_cnt > 0) then
            csig = nc_get_str_att(ncidf, ATT_COMPONENT_SIGNATURE_ID, fnamef, .true.)
            call check_component(fnamef, csig, seb_fname, seb_sig)
          end if
          if (lEB .or. ltimedepsw) then
            grp = nc_group(ncidf, GRP_SEB_FORCING_SW, fnamef, .true.)
            nf_sw = nc_dimlen(grp, DIM_NFCTS, fnamef)
            call check_same_dim(DIM_NFCTS, geom_fname, nfcts_cnt, fnamef, nf_sw)
            nt = nc_dimlen(grp, DIM_TIME_SW, fnamef)
            if (lEB .and. .not. ltimedepsw .and. nt < 1) &
              call nc_fail(fnamef, 'group '//GRP_SEB_FORCING_SW//' dimension '//DIM_TIME_SW// &
                           ' = 0: lEB requires at least one time level')
            if (ltimedepsw) ntimedepsw_cnt = nt
          end if
          if (ltimedeplw) then
            grp = nc_group(ncidf, GRP_SEB_FORCING_LW, fnamef, .true.)
            ntimedeplw_cnt = nc_dimlen(grp, DIM_TIME_LW, fnamef)
          end if
          call nc_close_input(ncidf, fnamef)
        end if
      else
        nfcts_cnt = 0
        nnz_cnt = 0
        nfaclyrs_cnt = 3
        if (ltimedeplw .or. ltimedepsw) then
          call nc_open_input(STEM_SEB_FORCING, ncidf, fnamef)
          call check_signature(ncidf, fnamef, KIND_SEB_FORCING, .false.)
          if (ltimedeplw) then
            grp = nc_group(ncidf, GRP_SEB_FORCING_LW, fnamef, .true.)
            ntimedeplw_cnt = nc_dimlen(grp, DIM_TIME_LW, fnamef)
          end if
          if (ltimedepsw) then
            grp = nc_group(ncidf, GRP_SEB_FORCING_SW, fnamef, .true.)
            ntimedepsw_cnt = nc_dimlen(grp, DIM_TIME_SW, fnamef)
          end if
          call nc_close_input(ncidf, fnamef)
        end if
      end if

      cnt(16) = nfcts_cnt
      cnt(17) = nnz_cnt
      cnt(18) = nfaclyrs_cnt
      cnt(19) = ntimedeplw_cnt
      cnt(20) = ntimedepsw_cnt
    end if

    call MPI_BCAST(cnt, NCNT, MPI_INTEGER, 0, comm3d, mpierr)

    nsolpts_u = cnt(1);  nsolpts_v = cnt(2);  nsolpts_w = cnt(3);  nsolpts_c = cnt(4)
    nbndpts_u = cnt(5);  nbndpts_v = cnt(6);  nbndpts_w = cnt(7);  nbndpts_c = cnt(8)
    nfctsecs_u = cnt(9); nfctsecs_v = cnt(10); nfctsecs_w = cnt(11); nfctsecs_c = cnt(12)
    ntrees = cnt(13)
    ! only the series that are on were counted; the others keep their namelist value
    if (ltimedepsurf) ntimedepsurf = cnt(14)
    if (ltimedepnudge) ntimedepnudge = cnt(15)
    nfcts = cnt(16)
    nnz = cnt(17)
    nfaclyrs = cnt(18)
    if (ltimedeplw) then
      ntimedeplw = cnt(19)
    else
      ntimedeplw = 0
    end if
    if (ltimedepsw) then
      ntimedepsw = cnt(20)
    else
      ntimedepsw = 0
    end if
  end subroutine read_input_counts

  function stem_label(stem) result(r)
    character(len=*), intent(in) :: stem
    character(len=len(stem)) :: r
    integer :: l
    l = len_trim(stem)
    if (l > 0) then
      if (stem(l:l) == '.') l = l - 1
    end if
    r = ''
    if (l > 0) r(1:l) = stem(1:l)
  end function stem_label

  function expnr_str(n) result(r)
    integer, intent(in) :: n
    character(len=3) :: r
    write(r, '(I3.3)') n
  end function expnr_str

  !> The forcing file must drive the component file it sits next to.
  subroutine check_component(fforcing, csig, fcomp, sig)
    character(len=*), intent(in) :: fforcing, csig, fcomp, sig
    if (trim(csig) /= trim(sig)) &
      call nc_fail(fforcing, ATT_COMPONENT_SIGNATURE_ID//' '//trim(csig)//' does not match '// &
                   ATT_SIGNATURE_ID//' '//trim(sig)//' of '//trim(fcomp)//': the forcing file was built '// &
                   'for another version of '//trim(fcomp)//'. '//rerun_hint())
  end subroutine check_component

  !> Check seb.nc.inp /init anchor-temperature signature attributes against namoptions.
  subroutine check_seb_init_attrs(grp, fname)
    use modglobal, only : bldT, flrT, waterT
    integer, intent(in)          :: grp
    character(len=*), intent(in) :: fname
    character(len=1024) :: msg
    character(len=256)  :: d

    msg = ''
    call nc_cmp_att_dbl(grp, fname, ATT_SIG_BLDT, bldT, 1.0d-9, '(G0)', &
                        'namoptions', ' is not a double', d)
    if (len_trim(d) > 0) call add_clause(msg, d)
    call nc_cmp_att_dbl(grp, fname, ATT_SIG_FLRT, flrT, 1.0d-9, '(G0)', &
                        'namoptions', ' is not a double', d)
    if (len_trim(d) > 0) call add_clause(msg, d)
    call nc_cmp_att_dbl(grp, fname, ATT_SIG_WATERT, waterT, 1.0d-9, '(G0)', &
                        'namoptions', ' is not a double', d)
    if (len_trim(d) > 0) call add_clause(msg, d)
    if (len_trim(msg) > 0) &
      call nc_fail(fname, 'group '//GRP_SEB_INIT//' does not match namoptions ('//trim(msg)// &
                   '). '//rerun_hint())
  contains
    subroutine add_clause(dst, item)
      character(len=*), intent(inout) :: dst
      character(len=*), intent(in)    :: item
      if (len_trim(dst) == 0) then
        dst = trim(item)
      else
        dst = trim(dst)//'; '//trim(item)
      end if
    end subroutine add_clause
  end subroutine check_seb_init_attrs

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

  !> Warning lines for deprecated keys given in namoptions.
  subroutine warn_deprecated_keys
    use modglobal, only : ntrees, nfcts, nnz, nfaclyrs, lvfsparse_given, lfacTlyrs_given
    use modibm,    only : nsolpts_u, nsolpts_v, nsolpts_w, nsolpts_c, &
                          nbndpts_u, nbndpts_v, nbndpts_w, nbndpts_c, &
                          nfctsecs_u, nfctsecs_v, nfctsecs_w, nfctsecs_c
    use modtimedep, only : ntimedepsurf, ntimedepnudge, ntimedeplw, ntimedepsw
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
    call add('ntimedeplw', ntimedeplw);       call add('ntimedepsw', ntimedepsw)
    if (len_trim(list) > 0) &
      write(*, '(A)') 'WARNING: namoptions key(s) '//trim(list)//': deprecated and ignored; '// &
                      'the counts are taken from the dimensions of the NetCDF input files.'
    if (nfcts /= -1) &
      write(*, '(A)') 'WARNING: namoptions key nfcts: deprecated and ignored; taken from '// &
                      trim(stem_label(STEM_GEOMETRY))//' dimension '//DIM_NFCTS//'.'
    if (nnz /= -1) &
      write(*, '(A)') 'WARNING: namoptions key nnz: deprecated and ignored; taken from '// &
                      trim(stem_label(STEM_GEOMETRY))//' group '//GRP_GEOMETRY_VIEWFACTORS//' dimension '//DIM_NNZ//'.'
    if (nfaclyrs /= -1) &
      write(*, '(A)') 'WARNING: namoptions key nfaclyrs: preprocessing setting for udprep, ignored by the solver; '// &
                      'taken from '//trim(stem_label(STEM_SEB))//' group '//GRP_SEB_MATERIALS// &
                      ' variable '//VAR_SEB_MATERIALS_NLAYERS//'.'
    if (lvfsparse_given) &
      write(*, '(A)') 'WARNING: namoptions key lvfsparse: deprecated and ignored; view factors are always read '// &
                      'in sparse form from '//trim(stem_label(STEM_GEOMETRY))//' group '//GRP_GEOMETRY_VIEWFACTORS//'.'
    if (lfacTlyrs_given) &
      write(*, '(A)') 'WARNING: namoptions key lfacTlyrs: preprocessing setting for udprep, ignored by the solver; '// &
                      'initial facet node temperatures are always read from '//trim(stem_label(STEM_SEB))// &
                      ' group '//GRP_SEB_INIT//'.'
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
    status = nf90_inquire_attribute(ncid, nf90_global, ATT_UDALES_INPUT_FORMAT, xtype=xt, len=alen)
    if (status /= nf90_noerr) call nc_fail(fname, 'global attribute '//ATT_UDALES_INPUT_FORMAT//' is missing; '// &
                                           'not a uDALES input file')
    if (xt /= nf90_int .or. alen /= 1) &
      call nc_fail(fname, 'global attribute '//ATT_UDALES_INPUT_FORMAT//' has the wrong type (expected one int)')
    status = nf90_get_att(ncid, nf90_global, ATT_UDALES_INPUT_FORMAT, ival)
    if (status /= nf90_noerr) call nc_fail(fname, 'cannot read '//ATT_UDALES_INPUT_FORMAT, status)
    if (ival /= NC_INPUT_FORMAT) then
      write(sval, '(A,I0,A,I0,A)') ATT_UDALES_INPUT_FORMAT//' is ', ival, ', this solver reads format ', &
                                   NC_INPUT_FORMAT, '. '
      call nc_fail(fname, trim(sval)//rerun_hint())
    end if
    sval = nc_get_str_att(ncid, ATT_UDALES_INPUT_KIND, fname)
    if (trim(sval) /= kind) &
      call nc_fail(fname, ATT_UDALES_INPUT_KIND//' is "'//trim(sval)//'", expected "'//kind//'"')

    write(nam, '(A,I3.3)') 'namoptions.', iexpnr
    msg = ''
    call cmp_int(ATT_SIG_ITOT, itot)
    call cmp_int(ATT_SIG_JTOT, jtot)
    call cmp_int(ATT_SIG_KTOT, ktot)
    ! Relative tolerance 1e-9, the rule of the Python side (udbase_inputs.signature.compare_signature,
    ! math.isclose(rel_tol=1e-9)).  The converter stores float(namoptions text) and the solver's
    ! namelist read parses the same text, so the two are normally bit-identical; but udprep keeps the
    ! attribute of an existing file whenever it is within 1e-9 of the case, so a file can legitimately
    ! carry a value that differs from the current xlen/ylen by a few ulp (or by up to 1e-9 relative).
    ! An exact compare here would abort on a file udprep regards as current.
    call cmp_dbl(ATT_SIG_XLEN, xlen)
    call cmp_dbl(ATT_SIG_YLEN, ylen)
    if (full) then
      call cmp_int(ATT_SIG_NSV, nsv)
      lval = 0
      if (libm) lval = 1
      call cmp_int(ATT_SIG_LIBM, lval)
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
      character(len=256) :: d
      call nc_cmp_att_int(ncid, fname, key, want, 'namoptions', ' has the wrong type in file (expected one int)', d)
      if (len_trim(d) > 0) call append(trim(d))
    end subroutine cmp_int

    subroutine cmp_dbl(key, want)
      character(len=*), intent(in) :: key
      real, intent(in) :: want
      character(len=256) :: d
      call nc_cmp_att_dbl(ncid, fname, key, want, 1.d-9, '(G0)', 'namoptions', &
                          ' has the wrong type in file (expected one double)', d)
      if (len_trim(d) > 0) call append(trim(d))
    end subroutine cmp_dbl
  end subroutine check_signature

  !> Advice appended to every stale-input message, with the directory the solver runs in.
  function rerun_hint() result(h)
    character(len=1200) :: h
    character(len=1024) :: dir
    call nc_case_dir(dir)
    h = 'Rerun the preprocessing (udprep) for this case; if the old text inputs still exist, '// &
        'bin/ud_inp2nc --force '//trim(dir)//' regenerates the NetCDF from them.'
  end function rerun_hint

  !> The vertical dimension must be ktot.
  subroutine check_zt(ncid, fname)
    use modglobal, only : ktot
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: fname
    character(len=64) :: a, b
    integer :: n
    n = nc_dimlen(ncid, DIM_ZT, fname)
    if (n /= ktot) then
      write(a, '(I0)') n; write(b, '(I0)') ktot
      call nc_fail(fname, 'dimension '//DIM_ZT//'='//trim(a)//' differs from namoptions ktot='//trim(b)// &
                   '. '//rerun_hint())
    end if
  end subroutine check_zt

  ! ---------------------------------------------------------------- IBM

  !> Counts of one staggered grid from the dimensions of group `path` (/ibm/<grid>).
  !! `required`: the solver reads this grid (absent group aborts).  `need_bnd`: it reads
  !! boundary and sections too (absent variables abort).  This one routine serves all grids.
  subroutine ibm_counts(ncid, fname, path, v_solid, v_bnd, v_sec, required, need_bnd, nsolpts, nbndpts, nfctsecs)
    integer, intent(in)          :: ncid
    character(len=*), intent(in) :: fname, path, v_solid, v_bnd, v_sec
    logical, intent(in)          :: required, need_bnd
    integer, intent(out)         :: nsolpts, nbndpts, nfctsecs
    integer :: grp

    nsolpts = 0; nbndpts = 0; nfctsecs = 0
    grp = nc_group(ncid, trim(path), fname, required)
    if (grp < 0) return
    ! counts are the lengths of the variables' own dimensions (names verified by nc_var_dimlen)
    if (required .and. .not. nc_has_var(grp, v_solid)) &
      call nc_fail(fname, 'required variable '//trim(v_solid)//' in group '//trim(path)//' is missing')
    if (nc_has_var(grp, v_solid)) nsolpts = nc_var_dimlen(grp, v_solid, fname, DIM_NSOLPTS)
    if (need_bnd .and. required) then
      if (.not. nc_has_var(grp, v_bnd)) &
        call nc_fail(fname, 'required variable '//trim(v_bnd)//' in group '//trim(path)//' is missing')
      if (.not. nc_has_var(grp, v_sec)) &
        call nc_fail(fname, 'required variable '//trim(v_sec)//' in group '//trim(path)//' is missing')
    end if
    if (nc_has_var(grp, v_bnd)) nbndpts  = nc_var_dimlen(grp, v_bnd, fname, DIM_NBNDPTS)
    if (nc_has_var(grp, v_sec)) nfctsecs = nc_var_dimlen(grp, v_sec, fname, DIM_NFCTSECS)
  end subroutine ibm_counts

end module readinputcounts
