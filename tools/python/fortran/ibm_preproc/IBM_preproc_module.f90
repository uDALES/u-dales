!> \file IBM_preproc_module.f90
!! Callable module for IBM preprocessor in Fortran
!>
!
!! \author Dipanjan Majumdar, ICL (2023-2026)
!
! This file is part of uDALES (https://github.com/uDALES/u-dales).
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
! Copyright (C) 2016- the uDALES Team, Imperial College London.
!

module ibm_preproc_mod
    use omp_lib
    use in_mypoly_functions
    use boundaryMasking
    use matchFacets2Cells
    use IBM_preproc_io
    implicit none

    ! Results of the last run_ibm_preproc_core call, for the f2py caller (the standalone
    ! executable ignores them).  Rows are in the order the text writers emit them
    ! (loop order j, k, i for the points; the order of the facet-section files).
    ! Python copies them and then calls free_ibm_outputs.
    integer, allocatable, dimension(:,:) :: out_solid_u, out_solid_v, out_solid_w, out_solid_c
    integer, allocatable, dimension(:,:) :: out_fluid_boundary_u, out_fluid_boundary_v, &
                                            out_fluid_boundary_w, out_fluid_boundary_c
    integer, allocatable, dimension(:)   :: out_secfacids_u, out_secfacids_v, out_secfacids_w, out_secfacids_c
    integer, allocatable, dimension(:)   :: out_secbndptids_u, out_secbndptids_v, &
                                            out_secbndptids_w, out_secbndptids_c
    real   , allocatable, dimension(:)   :: out_secareas_u, out_secareas_v, out_secareas_w, out_secareas_c
    real   , allocatable, dimension(:)   :: out_bnddst_u, out_bnddst_v, out_bnddst_w, out_bnddst_c

    contains

    subroutine free_ibm_outputs()
        implicit none
        if (allocated(out_solid_u)) deallocate(out_solid_u)
        if (allocated(out_solid_v)) deallocate(out_solid_v)
        if (allocated(out_solid_w)) deallocate(out_solid_w)
        if (allocated(out_solid_c)) deallocate(out_solid_c)
        if (allocated(out_fluid_boundary_u)) deallocate(out_fluid_boundary_u)
        if (allocated(out_fluid_boundary_v)) deallocate(out_fluid_boundary_v)
        if (allocated(out_fluid_boundary_w)) deallocate(out_fluid_boundary_w)
        if (allocated(out_fluid_boundary_c)) deallocate(out_fluid_boundary_c)
        if (allocated(out_secfacids_u)) deallocate(out_secfacids_u)
        if (allocated(out_secfacids_v)) deallocate(out_secfacids_v)
        if (allocated(out_secfacids_w)) deallocate(out_secfacids_w)
        if (allocated(out_secfacids_c)) deallocate(out_secfacids_c)
        if (allocated(out_secbndptids_u)) deallocate(out_secbndptids_u)
        if (allocated(out_secbndptids_v)) deallocate(out_secbndptids_v)
        if (allocated(out_secbndptids_w)) deallocate(out_secbndptids_w)
        if (allocated(out_secbndptids_c)) deallocate(out_secbndptids_c)
        if (allocated(out_secareas_u)) deallocate(out_secareas_u)
        if (allocated(out_secareas_v)) deallocate(out_secareas_v)
        if (allocated(out_secareas_w)) deallocate(out_secareas_w)
        if (allocated(out_secareas_c)) deallocate(out_secareas_c)
        if (allocated(out_bnddst_u)) deallocate(out_bnddst_u)
        if (allocated(out_bnddst_v)) deallocate(out_bnddst_v)
        if (allocated(out_bnddst_w)) deallocate(out_bnddst_w)
        if (allocated(out_bnddst_c)) deallocate(out_bnddst_c)
    end subroutine free_ibm_outputs

    !> (i,j,k) of the .true. points of field, in the order write_position_index emits them
    subroutine collect_position_index(itot, jtot, ktot, field, out)
        implicit none
        integer, intent(in) :: itot, jtot, ktot
        logical, intent(in), dimension(itot,jtot,ktot) :: field
        integer, allocatable, intent(inout), dimension(:,:) :: out
        integer :: ix, iy, iz, n

        if (allocated(out)) deallocate(out)
        allocate(out(count(field), 3))
        n = 0
        do iy = 1, jtot
            do iz = 1, ktot
                do ix = 1, itot
                    if (field(ix,iy,iz)) then
                        n = n + 1
                        out(n,1) = ix
                        out(n,2) = iy
                        out(n,3) = iz
                    end if
                end do
            end do
        end do
    end subroutine collect_position_index

    subroutine run_ibm_preproc_core(n_vert, n_fcts, vertices, facets, incenters, faceNormals, &
                                    dx, dy, itot, jtot, ktot, zt, zm, &
                                    Ray_dir_u, Ray_dir_v, Ray_dir_w, Ray_dir_c, &
                                    stl_ground, diag_neighbs, periodic_x, periodic_y, &
                                    n_threads, tol, write_text, counts)
        implicit none

        integer, intent(in)                      :: n_vert, n_fcts
        real   , intent(in), dimension(n_vert,3) :: vertices
        integer, intent(in), dimension(n_fcts,3) :: facets
        real   , intent(in), dimension(n_fcts,3) :: incenters, faceNormals
        real   , intent(in)                      :: dx, dy
        integer, intent(in)                      :: itot, jtot, ktot
        real   , intent(in), dimension(ktot)     :: zt, zm
        real   , intent(in), dimension(3)        :: Ray_dir_u, Ray_dir_v, Ray_dir_w, Ray_dir_c
        logical, intent(in)                      :: stl_ground, diag_neighbs, periodic_x, periodic_y
        integer, intent(in)                      :: n_threads
        real   , intent(in)                      :: tol
        logical, intent(in)                      :: write_text   !< write the solid_/fluid_boundary_/facet_sections_ text files

        integer, intent(out), dimension(13)      :: counts
    

        real   , allocatable, dimension(:)       :: xt, xm, yt, ym
        real   , allocatable, dimension(:)       :: vertices_flat, faceNormals_flat, incenters_flat
        integer, allocatable, dimension(:)       :: facets_flat

        logical, allocatable, dimension(:,:,:)   :: solid_u, solid_v, solid_w, solid_c

        logical, allocatable, dimension(:,:,:)   :: fluid_IB_u, fluid_IB_v, fluid_IB_w, fluid_IB_c, &
                                                    solid_IB_u, solid_IB_v, solid_IB_w, solid_IB_c
        real   , allocatable, dimension(:,:)     :: fluid_IB_xyz_u, fluid_IB_xyz_v, fluid_IB_xyz_w, fluid_IB_xyz_c

        integer, allocatable, dimension(:)       :: secfacids_u, secbndptids_u, secfacids_v, secbndptids_v, &
                                                    secfacids_w, secbndptids_w, secfacids_c, secbndptids_c
        real   , allocatable, dimension(:)       :: secareas_u, bnddst_u, secareas_v, bnddst_v, &
                                                    secareas_w, bnddst_w, secareas_c, bnddst_c

        integer                                  :: nfluid_IB_u, nfluid_IB_v, nfluid_IB_w, nfluid_IB_c, &
                                                    nfacsecs_u, nfacsecs_v, nfacsecs_w, nfacsecs_c

        real   , dimension(ktot+1)               :: zedges_t, zedges_m

        real    :: max_height, L_char
        integer :: i
        real(8) :: start_time, end_time

        start_time = OMP_GET_WTIME()
        counts = 0
        call free_ibm_outputs()


        !!!!!!! Memory acclocation !!!!!!

        ! Mesh coordinates
        allocate(xt(itot))
        allocate(xm(itot))
        allocate(yt(jtot))
        allocate(ym(jtot))

        ! STL geometry information expected by in_mypoly
        allocate(vertices_flat(n_vert*3))
        allocate(facets_flat(n_fcts*3))
        allocate(incenters_flat(n_fcts*3))
        allocate(faceNormals_flat(n_fcts*3))

        ! solid points flag
        allocate(solid_u(itot,jtot,ktot))
        allocate(solid_v(itot,jtot,ktot))
        allocate(solid_w(itot,jtot,ktot))
        allocate(solid_c(itot,jtot,ktot))

        ! fluid and solid boundary points flag
        allocate(fluid_IB_u(itot,jtot,ktot), solid_IB_u(itot,jtot,ktot))
        allocate(fluid_IB_v(itot,jtot,ktot), solid_IB_v(itot,jtot,ktot))
        allocate(fluid_IB_w(itot,jtot,ktot), solid_IB_w(itot,jtot,ktot))
        allocate(fluid_IB_c(itot,jtot,ktot), solid_IB_c(itot,jtot,ktot))


        !!!!!!! Cartesian fluid mesh generation and geometry information preparation !!!!!!
        !! xt, yt, zt are the cell center coordinates
        !! xm, ym, zm are the cell face coordinates
        !! zt, zm are passed as the input, as they can be non-uniform in the vertical direction in uDALES

        xt(1:itot) = [((i-1)*dx+(dx/2.0), i=1,itot)]
        xm(1:itot) = [((i-1)*dx, i=1,itot)]

        yt(1:jtot) = [((i-1)*dy+(dy/2.0), i=1,jtot)]
        ym(1:jtot) = [((i-1)*dy, i=1,jtot)]

        ! zt(1:ktot) = [((i-1)*dz+(dz/2.0), i=1,ktot)]
        ! zm(1:ktot) = [((i-1)*dz, i=1,ktot)]

        !$ call OMP_SET_NUM_THREADS(n_threads)
        !$OMP parallel do default(shared) private(i) schedule(static)
        do i = 1, n_vert
            vertices_flat(3*i-2) = vertices(i,1)
            vertices_flat(3*i-1) = vertices(i,2)
            vertices_flat(3*i)   = vertices(i,3)
        end do
        !$OMP end parallel do

        !$OMP parallel do default(shared) private(i) schedule(static)
        do i = 1, n_fcts
            facets_flat(3*i-2)      = facets(i,1)
            facets_flat(3*i-1)      = facets(i,2)
            facets_flat(3*i)        = facets(i,3)
            incenters_flat(3*i-2)   = incenters(i,1)
            incenters_flat(3*i-1)   = incenters(i,2)
            incenters_flat(3*i)     = incenters(i,3)
            faceNormals_flat(3*i-2) = faceNormals(i,1)
            faceNormals_flat(3*i-1) = faceNormals(i,2)
            faceNormals_flat(3*i)   = faceNormals(i,3)
        end do
        !$OMP end parallel do


        !!!!!!! Solid-Fluid identification !!!!!!

        max_height = MAXVAL(vertices_flat(3:n_vert*3:3)) + tol
        L_char = max_facet_side(n_vert,vertices_flat,n_fcts,facets_flat,n_threads) + tol

        ! u-grid
        solid_u = is_grid_in_mypoly_func(n_vert,vertices_flat,n_fcts,facets_flat,incenters_flat,faceNormals_flat, &
                                        itot,xm,jtot,yt,ktot,zt,Ray_dir_u,L_char,max_height,tol,n_threads)
        write(*,*) 'Determined solid points for u-grid.'

        ! v-grid
        solid_v = is_grid_in_mypoly_func(n_vert,vertices_flat,n_fcts,facets_flat,incenters_flat,faceNormals_flat, &
                                        itot,xt,jtot,ym,ktot,zt,Ray_dir_v,L_char,max_height,tol,n_threads)
        write(*,*) 'Determined solid points for v-grid.'

        ! w-grid
        solid_w = is_grid_in_mypoly_func(n_vert,vertices_flat,n_fcts,facets_flat,incenters_flat,faceNormals_flat, &
                                        itot,xt,jtot,yt,ktot,zm,Ray_dir_w,L_char,max_height,tol,n_threads)
        write(*,*) 'Determined solid points for w-grid.'

        ! c-grid
        solid_c = is_grid_in_mypoly_func(n_vert,vertices_flat,n_fcts,facets_flat,incenters_flat,faceNormals_flat, &
                                        itot,xt,jtot,yt,ktot,zt,Ray_dir_c,L_char,max_height,tol,n_threads)
        write(*,*) 'Determined solid points for c-grid.'

        !! Solid points for the caller, and the solid_ files
        call collect_position_index(itot, jtot, ktot, solid_u, out_solid_u)
        call collect_position_index(itot, jtot, ktot, solid_v, out_solid_v)
        call collect_position_index(itot, jtot, ktot, solid_w, out_solid_w)
        call collect_position_index(itot, jtot, ktot, solid_c, out_solid_c)
        if (write_text) then
            call print_solid_points_index(itot, jtot, ktot, solid_u, solid_v, solid_w, solid_c, &
                                        'solid_u.txt', 'solid_v.txt', 'solid_w.txt', 'solid_c.txt')
            write(*,*) 'Written solid_*.txt files.'
        end if


        !!!!!!! Boundary masking !!!!!!

        ! u-grid
        call boundaryMasks(fluid_IB_u, solid_IB_u, fluid_IB_xyz_u, nfluid_IB_u, &
                        'u', itot, jtot, ktot, xm, yt, zt, &
                        solid_u, diag_neighbs, stl_ground, n_threads)

        ! v-grid
        call boundaryMasks(fluid_IB_v, solid_IB_v, fluid_IB_xyz_v, nfluid_IB_v, &
                        'v', itot, jtot, ktot, xt, ym, zt, &
                        solid_v, diag_neighbs, stl_ground, n_threads)

        ! w-grid
        call boundaryMasks(fluid_IB_w, solid_IB_w, fluid_IB_xyz_w, nfluid_IB_w, &
                        'w', itot, jtot, ktot, xt, yt, zm, &
                        solid_w, diag_neighbs, stl_ground, n_threads)

        ! c-grid
        call boundaryMasks(fluid_IB_c, solid_IB_c, fluid_IB_xyz_c, nfluid_IB_c, &
                        'c', itot, jtot, ktot, xt, yt, zt, &
                        solid_c, diag_neighbs, stl_ground, n_threads)

        !! Fluid boundary points for the caller, and the fluid_boundary_ files
        call collect_position_index(itot, jtot, ktot, fluid_IB_u, out_fluid_boundary_u)
        call collect_position_index(itot, jtot, ktot, fluid_IB_v, out_fluid_boundary_v)
        call collect_position_index(itot, jtot, ktot, fluid_IB_w, out_fluid_boundary_w)
        call collect_position_index(itot, jtot, ktot, fluid_IB_c, out_fluid_boundary_c)
        if (write_text) then
            call print_IB_index(itot, jtot, ktot, fluid_IB_u, fluid_IB_v, fluid_IB_w, fluid_IB_c, &
                                'fluid_boundary_u.txt', 'fluid_boundary_v.txt', &
                                'fluid_boundary_w.txt', 'fluid_boundary_c.txt')
            write(*,*) 'Written fluid_boundary_*.txt files.'
        end if


        !!!!!!! MF2C: Matching Facets to Cells and Writing Facet Sections Files !!!!!!!

        !! Vertical cell edges (valid on stretched grids):
        !! cells centred on zt(k) span the faces zm(k)..zm(k+1);
        !! cells centred on zm(k) (w grid) span the centres zt(k-1)..zt(k)
        zedges_t(1:ktot) = zm
        zedges_t(ktot+1) = 2.*zt(ktot) - zm(ktot)
        zedges_m(1) = 2.*zm(1) - zt(1)
        zedges_m(2:ktot+1) = zt

        !! Computation of facet sections for each grid type
        ! u-grid
        call matchFacetsToCells(facets, faceNormals, n_fcts, vertices, n_vert, &
            fluid_IB_u, solid_IB_u, fluid_IB_xyz_u, nfluid_IB_u, xm, yt, zt, zedges_t, itot, jtot, ktot, &
            diag_neighbs, periodic_x, periodic_y,  n_threads, &
            secfacids_u, secbndptids_u, secareas_u, bnddst_u, nfacsecs_u)
        write(*,*) 'Computation of facet_sections_u done.'

        ! v-grid
        call matchFacetsToCells(facets, faceNormals, n_fcts, vertices, n_vert, &
            fluid_IB_v, solid_IB_v, fluid_IB_xyz_v, nfluid_IB_v, xt, ym, zt, zedges_t, itot, jtot, ktot, &
            diag_neighbs, periodic_x, periodic_y,  n_threads, &
            secfacids_v, secbndptids_v, secareas_v, bnddst_v, nfacsecs_v)
        write(*,*) 'Computation of facet_sections_v done.'

        ! w-grid
        call matchFacetsToCells(facets, faceNormals, n_fcts, vertices, n_vert, &
            fluid_IB_w, solid_IB_w, fluid_IB_xyz_w, nfluid_IB_w, xt, yt, zm, zedges_m, itot, jtot, ktot, &
            diag_neighbs, periodic_x, periodic_y, n_threads, &
            secfacids_w, secbndptids_w, secareas_w, bnddst_w, nfacsecs_w)
        write(*,*) 'Computation of facet_sections_w done.'

        ! c-grid
        call matchFacetsToCells(facets, faceNormals, n_fcts, vertices, n_vert, &
            fluid_IB_c, solid_IB_c, fluid_IB_xyz_c, nfluid_IB_c, xt, yt, zt, zedges_t, itot, jtot, ktot, &
            diag_neighbs, periodic_x, periodic_y, n_threads, &
            secfacids_c, secbndptids_c, secareas_c, bnddst_c, nfacsecs_c)
        write(*,*) 'Computation of facet_sections_c done.'

        !! Facet sections for the caller, and the facet section files
        out_secfacids_u = secfacids_u(1:nfacsecs_u); out_secareas_u = secareas_u(1:nfacsecs_u)
        out_secbndptids_u = secbndptids_u(1:nfacsecs_u); out_bnddst_u = bnddst_u(1:nfacsecs_u)
        out_secfacids_v = secfacids_v(1:nfacsecs_v); out_secareas_v = secareas_v(1:nfacsecs_v)
        out_secbndptids_v = secbndptids_v(1:nfacsecs_v); out_bnddst_v = bnddst_v(1:nfacsecs_v)
        out_secfacids_w = secfacids_w(1:nfacsecs_w); out_secareas_w = secareas_w(1:nfacsecs_w)
        out_secbndptids_w = secbndptids_w(1:nfacsecs_w); out_bnddst_w = bnddst_w(1:nfacsecs_w)
        out_secfacids_c = secfacids_c(1:nfacsecs_c); out_secareas_c = secareas_c(1:nfacsecs_c)
        out_secbndptids_c = secbndptids_c(1:nfacsecs_c); out_bnddst_c = bnddst_c(1:nfacsecs_c)
        if (write_text) then
            call print_facet_sections(nfacsecs_u, nfacsecs_v, nfacsecs_w, nfacsecs_c, &
                                    secfacids_u, secareas_u, secbndptids_u, bnddst_u, &
                                    secfacids_v, secareas_v, secbndptids_v, bnddst_v, &
                                    secfacids_w, secareas_w, secbndptids_w, bnddst_w, &
                                    secfacids_c, secareas_c, secbndptids_c, bnddst_c, &
                                    'facet_sections_u.txt', 'facet_sections_v.txt', &
                                    'facet_sections_w.txt', 'facet_sections_c.txt')
            write(*,*) 'Written facet_sections_*.txt files'
        end if


        !!!!!!! Number of line counts !!!!!!

        counts(1)  = n_fcts
        counts(2)  = count(solid_u)
        counts(3)  = count(solid_v)
        counts(4)  = count(solid_w)
        counts(5)  = count(solid_c)
        counts(6)  = nfluid_IB_u
        counts(7)  = nfluid_IB_v
        counts(8)  = nfluid_IB_w
        counts(9)  = nfluid_IB_c
        counts(10) = nfacsecs_u
        counts(11) = nfacsecs_v
        counts(12) = nfacsecs_w
        counts(13) = nfacsecs_c


        !!!!!!! Memory clean up !!!!!!

        deallocate(xt,xm,yt,ym)
        deallocate(vertices_flat,facets_flat,incenters_flat,faceNormals_flat)
        deallocate(solid_u,solid_v,solid_w,solid_c)
        deallocate(fluid_IB_u, fluid_IB_v, fluid_IB_w, fluid_IB_c, &
                solid_IB_u, solid_IB_v, solid_IB_w, solid_IB_c)

        end_time = OMP_GET_WTIME()
        write(*,'(A,F10.3,A)') 'Elapsed time by IBM fortran routine: ', end_time - start_time, ' seconds.'

    end subroutine run_ibm_preproc_core

end module ibm_preproc_mod
