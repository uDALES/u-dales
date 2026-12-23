# uDALES (https://github.com/uDALES/u-dales).

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

# Copyright (C) 2019 the uDALES Team.

cmake_minimum_required(VERSION 3.9)
project(uDALES Fortran)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

if (NOT CMAKE_BUILD_TYPE)
    message(STATUS "No build type selected, default to Release")
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type (default Release)" FORCE)
endif()

# check that cmake build type is a valid value
set(CMAKE_CONFIGURATION_TYPES Debug Release)
if (NOT ${CMAKE_BUILD_TYPE} IN_LIST CMAKE_CONFIGURATION_TYPES)
  message(FATAL_ERROR "Build type '${CMAKE_BUILD_TYPE}' not supported.")
endif()

set(SKIP_UPDATE_EXTERNAL_PROJECTS OFF CACHE STRING "Update external projects")
if (SKIP_UPDATE_EXTERNAL_PROJECTS)
    message(STATUS "Skipping updating external projects")
endif()

find_package(MPI REQUIRED)

if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    # -fdefault-double-8 is required alongside -fdefault-real-8: on its own,
    # -fdefault-real-8 also widens DOUBLE PRECISION to 16 bytes, which made every
    # `dble(...)` and `1d0` literal software-emulated quad precision that was then
    # truncated straight back to real(8) on assignment.
    # FPE trapping lives in Debug only: in Release it forbids speculative/masked
    # FP operations and thereby blocks SIMD vectorization across the whole code
    # (https://github.com/uDALES/u-dales/issues/330).
    set(CMAKE_Fortran_FLAGS "-fdefault-real-8 -fdefault-double-8 -ffree-line-length-none -std=f2008" CACHE STRING "Fortran flags" FORCE)
    set(CMAKE_Fortran_FLAGS_DEBUG "-g -fbacktrace -O0 -ffpe-trap=invalid,zero,overflow -finit-real=nan -fcheck=all -Wall -Wextra -Wuninitialized -Warray-bounds -Wconversion" CACHE STRING "Fortran debug flags" FORCE)
    # -march=native assumes build and compute nodes share the same architecture;
    # -fno-math-errno lets gfortran vectorize sqrt/log etc.
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -march=native -fno-math-errno" CACHE STRING "Fortran release flags" FORCE)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    # FIXME: `-heap-arrays 10` required as using Intel Fortran
    # means they are stored on the stack (by default), whereas GNU Fortran stores
    # them on the heap (https://github.com/uDALES/u-dales/issues/13).
    set(CMAKE_Fortran_FLAGS "-r8 -heap-arrays 10" CACHE STRING "Fortran flags" FORCE)
    # #7712 (unused variables/imports) and the non-MPI #8889 (own procedures now
    # in modules; FFTW declared EXTERNAL) are fixed in the source. The remaining
    # #8889 are all MPI calls: Intel's F90 `use mpi` module does not provide the
    # explicit interfaces -warn all wants for choice-buffer routines (MPI_BCAST,
    # MPI_ALLREDUCE, ...) on any compiler available here (only an mpi_f08
    # migration would), so #8889 stays suppressed to keep regression logs readable.
    # -fpe0 (FPE trapping) lives in Debug only; see the GNU note above (#330).
    set(
        CMAKE_Fortran_FLAGS_DEBUG
        "-g -traceback -O0 -fpe0 -init=snan -CB -check bounds,format,output_conversion,pointers,uninit -warn all -diag-disable=8889"
        CACHE STRING "Fortran debug flags"
        FORCE
    )
    # -march=core-avx2 rather than -xHost/-xCORE-AVX2: the -x variants embed a
    # GenuineIntel CPU check and refuse to run (or underdispatch) on AMD nodes.
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -march=core-avx2" CACHE STRING "Fortran release flags" FORCE)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Cray")
    # https://pubs.cray.com/content/S-3901/8.5/cray-fortran-reference-manual-85
    set(CMAKE_Fortran_FLAGS "-s real64 -N 1023" CACHE STRING "Fortran flags" FORCE)
    set(CMAKE_Fortran_FLAGS_DEBUG "-G0 -O0 -ei -R bcdps -m 0 -K trap=divz,inv,ovf" CACHE STRING "Fortran debug flags" FORCE)
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3" CACHE STRING "Fortran release flags" FORCE)
else()
    message(FATAL_ERROR "Only GNU, Intel, and Cray Fortran compilers are supported")
endif()

set(findFFTW_DIR ${CMAKE_CURRENT_BINARY_DIR}/findFFTW-src)
if(EXISTS "${findFFTW_DIR}/FindFFTW.cmake")
    message("Reusing cached FindFFTW module from ${findFFTW_DIR}")
else()
    configure_file(downloadFindFFTW.cmake.in findFFTW-download/CMakeLists.txt)
    execute_process(COMMAND ${CMAKE_COMMAND} -G "${CMAKE_GENERATOR}" .
            RESULT_VARIABLE result
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/findFFTW-download )
    if(result)
        message(FATAL_ERROR "CMake step for findFFTW failed: ${result}")
        else()
        message("CMake step for findFFTW completed (${result}).")
    endif()
    execute_process(COMMAND ${CMAKE_COMMAND} --build .
            RESULT_VARIABLE result
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/findFFTW-download )
    if(result)
        message(FATAL_ERROR "Build step for findFFTW failed: ${result}")
    endif()
endif()
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${findFFTW_DIR}")
find_package(FFTW REQUIRED)
include_directories(${FFTW_INCLUDE_DIRS})

find_package(NetCDF REQUIRED COMPONENTS F90)
include_directories(${NETCDF_F90_INCLUDE_DIRS})

file(GLOB_RECURSE src_f90 CONFIGURE_DEPENDS "src/*.f90")

#add_subdirectory(external)

#ExternalProject_Get_Property(fishpack-cmake-project binary_dir)
#set(FISHPACK_LIBRARY ${binary_dir}/src/${CMAKE_STATIC_LIBRARY_PREFIX}fishpack_static${CMAKE_STATIC_LIBRARY_SUFFIX})

#ExternalProject_Get_Property(vfftpack-cmake-project binary_dir)
#set(VFFTPACK_LIBRARY ${binary_dir}/${CMAKE_STATIC_LIBRARY_PREFIX}vfftpack_static${CMAKE_STATIC_LIBRARY_SUFFIX})

option(DOUBLE_PRECISION "Build 2decomp_fft with double precision" ON)
if (DOUBLE_PRECISION)
  add_definitions("-DDOUBLE_PREC")
endif()

option(SINGLE_PRECISION_OUTPUT "Build 2decomp_fft with output in single precision" OFF)
if (SINGLE_PRECISION_OUTPUT)
  add_definitions("-DSAVE_SINGLE")
endif()

set(FFT_Choice "fftw3" CACHE STRING "FFT for 2decomp_fft (generic is the default)")
set_property(CACHE FFT_Choice PROPERTY STRINGS generic fftw3)

add_subdirectory(2decomp-fft)

add_executable(u-dales ${src_f90})
include_directories(2decomp-fft)

# src/tests.f90 is the in-solver test harness, and its assertions are exact by
# construction: bitwise-unchanged fields, exactly-zero residuals, exactly-one
# shape-function plateaus, and integer counts round-tripped through a real MPI
# reduction. Rewriting those as tolerance comparisons would delete the property
# under test, so -Wcompare-reals is turned off for this one file rather than
# for the project. Solver sources keep the warning.
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    set_source_files_properties(
        ${CMAKE_CURRENT_SOURCE_DIR}/src/tests.f90
        PROPERTIES COMPILE_OPTIONS "-Wno-compare-reals"
    )
endif()

target_link_libraries(u-dales ${CMLIB_CMAKE_LIBRARY})
target_link_libraries(u-dales MPI::MPI_Fortran)
target_link_libraries(u-dales ${NETCDF_F90_LIBRARIES})
#target_link_libraries(u-dales ${FISHPACK_LIBRARY})
#target_link_libraries(u-dales ${VFFTPACK_LIBRARY})
target_link_libraries(u-dales ${FFTW_LIBRARIES})
target_link_libraries(u-dales 2decomp-fft)

target_include_directories(u-dales PUBLIC $<TARGET_PROPERTY:2decomp-fft,BINARY_DIR>)
target_include_directories(u-dales PUBLIC ${FFTW_INCLUDE_DIRS})

#add_dependencies(u-dales fishpack-cmake-project)
#add_dependencies(u-dales vfftpack-cmake-project)
add_dependencies(u-dales 2decomp-fft)

# Report where the executable landed, so DA_BUILD can be set from the build log.
# The executable is no longer copied to bin/: it stays in the build tree, which
# keeps debug and release builds distinct instead of overwriting one another.
add_custom_command(TARGET u-dales POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E echo "u-dales executable: $<TARGET_FILE:u-dales>"
)
