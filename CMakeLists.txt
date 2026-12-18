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

set(UDALES_DECOMP2D_ARGS "")
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    # -fdefault-double-8 is required alongside -fdefault-real-8: on its own,
    # -fdefault-real-8 also widens DOUBLE PRECISION to 16 bytes, which made every
    # `dble(...)` and `1d0` literal software-emulated quad precision that was then
    # truncated straight back to real(8) on assignment.
    # FPE trapping lives in Debug only: in Release it forbids speculative/masked
    # FP operations and thereby blocks SIMD vectorization across the whole code
    # (https://github.com/uDALES/u-dales/issues/330).
    set(CMAKE_Fortran_FLAGS "-fdefault-real-8 -fdefault-double-8 -ffree-line-length-none -std=f2008 -cpp" CACHE STRING "Fortran flags" FORCE)
    # -Wno-compare-reals: -Wextra flags every REAL equality test, and most of the
    # ones here are deliberate. tests.f90 asserts that a precomputed value is bit
    # for bit what it replaced, that an interpolation endpoint is exactly the
    # table entry, and that a device array was left untouched - all of which are
    # /= or == on purpose and would be destroyed by a tolerance. Sixty-nine
    # warnings that must all be ignored teach the reader to ignore the whole
    # build log, which is what an unused variable then hides in.
    set(CMAKE_Fortran_FLAGS_DEBUG "-g -fbacktrace -O0 -ffpe-trap=invalid,zero,overflow -finit-real=nan -fcheck=all -Wall -Wextra -Wuninitialized -Warray-bounds -Wconversion -Wno-compare-reals" CACHE STRING "Fortran debug flags" FORCE)
    # -march=native assumes build and compute nodes share the same architecture;
    # -fno-math-errno lets gfortran vectorize sqrt/log etc.
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -march=native -fno-math-errno" CACHE STRING "Fortran release flags" FORCE)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    # FIXME: `-heap-arrays 10` required as using Intel Fortran
    # means they are stored on the stack (by default), whereas GNU Fortran stores
    # them on the heap (https://github.com/uDALES/u-dales/issues/13).
    #
    # -fp-model precise: Intel's default fast model at -O3 may reassociate and
    # contract floating-point operations, and it does so differently in
    # different code paths. A warm start recomputes in readinitfiles what the
    # uninterrupted run carries in memory, so the two paths diverged by an ULP
    # and the restart round-trip test failed on the Release build while the -O0
    # Debug build was bit-exact. precise keeps source order, as the GNU flags
    # already do, and the round trip passes. Measured cost on a 128^3 case: none
    # resolvable (36 s vs 36 s per 33 steps, inside the run-to-run noise).
    #
    # This does not make two runs of the same binary bit-identical: that
    # variation comes from FFTW planning with FFTW_MEASURE in modpois, which
    # picks the transform algorithm by timing it, and is independent of these
    # flags.
    set(CMAKE_Fortran_FLAGS "-r8 -fp-model precise -heap-arrays 10 -fpp" CACHE STRING "Fortran flags" FORCE)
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
    # master adds -march=core-avx2 here; with ifort 2023.1 on HX1 (intel/2023a) that
    # flag, together with -fp-model precise, aborts the compiler at the link-time
    # optimisation stage ("internal compiler error: internal abort", error #10014),
    # reproducibly, while -O3 alone builds cleanly. Kept at -O3 until the combination
    # is understood; -fp-model precise is what the Release restart round trip relies on.
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3" CACHE STRING "Fortran release flags" FORCE)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Cray")
    # https://pubs.cray.com/content/S-3901/8.5/cray-fortran-reference-manual-85
    set(CMAKE_Fortran_FLAGS "-s real64 -N 1023" CACHE STRING "Fortran flags" FORCE)
    set(CMAKE_Fortran_FLAGS_DEBUG "-G0 -O0 -ei -R bcdps -m 0 -K trap=divz,inv,ovf" CACHE STRING "Fortran debug flags" FORCE)
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3" CACHE STRING "Fortran release flags" FORCE)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC")
    # nvlink resolves device symbols per compute capability, and 2decomp-fft is a
    # separate cmake project that picks its own. Its autodetection reads the local
    # GPU, so on a login node with no device it silently falls back to cc70 while
    # this hardcoded cc86 stayed - and the two only disagree at the very end, as
    # "nvlink error: Undefined reference to '_decomp_2d_16'" after everything has
    # compiled cleanly. Choose the architecture once here and hand the same value
    # to that sub-build below.
    #
    # "all" reproduces the previous -gpu=cc86,ccall (ccall already covers cc86).
    # Naming the one architecture actually being targeted - 80 for the A100s on
    # HX1's v1_a100 queue - builds quicker and gives a smaller binary.
    set(UDALES_CUDA_ARCH "all" CACHE STRING "NVHPC compute capability: 70, 80, 86, ... or all")
    set(CMAKE_Fortran_FLAGS "-gpu=cc${UDALES_CUDA_ARCH},lineinfo -cuda -cudalib=cufft -acc -mp -Minfo=accel -Mpreprocess -cpp -r8 -Mextend -Ktrap=divz,inv,ovf,fp" CACHE STRING "Fortran flags" FORCE)
    set(CMAKE_Fortran_FLAGS_DEBUG "-g -O1 -Minit-real=snan -Mbounds -Minform=warn -Mchkstk -traceback -Minfo=all" CACHE STRING "Fortran debug flags" FORCE)
    set(CMAKE_Fortran_FLAGS_RELEASE "-fast -Kieee" CACHE STRING "Fortran release flags" FORCE)
    add_definitions(-D_GPU)
    set(UDALES_DECOMP2D_ARGS "-DBUILD_TARGET=gpu;-DSET_CUDA_ARCH=${UDALES_CUDA_ARCH}")
else()
    message(FATAL_ERROR "Only GNU, Intel, Cray, and NVHPC Fortran compilers are supported")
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
# FindFFTW reads FFTWDIR from the environment; the system blocks in
# tools/build_executable.sh set it where FFTW lives somewhere cmake cannot guess.
find_package(FFTW REQUIRED)
message("FFTW_INCLUDE_DIRS :  (${FFTW_INCLUDE_DIRS}).")
include_directories(${FFTW_INCLUDE_DIRS})

find_package(NetCDF REQUIRED COMPONENTS F90)
if(NETCDF_F90_INCLUDE_DIRS)
     include_directories(BEFORE ${NETCDF_F90_INCLUDE_DIRS})
     set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -I${NETCDF_F90_INCLUDE_DIRS}")
     message("NetCDF F90 include directory: ${NETCDF_F90_INCLUDE_DIRS}")
     message("NetCDF F90 lib directory: ${NETCDF_F90_LIBRARIES}")
else()
     message(FATAL_ERROR "NetCDF F90 include directories not found.")
endif()

file(GLOB_RECURSE src_f90 CONFIGURE_DEPENDS "src/*.f90")

#add_subdirectory(external)

#ExternalProject_Get_Property(fishpack-cmake-project binary_dir)
#set(FISHPACK_LIBRARY ${binary_dir}/src/${CMAKE_STATIC_LIBRARY_PREFIX}fishpack_static${CMAKE_STATIC_LIBRARY_SUFFIX})

#ExternalProject_Get_Property(vfftpack-cmake-project binary_dir)
#set(VFFTPACK_LIBRARY ${binary_dir}/${CMAKE_STATIC_LIBRARY_PREFIX}vfftpack_static${CMAKE_STATIC_LIBRARY_SUFFIX})

# Preconfigure DECOMP2D options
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


add_executable(u-dales ${src_f90})
target_compile_definitions(u-dales PRIVATE $<$<CONFIG:Debug>:UDALES_DEBUG>)

# Find and link DECOMP2D
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake")
find_package(DECOMP2D REQUIRED)
include_directories(${2decomp_INCLUDE_DIR})
target_link_libraries(u-dales decomp2d)

target_link_libraries(u-dales ${CMLIB_CMAKE_LIBRARY})
target_link_libraries(u-dales MPI::MPI_Fortran)
target_link_libraries(u-dales ${NETCDF_F90_LIBRARIES})
#target_link_libraries(u-dales ${FISHPACK_LIBRARY})
#target_link_libraries(u-dales ${VFFTPACK_LIBRARY})
message("FFTW_LIBRARIES :  (${FFTW_LIBRARIES}).")
target_link_libraries(u-dales ${FFTW_LIBRARIES})

target_include_directories(u-dales PUBLIC ${FFTW_INCLUDE_DIRS})

#add_dependencies(u-dales fishpack-cmake-project)
#add_dependencies(u-dales vfftpack-cmake-project)
# Report where the executable landed, so DA_BUILD can be set from the build log.
# The executable is no longer copied to bin/: it stays in the build tree, which
# keeps debug and release builds distinct instead of overwriting one another.
add_custom_command(TARGET u-dales POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E echo "u-dales executable: $<TARGET_FILE:u-dales>"
)
