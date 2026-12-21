#!/bin/bash
# Environment of the Intel build and run on Imperial HX1 (the modules of
# `tools/build_executable.sh hx1`, after a module purge). Pass it to the harness with
#   run_bitwise.py --compiler intel --env-script tests/integration/netcdf_inputs/hx1_intel.sh
# It is sourced only for cmake, make and mpiexec, never for the Python interpreter.
if ! command -v module >/dev/null 2>&1 && [ -f /etc/profile.d/modules.sh ]; then
    source /etc/profile.d/modules.sh
fi
module purge
module load intel/2023a netCDF/4.9.2-iimpi-2023a netCDF-Fortran/4.6.1-iimpi-2023a \
    FFTW/3.3.10-intel-compilers-2023.1.0 CMake/3.26.3-GCCcore-12.3.0 \
    git/2.41.0-GCCcore-12.3.0-nodocs
