#!/bin/bash
# Environment of the GNU (CI compiler family) build and run on Imperial HX1: the login module
# set WITHOUT a module purge (a purge loses FFTW) plus CMake. Use with
#   run_bitwise.py --compiler gnu --env-script tests/integration/netcdf_inputs/hx1_gnu.sh
if ! command -v module >/dev/null 2>&1 && [ -f /etc/profile.d/modules.sh ]; then
    source /etc/profile.d/modules.sh
fi
module load CMake/3.24.3-GCCcore-11.3.0
