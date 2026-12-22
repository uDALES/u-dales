#!/bin/bash
# GNU (CI compiler family) environment on Imperial HX1 that does not depend on the login shell's default
# module set (a PBS job starts without it): the same stack, loaded explicitly. hx1_gnu.sh is the
# login-node variant. Use with  run_bitwise.py --compiler gnu --env-script <this file>
# (sourced for cmake, make and mpiexec only, never for the Python interpreter).
if ! command -v module >/dev/null 2>&1; then
    for f in /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do
        [ -f "$f" ] && source "$f" && break
    done
fi
module purge
module load foss/2022a netCDF/4.9.0-gompi-2022a netCDF-Fortran/4.6.0-gompi-2022a \
    FFTW/3.3.10-GCC-11.3.0 CMake/3.24.3-GCCcore-11.3.0
