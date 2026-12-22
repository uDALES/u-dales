#!/usr/bin/env bash
# CI entry of the temporary bit-for-bit suite (netcdf_inputs_bitwise): REF (text inputs, built from
# `git archive`) against HEAD (NetCDF inputs) with the compiler CI already uses.
#
#   bash tests/integration/netcdf_inputs/run_ci.sh <debug|release> [python]
#
# Needs the environment of .github/scripts/setup_mpi_env.sh (UDALES_CMAKE_ARGS, MPIEXEC), as the CI
# step sets it, and full git history (REF must be in the clone; run_bitwise.py fails loudly else).
# Cases (5 steps): tests/cases/300 and the timedep_300 fixture on 1x1; tests/cases/101, 064, 526 on 2x2.
# Linux only: REF is built from master-era CMake files, which the macOS runner rejects (findFFTW note
# in .github/workflows/ci.yml).
set -eu
build_type="${1:-debug}"
python="${2:-python3}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
workdir="${UDALES_BITWISE_WORKDIR:-${RUNNER_TEMP:-${TMPDIR:-/tmp}}/udales-bitwise-$$}"
mkdir -p "$workdir"
trap 'rm -rf "$workdir"' EXIT
cmake_args=()
# `--cmake-arg=-D...` (one word): argparse reads a separate "-D..." word as an option
for a in ${UDALES_CMAKE_ARGS:-}; do cmake_args+=("--cmake-arg=$a"); done
if [ ${#cmake_args[@]} -eq 0 ]; then
    echo "UDALES_CMAKE_ARGS is empty: source .github/scripts/setup_mpi_env.sh first" >&2
    exit 2
fi
common=(--build-type "$build_type" --workdir "$workdir" --nsteps 5 "${cmake_args[@]}")
"$python" "$here/run_bitwise.py" "${common[@]}" --nprocx 1 --nprocy 1 --cases tests/cases/300 timedep_300
"$python" "$here/run_bitwise.py" "${common[@]}" --nprocx 2 --nprocy 2 --cases tests/cases/101 tests/cases/064 tests/cases/526
