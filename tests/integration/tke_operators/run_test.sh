#!/bin/bash
# TKE operator / pair-form / SGS-flux pins (runmodes 1008-1010) on the stretched-grid case 300.
# RUNMODES selects which run (default: only those whose tests exist so far).

set -u

if ! command -v module >/dev/null 2>&1 && [ -f /etc/profile.d/modules.sh ]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi

# NOTE: this default matches the other solver suites, but it does NOT match the
# stack tools/build_executable.sh actually builds with on CX3
# (intel/2021a + netCDF-Fortran/4.5.3). Running a netCDF-writing case with the
# 4.6.1 runtime against a 4.5.3-linked binary segfaults inside nf90_def_var.
# This test never writes NetCDF so it is unaffected; override
# UDALES_RUNTIME_MODULES if you need the build-matching stack.
UDALES_RUNTIME_MODULES="${UDALES_RUNTIME_MODULES:-intel/2025a netCDF/4.9.2-iimpi-2023a netCDF-Fortran/4.6.1-iimpi-2023a FFTW/3.3.9-intel-2021a CMake/3.29.3-GCCcore-13.3.0 git/2.45.1-GCCcore-13.3.0}"

if command -v module >/dev/null 2>&1; then
    module load $UDALES_RUNTIME_MODULES
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
UDALES_BUILD="${UDALES_BUILD:-${REPO_ROOT}/build/debug/u-dales}"
CASE_SOURCE="${CASE_SOURCE:-${REPO_ROOT}/tests/cases/300}"
NAMELIST="${NAMELIST:-namoptions.300}"
TMPDIR_PARENT="${TMPDIR_PARENT:-}"

# launcher, extra arguments and the one-rank-per-CPU pre-flight check (never oversubscribe)
# shellcheck disable=SC1091
source "${REPO_ROOT}/tools/mpi_env.sh"
if [ -z "$TMPDIR_PARENT" ]; then
    TMPDIR_PARENT="$TMPDIR"
fi

if [ ! -f "$UDALES_BUILD" ]; then
    echo "ERROR: u-dales executable not found at: $UDALES_BUILD"
    exit 1
fi

if [ ! -d "$CASE_SOURCE" ]; then
    echo "ERROR: Case source not found: $CASE_SOURCE"
    exit 1
fi

if [ -n "$TMPDIR_PARENT" ]; then
    ROOT_RUN_DIR="$(mktemp -d "${TMPDIR_PARENT%/}/tke-operators-XXXXXX")"
else
    ROOT_RUN_DIR="$(mktemp -d)"
fi
trap 'rm -rf "$ROOT_RUN_DIR"' EXIT

failures=0

run_mode() {
    local label="$1"
    local npx="$2"
    local npy="$3"
    local np="$4"
    local namelist_source="$5"
    local run_dir="${ROOT_RUN_DIR}/${label}"

    mkdir -p "$run_dir"
    cp -r "$CASE_SOURCE"/. "$run_dir"/
    if [ ! -f "$namelist_source" ]; then
        echo "ERROR: Namelist source not found: $namelist_source"
        exit 1
    fi
    cp "$namelist_source" "$run_dir/$NAMELIST"

    echo "=========================================="
    echo "Running TEST_TKE [$label]"
    echo "MPI processes: $np"
    echo "nprocx/nprocy: $npx/$npy"
    echo "Run directory: $run_dir"
    echo "=========================================="

    local run_rc=0
    (
        cd "$run_dir" || exit 1
        mpi_preflight "$np" || exit 1
        "$MPIEXEC" $MPI_LAUNCH_EXTRA_ARGS -n "$np" "$UDALES_BUILD" "$NAMELIST" > run.log 2>&1
    ) || run_rc=$?

    if [ "$run_rc" -ne 0 ]; then
        echo "FAIL: TEST_TKE [$label] exited with code $run_rc"
        tail -n 120 "${run_dir}/run.log" || true
        failures=$((failures + 1))
        return
    fi

    if ! grep -q "ALL TESTS PASSED: ${PASS}" "${run_dir}/run.log"; then
        echo "FAIL: TEST_TKE [$label]"
        tail -n 120 "${run_dir}/run.log" || true
        failures=$((failures + 1))
    fi
}

for rm in ${RUNMODES:-1008 1009 1010}; do
  RUNMODE=$rm
  case $rm in
    1008) PASS=tests_tke_operators ;;
    1009) PASS=tests_tke_pairform ;;
    1010) PASS=tests_tke_sgsflux ;;
    *) echo "ERROR: unknown runmode $rm"; exit 1 ;;
  esac
  sed "s/^runmode .*/runmode      = $rm/; s/^nprocx .*/nprocx       = 1/; s/^nprocy .*/nprocy       = 1/" \
      "${SCRIPT_DIR}/namoptions.tke" > "${ROOT_RUN_DIR}/nam.$rm.serial"
  sed "s/^runmode .*/runmode      = $rm/; s/^nprocx .*/nprocx       = 2/; s/^nprocy .*/nprocy       = 2/" \
      "${SCRIPT_DIR}/namoptions.tke" > "${ROOT_RUN_DIR}/nam.$rm.xysplit"
  sed "s/^runmode .*/runmode      = $rm/; s/^nprocx .*/nprocx       = 2/; s/^nprocy .*/nprocy       = 1/" \
      "${SCRIPT_DIR}/namoptions.tke" > "${ROOT_RUN_DIR}/nam.$rm.xonly"
  sed "s/^runmode .*/runmode      = $rm/; s/^nprocx .*/nprocx       = 1/; s/^nprocy .*/nprocy       = 2/" \
      "${SCRIPT_DIR}/namoptions.tke" > "${ROOT_RUN_DIR}/nam.$rm.yonly"
  run_mode "$rm-serial"  1 1 1 "${ROOT_RUN_DIR}/nam.$rm.serial"
  run_mode "$rm-xonly"   2 1 2 "${ROOT_RUN_DIR}/nam.$rm.xonly"
  run_mode "$rm-yonly"   1 2 2 "${ROOT_RUN_DIR}/nam.$rm.yonly"
  run_mode "$rm-xysplit" 2 2 4 "${ROOT_RUN_DIR}/nam.$rm.xysplit"
done

echo "=========================================="
if [ "$failures" -eq 0 ]; then
    echo "All TEST_TKE runs passed"
    echo "=========================================="
    exit 0
else
    echo "TEST_TKE failures: $failures"
    echo "Preserving run directory: $ROOT_RUN_DIR"
    trap - EXIT
    echo "=========================================="
    exit 1
fi
