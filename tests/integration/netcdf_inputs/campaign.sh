#!/bin/bash
# One configuration of the HX1 bit-for-bit campaign (issue #437): build REF (text inputs, `git archive
# 2a43b168`) and HEAD (NetCDF inputs), run the harness on every runnable case, then the input-dump test
# on every case with HEAD's solver.
#
#   bash campaign.sh <gnu-debug|intel-debug|intel-release> <snapshot dir> <output dir> [cases...]
#
# The snapshot dir is the repository root (a `git archive` of HEAD with a minimal .git so that the
# harness can reach REF; see hx1_campaign.pbs). Without `cases` the full campaign runs: every case of
# `run_bitwise.py --list-cases` marked runnable, the fixtures timedep_300, timedep_064, force_300, the
# alias 526-mode2, and tests/cases/300 with --lstratstart. Writes <output dir>/<config>/{bitwise,lstratstart,dump}.log
# and <config>/summary.txt (host, per-case result and seconds). Exit status: the worst of the stages
# (0 identical, 1 difference, 2 build/run failure).
set -u
config="$1"; snap="$(cd "$2" && pwd)"; out="$3"; shift 3
here="$snap/tests/integration/netcdf_inputs"
case "$config" in
    gnu-debug)     compiler=gnu;   btype=debug;   env_script="$here/hx1_gnu_pbs.sh" ;;
    intel-debug)   compiler=intel; btype=debug;   env_script="$here/hx1_intel.sh" ;;
    intel-release) compiler=intel; btype=release; env_script="$here/hx1_intel.sh" ;;
    *) echo "unknown configuration $config" >&2; exit 2 ;;
esac
py="$snap/tools/python/.venv/bin/python"
d="$out/$config"; mkdir -p "$d"
# several configurations may run at once on one node: no pinning, so they do not share cores
export I_MPI_PIN=off OMPI_MCA_hwloc_base_binding_policy=none
export MPLCONFIGDIR="$d/mpl"
run() { env -u PYTHONPATH PYTHONUNBUFFERED=1 "$py" "$@"; }
common=(--compiler "$compiler" --build-type "$btype" --env-script "$env_script" --workdir "$d/work")
rc=0
{ echo "config $config  host $(hostname)  start $(date -Is)"; echo "snapshot: $(cat "$snap/SOURCE_STATE.txt" 2>/dev/null | tr '\n' ' ')"; } | tee "$d/summary.txt"

t0=$SECONDS
run "$here/run_bitwise.py" "${common[@]}" --build-only > "$d/build.log" 2>&1
r=$?; echo "build REF+HEAD: exit $r ($((SECONDS - t0)) s)" | tee -a "$d/summary.txt"
if [ $r -ne 0 ]; then tail -30 "$d/build.log"; exit 2; fi
head_exe="$(sed -n 's/^HEAD_EXE=//p' "$d/build.log")"

if [ $# -gt 0 ]; then
    cases=("$@")
else
    mapfile -t cases < <(run "$here/run_bitwise.py" --list-cases | awk -F'\t' '$2=="runnable"{print $1}')
    cases+=(timedep_300 timedep_064 force_300 526-mode2)
fi
run "$here/run_bitwise.py" "${common[@]}" --cases "${cases[@]}" 2>&1 | tee "$d/bitwise.log"
r=${PIPESTATUS[0]}; [ $r -gt $rc ] && rc=$r
if [ $# -eq 0 ]; then
    run "$here/run_bitwise.py" "${common[@]}" --lstratstart --cases tests/cases/300 2>&1 | tee "$d/lstratstart.log"
    r=${PIPESTATUS[0]}; [ $r -gt $rc ] && rc=$r
fi
{ echo "--- bitwise (exit $rc)"; grep -E "^(timedep|force|526|tests/|examples/|[0-9]+)[^ ]*: (IDENTICAL|DIFFERENT)|^ERROR|relative L-inf" "$d/bitwise.log" "$d/lstratstart.log" 2>/dev/null; } | tee -a "$d/summary.txt"

if [ $# -eq 0 ]; then
    UDALES_EXE="$head_exe" UDALES_ENV_SCRIPT="$env_script" \
        run "$here/run_dump_all.py" 2>&1 | tee "$d/dump.log"
    r=${PIPESTATUS[0]}; [ $r -gt 1 ] && r=1; [ $r -gt $rc ] && rc=$r
    { echo "--- dump (every case)"; grep -E "^dump |^host" "$d/dump.log"; } | tee -a "$d/summary.txt"
fi
echo "config $config  finish $(date -Is)  exit $rc" | tee -a "$d/summary.txt"
exit $rc
