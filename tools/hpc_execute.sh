#!/usr/bin/env bash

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

# Copyright (C) 2016-2019 the uDALES Team.

set -euo pipefail

if (( $# < 1 ))
then
 echo "The experiment directory must be set."
 echo "usage: FROM THE TOP LEVEL DIRECTORY run: u-dales/tools/hpc_execute.sh <PATH_TO_CASE>"
 exit 1
fi

## go to experiment directory
pushd "$1"
inputdir=$(pwd)

## set experiment number via path
exp="${inputdir: -3}"

echo "experiment number: $exp"

## read in additional variables
if [ -f config.sh ]; then
    source config.sh
else
    echo "config.sh must be there inside $inputdir"
    exit 1
fi

## check if required variables are set
if [ -z "${DA_WORKDIR:-}" ]; then
    echo "Output top-level directory DA_WORKDIR must be set inside $inputdir/config.sh"
    exit 1
fi;
if [ -z "${DA_BUILD:-}" ]; then
    echo "Executable DA_BUILD must be set inside $inputdir/config.sh"
    exit 1
fi;
if [ ! -x "$DA_BUILD" ]; then
    echo "Executable DA_BUILD=$DA_BUILD does not exist or is not executable"
    echo "Build it first with: tools/build_executable.sh <icl|hx1> release"
    exit 1
fi
if [ -z "${DA_TOOLSDIR:-}" ]; then
    echo "Script directory DA_TOOLSDIR must be set inside $inputdir/config.sh"
    exit 1
fi;
if [ -z "${NNODE:-}" ]; then
    echo "Number of nodes NNODE must be set inside $inputdir/config.sh"
    echo "Product of NNODE and NCPU set in $inputdir/config.sh must be equal to the product of nprocx and nprocy set in $inputdir/namoptions.$exp"
    exit 1
fi;
if [ -z "${NCPU:-}" ]; then
    echo "Number of CPU cores on each node NCPU must be set inside $inputdir/config.sh"
    echo "Product of NNODE and NCPU set in $inputdir/config.sh must be equal to the product of nprocx and nprocy set in $inputdir/namoptions.$exp"
    exit 1
fi;
if [ -z "${WALLTIME:-}" ]; then
    echo "Wall clock time WALLTIME must be set inside $inputdir/config.sh"
    exit 1
fi;
if [ -z "${MEM:-}" ]; then
    echo "Memory requirement MEM must be set inside $inputdir/config.sh"
    exit 1
fi;

## ---------------------------------------------------------------------------
## Which cluster. Detected from the login node so the same script serves CX3
## and HX1; set UDALES_SYSTEM=<cx3|hx1> to override it.
## ---------------------------------------------------------------------------
if [ -z "${UDALES_SYSTEM:-}" ]; then
    # Three tells, tried in turn.
    # 1. The hostname: HX1 nodes are hx1-... (login: hx1-c12-login-1); CX3
    #    compute nodes are cx3-... but its login nodes are login-a, login-b,
    #    login-ai, login-bi.
    # 2. The module tree: HX1 keeps EasyBuild under /gpfs/easybuild/prod, CX3
    #    under /sw-eb.
    # 3. The PBS server from /etc/pbs.conf: pbs-6 serves HX1; Imperial's other
    #    server is CX3's.
    pbs_server=$(sed -n 's/^PBS_SERVER=//p' /etc/pbs.conf 2>/dev/null) || true
    case "$(hostname -s)" in
        hx1-*)         UDALES_SYSTEM=hx1; cluster_tell="hostname $(hostname -s)" ;;
        cx3-*|login-*) UDALES_SYSTEM=cx3; cluster_tell="hostname $(hostname -s)" ;;
    esac
    if [ -z "${UDALES_SYSTEM:-}" ]; then
        if [ -d /gpfs/easybuild/prod ]; then
            UDALES_SYSTEM=hx1; cluster_tell="module tree /gpfs/easybuild/prod"
        elif [ -d /sw-eb ]; then
            UDALES_SYSTEM=cx3; cluster_tell="module tree /sw-eb"
        fi
    fi
    if [ -z "${UDALES_SYSTEM:-}" ]; then
        case "$pbs_server" in
            pbs-6.*)        UDALES_SYSTEM=hx1; cluster_tell="PBS server $pbs_server" ;;
            *.hpc.ic.ac.uk) UDALES_SYSTEM=cx3; cluster_tell="PBS server $pbs_server" ;;
        esac
    fi
    if [ -z "${UDALES_SYSTEM:-}" ]; then
        echo "Could not tell which cluster this is: hostname $(hostname -s)," \
             "no /gpfs/easybuild/prod or /sw-eb, PBS server ${pbs_server:-none}."
        echo "Set UDALES_SYSTEM=cx3 or UDALES_SYSTEM=hx1 and run again."
        exit 1
    fi
else
    cluster_tell="UDALES_SYSTEM set by hand"
fi
echo "cluster: $UDALES_SYSTEM ($cluster_tell)"

## The runtime the executable was built against; keep in step with the
## matching block of tools/build_executable.sh.
case "$UDALES_SYSTEM" in
    cx3) job_modules='module load tools/prod
module load intel/2021a netCDF/4.8.0-iimpi-2021a netCDF-Fortran/4.5.3-iimpi-2021a FFTW/3.3.9-intel-2021a CMake/3.20.1-GCCcore-10.3.0 git/2.32.0-GCCcore-10.3.0-nodocs' ;;
    hx1) job_modules='module load intel/2023a netCDF/4.9.2-iimpi-2023a netCDF-Fortran/4.6.1-iimpi-2023a FFTW/3.3.10-intel-compilers-2023.1.0' ;;
    *)
        echo "Unknown UDALES_SYSTEM '$UDALES_SYSTEM': set it to cx3 or hx1."
        exit 1
        ;;
esac

## Optional PBS placement from config.sh, e.g. PLACE=excl to have the node to
## yourself (nothing else scheduled on it; you still pay only for NCPU). The
## same directive works on CX3 and HX1, both PBS Pro. Unset means the default,
## and on the shared small/medium pools that is a shared node.
pbs_directives="#PBS -l walltime=${WALLTIME}
#PBS -l select=${NNODE}:ncpus=${NCPU}:mpiprocs=${NCPU}:mem=${MEM}"
if [ -n "${PLACE:-}" ]; then
    pbs_directives="${pbs_directives}
#PBS -l place=${PLACE}"
fi

## set the output directory
outdir="$DA_WORKDIR/$exp"

## Refuse to run into an existing output directory. uDALES never removes,
## modifies or overwrites existing results; that decision stays with the user.
if [ -e "$outdir" ]; then
    echo "ERROR: output directory $outdir already exists." >&2
    echo "       uDALES does not remove, modify or overwrite existing results." >&2
    echo "       To run a new case, give it a case number that has no output directory yet." >&2
    echo "       To rerun case $exp on purpose, move or delete its output directory yourself first, e.g." >&2
    echo "         mv $outdir ${outdir}_old        or        rm -r $outdir" >&2
    exit 1
fi

## The solver reads its non-facet inputs from NetCDF files; stop here, before any
## copying or job submission, if a case still has only the text files.
source "$DA_TOOLSDIR/check_nc_inputs.sh"
check_nc_inputs "$inputdir" "$exp" || exit 1

## create output directory and copy the inputs
## The executable is copied in with the inputs and the run uses that copy:
## $DA_BUILD usually lives in the repo on $HOME, whose I/O bandwidth is throttled
## from the compute nodes, and it pins the binary for the run so a rebuild while
## the job is queued cannot change what executes.
mkdir -p "$outdir"
cp -r -P "$inputdir"/* "$outdir"
cp --preserve=mode "$DA_BUILD" "$outdir/u-dales"
pushd "$outdir"

echo "writing job.$exp."

## write new job.exp file for HPC
cat <<EOF > "job.$exp"
#!/bin/bash
${pbs_directives}
set -eo pipefail
${job_modules}
EOF

## Report how long this job waited in the queue, from PBS's own timestamps.
## Quoted heredoc: nothing below is expanded at submit time.
cat <<'EOF' >> "job.$exp"
queue_wait_line() {
    local info qt st w
    if [ -n "${PBS_JOBID:-}" ] && command -v qstat >/dev/null 2>&1; then
        info=$(qstat -f "$PBS_JOBID" 2>/dev/null)
        qt=$(printf '%s\n' "$info" | awk -F' = ' '/^[[:space:]]*qtime = /{print $2}')
        st=$(printf '%s\n' "$info" | awk -F' = ' '/^[[:space:]]*stime = /{print $2}')
        if [ -n "$qt" ] && [ -n "$st" ]; then
            w=$(( $(date -d "$st" +%s) - $(date -d "$qt" +%s) ))
            printf 'PBS job %s on %s: queued %s, started %s, queue wait %dm %02ds\n' \
                "$PBS_JOBID" "$(hostname -s)" "$qt" "$st" $((w / 60)) $((w % 60))
            return
        fi
    fi
    echo "PBS queue wait: unknown (not under PBS, or qstat unavailable)"
}
EOF

## The queue-wait line goes into output.exp.log ahead of this run's solver output.
cat <<EOF >> "job.$exp"
pushd "$outdir"
queue_wait_line >> "$outdir/output.$exp.log"
echo "cluster: $UDALES_SYSTEM ($cluster_tell)" >> "$outdir/output.$exp.log"
mpirun -v6 -n $(( $NCPU * $NNODE )) "$outdir/u-dales" "$outdir/namoptions.$exp" >> "$outdir/output.$exp.log" 2>&1
EOF

## submit job.exp file to queue
qsub "job.$exp"

echo "job.$exp submitted."

popd
