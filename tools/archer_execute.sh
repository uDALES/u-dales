#!/bin/bash

set -euo pipefail

if (( $# < 1 ))
then
 echo "The experiment directory must be set."
 echo "usage: FROM THE TOP LEVEL DIRECTORY run: bash ./u-dales/tools/archer_execute.sh <PATH_TO_CASE>"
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
    echo "Build it first with: tools/build_executable.sh archer release"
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
if [ -z "${QOS:-}" ]; then
    echo "Job quota QOS must be set inside $inputdir/config.sh"
    exit 1
fi;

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

echo "writing job.$exp.slurm"

## write new job.exp.slurm file
cat <<EOF > "job.$exp.slurm"
#!/bin/bash
#SBATCH --job-name=${exp}
#SBATCH --time=${WALLTIME}
#SBATCH --nodes=${NNODE}
#SBATCH --tasks-per-node=${NCPU}
#SBATCH --cpus-per-task=1
#SBATCH --account=n02-ASSURE
#SBATCH --partition=standard
#SBATCH --qos=${QOS}
set -eo pipefail
module load epcc-job-env
export OMP_NUM_THREADS=1
srun --distribution=block:block --hint=nomultithread "$outdir/u-dales" "$outdir/namoptions.$exp" >> "$outdir/output.$exp.log" 2>&1
EOF

## submit job.exp file to queue
sbatch "job.$exp.slurm"

echo "job.$exp.slurm submitted."

popd
