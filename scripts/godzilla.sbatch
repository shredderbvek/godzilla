#!/bin/bash

# ==============================================================================
# SLURM Configuration for Godzilla MOOSE Simulation
# Optimized for CAMML Lab Account (account: mam, partition: inv-camml)
# ==============================================================================
#SBATCH --job-name=godzilla
#SBATCH --account=mam
#SBATCH --partition=inv-camml

# Dedicated CAMML investor node hardware: 2 sockets x 20 cores = 40 cores/node
# Optimal MOOSE CP layout: 10 MPI ranks x 4 OpenMP threads = 40 CPU cores
#SBATCH --nodes=1
#SBATCH --ntasks=10
#SBATCH --cpus-per-task=4

# Exclusive access to the node ensures dedicated memory bandwidth and full ~750GB RAM
#SBATCH --exclusive

# Maximum runtime (inv-camml allows up to 7 days)
#SBATCH --time=7-00:00:00

#SBATCH --output=godzilla-slurm-%j.out
#SBATCH --error=godzilla-slurm-%j.err

set -e

# Move to the submission directory before checking or launching the executable.
cd "${SLURM_SUBMIT_DIR:-$PWD}"

# ============================================================
# Initialize the runtime environment
# ============================================================

echo "Cleaning inherited software modules..."

# Remove sticky modules too, then restore the two modules required by the job.
module --force purge
module load arcc/1.0
module load slurm/latest

echo "Loading Godzilla runtime modules..."

# moose-env.sh is a build environment and also loads Python and libtirpc.
# Those modules replace gcc-runtime/11.5.0 with gcc-runtime/15.2.0 even
# though gcc/15.2.0 itself depends on the former.  The executable only needs
# the compiler and MPI runtime modules below.
module load gcc/15.2.0
module load openmpi/5.0.10

echo "===== Final loaded modules ====="
module list 2>&1

echo "===== MPI environment ====="
command -v mpicc
command -v mpicxx
command -v mpirun
command -v srun

echo "===== Missing shared libraries ====="
if [[ ! -x "$HOME/projects/godzilla/godzilla-opt" ]]; then
    echo "ERROR: $HOME/projects/godzilla/godzilla-opt is missing or not executable" >&2
    exit 1
fi

if ! LDD_OUTPUT="$(ldd "$HOME/projects/godzilla/godzilla-opt")"; then
    echo "ERROR: Unable to inspect $HOME/projects/godzilla/godzilla-opt dependencies" >&2
    exit 1
fi

if grep -q "not found" <<< "$LDD_OUTPUT"; then
    grep "not found" <<< "$LDD_OUTPUT"
    echo "ERROR: Missing shared libraries" >&2
    exit 1
else
    echo "No missing shared libraries reported"
fi

# Parse command line flags
INPUT_FILE=""
EXTRA_ARGS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)
            if [[ -n "${2:-}" && ! "$2" =~ ^- ]]; then
                INPUT_FILE="$2"
                shift 2
            else
                echo "Error: Argument for $1 is missing." >&2
                exit 1
            fi
            ;;
        -i=*|--input=*)
            INPUT_FILE="${1#*=}"
            shift 1
            ;;
        -h|--help)
            echo "Usage: sbatch ~/projects/godzilla/scripts/godzilla.sbatch -i <input_file.i> [options]"
            echo ""
            echo "Arguments:"
            echo "  -i, --input <file>   Input file name (.i) to run (required)"
            echo "  -h, --help           Show this help message"
            echo "  [options]            Additional arguments passed directly to godzilla-opt"
            exit 0
            ;;
        *)
            if [[ -z "$INPUT_FILE" && ( "$1" =~ \.i$ || -f "$1" ) ]]; then
                INPUT_FILE="$1"
            else
                EXTRA_ARGS+=("$1")
            fi
            shift 1
            ;;
    esac
done

if [[ -z "$INPUT_FILE" ]]; then
    echo "Error: No input file specified." >&2
    echo "Usage: sbatch ~/projects/godzilla/scripts/godzilla.sbatch -i <input_file.i> [options]" >&2
    exit 1
fi

if [[ ! -f "$INPUT_FILE" ]]; then
    echo "Error: Input file '$INPUT_FILE' not found in $(pwd)" >&2
    exit 1
fi

# Thread and CPU affinity settings
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OMP_PLACES=cores
export OMP_PROC_BIND=spread

echo "============================================================"
echo " Godzilla MOOSE Simulation"
echo "============================================================"
echo "Job ID        : ${SLURM_JOB_ID:-N/A}"
echo "Partition     : ${SLURM_JOB_PARTITION:-inv-camml}"
echo "Node(s)       : ${SLURM_JOB_NODELIST:-$(hostname)}"
echo "MPI ranks     : ${SLURM_NTASKS:-1}"
echo "Threads/rank  : ${SLURM_CPUS_PER_TASK:-1}"
echo "Total CPUs    : $((${SLURM_NTASKS:-1} * ${SLURM_CPUS_PER_TASK:-1}))"
echo "Working dir   : $(pwd)"
echo "Input file    : $INPUT_FILE"
if [[ ${#EXTRA_ARGS[@]} -gt 0 ]]; then
    echo "Extra args    : ${EXTRA_ARGS[*]}"
fi
echo "Start time    : $(date)"
echo "============================================================"

# Run Godzilla with Slurm srun or fallback to mpirun outside Slurm
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    srun --cpu-bind=cores "$HOME/projects/godzilla/godzilla-opt" \
        -i "$INPUT_FILE" \
        --n-threads="${SLURM_CPUS_PER_TASK:-1}" \
        "${EXTRA_ARGS[@]}"
else
    mpirun -n "${SLURM_NTASKS:-1}" "$HOME/projects/godzilla/godzilla-opt" \
        -i "$INPUT_FILE" \
        --n-threads="${SLURM_CPUS_PER_TASK:-1}" \
        "${EXTRA_ARGS[@]}"
fi

echo
echo "============================================================"
echo "Simulation completed"
echo "End time      : $(date)"
echo "============================================================"
