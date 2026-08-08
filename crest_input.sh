#!/bin/bash
#SBATCH --job-name=crest_xtb
#SBATCH --account=hilkka
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00
#SBATCH --output=crest_xtb_%j.out
#SBATCH --error=crest_xtb_%j.err

set -euo pipefail

# -----------------------------------------------------------------------
# IMPORTANT: Set input .xyz file path
# -----------------------------------------------------------------------

INPUT=~/conf_data/154new.xyz

CONTAINER=~/conftainer.sif

mkdir ~/"$(basename "$INPUT" .xyz)"
cd ~/"$(basename "$INPUT" .xyz)"

# -----------------------------------------------------------------------
# IMPORTANT: Set charge and unpaired electrons
# -----------------------------------------------------------------------

CHARGE=1
UHF=0

# -----------------------------------------------------------------------
# IMPORTANT: Set solvation and any other additional keywords you'd like
# -----------------------------------------------------------------------

CREST_LEVEL="--msreact --msnshifts 5000 --msnshifts2 50 --msmolbar --msiso --T 28"

# Keep the same as crest level
XTB_LEVEL="--gfn2"

# -----------------------------------------------------------------------
# Don't edit below this line
# -----------------------------------------------------------------------

NTHREADS=${SLURM_CPUS_PER_TASK}

if [[ ! -f "${INPUT}" ]]; then
    echo "ERROR: Input file ${INPUT} not found."
    exit 1
fi

if [[ ! -f "${CONTAINER}" ]]; then
    echo "ERROR: Apptainer container ${CONTAINER} not found."
    exit 1
fi

echo "Running on host: $(hostname)"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Input structure: $(basename "${INPUT}")"
echo "Container: ${CONTAINER}"
echo "Threads: ${NTHREADS}"

export OMP_NUM_THREADS=${NTHREADS}
export MKL_NUM_THREADS=${NTHREADS}
export OPENBLAS_NUM_THREADS=${NTHREADS}

# Optimize initial structure with xTB

echo "Starting xTB optimization..."

apptainer exec \
    --bind "${PWD}:${PWD}" \
    --pwd "${PWD}" \
    "${CONTAINER}" \
    xtb "${INPUT}" ${XTB_LEVEL} --opt \
    --chrg "${CHARGE}" --uhf "${UHF}" \
    --parallel "${NTHREADS}" \
    > "$(basename "$INPUT" .xyz)"_xtb_opt.out

if [[ ! -f xtbopt.xyz ]]; then
    echo "ERROR: xTB optimization did not produce xtbopt.xyz"
    exit 1
fi

cp xtbopt.xyz "$(basename "$INPUT" .xyz)"_optimized.xyz

echo "xTB optimization finished. Optimized structure saved as "${INPUT%.*}"_optimized.xyz"

# Run CREST conformational search

echo "Starting CREST conformational sampling..."

apptainer exec \
    --bind "${PWD}:${PWD}" \
    --pwd "${PWD}" \
    "${CONTAINER}" \
    crest "$(basename "$INPUT" .xyz)"_optimized.xyz ${CREST_LEVEL} -T "${NTHREADS}" \
    > "$(basename "$INPUT" .xyz)"_crest.out

echo "CREST run finished."

echo "Main expected output files:"
echo "  "$(basename "$INPUT" .xyz)"_optimized.xyz"
echo "  "$(basename "$INPUT" .xyz)"_xtb_opt.out"
echo "  "$(basename "$INPUT" .xyz)"_crest.out"
echo "  crest_conformers.xyz"
echo "  crest_rotamers.xyz"
echo "Check crest_best.xyz for lowest energy conformer"