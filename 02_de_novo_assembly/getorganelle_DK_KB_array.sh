#!/bin/bash
#SBATCH --job-name=GO_DK_KB
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-15%2
#SBATCH --output=getorganelle_logs/GO_%A_%a.out
#SBATCH --error=getorganelle_logs/GO_%A_%a.err

set -euo pipefail

# Move to project directory
cd "$SLURM_SUBMIT_DIR"

# Activate environment
source ~/miniforge3/etc/profile.d/conda.sh
conda activate mitogenome

# Sample list: DK4 deliberately excluded
SAMPLES=(
    DK6
    DK8
    DK11
    DK14
    DK15
    DK16
    DK18
    KB1
    KB3
    KB5
    KB6
    KB7
    KB8
    KB13
    KB15
)

SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"

# Input files
PREFIX="KSGtEC_WGS_23112026_${SAMPLE}"

R1="trimmed_reads/${PREFIX}_R1.trimmed.fastq.gz"
R2="trimmed_reads/${PREFIX}_R2.trimmed.fastq.gz"

# Reference
SEED="references/Mastigias_albipunctata_PP763744.fasta"

# Output directory
OUTDIR="getorganelle_results/${SAMPLE}"

echo "=========================================="
echo "Sample: ${SAMPLE}"
echo "Start: $(date)"
echo "Node: $(hostname)"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo "=========================================="

# Check inputs
if [[ ! -s "$R1" ]]; then
    echo "ERROR: Missing R1: $R1"
    exit 1
fi

if [[ ! -s "$R2" ]]; then
    echo "ERROR: Missing R2: $R2"
    exit 1
fi

if [[ ! -s "$SEED" ]]; then
    echo "ERROR: Missing reference: $SEED"
    exit 1
fi

# Protect existing results
if [[ -e "$OUTDIR" ]]; then
    echo "ERROR: Output already exists: $OUTDIR"
    echo "Not overwriting existing results."
    exit 1
fi

# Check GetOrganelle
command -v get_organelle_from_reads.py

echo "Running GetOrganelle for ${SAMPLE}"

get_organelle_from_reads.py \
    -1 "$R1" \
    -2 "$R2" \
    -s "$SEED" \
    -o "$OUTDIR" \
    -F animal_mt \
    -R 10 \
    -k 21,45,65,85,105 \
    -t "${SLURM_CPUS_PER_TASK}"

STATUS=$?

echo "=========================================="
echo "Sample: ${SAMPLE}"
echo "Finished: $(date)"
echo "Exit status: ${STATUS}"
echo "=========================================="

exit "$STATUS"
