#!/bin/bash
#SBATCH --job-name=mitofinder_megahit
#SBATCH --output=logs/mitofinder_%A_%a.out
#SBATCH --error=logs/mitofinder_%A_%a.err
#SBATCH --array=0-15%1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00

set -eo pipefail

# --- Activate MitoFinder Mamba Environment ---
source /data/users/fscitfbu/miniforge3/etc/profile.d/conda.sh
conda activate mitofinder

set -u

# --- Paths and Parameters ---
WORKDIR="/data/users/fscitfbu/jellyfish_mitogenome"
MANIFEST="${WORKDIR}/manifests/DK_KB_samples.txt"
REF_GB="${WORKDIR}/references/Mastigias_albipunctata_PP763744.gb"
TRIM_DIR="${WORKDIR}/trimmed_reads"
OUT_BASE="${WORKDIR}/assemblies/mitofinder"

THREADS=${SLURM_CPUS_PER_TASK:-16}
MEM_GB=56

# --- Resolve Sample from Manifest (0-indexed) ---
SAMPLE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${MANIFEST}" | awk '{print $1}')
if [[ -z "${SAMPLE}" ]]; then
    echo "Error: No sample found for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" >&2
    exit 1
fi

R1="${TRIM_DIR}/${SAMPLE}_R1.trimmed.fastq.gz"
R2="${TRIM_DIR}/${SAMPLE}_R2.trimmed.fastq.gz"

if [[ ! -f "${R1}" || ! -f "${R2}" ]]; then
    echo "Error: Missing trimmed reads for ${SAMPLE}: ${R1} / ${R2}" >&2
    exit 1
fi

mkdir -p "${OUT_BASE}"
cd "${OUT_BASE}"

echo "[$(date)] Starting MitoFinder (MetaSPAdes, Code 4) for ${SAMPLE}"

mitofinder \
    -j "${SAMPLE}" \
    -1 "${R1}" \
    -2 "${R2}" \
    -r "${REF_GB}" \
    -o 4 \
    -p "${THREADS}" \
    -m "${MEM_GB}" \
    --new-genes -t arwen

echo "[$(date)] Completed MitoFinder for ${SAMPLE}"
