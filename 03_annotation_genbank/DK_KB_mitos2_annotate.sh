#!/bin/bash
#SBATCH --job-name=mitos2_ann
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --array=0-15%4
#SBATCH --output=/data/users/fscitfbu/jellyfish_mitogenome/logs/mitos2_%A_%a.out
#SBATCH --error=/data/users/fscitfbu/jellyfish_mitogenome/logs/mitos2_%A_%a.err

set -euo pipefail

MITOS_ENV="/data/users/fscitfbu/miniforge3/envs/mitos2"
export PATH="${MITOS_ENV}/bin:/data/users/fscitfbu/miniforge3/envs/mitogenome/bin:${PATH}"

if [[ -x "${MITOS_ENV}/bin/runmitos" ]]; then
    MITOS_CMD=("${MITOS_ENV}/bin/runmitos")
elif [[ -x "${MITOS_ENV}/bin/runmitos.py" ]]; then
    MITOS_CMD=("${MITOS_ENV}/bin/runmitos.py")
else
    RUNMITOS_PY=$(find "${MITOS_ENV}" -maxdepth 6 -name "runmitos.py" -type f 2>/dev/null | head -n 1 || true)
    if [[ -n "${RUNMITOS_PY}" ]]; then
        MITOS_CMD=("${MITOS_ENV}/bin/python3" "${RUNMITOS_PY}")
    else
        echo "Error: Neither runmitos nor runmitos.py found in ${MITOS_ENV}." >&2
        exit 1
    fi
fi

REF_PARENT="${MITOS_REFDIR:-/data/users/fscitfbu/jellyfish_mitogenome/databases/mitos2}"
REF_VER="${MITOS_REFVER:-refseq89m}"

if [[ ! -d "${REF_PARENT}/${REF_VER}" ]]; then
    echo "Error: Reference directory not found: ${REF_PARENT}/${REF_VER}" >&2
    exit 1
fi

BASE_DIR="/data/users/fscitfbu/jellyfish_mitogenome"
MANIFEST="${BASE_DIR}/manifests/DK_KB_samples.txt"
CURATED_DIR="${BASE_DIR}/assemblies/curated_final/individual"
OUT_BASE="${BASE_DIR}/annotations/mitos2"

mkdir -p "${OUT_BASE}"

TARGET_ROW=$((SLURM_ARRAY_TASK_ID + 1))
FULL_SAMPLE=$(awk -v idx="${TARGET_ROW}" '!/^#/ && NF {c++; if (c==idx) {print $1; exit}}' "${MANIFEST}")
if [[ -z "${FULL_SAMPLE}" ]]; then
    echo "Error: Could not resolve sample for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" >&2
    exit 1
fi

SHORT_ID="${FULL_SAMPLE##*_}"
SRC_FASTA="${CURATED_DIR}/${SHORT_ID}_curated.fasta"
SAMPLE_OUT="${OUT_BASE}/${SHORT_ID}"

if [[ ! -f "${SRC_FASTA}" ]]; then
    echo "Error: Curated FASTA not found: ${SRC_FASTA}" >&2
    exit 1
fi

echo "[$(date)] Running MITOS2 (Code 4, linear) on ${SHORT_ID} using ${MITOS_CMD[*]}"
rm -rf "${SAMPLE_OUT}"
mkdir -p "${SAMPLE_OUT}"

"${MITOS_CMD[@]}" \
    --input "${SRC_FASTA}" \
    --code 4 \
    --outdir "${SAMPLE_OUT}" \
    --refdir "${REF_PARENT}" \
    --refseqver "${REF_VER}" \
    --linear

if [[ ! -s "${SAMPLE_OUT}/result.gff" ]]; then
    echo "Error: MITOS2 completed without generating non-empty ${SAMPLE_OUT}/result.gff" >&2
    exit 1
fi

echo "[$(date)] Completed MITOS2 annotation for ${SHORT_ID}"
