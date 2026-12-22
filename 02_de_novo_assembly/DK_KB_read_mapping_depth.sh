#!/bin/bash
#SBATCH --job-name=mt_depth_qc
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-15%1
#SBATCH --output=/data/users/fscitfbu/jellyfish_mitogenome/logs/mt_depth_%A_%a.out
#SBATCH --error=/data/users/fscitfbu/jellyfish_mitogenome/logs/mt_depth_%A_%a.err

set -euo pipefail

export PATH="/data/users/fscitfbu/miniforge3/envs/mitogenome/bin:${PATH}"

for tool in bwa-mem2 samtools python3; do
    command -v "${tool}" >/dev/null 2>&1 || {
        echo "Error: Required executable '${tool}' not found in PATH." >&2
        exit 1
    }
done

BASE_DIR="/data/users/fscitfbu/jellyfish_mitogenome"
MANIFEST="${BASE_DIR}/manifests/DK_KB_samples.txt"
TRIM_DIR="${BASE_DIR}/trimmed_reads"
CURATED_DIR="${BASE_DIR}/assemblies/curated_final/individual"
OUT_BASE="${BASE_DIR}/mapping_qc"

mkdir -p "${OUT_BASE}/ref" "${OUT_BASE}/bam" "${OUT_BASE}/depth" "${OUT_BASE}/stats"

TARGET_ROW=$((SLURM_ARRAY_TASK_ID + 1))
FULL_SAMPLE=$(awk -v idx="${TARGET_ROW}" '!/^#/ && NF {c++; if (c==idx) {print $1; exit}}' "${MANIFEST}")
if [[ -z "${FULL_SAMPLE}" ]]; then
    echo "Error: Could not resolve sample for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" >&2
    exit 1
fi

SHORT_ID="${FULL_SAMPLE##*_}"
R1="${TRIM_DIR}/${FULL_SAMPLE}_R1.trimmed.fastq.gz"
R2="${TRIM_DIR}/${FULL_SAMPLE}_R2.trimmed.fastq.gz"
SRC_FASTA="${CURATED_DIR}/${SHORT_ID}_curated.fasta"

if [[ ! -f "${R1}" || ! -f "${R2}" ]]; then
    echo "Error: Missing trimmed reads for ${FULL_SAMPLE}: ${R1} / ${R2}" >&2
    exit 1
fi

if [[ ! -f "${SRC_FASTA}" ]]; then
    echo "Error: Missing curated assembly FASTA: ${SRC_FASTA}" >&2
    exit 1
fi

REF_FASTA="${OUT_BASE}/ref/${SHORT_ID}.fasta"
BAM_FILE="${OUT_BASE}/bam/${SHORT_ID}.sorted.bam"
DEPTH_FILE="${OUT_BASE}/depth/${SHORT_ID}.depth.tsv"
FLAGSTAT_FILE="${OUT_BASE}/stats/${SHORT_ID}.flagstat.txt"
IDXSTATS_FILE="${OUT_BASE}/stats/${SHORT_ID}.idxstats.txt"

echo "[$(date)] Starting bwa-mem2 read mapping for ${FULL_SAMPLE} (${SHORT_ID})"

cp "${SRC_FASTA}" "${REF_FASTA}"
bwa-mem2 index "${REF_FASTA}"
samtools faidx "${REF_FASTA}"

bwa-mem2 mem -t "${SLURM_CPUS_PER_TASK}" -R "@RG\tID:${SHORT_ID}\tSM:${SHORT_ID}\tPL:ILLUMINA" \
    "${REF_FASTA}" "${R1}" "${R2}" \
    | samtools view -@ 2 -bS - \
    | samtools sort -@ 4 -m 2G -o "${BAM_FILE}" -

samtools index "${BAM_FILE}"

samtools flagstat "${BAM_FILE}" > "${FLAGSTAT_FILE}"
samtools idxstats "${BAM_FILE}" > "${IDXSTATS_FILE}"
samtools depth -a -m 0 -Q 0 "${BAM_FILE}" > "${DEPTH_FILE}"

echo "[$(date)] Completed mapping and depth profiling for ${SHORT_ID}"
