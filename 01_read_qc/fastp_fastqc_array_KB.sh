#!/bin/bash
#SBATCH --job-name=KB_fastp_QC
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=08:00:00
#SBATCH --array=0-7
#SBATCH --output=logs/KB_fastp_QC_%A_%a.out
#SBATCH --error=logs/KB_fastp_QC_%A_%a.err

set -euo pipefail

# =====================================================
# 1. ACTIVATE CONDA ENVIRONMENT
# =====================================================

# Uncomment if compute nodes do not inherit the active mitogenome environment
#source ~/miniforge3/etc/profile.d/conda.sh
#conda activate mitogenome

# Check required programs
command -v fastp >/dev/null 2>&1 || { echo "ERROR: fastp not found in PATH"; exit 1; }
command -v fastqc >/dev/null 2>&1 || { echo "ERROR: fastqc not found in PATH"; exit 1; }

# =====================================================
# 2. DEFINE DIRECTORIES
# =====================================================

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
INPUT_DIR="${PROJECT_DIR}/rawdata"
OUTPUT_DIR="${PROJECT_DIR}/trimmed_reads"
REPORT_DIR="${PROJECT_DIR}/fastp_reports"
FASTQC_DIR="${PROJECT_DIR}/fastqc_trimmed"
MANIFEST="${PROJECT_DIR}/manifests/KB_samples.txt"

THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "$OUTPUT_DIR" "$REPORT_DIR" "$FASTQC_DIR"

# =====================================================
# 3. IDENTIFY SAMPLE FOR THIS ARRAY TASK
# =====================================================

SAMPLE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$MANIFEST")

if [[ -z "$SAMPLE" ]]; then
    echo "ERROR: No sample found for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

SAMPLE_DIR="${INPUT_DIR}/${SAMPLE}"

R1="${SAMPLE_DIR}/${SAMPLE}_R1.fastq.gz"
R2="${SAMPLE_DIR}/${SAMPLE}_R2.fastq.gz"

OUT_R1="${OUTPUT_DIR}/${SAMPLE}_R1.trimmed.fastq.gz"
OUT_R2="${OUTPUT_DIR}/${SAMPLE}_R2.trimmed.fastq.gz"

HTML="${REPORT_DIR}/${SAMPLE}_fastp.html"
JSON="${REPORT_DIR}/${SAMPLE}_fastp.json"

# =====================================================
# 4. PRINT JOB INFORMATION
# =====================================================

echo "======================================"
echo "Sample: ${SAMPLE}"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Start: $(date)"
echo "======================================"

# =====================================================
# 5. CHECK INPUT FILES
# =====================================================

[[ -s "$R1" ]] || {
    echo "ERROR: R1 missing or empty: $R1"
    exit 1
}

[[ -s "$R2" ]] || {
    echo "ERROR: R2 missing or empty: $R2"
    exit 1
}

# =====================================================
# 6. RUN FASTP
# =====================================================

echo "Running fastp for ${SAMPLE}..."

fastp \
    --in1 "$R1" \
    --in2 "$R2" \
    --out1 "$OUT_R1" \
    --out2 "$OUT_R2" \
    --detect_adapter_for_pe \
    --trim_poly_x \
    --length_required 50 \
    --thread "$THREADS" \
    --html "$HTML" \
    --json "$JSON"

# =====================================================
# 7. VERIFY OUTPUT FASTQ FILES
# =====================================================

echo "Checking compressed FASTQ outputs..."

gzip -t "$OUT_R1"
gzip -t "$OUT_R2"

# =====================================================
# 8. RUN FASTQC ON TRIMMED READS
# =====================================================

echo "Running FastQC for ${SAMPLE}..."

fastqc \
    --threads "$THREADS" \
    --outdir "$FASTQC_DIR" \
    "$OUT_R1" "$OUT_R2"

# =====================================================
# 9. COMPLETION
# =====================================================

echo "======================================"
echo "Successfully completed: ${SAMPLE}"
echo "End: $(date)"
echo "======================================"
