#!/bin/bash
#SBATCH --job-name=DK_KB_novoplasty
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=logs/DK_KB_novoplasty_%A_%a.out
#SBATCH --error=logs/DK_KB_novoplasty_%A_%a.err

set -euo pipefail

# =====================================================
# 1. ACTIVATE CONDA ENVIRONMENT & CHECK EXECUTABLE
# =====================================================

source ~/miniforge3/etc/profile.d/conda.sh
#conda activate mitogenome

NOVOPLASTY_BIN=$(command -v NOVOPlasty4.3.5.pl || command -v NOVOPlasty4.3.3.pl || command -v NOVOPlasty4.3.1.pl || command -v NOVOPlasty.pl || true)
if [[ -z "$NOVOPLASTY_BIN" ]]; then
    echo "ERROR: NOVOPlasty executable not found in PATH."
    exit 1
fi

# =====================================================
# 2. DEFINE DIRECTORIES & PARAMETERS
# =====================================================

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
TRIMMED_DIR="${PROJECT_DIR}/trimmed_reads"
OUT_BASE="${PROJECT_DIR}/assemblies/novoplasty"
MANIFEST="${PROJECT_DIR}/manifests/DK_KB_samples.txt"

# UPDATE THIS PATH to your Mastigias sp. seed FASTA (e.g., 16S or COI)
SEED_FASTA="${PROJECT_DIR}/references/Mastigias_albipunctata_PP763744.fasta"

KMER=33
READ_LENGTH=150
INSERT_SIZE=350
GENOME_RANGE="12000-22000"

# =====================================================
# 3. IDENTIFY SAMPLE FOR THIS ARRAY TASK
# =====================================================

SAMPLE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$MANIFEST")

if [[ -z "$SAMPLE" ]]; then
    echo "ERROR: No sample found for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

R1="${TRIMMED_DIR}/${SAMPLE}_R1.trimmed.fastq.gz"
R2="${TRIMMED_DIR}/${SAMPLE}_R2.trimmed.fastq.gz"
SAMPLE_OUT="${OUT_BASE}/${SAMPLE}"
CONFIG_FILE="${SAMPLE_OUT}/config_${SAMPLE}.txt"

mkdir -p "$SAMPLE_OUT"

# =====================================================
# 4. VALIDATE INPUTS
# =====================================================

[[ -s "$SEED_FASTA" ]] || { echo "ERROR: Seed FASTA missing or empty: $SEED_FASTA"; exit 1; }
[[ -s "$R1" ]] || { echo "ERROR: Trimmed R1 missing or empty: $R1"; exit 1; }
[[ -s "$R2" ]] || { echo "ERROR: Trimmed R2 missing or empty: $R2"; exit 1; }

echo "======================================"
echo "Sample: ${SAMPLE}"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Executable: ${NOVOPLASTY_BIN}"
echo "Seed: ${SEED_FASTA}"
echo "Start: $(date)"
echo "======================================"

# =====================================================
# 5. GENERATE SAMPLE-SPECIFIC NOVOPLASTY CONFIG
# =====================================================

cat <<EOF > "$CONFIG_FILE"
Project:
-----------------------
Project name          = ${SAMPLE}
Type                  = mito
Genome Range          = ${GENOME_RANGE}
K-mer                 = ${KMER}
Max memory            = 22
Extended log          = 0
Save assembled reads  = no
Seed Input            = ${SEED_FASTA}
Extend seed directly  = no
Reference sequence    =
Variance detection    =
Chloroplast sequence  =

Dataset 1:
-----------------------
Read Length           = ${READ_LENGTH}
Insert size           = ${INSERT_SIZE}
Platform              = illumina
Single/Paired         = PE
Combined reads        =
Forward reads         = ${R1}
Reverse reads         = ${R2}
Store Hash            =

Heteroplasmy:
-----------------------
MAF                   =
HP exclude list       =
PCR-free              =

Optional:
-----------------------
Insert size auto      = yes
Use Quality Scores    = no
Output path           = ${SAMPLE_OUT}/
EOF

# =====================================================
# 6. RUN NOVOPLASTY
# =====================================================

cd "$SAMPLE_OUT"
perl "$NOVOPLASTY_BIN" -c "$CONFIG_FILE"

# =====================================================
# 7. VERIFY OUTPUTS
# =====================================================

echo "Checking generated assembly files for ${SAMPLE}..."
ls -lh "${SAMPLE_OUT}"/*.fasta 2>/dev/null || echo "WARNING: No FASTA output generated for ${SAMPLE}. Check log_${SAMPLE}.txt."

echo "======================================"
echo "Completed: ${SAMPLE}"
echo "End: $(date)"
echo "======================================"
