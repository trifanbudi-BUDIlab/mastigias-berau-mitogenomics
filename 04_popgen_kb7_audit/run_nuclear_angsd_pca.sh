#!/bin/bash
#SBATCH --job-name=Mastigias_nucPCA
#SBATCH --output=/data/users/fscitfbu/jellyfish_mitogenome/logs/nucPCA_%j.out
#SBATCH --error=/data/users/fscitfbu/jellyfish_mitogenome/logs/nucPCA_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -euo pipefail
source /data/users/fscitfbu/miniforge3/etc/profile.d/conda.sh
conda activate mitogenome

BASE_DIR="/data/users/fscitfbu/jellyfish_mitogenome"
TRIM_DIR="${BASE_DIR}/trimmed_reads"
NUC_DIR="${BASE_DIR}/nuclear_angsd"
mkdir -p "${NUC_DIR}/non_mt_reads" "${NUC_DIR}/bams" "${BASE_DIR}/logs" "${BASE_DIR}/manuscript_figures"

MT_REF="${NUC_DIR}/berau_16_mt_index.fa"
cp "${BASE_DIR}/genbank_submission/Mastigias_16_berau_mitogenomes.fsa" "${MT_REF}"
bwa-mem2 index "${MT_REF}"

SAMPLES=(DK4 DK6 DK8 DK11 DK14 DK15 DK16 DK18 KB1 KB3 KB5 KB6 KB7 KB8 KB13 KB15)

# 1. Extract unmapped (non-mitochondrial) read pairs per sample
for S in "${SAMPLES[@]}"; do
    R1="${TRIM_DIR}/KSGtEC_WGS_23112026_${S}_R1.trimmed.fastq.gz"
    R2="${TRIM_DIR}/KSGtEC_WGS_23112026_${S}_R2.trimmed.fastq.gz"

    bwa-mem2 mem -t 8 "${MT_REF}" "${R1}" "${R2}" 2>/dev/null \
      | samtools view -b -f 12 - \
      | samtools sort -n -@ 4 -T "${NUC_DIR}/non_mt_reads/${S}_nsort" -o "${NUC_DIR}/non_mt_reads/${S}_unmapped.bam"

    samtools fastq -@ 4 \
      -1 "${NUC_DIR}/non_mt_reads/${S}_nonmt_R1.fq.gz" \
      -2 "${NUC_DIR}/non_mt_reads/${S}_nonmt_R2.fq.gz" \
      -0 /dev/null -s /dev/null -n "${NUC_DIR}/non_mt_reads/${S}_unmapped.bam"
    rm -f "${NUC_DIR}/non_mt_reads/${S}_unmapped.bam"
done

# 2. Assemble nuclear contigs from DK15 (highest depth & low symbiont GC: 36.70%)
rm -rf "${NUC_DIR}/dk15_nuclear_asm"
if command -v megahit >/dev/null 2>&1; then
    megahit \
      -1 "${NUC_DIR}/non_mt_reads/DK15_nonmt_R1.fq.gz" \
      -2 "${NUC_DIR}/non_mt_reads/DK15_nonmt_R2.fq.gz" \
      -o "${NUC_DIR}/dk15_nuclear_asm" \
      --min-contig-len 500 -t 8
    RAW_CONTIGS="${NUC_DIR}/dk15_nuclear_asm/final.contigs.fa"
else
    spades.py --meta -t 8 -m 30 \
      -1 "${NUC_DIR}/non_mt_reads/DK15_nonmt_R1.fq.gz" \
      -2 "${NUC_DIR}/non_mt_reads/DK15_nonmt_R2.fq.gz" \
      -o "${NUC_DIR}/dk15_nuclear_asm"
    RAW_CONTIGS="${NUC_DIR}/dk15_nuclear_asm/contigs.fasta"
fi

# 3. Filter contigs >= 500 bp with host-like AT-rich GC (32% - 41% GC) to exclude Symbiodiniaceae/bacteria
export RAW_CONTIGS
python3 - << 'PYEOF'
import os
from pathlib import Path

asm = Path(os.environ["RAW_CONTIGS"])
out = Path("/data/users/fscitfbu/jellyfish_mitogenome/nuclear_angsd/Mastigias_host_nuclear_ref.fa")

seqs, cur = {}, None
for line in asm.read_text().splitlines():
    if line.startswith(">"):
        cur = line[1:].strip().split()[0]
        seqs[cur] = []
    elif cur:
        seqs[cur].append(line.strip().upper())

kept = 0
total_bp = 0
with out.open("w") as fh:
    for cid, chunks in seqs.items():
        seq = "".join(chunks)
        L = len(seq)
        if L < 500:
            continue
        gc = 100.0 * (seq.count("G") + seq.count("C")) / L
        if 32.0 <= gc <= 41.0:
            fh.write(f">{cid}\n{seq}\n")
            kept += 1
            total_bp += L

print(f"Retained {kept} host-filtered nuclear contigs ({total_bp/1e6:.2f} Mb, 32-41% GC)")
PYEOF

NUC_REF="${NUC_DIR}/Mastigias_host_nuclear_ref.fa"
bwa-mem2 index "${NUC_REF}"
samtools faidx "${NUC_REF}"

# 4. Map all 16 non-mt libraries to the host nuclear reference and measure host nuclear depth
> "${NUC_DIR}/bam.filelist"
echo -e "Sample\tNuclear_Mean_Depth_X\tNuclear_Covered_Bases" > "${BASE_DIR}/manuscript_figures/Table_S1_nuclear_depth.tsv"

for S in "${SAMPLES[@]}"; do
    BAM="${NUC_DIR}/bams/${S}_nuc.bam"
    bwa-mem2 mem -t 8 "${NUC_REF}" \
      "${NUC_DIR}/non_mt_reads/${S}_nonmt_R1.fq.gz" \
      "${NUC_DIR}/non_mt_reads/${S}_nonmt_R2.fq.gz" 2>/dev/null \
      | samtools view -b -F 4 -q 20 - \
      | samtools sort -@ 4 -T "${NUC_DIR}/bams/${S}_sort" -o "${BAM}"
    samtools index "${BAM}"
    echo "${BAM}" >> "${NUC_DIR}/bam.filelist"

    COV_STATS=$(samtools depth "${BAM}" | awk '{sum+=$3; n++} END {if(n>0) printf "%.3f\t%d", sum/n, n; else print "0.000\t0"}')
    echo -e "${S}\t${COV_STATS}" >> "${BASE_DIR}/manuscript_figures/Table_S1_nuclear_depth.tsv"
done

# 5A. Compute nuclear genotype likelihoods via ANGSD if installed
if command -v angsd >/dev/null 2>&1; then
    angsd -bam "${NUC_DIR}/bam.filelist" \
      -ref "${NUC_REF}" \
      -out "${NUC_DIR}/berau_16_nuclear" \
      -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 -trim 0 \
      -C 50 -baq 1 -minMapQ 20 -minQ 20 \
      -minInd 10 -setMinDepth 16 -setMaxDepth 300 \
      -doCounts 1 -GL 1 -doMajorMinor 1 -doMaf 1 -SNP_pval 1e-4 -doGlf 2 -P 8
fi

# 5B. Always compute direct nuclear SNP allele-frequency matrix & SVD PCA via samtools mpileup + NumPy
python3 - << 'PYEOF'
import subprocess
from pathlib import Path
import numpy as np

base = Path("/data/users/fscitfbu/jellyfish_mitogenome")
nuc_dir = base / "nuclear_angsd"
ref_fa = nuc_dir / "Mastigias_host_nuclear_ref.fa"
samples = ["DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18",
           "KB1", "KB3", "KB5", "KB6", "KB7", "KB8", "KB13", "KB15"]
bams = [str(nuc_dir / "bams" / f"{s}_nuc.bam") for s in samples]

mp = subprocess.Popen(
    ["samtools", "mpileup", "-f", str(ref_fa), "-q", "20", "-Q", "20", "-d", "100"] + bams,
    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True
)

geno_rows = []
for line in mp.stdout:
    cols = line.split("\t")
    if len(cols) < 3 + 3 * len(samples):
        continue
    ref_b = cols[2].upper()
    if ref_b not in "ACGT":
        continue
    freqs = []
    cov_ok = 0
    alt_counts = {}
    for i in range(len(samples)):
        bstr = cols[3 + i * 3 + 1].upper()
        r_cnt = bstr.count(".") + bstr.count(",")
        a_cnts = {b: bstr.count(b) for b in "ACGT" if b != ref_b}
        tot = r_cnt + sum(a_cnts.values())
        if tot >= 2:
            cov_ok += 1
            for b, c in a_cnts.items():
                if c > 0:
                    alt_counts[b] = alt_counts.get(b, 0) + c
        freqs.append((r_cnt, a_cnts, tot))
    if cov_ok < 12 or not alt_counts:
        continue
    alt_b = max(alt_counts, key=alt_counts.get)
    row = []
    for r_cnt, a_cnts, tot in freqs:
        if tot >= 2:
            row.append(a_cnts.get(alt_b, 0) / float(tot))
        else:
            row.append(np.nan)
    arr = np.array(row, dtype=float)
    valid = arr[~np.isnan(arr)]
    maf = min(valid.mean(), 1.0 - valid.mean())
    if maf >= 0.10:
        arr[np.isnan(arr)] = valid.mean()
        geno_rows.append(arr)
    if len(geno_rows) >= 25000:
        break
mp.stdout.close()
mp.wait()

M = np.vstack(geno_rows)
M_centered = M - M.mean(axis=1, keepdims=True)
std = M_centered.std(axis=1, keepdims=True)
std[std == 0] = 1.0
Z = M_centered / std
U, S_vals, Vt = np.linalg.svd(Z.T, full_matrices=False)
var_exp = (S_vals ** 2) / np.sum(S_vals ** 2) * 100.0
coords = U[:, :4] * S_vals[:4]

out_pca = base / "manuscript_figures/Table_S1_nuclear_pca.tsv"
with out_pca.open("w") as fh:
    fh.write(f"# Nuclear SNPs used: {M.shape[0]} | PC1={var_exp[0]:.2f}%, PC2={var_exp[1]:.2f}%, PC3={var_exp[2]:.2f}%\n")
    fh.write("Sample\tPopulation\tPC1\tPC2\tPC3\tPC4\n")
    for idx, s in enumerate(samples):
        pop = "DKK" if s.startswith("DK") else "DKB"
        fh.write(f"{s}\t{pop}\t{coords[idx,0]:.4f}\t{coords[idx,1]:.4f}\t{coords[idx,2]:.4f}\t{coords[idx,3]:.4f}\n")
print(f"Saved nuclear PCA ({M.shape[0]} SNPs; PC1={var_exp[0]:.2f}%, PC2={var_exp[1]:.2f}%) to {out_pca}")
PYEOF
