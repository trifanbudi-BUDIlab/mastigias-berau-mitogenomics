#!/bin/bash
set -euo pipefail

export PATH="/data/users/fscitfbu/miniforge3/envs/popgen_env/bin:/data/users/fscitfbu/miniforge3/envs/mitogenome/bin:$PATH"
cd /data/users/fscitfbu/jellyfish_mitogenome

echo "[$(date)] 1. Sequential ANGSD genotype likelihoods (n=15)..."
angsd -bam nuclear_angsd/bam_n15.filelist \
    -ref nuclear_angsd/Mastigias_host_nuclear_ref.fa \
    -anc nuclear_angsd/Mastigias_host_nuclear_ref.fa \
    -GL 2 -doGlf 2 -doMajorMinor 1 -doMaf 1 -doCounts 1 -doDepth 1 -dumpCounts 1 \
    -SNP_pval 1e-6 -minMapQ 30 -minQ 20 -minInd 12 -setMinDepth 30 -setMaxDepth 400 \
    -nThreads 8 -out nuclear_angsd/priority3_n15/berau15_dkref

echo "[$(date)] 2. Thinning to 1 SNP per contig & running PCAngsd (n=15)..."
python3 - << 'PYEOF'
import gzip
from pathlib import Path

beagle_in = Path("nuclear_angsd/priority3_n15/berau15_dkref.beagle.gz")
beagle_out = Path("nuclear_angsd/priority3_n15/berau15_dkref_1snp_per_contig.beagle.gz")
seen = set()
kept = 0
with gzip.open(beagle_in, "rt") as fin, gzip.open(beagle_out, "wt") as fout:
    fout.write(fin.readline())
    for line in fin:
        contig = line.split("\t", 1)[0].rsplit("_", 1)[0]
        if contig not in seen:
            seen.add(contig)
            fout.write(line)
            kept += 1
print(f"Thinned to {kept:,d} unlinked SNPs (1 SNP per contig).")
PYEOF

pcangsd -b nuclear_angsd/priority3_n15/berau15_dkref_1snp_per_contig.beagle.gz \
    -o nuclear_angsd/priority3_n15/berau15_dkref_pcangsd -t 8

echo "[$(date)] 3. Low-GC subset ANGSD + PCAngsd (n=7)..."
angsd -bam nuclear_angsd/bam_lowgc7.filelist \
    -ref nuclear_angsd/Mastigias_host_nuclear_ref.fa \
    -anc nuclear_angsd/Mastigias_host_nuclear_ref.fa \
    -GL 2 -doGlf 2 -doMajorMinor 1 -doMaf 1 \
    -SNP_pval 1e-6 -minMapQ 30 -minQ 20 -minInd 6 -setMinDepth 20 -setMaxDepth 300 \
    -nThreads 8 -out nuclear_angsd/priority3_n15/berau_lowgc7_dkref

pcangsd -b nuclear_angsd/priority3_n15/berau_lowgc7_dkref.beagle.gz \
    -o nuclear_angsd/priority3_n15/berau_lowgc7_pcangsd -t 8

echo "[$(date)] 4. Pairwise nuclear FST (DKK n=8 vs DKB n=7)..."
head -n 8 nuclear_angsd/bam_n15.filelist > nuclear_angsd/bam_dkk8.filelist
tail -n 7 nuclear_angsd/bam_n15.filelist > nuclear_angsd/bam_dkb7.filelist

angsd -bam nuclear_angsd/bam_dkk8.filelist -anc nuclear_angsd/Mastigias_host_nuclear_ref.fa \
    -GL 2 -doSaf 1 -minMapQ 30 -minQ 20 -minInd 6 -nThreads 8 -out nuclear_angsd/priority3_n15/dkk8
angsd -bam nuclear_angsd/bam_dkb7.filelist -anc nuclear_angsd/Mastigias_host_nuclear_ref.fa \
    -GL 2 -doSaf 1 -minMapQ 30 -minQ 20 -minInd 5 -nThreads 8 -out nuclear_angsd/priority3_n15/dkb7

realSFS nuclear_angsd/priority3_n15/dkk8.saf.idx nuclear_angsd/priority3_n15/dkb7.saf.idx -P 8 > nuclear_angsd/priority3_n15/dkk8_dkb7.2dsfs
realSFS fst index nuclear_angsd/priority3_n15/dkk8.saf.idx nuclear_angsd/priority3_n15/dkb7.saf.idx \
    -sfs nuclear_angsd/priority3_n15/dkk8_dkb7.2dsfs -fstout nuclear_angsd/priority3_n15/dkk8_dkb7_fst
realSFS fst stats nuclear_angsd/priority3_n15/dkk8_dkb7_fst.fst.idx

echo "[$(date)] 5. 30-taxon ML phylogeny via IQ-TREE2..."
python3 - << 'PYEOF'
from pathlib import Path

seqs, cur = {}, None
for l in Path("divergence_time/beast2_strategy3/Discomedusae_31taxa_full_13PCG_2rRNA.fasta").read_text().splitlines():
    l = l.strip()
    if l.startswith(">"):
        cur = l[1:].split()[0]
        seqs[cur] = []
    elif l:
        seqs[cur].append(l)
seqs = {k: "".join(v) for k, v in seqs.items()}

with Path("recalculated_n15/Discomedusae_30taxa_n15_full.fasta").open("w") as fh:
    for k, v in seqs.items():
        if k != "KB7":
            fh.write(f">{k}\n{v}\n")
PYEOF

iqtree -s recalculated_n15/Discomedusae_30taxa_n15_full.fasta -m MFP -B 1000 -alrt 1000 -nt 8 \
    -pre recalculated_n15/Discomedusae_30taxa_n15_ml -redo

echo "[$(date)] ALL PRIORITY 3 & ML JOBS COMPLETE."
