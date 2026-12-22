#!/usr/bin/env python3
import glob
import os
import re

header = [
    "Sample", "Status", "Path_Files", "Contigs", "Total_Length_bp",
    "GC_Percent", "N_Count", "Avg_Base_Coverage", "Fastq_Extended_Paired_Reads"
]
print("\t".join(header))

for sample in sorted(d for d in os.listdir(".") if os.path.isdir(d)):
    fastas = sorted(glob.glob(os.path.join(sample, "*path_sequence.fasta")))
    log_path = os.path.join(sample, "get_org.log.txt")

    status = "failed"
    if fastas:
        fname = os.path.basename(fastas[0])
        if ".complete." in fname:
            status = "complete_circular"
        elif ".scaffolds." in fname:
            status = "scaffolds_incomplete"
        elif ".repeat_pattern." in fname:
            status = "repeat_pattern"
        else:
            status = "other"

    seq = ""
    contigs = 0
    if fastas:
        with open(fastas[0]) as fh:
            for line in fh:
                if line.startswith(">"):
                    contigs += 1
                else:
                    seq += line.strip().upper()

    length = len(seq)
    gc = f"{(seq.count('G') + seq.count('C')) / length * 100:.2f}" if length else "0.00"
    n_count = seq.count("N")

    avg_cov = "NA"
    ext_reads = "NA"
    if os.path.exists(log_path):
        with open(log_path) as lf:
            log_text = lf.read()
        cov_match = re.search(r"Average\s+\S+\s+base-coverage\s*=\s*([0-9.]+)", log_text)
        if cov_match:
            avg_cov = cov_match.group(1)
    fq1 = os.path.join(sample, "extended_1_paired.fq")
    if os.path.exists(fq1):
        with open(fq1) as fq:
            ext_reads = sum(1 for _ in fq) // 4

    print("\t".join(map(str, [
        sample, status, len(fastas), contigs, length, gc, n_count, avg_cov, ext_reads
    ])))
