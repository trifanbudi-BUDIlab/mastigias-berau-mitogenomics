#!/usr/bin/env python3
import glob
import os
import re

header = [
    "Sample", "Status", "Contigs", "Total_Length_bp",
    "GC_Percent", "N_Count", "Avg_Organelle_Coverage",
    "Aligned_Reads", "Assembled_Reads"
]
print("\t".join(header))

for d in sorted(x for x in os.listdir(".") if os.path.isdir(x)):
    sample = d.split("_")[-1]

    circ = sorted(glob.glob(os.path.join(d, "Circularized_assembly_*.fasta")))
    contigs_fa = sorted(glob.glob(os.path.join(d, "Contigs_*.fasta")))
    uncirc = sorted(glob.glob(os.path.join(d, "Uncircularized_assemblies_*.fasta")))

    fasta_path = None
    status = "failed"
    if circ:
        fasta_path = circ[0]
        status = "circularized"
    elif contigs_fa:
        fasta_path = contigs_fa[0]
        status = "linear_contigs"
    elif uncirc:
        fasta_path = uncirc[0]
        status = "uncircularized"

    seq = ""
    contigs = 0
    if fasta_path and os.path.exists(fasta_path):
        with open(fasta_path) as fh:
            for line in fh:
                if line.startswith(">"):
                    contigs += 1
                else:
                    seq += line.strip().upper()

    length = len(seq)
    gc = f"{(seq.count('G') + seq.count('C')) / length * 100:.2f}" if length else "0.00"
    n_count = seq.count("N")

    avg_cov = "NA"
    aligned_reads = "NA"
    assembled_reads = "NA"

    logs = sorted(glob.glob(os.path.join(d, "log_*.txt")))
    if logs:
        with open(logs[0]) as lf:
            log_text = lf.read()
        cov_m = re.search(r"Average\s+organelle\s+coverage\s*:\s*([0-9.]+)", log_text, re.IGNORECASE)
        if cov_m:
            avg_cov = cov_m.group(1)
        aln_m = re.search(r"Aligned\s+reads\s*:\s*([0-9]+)", log_text, re.IGNORECASE)
        if aln_m:
            aligned_reads = aln_m.group(1)
        asm_m = re.search(r"Assembled\s+reads\s*:\s*([0-9]+)", log_text, re.IGNORECASE)
        if asm_m:
            assembled_reads = asm_m.group(1)

    print("\t".join(map(str, [
        sample, status, contigs, length, gc, n_count, avg_cov, aligned_reads, assembled_reads
    ])))
