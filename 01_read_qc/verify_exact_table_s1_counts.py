#!/usr/bin/env python3
"""
Compute exact trimmed read-pair counts, exact total bases (bp and Gb), and full-library
GC percentages across all 16 Berau Mastigias trimmed FASTQ libraries and update
Table_S1_complete_holobiont_and_nuclear_audit.tsv without rounded placeholders.
"""

import csv
import gzip
import json
from pathlib import Path

SAMPLES = [
    "DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18",
    "KB1", "KB3", "KB5", "KB6", "KB7", "KB8", "KB13", "KB15",
]


def exact_stats_from_fastp_or_fastq(sample, trim_dir, qc_dir):
    # Check if fastp JSON report exists first for instant exact counts, else scan full R1+R2 FASTQ.gz
    for cand in [
        qc_dir / f"KSGtEC_WGS_23112026_{sample}_fastp.json",
        trim_dir / f"KSGtEC_WGS_23112026_{sample}_fastp.json",
    ]:
        if cand.is_file():
            data = json.loads(cand.read_text(encoding="utf-8"))
            af = data["summary"]["after_filtering"]
            total_reads = int(af["total_reads"])
            read_pairs = total_reads // 2
            total_bases = int(af["total_bases"])
            gc_pct = float(af["gc_content"]) * 100.0
            return read_pairs, total_bases, gc_pct, "fastp_json"

    r1 = trim_dir / f"KSGtEC_WGS_23112026_{sample}_R1.trimmed.fastq.gz"
    r2 = trim_dir / f"KSGtEC_WGS_23112026_{sample}_R2.trimmed.fastq.gz"
    pairs = 0
    total_bases = 0
    gc_bases = 0

    for fq in (r1, r2):
        with gzip.open(fq, "rt", encoding="utf-8", errors="replace") as fh:
            while True:
                hdr = fh.readline()
                if not hdr:
                    break
                seq = fh.readline().strip().upper()
                fh.readline()
                fh.readline()
                if fq == r1:
                    pairs += 1
                total_bases += len(seq)
                gc_bases += seq.count("G") + seq.count("C")

    gc_pct = (100.0 * gc_bases / total_bases) if total_bases > 0 else 0.0
    return pairs, total_bases, gc_pct, "full_fastq_scan"


def main():
    base = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    trim_dir = base / "trimmed_reads"
    qc_dir = base / "fastp_reports"
    fig_dir = base / "manuscript_figures"

    t1_path = fig_dir / "Table_S1_complete_holobiont_and_nuclear_audit.tsv"
    if not t1_path.is_file():
        raise FileNotFoundError(f"Missing {t1_path}")

    existing_rows = list(csv.DictReader(t1_path.open("r", encoding="utf-8"), delimiter="\t"))
    by_sample = {r["Sample"]: r for r in existing_rows}

    updated = []
    for s in SAMPLES:
        pairs, tot_bases, gc_pct, src = exact_stats_from_fastp_or_fastq(s, trim_dir, qc_dir)
        row = dict(by_sample[s])
        row["Trimmed_Read_Pairs"] = str(pairs)
        row["Exact_Total_Bases_bp"] = str(tot_bases)
        row["Est_Total_Bases_Gb"] = f"{tot_bases / 1e9:.4f}"
        row["Library_GC_Pct"] = f"{gc_pct:.2f}"
        updated.append(row)
        print(
            f"{s:4s} | pairs={pairs:,d} | bases={tot_bases:,d} bp ({tot_bases/1e9:.4f} Gb) "
            f"| GC={gc_pct:.2f}% [{src}]"
        )

    fieldnames = [
        "Sample", "Population", "Trimmed_Read_Pairs", "Exact_Total_Bases_bp",
        "Est_Total_Bases_Gb", "Library_GC_Pct", "Cnidaria_MT_Pct",
        "Cnidaria_Nuc_Pct", "Symbiodiniaceae_Pct", "Bacteria_Pct",
        "Nuclear_Covered_Bases", "Nuclear_Mean_Depth_X",
        "Nuclear_PC1", "Nuclear_PC2", "Nuclear_PC3"
    ]
    with t1_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(updated)

    min_p = min(int(r["Trimmed_Read_Pairs"]) for r in updated)
    max_p = max(int(r["Trimmed_Read_Pairs"]) for r in updated)
    mean_p = sum(int(r["Trimmed_Read_Pairs"]) for r in updated) / len(updated)
    min_gb = min(float(r["Est_Total_Bases_Gb"]) for r in updated)
    max_gb = max(float(r["Est_Total_Bases_Gb"]) for r in updated)
    print(f"\nVerified range across n=16: {min_p:,d} to {max_p:,d} pairs (mean {mean_p:,.0f}; {min_gb:.4f}-{max_gb:.4f} Gb)")
    print(f"Updated {t1_path} with exact counts.")


if __name__ == "__main__":
    main()
