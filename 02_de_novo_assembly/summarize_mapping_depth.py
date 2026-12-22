#!/usr/bin/env python3
"""
Summarize bwa-mem2 / samtools per-base depth across the full linear mitogenome,
5' TIR, internal single-copy core, and 3' TIR for all 16 curated Mastigias assemblies.
Compatible with Python 3.6+.
"""

import argparse
import csv
import math
import re
import shutil
import statistics
import subprocess
from pathlib import Path


def normalize_sample_id(raw_id):
    m = re.search(r"(DK\d+|KB\d+)$", str(raw_id).strip(), re.IGNORECASE)
    return m.group(1).upper() if m else str(raw_id).strip()


def detect_tir_boundaries(fasta_path, genome_len, fallback_bp=400):
    """
    Identify 5' and 3' TIR coordinates (1-based inclusive) via minus-strand self-blastn.
    Returns (tir5_start, tir5_end, tir3_start, tir3_end, tir_len, method).
    """
    if shutil.which("blastn") is not None and fasta_path.is_file():
        cmd = [
            "blastn",
            "-task", "blastn",
            "-strand", "minus",
            "-query", str(fasta_path),
            "-subject", str(fasta_path),
            "-outfmt", "6 qstart qend sstart send pident length",
        ]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        candidates = []
        for line in res.stdout.splitlines():
            parts = line.strip().split("\t")
            if len(parts) != 6:
                continue
            qstart, qend = int(parts[0]), int(parts[1])
            sstart, send = int(parts[2]), int(parts[3])
            pident, aln_len = float(parts[4]), int(parts[5])
            # Minus-strand TIR: query near 5' end (1..tir_len), subject near 3' end (L..L-tir_len+1)
            if qstart <= 25 and sstart >= genome_len - 25 and aln_len >= 100 and pident >= 95.0:
                candidates.append((aln_len, qstart, qend, send, sstart))
        if candidates:
            candidates.sort(key=lambda x: x[0], reverse=True)
            aln_len, t5_s, t5_e, t3_s, t3_e = candidates[0]
            return t5_s, t5_e, t3_s, t3_e, aln_len, "BLAST_TIR"

    fb = min(fallback_bp, genome_len // 4)
    return 1, fb, genome_len - fb + 1, genome_len, fb, "Fallback_{}bp".format(fb)


def parse_flagstat(flagstat_path):
    """Extract total QC-passed reads, mapped reads, and properly paired reads."""
    total_reads = 0
    mapped_reads = 0
    properly_paired = 0
    if not flagstat_path.is_file():
        return total_reads, mapped_reads, properly_paired
    for line in flagstat_path.read_text(encoding="utf-8").splitlines():
        if "in total (QC-passed reads" in line:
            total_reads = int(line.split()[0])
        elif "mapped (" in line and "primary mapped" not in line and "mate mapped" not in line:
            mapped_reads = int(line.split()[0])
        elif "properly paired (" in line:
            properly_paired = int(line.split()[0])
    return total_reads, mapped_reads, properly_paired


def parse_depth_file(depth_path):
    """Return list of (1-based pos, depth) tuples."""
    positions = []
    with depth_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                positions.append((int(parts[1]), int(parts[2])))
    return positions


def calc_interval_stats(depths):
    """Compute mean, SD, median, min, and max for a list of integer depth values."""
    if not depths:
        return 0.0, 0.0, 0.0, 0, 0
    mean_d = statistics.mean(depths)
    sd_d = statistics.stdev(depths) if len(depths) > 1 else 0.0
    med_d = statistics.median(depths)
    return mean_d, sd_d, med_d, min(depths), max(depths)


def main():
    parser = argparse.ArgumentParser(description="Summarize per-base read depth across genome and TIRs.")
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/manifests/DK_KB_samples.txt"),
    )
    parser.add_argument(
        "--mapping-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/mapping_qc"),
    )
    args = parser.parse_args()

    samples = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    per_sample_rows = []
    for sample in samples:
        cohort = "DK" if sample.startswith("DK") else ("KB" if sample.startswith("KB") else "Unknown")
        ref_fa = args.mapping_dir / "ref" / "{}.fasta".format(sample)
        depth_tsv = args.mapping_dir / "depth" / "{}.depth.tsv".format(sample)
        flagstat_txt = args.mapping_dir / "stats" / "{}.flagstat.txt".format(sample)

        if not depth_tsv.is_file():
            per_sample_rows.append({"Sample": sample, "Cohort": cohort, "Status": "Missing_Depth_File"})
            continue

        pos_depths = parse_depth_file(depth_tsv)
        genome_len = len(pos_depths)
        all_depths = [d for _, d in pos_depths]

        total_reads, mapped_reads, prop_paired = parse_flagstat(flagstat_txt)
        pct_mt = (mapped_reads / float(total_reads) * 100.0) if total_reads > 0 else 0.0

        t5_s, t5_e, t3_s, t3_e, tir_len, tir_method = detect_tir_boundaries(ref_fa, genome_len)

        tir5_depths = [d for p, d in pos_depths if t5_s <= p <= t5_e]
        tir3_depths = [d for p, d in pos_depths if t3_s <= p <= t3_e]
        core_depths = [d for p, d in pos_depths if t5_e < p < t3_s]

        g_mean, g_sd, g_med, g_min, g_max = calc_interval_stats(all_depths)
        t5_mean, _, _, _, _ = calc_interval_stats(tir5_depths)
        t3_mean, _, _, _, _ = calc_interval_stats(tir3_depths)
        c_mean, c_sd, _, _, _ = calc_interval_stats(core_depths)

        cov_1x = sum(1 for d in all_depths if d >= 1) / float(genome_len) * 100.0 if genome_len else 0.0
        cov_10x = sum(1 for d in all_depths if d >= 10) / float(genome_len) * 100.0 if genome_len else 0.0

        combined_tir_mean = (t5_mean + t3_mean) / 2.0
        tir_to_core_ratio = (combined_tir_mean / c_mean) if c_mean > 0 else 0.0

        per_sample_rows.append({
            "Sample": sample,
            "Cohort": cohort,
            "Status": "OK",
            "Genome_Length_bp": genome_len,
            "Total_Trimmed_Reads": total_reads,
            "Mapped_mtDNA_Reads": mapped_reads,
            "Properly_Paired_Reads": prop_paired,
            "mtDNA_Read_Fraction_Percent": "{:.4f}".format(pct_mt),
            "Genome_Mean_Depth": "{:.1f}".format(g_mean),
            "Genome_SD_Depth": "{:.1f}".format(g_sd),
            "Genome_Median_Depth": "{:.1f}".format(g_med),
            "Genome_Min_Depth": g_min,
            "Genome_Max_Depth": g_max,
            "Bases_Ge_1x_Percent": "{:.2f}".format(cov_1x),
            "Bases_Ge_10x_Percent": "{:.2f}".format(cov_10x),
            "TIR_Detection": tir_method,
            "TIR_Length_bp": tir_len,
            "TIR5_Coords": "{}-{}".format(t5_s, t5_e),
            "TIR5_Mean_Depth": "{:.1f}".format(t5_mean),
            "Core_Coords": "{}-{}".format(t5_e + 1, t3_s - 1),
            "Core_Mean_Depth": "{:.1f}".format(c_mean),
            "Core_SD_Depth": "{:.1f}".format(c_sd),
            "TIR3_Coords": "{}-{}".format(t3_s, t3_e),
            "TIR3_Mean_Depth": "{:.1f}".format(t3_mean),
            "TIR_to_Core_Depth_Ratio": "{:.2f}".format(tir_to_core_ratio),
        })

    out_sample = args.mapping_dir / "mapping_depth_summary.tsv"
    fieldnames = [
        "Sample", "Cohort", "Status", "Genome_Length_bp",
        "Total_Trimmed_Reads", "Mapped_mtDNA_Reads", "Properly_Paired_Reads",
        "mtDNA_Read_Fraction_Percent", "Genome_Mean_Depth", "Genome_SD_Depth",
        "Genome_Median_Depth", "Genome_Min_Depth", "Genome_Max_Depth",
        "Bases_Ge_1x_Percent", "Bases_Ge_10x_Percent",
        "TIR_Detection", "TIR_Length_bp",
        "TIR5_Coords", "TIR5_Mean_Depth",
        "Core_Coords", "Core_Mean_Depth", "Core_SD_Depth",
        "TIR3_Coords", "TIR3_Mean_Depth", "TIR_to_Core_Depth_Ratio",
    ]
    with out_sample.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", restval="NA")
        writer.writeheader()
        writer.writerows(per_sample_rows)

    # Cohort-level summary table
    cohort_rows = []
    for label, subset in [
        ("Kuku_Lake_DK", [r for r in per_sample_rows if r.get("Cohort") == "DK" and r.get("Status") == "OK"]),
        ("Kakaban_Lake_KB", [r for r in per_sample_rows if r.get("Cohort") == "KB" and r.get("Status") == "OK"]),
        ("All_Samples", [r for r in per_sample_rows if r.get("Status") == "OK"]),
    ]:
        if not subset:
            continue
        g_means = [float(r["Genome_Mean_Depth"]) for r in subset]
        c_means = [float(r["Core_Mean_Depth"]) for r in subset]
        t_ratios = [float(r["TIR_to_Core_Depth_Ratio"]) for r in subset]
        mt_pcts = [float(r["mtDNA_Read_Fraction_Percent"]) for r in subset]
        cohort_rows.append({
            "Cohort": label,
            "Samples_n": len(subset),
            "Mean_mtDNA_Read_Fraction_Percent": "{:.4f}".format(statistics.mean(mt_pcts)),
            "Mean_Genome_Depth": "{:.1f}".format(statistics.mean(g_means)),
            "SD_Genome_Depth": "{:.1f}".format(statistics.stdev(g_means)) if len(g_means) > 1 else "0.0",
            "Min_Genome_Depth": "{:.1f}".format(min(g_means)),
            "Max_Genome_Depth": "{:.1f}".format(max(g_means)),
            "Mean_Core_Depth": "{:.1f}".format(statistics.mean(c_means)),
            "Mean_TIR_to_Core_Ratio": "{:.2f}".format(statistics.mean(t_ratios)),
        })

    out_cohort = args.mapping_dir / "cohort_depth_summary.tsv"
    cohort_fields = [
        "Cohort", "Samples_n", "Mean_mtDNA_Read_Fraction_Percent",
        "Mean_Genome_Depth", "SD_Genome_Depth", "Min_Genome_Depth", "Max_Genome_Depth",
        "Mean_Core_Depth", "Mean_TIR_to_Core_Ratio",
    ]
    with out_cohort.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cohort_fields, delimiter="\t", restval="NA")
        writer.writeheader()
        writer.writerows(cohort_rows)

    print("Wrote per-sample depth summary: {}".format(out_sample))
    print("Wrote cohort depth summary: {}".format(out_cohort))


if __name__ == "__main__":
    main()
