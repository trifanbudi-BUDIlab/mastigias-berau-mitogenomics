#!/usr/bin/env python3
"""
Merge GetOrganelle, NOVOPlasty, and MitoFinder summary tables into a
three-way per-sample table and a manuscript-ready aggregate statistics table.
Normalizes short (DK4) and full (KSGtEC_WGS_23112026_DK4) sample IDs.
Compatible with Python 3.6+.
"""

import argparse
import csv
import re
import statistics
from pathlib import Path


def normalize_sample_id(raw_id):
    """Extract canonical short ID (e.g., DK4, KB15) for cross-table matching."""
    s = str(raw_id).strip()
    m = re.search(r"(DK\d+|KB\d+)$", s, re.IGNORECASE)
    return m.group(1).upper() if m else s


def load_table_by_sample(table_path):
    """Load a TSV or CSV file into a dict keyed by normalized short sample ID."""
    records = {}
    if not table_path or not table_path.is_file():
        print("Warning: Input table not found: {}".format(table_path))
        return records
    delim = "," if table_path.suffix.lower() == ".csv" else "\t"
    with table_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        for row in reader:
            sample = get_first(row, ["Sample", "sample", "Sample_ID", "ID"], default="")
            if sample:
                records[normalize_sample_id(sample)] = row
    return records


def get_first(row, keys, default="NA"):
    """Return the first non-empty value matching any candidate column name."""
    for k in keys:
        if k in row and row[k] is not None and str(row[k]).strip() != "":
            return str(row[k]).strip()
    return default


def to_int(val):
    """Safely parse an integer length or count; return None if non-numeric."""
    try:
        return int(float(str(val).replace(",", "").strip()))
    except (ValueError, TypeError):
        return None


def to_float(val):
    """Safely parse a float percentage; return None if non-numeric."""
    try:
        return float(str(val).replace("%", "").strip())
    except (ValueError, TypeError):
        return None


def classify_standard_outcome(status_str, length_val, contig_val):
    """Classify GetOrganelle and NOVOPlasty outcomes."""
    s = str(status_str).lower()
    if any(tok in s for tok in ["fail", "missing", "none", "error", "no_"]):
        return "Truncated_Failed"
    if "truncat" in s:
        return "Truncated_Failed"
    if length_val is None or length_val < 15500:
        return "Truncated_Failed"
    if "fragment" in s or (contig_val is not None and contig_val > 1):
        return "Fragmented"
    return "Complete_Single"


def classify_mitofinder_outcome(length_val, cds_val, rrna_val):
    """Classify MitoFinder by primary contig gene completeness rather than background contig count."""
    if length_val is None:
        return "Truncated_Failed"
    if length_val >= 15500 and cds_val == 15 and rrna_val == 2:
        return "Complete_Single"
    if length_val >= 15500 and cds_val is not None and cds_val >= 14 and rrna_val == 2:
        return "Near_Complete"
    return "Truncated_Failed"


def calc_delta(len_a, len_b):
    """Return len_a - len_b as string, or NA if either is missing."""
    if len_a is not None and len_b is not None:
        return str(len_a - len_b)
    return "NA"


def summarize_assembler(name, records):
    """Compute aggregate benchmarking metrics across all 16 samples for one assembler."""
    n_total = len(records)
    complete = [r for r in records if r["outcome"] == "Complete_Single"]
    fragmented = [r for r in records if r["outcome"] in ("Fragmented", "Near_Complete")]
    failed = [r for r in records if r["outcome"] == "Truncated_Failed"]

    comp_lens = [r["length"] for r in complete if r["length"] is not None]
    comp_gcs = [r["gc"] for r in complete if r["gc"] is not None]

    mean_len = "{:.1f}".format(statistics.mean(comp_lens)) if comp_lens else "NA"
    sd_len = "{:.1f}".format(statistics.stdev(comp_lens)) if len(comp_lens) > 1 else ("0.0" if comp_lens else "NA")
    min_len = str(min(comp_lens)) if comp_lens else "NA"
    max_len = str(max(comp_lens)) if comp_lens else "NA"
    mean_gc = "{:.2f}".format(statistics.mean(comp_gcs)) if comp_gcs else "NA"
    success_pct = "{:.1f}".format((len(complete) / float(n_total)) * 100.0) if n_total else "0.0"

    return {
        "Assembler": name,
        "Samples_Tested": n_total,
        "Complete_Single_n": len(complete),
        "Success_Rate_Percent": success_pct,
        "Fragmented_or_NearComplete_n": len(fragmented),
        "Truncated_or_Failed_n": len(failed),
        "Mean_Complete_Length_bp": mean_len,
        "SD_Complete_Length_bp": sd_len,
        "Min_Complete_Length_bp": min_len,
        "Max_Complete_Length_bp": max_len,
        "Mean_Complete_GC_Percent": mean_gc,
    }


def main():
    parser = argparse.ArgumentParser(description="Merge three-way mitogenome benchmark tables.")
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/manifests/DK_KB_samples.txt"),
    )
    parser.add_argument(
        "--getorganelle",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/getorganelle_results/assembly_report.tsv"),
    )
    parser.add_argument(
        "--novoplasty",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/assemblies/novoplasty/novoplasty_assembly_report.tsv"),
    )
    parser.add_argument(
        "--mitofinder",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/assemblies/mitofinder/mitofinder_benchmark_summary.tsv"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/assemblies/benchmark"),
    )
    args = parser.parse_args()

    samples = [
        line.split()[0]
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    go_data = load_table_by_sample(args.getorganelle)
    np_data = load_table_by_sample(args.novoplasty)
    mf_data = load_table_by_sample(args.mitofinder)

    per_sample_rows = []
    agg_go, agg_np, agg_mf = [], [], []

    for full_sample in samples:
        short_id = normalize_sample_id(full_sample)
        cohort = "DK" if short_id.startswith("DK") else ("KB" if short_id.startswith("KB") else "Unknown")
        g = go_data.get(short_id, {})
        n = np_data.get(short_id, {})
        m = mf_data.get(short_id, {})

        go_status = get_first(g, ["Status", "status", "Assembly_Status"])
        go_len = to_int(get_first(g, ["Total_Length_bp", "Length_bp", "Length", "length", "Total_Length"]))
        go_cnt = to_int(get_first(g, ["Contigs", "Contig_Count", "Total_Contigs", "Num_Contigs", "Paths"]))
        go_gc = to_float(get_first(g, ["GC_Percent", "GC", "gc_percent"]))

        np_status = get_first(n, ["Status", "status", "Assembly_Status"])
        np_len = to_int(get_first(n, ["Total_Length_bp", "Length_bp", "Length", "Longest_Contig_bp", "Total_Length"]))
        np_cnt = to_int(get_first(n, ["Contigs", "Contig_Count", "Total_Contigs", "Num_Contigs"]))
        np_gc = to_float(get_first(n, ["GC_Percent", "GC", "gc_percent"]))

        mf_len = to_int(get_first(m, ["Length_bp", "Length"]))
        mf_cnt = to_int(get_first(m, ["mtDNA_Contigs_GC28_36", "Total_Contigs"]))
        mf_gc = to_float(get_first(m, ["GC_Percent", "GC"]))
        mf_cds = to_int(get_first(m, ["CDS_Count"]))
        mf_rrna = to_int(get_first(m, ["rRNA_Count"]))

        go_out = classify_standard_outcome(go_status, go_len, go_cnt)
        np_out = classify_standard_outcome(np_status, np_len, np_cnt)
        mf_out = classify_mitofinder_outcome(mf_len, mf_cds, mf_rrna)

        agg_go.append({"outcome": go_out, "length": go_len, "gc": go_gc})
        agg_np.append({"outcome": np_out, "length": np_len, "gc": np_gc})
        agg_mf.append({"outcome": mf_out, "length": mf_len, "gc": mf_gc})

        per_sample_rows.append({
            "Sample": short_id,
            "Cohort": cohort,
            "GO_Outcome": go_out,
            "GO_Length_bp": go_len if go_len is not None else "NA",
            "GO_Contigs": go_cnt if go_cnt is not None else "NA",
            "GO_GC_Percent": "{:.2f}".format(go_gc) if go_gc is not None else "NA",
            "NP_Outcome": np_out,
            "NP_Length_bp": np_len if np_len is not None else "NA",
            "NP_Contigs": np_cnt if np_cnt is not None else "NA",
            "NP_GC_Percent": "{:.2f}".format(np_gc) if np_gc is not None else "NA",
            "MF_Outcome": mf_out,
            "MF_Length_bp": mf_len if mf_len is not None else "NA",
            "MF_mtDNA_Contigs": mf_cnt if mf_cnt is not None else "NA",
            "MF_GC_Percent": "{:.2f}".format(mf_gc) if mf_gc is not None else "NA",
            "MF_CDS": mf_cds if mf_cds is not None else "NA",
            "MF_rRNA": mf_rrna if mf_rrna is not None else "NA",
            "Delta_NP_vs_GO_bp": calc_delta(np_len, go_len),
            "Delta_MF_vs_GO_bp": calc_delta(mf_len, go_len),
        })

    args.out_dir.mkdir(parents=True, exist_ok=True)
    per_sample_path = args.out_dir / "three_way_benchmark_per_sample.tsv"
    summary_path = args.out_dir / "three_way_benchmark_summary_stats.tsv"

    per_sample_fields = [
        "Sample", "Cohort",
        "GO_Outcome", "GO_Length_bp", "GO_Contigs", "GO_GC_Percent",
        "NP_Outcome", "NP_Length_bp", "NP_Contigs", "NP_GC_Percent",
        "MF_Outcome", "MF_Length_bp", "MF_mtDNA_Contigs", "MF_GC_Percent",
        "MF_CDS", "MF_rRNA",
        "Delta_NP_vs_GO_bp", "Delta_MF_vs_GO_bp",
    ]
    with per_sample_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=per_sample_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(per_sample_rows)

    summary_rows = [
        summarize_assembler("GetOrganelle", agg_go),
        summarize_assembler("NOVOPlasty", agg_np),
        summarize_assembler("MitoFinder (MEGAHIT)", agg_mf),
    ]
    summary_fields = [
        "Assembler", "Samples_Tested", "Complete_Single_n", "Success_Rate_Percent",
        "Fragmented_or_NearComplete_n", "Truncated_or_Failed_n",
        "Mean_Complete_Length_bp", "SD_Complete_Length_bp",
        "Min_Complete_Length_bp", "Max_Complete_Length_bp",
        "Mean_Complete_GC_Percent",
    ]
    with summary_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=summary_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    print("Wrote per-sample table: {}".format(per_sample_path))
    print("Wrote aggregate summary: {}".format(summary_path))


if __name__ == "__main__":
    main()
