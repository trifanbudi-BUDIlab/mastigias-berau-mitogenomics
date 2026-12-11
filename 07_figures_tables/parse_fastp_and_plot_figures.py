#!/usr/bin/env python3
"""
1. Parse all 16 KSGtEC_WGS_23112026_*_fastp.json files into Supplementary
   Table S1 (TSV, Excel, and Markdown-ready rows for Google Docs).
2. Render 300 DPI publication graphics (PDF and PNG) for:
   - Figure 1: Three-way de novo mitogenome assembler benchmark (length,
     contig count, and depth across GetOrganelle, NOVOPlasty, and MitoFinder).
   - Figure 2A: Linear mitochondrial genome map of Berau Mastigias sp.
Compatible with Python 3.6+ standard library + matplotlib.
"""

import csv
import json
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle

SAMPLE_ORDER = [
    "DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18",
    "KB1", "KB3", "KB5", "KB6", "KB7", "KB8", "KB13", "KB15",
]


def parse_fastp_reports(base_dir, out_dir):
    json_files = sorted(base_dir.rglob("KSGtEC_WGS_23112026_*_fastp.json"))
    if not json_files:
        json_files = sorted(Path(".").rglob("KSGtEC_WGS_23112026_*_fastp.json"))

    by_sample = {}
    for jf in json_files:
        m = re.search(r"KSGtEC_WGS_23112026_([A-Za-z0-9]+)_fastp\.json$", jf.name)
        if not m:
            continue
        sample = m.group(1)
        data = json.loads(jf.read_text(encoding="utf-8"))
        bef = data.get("summary", {}).get("before_filtering", {})
        aft = data.get("summary", {}).get("after_filtering", {})
        dup_rate = data.get("duplication", {}).get("rate", 0.0)
        ins_peak = data.get("insert_size", {}).get("peak", "NA")

        raw_reads = int(bef.get("total_reads", 0))
        clean_reads = int(aft.get("total_reads", 0))
        clean_bases = int(aft.get("total_bases", 0))
        ret_pct = (100.0 * clean_reads / float(raw_reads)) if raw_reads > 0 else 0.0
        clean_gb = clean_bases / 1e9
        q20_pct = 100.0 * float(aft.get("q20_rate", 0.0))
        q30_pct = 100.0 * float(aft.get("q30_rate", 0.0))
        gc_pct = 100.0 * float(aft.get("gc_content", 0.0))
        dup_pct = 100.0 * float(dup_rate)

        by_sample[sample] = {
            "Sample": sample,
            "Locality": "Kuku Lake" if sample.startswith("DK") else "Kakaban Lake",
            "Raw_Reads_Total": "{:,}".format(raw_reads),
            "Clean_Reads_Total": "{:,}".format(clean_reads),
            "Retained_Reads_Pct": "{:.2f}%".format(ret_pct),
            "Clean_Bases_Gb": "{:.2f}".format(clean_gb),
            "Clean_Q20_Pct": "{:.2f}%".format(q20_pct),
            "Clean_Q30_Pct": "{:.2f}%".format(q30_pct),
            "GC_Content_Pct": "{:.2f}%".format(gc_pct),
            "Duplication_Rate_Pct": "{:.2f}%".format(dup_pct),
            "Insert_Peak_bp": str(ins_peak),
            "_num": (raw_reads, clean_reads, ret_pct, clean_gb, q20_pct, q30_pct, gc_pct, dup_pct),
        }

    ordered_rows = [by_sample[s] for s in SAMPLE_ORDER if s in by_sample]
    if not ordered_rows:
        print("Warning: No KSGtEC_WGS_23112026_*_fastp.json files found under {}.".format(base_dir))
        return

    # Compute Mean +/- SD summary row
    n = float(len(ordered_rows))
    cols = list(zip(*(r["_num"] for r in ordered_rows)))
    means = [sum(c) / n for c in cols]
    sds = [math.sqrt(sum((x - m) ** 2 for x in c) / max(1.0, n - 1.0)) for c, m in zip(cols, means)]

    summary_row = {
        "Sample": "Mean ± SD (n = {})".format(len(ordered_rows)),
        "Locality": "All Berau",
        "Raw_Reads_Total": "{:,.0f} ± {:,.0f}".format(means[0], sds[0]),
        "Clean_Reads_Total": "{:,.0f} ± {:,.0f}".format(means[1], sds[1]),
        "Retained_Reads_Pct": "{:.2f} ± {:.2f}%".format(means[2], sds[2]),
        "Clean_Bases_Gb": "{:.2f} ± {:.2f}".format(means[3], sds[3]),
        "Clean_Q20_Pct": "{:.2f} ± {:.2f}%".format(means[4], sds[4]),
        "Clean_Q30_Pct": "{:.2f} ± {:.2f}%".format(means[5], sds[5]),
        "GC_Content_Pct": "{:.2f} ± {:.2f}%".format(means[6], sds[6]),
        "Duplication_Rate_Pct": "{:.2f} ± {:.2f}%".format(means[7], sds[7]),
        "Insert_Peak_bp": "—",
    }

    export_rows = []
    for r in ordered_rows:
        clean_r = {k: v for k, v in r.items() if k != "_num"}
        export_rows.append(clean_r)
    export_rows.append(summary_row)

    tsv_path = out_dir / "Table_S1_Sequencing_Read_Quality_fastp.tsv"
    fieldnames = list(export_rows[0].keys())
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(export_rows)

    print("Wrote Table S1 TSV: {}".format(tsv_path))
    print("\n=== TABLE S1 MARKDOWN FOR GOOGLE DOCS ===")
    print("| Sample | Locality | Raw Reads | Clean Reads | Retained (%) | Clean Bases (Gb) | Clean Q20 (%) | Clean Q30 (%) | GC (%) | Duplication (%) |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for r in export_rows:
        print("| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |".format(
            r["Sample"], r["Locality"], r["Raw_Reads_Total"], r["Clean_Reads_Total"],
            r["Retained_Reads_Pct"], r["Clean_Bases_Gb"], r["Clean_Q20_Pct"],
            r["Clean_Q30_Pct"], r["GC_Content_Pct"], r["Duplication_Rate_Pct"]
        ))


def plot_figure_1(out_dir):
    samples = ["DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18",
               "KB1", "KB3", "KB5", "KB6", "KB7", "KB8", "KB13", "KB15"]
    go_len = [16192, 16193, 16193, 16192, 16192, 16193, 16192, 16192,
              16191, 16191, 16191, 16191, 15111, 16191, 16191, 16191]
    np_len = [17006, 19924, 22032, 17265, 21132, 17015, 41020, 17532,
              35305, 22001, 347, 17015, 17013, 17276, 17015, 17015]
    mf_len = [16264, 16265, 15317, 16264, 16833, 18720, 16689, 10529,
              16653, 16263, 16756, 11849, 15646, 16606, 18084, 16229]

    go_ctg = [1]*16
    np_ctg = [1, 1, 1, 2, 10, 1, 6, 3, 7, 2, 1, 1, 1, 2, 1, 1]
    mf_ctg = [1, 1, 3, 1, 29, 77, 3, 54, 1, 1, 11, 23, 37, 17, 41, 37]

    go_cov = [66.6, 145.5, 526.1, 123.4, 509.5, 518.2, 513.8, 526.5,
              37.4, 61.4, 431.1, 552.0, 539.4, 518.0, 508.4, 518.1]

    x = list(range(len(samples)))
    w = 0.27

    fig, axes = plt.subplots(3, 1, figsize=(11.5, 10.5), sharex=True)

    # Panel A: Assembled length
    ax = axes[0]
    ax.bar([i - w for i in x], [v / 1000.0 for v in go_len], width=w, color="#0072B2", label="GetOrganelle v1.7.7.1")
    ax.bar(x, [v / 1000.0 for v in np_len], width=w, color="#E69F00", label="NOVOPlasty v4.3.5")
    ax.bar([i + w for i in x], [v / 1000.0 for v in mf_len], width=w, color="#009E73", label="MitoFinder v1.4.1 (MEGAHIT)")
    ax.axhline(16.191, color="#D55E00", linestyle="--", linewidth=1.1, label="Canonical linear mitogenome (~16.19 kb)")
    ax.set_ylabel("Cumulative Length (kb)", fontweight="bold")
    ax.set_title("A. Cumulative Assembled Mitochondrial Contig Length", loc="left", fontweight="bold", fontsize=10)
    ax.legend(ncol=2, frameon=False, fontsize=8.5, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel B: Contig count (log10 scale)
    ax = axes[1]
    ax.bar([i - w for i in x], go_ctg, width=w, color="#0072B2")
    ax.bar(x, np_ctg, width=w, color="#E69F00")
    ax.bar([i + w for i in x], mf_ctg, width=w, color="#009E73")
    ax.set_yscale("log")
    ax.set_ylim(0.8, 120)
    ax.set_yticks([1, 2, 5, 10, 20, 50, 100])
    ax.set_yticklabels(["1", "2", "5", "10", "20", "50", "100"])
    ax.set_ylabel("Contig Count (log10)", fontweight="bold")
    ax.set_title("B. Mitochondrial Contig Fragmentation Across Assemblers", loc="left", fontweight="bold", fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel C: Mitochondrial base coverage depth (X)
    ax = axes[2]
    colors_c = ["#D55E00" if s == "KB7" else "#0072B2" for s in samples]
    bars = ax.bar(x, go_cov, width=0.55, color=colors_c)
    ax.axhline(sum(go_cov) / len(go_cov), color="#444444", linestyle=":", linewidth=1.1, label="Mean depth = 381.0X")
    ax.annotate("KB7 (NOVOPlasty rescue: 657X)", xy=(12, 539.4), xytext=(8.6, 585),
                arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.0),
                fontsize=8.5, fontweight="bold", color="#D55E00")
    ax.set_ylabel("Mitochondrial Depth (X)", fontweight="bold")
    ax.set_ylim(0, 660)
    ax.set_xticks(x)
    ax.set_xticklabels(samples, rotation=0, fontweight="bold", fontsize=9)
    ax.set_xlabel("Berau Archipelago Specimen ID (DK4–DK18: Kuku Lake; KB1–KB15: Kakaban Lake)", fontweight="bold")
    ax.set_title("C. Mean Mitochondrial Sequencing Depth Under ~2.5X Nuclear WGS", loc="left", fontweight="bold", fontsize=10)
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_dir / "Figure_1_Assembler_Benchmark.pdf", dpi=300)
    fig.savefig(out_dir / "Figure_1_Assembler_Benchmark.png", dpi=300)
    print("Saved Figure 1 (PDF/PNG) to {}".format(out_dir))


def plot_figure_2a(out_dir):
    # Canonical 16,192 bp linear mitogenome features (name, start, end, strand, color, category)
    features = [
        ("orf314", 1, 455, "-", "#8C6BB1"),
        ("dpo", 456, 926, "-", "#8C6BB1"),
        ("rrnL", 1285, 2926, "-", "#D95F02"),
        ("COX1", 3067, 4645, "-", "#1B9E77"),
        ("COX2", 4714, 5460, "+", "#1B9E77"),
        ("trnW", 5466, 5535, "+", "#E7298A"),
        ("ATP8", 5541, 5744, "+", "#66A61E"),
        ("ATP6", 5746, 6447, "+", "#66A61E"),
        ("COX3", 6447, 7232, "+", "#1B9E77"),
        ("trnM", 7238, 7308, "+", "#E7298A"),
        ("ND2", 7386, 8630, "+", "#0072B2"),
        ("ND5", 8630, 10447, "+", "#0072B2"),
        ("trnL1", 10558, 10612, "-", "#E7298A"),
        ("rrnS", 10613, 11383, "+", "#D95F02"),
        ("ND6", 11384, 11956, "+", "#0072B2"),
        ("ND3", 11910, 12269, "+", "#0072B2"),
        ("ND4L", 12260, 12562, "+", "#0072B2"),
        ("ND1", 12562, 13530, "+", "#0072B2"),
        ("ND4", 13532, 14971, "+", "#0072B2"),
        ("CYTB", 14971, 16107, "+", "#E6AB02"),
    ]

    fig, ax = plt.subplots(figsize=(13.0, 4.2))
    total_len = 16192
    ax.plot([0, total_len], [0, 0], color="#222222", linewidth=2.2, zorder=2)

    # Terminal Inverted Repeats (TIRs)
    ax.add_patch(Rectangle((0, -0.18), 96, 0.36, facecolor="#333333", edgecolor="none", zorder=4))
    ax.add_patch(Rectangle((total_len - 96, -0.18), 96, 0.36, facecolor="#333333", edgecolor="none", zorder=4))
    ax.text(48, 0.32, "5' TIR", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.text(total_len - 48, 0.32, "3' TIR", ha="center", va="bottom", fontsize=7.5, fontweight="bold")

    plus_idx = 0
    minus_idx = 0
    for name, s, e, strand, col in features:
        length = e - s + 1
        head_l = min(140.0, length * 0.35)
        if strand == "+":
            y_base = 0.42
            arrow = FancyArrow(s, y_base, length, 0, width=0.28, head_width=0.38,
                               head_length=head_l, length_includes_head=True,
                               facecolor=col, edgecolor="#111111", linewidth=0.6, zorder=3)
            ax.add_patch(arrow)
            y_lbl = 0.72 + (plus_idx % 2) * 0.24
            ax.text(0.5 * (s + e), y_lbl, name, ha="center", va="bottom", fontsize=7.8,
                    fontstyle="italic" if not name.startswith(("ATP", "COX", "ND", "CYTB")) else "normal",
                    fontweight="bold", color="#111111")
            plus_idx += 1
        else:
            y_base = -0.42
            arrow = FancyArrow(e, y_base, -length, 0, width=0.28, head_width=0.38,
                               head_length=head_l, length_includes_head=True,
                               facecolor=col, edgecolor="#111111", linewidth=0.6, zorder=3)
            ax.add_patch(arrow)
            y_lbl = -0.74 - (minus_idx % 2) * 0.24
            ax.text(0.5 * (s + e), y_lbl, name, ha="center", va="top", fontsize=7.8,
                    fontstyle="italic" if not name.startswith(("ATP", "COX", "ND", "CYTB")) else "normal",
                    fontweight="bold", color="#111111")
            minus_idx += 1

    # Legend items
    legend_handles = [
        Rectangle((0, 0), 1, 1, facecolor="#0072B2", label="Complex I (NADH dehydrogenase)"),
        Rectangle((0, 0), 1, 1, facecolor="#E6AB02", label="Complex III (CYTB)"),
        Rectangle((0, 0), 1, 1, facecolor="#1B9E77", label="Complex IV (COX1–COX3)"),
        Rectangle((0, 0), 1, 1, facecolor="#66A61E", label="Complex V (ATP6, ATP8)"),
        Rectangle((0, 0), 1, 1, facecolor="#D95F02", label="Ribosomal RNAs (rrnL, rrnS)"),
        Rectangle((0, 0), 1, 1, facecolor="#E7298A", label="Transfer RNAs (trnW, trnM, trnL1)"),
        Rectangle((0, 0), 1, 1, facecolor="#8C6BB1", label="Terminal ORFs (orf314, dpo)"),
    ]
    ax.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.28),
              ncol=4, frameon=False, fontsize=8.0)

    ax.set_xlim(-300, total_len + 300)
    ax.set_ylim(-1.35, 1.35)
    ax.set_xticks(range(0, 18000, 2000))
    ax.set_xticklabels(["{:,} bp".format(t) for t in range(0, 18000, 2000)], fontsize=8.5)
    ax.set_yticks([-0.42, 0.42])
    ax.set_yticklabels(["Minus strand (−)", "Plus strand (+)"], fontweight="bold", fontsize=8.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.set_title("Linear Mitochondrial Genome Organization of Berau Archipelago Mastigias sp. (16,191–16,193 bp; Genetic Code 4)",
                 loc="left", fontweight="bold", fontsize=10.5, pad=10)

    plt.tight_layout()
    fig.savefig(out_dir / "Figure_2A_Linear_Mitogenome_Map.pdf", dpi=300)
    fig.savefig(out_dir / "Figure_2A_Linear_Mitogenome_Map.png", dpi=300)
    print("Saved Figure 2A (PDF/PNG) to {}".format(out_dir))


def main():
    base_dir = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    out_dir = base_dir / "manuscript_figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    parse_fastp_reports(base_dir, out_dir)
    plot_figure_1(out_dir)
    plot_figure_2a(out_dir)


if __name__ == "__main__":
    main()
