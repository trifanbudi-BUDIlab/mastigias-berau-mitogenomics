#!/usr/bin/env bash
set -euo pipefail

BASE="/data/users/fscitfbu/jellyfish_mitogenome"
IN_TSV="${BASE}/assemblies/benchmark/Table_S1_Three_Way_Assembler_Benchmark.tsv"
PY_SCRIPT="${BASE}/scripts/plot_figure_s2_assembly_qc.py"
OUT_PREFIX="${BASE}/manuscript_figures_final/Figure_S2_Assembly_QC"

cat << 'PYEOF' > "${PY_SCRIPT}"
#!/usr/bin/env python3
import csv
import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

IN_TSV = sys.argv[1]
OUT_PREFIX = sys.argv[2]

def std_id(s):
    s = str(s).strip()
    if re.match(r"^DK\d+$", s):
        return s.replace("DK", "DKK", 1)
    if re.match(r"^KB\d+$", s):
        return s.replace("KB", "DKB", 1)
    return s

def to_float(val):
    val = str(val).replace(",", "").strip()
    if val == "" or val.upper() in {"NA", "N/A", "NONE", "-"}:
        return np.nan
    try:
        return float(val)
    except ValueError:
        return np.nan

labels, is_dkk = [], []
go_len, go_ctg, go_cov = [], [], []
np_len, np_ctg, np_cov = [], [], []
mf_len, mf_ctg, mf_cov = [], [], []

with open(IN_TSV, "r", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        sid = std_id(row["Sample"])
        if not re.match(r"^DK[KB]\d+$", sid):
            continue
        labels.append(sid)
        is_dkk.append(sid.startswith("DKK"))
        go_len.append(to_float(row["GO_Length_bp"]))
        go_ctg.append(to_float(row["GO_Contigs"]))
        go_cov.append(to_float(row["GO_Coverage_X"]))
        np_len.append(to_float(row["NP_Length_bp"]))
        np_ctg.append(to_float(row["NP_Contigs"]))
        np_cov.append(to_float(row["NP_Coverage_X"]))
        mf_len.append(to_float(row["MF_Length_bp"]))
        mf_ctg.append(to_float(row["MF_Contigs"]))
        mf_cov.append(to_float(row["MF_Coverage_X"]))

go_len, go_ctg, go_cov = np.array(go_len), np.array(go_ctg), np.array(go_cov)
np_len, np_ctg, np_cov = np.array(np_len), np.array(np_ctg), np.array(np_cov)
mf_len, mf_ctg, mf_cov = np.array(mf_len), np.array(mf_ctg), np.array(mf_cov)

GO_COL = "#1f77b4"
NP_COL = "#ff7f0e"
MF_COL = "#7f8c8d"
DKK_COL = "#fdbb84"  # Pastel orange (Kuku Lake)
DKB_COL = "#9ecae1"  # Pastel blue   (Kakaban Lake)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8.9,
    "axes.linewidth": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.5))
fig.patch.set_facecolor("white")
x = np.arange(len(labels))
w = 0.27

# Panel A: Cumulative assembled length (kb)
ax = axes[0]
ax.bar(x - w, go_len / 1000.0, width=w, color=GO_COL, edgecolor="none", zorder=3)
ax.bar(x,     np_len / 1000.0, width=w, color=NP_COL, edgecolor="none", zorder=3)
ax.bar(x + w, mf_len / 1000.0, width=w, color=MF_COL, edgecolor="none", zorder=3)
ax.axhline(16.191, color="#c0392b", linestyle="--", linewidth=1.1, zorder=4)
ax.set_ylabel("Cumulative Assembled Length (kb)")
ax.set_ylim(0, max(np.nanmax(np_len) / 1000.0, 42.0) * 1.07)
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7.6)
ax.grid(axis="y", linestyle="--", linewidth=0.4, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "A", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Panel B: Contig count (log10 scale)
ax = axes[1]
ax.bar(x - w, go_ctg, width=w, color=GO_COL, edgecolor="none", zorder=3)
ax.bar(x,     np_ctg, width=w, color=NP_COL, edgecolor="none", zorder=3)
ax.bar(x + w, mf_ctg, width=w, color=MF_COL, edgecolor="none", zorder=3)
ax.axhline(1.0, color="#27ae60", linestyle=":", linewidth=1.2, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.8, 120)
ax.set_ylabel("Recovered Contig Count (log10 scale)")
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7.6)
ax.grid(axis="y", linestyle="--", linewidth=0.4, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "B", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Panel C: Read depth vs completeness & DKB7 audit
ax = axes[2]
ax.axhline(16191, color="#555555", linestyle="--", linewidth=1.0, zorder=1)
for i, sid in enumerate(labels):
    if sid == "DKB7":
        ax.scatter([go_cov[i]], [go_len[i]], marker="X", s=95, color="#d62728",
                   edgecolor="#1a1a1a", linewidth=0.8, zorder=5)
        rescued_cov = np_cov[i] if not np.isnan(np_cov[i]) else 657.0
        ax.scatter([rescued_cov], [16191], marker="D", s=85, color="#9467bd",
                   edgecolor="#1a1a1a", linewidth=0.8, zorder=6)
    elif is_dkk[i]:
        ax.scatter([go_cov[i]], [go_len[i]], marker="o", s=68, color=DKK_COL,
                   edgecolor="#1a1a1a", linewidth=0.8, zorder=4)
    else:
        ax.scatter([go_cov[i]], [go_len[i]], marker="s", s=64, color=DKB_COL,
                   edgecolor="#1a1a1a", linewidth=0.8, zorder=4)

ax.set_xlabel("Mean Mitochondrial Read Depth (×)")
ax.set_ylabel("Assembled Contig Length (bp)")
ax.set_ylim(15020, 16300)
ax.grid(True, linestyle="--", linewidth=0.4, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "C", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# External legends below the figure (zero overlap)
leg_ab = [
    Patch(facecolor=GO_COL, label="GetOrganelle v1.7.7.1 (A, B)"),
    Patch(facecolor=NP_COL, label="NOVOPlasty v4.3.5 (A, B)"),
    Patch(facecolor=MF_COL, label="MitoFinder v1.4.1 (A, B)"),
    Line2D([0], [0], color="#c0392b", linestyle="--", lw=1.1, label="Canonical ~16.19 kb (A, C)"),
    Line2D([0], [0], color="#27ae60", linestyle=":", lw=1.2, label="1 contig baseline (B)"),
]
leg_c = [
    Line2D([0], [0], marker="o", color="none", markerfacecolor=DKK_COL, markeredgecolor="#1a1a1a",
           markeredgewidth=0.8, markersize=7.8, label="DKK complete, GO (C)"),
    Line2D([0], [0], marker="s", color="none", markerfacecolor=DKB_COL, markeredgecolor="#1a1a1a",
           markeredgewidth=0.8, markersize=7.5, label="DKB complete, GO (C)"),
    Line2D([0], [0], marker="X", color="none", markerfacecolor="#d62728", markeredgecolor="#1a1a1a",
           markeredgewidth=0.8, markersize=8.5, label="DKB7 GO 5'-truncated: 15,111 bp (C)"),
    Line2D([0], [0], marker="D", color="none", markerfacecolor="#9467bd", markeredgecolor="#1a1a1a",
           markeredgewidth=0.8, markersize=7.8, label="DKB7 NOVOPlasty rescue: 16,191 bp (C)"),
]
fig.legend(handles=leg_ab, loc="lower center", ncol=5, frameon=False,
           fontsize=8.0, columnspacing=1.4, bbox_to_anchor=(0.5, 0.065))
fig.legend(handles=leg_c, loc="lower center", ncol=4, frameon=False,
           fontsize=8.0, columnspacing=1.5, bbox_to_anchor=(0.5, 0.008))

fig.subplots_adjust(left=0.055, right=0.985, top=0.90, bottom=0.25, wspace=0.26)
fig.savefig(f"{OUT_PREFIX}.pdf", bbox_inches="tight", dpi=600)
fig.savefig(f"{OUT_PREFIX}.png", bbox_inches="tight", dpi=600)
plt.close(fig)
print(f"Saved: {OUT_PREFIX}.pdf and {OUT_PREFIX}.png")
PYEOF

python3 "${PY_SCRIPT}" "${IN_TSV}" "${OUT_PREFIX}"
