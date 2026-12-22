#!/usr/bin/env bash
set -euo pipefail

BASE="/data/users/fscitfbu/jellyfish_mitogenome"
IN_TSV="${BASE}/manuscript_figures_final/Table_MT_vs_Nuclear_Depth_Summary.tsv"
PY_SCRIPT="${BASE}/scripts/plot_figure_s3_depth.py"
OUT_PREFIX="${BASE}/manuscript_figures_final/Figure_S3_MT_vs_Nuclear_Depth"

if [[ ! -f "${IN_TSV}" ]]; then
    IN_TSV="$(find "${BASE}" -type f -iname "*MT_vs_Nuclear_Depth*" 2>/dev/null | head -n 1 || true)"
fi
echo "Using table: ${IN_TSV}"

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

labels, mt_depth, nuc_depth, ratio, is_dkk = [], [], [], [], []
with open(IN_TSV, "r", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        sid = std_id(row["Sample"])
        if sid == "DKB7" or not re.match(r"^DK[KB]\d+$", sid):
            continue
        labels.append(sid)
        mt_depth.append(float(row["MT_Depth_x"]))
        nuc_depth.append(float(row["Nuclear_Depth_x"]))
        ratio.append(float(row["MT_to_Nuc_Ratio"]))
        is_dkk.append(sid.startswith("DKK"))

mt_depth = np.array(mt_depth)
nuc_depth = np.array(nuc_depth)
ratio = np.array(ratio)

DKK_COLOR = "#fdbb84"  # Pastel orange (Kuku Lake)
DKB_COLOR = "#9ecae1"  # Pastel blue   (Kakaban Lake)
NUC_COLOR = "#7f8c8d"  # Neutral gray (Nuclear contigs)
bar_colors = [DKK_COLOR if flag else DKB_COLOR for flag in is_dkk]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9.2,
    "axes.linewidth": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.6, 4.6))
fig.patch.set_facecolor("white")
x = np.arange(len(labels))
w = 0.38

# Panel A: Organellar vs Nuclear Read Depth (log10 scale)
axA.bar(x - w/2, nuc_depth, width=w, color=NUC_COLOR, edgecolor="#222222", linewidth=0.65, zorder=3)
axA.bar(x + w/2, mt_depth, width=w, color=bar_colors, edgecolor="#222222", linewidth=0.65, zorder=3)
axA.axhline(2.5, color="#424242", linestyle="--", linewidth=1.0, zorder=2)
axA.set_yscale("log")
axA.set_ylim(0.8, 1600)
axA.set_ylabel("Mean Read Depth (×, log10 scale)")
axA.set_xticks(x)
axA.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.3)
axA.grid(axis="y", linestyle="--", linewidth=0.45, color="#d0d7de", zorder=0)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)
axA.text(0.0, 1.03, "A", transform=axA.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Panel B: Fold Enrichment over Nuclear Covered Contigs
axB.bar(x, ratio, width=0.68, color=bar_colors, edgecolor="#222222", linewidth=0.65, zorder=3)
axB.axhline(10.0, color="#c0392b", linestyle="--", linewidth=1.2, zorder=4)
axB.axhline(1.0, color="#222222", linestyle=":", linewidth=1.2, zorder=4)
axB.set_ylim(0, max(ratio.max() * 1.12, 78))
axB.set_ylabel("Mitogenome / Nuclear Depth Ratio (fold)")
axB.set_xticks(x)
axB.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.3)
axB.grid(axis="y", linestyle="--", linewidth=0.45, color="#d0d7de", zorder=0)
axB.spines["top"].set_visible(False)
axB.spines["right"].set_visible(False)
axB.text(0.0, 1.03, "B", transform=axB.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Shared legend centered outside below both panels
legend_handles = [
    Patch(facecolor=NUC_COLOR, edgecolor="#222222", linewidth=0.7, label="Nuclear contigs (≥2 kb)"),
    Patch(facecolor=DKK_COLOR, edgecolor="#222222", linewidth=0.7, label="Mitogenome: Kuku Lake (DKK, n = 8)"),
    Patch(facecolor=DKB_COLOR, edgecolor="#222222", linewidth=0.7, label="Mitogenome: Kakaban Lake (DKB, n = 7)"),
    Line2D([0], [0], color="#424242", linestyle="--", linewidth=1.0, label="~2.5× target background (A)"),
    Line2D([0], [0], color="#c0392b", linestyle="--", linewidth=1.2, label="10× enrichment threshold (B)"),
    Line2D([0], [0], color="#222222", linestyle=":", linewidth=1.2, label="1× NUMT baseline (B)"),
]
fig.legend(
    handles=legend_handles, loc="lower center", ncol=3, frameon=False,
    fontsize=8.4, handletextpad=0.5, columnspacing=1.6, bbox_to_anchor=(0.5, 0.005)
)

fig.subplots_adjust(left=0.07, right=0.985, top=0.91, bottom=0.22, wspace=0.21)
fig.savefig(f"{OUT_PREFIX}.pdf", bbox_inches="tight", dpi=600)
fig.savefig(f"{OUT_PREFIX}.png", bbox_inches="tight", dpi=600)
plt.close(fig)
print(f"Saved: {OUT_PREFIX}.pdf and {OUT_PREFIX}.png")
PYEOF

python3 "${PY_SCRIPT}" "${IN_TSV}" "${OUT_PREFIX}"
