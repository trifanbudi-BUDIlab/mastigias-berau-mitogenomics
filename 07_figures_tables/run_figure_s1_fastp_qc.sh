#!/usr/bin/env bash
set -euo pipefail

BASE="/data/users/fscitfbu/jellyfish_mitogenome"
IN_TSV="${BASE}/manuscript_figures/Table_S1_Sequencing_Read_Quality_fastp.tsv"
PY_SCRIPT="${BASE}/scripts/plot_figure_s1_fastp_qc.py"
OUT_PREFIX="${BASE}/manuscript_figures_final/Figure_S1_fastp_QC"

mkdir -p "${BASE}/scripts" "${BASE}/manuscript_figures_final"

cat << 'PYEOF' > "${PY_SCRIPT}"
#!/usr/bin/env python3
import sys
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

IN_TSV = sys.argv[1]
OUT_PREFIX = sys.argv[2]

def to_float(series):
    return pd.to_numeric(
        series.astype(str).str.replace(",", "", regex=False).str.replace("%", "", regex=False).str.strip(),
        errors="coerce"
    )

def std_id(s):
    s = str(s).strip()
    if re.match(r"^DK\d+$", s):
        return s.replace("DK", "DKK", 1)
    if re.match(r"^KB\d+$", s):
        return s.replace("KB", "DKB", 1)
    return s

df = pd.read_csv(IN_TSV, sep="\t")
df["Sample_ID"] = df["Sample"].apply(std_id)
df["Raw_M"] = to_float(df["Raw_Reads_Total"]) / 1e6
df["Clean_M"] = to_float(df["Clean_Reads_Total"]) / 1e6
df["Q20"] = to_float(df["Clean_Q20_Pct"])
df["Q30"] = to_float(df["Clean_Q30_Pct"])
df["GC"] = to_float(df["GC_Content_Pct"])
df["Dup"] = to_float(df["Duplication_Rate_Pct"])
df["Is_DKK"] = df["Sample_ID"].str.startswith("DKK")

DKK_COLOR = "#fdbb84"  # Pastel orange (Kuku Lake)
DKB_COLOR = "#9ecae1"  # Pastel blue   (Kakaban Lake)
bar_colors = [DKK_COLOR if flag else DKB_COLOR for flag in df["Is_DKK"]]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9.0,
    "axes.linewidth": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2))
fig.patch.set_facecolor("white")
x = np.arange(len(df))
labels = df["Sample_ID"].tolist()

# Panel A: Raw vs Clean reads (millions)
ax = axes[0, 0]
w = 0.38
ax.bar(x - w/2, df["Raw_M"], width=w, color="#cfd8dc", edgecolor="#37474f", linewidth=0.6, zorder=3)
ax.bar(x + w/2, df["Clean_M"], width=w, color=bar_colors, edgecolor="#222222", linewidth=0.6, zorder=3)
ax.set_ylabel("Reads (millions)")
ax.set_ylim(0, df["Raw_M"].max() * 1.15)
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.0)
ax.grid(axis="y", linestyle="--", linewidth=0.45, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "A", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Panel B: Q20 and Q30 base call accuracy
ax = axes[0, 1]
ax.bar(x - w/2, df["Q20"], width=w, color=bar_colors, edgecolor="#222222", linewidth=0.6, alpha=0.55, zorder=3)
ax.bar(x + w/2, df["Q30"], width=w, color=bar_colors, edgecolor="#222222", linewidth=0.6, zorder=3)
ax.axhline(95.0, color="#b2182b", linestyle="--", linewidth=1.0, zorder=4)
ax.set_ylabel("Base Quality (%)")
ax.set_ylim(92.0, 100.0)
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.0)
ax.grid(axis="y", linestyle="--", linewidth=0.45, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "B", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Panel C: Duplication rate
ax = axes[1, 0]
ax.bar(x, df["Dup"], width=0.68, color=bar_colors, edgecolor="#222222", linewidth=0.6, zorder=3)
ax.set_ylabel("Duplication Rate (%)")
ax.set_ylim(0, max(df["Dup"].max() * 1.25, 0.8))
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.0)
ax.grid(axis="y", linestyle="--", linewidth=0.45, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "C", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Panel D: Library GC content (%)
ax = axes[1, 1]
ax.bar(x, df["GC"], width=0.68, color=bar_colors, edgecolor="#222222", linewidth=0.6, zorder=3)
ax.axhline(37.5, color="#455a64", linestyle=":", linewidth=1.2, zorder=4)
ax.set_ylabel("GC Content (%)")
ax.set_ylim(33.0, 46.5)
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.0)
ax.grid(axis="y", linestyle="--", linewidth=0.45, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "D", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Shared legend centered outside below all panels
legend_handles = [
    Patch(facecolor=DKK_COLOR, edgecolor="#222222", linewidth=0.7, label="Kuku Lake (DKK)"),
    Patch(facecolor=DKB_COLOR, edgecolor="#222222", linewidth=0.7, label="Kakaban Lake (DKB)"),
    Patch(facecolor="#cfd8dc", edgecolor="#37474f", linewidth=0.7, label="Raw reads (Panel A)"),
    Line2D([0], [0], color="#b2182b", linestyle="--", linewidth=1.0, label="Q30 = 95% (Panel B)"),
    Line2D([0], [0], color="#455a64", linestyle=":", linewidth=1.2, label="37.5% GC host-enriched cutoff (Panel D)"),
]
fig.legend(
    handles=legend_handles, loc="lower center", ncol=5, frameon=False,
    fontsize=8.3, handletextpad=0.5, columnspacing=1.4, bbox_to_anchor=(0.5, 0.01)
)

fig.subplots_adjust(left=0.07, right=0.98, top=0.93, bottom=0.14, wspace=0.20, hspace=0.34)
fig.savefig(f"{OUT_PREFIX}.pdf", bbox_inches="tight", dpi=600)
fig.savefig(f"{OUT_PREFIX}.png", bbox_inches="tight", dpi=600)
plt.close(fig)
print(f"Saved: {OUT_PREFIX}.pdf and {OUT_PREFIX}.png")
PYEOF

python3 "${PY_SCRIPT}" "${IN_TSV}" "${OUT_PREFIX}"
