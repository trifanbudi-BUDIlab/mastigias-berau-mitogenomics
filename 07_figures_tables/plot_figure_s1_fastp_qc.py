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

def to_float(val):
    return float(str(val).replace(",", "").replace("%", "").strip())

def std_id(s):
    s = str(s).strip()
    if re.match(r"^DK\d+$", s):
        return s.replace("DK", "DKK", 1)
    if re.match(r"^KB\d+$", s):
        return s.replace("KB", "DKB", 1)
    return s

labels, raw_m, clean_m, q20, q30, gc, dup, is_dkk = [], [], [], [], [], [], [], []
with open(IN_TSV, "r", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        sid = std_id(row["Sample"])
        if not re.match(r"^DK[KB]\d+$", sid):
            continue
        labels.append(sid)
        raw_m.append(to_float(row["Raw_Reads_Total"]) / 1e6)
        clean_m.append(to_float(row["Clean_Reads_Total"]) / 1e6)
        q20.append(to_float(row["Clean_Q20_Pct"]))
        q30.append(to_float(row["Clean_Q30_Pct"]))
        gc.append(to_float(row["GC_Content_Pct"]))
        dup.append(to_float(row["Duplication_Rate_Pct"]))
        is_dkk.append(sid.startswith("DKK"))

raw_m = np.array(raw_m)
clean_m = np.array(clean_m)
q20 = np.array(q20)
q30 = np.array(q30)
gc = np.array(gc)
dup = np.array(dup)

DKK_COLOR = "#fdbb84"  # Pastel orange (Kuku Lake)
DKB_COLOR = "#9ecae1"  # Pastel blue   (Kakaban Lake)
bar_colors = [DKK_COLOR if flag else DKB_COLOR for flag in is_dkk]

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
x = np.arange(len(labels))
w = 0.38

# Panel A: Raw vs Clean reads (millions)
ax = axes[0, 0]
ax.bar(x - w/2, raw_m, width=w, color="#cfd8dc", edgecolor="#37474f", linewidth=0.6, zorder=3)
ax.bar(x + w/2, clean_m, width=w, color=bar_colors, edgecolor="#222222", linewidth=0.6, zorder=3)
ax.set_ylabel("Reads (millions)")
ax.set_ylim(0, raw_m.max() * 1.15)
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.0)
ax.grid(axis="y", linestyle="--", linewidth=0.45, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "A", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Panel B: Q20 and Q30 base call accuracy
ax = axes[0, 1]
ax.bar(x - w/2, q20, width=w, color=bar_colors, edgecolor="#222222", linewidth=0.6, alpha=0.55, zorder=3)
ax.bar(x + w/2, q30, width=w, color=bar_colors, edgecolor="#222222", linewidth=0.6, zorder=3)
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
ax.bar(x, dup, width=0.68, color=bar_colors, edgecolor="#222222", linewidth=0.6, zorder=3)
ax.set_ylabel("Duplication Rate (%)")
ax.set_ylim(0, max(dup.max() * 1.25, 0.8))
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.0)
ax.grid(axis="y", linestyle="--", linewidth=0.45, color="#d0d7de", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(0.0, 1.03, "C", transform=ax.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")

# Panel D: Library GC content (%)
ax = axes[1, 1]
ax.bar(x, gc, width=0.68, color=bar_colors, edgecolor="#222222", linewidth=0.6, zorder=3)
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
