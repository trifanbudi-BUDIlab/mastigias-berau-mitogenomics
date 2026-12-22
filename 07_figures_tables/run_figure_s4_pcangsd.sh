#!/usr/bin/env bash
set -euo pipefail

BASE="/data/users/fscitfbu/jellyfish_mitogenome"
COV_DIR="${BASE}/nuclear_angsd/priority3_n15"
PY_SCRIPT="${BASE}/scripts/plot_figure_s4_pcangsd.py"
OUT_PREFIX="${BASE}/manuscript_figures_final/Figure_S4_Nuclear_PCAngsd"

cat << 'PYEOF' > "${PY_SCRIPT}"
#!/usr/bin/env python3
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

COV15 = sys.argv[1]
COV7 = sys.argv[2]
OUT_PREFIX = sys.argv[3]

SAMPLES_15 = [
    "DKK4", "DKK6", "DKK8", "DKK11", "DKK14", "DKK15", "DKK16", "DKK18",
    "DKB1", "DKB3", "DKB5", "DKB6", "DKB8", "DKB13", "DKB15",
]
SAMPLES_7 = ["DKK14", "DKK15", "DKK18", "DKB5", "DKB6", "DKB13", "DKB15"]

DKK_COL = "#fdbb84"  # Pastel orange (Kuku Lake)
DKB_COL = "#9ecae1"  # Pastel blue   (Kakaban Lake)

def run_pca(cov_path, samples):
    C = np.loadtxt(cov_path)
    vals, vecs = np.linalg.eigh(C)
    idx = np.argsort(vals)[::-1]
    vals, vecs = vals[idx], vecs[:, idx]
    pct = vals / vals.sum() * 100.0
    pc1, pc2 = vecs[:, 0].copy(), vecs[:, 1].copy()
    # Consistent orientation: DKK on left (PC1 < 0), DKB on right (PC1 > 0)
    dkk_idx = [i for i, s in enumerate(samples) if s.startswith("DKK")]
    if np.mean(pc1[dkk_idx]) > 0:
        pc1 = -pc1
    return pc1, pc2, pct

def add_labels(ax, x, y, samples, offsets):
    for i, s in enumerate(samples):
        dx, dy, ha, va = offsets.get(s, (0.02, 0.02, "left", "center"))
        ax.annotate(
            s, xy=(x[i], y[i]), xytext=(x[i] + dx, y[i] + dy),
            fontsize=7.8, color="#1a1a1a", ha=ha, va=va,
            arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6, shrinkA=0, shrinkB=4),
            zorder=5
        )

pc1_15, pc2_15, pct_15 = run_pca(COV15, SAMPLES_15)
pc1_7, pc2_7, pct_7 = run_pca(COV7, SAMPLES_7)

# Flip PC2 in Panel B only if needed to spread DKB13 upward cleanly
if pc2_7[SAMPLES_7.index("DKB13")] < 0:
    pc2_7 = -pc2_7

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9.3,
    "axes.linewidth": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.6, 4.7))
fig.patch.set_facecolor("white")

# Panel A: n = 15 primary cohort
axA.axhline(0, color="#999999", linestyle=":", linewidth=0.9, zorder=1)
axA.axvline(0, color="#999999", linestyle=":", linewidth=0.9, zorder=1)
for i, s in enumerate(SAMPLES_15):
    if s.startswith("DKK"):
        axA.scatter(pc1_15[i], pc2_15[i], s=78, marker="o", facecolor=DKK_COL,
                    edgecolor="#1a1a1a", linewidth=0.85, zorder=4)
    else:
        axA.scatter(pc1_15[i], pc2_15[i], s=74, marker="s", facecolor=DKB_COL,
                    edgecolor="#1a1a1a", linewidth=0.85, zorder=4)

# Align sign check for PC2 label offsets in Panel A
s2 = 1.0 if pc2_15[SAMPLES_15.index("DKB3")] < 0 else -1.0
offsets_15 = {
    "DKK18": (-0.045,  0.045 * s2, "right", "center"),
    "DKK14": (-0.055,  0.005 * s2, "right", "center"),
    "DKK15": (-0.045, -0.045 * s2, "right", "center"),
    "DKK16": (-0.060,  0.030 * s2, "right", "center"),
    "DKK8":  (-0.060, -0.012 * s2, "right", "center"),
    "DKK11": ( 0.038,  0.025 * s2, "left",  "center"),
    "DKK6":  ( 0.038, -0.008 * s2, "left",  "center"),
    "DKK4":  ( 0.038, -0.042 * s2, "left",  "center"),
    "DKB1":  (-0.045, -0.035 * s2, "right", "center"),
    "DKB3":  ( 0.030,  0.000,      "left",  "center"),
    "DKB5":  ( 0.038,  0.042 * s2, "left",  "center"),
    "DKB15": ( 0.038,  0.008 * s2, "left",  "center"),
    "DKB6":  ( 0.045, -0.020 * s2, "left",  "center"),
    "DKB13": ( 0.038, -0.055 * s2, "left",  "center"),
    "DKB8":  (-0.038, -0.035 * s2, "right", "center"),
}
add_labels(axA, pc1_15, pc2_15, SAMPLES_15, offsets_15)
axA.set_xlabel(f"PC1 ({pct_15[0]:.2f}% variance)")
axA.set_ylabel(f"PC2 ({pct_15[1]:.2f}% variance)")
axA.set_xlim(-0.36, 0.43)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)
axA.text(0.0, 1.03, "A", transform=axA.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")
axA.text(0.05, 1.03, "n = 15; 27,672 SNPs", transform=axA.transAxes, fontsize=9.0, color="#444444", va="bottom", ha="left")

# Panel B: n = 7 low-GC host-enriched subset
axB.axhline(0, color="#999999", linestyle=":", linewidth=0.9, zorder=1)
axB.axvline(0, color="#999999", linestyle=":", linewidth=0.9, zorder=1)
for i, s in enumerate(SAMPLES_7):
    if s.startswith("DKK"):
        axB.scatter(pc1_7[i], pc2_7[i], s=78, marker="o", facecolor=DKK_COL,
                    edgecolor="#1a1a1a", linewidth=0.85, zorder=4)
    else:
        axB.scatter(pc1_7[i], pc2_7[i], s=74, marker="s", facecolor=DKB_COL,
                    edgecolor="#1a1a1a", linewidth=0.85, zorder=4)

offsets_7 = {
    "DKK18": ( 0.045,  0.14, "left",  "center"),
    "DKK14": ( 0.045,  0.00, "left",  "center"),
    "DKK15": ( 0.045, -0.14, "left",  "center"),
    "DKB13": (-0.055,  0.02, "right", "center"),
    "DKB5":  (-0.055,  0.06, "right", "center"),
    "DKB15": (-0.055, -0.05, "right", "center"),
    "DKB6":  (-0.055,  0.03, "right", "center"),
}
add_labels(axB, pc1_7, pc2_7, SAMPLES_7, offsets_7)
axB.set_xlabel(f"PC1 ({pct_7[0]:.2f}% variance)")
axB.set_ylabel(f"PC2 ({pct_7[1]:.2f}% variance)")
axB.set_xlim(-0.52, 0.45)
axB.spines["top"].set_visible(False)
axB.spines["right"].set_visible(False)
axB.text(0.0, 1.03, "B", transform=axB.transAxes, fontsize=12.0, fontweight="bold", va="bottom", ha="left")
axB.text(0.05, 1.03, "n = 7 low-GC; 27,833 SNPs", transform=axB.transAxes, fontsize=9.0, color="#444444", va="bottom", ha="left")

# Discrete realSFS annotation box inside open lower-left space
axB.text(
    0.03, 0.04,
    "Pairwise 2D-SFS Nuclear FST (1,552,600 sites):\nUnweighted FST = 0.0565  |  Weighted FST = 0.2604",
    transform=axB.transAxes, fontsize=7.9, va="bottom", ha="left",
    bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#adb5bd", linewidth=0.8)
)

# Shared legend outside below both panels
legend_handles = [
    Line2D([0], [0], marker="o", color="none", markerfacecolor=DKK_COL, markeredgecolor="#1a1a1a",
           markeredgewidth=0.9, markersize=9.0, label="Kuku Lake (DKK, n = 8 / 3)"),
    Line2D([0], [0], marker="s", color="none", markerfacecolor=DKB_COL, markeredgecolor="#1a1a1a",
           markeredgewidth=0.9, markersize=8.5, label="Kakaban Lake (DKB, n = 7 / 4)"),
]
fig.legend(
    handles=legend_handles, loc="lower center", ncol=2, frameon=False,
    fontsize=9.2, columnspacing=2.6, bbox_to_anchor=(0.5, 0.015)
)

fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.17, wspace=0.22)
fig.savefig(f"{OUT_PREFIX}.pdf", bbox_inches="tight", dpi=600)
fig.savefig(f"{OUT_PREFIX}.png", bbox_inches="tight", dpi=600)
plt.close(fig)
print(f"Saved: {OUT_PREFIX}.pdf and {OUT_PREFIX}.png")
PYEOF

python3 "${PY_SCRIPT}" \
  "${COV_DIR}/berau15_dkref_pcangsd.cov" \
  "${COV_DIR}/berau_lowgc7_pcangsd.cov" \
  "${OUT_PREFIX}"
