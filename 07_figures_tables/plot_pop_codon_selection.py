#!/usr/bin/env python3
"""
Render a 4-panel 300 DPI publication figure for Section 2.4 & 2.5 comparing
Kuku Lake (DK, n=8) and Kakaban Lake (KB, n=8) Mastigias sp.:
A. Neutrality plot (GC12 vs. GC3 across 13 canonical PCGs)
B. ENc vs. GC3s plot with Wright's expected neutral curve (Genetic Code 4)
C. Relative Synonymous Codon Usage (RSCU) across all 62 sense codons
D. Intra-lake nucleotide diversity (Pi) and inter-lake K2P divergence across 15 loci
"""

import csv
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

base_dir = Path("/data/users/fscitfbu/jellyfish_mitogenome/pop_comp_selection")


def read_tsv(path):
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


pcg_rows = read_tsv(base_dir / "pop_codon_indices_by_pcg_DK_vs_KB.tsv")
rscu_rows = read_tsv(base_dir / "pop_rscu_62codons_DK_vs_KB.tsv")
div_rows = read_tsv(base_dir / "pop_diversity_divergence_DK_vs_KB.tsv")

dk_pcg = [r for r in pcg_rows if r["Population"] == "Kuku_Lake_DK (n=8)"]
kb_pcg = [r for r in pcg_rows if r["Population"] == "Kakaban_Lake_KB (n=8)"]

fig, axes = plt.subplots(3, 2, figsize=(12, 12.5), gridspec_kw={"height_ratios": [1.05, 1.0, 1.1]})
ax_neut = axes[0, 0]
ax_enc = axes[0, 1]
ax_rscu = plt.subplot2grid((3, 2), (1, 0), colspan=2, fig=fig)
ax_div = plt.subplot2grid((3, 2), (2, 0), colspan=2, fig=fig)
axes[1, 0].remove()
axes[1, 1].remove()
axes[2, 0].remove()
axes[2, 1].remove()

# Panel A: Neutrality Plot (GC12 vs GC3)
dk_gc3 = np.array([float(r["GC3_pct"]) for r in dk_pcg])
dk_gc12 = np.array([float(r["GC12_pct"]) for r in dk_pcg])
kb_gc3 = np.array([float(r["GC3_pct"]) for r in kb_pcg])
kb_gc12 = np.array([float(r["GC12_pct"]) for r in kb_pcg])

ax_neut.scatter(dk_gc3, dk_gc12, color="#0072B2", marker="o", s=45, label="Kuku Lake (DK, n=8)", zorder=3)
ax_neut.scatter(kb_gc3, kb_gc12, color="#D55E00", marker="^", s=45, label="Kakaban Lake (KB, n=8)", zorder=3)

for line_x, line_y, col, lbl in [
    (dk_gc3, dk_gc12, "#0072B2", "DK fit: y = 0.644x + 20.57 (R² = 0.474)"),
    (kb_gc3, kb_gc12, "#D55E00", "KB fit: y = 0.600x + 21.53 (R² = 0.455)"),
]:
    m, b = np.polyfit(line_x, line_y, 1)
    xs = np.linspace(min(dk_gc3.min(), kb_gc3.min()) - 0.5, max(dk_gc3.max(), kb_gc3.max()) + 0.5, 100)
    ax_neut.plot(xs, m * xs + b, color=col, linewidth=1.4, linestyle="-", label=lbl)

for r in dk_pcg:
    ax_neut.annotate(r["PCG"], (float(r["GC3_pct"]), float(r["GC12_pct"])),
                     textcoords="offset points", xytext=(0, 5), ha="center", fontsize=7.5, style="italic")

ax_neut.set_title("A. Neutrality Plot (GC12 vs. GC3 Across 13 PCGs)", fontweight="bold", loc="left", fontsize=10)
ax_neut.set_xlabel("Third-Position GC3 Content (%)", fontsize=9)
ax_neut.set_ylabel("Mean First/Second-Position GC12 (%)", fontsize=9)
ax_neut.legend(fontsize=7.5, frameon=True, loc="upper left")
ax_neut.grid(True, linestyle=":", alpha=0.5)

# Panel B: ENc vs GC3s Plot
s_grid = np.linspace(0.08, 0.92, 200)
enc_curve = np.minimum(60.0, 2.0 + s_grid + 29.0 / (s_grid ** 2 + (1.0 - s_grid) ** 2))
ax_enc.plot(s_grid * 100.0, enc_curve, color="#333333", linestyle="--", linewidth=1.3, label="Neutral Expectation (Wright 1990)")

dk_gc3s = np.array([float(r["GC3s_pct"]) for r in dk_pcg])
dk_enc = np.array([float(r["ENc_Observed"]) for r in dk_pcg])
kb_gc3s = np.array([float(r["GC3s_pct"]) for r in kb_pcg])
kb_enc = np.array([float(r["ENc_Observed"]) for r in kb_pcg])

ax_enc.scatter(dk_gc3s, dk_enc, color="#0072B2", marker="o", s=45, label="Kuku Lake (DK, n=8)", zorder=3)
ax_enc.scatter(kb_gc3s, kb_enc, color="#D55E00", marker="^", s=45, label="Kakaban Lake (KB, n=8)", zorder=3)

for r in dk_pcg:
    ax_enc.annotate(r["PCG"], (float(r["GC3s_pct"]), float(r["ENc_Observed"])),
                    textcoords="offset points", xytext=(0, 5), ha="center", fontsize=7.5, style="italic")

ax_enc.set_title("B. ENc–GC3s Plot (NCBI Genetic Code 4)", fontweight="bold", loc="left", fontsize=10)
ax_enc.set_xlabel("Synonymous Third-Position GC3s (%)", fontsize=9)
ax_enc.set_ylabel("Effective Number of Codons (ENc)", fontsize=9)
ax_enc.set_xlim(10, 45)
ax_enc.set_ylim(25, 62)
ax_enc.legend(fontsize=7.5, frameon=True, loc="lower right")
ax_enc.grid(True, linestyle=":", alpha=0.5)

# Panel C: RSCU across 62 sense codons
rscu_sorted = sorted(rscu_rows, key=lambda x: float(x["Berau16_RSCU_Mean"]), reverse=True)
codons = [r["Codon"] for r in rscu_sorted]
rscu_vals = [float(r["Berau16_RSCU_Mean"]) for r in rscu_sorted]
base_colors = {"A": "#1B9E77", "T": "#66A61E", "C": "#7570B3", "G": "#D95F02"}
bar_cols = [base_colors[r["Third_Base"]] for r in rscu_sorted]

x_idx = np.arange(len(codons))
ax_rscu.bar(x_idx, rscu_vals, color=bar_cols, width=0.76)
ax_rscu.axhline(1.0, color="#222222", linestyle="--", linewidth=0.9)
ax_rscu.set_xticks(x_idx)
ax_rscu.set_xticklabels(codons, rotation=90, fontsize=7)
ax_rscu.set_title("C. Relative Synonymous Codon Usage (RSCU, Berau Mastigias sp., n = 16)", fontweight="bold", loc="left", fontsize=10)
ax_rscu.set_ylabel("Mean RSCU", fontsize=9)
handles = [plt.Rectangle((0, 0), 1, 1, color=base_colors[b], label="3rd Base: {}".format(b)) for b in ("A", "T", "C", "G")]
ax_rscu.legend(handles=handles, ncol=4, fontsize=8, frameon=True, loc="upper right")
ax_rscu.grid(True, axis="y", linestyle=":", alpha=0.5)

# Panel D: Intra-lake Pi and Inter-lake K2P across 15 loci
loci_keep = ["cox1", "cox2", "atp8", "atp6", "cox3", "nad2", "nad5", "nad6", "nad3", "nad4l", "nad1", "nad4", "cob", "rrnL", "rrnS"]
div_map = {r["Locus"]: r for r in div_rows}
dk_pi = [float(div_map[l]["DK_Pi"]) for l in loci_keep]
kb_pi = [float(div_map[l]["KB_Pi"]) for l in loci_keep]
btw_k2p = [float(div_map[l]["Between_K2P"]) for l in loci_keep]

x_loc = np.arange(len(loci_keep))
w = 0.27
ax_div.bar(x_loc - w, dk_pi, width=w, color="#56B4E9", label="Kuku Lake (DK) Nucleotide Diversity (Pi)")
ax_div.bar(x_loc, kb_pi, width=w, color="#E69F00", label="Kakaban Lake (KB) Nucleotide Diversity (Pi)")
ax_div.bar(x_loc + w, btw_k2p, width=w, color="#009E73", label="Inter-Lake (DK vs. KB) K2P Distance")
ax_div.set_xticks(x_loc)
ax_div.set_xticklabels(loci_keep, rotation=35, ha="right", fontsize=8.5, style="italic")
ax_div.set_title("D. Intra-Lake Nucleotide Diversity (Pi) and Inter-Lake K2P Divergence Across 15 Loci", fontweight="bold", loc="left", fontsize=10)
ax_div.set_ylabel("Substitutions per Site", fontsize=9)
ax_div.legend(fontsize=8, frameon=True, loc="upper left")
ax_div.grid(True, axis="y", linestyle=":", alpha=0.5)

plt.tight_layout()
fig.savefig(base_dir / "Berau_DK_vs_KB_Codon_Selection.pdf", dpi=300)
fig.savefig(base_dir / "Berau_DK_vs_KB_Codon_Selection.png", dpi=300)
print("Saved 300 DPI figures to:", base_dir)
