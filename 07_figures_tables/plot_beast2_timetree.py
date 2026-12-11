#!/usr/bin/env python3
"""
Render a 300 DPI calibrated BEAST2 timetree (Mastigias_31taxa_Strategy3_MCC.tre)
with 95% HPD node bars, Bayesian posterior probabilities, and geological time
scale in Million Years Ago (Mya).
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from parse_beast2_mcc_ages import parse_beast_nexus_tree


def assign_timetree_coords(root):
    leaf_idx = [0]

    def _set_y(node):
        if not node.children:
            node.y = float(leaf_idx[0])
            leaf_idx[0] += 1
            return node.y
        ys = [_set_y(ch) for ch in node.children]
        node.y = 0.5 * (min(ys) + max(ys))
        return node.y

    def _set_age(node):
        if not node.children:
            node.age = 0.0
            return
        for ch in node.children:
            _set_age(ch)
        med = node.meta.get("height_median") or node.meta.get("height")
        if med is not None:
            node.age = float(med)
        else:
            node.age = max(ch.age + ch.length for ch in node.children)

    def _sort(node):
        if not node.children:
            return
        for ch in node.children:
            _sort(ch)
        def _key(ch):
            if any("Aurelia" in x or "Chrysaora" in x or "Pelagia" in x for x in ch.leaves):
                return (0, len(ch.leaves))
            if any(x in ch.leaves for x in ("Nemopilema_nomurai_KY454767", "Rhopilema_esculentum_KY454768",
                                            "Acromitus_flagellatus_OM457248", "Catostylus_mosaicus_JN700940",
                                            "Cassiopea_xamachana_JN700936", "Cephea_cephea_PP763743")):
                return (1, len(ch.leaves))
            if any("Mastigias_" in x for x in ch.leaves):
                return (2, len(ch.leaves))
            if any(x.startswith("KB") for x in ch.leaves) and not any(x.startswith("DK") for x in ch.leaves):
                return (3, len(ch.leaves))
            return (4, len(ch.leaves))
        node.children.sort(key=_key)

    _sort(root)
    _set_y(root)
    _set_age(root)


def tip_style(name):
    if name.startswith("DK"):
        return "{} (Kuku Lake)".format(name), "#0072B2"
    if name.startswith("KB"):
        return "{} (Kakaban Lake)".format(name), "#D55E00"
    if name.startswith("Mastigias_"):
        return name.replace("_", " "), "#00796B"
    return name.replace("_", " "), "#333333"


def main():
    base = Path("/data/users/fscitfbu/jellyfish_mitogenome/divergence_time/beast2_strategy3")
    root = parse_beast_nexus_tree(base / "Mastigias_31taxa_Strategy3_MCC.tre")
    assign_timetree_coords(root)

    fig, ax = plt.subplots(figsize=(12.0, 10.5))
    max_x = max(root.age + 45.0, 460.0)

    ax.axvspan(-450, -252, color="#F2EFE9", alpha=0.55, zorder=0)
    ax.axvspan(-252, -66, color="#EBF3F5", alpha=0.55, zorder=0)
    ax.axvspan(-66, 0, color="#F7F5EB", alpha=0.65, zorder=0)
    ax.text(-350, 30.6, "Paleozoic", ha="center", va="bottom", fontsize=8.5, color="#555555", fontweight="bold")
    ax.text(-159, 30.6, "Mesozoic", ha="center", va="bottom", fontsize=8.5, color="#555555", fontweight="bold")
    ax.text(-33, 30.6, "Cenozoic", ha="center", va="bottom", fontsize=8.5, color="#555555", fontweight="bold")

    def _draw(node):
        x_curr = -node.age
        if not node.children:
            lbl, col = tip_style(node.name)
            ax.scatter([0.0], [node.y], color=col, s=22, zorder=4)
            ax.text(4.0, node.y, lbl, va="center", ha="left", fontsize=8.0,
                    fontweight="bold" if (node.name.startswith("DK") or node.name.startswith("KB")) else "normal",
                    color=col)
            return

        c_ys = [ch.y for ch in node.children]
        ax.plot([x_curr, x_curr], [min(c_ys), max(c_ys)], color="#222222", linewidth=1.1, zorder=2)

        for ch in node.children:
            ax.plot([x_curr, -ch.age], [ch.y, ch.y], color="#222222", linewidth=1.1, zorder=2)
            _draw(ch)

        hpd_raw = node.meta.get("height_95%_HPD", "").strip("{}")
        if "," in hpd_raw:
            lo, hi = [float(v) for v in hpd_raw.split(",")]
            rect = Rectangle((-hi, node.y - 0.16), hi - lo, 0.32,
                             facecolor="#4A90E2", edgecolor="none", alpha=0.35, zorder=3)
            ax.add_patch(rect)

        pp = node.meta.get("posterior")
        if pp and node.age > 0.05:
            try:
                pp_val = float(pp)
                if pp_val >= 0.70:
                    ax.text(x_curr - 3.0, node.y + 0.15, "{:.2f}".format(pp_val),
                            ha="right", va="bottom", fontsize=7.0, color="#1A1A1A")
            except ValueError:
                pass

    _draw(root)

    xticks = [-400, -300, -200, -100, 0]
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(abs(x)) for x in xticks], fontsize=9)
    ax.set_xlabel("Divergence Time (Million Years Ago, Mya)", fontsize=10, fontweight="bold")
    ax.set_xlim(-max_x, 125)
    ax.set_ylim(-1.0, 31.6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.set_title("Calibrated Bayesian Timetree of Discomedusae & Berau Mastigias sp. (BEAST2, 403.6 Mya Calibration)",
                 fontsize=10.5, fontweight="bold", loc="left", pad=12)

    plt.tight_layout()
    fig.savefig(base / "Mastigias_31taxa_Strategy3_Timetree.pdf", dpi=300)
    fig.savefig(base / "Mastigias_31taxa_Strategy3_Timetree.png", dpi=300)
    print("Saved calibrated BEAST2 timetree PDF/PNG to:", base)


if __name__ == "__main__":
    main()
