#!/usr/bin/env python3
"""
Render a 300 DPI publication-ready 22-taxon rooted phylogram combining IQ-TREE
Maximum Likelihood (SH-aLRT / UFBoot) and MrBayes Bayesian Posterior
Probabilities (BPP), rooted on Cephea cephea (PP763743) with a broken outgroup
branch and clade annotations.
Compatible with Python 3.6+ and matplotlib.
"""

import re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


class Node(object):
    def __init__(self, name="", length=0.0, children=None):
        self.name = name
        self.length = length
        self.children = children if children is not None else []
        self.leaves = set()
        self.x = 0.0
        self.y = 0.0


def parse_newick(nwk_str):
    s = re.sub(r"\[[^\]]*\]", "", nwk_str).strip()
    if s.endswith(";"):
        s = s[:-1].strip()
    idx = [0]

    def _parse():
        children = []
        if idx[0] < len(s) and s[idx[0]] == "(":
            idx[0] += 1
            while True:
                children.append(_parse())
                if idx[0] < len(s) and s[idx[0]] == ",":
                    idx[0] += 1
                elif idx[0] < len(s) and s[idx[0]] == ")":
                    idx[0] += 1
                    break
                else:
                    raise ValueError("Unexpected Newick character at pos {}".format(idx[0]))

        lbl = []
        while idx[0] < len(s) and s[idx[0]] not in (",", ")", ":"):
            lbl.append(s[idx[0]])
            idx[0] += 1
        name = "".join(lbl).strip().strip("'\"")

        length = 0.0
        if idx[0] < len(s) and s[idx[0]] == ":":
            idx[0] += 1
            ln = []
            while idx[0] < len(s) and s[idx[0]] not in (",", ")"):
                ln.append(s[idx[0]])
                idx[0] += 1
            try:
                length = float("".join(ln).strip())
            except ValueError:
                length = 0.0

        return Node(name=name, length=length, children=children)

    return _parse()


def load_mrbayes_bpp_tree(con_tre_path):
    raw = con_tre_path.read_text(encoding="utf-8")
    trans_map = {}
    t_match = re.search(r"translate\s+(.*?);", raw, re.IGNORECASE | re.DOTALL)
    if t_match:
        for item in t_match.group(1).split(","):
            parts = item.strip().split()
            if len(parts) >= 2:
                trans_map[parts[0].strip()] = parts[1].strip().strip("'\"")

    # First con_50_majrule block holds posterior probabilities on internal nodes
    tree_matches = re.findall(r"tree\s+\S+\s*=\s*(?:\[[^\]]*\]\s*)?(\(.*?;)", raw, re.IGNORECASE | re.DOTALL)
    root = parse_newick(tree_matches[0])

    def _remap(node):
        if not node.children and node.name in trans_map:
            node.name = trans_map[node.name]
        for ch in node.children:
            _remap(ch)

    _remap(root)
    return root


def populate_leaves(node):
    if not node.children:
        node.leaves = {node.name}
        return node.leaves
    res = set()
    for ch in node.children:
        res |= populate_leaves(ch)
    node.leaves = res
    return res


def collect_bpp_splits(mb_root, all_taxa):
    bpp_map = {}

    def _walk(node):
        if not node.children:
            return
        if node.name:
            try:
                val = float(node.name)
                bpp_str = "{:.2f}".format(val)
            except ValueError:
                bpp_str = node.name
            bpp_map[frozenset(node.leaves)] = bpp_str
            bpp_map[frozenset(all_taxa - node.leaves)] = bpp_str
        for ch in node.children:
            _walk(ch)

    _walk(mb_root)
    return bpp_map


def polarize_on_cephea(ml_root, outgroup_name="Cephea_cephea_PP763743"):
    """Convert root trifurcation (Ingroup, M_papua, Cephea) into a rooted bifurcating tree."""
    out_node = None
    ingroup_children = []
    for ch in ml_root.children:
        if not ch.children and ch.name == outgroup_name:
            out_node = ch
        else:
            ingroup_children.append(ch)
    if out_node is None:
        return ml_root

    mastigias_crown = Node(name="100/100", length=0.008, children=ingroup_children)
    out_node.length = 0.032  # Visual truncated length (true = 2.550352 subst/site)
    new_root = Node(name="", length=0.0, children=[mastigias_crown, out_node])
    populate_leaves(new_root)
    return new_root


def ladderize_tree(node):
    if not node.children:
        return
    for ch in node.children:
        ladderize_tree(ch)
    # Place Cephea outgroup at bottom (smallest y), then M. papua, M. albipunctata, KB, DK at top
    def _sort_key(ch):
        if "Cephea_cephea_PP763743" in ch.leaves:
            return (0, 0)
        if "Mastigias_papua_OQ695499" in ch.leaves:
            return (1, 0)
        if any("Mastigias_" in x for x in ch.leaves):
            return (2, len(ch.leaves))
        if "KB7" in ch.leaves and len(ch.leaves) == 1:
            return (3, 0)
        if any(x.startswith("KB") for x in ch.leaves) and not any(x.startswith("DK") for x in ch.leaves):
            return (4, len(ch.leaves))
        return (5, len(ch.leaves))

    node.children.sort(key=_sort_key)


def assign_coordinates(root):
    leaf_counter = [0]

    def _set_y(node):
        if not node.children:
            node.y = float(leaf_counter[0])
            leaf_counter[0] += 1
            return node.y
        ys = [_set_y(ch) for ch in node.children]
        node.y = 0.5 * (min(ys) + max(ys))
        return node.y

    def _set_x(node, curr_x):
        node.x = curr_x
        for ch in node.children:
            _set_x(ch, curr_x + ch.length)

    _set_y(root)
    _set_x(root, 0.0)


def format_tip_display(raw_name):
    mapping = {
        "Mastigias_papua_OQ695499": ("Mastigias papua", " (OQ695499)", "#00796B"),
        "Mastigias_sp_OR400204": ("Mastigias", " sp. (OR400204)", "#00796B"),
        "Mastigias_papua_OZ025288": ("Mastigias cf. albipunctata", " (OZ025288)", "#00796B"),
        "Mastigias_albipunctata_OZ363923": ("Mastigias albipunctata", " (OZ363923)", "#00796B"),
        "Mastigias_albipunctata_PP763744": ("Mastigias albipunctata", " (PP763744)", "#00796B"),
        "Cephea_cephea_PP763743": ("Cephea cephea", " (PP763743, Outgroup)", "#333333"),
    }
    if raw_name in mapping:
        return mapping[raw_name]
    if raw_name.startswith("DK"):
        return ("", "{} (Kuku Lake)".format(raw_name), "#0072B2")
    if raw_name.startswith("KB"):
        return ("", "{} (Kakaban Lake)".format(raw_name), "#D55E00")
    return ("", raw_name, "#222222")


def main():
    ml_path = Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2_22taxa/Mastigias_22taxa_rooted_ML.treefile")
    mb_path = Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/mrbayes_22taxa/Mastigias_22taxa_mrbayes.con.tre")
    out_dir = Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2_22taxa")

    ml_raw = parse_newick(ml_path.read_text(encoding="utf-8"))
    populate_leaves(ml_raw)
    all_taxa = set(ml_raw.leaves)

    mb_raw = load_mrbayes_bpp_tree(mb_path)
    populate_leaves(mb_raw)
    bpp_map = collect_bpp_splits(mb_raw, all_taxa)

    tree = polarize_on_cephea(ml_raw)
    ladderize_tree(tree)
    assign_coordinates(tree)

    fig, ax = plt.subplots(figsize=(11.5, 9.2))
    leaf_y_map = {}

    def _draw_branches(node):
        if not node.children:
            leaf_y_map[node.name] = node.y
            italic_part, plain_part, col = format_tip_display(node.name)
            ax.scatter([node.x], [node.y], color=col, s=26, zorder=4)
            x_text = node.x + 0.0008
            if italic_part:
                t_it = ax.text(x_text, node.y, italic_part, va="center", ha="left",
                               fontsize=8.5, style="italic", fontweight="bold", color=col)
                # Approximate width offset for plain suffix
                suffix_x = x_text + len(italic_part) * 0.00072
                ax.text(suffix_x, node.y, plain_part, va="center", ha="left", fontsize=8.5, color=col)
            else:
                ax.text(x_text, node.y, plain_part, va="center", ha="left",
                        fontsize=8.5, fontweight="bold", color=col)
            return

        child_ys = [ch.y for ch in node.children]
        ax.plot([node.x, node.x], [min(child_ys), max(child_ys)], color="#222222", linewidth=1.2, zorder=2)

        for ch in node.children:
            is_out = (not ch.children and ch.name == "Cephea_cephea_PP763743")
            if is_out:
                mid_x = 0.5 * (node.x + ch.x)
                gap = 0.0008
                ax.plot([node.x, mid_x - gap], [ch.y, ch.y], color="#333333", linewidth=1.2, zorder=2)
                ax.plot([mid_x + gap, ch.x], [ch.y, ch.y], color="#333333", linewidth=1.2, zorder=2)
                # Double-slash branch break symbol
                for dx in (-gap * 0.55, gap * 0.55):
                    ax.plot([mid_x + dx - 0.0004, mid_x + dx + 0.0004],
                            [ch.y - 0.25, ch.y + 0.25], color="#333333", linewidth=1.2, zorder=3)
                ax.text(mid_x, ch.y + 0.22, "2.550 subst/site (truncated)",
                        ha="center", va="bottom", fontsize=7.5, style="italic", color="#444444")
            else:
                ax.plot([node.x, ch.x], [ch.y, ch.y], color="#222222", linewidth=1.2, zorder=2)
            _draw_branches(ch)

        # Dual support label (SH-aLRT / UFBoot / BPP) on informative internal clades
        if node.name and node.length >= 0.00009:
            bpp_val = bpp_map.get(frozenset(node.leaves), "—")
            parts = node.name.split("/")
            show_label = True
            if len(parts) == 2:
                try:
                    if float(parts[0]) < 45.0 and float(parts[1]) < 60.0 and bpp_val == "—":
                        show_label = False
                except ValueError:
                    pass
            if show_label:
                dual_txt = "{}/{}".format(node.name, bpp_val)
                ax.text(node.x - 0.0005, node.y + 0.18, dual_txt,
                        ha="right", va="bottom", fontsize=7.2, fontweight="bold", color="#1A1A1A",
                        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82))

    _draw_branches(tree)

    # Clade bracket annotations on right margin
    bracket_x = 0.088
    clade_brackets = [
        (["DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18"], "Kuku Lake (DK, n = 8)", "#0072B2", bracket_x),
        (["KB1", "KB3", "KB5", "KB6", "KB8", "KB13", "KB15"], "Kakaban Core (KB, n = 7)", "#D55E00", bracket_x),
        (["DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18",
          "KB1", "KB3", "KB5", "KB6", "KB7", "KB8", "KB13", "KB15"], "Berau Clade (n = 16)", "#2B5C8F", bracket_x + 0.015),
        (["Mastigias_papua_OZ025288", "Mastigias_albipunctata_OZ363923",
          "Mastigias_albipunctata_PP763744", "Mastigias_sp_OR400204"], "M. albipunctata Complex", "#00796B", bracket_x),
    ]

    for taxa_list, label, col, bx in clade_brackets:
        ys = [leaf_y_map[t] for t in taxa_list if t in leaf_y_map]
        if ys:
            y_min, y_max = min(ys) - 0.25, max(ys) + 0.25
            ax.plot([bx, bx], [y_min, y_max], color=col, linewidth=2.0)
            ax.text(bx + 0.001, 0.5 * (y_min + y_max), label, rotation=90,
                    va="center", ha="left", fontsize=8.0, fontweight="bold", color=col)

    # Scale bar
    sb_y = -0.95
    ax.plot([0.005, 0.015], [sb_y, sb_y], color="#111111", linewidth=1.8)
    ax.text(0.010, sb_y + 0.18, "0.01 substitutions/site", ha="center", va="bottom", fontsize=8.0)

    legend_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#0072B2", markersize=7, label="Kuku Lake (DK, n = 8)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#D55E00", markersize=7, label="Kakaban Lake (KB, n = 8)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#00796B", markersize=7, label="NCBI Mastigias References (n = 5)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#333333", markersize=7, label="Outgroup: Cephea cephea (PP763743)"),
    ]
    ax.legend(handles=legend_handles, loc="upper left", fontsize=8.2, frameon=True,
              title="Node labels: SH-aLRT (%) / UFBoot (%) / BPP", title_fontsize=8.0)

    ax.set_xlim(-0.003, 0.109)
    ax.set_ylim(-1.4, 21.8)
    ax.axis("off")
    ax.set_title("Rooted Phylogenomic Tree of Berau Archipelago Mastigias sp. (13 PCGs + 2 rRNAs, 14,600 bp)",
                 fontsize=10.5, fontweight="bold", loc="left", pad=8)

    plt.tight_layout()
    fig.savefig(out_dir / "Mastigias_22taxa_DualSupport_Phylogeny.pdf", dpi=300)
    fig.savefig(out_dir / "Mastigias_22taxa_DualSupport_Phylogeny.png", dpi=300)
    print("Saved dual-support 22-taxon phylogeny to:", out_dir)


if __name__ == "__main__":
    main()
