#!/usr/bin/env python3
"""
Merge IQ-TREE ML support (SH-aLRT/UFBoot) and MrBayes posterior probabilities (BPP)
into iTOL-compatible Newick trees and generate drag-and-drop iTOL annotation files
(LABELS, DATASET_COLORSTRIP, and TREE_COLORS).
Compatible with Python 3.6+ standard library.
"""

import re
from pathlib import Path


class Node(object):
    def __init__(self, name="", length=0.0, children=None):
        self.name = name
        self.length = length
        self.children = children if children is not None else []
        self.leaves = set()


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


def load_mrbayes_bpp(con_tre_path):
    raw = con_tre_path.read_text(encoding="utf-8")
    trans_map = {}
    t_match = re.search(r"translate\s+(.*?);", raw, re.IGNORECASE | re.DOTALL)
    if t_match:
        for item in t_match.group(1).split(","):
            parts = item.strip().split()
            if len(parts) >= 2:
                trans_map[parts[0].strip()] = parts[1].strip().strip("'\"")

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
                bpp_str = "{:.2f}".format(float(node.name))
            except ValueError:
                bpp_str = node.name
            bpp_map[frozenset(node.leaves)] = bpp_str
            bpp_map[frozenset(all_taxa - node.leaves)] = bpp_str
        for ch in node.children:
            _walk(ch)

    _walk(mb_root)
    return bpp_map


def polarize_on_outgroup(ml_root, outgroup="Cephea_cephea_PP763743", outgroup_len=0.035):
    out_node = None
    ingroup_children = []
    for ch in ml_root.children:
        if not ch.children and ch.name == outgroup:
            out_node = ch
        else:
            ingroup_children.append(ch)
    if out_node is None:
        return ml_root

    crown = Node(name="100/100", length=0.008, children=ingroup_children)
    out_copy = Node(name=out_node.name, length=outgroup_len, children=[])
    new_root = Node(name="", length=0.0, children=[crown, out_copy])
    populate_leaves(new_root)
    return new_root


def attach_dual_labels(node, bpp_map):
    if not node.children:
        return
    for ch in node.children:
        attach_dual_labels(ch, bpp_map)
    if node.name:
        bpp = bpp_map.get(frozenset(node.leaves), "-")
        parts = node.name.split("/")
        # Suppress zero-support intrapopulation arbitrary bifurcations
        if len(parts) == 2 and parts[0] == "0" and bpp == "-":
            node.name = ""
        else:
            node.name = "{}/{}".format(node.name, bpp)


def to_newick(node):
    if not node.children:
        return "{}:{:.8f}".format(node.name, node.length)
    inner = ",".join(to_newick(ch) for ch in node.children)
    lbl = node.name if node.name else ""
    if node.length > 0.0:
        return "({}){}:{:.8f}".format(inner, lbl, node.length)
    return "({}){};".format(inner, lbl)


def main():
    ml_path = Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2_22taxa/Mastigias_22taxa_rooted_ML.treefile")
    mb_path = Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/mrbayes_22taxa/Mastigias_22taxa_mrbayes.con.tre")
    out_dir = Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/itol_export")
    out_dir.mkdir(parents=True, exist_ok=True)

    ml_raw = parse_newick(ml_path.read_text(encoding="utf-8"))
    populate_leaves(ml_raw)
    all_taxa = sorted(ml_raw.leaves)

    mb_raw = load_mrbayes_bpp(mb_path)
    populate_leaves(mb_raw)
    bpp_map = collect_bpp_splits(mb_raw, set(all_taxa))

    # 1. Display Newick with truncated outgroup stem (0.035 instead of 2.550352) for readable phylogram scale
    tree_disp = polarize_on_outgroup(parse_newick(ml_path.read_text(encoding="utf-8")), outgroup_len=0.035)
    attach_dual_labels(tree_disp, bpp_map)
    nwk_disp = to_newick(tree_disp)
    (out_dir / "Mastigias_22taxa_iTOL.nwk").write_text(nwk_disp + "\n", encoding="utf-8")

    # 2. Raw branch-length Newick (true 2.550352 outgroup stem)
    tree_raw = polarize_on_outgroup(parse_newick(ml_path.read_text(encoding="utf-8")), outgroup_len=2.5503517911)
    attach_dual_labels(tree_raw, bpp_map)
    (out_dir / "Mastigias_22taxa_iTOL_raw_brlen.nwk").write_text(to_newick(tree_raw) + "\n", encoding="utf-8")

    # 3. iTOL LABELS template (supports HTML <i> italics in iTOL)
    label_lines = [
        "LABELS",
        "SEPARATOR TAB",
        "DATA",
        "Cephea_cephea_PP763743\t<i>Cephea cephea</i> (PP763743, Outgroup)",
        "Mastigias_papua_OQ695499\t<i>Mastigias papua</i> (OQ695499)",
        "Mastigias_sp_OR400204\t<i>Mastigias</i> sp. (OR400204)",
        "Mastigias_papua_OZ025288\t<i>Mastigias</i> cf. <i>albipunctata</i> (OZ025288)",
        "Mastigias_albipunctata_OZ363923\t<i>Mastigias albipunctata</i> (OZ363923)",
        "Mastigias_albipunctata_PP763744\t<i>Mastigias albipunctata</i> (PP763744)",
    ]
    for t in all_taxa:
        if t.startswith("DK"):
            label_lines.append("{}\t{} (Kuku Lake)".format(t, t))
        elif t.startswith("KB"):
            label_lines.append("{}\t{} (Kakaban Lake)".format(t, t))
    (out_dir / "itol_labels.txt").write_text("\n".join(label_lines) + "\n", encoding="utf-8")

    # 4. iTOL DATASET_COLORSTRIP template
    strip_lines = [
        "DATASET_COLORSTRIP",
        "SEPARATOR TAB",
        "DATASET_LABEL\tPopulation / Taxon Group",
        "COLOR\t#0072B2",
        "LEGEND_TITLE\tLineage / Locality",
        "LEGEND_SHAPES\t1\t1\t1\t1",
        "LEGEND_COLORS\t#0072B2\t#D55E00\t#00796B\t#4D4D4D",
        "LEGEND_LABELS\tKuku Lake (DK, n = 8)\tKakaban Lake (KB, n = 8)\tNCBI Mastigias References (n = 5)\tOutgroup (Cephea cephea)",
        "STRIP_WIDTH\t28",
        "MARGIN\t8",
        "SHOW_INTERNAL\t0",
        "DATA",
    ]
    # 5. iTOL TREE_COLORS template (tip label colors)
    color_lines = [
        "TREE_COLORS",
        "SEPARATOR TAB",
        "DATA",
    ]
    for t in all_taxa:
        if t.startswith("DK"):
            col, grp = "#0072B2", "Kuku Lake (DK)"
        elif t.startswith("KB"):
            col, grp = "#D55E00", "Kakaban Lake (KB)"
        elif t.startswith("Mastigias_"):
            col, grp = "#00796B", "NCBI Mastigias References"
        else:
            col, grp = "#4D4D4D", "Outgroup"
        strip_lines.append("{}\t{}\t{}".format(t, col, grp))
        color_lines.append("{}\tlabel\t{}\tbold\t1".format(t, col))

    (out_dir / "itol_color_strip.txt").write_text("\n".join(strip_lines) + "\n", encoding="utf-8")
    (out_dir / "itol_tree_colors.txt").write_text("\n".join(color_lines) + "\n", encoding="utf-8")

    print("Exported iTOL files to:", out_dir)
    print("\n--- COPY-PASTE NEWICK FOR ITOL UPLOAD ---")
    print(nwk_disp)


if __name__ == "__main__":
    main()
