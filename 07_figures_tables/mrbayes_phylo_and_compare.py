#!/usr/bin/env python3
"""
1. 'prepare': Build a partitioned MrBayes NEXUS input file matching the 7 BIC
   partitions from IQ-TREE (Mastigias_22taxa_rooted_ML.best_scheme.nex).
2. 'compare': Parse IQ-TREE ML (.treefile) and MrBayes consensus (.con.tre),
   compute Robinson-Foulds topological distance, and tabulate ML support vs.
   Bayesian Posterior Probabilities (BPP) across all major clades.
Compatible with Python 3.6+.
"""

import argparse
import csv
import re
from pathlib import Path


def read_fasta(fasta_path):
    order, seqs = [], {}
    curr, chunks = None, []
    with fasta_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if curr is not None:
                    seqs[curr] = "".join(chunks).upper()
                curr = line[1:].split()[0]
                order.append(curr)
                chunks = []
            else:
                chunks.append(line)
    if curr is not None:
        seqs[curr] = "".join(chunks).upper()
    return order, seqs


def prepare_mrbayes_nexus(supermatrix_fa, best_scheme_nex, out_nex, ngen=2000000):
    taxa, seqs = read_fasta(supermatrix_fa)
    n_taxa = len(taxa)
    n_char = len(seqs[taxa[0]])

    scheme_text = best_scheme_nex.read_text(encoding="utf-8")
    charset_lines = re.findall(r"^\s*charset\s+([^=]+?)\s*=\s*([^;]+);", scheme_text, re.MULTILINE)
    if not charset_lines:
        raise ValueError("Could not parse charset definitions from {}".format(best_scheme_nex))

    # Extract model mapping from charpartition mymodels
    model_map = {}
    for m in re.finditer(r"([A-Za-z0-9_+]+)\s*:\s*([A-Za-z0-9_]+)", scheme_text):
        model_map[m.group(2).strip()] = m.group(1).strip()

    out_nex.parent.mkdir(parents=True, exist_ok=True)
    with out_nex.open("w", encoding="utf-8") as fh:
        fh.write("#NEXUS\n")
        fh.write("begin data;\n")
        fh.write("  dimensions ntax={} nchar={};\n".format(n_taxa, n_char))
        fh.write("  format datatype=dna missing=? gap=-;\n")
        fh.write("  matrix\n")
        for t in taxa:
            fh.write("    {:<36} {}\n".format(t, seqs[t]))
        fh.write("  ;\n")
        fh.write("end;\n\n")

        fh.write("begin mrbayes;\n")
        fh.write("  set autoclose=yes nowarn=yes;\n")
        part_names = []
        nst6_parts = []
        nst2_parts = []

        for idx, (cname, ranges) in enumerate(charset_lines, start=1):
            pname = "part{}".format(idx)
            part_names.append(pname)
            iq_model = model_map.get(cname.strip(), "GTR+F+I+G4")
            if iq_model.startswith("HKY"):
                nst2_parts.append(str(idx))
            else:
                nst6_parts.append(str(idx))
            fh.write("  charset {} = {};\n".format(pname, ranges.strip()))

        fh.write("  partition bic_scheme = {}: {};\n".format(len(part_names), ", ".join(part_names)))
        fh.write("  set partition = bic_scheme;\n")
        if nst6_parts:
            fh.write("  lset applyto=({}) nst=6 rates=invgamma;\n".format(",".join(nst6_parts)))
        if nst2_parts:
            fh.write("  lset applyto=({}) nst=2 rates=propinv;\n".format(",".join(nst2_parts)))
        fh.write("  unlink statefreq=(all) revmat=(all) shape=(all) pinvar=(all);\n")
        fh.write("  prset applyto=(all) ratepr=variable;\n")
        fh.write("  outgroup Cephea_cephea_PP763743;\n")
        prefix = str(out_nex.with_suffix(""))
        fh.write(
            "  mcmcp ngen={} nruns=2 nchains=4 samplefreq=500 printfreq=50000 diagnfreq=10000 "
            "relburnin=yes burninfrac=0.25 savebrlens=yes filename={};\n".format(ngen, prefix)
        )
        fh.write("  mcmc;\n")
        fh.write("  sump relburnin=yes burninfrac=0.25;\n")
        fh.write("  sumt relburnin=yes burninfrac=0.25 conformat=simple;\n")
        fh.write("end;\n")

    print("Wrote partitioned MrBayes NEXUS input ({} partitions, {} generations): {}".format(
        len(part_names), ngen, out_nex
    ))


class TreeNode(object):
    def __init__(self, name="", length=0.0, children=None):
        self.name = name
        self.length = length
        self.children = children if children is not None else []


def strip_nexus_comments(text):
    return re.sub(r"\[[^\]]*\]", "", text)


def parse_newick(nwk):
    s = strip_nexus_comments(nwk).strip()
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
                    raise ValueError("Unexpected token in Newick at pos {}".format(idx[0]))

        label_chars = []
        while idx[0] < len(s) and s[idx[0]] not in (",", ")", ":"):
            label_chars.append(s[idx[0]])
            idx[0] += 1
        name = "".join(label_chars).strip().strip("'\"")

        length = 0.0
        if idx[0] < len(s) and s[idx[0]] == ":":
            idx[0] += 1
            len_chars = []
            while idx[0] < len(s) and s[idx[0]] not in (",", ")"):
                len_chars.append(s[idx[0]])
                idx[0] += 1
            try:
                length = float("".join(len_chars).strip())
            except ValueError:
                length = 0.0

        return TreeNode(name=name, length=length, children=children)

    return _parse()


def extract_newick_from_file(tree_path):
    raw = tree_path.read_text(encoding="utf-8")
    if "#nexus" in raw.lower():
        # Parse translate table if present in MrBayes .con.tre
        trans_map = {}
        t_match = re.search(r"translate\s+(.*?);", raw, re.IGNORECASE | re.DOTALL)
        if t_match:
            for item in t_match.group(1).split(","):
                parts = item.strip().split()
                if len(parts) >= 2:
                    trans_map[parts[0].strip()] = parts[1].strip().strip("'\"")
        tree_matches = re.findall(r"tree\s+\S+\s*=\s*(?:\[[^\]]*\]\s*)?(\(.*?;)", raw, re.IGNORECASE | re.DOTALL)
        if not tree_matches:
            raise ValueError("No tree string found inside NEXUS file {}".format(tree_path))
        nwk = tree_matches[0]
        root = parse_newick(nwk)
        if trans_map:
            def _remap(node):
                if not node.children and node.name in trans_map:
                    node.name = trans_map[node.name]
                for ch in node.children:
                    _remap(ch)
            _remap(root)
        return root
    return parse_newick(raw)


def collect_splits(root):
    """Return all taxa set and dict mapping canonical unrooted split -> (support_label, branch_length)."""
    all_leaves = set()

    def _get_leaves(node):
        if not node.children:
            all_leaves.add(node.name)
            return {node.name}
        leaves = set()
        for ch in node.children:
            leaves |= _get_leaves(ch)
        return leaves

    _get_leaves(root)
    splits = {}

    def _walk(node):
        if not node.children:
            return {node.name}
        leaves = set()
        for ch in node.children:
            leaves |= _walk(ch)
        comp = all_leaves - leaves
        if len(leaves) >= 2 and len(comp) >= 2:
            # Canonical representation: smaller bipartition (tie-broken lexicographically)
            if len(leaves) < len(comp):
                canon = frozenset(leaves)
            elif len(comp) < len(leaves):
                canon = frozenset(comp)
            else:
                canon = frozenset(leaves) if sorted(leaves)[0] < sorted(comp)[0] else frozenset(comp)
            splits[canon] = (node.name, node.length)
        return leaves

    _walk(root)
    return all_leaves, splits


def compare_ml_and_bayesian(ml_tree_path, mb_tree_path, out_tsv):
    ml_root = extract_newick_from_file(ml_tree_path)
    mb_root = extract_newick_from_file(mb_tree_path)

    ml_leaves, ml_splits = collect_splits(ml_root)
    mb_leaves, mb_splits = collect_splits(mb_root)
    if ml_leaves != mb_leaves:
        raise ValueError("Taxon mismatch between ML and Bayesian trees.")

    shared_splits = set(ml_splits.keys()) & set(mb_splits.keys())
    ml_only = set(ml_splits.keys()) - set(mb_splits.keys())
    mb_only = set(mb_splits.keys()) - set(ml_splits.keys())
    rf_dist = len(ml_only) + len(mb_only)
    max_rf = len(ml_splits) + len(mb_splits)
    norm_rf = rf_dist / float(max_rf) if max_rf > 0 else 0.0

    # Define focal clades of biological interest
    dk_set = {"DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18"}
    kb_core_set = {"KB1", "KB3", "KB5", "KB6", "KB8", "KB13", "KB15"}
    kb_all_set = kb_core_set | {"KB7"}
    berau_all_set = dk_set | kb_all_set
    malb_core_set = {"Mastigias_albipunctata_PP763744", "Mastigias_albipunctata_OZ363923", "Mastigias_papua_OZ025288"}
    malb_or_set = malb_core_set | {"Mastigias_sp_OR400204"}

    focal_clades = [
        ("Berau Marine Lakes Clade (DK + KB, n=16)", berau_all_set),
        ("Kuku Lake Monophyletic Clade (DK, n=8)", dk_set),
        ("Kakaban Lake Core Subclade (KB excl. KB7, n=7)", kb_core_set),
        ("Kakaban Lake Total Clade (KB incl. KB7, n=8)", kb_all_set),
        ("Berau excl. KB7 (DK + Core KB, n=15)", dk_set | kb_core_set),
        ("Kuku Lake Subclade (DK6, DK8, DK15, DK18)", {"DK6", "DK8", "DK15", "DK18"}),
        ("Kakaban Quartet (KB3, KB6, KB8, KB15)", {"KB3", "KB6", "KB8", "KB15"}),
        ("Kakaban Pair (KB1, KB5)", {"KB1", "KB5"}),
        ("M. albipunctata Core (PP763744, OZ363923, OZ025288)", malb_core_set),
        ("M. albipunctata + Mastigias sp. OR400204", malb_or_set),
    ]

    def to_canon(taxa_sub):
        comp = ml_leaves - taxa_sub
        if len(taxa_sub) < len(comp):
            return frozenset(taxa_sub)
        if len(comp) < len(taxa_sub):
            return frozenset(comp)
        return frozenset(taxa_sub) if sorted(taxa_sub)[0] < sorted(comp)[0] else frozenset(comp)

    rows = []
    for label, cset in focal_clades:
        canon = to_canon(cset)
        in_ml = canon in ml_splits
        in_mb = canon in mb_splits
        ml_sup, ml_len = ml_splits[canon] if in_ml else ("Absent", 0.0)
        mb_sup, mb_len = mb_splits[canon] if in_mb else ("Absent", 0.0)
        rows.append({
            "Clade_or_Bipartition": label,
            "In_ML_Tree": "Yes" if in_ml else "No",
            "ML_Support_SHaLRT_UFBoot": ml_sup if ml_sup else "Root/Unlabeled",
            "ML_Stem_Branch_Length": "{:.6f}".format(ml_len) if in_ml else "NA",
            "In_Bayesian_Tree": "Yes" if in_mb else "No",
            "Bayesian_Posterior_Prob": mb_sup if mb_sup else "Root/Unlabeled",
            "Bayesian_Stem_Branch_Length": "{:.6f}".format(mb_len) if in_mb else "NA",
        })

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print("Topological Congruence Summary (IQ-TREE ML vs. MrBayes Consensus):")
    print("  Total Taxa: {}".format(len(ml_leaves)))
    print("  ML Internal Splits: {} | Bayesian Internal Splits: {} | Shared Splits: {}".format(
        len(ml_splits), len(mb_splits), len(shared_splits)
    ))
    print("  Robinson-Foulds (RF) Distance: {} / {} (Normalized RF = {:.4f})".format(rf_dist, max_rf, norm_rf))
    print("Wrote clade comparison table: {}".format(out_tsv))


def main():
    parser = argparse.ArgumentParser(description="MrBayes preparation and ML vs. Bayesian comparison.")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_prep = sub.add_parser("prepare")
    p_prep.add_argument(
        "--supermatrix",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2_22taxa/Mastigias_22taxa_13PCG_2rRNA.supermatrix.fasta"),
    )
    p_prep.add_argument(
        "--best-scheme",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2_22taxa/Mastigias_22taxa_rooted_ML.best_scheme.nex"),
    )
    p_prep.add_argument(
        "--out-nex",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/mrbayes_22taxa/Mastigias_22taxa_mrbayes.nex"),
    )
    p_prep.add_argument("--ngen", type=int, default=2000000)

    p_comp = sub.add_parser("compare")
    p_comp.add_argument(
        "--ml-tree",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2_22taxa/Mastigias_22taxa_rooted_ML.treefile"),
    )
    p_comp.add_argument(
        "--mb-tree",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/mrbayes_22taxa/Mastigias_22taxa_mrbayes.con.tre"),
    )
    p_comp.add_argument(
        "--out-tsv",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/mrbayes_22taxa/ml_vs_bayesian_topology_comparison.tsv"),
    )

    args = parser.parse_args()
    if args.cmd == "prepare":
        prepare_mrbayes_nexus(args.supermatrix, args.best_scheme, args.out_nex, ngen=args.ngen)
    elif args.cmd == "compare":
        compare_ml_and_bayesian(args.ml_tree, args.mb_tree, args.out_tsv)


if __name__ == "__main__":
    main()
