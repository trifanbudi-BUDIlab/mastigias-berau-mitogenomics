#!/usr/bin/env python3
"""
Compute pairwise p-distances and Kimura 2-parameter (K2P) distances across the
22-taxon Mastigias + Cephea dataset, evaluate intra- and inter-lake population
genetics (Hd, Pi, Watterson's theta, Tajima's D, Dxy, Da, Hudson's Fst) between
Kuku Lake (DK) and Kakaban Lake (KB), and map every SNP and indel to exact
1-based genome coordinates and annotated loci.
Compatible with Python 3.6+.
"""

import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
VALID_BASES = {"A", "C", "G", "T"}


def normalize_sample_id(raw_id):
    m = re.search(r"(DK\d+|KB\d+)$", str(raw_id).strip(), re.IGNORECASE)
    return m.group(1).upper() if m else str(raw_id).strip()


def read_multi_fasta(fasta_path):
    seqs = {}
    order = []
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


def classify_taxon_22(taxon):
    if re.match(r"^DK\d+$", taxon):
        return "Kuku_Lake_DK"
    if re.match(r"^KB\d+$", taxon):
        return "Kakaban_Lake_KB"
    if taxon in ("Mastigias_albipunctata_PP763744", "Mastigias_albipunctata_OZ363923", "Mastigias_papua_OZ025288"):
        return "M_albipunctata_clade"
    if taxon == "Mastigias_sp_OR400204":
        return "Mastigias_sp_OR400204"
    if taxon == "Mastigias_papua_OQ695499":
        return "M_papua_OQ695499"
    if taxon == "Cephea_cephea_PP763743":
        return "Cephea_cephea_outgroup"
    return "Other"


def pairwise_p_and_k2p(seq1, seq2):
    valid = 0
    ts = 0
    tv = 0
    for b1, b2 in zip(seq1, seq2):
        if b1 in VALID_BASES and b2 in VALID_BASES:
            valid += 1
            if b1 != b2:
                if (b1, b2) in TRANSITIONS:
                    ts += 1
                else:
                    tv += 1
    if valid == 0:
        return 0, 0, 0, float("nan"), float("nan")
    diffs = ts + tv
    p_dist = diffs / float(valid)
    P = ts / float(valid)
    Q = tv / float(valid)
    term1 = 1.0 - 2.0 * P - Q
    term2 = 1.0 - 2.0 * Q
    if term1 <= 0.0 or term2 <= 0.0:
        k2p = float("nan")
    else:
        k2p = -0.5 * math.log(term1) - 0.25 * math.log(term2)
    return valid, ts, tv, p_dist, k2p


def calc_single_pop_stats(seqs_dict, taxa_list):
    """Compute n, valid sites, S, parsimony-informative sites, h, Hd, Pi, theta_W, and Tajima's D."""
    n = len(taxa_list)
    aln_len = len(seqs_dict[taxa_list[0]])

    # Retain columns with unambiguous A/C/G/T across all taxa in the subset
    valid_cols = []
    for pos in range(aln_len):
        col = [seqs_dict[t][pos] for t in taxa_list]
        if all(b in VALID_BASES for b in col):
            valid_cols.append(col)

    L = len(valid_cols)
    S = 0
    pi_sites = 0
    for col in valid_cols:
        counts = Counter(col)
        if len(counts) >= 2:
            S += 1
            if sum(1 for c in counts.values() if c >= 2) >= 2:
                pi_sites += 1

    # Haplotypes on unambiguous columns
    hap_seqs = ["".join(col[i] for col in valid_cols) for i in range(n)]
    hap_counts = Counter(hap_seqs)
    h = len(hap_counts)
    if n > 1:
        sum_p2 = sum((c / float(n)) ** 2 for c in hap_counts.values())
        Hd = (n / float(n - 1)) * (1.0 - sum_p2)
    else:
        Hd = 0.0

    # Average pairwise differences (k = total diffs, Pi = k / L)
    pair_diffs = []
    for i in range(n):
        for j in range(i + 1, n):
            d = sum(1 for a, b in zip(hap_seqs[i], hap_seqs[j]) if a != b)
            pair_diffs.append(d)
    k = sum(pair_diffs) / float(len(pair_diffs)) if pair_diffs else 0.0
    Pi = k / float(L) if L > 0 else 0.0

    a1 = sum(1.0 / i for i in range(1, n))
    a2 = sum(1.0 / (i * i) for i in range(1, n))
    theta_W = (S / a1) / float(L) if (L > 0 and a1 > 0) else 0.0

    if S == 0 or n < 4:
        tajima_D = float("nan")
    else:
        b1 = (n + 1.0) / (3.0 * (n - 1.0))
        b2 = (2.0 * (n * n + n + 3.0)) / (9.0 * n * (n - 1.0))
        c1 = b1 - (1.0 / a1)
        c2 = b2 - ((n + 2.0) / (a1 * n)) + (a2 / (a1 * a1))
        e1 = c1 / a1
        e2 = c2 / (a1 * a1 + a2)
        var_d = e1 * S + e2 * S * (S - 1.0)
        tajima_D = (k - (S / a1)) / math.sqrt(var_d) if var_d > 0 else float("nan")

    return {
        "n": n,
        "Unambiguous_Sites_bp": L,
        "Segregating_Sites_S": S,
        "Parsimony_Informative_Sites": pi_sites,
        "Haplotypes_h": h,
        "Haplotype_Diversity_Hd": Hd,
        "Nucleotide_Diversity_Pi": Pi,
        "Watterson_Theta_W": theta_W,
        "Tajimas_D": tajima_D,
    }


def calc_between_pop_stats(seqs_dict, pop1_taxa, pop2_taxa):
    """Compute fixed differences Sf, Dxy, net divergence Da, and Hudson's Fst."""
    all_taxa = pop1_taxa + pop2_taxa
    aln_len = len(seqs_dict[all_taxa[0]])

    valid_indices = [
        pos for pos in range(aln_len)
        if all(seqs_dict[t][pos] in VALID_BASES for t in all_taxa)
    ]
    L = len(valid_indices)

    fixed_diffs = 0
    shared_polys = 0
    for pos in valid_indices:
        a1 = {seqs_dict[t][pos] for t in pop1_taxa}
        a2 = {seqs_dict[t][pos] for t in pop2_taxa}
        if len(a1) == 1 and len(a2) == 1 and a1 != a2:
            fixed_diffs += 1
        elif len(a1) >= 2 and len(a2) >= 2 and (a1 & a2):
            shared_polys += 1

    # Within-population Pi on the shared valid site mask
    def mean_pi_subset(sub_taxa):
        diffs = []
        for i in range(len(sub_taxa)):
            for j in range(i + 1, len(sub_taxa)):
                d = sum(1 for pos in valid_indices if seqs_dict[sub_taxa[i]][pos] != seqs_dict[sub_taxa[j]][pos])
                diffs.append(d / float(L))
        return sum(diffs) / float(len(diffs))

    pi_1 = mean_pi_subset(pop1_taxa)
    pi_2 = mean_pi_subset(pop2_taxa)
    pi_w = 0.5 * (pi_1 + pi_2)

    between_diffs = []
    for t1 in pop1_taxa:
        for t2 in pop2_taxa:
            d = sum(1 for pos in valid_indices if seqs_dict[t1][pos] != seqs_dict[t2][pos])
            between_diffs.append(d / float(L))
    Dxy = sum(between_diffs) / float(len(between_diffs))
    Da = Dxy - pi_w
    Fst = 1.0 - (pi_w / Dxy) if Dxy > 0 else 0.0

    return {
        "Shared_Unambiguous_bp": L,
        "Fixed_Differences_Sf": fixed_diffs,
        "Shared_Polymorphisms": shared_polys,
        "Dxy": Dxy,
        "Net_Divergence_Da": Da,
        "Hudsons_Fst": Fst,
    }


def run_mafft_on_files(fasta_map, order):
    mafft_bin = shutil.which("mafft")
    if not mafft_bin:
        for bdir in [
            "/data/users/fscitfbu/miniforge3/envs/mitogenome/bin",
            "/data/users/fscitfbu/miniforge3/envs/mitos2/bin",
        ]:
            cand = Path(bdir) / "mafft"
            if cand.is_file():
                mafft_bin = str(cand)
                break
    if not mafft_bin:
        sys.exit("Error: mafft not found in PATH.")

    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        for sample in order:
            _, s = read_multi_fasta(fasta_map[sample])
            first_key = next(iter(s))
            tf.write(">{}\n{}\n".format(sample, s[first_key]))
        in_fa = Path(tf.name)

    try:
        res = subprocess.run(
            [mafft_bin, "--auto", "--quiet", str(in_fa)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
            check=True,
        )
        aligned = {}
        curr, chunks = None, []
        for line in res.stdout.splitlines():
            if line.startswith(">"):
                if curr is not None:
                    aligned[curr] = "".join(chunks).upper()
                curr = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if curr is not None:
            aligned[curr] = "".join(chunks).upper()
        return aligned
    finally:
        if in_fa.exists():
            in_fa.unlink()


def load_dk4_annotations(gff_path):
    intervals = []
    if not gff_path.is_file():
        return intervals
    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2].strip()
            if ftype not in ("CDS", "rRNA", "tRNA"):
                continue
            start, end, strand = int(parts[3]), int(parts[4]), parts[6].strip()
            attrs = dict(item.split("=", 1) for item in parts[8].split(";") if "=" in item)
            name = attrs.get("Name") or attrs.get("ID") or ftype
            intervals.append((start, end, name, ftype, strand))
    return sorted(intervals, key=lambda x: (x[0], x[1]))


def lookup_locus(dk4_pos, intervals):
    if dk4_pos is None:
        return "Insertion_Relative_to_DK4", "Indel"
    hits = [iv for iv in intervals if iv[0] <= dk4_pos <= iv[1]]
    if hits:
        names = "/".join(h[2] for h in hits)
        ftypes = "/".join(h[3] for h in hits)
        return names, ftypes
    return "Intergenic_Spacer", "NonCoding"


def fmt_num(val, digits=6):
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "NA"
    return "{:.{}f}".format(val, digits)


def main():
    parser = argparse.ArgumentParser(description="Genetic distance and population genetics analysis.")
    parser.add_argument(
        "--supermatrix",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2_22taxa/Mastigias_22taxa_13PCG_2rRNA.supermatrix.fasta"),
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/manifests/DK_KB_samples.txt"),
    )
    parser.add_argument(
        "--curated-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/assemblies/curated_final/individual"),
    )
    parser.add_argument(
        "--dk4-gff",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/annotations/final_curated_gff3/DK4_final.gff3"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/popgen_distances"),
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Pairwise p-distance and K2P distance across all 22 taxa (14,600 bp supermatrix)
    taxa_22, seqs_22 = read_multi_fasta(args.supermatrix)
    pair_rows = []
    clade_pair_buckets = {}

    for i in range(len(taxa_22)):
        for j in range(i + 1, len(taxa_22)):
            t1, t2 = taxa_22[i], taxa_22[j]
            g1, g2 = classify_taxon_22(t1), classify_taxon_22(t2)
            valid, ts, tv, p_dist, k2p = pairwise_p_and_k2p(seqs_22[t1], seqs_22[t2])
            pair_rows.append({
                "Taxon_1": t1,
                "Taxon_2": t2,
                "Clade_1": g1,
                "Clade_2": g2,
                "Sites_Compared_bp": valid,
                "Transitions_TS": ts,
                "Transversions_TV": tv,
                "Total_Substitutions": ts + tv,
                "p_Distance": fmt_num(p_dist, 6),
                "K2P_Distance": fmt_num(k2p, 6),
            })
            pair_label = "Within: {}".format(g1) if g1 == g2 else "Between: {} vs {}".format(*sorted([g1, g2]))
            clade_pair_buckets.setdefault(pair_label, []).append((p_dist, k2p))

    pair_tsv = args.out_dir / "pairwise_22taxa_p_and_K2P_distances.tsv"
    with pair_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pair_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pair_rows)

    clade_rows = []
    for label, vals in sorted(clade_pair_buckets.items()):
        p_vals = [v[0] for v in vals if not math.isnan(v[0])]
        k_vals = [v[1] for v in vals if not math.isnan(v[1])]
        p_mean = sum(p_vals) / len(p_vals)
        k_mean = sum(k_vals) / len(k_vals)
        p_sd = math.sqrt(sum((x - p_mean) ** 2 for x in p_vals) / (len(p_vals) - 1)) if len(p_vals) > 1 else 0.0
        k_sd = math.sqrt(sum((x - k_mean) ** 2 for x in k_vals) / (len(k_vals) - 1)) if len(k_vals) > 1 else 0.0
        clade_rows.append({
            "Comparison": label,
            "Pairs_n": len(vals),
            "Mean_p_Dist": fmt_num(p_mean, 6),
            "SD_p_Dist": fmt_num(p_sd, 6),
            "Min_Max_p_Dist": "{:.6f}-{:.6f}".format(min(p_vals), max(p_vals)),
            "Mean_K2P_Dist": fmt_num(k_mean, 6),
            "SD_K2P_Dist": fmt_num(k_sd, 6),
            "Min_Max_K2P_Dist": "{:.6f}-{:.6f}".format(min(k_vals), max(k_vals)),
        })

    clade_tsv = args.out_dir / "clade_divergence_summary_22taxa.tsv"
    with clade_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(clade_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(clade_rows)

    # 2. Align the 16 whole mitogenomes and profile all SNPs & indels
    samples_16 = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    dk_taxa = [s for s in samples_16 if s.startswith("DK")]
    kb_taxa = [s for s in samples_16 if s.startswith("KB")]

    fasta_map = {s: args.curated_dir / "{}_curated.fasta".format(s) for s in samples_16}
    whole_aln = run_mafft_on_files(fasta_map, samples_16)
    whole_len = len(whole_aln[samples_16[0]])

    dk4_intervals = load_dk4_annotations(args.dk4_gff)
    variant_rows = []
    dk4_cursor = 0
    kb1_cursor = 0

    for pos in range(whole_len):
        dk4_base = whole_aln["DK4"][pos]
        kb1_base = whole_aln["KB1"][pos]
        if dk4_base != "-":
            dk4_cursor += 1
        if kb1_base != "-":
            kb1_cursor += 1

        dk_alleles = Counter(whole_aln[s][pos] for s in dk_taxa)
        kb_alleles = Counter(whole_aln[s][pos] for s in kb_taxa)
        all_alleles = set(dk_alleles.keys()) | set(kb_alleles.keys())

        if len(all_alleles) <= 1:
            continue

        var_type = "Indel" if "-" in all_alleles else "SNP"
        dk_set = set(dk_alleles.keys())
        kb_set = set(kb_alleles.keys())

        if len(dk_set) == 1 and len(kb_set) == 1 and dk_set != kb_set:
            status = "Fixed_InterLake_Difference"
        elif len(dk_set) > 1 and len(kb_set) == 1:
            status = "Kuku_DK_Polymorphic"
        elif len(dk_set) == 1 and len(kb_set) > 1:
            status = "Kakaban_KB_Polymorphic"
        else:
            status = "Shared_InterLake_Polymorphism"

        dk4_coord = dk4_cursor if dk4_base != "-" else None
        kb1_coord = kb1_cursor if kb1_base != "-" else None
        locus_name, feat_type = lookup_locus(dk4_coord, dk4_intervals)

        dk_str = ",".join("{}:{}".format(k, v) for k, v in sorted(dk_alleles.items()))
        kb_str = ",".join("{}:{}".format(k, v) for k, v in sorted(kb_alleles.items()))

        variant_rows.append({
            "Alignment_Pos_1based": pos + 1,
            "DK4_Coord_1based": str(dk4_coord) if dk4_coord is not None else "GAP",
            "KB1_Coord_1based": str(kb1_coord) if kb1_coord is not None else "GAP",
            "Annotated_Locus_DK4": locus_name,
            "Feature_Category": feat_type,
            "Variant_Type": var_type,
            "Divergence_Class": status,
            "Kuku_DK_Alleles": dk_str,
            "Kakaban_KB_Alleles": kb_str,
        })

    var_tsv = args.out_dir / "berau_16_whole_mitogenome_variants.tsv"
    with var_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(variant_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(variant_rows)

    # 3. Population genetic summary table across both datasets
    pop_rows = []
    for ds_label, seq_pool in [
        ("13PCG_2rRNA_Supermatrix (14,600 bp)", seqs_22),
        ("Whole_Mitogenome_Alignment (~16.2 kb)", whole_aln),
    ]:
        for pop_label, sub_taxa in [
            ("Kuku_Lake_DK", dk_taxa),
            ("Kakaban_Lake_KB", kb_taxa),
            ("Combined_Berau_DK_KB", samples_16),
        ]:
            st = calc_single_pop_stats(seq_pool, sub_taxa)
            btw = calc_between_pop_stats(seq_pool, dk_taxa, kb_taxa) if pop_label == "Combined_Berau_DK_KB" else {}
            pop_rows.append({
                "Dataset": ds_label,
                "Population": pop_label,
                "n": st["n"],
                "Unambiguous_Sites_bp": st["Unambiguous_Sites_bp"],
                "Segregating_Sites_S": st["Segregating_Sites_S"],
                "Parsimony_Informative": st["Parsimony_Informative_Sites"],
                "Haplotypes_h": st["Haplotypes_h"],
                "Hd": fmt_num(st["Haplotype_Diversity_Hd"], 4),
                "Pi": fmt_num(st["Nucleotide_Diversity_Pi"], 6),
                "Watterson_Theta_W": fmt_num(st["Watterson_Theta_W"], 6),
                "Tajimas_D": fmt_num(st["Tajimas_D"], 4),
                "Fixed_Diffs_Sf_DK_vs_KB": btw.get("Fixed_Differences_Sf", "NA"),
                "Dxy_DK_vs_KB": fmt_num(btw.get("Dxy"), 6),
                "Da_DK_vs_KB": fmt_num(btw.get("Da"), 6),
                "Hudsons_Fst_DK_vs_KB": fmt_num(btw.get("Hudsons_Fst"), 4),
            })

    pop_tsv = args.out_dir / "population_genetics_DK_vs_KB.tsv"
    with pop_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pop_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pop_rows)

    print("Wrote 22-taxon pairwise distance table: {}".format(pair_tsv))
    print("Wrote clade divergence summary: {}".format(clade_tsv))
    print("Wrote population genetics summary: {}".format(pop_tsv))
    print("Wrote whole-mitogenome SNP/indel catalog ({} polymorphic sites): {}".format(len(variant_rows), var_tsv))


if __name__ == "__main__":
    main()
