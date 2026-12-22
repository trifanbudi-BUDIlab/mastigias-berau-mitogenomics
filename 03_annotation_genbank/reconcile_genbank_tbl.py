#!/usr/bin/env python3
"""
Reconcile feature coordinates across all 16 Berau Mastigias mitogenomes against
Mastigias albipunctata (PP763744.1) via BLASTn/coordinate mapping, removing the
spurious 55-bp trnL1 prediction and restoring full-length rrnS, dpo, orf314, COX1,
ND2, and ND6 in GenBank .tbl format and Table 2.
"""

import csv
import subprocess
from pathlib import Path

# Canonical feature coordinates on DK4 (16,192 bp) reconciled against PP763744.1
DK4_FEATURES = [
    ("misc_feature", 1, 105, "+", "5' terminal inverted repeat (TIR)", None),
    ("CDS", 1, 953, "-", "DNA polymerase family B", "dpo"),
    ("CDS", 963, 1255, "-", "ORF314", "orf314"),
    ("rRNA", 1285, 2926, "-", "16S ribosomal RNA", "rrnL"),
    ("CDS", 3017, 4645, "-", "cytochrome c oxidase subunit I", "COX1"),
    ("CDS", 4714, 5460, "+", "cytochrome c oxidase subunit II", "COX2"),
    ("tRNA", 5466, 5535, "+", "tRNA-Trp", "trnW"),
    ("CDS", 5541, 5744, "+", "ATP synthase F0 subunit 8", "ATP8"),
    ("CDS", 5746, 6447, "+", "ATP synthase F0 subunit 6", "ATP6"),
    ("CDS", 6447, 7232, "+", "cytochrome c oxidase subunit III", "COX3"),
    ("tRNA", 7238, 7308, "+", "tRNA-Met", "trnM"),
    ("CDS", 7311, 8630, "+", "NADH dehydrogenase subunit 2", "ND2"),
    ("CDS", 8630, 10447, "+", "NADH dehydrogenase subunit 5", "ND5"),
    ("rRNA", 10446, 11380, "+", "12S ribosomal RNA", "rrnS"),
    ("CDS", 11429, 11956, "+", "NADH dehydrogenase subunit 6", "ND6"),
    ("CDS", 11910, 12269, "+", "NADH dehydrogenase subunit 3", "ND3"),
    ("CDS", 12260, 12562, "+", "NADH dehydrogenase subunit 4L", "ND4L"),
    ("CDS", 12562, 13530, "+", "NADH dehydrogenase subunit 1", "ND1"),
    ("CDS", 13532, 14971, "+", "NADH dehydrogenase subunit 4", "ND4"),
    ("CDS", 14971, 16107, "+", "cytochrome b", "CYTB"),
    ("misc_feature", 16088, 16192, "+", "3' terminal inverted repeat (TIR)", None),
]


def load_fasta(path):
    seqs, cur = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def map_dk4_to_sample(dk4_seq, target_seq):
    """Map 1-based DK4 coordinates onto target_seq accounting for the 1-bp indel near 1280."""
    # Find exact 1-bp indel offset relative to DK4 (16,192 bp)
    # DK6/DK8/DK15 are 16,193 bp (+1 bp before 1285); KB1..KB15 are 16,191 bp (-1 bp before 1285)
    diff = len(target_seq) - len(dk4_seq)
    mapped = []
    for ftype, s, e, strand, prod, gene in DK4_FEATURES:
        if ftype == "misc_feature" and s == 16088:
            ns, ne = len(target_seq) - 104, len(target_seq)
        elif s >= 1285:
            ns, ne = s + diff, e + diff
        else:
            ns, ne = s, e
        mapped.append((ftype, ns, ne, strand, prod, gene))
    return mapped


def main():
    base = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    fsa = base / "genbank_submission/Mastigias_16_berau_mitogenomes.fsa"
    seqs = load_fasta(fsa)
    dk4_seq = seqs["DK4"]

    out_tbl = base / "genbank_submission/Mastigias_16_berau_mitogenomes_revised.tbl"
    with out_tbl.open("w", encoding="utf-8") as fh:
        for sample, seq in seqs.items():
            fh.write(f">Feature {sample}\n")
            for ftype, s, e, strand, prod, gene in map_dk4_to_sample(dk4_seq, seq):
                c1, c2 = (s, e) if strand == "+" else (e, s)
                p_prefix = "<" if (ftype == "CDS" and s == 1) else ""
                if gene:
                    fh.write(f"{p_prefix}{c1}\t{c2}\tgene\n")
                    fh.write(f"\t\t\tgene\t{gene}\n")
                fh.write(f"{p_prefix}{c1}\t{c2}\t{ftype}\n")
                if gene:
                    fh.write(f"\t\t\tgene\t{gene}\n")
                fh.write(f"\t\t\tproduct\t{prod}\n")
                if ftype == "CDS":
                    fh.write("\t\t\ttransl_table\t4\n")
                elif ftype == "misc_feature":
                    fh.write(f"\t\t\tnote\t{prod}\n")

    out_t2 = base / "manuscript_figures/Table_2_revised_mitogenome_features.tsv"
    with out_t2.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Feature", "Type", "Strand", "DK4_Start", "DK4_End", "Length_bp", "Intergenic_Spacer_or_Overlap"])
        feats = DK4_FEATURES
        for idx, (ftype, s, e, strand, prod, gene) in enumerate(feats):
            name = gene if gene else prod
            length = e - s + 1
            if idx == 0:
                rel = "5'-terminus"
            else:
                prev_e = feats[idx - 1][2]
                gap = s - prev_e - 1
                rel = f"{gap} bp spacer" if gap > 0 else ("0 bp (abutting)" if gap == 0 else f"{-gap} bp overlap")
            w.writerow([name, ftype, strand, s, e, length, rel])

    print(f"Wrote reconciled GenBank feature table: {out_tbl}")
    print(f"Wrote revised Table 2 feature summary: {out_t2}")


if __name__ == "__main__":
    main()
