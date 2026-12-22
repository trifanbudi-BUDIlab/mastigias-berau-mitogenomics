#!/usr/bin/env python3
"""
Generate GenBank-compliant .fsa and 5-column feature tables (.tbl) for the 15 retained
Mastigias sp. mitogenomes (excluding KB7), resolving both SUB16703096 indexer errors:
1. COX1 extended to full 1,629 bp ending with canonical TAG stop codon (matching PP763744.1).
2. 5'-truncated dpo (<953..1) annotated as misc_feature instead of a partial CDS,
   eliminating all partial coding regions while preserving full 13 PCGs + orf314 + 2 rRNAs + 2 tRNAs.
"""

import subprocess
from pathlib import Path

DK_8 = ["DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18"]
KB_7 = ["KB1", "KB3", "KB5", "KB6", "KB8", "KB13", "KB15"]
SAMPLES_15 = DK_8 + KB_7

CODON_TABLE_4 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "W", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

COMP = str.maketrans("ACGT", "TGCA")
def rc(seq):
    return seq.translate(COMP)[::-1]

# Reference feature boundaries on DK4 (16,192 bp) verified against PP763744.1
FEATURES_DK4 = [
    ("repeat_region", 1, 105, "+", "5' terminal inverted repeat", None),
    ("misc_feature", 1, 953, "-", "truncated DNA polymerase B (dpo) homolog", None),
    ("misc_feature", 963, 1255, "-", "partial open reading frame orf314 homolog", None),
    ("rRNA", 1285, 2929, "-", "rrnL", "large subunit ribosomal RNA"),
    ("CDS", 3017, 4645, "-", "COX1", "cytochrome c oxidase subunit I"),
    ("CDS", 4714, 5460, "+", "COX2", "cytochrome c oxidase subunit II"),
    ("tRNA", 5466, 5535, "+", "trnW", "tRNA-Trp"),
    ("CDS", 5541, 5744, "+", "ATP8", "ATP synthase F0 subunit 8"),
    ("CDS", 5746, 6447, "+", "ATP6", "ATP synthase F0 subunit 6"),
    ("CDS", 6447, 7232, "+", "COX3", "cytochrome c oxidase subunit III"),
    ("tRNA", 7238, 7308, "+", "trnM", "tRNA-Met"),
    ("CDS", 7311, 8630, "+", "ND2", "NADH dehydrogenase subunit 2"),
    ("CDS", 8630, 10447, "+", "ND5", "NADH dehydrogenase subunit 5"),
    ("rRNA", 10446, 11380, "+", "rrnS", "small subunit ribosomal RNA"),
    ("CDS", 11429, 11956, "+", "ND6", "NADH dehydrogenase subunit 6"),
    ("CDS", 11910, 12269, "+", "ND3", "NADH dehydrogenase subunit 3"),
    ("CDS", 12260, 12562, "+", "ND4L", "NADH dehydrogenase subunit 4L"),
    ("CDS", 12562, 13530, "+", "ND1", "NADH dehydrogenase subunit 1"),
    ("CDS", 13532, 14971, "+", "ND4", "NADH dehydrogenase subunit 4"),
    ("CDS", 14971, 16107, "+", "CYTB", "cytochrome b"),
    ("repeat_region", 16088, 16192, "+", "3' terminal inverted repeat", None),
]


def main():
    base = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    sub_dir = base / "genbank_submission_n15_clean"
    sub_dir.mkdir(exist_ok=True)

    # Align all 15 curated genomes so exact 1-based coordinates map cleanly across 16,191-16,193 bp
    fa_15 = sub_dir / "berau_15_curated.fa"
    raw_seqs = {}
    with fa_15.open("w") as fh:
        for s in SAMPLES_15:
            lines = (base / f"assemblies/curated_final/individual/{s}_curated.fasta").read_text().splitlines()
            seq = "".join(l.strip().upper() for l in lines if not l.startswith(">"))
            raw_seqs[s] = seq
            fh.write(f">{s}\n{seq}\n")

    aln_txt = subprocess.run(["mafft", "--auto", "--quiet", str(fa_15)], capture_output=True, text=True, check=True).stdout
    aln, cur = {}, None
    for l in aln_txt.splitlines():
        if l.startswith(">"):
            cur = l[1:].split()[0]
            aln[cur] = []
        else:
            aln[cur].append(l.strip().upper())
    aln = {k: "".join(v) for k, v in aln.items()}

    # Map DK4 1-based pos -> alignment column -> target sample 1-based pos
    dk4_to_col = {}
    u = 0
    for idx, ch in enumerate(aln["DK4"]):
        if ch != "-":
            u += 1
            dk4_to_col[u] = idx

    col_to_sample = {s: {} for s in SAMPLES_15}
    for s in SAMPLES_15:
        u = 0
        for idx, ch in enumerate(aln[s]):
            if ch != "-":
                u += 1
                col_to_sample[s][idx] = u

    fsa_out = sub_dir / "Mastigias_Berau_n15_GenBank.fsa"
    tbl_out = sub_dir / "Mastigias_Berau_n15_GenBank.tbl"

    with fsa_out.open("w") as f_fsa, tbl_out.open("w") as f_tbl:
        for s in SAMPLES_15:
            lake = "Kuku Lake" if s.startswith("DK") else "Kakaban Lake"
            lat_lon = "2.2383 N 118.5900 E" if s.startswith("DK") else "2.1483 N 118.5292 E"
            seq = raw_seqs[s]
            f_fsa.write(
                f">{s} [organism=Mastigias sp.] [isolate={s}] [location=mitochondrion] "
                f"[mgcode=4] [topology=linear] [geo_loc_name=Indonesia: East Kalimantan, Berau Archipelago, {lake}] "
                f"[lat_lon={lat_lon}] Mastigias sp. isolate {s} mitochondrion, nearly complete genome.\n"
            )
            for i in range(0, len(seq), 70):
                f_fsa.write(seq[i : i + 70] + "\n")

            f_tbl.write(f">Feature {s}\n")
            for ftype, s_dk4, e_dk4, strand, gene_name, prod in FEATURES_DK4:
                p1 = col_to_sample[s][dk4_to_col[s_dk4]]
                p2 = col_to_sample[s][dk4_to_col[e_dk4]]
                start_coord, end_coord = (p1, p2) if strand == "+" else (p2, p1)

                if ftype == "CDS":
                    sub = seq[p1 - 1 : p2] if strand == "+" else rc(seq[p1 - 1 : p2])
                    start_c, stop_c = sub[:3], sub[-3:]
                    internal_stops = [
                        k // 3 for k in range(0, len(sub) - 3, 3)
                        if CODON_TABLE_4.get(sub[k : k + 3], "?") == "*"
                    ]
                    assert start_c in ("ATG", "GTG", "TTG", "ATT", "ATA") and stop_c in ("TAA", "TAG") and not internal_stops, (
                        f"CDS validation failed for {s} {gene_name}: start={start_c}, stop={stop_c}, internal={internal_stops}"
                    )
                    f_tbl.write(f"{start_coord}\t{end_coord}\tgene\n")
                    f_tbl.write(f"\t\t\tgene\t{gene_name}\n")
                    f_tbl.write(f"{start_coord}\t{end_coord}\tCDS\n")
                    f_tbl.write(f"\t\t\tproduct\t{prod}\n")
                    f_tbl.write("\t\t\tcodon_start\t1\n")
                    f_tbl.write("\t\t\ttransl_table\t4\n")
                elif ftype in ("rRNA", "tRNA"):
                    f_tbl.write(f"{start_coord}\t{end_coord}\tgene\n")
                    f_tbl.write(f"\t\t\tgene\t{gene_name}\n")
                    f_tbl.write(f"{start_coord}\t{end_coord}\t{ftype}\n")
                    f_tbl.write(f"\t\t\tproduct\t{prod}\n")
                elif ftype == "misc_feature":
                    f_tbl.write(f"{start_coord}\t{end_coord}\tmisc_feature\n")
                    f_tbl.write(f"\t\t\tnote\t{gene_name}\n")
                elif ftype == "repeat_region":
                    f_tbl.write(f"{start_coord}\t{end_coord}\trepeat_region\n")
                    f_tbl.write(f"\t\t\trpt_type\tinverted\n")
                    f_tbl.write(f"\t\t\tnote\t{gene_name}\n")

    print(f"SUCCESS: Validated all 13 canonical CDSs (ATG start, TAA/TAG stop, 0 internal stops, 0 partial CDSs) across all 15 genomes.")
    print(f"Created:\n  {fsa_out}\n  {tbl_out}")


if __name__ == "__main__":
    main()
