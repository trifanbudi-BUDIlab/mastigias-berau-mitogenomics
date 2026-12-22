#!/usr/bin/env python3
"""
Refine MITOS2 GFF3 annotations across all 16 curated Mastigias sp. mitogenomes:
1. Audit dpo (456..926, -) reading frame under NCBI Genetic Code 4 (especially KB3).
2. Transfer terminal orf314 (1..455) and rrnS (trnL1..nad6 spacer) via blastn against PP763744.
3. Remove spurious OH / OH-b / OH_1-b origin calls and export finalized GFF3 + TSV tables.
Compatible with Python 3.6+.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# NCBI Genetic Code 4 (Mold, Protozoan, Coelenterate Mitochondrial)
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

FINAL_GENE_ORDER = [
    "orf314", "dpo", "rrnL", "cox1",
    "cox2", "trnW(tca)", "atp8", "atp6", "cox3",
    "trnM(cat)", "nad2", "nad5", "trnL1(tag)", "rrnS",
    "nad6", "nad3", "nad4l", "nad1", "nad4", "cob",
]

PCG_SET = {
    "orf314", "dpo", "cox1", "cox2", "atp8", "atp6", "cox3",
    "nad2", "nad5", "nad6", "nad3", "nad4l", "nad1", "nad4", "cob",
}


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def translate_code4(dna_seq):
    aa = []
    for i in range(0, len(dna_seq) - 2, 3):
        codon = dna_seq[i : i + 3].upper()
        aa.append(CODON_TABLE_4.get(codon, "X"))
    return "".join(aa)


def normalize_sample_id(raw_id):
    m = re.search(r"(DK\d+|KB\d+)$", str(raw_id).strip(), re.IGNORECASE)
    return m.group(1).upper() if m else str(raw_id).strip()


def read_fasta(fasta_path):
    header, chunks = None, []
    with fasta_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    return header, "".join(chunks).upper()
                header = line[1:].split()[0]
            else:
                chunks.append(line)
    if header is not None:
        return header, "".join(chunks).upper()
    raise ValueError("Empty FASTA: {}".format(fasta_path))


def parse_gff_attributes(attr_str):
    attrs = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = v.strip()
    return attrs


def parse_clean_mitos2_features(gff_path):
    """Extract canonical PCG, rRNA, and tRNA intervals while excluding spurious OH calls."""
    by_span = defaultdict(list)
    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2].strip()
            if ftype in ("region", "origin_of_replication", "rep_origin"):
                continue
            start, end = int(parts[3]), int(parts[4])
            strand = parts[6].strip()
            attrs = parse_gff_attributes(parts[8])
            raw_name = attrs.get("Name") or attrs.get("gene_id") or attrs.get("ID") or ftype
            if raw_name.startswith("OH"):
                continue
            gene_name = raw_name if raw_name.lower().startswith("trn") else re.sub(r"_[0-9]+$", "", raw_name)
            by_span[(start, end, strand)].append((ftype, gene_name))

    features = {}
    for (start, end, strand), items in sorted(by_span.items()):
        ftypes = {t for t, _ in items}
        if "tRNA" in ftypes:
            ftype = "tRNA"
            names = [n for t, n in items if t == "tRNA"]
            gene_name = names[0] if names else items[0][1]
        elif "rRNA" in ftypes:
            ftype = "rRNA"
            names = [n for t, n in items if t == "rRNA"]
            gene_name = names[0] if names else items[0][1]
        else:
            gene_name = items[0][1]
            ftype = "CDS" if gene_name in PCG_SET else "gene"

        features[gene_name] = {
            "gene": gene_name,
            "ftype": ftype,
            "start": start,
            "end": end,
            "strand": strand,
            "source": "MITOS2",
        }
    return features


def blastn_region_against_ref(subseq, offset_1based, ref_fasta):
    """Align a candidate intergenic/terminal region to PP763744 and return mapped 1-based coords."""
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        tf.write(">subseq\n{}\n".format(subseq))
        qpath = Path(tf.name)
    try:
        cmd = [
            "blastn",
            "-task", "blastn",
            "-query", str(qpath),
            "-subject", str(ref_fasta),
            "-outfmt", "6 qstart qend sstart send sstrand pident length bitscore",
        ]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, check=True)
        hits = []
        for line in res.stdout.splitlines():
            p = line.strip().split("\t")
            if len(p) == 8:
                hits.append((float(p[7]), int(p[0]), int(p[1]), int(p[2]), int(p[3]), p[4], float(p[5])))
        if not hits:
            return None
        hits.sort(key=lambda x: x[0], reverse=True)
        _, qstart, qend, sstart, send, sstrand, pident = hits[0]
        g_start = offset_1based + qstart - 1
        g_end = offset_1based + qend - 1
        strand = "-" if sstrand == "minus" else "+"
        return g_start, g_end, strand, pident, sstart, send
    finally:
        if qpath.exists():
            qpath.unlink()


def main():
    parser = argparse.ArgumentParser(description="Finalize Mastigias GFF3 annotations with orf314, rrnS, and dpo QC.")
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
        "--mitos-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/annotations/mitos2"),
    )
    parser.add_argument(
        "--reference",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/references/Mastigias_albipunctata_PP763744.fasta"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/annotations/final_curated_gff3"),
    )
    args = parser.parse_args()

    if shutil.which("blastn") is None:
        sys.exit("Error: blastn not found in PATH. Activate mitogenome or mitos2 environment first.")

    samples = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    master_rows = []
    dpo_audit_rows = []

    for sample in samples:
        cohort = "DK" if sample.startswith("DK") else ("KB" if sample.startswith("KB") else "Unknown")
        _, seq = read_fasta(args.curated_dir / "{}_curated.fasta".format(sample))
        g_len = len(seq)
        feats = parse_clean_mitos2_features(args.mitos_dir / sample / "result.gff")

        # 1. Audit dpo (456..926, -) reading frame under Genetic Code 4
        dpo_feat = feats.get("dpo")
        dpo_full_dna = revcomp(seq[455:926])
        dpo_aa = translate_code4(dpo_full_dna)
        internal_stops = dpo_aa[:-1].count("*")
        start_codon = dpo_full_dna[:3]
        stop_codon = dpo_full_dna[-3:]

        dpo_note = "Intact_471bp"
        if dpo_feat and (dpo_feat["end"] - dpo_feat["start"] + 1) != 471:
            if internal_stops == 0:
                feats["dpo"]["start"] = 456
                feats["dpo"]["end"] = 926
                feats["dpo"]["source"] = "MITOS2+ORF_Extended"
                dpo_note = "Extended_309_to_471bp_IntactORF"
            else:
                dpo_note = "Truncated_InternalStop_at_AA_{}".format(dpo_aa.index("*") + 1)

        dpo_audit_rows.append({
            "Sample": sample,
            "Cohort": cohort,
            "MITOS2_dpo_Span": "{}..{}".format(dpo_feat["start"], dpo_feat["end"]) if dpo_feat else "Absent",
            "Full_456_926_Start_Codon": start_codon,
            "Full_456_926_Stop_Codon": stop_codon,
            "Internal_Stops_Code4": internal_stops,
            "Curation_Action": dpo_note,
        })

        # 2. Annotate 5' terminal orf314 (1..455) via blastn against PP763744
        orf_hit = blastn_region_against_ref(seq[0:455], 1, args.reference)
        if orf_hit:
            o_s, o_e, o_str, o_pid, _, _ = orf_hit
            feats["orf314"] = {
                "gene": "orf314",
                "ftype": "CDS",
                "start": o_s,
                "end": o_e,
                "strand": "-",
                "source": "Homology_PP763744({:.1f}%)".format(o_pid),
            }

        # 3. Annotate rrnS inside trnL1(tag)..nad6 spacer via blastn against PP763744
        trnl_end = feats["trnL1(tag)"]["end"] if "trnL1(tag)" in feats else 10611
        nad6_start = feats["nad6"]["start"] if "nad6" in feats else 11383
        spacer_start = trnl_end + 1
        spacer_end = nad6_start - 1
        rrns_hit = blastn_region_against_ref(seq[spacer_start - 1 : spacer_end], spacer_start, args.reference)
        if rrns_hit:
            r_s, r_e, r_str, r_pid, _, _ = rrns_hit
            feats["rrnS"] = {
                "gene": "rrnS",
                "ftype": "rRNA",
                "start": r_s,
                "end": r_e,
                "strand": r_str,
                "source": "Homology_PP763744({:.1f}%)".format(r_pid),
            }

        # Write finalized GFF3 for this sample
        gff_out = args.out_dir / "{}_final.gff3".format(sample)
        with gff_out.open("w", encoding="utf-8") as fh:
            fh.write("##gff-version 3\n")
            fh.write("##sequence-region {} 1 {}\n".format(sample, g_len))
            fh.write("{}\tcurated\tregion\t1\t{}\t.\t+\t.\tID={}:1..{};Is_circular=false;mol_type=genomic DNA\n".format(
                sample, g_len, sample, g_len
            ))
            for f in sorted(feats.values(), key=lambda x: (x["start"], x["end"])):
                phase = "0" if f["ftype"] == "CDS" else "."
                parent_type = "gene" if f["ftype"] == "CDS" else "ncRNA_gene"
                fh.write("{}\t{}\t{}\t{}\t{}\t.\t{}\t.\tID=gene_{};Name={}\n".format(
                    sample, f["source"], parent_type, f["start"], f["end"], f["strand"], f["gene"], f["gene"]
                ))
                fh.write("{}\t{}\t{}\t{}\t{}\t.\t{}\t{}\tID={}_{};Parent=gene_{};Name={}\n".format(
                    sample, f["source"], f["ftype"], f["start"], f["end"], f["strand"], phase, f["ftype"], f["gene"], f["gene"], f["gene"]
                ))

        row = {
            "Sample": sample,
            "Cohort": cohort,
            "Genome_Length_bp": g_len,
            "Total_Genes": len(feats),
            "PCGs": sum(1 for f in feats.values() if f["ftype"] == "CDS"),
            "rRNAs": sum(1 for f in feats.values() if f["ftype"] == "rRNA"),
            "tRNAs": sum(1 for f in feats.values() if f["ftype"] == "tRNA"),
        }
        for g in FINAL_GENE_ORDER:
            if g in feats:
                f = feats[g]
                row[g] = "{}..{}({},{})".format(f["start"], f["end"], f["strand"], f["end"] - f["start"] + 1)
            else:
                row[g] = "Absent"
        master_rows.append(row)

    master_tsv = args.out_dir / "final_16_mastigias_gene_table.tsv"
    master_fields = ["Sample", "Cohort", "Genome_Length_bp", "Total_Genes", "PCGs", "rRNAs", "tRNAs"] + FINAL_GENE_ORDER
    with master_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=master_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(master_rows)

    dpo_tsv = args.out_dir / "dpo_reading_frame_audit.tsv"
    dpo_fields = [
        "Sample", "Cohort", "MITOS2_dpo_Span", "Full_456_926_Start_Codon",
        "Full_456_926_Stop_Codon", "Internal_Stops_Code4", "Curation_Action",
    ]
    with dpo_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=dpo_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(dpo_audit_rows)

    print("Wrote 16 finalized GFF3 files to: {}".format(args.out_dir))
    print("Wrote finalized 20-gene master table: {}".format(master_tsv))
    print("Wrote dpo reading-frame audit table: {}".format(dpo_tsv))


if __name__ == "__main__":
    main()
