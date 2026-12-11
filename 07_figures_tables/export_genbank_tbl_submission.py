#!/usr/bin/env python3
"""
Export NCBI GenBank 5-column feature tables (.tbl) and source-qualified FASTA
files (.fsa) for table2asn submission of all 16 curated Berau Archipelago
Mastigias sp. mitogenomes under Genetic Code 4.
Compatible with Python 3.6+.
"""

import csv
import re
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

PRODUCT_NAMES = {
    "orf314": ("orf314", "putative terminal ORF314"),
    "dpo": ("dpo", "DNA polymerase type B"),
    "cox1": ("COX1", "cytochrome c oxidase subunit I"),
    "cox2": ("COX2", "cytochrome c oxidase subunit II"),
    "atp8": ("ATP8", "ATP synthase F0 subunit 8"),
    "atp6": ("ATP6", "ATP synthase F0 subunit 6"),
    "cox3": ("COX3", "cytochrome c oxidase subunit III"),
    "nad2": ("ND2", "NADH dehydrogenase subunit 2"),
    "nad5": ("ND5", "NADH dehydrogenase subunit 5"),
    "nad6": ("ND6", "NADH dehydrogenase subunit 6"),
    "nad3": ("ND3", "NADH dehydrogenase subunit 3"),
    "nad4l": ("ND4L", "NADH dehydrogenase subunit 4L"),
    "nad1": ("ND1", "NADH dehydrogenase subunit 1"),
    "nad4": ("ND4", "NADH dehydrogenase subunit 4"),
    "cob": ("CYTB", "cytochrome b"),
    "rrnL": ("rrnL", "16S ribosomal RNA"),
    "rrnS": ("rrnS", "12S ribosomal RNA"),
    "trnW(tca)": ("trnW", "tRNA-Trp"),
    "trnM(cat)": ("trnM", "tRNA-Met"),
    "trnL1(tag)": ("trnL1", "tRNA-Leu"),
}


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def normalize_sample_id(raw_id):
    m = re.search(r"(DK\d+|KB\d+)$", str(raw_id).strip(), re.IGNORECASE)
    return m.group(1).upper() if m else str(raw_id).strip()


def read_fasta_single(fasta_path):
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
    return header, "".join(chunks).upper()


def parse_gff3(gff_path):
    feats = []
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
            s, e, strand = int(parts[3]), int(parts[4]), parts[6].strip()
            attrs = dict(item.split("=", 1) for item in parts[8].split(";") if "=" in item)
            name = attrs.get("Name") or attrs.get("ID") or ftype
            if name == "rrnL" and s == 1251 and e == 2925:
                s = 1285
            feats.append({"name": name, "ftype": ftype, "start": s, "end": e, "strand": strand})
    return sorted(feats, key=lambda x: (x["start"], x["end"]))


def build_tbl_block(sample, genome_seq, feats):
    lines = [">Feature {}".format(sample)]
    qc_notes = []

    for f in feats:
        name = f["name"]
        ftype = f["ftype"]
        s, e, strand = f["start"], f["end"], f["strand"]
        gene_sym, prod_name = PRODUCT_NAMES.get(name, (name, name))

        # Format 5' and 3' coordinates in GenBank convention (start > end on minus strand)
        if strand == "+":
            c1, c2 = str(s), str(e)
        else:
            c1, c2 = str(e), str(s)

        # Apply NCBI partial notation (< on smaller coordinate, > on larger coordinate)
        if name == "orf314":
            c1 = "<{}".format(e)
            c2 = ">{}".format(s)
            qc_notes.append("orf314:partial_5prime_3prime")
        elif name == "dpo":
            c1 = "<{}".format(e)
            c2 = ">{}".format(s)
            qc_notes.append("dpo:partial_HMM_envelope")

        lines.append("{}\t{}\tgene".format(c1, c2))
        lines.append("\t\t\tgene\t{}".format(gene_sym))

        if ftype == "CDS":
            lines.append("{}\t{}\tCDS".format(c1, c2))
            lines.append("\t\t\tproduct\t{}".format(prod_name))
            lines.append("\t\t\tcodon_start\t1")
            lines.append("\t\t\ttransl_table\t4")
            raw_len = e - s + 1
            if name not in ("orf314", "dpo") and (raw_len % 3) != 0:
                stop_pos = e if strand == "+" else s
                lines.append("\t\t\ttransl_except\t(pos:{},aa:TERM)".format(stop_pos))
                qc_notes.append("{}:TAA_stop_completed_at_{}".format(name, stop_pos))
        elif ftype == "rRNA":
            lines.append("{}\t{}\trRNA".format(c1, c2))
            lines.append("\t\t\tproduct\t{}".format(prod_name))
        elif ftype == "tRNA":
            lines.append("{}\t{}\ttRNA".format(c1, c2))
            lines.append("\t\t\tproduct\t{}".format(prod_name))

    return "\n".join(lines) + "\n", ";".join(qc_notes)


def main():
    base = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    manifest = base / "manifests/DK_KB_samples.txt"
    curated_dir = base / "assemblies/curated_final/individual"
    gff_dir = base / "annotations/final_curated_gff3"
    out_dir = base / "genbank_submission"
    ind_dir = out_dir / "individual"
    ind_dir.mkdir(parents=True, exist_ok=True)

    samples = [
        normalize_sample_id(line.split()[0])
        for line in manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    combined_fsa = []
    combined_tbl = []
    summary_rows = []

    for s in samples:
        _, gseq = read_fasta_single(curated_dir / "{}_curated.fasta".format(s))
        feats = parse_gff3(gff_dir / "{}_final.gff3".format(s))

        if s.startswith("DK"):
            lake_src = "Kuku Lake, Berau Archipelago, East Kalimantan, Indonesia"
            cohort = "Kuku_Lake_DK"
        else:
            lake_src = "Kakaban Lake, Berau Archipelago, East Kalimantan, Indonesia"
            cohort = "Kakaban_Lake_KB"

        header = (
            ">{} [organism=Mastigias sp.] [isolate={}] "
            "[isolation-source={}] [country=Indonesia: East Kalimantan, Berau Archipelago] "
            "[mol_type=genomic DNA] [location=mitochondrion] [topology=linear] [gcode=4]"
        ).format(s, s, lake_src)

        wrapped_seq = "\n".join(gseq[i : i + 80] for i in range(0, len(gseq), 80))
        fsa_block = "{}\n{}\n".format(header, wrapped_seq)
        tbl_block, qc_str = build_tbl_block(s, gseq, feats)

        (ind_dir / "{}.fsa".format(s)).write_text(fsa_block, encoding="utf-8")
        (ind_dir / "{}.tbl".format(s)).write_text(tbl_block, encoding="utf-8")

        combined_fsa.append(fsa_block)
        combined_tbl.append(tbl_block)
        summary_rows.append({
            "Sample": s,
            "Cohort": cohort,
            "Length_bp": len(gseq),
            "Total_Features": len(feats),
            "CDS_Count": sum(1 for f in feats if f["ftype"] == "CDS"),
            "rRNA_Count": sum(1 for f in feats if f["ftype"] == "rRNA"),
            "tRNA_Count": sum(1 for f in feats if f["ftype"] == "tRNA"),
            "GenBank_Special_Qualifiers": qc_str,
        })

    (out_dir / "Mastigias_16_berau_mitogenomes.fsa").write_text("".join(combined_fsa), encoding="utf-8")
    (out_dir / "Mastigias_16_berau_mitogenomes.tbl").write_text("".join(combined_tbl), encoding="utf-8")

    sum_tsv = out_dir / "genbank_tbl_validation_summary.tsv"
    with sum_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    print("Exported 16 GenBank .fsa and .tbl files to:", out_dir)
    print("Validation summary written to:", sum_tsv)


if __name__ == "__main__":
    main()
