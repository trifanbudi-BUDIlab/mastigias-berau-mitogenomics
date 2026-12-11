#!/usr/bin/env python3
"""
Parse MITOS2 v2.1.x GFF3 annotations across all 16 curated Mastigias sp.
mitogenomes into wide gene-boundary, length-conservation, and tidy tables.
Compatible with Python 3.6+.
"""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

MASTIGIAS_GENE_ORDER = [
    "OH_0", "orf314", "dpo", "rrnL", "cox1",
    "cox2", "trnW(tca)", "atp8", "atp6", "cox3",
    "trnM(cat)", "nad2", "nad5", "trnL1(tag)", "OH_1",
    "rrnS", "nad6", "nad3", "nad4l", "nad1",
    "nad4", "cob",
]

KNOWN_PCGS = {
    "dpo", "orf314", "cox1", "cox2", "atp8", "atp6", "cox3",
    "nad2", "nad5", "nad6", "nad3", "nad4l", "nad1", "nad4", "cob",
}


def normalize_sample_id(raw_id):
    m = re.search(r"(DK\d+|KB\d+)$", str(raw_id).strip(), re.IGNORECASE)
    return m.group(1).upper() if m else str(raw_id).strip()


def read_fasta_length(fasta_path):
    if not fasta_path.is_file():
        return None
    total = 0
    with fasta_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith(">"):
                total += len(line)
    return total


def parse_gff_attributes(attr_str):
    attrs = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = v.strip()
    return attrs


def normalize_gene_name(raw_name):
    name = raw_name.strip()
    if name.lower().startswith("trn") or name.startswith("OH_"):
        return name
    return re.sub(r"_[0-9]+$", "", name)


def deduplicate_mitos2_entries(raw_entries):
    """
    Collapse redundant parent/child GFF3 records (gene/ncRNA_gene/rRNA/tRNA/exon)
    into one canonical interval per annotated locus.
    """
    by_span = defaultdict(list)
    for e in raw_entries:
        if e["ftype"] == "region":
            continue
        by_span[(e["start"], e["end"], e["strand"])].append(e)

    deduped = []
    for (start, end, strand), group in sorted(by_span.items()):
        ftypes = {g["ftype"] for g in group}
        names = [g["gene"] for g in group]

        # Prefer specific product features and anticodon-bearing tRNA labels
        if "tRNA" in ftypes:
            cat = "tRNA"
            trna_names = [g["gene"] for g in group if g["ftype"] == "tRNA"]
            gene_name = trna_names[0] if trna_names else names[0]
        elif "rRNA" in ftypes:
            cat = "rRNA"
            rrna_names = [g["gene"] for g in group if g["ftype"] == "rRNA"]
            gene_name = rrna_names[0] if rrna_names else names[0]
        elif "origin_of_replication" in ftypes or "rep_origin" in ftypes:
            cat = "origin_of_replication"
            gene_name = names[0]
        elif "CDS" in ftypes or "gene" in ftypes:
            gene_name = names[0]
            cat = "PCG" if gene_name in KNOWN_PCGS else "gene"
        else:
            gene_name = names[0]
            cat = group[0]["ftype"]

        exon_scores = [g["score"] for g in group if g["ftype"] == "exon" and g["score"] != "."]
        score = exon_scores[0] if exon_scores else group[0]["score"]

        deduped.append({
            "ftype": cat,
            "gene": gene_name,
            "start": start,
            "end": end,
            "length": end - start + 1,
            "strand": strand,
            "score": score,
        })
    return deduped


def parse_gff_grouped_by_seqid(gff_path, default_sample=None):
    grouped = defaultdict(list)
    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            sample_id = default_sample if default_sample else normalize_sample_id(parts[0])
            ftype = parts[2].strip()
            start = int(parts[3])
            end = int(parts[4])
            score = parts[5].strip()
            strand = parts[6].strip()
            attrs = parse_gff_attributes(parts[8])

            raw_gene = attrs.get("Name") or attrs.get("gene_id") or attrs.get("ID") or ftype
            gene_name = normalize_gene_name(raw_gene)
            grouped[sample_id].append({
                "ftype": ftype,
                "gene": gene_name,
                "start": start,
                "end": end,
                "length": end - start + 1,
                "strand": strand,
                "score": score,
            })
    return {sid: deduplicate_mitos2_entries(entries) for sid, entries in grouped.items()}


def format_interval_list(intervals):
    if not intervals:
        return "Absent"
    return ";".join(
        "{}..{}({},{})".format(iv["start"], iv["end"], iv["strand"], iv["length"])
        for iv in sorted(intervals, key=lambda x: x["start"])
    )


def main():
    parser = argparse.ArgumentParser(description="Parse MITOS2 GFF3 files into comparative gene tables.")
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
        "--combined-gff",
        type=Path,
        default=None,
        help="Optional single multi-sample GFF3 file.",
    )
    args = parser.parse_args()

    samples = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    sample_features = {}
    if args.combined_gff:
        grouped = parse_gff_grouped_by_seqid(args.combined_gff)
        for sample in samples:
            sample_features[sample] = grouped.get(sample, [])
    else:
        for sample in samples:
            gff_path = args.mitos_dir / sample / "result.gff"
            if not gff_path.is_file():
                print("Warning: Missing GFF3 file for {}: {}".format(sample, gff_path))
                sample_features[sample] = []
                continue
            grouped = parse_gff_grouped_by_seqid(gff_path, default_sample=sample)
            sample_features[sample] = grouped.get(sample, [])

    all_long_rows = []
    discovered_genes = []
    for sample in samples:
        cohort = "DK" if sample.startswith("DK") else ("KB" if sample.startswith("KB") else "Unknown")
        for f in sample_features.get(sample, []):
            if f["gene"] not in discovered_genes:
                discovered_genes.append(f["gene"])
            all_long_rows.append({
                "Sample": sample,
                "Cohort": cohort,
                "Feature_Type": f["ftype"],
                "Gene_Name": f["gene"],
                "Start_1based": f["start"],
                "End_1based": f["end"],
                "Length_bp": f["length"],
                "Strand": f["strand"],
                "Score": f["score"],
            })

    ordered_genes = [g for g in MASTIGIAS_GENE_ORDER if g in discovered_genes]
    for g in discovered_genes:
        if g not in ordered_genes:
            ordered_genes.append(g)

    wide_rows = []
    gene_cohort_stats = defaultdict(lambda: {"DK": [], "KB": [], "strands": set(), "starts": [], "ends": []})

    for sample in samples:
        cohort = "DK" if sample.startswith("DK") else ("KB" if sample.startswith("KB") else "Unknown")
        g_len = read_fasta_length(args.curated_dir / "{}_curated.fasta".format(sample))
        feats = sample_features.get(sample, [])

        by_gene = defaultdict(list)
        for f in feats:
            by_gene[f["gene"]].append(f)

        row = {
            "Sample": sample,
            "Cohort": cohort,
            "Genome_Length_bp": g_len if g_len is not None else "NA",
            "PCG_Count": len({f["gene"] for f in feats if f["ftype"] == "PCG"}),
            "rRNA_Count": len({f["gene"] for f in feats if f["ftype"] == "rRNA"}),
            "tRNA_Count": len({f["gene"] for f in feats if f["ftype"] == "tRNA"}),
            "Origin_Count": len({f["gene"] for f in feats if f["ftype"] == "origin_of_replication"}),
        }

        for gene in ordered_genes:
            ivs = by_gene.get(gene, [])
            row[gene] = format_interval_list(ivs)
            if ivs:
                total_gene_len = sum(x["length"] for x in ivs)
                if cohort in ("DK", "KB"):
                    gene_cohort_stats[gene][cohort].append(total_gene_len)
                for x in ivs:
                    gene_cohort_stats[gene]["strands"].add(x["strand"])
                gene_cohort_stats[gene]["starts"].append(min(x["start"] for x in ivs))
                gene_cohort_stats[gene]["ends"].append(max(x["end"] for x in ivs))

        wide_rows.append(row)

    args.mitos_dir.mkdir(parents=True, exist_ok=True)

    wide_path = args.mitos_dir / "mitos2_comparative_gene_boundaries.tsv"
    wide_fields = [
        "Sample", "Cohort", "Genome_Length_bp",
        "PCG_Count", "rRNA_Count", "tRNA_Count", "Origin_Count",
    ] + ordered_genes
    with wide_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=wide_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(wide_rows)

    cons_path = args.mitos_dir / "mitos2_gene_length_conservation.tsv"
    cons_fields = [
        "Gene_Name", "Samples_Detected_n", "Strand",
        "DK_Length_Range_bp", "KB_Length_Range_bp",
        "Start_Coord_Range", "End_Coord_Range", "Length_Conservation",
    ]
    cons_rows = []
    for gene in ordered_genes:
        st = gene_cohort_stats[gene]
        dk_lens, kb_lens = st["DK"], st["KB"]
        all_lens = dk_lens + kb_lens
        if not all_lens:
            continue

        def fmt_range(vals):
            if not vals:
                return "NA"
            return str(vals[0]) if min(vals) == max(vals) else "{}-{}".format(min(vals), max(vals))

        cons_rows.append({
            "Gene_Name": gene,
            "Samples_Detected_n": len(all_lens),
            "Strand": ",".join(sorted(st["strands"])),
            "DK_Length_Range_bp": fmt_range(dk_lens),
            "KB_Length_Range_bp": fmt_range(kb_lens),
            "Start_Coord_Range": fmt_range(st["starts"]),
            "End_Coord_Range": fmt_range(st["ends"]),
            "Length_Conservation": "Invariant" if min(all_lens) == max(all_lens) else "Variable_Length",
        })

    with cons_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cons_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(cons_rows)

    long_path = args.mitos_dir / "mitos2_all_features_long.tsv"
    long_fields = [
        "Sample", "Cohort", "Feature_Type", "Gene_Name",
        "Start_1based", "End_1based", "Length_bp", "Strand", "Score",
    ]
    with long_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=long_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(all_long_rows)

    print("Wrote wide comparative gene boundaries: {}".format(wide_path))
    print("Wrote gene length conservation summary: {}".format(cons_path))
    print("Wrote tidy long feature table: {}".format(long_path))


if __name__ == "__main__":
    main()
