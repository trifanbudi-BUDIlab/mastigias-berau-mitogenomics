#!/usr/bin/env python3
"""
Download 6 NCBI reference mitogenomes (5 Mastigias + Cephea cephea outgroup),
extract 13 canonical PCGs and 2 rRNAs via GenBank feature parsing with SEG-free
BLAST homology fallback for unannotated ENA assemblies, verify Genetic Code 4
reading frames across all 22 taxa, align PCGs by codon and rRNAs by nucleotide,
and export a concatenated supermatrix with NEXUS partition files for IQ-TREE.
Compatible with Python 3.6+.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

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

CANONICAL_PCGS = [
    "cox1", "cox2", "atp8", "atp6", "cox3",
    "nad2", "nad5", "nad6", "nad3", "nad4l",
    "nad1", "nad4", "cob",
]

CANONICAL_RRNAS = ["rrnL", "rrnS"]

REFERENCE_RECORDS = [
    ("OQ695499", "Mastigias_papua_OQ695499"),
    ("OR400204", "Mastigias_sp_OR400204"),
    ("OZ025288", "Mastigias_papua_OZ025288"),
    ("OZ363923", "Mastigias_albipunctata_OZ363923"),
    ("PP763744", "Mastigias_albipunctata_PP763744"),
    ("PP763743", "Cephea_cephea_PP763743"),
]

GENE_SYNONYMS = {
    "cox1": "cox1", "coi": "cox1", "co1": "cox1", "cytochrome c oxidase subunit i": "cox1", "cytochrome oxidase subunit 1": "cox1",
    "cox2": "cox2", "coii": "cox2", "co2": "cox2", "cytochrome c oxidase subunit ii": "cox2", "cytochrome oxidase subunit 2": "cox2",
    "cox3": "cox3", "coiii": "cox3", "co3": "cox3", "cytochrome c oxidase subunit iii": "cox3", "cytochrome oxidase subunit 3": "cox3",
    "atp6": "atp6", "atpase6": "atp6", "atp synthase f0 subunit 6": "atp6",
    "atp8": "atp8", "atpase8": "atp8", "atp synthase f0 subunit 8": "atp8",
    "nad1": "nad1", "nd1": "nad1", "nadh dehydrogenase subunit 1": "nad1",
    "nad2": "nad2", "nd2": "nad2", "nadh dehydrogenase subunit 2": "nad2",
    "nad3": "nad3", "nd3": "nad3", "nadh dehydrogenase subunit 3": "nad3",
    "nad4": "nad4", "nd4": "nad4", "nadh dehydrogenase subunit 4": "nad4",
    "nad4l": "nad4l", "nd4l": "nad4l", "nadh dehydrogenase subunit 4l": "nad4l",
    "nad5": "nad5", "nd5": "nad5", "nadh dehydrogenase subunit 5": "nad5",
    "nad6": "nad6", "nd6": "nad6", "nadh dehydrogenase subunit 6": "nad6",
    "cob": "cob", "cytb": "cob", "cytochrome b": "cob",
    "rrnl": "rrnL", "16s": "rrnL", "l-rrna": "rrnL", "16s ribosomal rna": "rrnL", "large subunit ribosomal rna": "rrnL",
    "rrns": "rrnS", "12s": "rrnS", "s-rrna": "rrnS", "12s ribosomal rna": "rrnS", "small subunit ribosomal rna": "rrnS",
}


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def translate_code4(dna_seq):
    return "".join(CODON_TABLE_4.get(dna_seq[i : i + 3].upper(), "X") for i in range(0, len(dna_seq) - 2, 3))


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


def write_fasta(path, seq_dict, order, width=80):
    with path.open("w", encoding="utf-8") as fh:
        for name in order:
            seq = seq_dict[name]
            fh.write(">{}\n".format(name))
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


def fetch_ncbi_genbank(accession, out_gb_path):
    if out_gb_path.is_file() and out_gb_path.stat().st_size > 500:
        return
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        "?db=nuccore&id={}&rettype=gbwithparts&retmode=text"
    ).format(accession)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (BioinformaticsPipeline)"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        content = resp.read().decode("utf-8", errors="replace")
    if "LOCUS" not in content or "ORIGIN" not in content:
        raise RuntimeError("Failed to download valid GenBank record for {}".format(accession))
    out_gb_path.write_text(content, encoding="utf-8")
    time.sleep(0.4)


def extract_location_seq(genome_seq, loc_str):
    clean = loc_str.replace(" ", "")
    is_comp = False
    if clean.startswith("complement(") and clean.endswith(")"):
        is_comp = True
        clean = clean[len("complement(") : -1]
    if clean.startswith("join(") and clean.endswith(")"):
        clean = clean[len("join(") : -1]

    parts = []
    min_s, max_e = None, None
    for seg in clean.split(","):
        seg_comp = False
        if seg.startswith("complement(") and seg.endswith(")"):
            seg_comp = True
            seg = seg[len("complement(") : -1]
        seg = seg.replace("<", "").replace(">", "")
        if ".." in seg:
            s_str, e_str = seg.split("..", 1)
            s, e = int(s_str), int(e_str)
        else:
            s = e = int(seg)
        sub = genome_seq[s - 1 : e]
        if seg_comp:
            sub = revcomp(sub)
        parts.append(sub)
        min_s = s if min_s is None else min(min_s, s)
        max_e = e if max_e is None else max(max_e, e)

    seq = "".join(parts)
    if is_comp:
        seq = revcomp(seq)
    return seq, min_s, max_e, ("-" if is_comp else "+")


def parse_genbank_record(gb_path):
    text = gb_path.read_text(encoding="utf-8")
    origin_match = re.search(r"\nORIGIN\s*\n(.*?)//", text, re.DOTALL)
    if not origin_match:
        raise ValueError("No ORIGIN sequence found in {}".format(gb_path))
    genome_seq = re.sub(r"[^ACGTNacgtn]", "", origin_match.group(1)).upper()

    feat_match = re.search(r"\nFEATURES\s+Location/Qualifiers\n(.*?)\nORIGIN", text, re.DOTALL)
    if not feat_match:
        return genome_seq, {}

    lines = feat_match.group(1).splitlines()
    records = []
    curr_key, curr_loc, curr_quals = None, [], []

    for line in lines:
        if len(line) >= 21 and line[:5] == "     " and line[5] != " ":
            if curr_key:
                records.append((curr_key, "".join(curr_loc), "\n".join(curr_quals)))
            curr_key = line[5:21].strip()
            curr_loc = [line[21:].strip()]
            curr_quals = []
        elif len(line) >= 21 and line[:21] == " " * 21:
            content = line[21:].strip()
            if not curr_quals and not content.startswith("/"):
                curr_loc.append(content)
            else:
                curr_quals.append(content)

    if curr_key:
        records.append((curr_key, "".join(curr_loc), "\n".join(curr_quals)))

    extracted = {}
    for key, loc, qual_blob in records:
        if key not in ("CDS", "rRNA", "gene"):
            continue
        quals = re.findall(r'/(gene|product|note)="([^"]+)"', qual_blob.replace("\n", " "))
        canon = None
        for _, val in quals:
            norm = val.strip().lower()
            if norm in GENE_SYNONYMS:
                canon = GENE_SYNONYMS[norm]
                break
        if not canon:
            continue
        if canon in extracted and key == "gene":
            continue
        seq, s, e, strand = extract_location_seq(genome_seq, loc)
        extracted[canon] = {
            "seq": seq,
            "start": s,
            "end": e,
            "strand": strand,
            "source": "GenBank_{}".format(key),
        }

    return genome_seq, extracted


def rescue_missing_loci_via_blast(genome_seq, extracted, dk4_loci_seqs):
    missing = [g for g in (CANONICAL_PCGS + CANONICAL_RRNAS) if g not in extracted]
    if not missing:
        return

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        subj_fa = tmp / "subject.fasta"
        subj_fa.write_text(">subj\n{}\n".format(genome_seq), encoding="utf-8")

        for locus in missing:
            q_seq = dk4_loci_seqs[locus]
            q_fa = tmp / "{}.fa".format(locus)
            if locus in CANONICAL_PCGS:
                q_aa = translate_code4(q_seq)
                q_fa.write_text(">q_{}\n{}\n".format(locus, q_aa), encoding="utf-8")
                cmd = [
                    "tblastn", "-query", str(q_fa), "-subject", str(subj_fa),
                    "-db_gencode", "4", "-seg", "no", "-comp_based_stats", "0",
                    "-evalue", "1e-2", "-outfmt", "6 sstart send sframe pident bitscore",
                ]
            else:
                q_fa.write_text(">q_{}\n{}\n".format(locus, q_seq), encoding="utf-8")
                cmd = [
                    "blastn", "-task", "blastn", "-query", str(q_fa), "-subject", str(subj_fa),
                    "-evalue", "1e-5", "-outfmt", "6 sstart send sstrand pident bitscore",
                ]

            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, check=True)
            hits = []
            for line in res.stdout.splitlines():
                p = line.strip().split("\t")
                if len(p) == 5:
                    hits.append((float(p[4]), int(p[0]), int(p[1]), p[2]))
            if not hits:
                sys.exit("Error: Could not rescue missing locus {} via BLAST.".format(locus))
            hits.sort(key=lambda x: x[0], reverse=True)
            _, s1, s2, orient = hits[0]
            s, e = min(s1, s2), max(s1, s2)
            strand = "-" if (orient.startswith("-") or orient == "minus") else "+"

            if locus in CANONICAL_PCGS:
                g_len = len(genome_seq)
                orig_s, orig_e = s, e
                if strand == "+":
                    while s - 3 >= 1 and (orig_s - s) < 90:
                        prev_c = genome_seq[s - 4 : s - 1]
                        if prev_c in ("TAA", "TAG"):
                            break
                        if genome_seq[s - 1 : s + 2] in ("ATG", "ATA", "ATT", "GTG", "TTG"):
                            break
                        s -= 3
                    while e + 3 <= g_len and (e - orig_e) < 90:
                        if genome_seq[e - 3 : e] in ("TAA", "TAG"):
                            break
                        e += 3
                    seq = genome_seq[s - 1 : e]
                else:
                    while e + 3 <= g_len and (e - orig_e) < 90:
                        prev_c = revcomp(genome_seq[e : e + 3])
                        if prev_c in ("TAA", "TAG"):
                            break
                        if revcomp(genome_seq[e - 3 : e]) in ("ATG", "ATA", "ATT", "GTG", "TTG"):
                            break
                        e += 3
                    while s - 3 >= 1 and (orig_s - s) < 90:
                        if revcomp(genome_seq[s - 1 : s + 2]) in ("TAA", "TAG"):
                            break
                        s -= 3
                    seq = revcomp(genome_seq[s - 1 : e])
            else:
                seq = genome_seq[s - 1 : e]
                if strand == "-":
                    seq = revcomp(seq)

            extracted[locus] = {
                "seq": seq,
                "start": s,
                "end": e,
                "strand": strand,
                "source": "BLAST_Rescued",
            }


def clean_pcg_coding_seq(dna_seq):
    raw_len = len(dna_seq)
    rem = raw_len % 3
    if rem != 0:
        trimmed = dna_seq[: raw_len - rem]
        stop_note = "Incomplete_Stop_Trimmed_{}bp".format(rem)
    elif dna_seq[-3:] in ("TAA", "TAG"):
        trimmed = dna_seq[:-3]
        stop_note = "Terminal_{}_Stripped".format(dna_seq[-3:])
    else:
        trimmed = dna_seq
        stop_note = "No_Terminal_Stop"

    aa_seq = translate_code4(trimmed)
    return trimmed, aa_seq, trimmed[:3], stop_note, aa_seq.count("*")


def run_mafft_fasta(seq_dict, order):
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
        for name in order:
            tf.write(">{}\n{}\n".format(name, seq_dict[name]))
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


def align_pcg_by_codon(dna_dict, order):
    lengths = {len(dna_dict[k]) for k in order}
    if len(lengths) == 1:
        return dict(dna_dict), "Direct_Equal_Length"

    aa_dict = {k: translate_code4(dna_dict[k]) for k in order}
    aa_aln = run_mafft_fasta(aa_dict, order)

    codon_aln = {}
    for k in order:
        dna = dna_dict[k]
        c_idx = 0
        out_codons = []
        for aa_char in aa_aln[k]:
            if aa_char == "-":
                out_codons.append("---")
            else:
                out_codons.append(dna[c_idx : c_idx + 3])
                c_idx += 3
        codon_aln[k] = "".join(out_codons)
    return codon_aln, "MAFFT_Codon_BackTranslated"


def parse_local_gff3(gff_path):
    loci = {}
    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9 or parts[2].strip() not in ("CDS", "rRNA"):
                continue
            start, end, strand = int(parts[3]), int(parts[4]), parts[6].strip()
            attrs = dict(item.split("=", 1) for item in parts[8].split(";") if "=" in item)
            name = attrs.get("Name") or attrs.get("ID")
            if name:
                loci[name] = (start, end, strand)
    return loci


def main():
    parser = argparse.ArgumentParser(description="Build 22-taxon rooted IQ-TREE supermatrix.")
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
        "--gff-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/annotations/final_curated_gff3"),
    )
    parser.add_argument(
        "--ncbi-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/references/ncbi_phylo"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2_22taxa"),
    )
    args = parser.parse_args()

    args.ncbi_dir.mkdir(parents=True, exist_ok=True)
    loci_dir = args.out_dir / "loci"
    loci_dir.mkdir(parents=True, exist_ok=True)

    study_samples = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    all_taxa_loci = {}
    taxon_source_map = {}

    for sample in study_samples:
        _, gseq = read_fasta(args.curated_dir / "{}_curated.fasta".format(sample))
        g_loci = parse_local_gff3(args.gff_dir / "{}_final.gff3".format(sample))
        extracted = {}
        for locus in CANONICAL_PCGS + CANONICAL_RRNAS:
            s, e, strand = g_loci[locus]
            if locus == "rrnL" and s == 1251 and e == 2925:
                s = 1285
            sub = gseq[s - 1 : e]
            if strand == "-":
                sub = revcomp(sub)
            extracted[locus] = {
                "seq": sub,
                "start": s,
                "end": e,
                "strand": strand,
                "source": "Curated_GFF3",
            }
        all_taxa_loci[sample] = extracted
        taxon_source_map[sample] = "Study_Curated"

    dk4_cleaned_seqs = {}
    for locus in CANONICAL_PCGS:
        dk4_cleaned_seqs[locus], _, _, _, _ = clean_pcg_coding_seq(all_taxa_loci["DK4"][locus]["seq"])
    for locus in CANONICAL_RRNAS:
        dk4_cleaned_seqs[locus] = all_taxa_loci["DK4"][locus]["seq"]

    ref_taxa = []
    for acc, taxon_label in REFERENCE_RECORDS:
        gb_path = args.ncbi_dir / "{}.gb".format(acc)
        print("Fetching/verifying NCBI GenBank record: {} -> {}".format(acc, taxon_label))
        fetch_ncbi_genbank(acc, gb_path)
        gseq, extracted = parse_genbank_record(gb_path)
        rescue_missing_loci_via_blast(gseq, extracted, dk4_cleaned_seqs)
        all_taxa_loci[taxon_label] = extracted
        taxon_source_map[taxon_label] = acc
        ref_taxa.append(taxon_label)

    all_taxa_order = study_samples + ref_taxa

    qc_rows = []
    frame_errors = []
    aligned_loci = {}

    for gene in CANONICAL_PCGS:
        cleaned_dict = {}
        for taxon in all_taxa_order:
            info = all_taxa_loci[taxon][gene]
            c_dna, aa_seq, start_c, stop_note, int_stops = clean_pcg_coding_seq(info["seq"])
            if int_stops > 0:
                frame_errors.append("{} {} ({} internal stops)".format(taxon, gene, int_stops))
            cleaned_dict[taxon] = c_dna
            qc_rows.append({
                "Taxon": taxon,
                "Origin": taxon_source_map[taxon],
                "Gene": gene,
                "Extraction_Method": info["source"],
                "Coords_1based": "{}..{}({})".format(info["start"], info["end"], info["strand"]),
                "Coding_bp": len(c_dna),
                "Start_Codon": start_c,
                "Stop_Handling": stop_note,
                "Internal_Stops_Code4": int_stops,
            })

        aln_dict, aln_method = align_pcg_by_codon(cleaned_dict, all_taxa_order)
        aligned_loci[gene] = (aln_dict, "PCG", aln_method)
        write_fasta(loci_dir / "{}.22taxa.aln.fasta".format(gene), aln_dict, all_taxa_order)

    if frame_errors:
        sys.exit("Fatal Reading Frame Error(s) under Genetic Code 4:\n  " + "\n  ".join(frame_errors))

    for rrna in CANONICAL_RRNAS:
        raw_dict = {taxon: all_taxa_loci[taxon][rrna]["seq"] for taxon in all_taxa_order}
        aln_dict = run_mafft_fasta(raw_dict, all_taxa_order)
        aligned_loci[rrna] = (aln_dict, "rRNA", "MAFFT_Nucleotide")
        write_fasta(loci_dir / "{}.22taxa.aln.fasta".format(rrna), aln_dict, all_taxa_order)

    supermatrix = {t: [] for t in all_taxa_order}
    codon_charsets = []
    gene_charsets = []
    part_rows = []
    cursor = 1

    for locus in CANONICAL_PCGS + CANONICAL_RRNAS:
        aln_dict, ltype, aln_method = aligned_loci[locus]
        aln_len = len(aln_dict[all_taxa_order[0]])
        s_pos, e_pos = cursor, cursor + aln_len - 1

        for t in all_taxa_order:
            supermatrix[t].append(aln_dict[t])

        gene_charsets.append("    charset {} = {}-{};".format(locus, s_pos, e_pos))
        if ltype == "PCG":
            if aln_len % 3 != 0:
                sys.exit("Error: Codon-aligned PCG {} length ({}) not divisible by 3.".format(locus, aln_len))
            codon_charsets.append("    charset {}_pos1 = {}-{}\\3;".format(locus, s_pos, e_pos))
            codon_charsets.append("    charset {}_pos2 = {}-{}\\3;".format(locus, s_pos + 1, e_pos))
            codon_charsets.append("    charset {}_pos3 = {}-{}\\3;".format(locus, s_pos + 2, e_pos))
        else:
            codon_charsets.append("    charset {} = {}-{};".format(locus, s_pos, e_pos))

        part_rows.append({
            "Locus": locus,
            "Category": ltype,
            "Alignment_Method": aln_method,
            "Start": s_pos,
            "End": e_pos,
            "Aligned_Length_bp": aln_len,
        })
        cursor = e_pos + 1

    final_seqs = {t: "".join(supermatrix[t]) for t in all_taxa_order}
    total_bp = len(final_seqs[all_taxa_order[0]])

    sm_path = args.out_dir / "Mastigias_22taxa_13PCG_2rRNA.supermatrix.fasta"
    write_fasta(sm_path, final_seqs, all_taxa_order)

    codon_nex = args.out_dir / "partitions_codon_and_rRNA_22taxa.nex"
    with codon_nex.open("w", encoding="utf-8") as fh:
        fh.write("#nexus\nbegin sets;\n" + "\n".join(codon_charsets) + "\nend;\n")

    gene_nex = args.out_dir / "partitions_by_gene_22taxa.nex"
    with gene_nex.open("w", encoding="utf-8") as fh:
        fh.write("#nexus\nbegin sets;\n" + "\n".join(gene_charsets) + "\nend;\n")

    qc_path = args.out_dir / "pcg_reading_frame_qc_22taxa.tsv"
    with qc_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(qc_rows)

    part_path = args.out_dir / "supermatrix_partition_summary_22taxa.tsv"
    with part_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(part_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(part_rows)

    print("Verified all 286 PCG reading frames across 22 taxa (0 internal stops under Code 4).")
    print("Wrote 22-taxon supermatrix ({} bp): {}".format(total_bp, sm_path))
    print("Wrote codon+rRNA NEXUS partitions: {}".format(codon_nex))
    print("Wrote partition summary: {}".format(part_path))


if __name__ == "__main__":
    main()
