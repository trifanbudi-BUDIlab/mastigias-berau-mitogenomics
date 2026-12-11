#!/usr/bin/env python3
"""
Extract 13 canonical PCGs and 2 rRNAs from finalized Mastigias GFF3 files,
verify NCBI Genetic Code 4 reading frames, trim terminal/incomplete stop
codons to preserve exact codon phase, align rRNAs, and export a concatenated
supermatrix with NEXUS partition files for IQ-TREE2.
Compatible with Python 3.6+.
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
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


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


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
    raise ValueError("Empty FASTA file: {}".format(fasta_path))


def write_fasta(path, seq_dict, order, width=80):
    with path.open("w", encoding="utf-8") as fh:
        for name in order:
            seq = seq_dict[name]
            fh.write(">{}\n".format(name))
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


def parse_gff3_intervals(gff_path):
    """Return dict mapping locus Name -> (ftype, start_1based, end_1based, strand)."""
    loci = {}
    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2].strip()
            if ftype not in ("CDS", "rRNA"):
                continue
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6].strip()
            attrs = {}
            for item in parts[8].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attrs[k.strip()] = v.strip()
            name = attrs.get("Name") or attrs.get("ID")
            if name:
                loci[name] = (ftype, start, end, strand)
    return loci


def translate_and_clean_pcg(dna_seq):
    """
    Verify reading frame under NCBI Genetic Code 4.
    Strips complete stop codons (TAA/TAG) and incomplete terminal stop overhangs
    (1-2 bp remainder) so the returned coding sequence has length divisible by 3.
    """
    raw_len = len(dna_seq)
    rem = raw_len % 3
    stop_status = "Complete_Stop"

    if rem != 0:
        trimmed = dna_seq[: raw_len - rem]
        stop_status = "Incomplete_Stop_Trimmed_{}bp".format(rem)
    else:
        last_codon = dna_seq[-3:]
        if last_codon in ("TAA", "TAG"):
            trimmed = dna_seq[:-3]
            stop_status = "Terminal_{}_Stripped".format(last_codon)
        else:
            trimmed = dna_seq
            stop_status = "No_Terminal_Stop_Found"

    aa_list = []
    for i in range(0, len(trimmed), 3):
        codon = trimmed[i : i + 3]
        aa_list.append(CODON_TABLE_4.get(codon, "X"))
    aa_seq = "".join(aa_list)

    internal_stops = aa_seq.count("*")
    start_codon = trimmed[:3]
    return trimmed, aa_seq, start_codon, stop_status, internal_stops


def find_mafft():
    for env_bin in [
        "/data/users/fscitfbu/miniforge3/envs/mitogenome/bin",
        "/data/users/fscitfbu/miniforge3/envs/mitos2/bin",
        "/data/users/fscitfbu/miniforge3/envs/mitofinder/bin",
    ]:
        cand = Path(env_bin) / "mafft"
        if cand.is_file() and os.access(str(cand), os.X_OK):
            return str(cand)
    return shutil.which("mafft")


def nw_align_pair(seq_a, seq_b, match=2, mismatch=-1, gap=-3):
    """Pure-Python Needleman-Wunsch pairwise aligner used only if mafft is absent."""
    n, m = len(seq_a), len(seq_b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap
    for j in range(1, m + 1):
        dp[0][j] = j * gap
    for i in range(1, n + 1):
        ca = seq_a[i - 1]
        for j in range(1, m + 1):
            score_diag = dp[i - 1][j - 1] + (match if ca == seq_b[j - 1] else mismatch)
            score_up = dp[i - 1][j] + gap
            score_left = dp[i][j - 1] + gap
            dp[i][j] = max(score_diag, score_up, score_left)
    aln_a, aln_b = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and dp[i][j] == dp[i - 1][j - 1] + (match if seq_a[i - 1] == seq_b[j - 1] else mismatch):
            aln_a.append(seq_a[i - 1])
            aln_b.append(seq_b[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            aln_a.append(seq_a[i - 1])
            aln_b.append("-")
            i -= 1
        else:
            aln_a.append("-")
            aln_b.append(seq_b[j - 1])
            j -= 1
    return "".join(reversed(aln_a)), "".join(reversed(aln_b))


def align_sequences(seq_dict, order):
    """Align sequences using MAFFT if available, otherwise progressive Needleman-Wunsch."""
    lengths = {len(seq_dict[k]) for k in order}
    if len(lengths) == 1:
        return dict(seq_dict), "Direct_Equal_Length"

    mafft_bin = find_mafft()
    if mafft_bin:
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
            return aligned, "MAFFT"
        finally:
            if in_fa.exists():
                in_fa.unlink()

    # Fallback progressive alignment anchored on longest sequence
    anchor = max(order, key=lambda k: len(seq_dict[k]))
    aligned = {anchor: seq_dict[anchor]}
    for name in order:
        if name == anchor:
            continue
        aln_anchor, aln_curr = nw_align_pair(aligned[anchor], seq_dict[name])
        # Propagate any newly inserted gaps in anchor across previously aligned sequences
        if "-" in aln_anchor:
            new_aligned = {}
            for prev_name, prev_seq in aligned.items():
                rebuilt = []
                p_idx = 0
                for ch in aln_anchor:
                    if ch == "-":
                        rebuilt.append("-")
                    else:
                        rebuilt.append(prev_seq[p_idx])
                        p_idx += 1
                new_aligned[prev_name] = "".join(rebuilt)
            aligned = new_aligned
        aligned[name] = aln_curr
    return aligned, "PurePython_NW_Fallback"


def calc_alignment_polymorphism(aligned_dict, order):
    """Count alignment length, variable sites, and parsimony-informative sites."""
    aln_len = len(aligned_dict[order[0]])
    var_sites = 0
    pi_sites = 0
    for pos in range(aln_len):
        col = [aligned_dict[s][pos] for s in order if aligned_dict[s][pos] in ("A", "C", "G", "T")]
        counts = {}
        for base in col:
            counts[base] = counts.get(base, 0) + 1
        if len(counts) >= 2:
            var_sites += 1
            if sum(1 for c in counts.values() if c >= 2) >= 2:
                pi_sites += 1
    return aln_len, var_sites, pi_sites


def main():
    parser = argparse.ArgumentParser(description="Build IQ-TREE2 supermatrix from 13 PCGs and 2 rRNAs.")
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
        "--out-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/phylogenomics/iqtree2"),
    )
    parser.add_argument(
        "--keep-raw-rrnl",
        action="store_true",
        help="Do not trim the 34 bp MiTFi 3-prime over-extension in KB6/KB13 rrnL (1251..2925 -> 1285..2925).",
    )
    args = parser.parse_args()

    samples = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    genomes = {}
    gff_loci = {}
    for sample in samples:
        _, seq = read_fasta(args.curated_dir / "{}_curated.fasta".format(sample))
        genomes[sample] = seq
        gff_loci[sample] = parse_gff3_intervals(args.gff_dir / "{}_final.gff3".format(sample))

    loci_dir = args.out_dir / "loci"
    loci_dir.mkdir(parents=True, exist_ok=True)

    qc_rows = []
    extracted_loci = {}
    frame_errors = []

    # 1. Extract and verify reading frames for all 13 canonical PCGs
    for gene in CANONICAL_PCGS:
        raw_gene_seqs = {}
        for sample in samples:
            if gene not in gff_loci[sample]:
                sys.exit("Error: Locus {} missing from {}_final.gff3".format(gene, sample))
            _, start, end, strand = gff_loci[sample][gene]
            subseq = genomes[sample][start - 1 : end]
            if strand == "-":
                subseq = revcomp(subseq)

            cleaned_dna, aa_seq, start_codon, stop_status, int_stops = translate_and_clean_pcg(subseq)
            if int_stops > 0:
                frame_errors.append("{} {} ({} internal stops)".format(sample, gene, int_stops))

            raw_gene_seqs[sample] = cleaned_dna
            qc_rows.append({
                "Sample": sample,
                "Gene": gene,
                "Strand": strand,
                "Coords_1based": "{}..{}".format(start, end),
                "Raw_Length_bp": len(subseq),
                "Aligned_Coding_bp": len(cleaned_dna),
                "Amino_Acids": len(aa_seq),
                "Start_Codon": start_codon,
                "Stop_Handling": stop_status,
                "Internal_Stops_Code4": int_stops,
                "Frame_QC": "PASS" if int_stops == 0 and len(cleaned_dna) % 3 == 0 else "FAIL",
            })

        aligned_pcg, method = align_sequences(raw_gene_seqs, samples)
        extracted_loci[gene] = (aligned_pcg, "PCG", method)
        write_fasta(loci_dir / "{}.aln.fasta".format(gene), aligned_pcg, samples)

    if frame_errors:
        sys.exit("Fatal Reading Frame Error(s) under Genetic Code 4:\n  " + "\n  ".join(frame_errors))

    # 2. Extract and align both rRNAs (rrnL and rrnS)
    for rrna in CANONICAL_RRNAS:
        raw_rrna_seqs = {}
        for sample in samples:
            if rrna not in gff_loci[sample]:
                sys.exit("Error: rRNA {} missing from {}_final.gff3".format(rrna, sample))
            _, start, end, strand = gff_loci[sample][rrna]
            # Standardize KB6/KB13 rrnL 3-prime boundary to 1285..2925 unless --keep-raw-rrnl is set
            if rrna == "rrnL" and not args.keep_raw_rrnl and start == 1251 and end == 2925:
                start = 1285
            subseq = genomes[sample][start - 1 : end]
            if strand == "-":
                subseq = revcomp(subseq)
            raw_rrna_seqs[sample] = subseq

        aligned_rrna, method = align_sequences(raw_rrna_seqs, samples)
        extracted_loci[rrna] = (aligned_rrna, "rRNA", method)
        write_fasta(loci_dir / "{}.aln.fasta".format(rrna), aligned_rrna, samples)

    # 3. Concatenate into supermatrix and build NEXUS partition files
    all_loci_order = CANONICAL_PCGS + CANONICAL_RRNAS
    supermatrix = {sample: [] for sample in samples}
    partition_summary = []
    gene_charsets = []
    codon_charsets = []

    cursor = 1
    for locus in all_loci_order:
        aln_dict, ltype, method = extracted_loci[locus]
        aln_len, var_sites, pi_sites = calc_alignment_polymorphism(aln_dict, samples)
        start_pos = cursor
        end_pos = cursor + aln_len - 1

        for sample in samples:
            supermatrix[sample].append(aln_dict[sample])

        gene_charsets.append("    charset {} = {}-{};".format(locus, start_pos, end_pos))
        if ltype == "PCG":
            if aln_len % 3 != 0:
                sys.exit("Error: Aligned PCG {} length ({}) is not divisible by 3.".format(locus, aln_len))
            codon_charsets.append("    charset {}_pos1 = {}-{}\\3;".format(locus, start_pos, end_pos))
            codon_charsets.append("    charset {}_pos2 = {}-{}\\3;".format(locus, start_pos + 1, end_pos))
            codon_charsets.append("    charset {}_pos3 = {}-{}\\3;".format(locus, start_pos + 2, end_pos))
        else:
            codon_charsets.append("    charset {} = {}-{};".format(locus, start_pos, end_pos))

        partition_summary.append({
            "Locus": locus,
            "Category": ltype,
            "Alignment_Method": method,
            "Supermatrix_Start": start_pos,
            "Supermatrix_End": end_pos,
            "Aligned_Length_bp": aln_len,
            "Variable_Sites": var_sites,
            "Parsimony_Informative_Sites": pi_sites,
        })
        cursor = end_pos + 1

    final_supermatrix = {s: "".join(supermatrix[s]) for s in samples}
    total_bp = len(final_supermatrix[samples[0]])

    supermatrix_fa = args.out_dir / "Mastigias_16_13PCG_2rRNA.supermatrix.fasta"
    write_fasta(supermatrix_fa, final_supermatrix, samples)

    gene_nex = args.out_dir / "partitions_by_gene.nex"
    with gene_nex.open("w", encoding="utf-8") as fh:
        fh.write("#nexus\nbegin sets;\n")
        fh.write("\n".join(gene_charsets) + "\n")
        fh.write("end;\n")

    codon_nex = args.out_dir / "partitions_codon_and_rRNA.nex"
    with codon_nex.open("w", encoding="utf-8") as fh:
        fh.write("#nexus\nbegin sets;\n")
        fh.write("\n".join(codon_charsets) + "\n")
        fh.write("end;\n")

    qc_tsv = args.out_dir / "pcg_reading_frame_qc.tsv"
    qc_fields = [
        "Sample", "Gene", "Strand", "Coords_1based", "Raw_Length_bp",
        "Aligned_Coding_bp", "Amino_Acids", "Start_Codon", "Stop_Handling",
        "Internal_Stops_Code4", "Frame_QC",
    ]
    with qc_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=qc_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(qc_rows)

    part_tsv = args.out_dir / "supermatrix_partition_summary.tsv"
    part_fields = [
        "Locus", "Category", "Alignment_Method", "Supermatrix_Start",
        "Supermatrix_End", "Aligned_Length_bp", "Variable_Sites",
        "Parsimony_Informative_Sites",
    ]
    with part_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=part_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(partition_summary)

    print("Successfully verified all 13 PCG reading frames (0 internal stops under Code 4).")
    print("Wrote concatenated supermatrix ({} bp, {} taxa): {}".format(total_bp, len(samples), supermatrix_fa))
    print("Wrote gene-level NEXUS partitions (15 blocks): {}".format(gene_nex))
    print("Wrote codon+rRNA NEXUS partitions (41 blocks): {}".format(codon_nex))
    print("Wrote partition summary table: {}".format(part_tsv))
    print("Wrote reading-frame QC table: {}".format(qc_tsv))


if __name__ == "__main__":
    main()
