#!/usr/bin/env python3
"""
Build a publication-formatted two-tier Excel (.xlsx) and TSV table for the
three-way assembler benchmark (GetOrganelle, NOVOPlasty, MitoFinder).
Populates MitoFinder Coverage (X) from MEGAHIT k-mer multiplicity headers or,
if intermediate files were removed, via bwa-mem2 + samtools depth read mapping.
"""

import csv
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side

EMBEDDED_BENCHMARK_ROWS = [
    {"Sample": "DK4", "Cohort": "DK", "GO_Length_bp": 16192, "GO_Contigs": 1, "NP_Length_bp": 17006, "NP_Contigs": 1, "MF_Length_bp": 16264, "MF_mtDNA_Contigs": 1},
    {"Sample": "DK6", "Cohort": "DK", "GO_Length_bp": 16193, "GO_Contigs": 1, "NP_Length_bp": 19924, "NP_Contigs": 1, "MF_Length_bp": 16265, "MF_mtDNA_Contigs": 1},
    {"Sample": "DK8", "Cohort": "DK", "GO_Length_bp": 16193, "GO_Contigs": 1, "NP_Length_bp": 22032, "NP_Contigs": 1, "MF_Length_bp": 15317, "MF_mtDNA_Contigs": 3},
    {"Sample": "DK11", "Cohort": "DK", "GO_Length_bp": 16192, "GO_Contigs": 1, "NP_Length_bp": 17265, "NP_Contigs": 2, "MF_Length_bp": 16264, "MF_mtDNA_Contigs": 1},
    {"Sample": "DK14", "Cohort": "DK", "GO_Length_bp": 16192, "GO_Contigs": 1, "NP_Length_bp": 21132, "NP_Contigs": 10, "MF_Length_bp": 16833, "MF_mtDNA_Contigs": 29},
    {"Sample": "DK15", "Cohort": "DK", "GO_Length_bp": 16193, "GO_Contigs": 1, "NP_Length_bp": 17015, "NP_Contigs": 1, "MF_Length_bp": 18720, "MF_mtDNA_Contigs": 77},
    {"Sample": "DK16", "Cohort": "DK", "GO_Length_bp": 16192, "GO_Contigs": 1, "NP_Length_bp": 41020, "NP_Contigs": 6, "MF_Length_bp": 16689, "MF_mtDNA_Contigs": 3},
    {"Sample": "DK18", "Cohort": "DK", "GO_Length_bp": 16192, "GO_Contigs": 1, "NP_Length_bp": 17532, "NP_Contigs": 3, "MF_Length_bp": 10529, "MF_mtDNA_Contigs": 54},
    {"Sample": "KB1", "Cohort": "KB", "GO_Length_bp": 16191, "GO_Contigs": 1, "NP_Length_bp": 35305, "NP_Contigs": 7, "MF_Length_bp": 16653, "MF_mtDNA_Contigs": 1},
    {"Sample": "KB3", "Cohort": "KB", "GO_Length_bp": 16191, "GO_Contigs": 1, "NP_Length_bp": 22001, "NP_Contigs": 2, "MF_Length_bp": 16263, "MF_mtDNA_Contigs": 1},
    {"Sample": "KB5", "Cohort": "KB", "GO_Length_bp": 16191, "GO_Contigs": 1, "NP_Length_bp": 347, "NP_Contigs": 1, "MF_Length_bp": 16756, "MF_mtDNA_Contigs": 11},
    {"Sample": "KB6", "Cohort": "KB", "GO_Length_bp": 16191, "GO_Contigs": 1, "NP_Length_bp": 17015, "NP_Contigs": 1, "MF_Length_bp": 11849, "MF_mtDNA_Contigs": 23},
    {"Sample": "KB7", "Cohort": "KB", "GO_Length_bp": 15111, "GO_Contigs": 1, "NP_Length_bp": 17013, "NP_Contigs": 1, "MF_Length_bp": 15646, "MF_mtDNA_Contigs": 37},
    {"Sample": "KB8", "Cohort": "KB", "GO_Length_bp": 16191, "GO_Contigs": 1, "NP_Length_bp": 17276, "NP_Contigs": 2, "MF_Length_bp": 16606, "MF_mtDNA_Contigs": 17},
    {"Sample": "KB13", "Cohort": "KB", "GO_Length_bp": 16191, "GO_Contigs": 1, "NP_Length_bp": 17015, "NP_Contigs": 1, "MF_Length_bp": 18084, "MF_mtDNA_Contigs": 41},
    {"Sample": "KB15", "Cohort": "KB", "GO_Length_bp": 16191, "GO_Contigs": 1, "NP_Length_bp": 17015, "NP_Contigs": 1, "MF_Length_bp": 16229, "MF_mtDNA_Contigs": 37},
]


def sample_matches_path(path_obj, sample):
    return re.search(r"(?:^|[^A-Za-z0-9]){}(?:$|[^0-9])".format(re.escape(sample)), str(path_obj), re.IGNORECASE) is not None


def find_mitofinder_contig_fasta(base_dir, sample):
    candidates = [
        p for p in base_dir.rglob("*.fasta")
        if sample_matches_path(p, sample)
        and re.search(r"mitofinder", str(p), re.IGNORECASE)
        and re.search(r"mtDNA_contig|final_genes_NT", p.name, re.IGNORECASE)
        and not re.search(r"genes|proteins", p.name, re.IGNORECASE)
    ]
    if not candidates:
        candidates = [
            p for p in base_dir.rglob("*mtDNA_contig*.fasta")
            if sample_matches_path(p, sample)
        ]
    return sorted(candidates, key=lambda x: len(str(x)))[0] if candidates else None


def parse_fasta_seqs(fa_path):
    seqs = {}
    curr, chunks = None, []
    for line in fa_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(">"):
            if curr is not None:
                seqs[curr] = "".join(chunks).upper()
            curr = line[1:].strip()
            chunks = []
        else:
            chunks.append(line.strip())
    if curr is not None:
        seqs[curr] = "".join(chunks).upper()
    return seqs


def compute_mapped_depth(base_dir, sample, target_fa):
    bwa_bin = shutil.which("bwa-mem2") or shutil.which("bwa")
    sam_bin = shutil.which("samtools")
    if not bwa_bin or not sam_bin:
        return "NA"

    r1_cands = sorted(
        p for p in base_dir.rglob("*.f*q.gz")
        if sample_matches_path(p.name, sample)
        and re.search(r"(?:_R?1[._]|_1\.f)", p.name, re.IGNORECASE)
        and re.search(r"trim|clean|fastp|qc", str(p), re.IGNORECASE)
    )
    if not r1_cands:
        r1_cands = sorted(
            p for p in base_dir.rglob("*.f*q.gz")
            if sample_matches_path(p.name, sample)
            and re.search(r"(?:_R?1[._]|_1\.f)", p.name, re.IGNORECASE)
        )
    if not r1_cands:
        return "NA"

    r1 = r1_cands[0]
    r2_name = re.sub(r"(_R?)1([._])", r"\g<1>2\g<2>", r1.name, count=1)
    r2 = r1.parent / r2_name
    if not r2.is_file():
        return "NA"

    with tempfile.TemporaryDirectory() as tmpdir:
        ref_fa = Path(tmpdir) / "ref.fa"
        shutil.copy2(target_fa, ref_fa)
        subprocess.run([bwa_bin, "index", str(ref_fa)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        p_map = subprocess.Popen(
            [bwa_bin, "mem", "-t", "4", str(ref_fa), str(r1), str(r2)],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
        )
        p_sort = subprocess.Popen(
            [sam_bin, "sort", "-@", "2", "-o", str(Path(tmpdir) / "aln.bam")],
            stdin=p_map.stdout, stderr=subprocess.DEVNULL
        )
        p_map.stdout.close()
        p_sort.communicate()
        res = subprocess.run(
            [sam_bin, "depth", "-a", str(Path(tmpdir) / "aln.bam")],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True, check=True
        )
        depths = [int(line.split("\t")[2]) for line in res.stdout.splitlines() if line.strip()]
        if depths:
            return round(sum(depths) / float(len(depths)), 1)
    return "NA"


def extract_mf_coverage(base_dir, sample):
    mt_fa = find_mitofinder_contig_fasta(base_dir, sample)
    if mt_fa is None:
        return "NA"

    mt_seqs = parse_fasta_seqs(mt_fa)
    # 1. Check if multi= or cov= is directly in MitoFinder contig headers
    w_sum, tot_len = 0.0, 0
    for hdr, seq in mt_seqs.items():
        m = re.search(r"(?:multi|cov)=([0-9.]+)", hdr, re.IGNORECASE)
        if m:
            w_sum += float(m.group(1)) * len(seq)
            tot_len += len(seq)
    if tot_len > 0:
        return round(w_sum / float(tot_len), 1)

    # 2. Cross-reference sequence against MEGAHIT final.contigs.fa in the same sample folder
    sample_root = mt_fa.parent.parent
    megahit_fas = [p for p in sample_root.rglob("final.contigs.fa")]
    if megahit_fas:
        mh_seqs = parse_fasta_seqs(megahit_fas[0])
        mh_by_seq = {}
        for hdr, seq in mh_seqs.items():
            m = re.search(r"multi=([0-9.]+)", hdr)
            if m:
                mh_by_seq[seq] = float(m.group(1))
        for _, seq in mt_seqs.items():
            if seq in mh_by_seq:
                w_sum += mh_by_seq[seq] * len(seq)
                tot_len += len(seq)
        if tot_len > 0:
            return round(w_sum / float(tot_len), 1)

    # 3. Fallback: compute exact mapped base coverage via bwa-mem2 + samtools depth
    return compute_mapped_depth(base_dir, sample, mt_fa)


def main():
    base = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    found_tsv = next(base.rglob("three_way_benchmark_per_sample.tsv"), None)
    if found_tsv is not None:
        with found_tsv.open("r", encoding="utf-8") as fh:
            raw_rows = list(csv.DictReader(fh, delimiter="\t"))
        out_dir = found_tsv.parent
    else:
        raw_rows = EMBEDDED_BENCHMARK_ROWS
        out_dir = base / "benchmarks"
        out_dir.mkdir(parents=True, exist_ok=True)

    fallback_go = {
        "DK4": 66.6, "DK6": 145.5, "DK8": 526.1, "DK11": 123.4,
        "DK14": 509.5, "DK15": 518.2, "DK16": 513.8, "DK18": 526.5,
        "KB1": 37.4, "KB3": 61.4, "KB5": 431.1, "KB6": 552.0,
        "KB7": 539.4, "KB8": 518.0, "KB13": 508.4, "KB15": 518.1,
    }
    fallback_np = {
        "DK4": 74, "DK6": 128, "DK8": 496, "DK11": "NA",
        "DK14": "NA", "DK15": 1191, "DK16": "NA", "DK18": "NA",
        "KB1": "NA", "KB3": 61, "KB5": "NA", "KB6": 1129,
        "KB7": 657, "KB8": "NA", "KB13": 876, "KB15": 813,
    }

    pub_rows = []
    for r in raw_rows:
        s = str(r["Sample"]).strip()
        mf_cov = extract_mf_coverage(base, s)
        pub_rows.append({
            "Sample": s,
            "Locality": "Kuku Lake" if str(r["Cohort"]).strip() == "DK" else "Kakaban Lake",
            "GO_Length_bp": int(r["GO_Length_bp"]),
            "GO_Contigs": int(r["GO_Contigs"]),
            "GO_Coverage_X": fallback_go.get(s, "NA"),
            "NP_Length_bp": int(r["NP_Length_bp"]),
            "NP_Contigs": int(r["NP_Contigs"]),
            "NP_Coverage_X": fallback_np.get(s, "NA"),
            "MF_Length_bp": int(r["MF_Length_bp"]),
            "MF_Contigs": int(r["MF_mtDNA_Contigs"]),
            "MF_Coverage_X": mf_cov,
        })

    out_tsv = out_dir / "Table_S1_Three_Way_Assembler_Benchmark.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pub_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pub_rows)

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S1_Benchmark"

    font_bold = Font(name="Calibri", size=10, bold=True)
    font_data = Font(name="Calibri", size=10, bold=False)
    fill_hdr = PatternFill(start_color="EAEFF5", end_color="EAEFF5", fill_type="solid")
    thin = Side(style="thin", color="808080")
    med = Side(style="medium", color="000000")

    ws.cell(row=1, column=3, value="GetOrganelle")
    ws.merge_cells("C1:E1")
    ws.cell(row=1, column=6, value="NOVOPlasty")
    ws.merge_cells("F1:H1")
    ws.cell(row=1, column=9, value="MitoFinder")
    ws.merge_cells("I1:K1")

    for c_idx in range(1, 12):
        cell = ws.cell(row=1, column=c_idx)
        cell.font = font_bold
        cell.alignment = Alignment(horizontal="center", vertical="center")
        cell.fill = fill_hdr
        cell.border = Border(top=med, bottom=thin)

    subheaders = [
        "Sample", "Locality",
        "Length (bp)", "Contigs No.", "Coverage (X)",
        "Length (bp)", "Contigs No.", "Coverage (X)",
        "Length (bp)", "Contigs No.", "Coverage (X)",
    ]
    for c_idx, text in enumerate(subheaders, start=1):
        cell = ws.cell(row=2, column=c_idx, value=text)
        cell.font = font_bold
        cell.alignment = Alignment(horizontal="center" if c_idx > 2 else "left", vertical="center")
        cell.fill = fill_hdr
        cell.border = Border(bottom=med)

    for r_off, row in enumerate(pub_rows):
        r_num = 3 + r_off
        vals = [
            row["Sample"], row["Locality"],
            row["GO_Length_bp"], row["GO_Contigs"], row["GO_Coverage_X"],
            row["NP_Length_bp"], row["NP_Contigs"], row["NP_Coverage_X"],
            row["MF_Length_bp"], row["MF_Contigs"], row["MF_Coverage_X"],
        ]
        for c_idx, val in enumerate(vals, start=1):
            cell = ws.cell(row=r_num, column=c_idx, value=val)
            cell.font = font_data
            if c_idx <= 2:
                cell.alignment = Alignment(horizontal="left", vertical="center")
            elif val == "NA":
                cell.alignment = Alignment(horizontal="center", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="right", vertical="center")
                if c_idx in (3, 6, 9):
                    cell.number_format = "#,##0"
                elif c_idx in (4, 7, 10):
                    cell.number_format = "0"
                elif c_idx in (5, 11):
                    cell.number_format = "0.0"
            if r_off == len(pub_rows) - 1:
                cell.border = Border(bottom=med)

    widths = [10, 15, 13, 12, 13, 13, 12, 13, 13, 12, 13]
    for i, w in enumerate(widths, start=1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = w

    out_xlsx = out_dir / "Table_S1_Three_Way_Assembler_Benchmark.xlsx"
    wb.save(out_xlsx)
    print("Wrote publication Excel table:", out_xlsx)
    print("Wrote publication TSV table:", out_tsv)


if __name__ == "__main__":
    main()
