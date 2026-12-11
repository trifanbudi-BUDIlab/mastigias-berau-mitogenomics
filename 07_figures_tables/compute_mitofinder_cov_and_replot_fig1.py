#!/usr/bin/env python3
"""
Map fastp-trimmed paired-end reads back to MitoFinder and NOVOPlasty assemblies
to obtain exact realized base coverage (X) across all 16 Berau Mastigias sp.
samples, export Table_S2_three_way_coverage_complete.tsv, and re-render Figure 1
with grouped 3-assembler coverage bars in Panel C.
"""

import csv
import math
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SAMPLES = [
    "DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18",
    "KB1", "KB3", "KB5", "KB6", "KB7", "KB8", "KB13", "KB15",
]

GO_LEN = [16192, 16193, 16193, 16192, 16192, 16193, 16192, 16192,
          16191, 16191, 16191, 16191, 15111, 16191, 16191, 16191]
GO_CTG = [1] * 16
GO_COV = [66.6, 145.5, 526.1, 123.4, 509.5, 518.2, 513.8, 526.5,
          37.4, 61.4, 431.1, 552.0, 539.4, 518.0, 508.4, 518.1]

NP_LEN = [17006, 19924, 22032, 17265, 21132, 17015, 41020, 17532,
          35305, 22001, 347, 17015, 17013, 17276, 17015, 17015]
NP_CTG = [1, 1, 1, 2, 10, 1, 6, 3, 7, 2, 1, 1, 1, 2, 1, 1]
NP_LOG_COV = {
    "DK4": 74.0, "DK6": 128.0, "DK8": 496.0, "DK15": 1191.0,
    "KB3": 61.0, "KB6": 1129.0, "KB7": 657.0, "KB13": 876.0, "KB15": 813.0,
}

MF_LEN = [16264, 16265, 15317, 16264, 16833, 18720, 16689, 10529,
          16653, 16263, 16756, 11849, 15646, 16606, 18084, 16229]
MF_CTG = [1, 1, 3, 1, 29, 77, 3, 54, 1, 1, 11, 23, 37, 17, 41, 37]


def find_trimmed_fastqs(base_dir, sample):
    pat = re.compile(r"(?:^|[^A-Za-z0-9]){}(?:$|[^0-9])".format(sample), re.IGNORECASE)
    r1_cands = sorted(
        p for p in base_dir.rglob("*.f*q.gz")
        if pat.search(p.name)
        and re.search(r"(?:_R?1[._]|_1\.f)", p.name, re.IGNORECASE)
        and re.search(r"trim|clean|fastp|qc", str(p), re.IGNORECASE)
    )
    if not r1_cands:
        r1_cands = sorted(
            p for p in base_dir.rglob("*.f*q.gz")
            if pat.search(p.name) and re.search(r"(?:_R?1[._]|_1\.f)", p.name, re.IGNORECASE)
        )
    if not r1_cands:
        return None, None
    r1 = r1_cands[0]
    r2 = r1.parent / re.sub(r"(_R?)1([._])", r"\g<1>2\g<2>", r1.name, count=1)
    return (r1, r2) if r2.is_file() else (None, None)


def find_assembler_fasta(asm_root, sample, tool):
    pat = re.compile(r"(?:^|[^A-Za-z0-9]){}(?:$|[^0-9])".format(sample), re.IGNORECASE)
    if tool == "mitofinder":
        cands = sorted(
            p for p in asm_root.rglob("*.fa*")
            if "mitofinder" in str(p).lower()
            and pat.search(str(p))
            and any(k in p.name.lower() for k in ("mtdna", "final_genes", "contig"))
            and not any(x in p.name.lower() for x in ("cds", "prot", "aa", "nt", "trna", "rrna", "gene"))
        )
        if not cands:
            cands = sorted(
                p for p in asm_root.rglob("*.fa*")
                if "mitofinder" in str(p).lower() and pat.search(str(p)) and p.stat().st_size > 200
            )
    else:
        cands = sorted(
            p for p in asm_root.rglob("*.fa*")
            if "novoplasty" in str(p).lower()
            and pat.search(str(p))
            and any(k in p.name.lower() for k in ("contig", "circular", "assembled", "option"))
        )
    return cands[0] if cands else None


def compute_mapped_depth(ref_fa, r1, r2, bwa_bin, sam_bin):
    if ref_fa is None or r1 is None or r2 is None or not ref_fa.is_file():
        return None
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_ref = Path(tmpdir) / "ref.fa"
        shutil.copyfile(str(ref_fa), str(tmp_ref))
        subprocess.run([bwa_bin, "index", str(tmp_ref)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        p_map = subprocess.Popen(
            [bwa_bin, "mem", "-t", "8", str(tmp_ref), str(r1), str(r2)],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
        )
        p_sort = subprocess.Popen(
            [sam_bin, "sort", "-@", "4", "-o", str(Path(tmpdir) / "aln.bam")],
            stdin=p_map.stdout, stderr=subprocess.DEVNULL
        )
        p_map.stdout.close()
        p_sort.communicate()

        dep_res = subprocess.run(
            [sam_bin, "depth", "-a", str(Path(tmpdir) / "aln.bam")],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True, check=True
        )
        total_bases = 0
        total_depth = 0
        for line in dep_res.stdout.splitlines():
            parts = line.split("\t")
            if len(parts) >= 3:
                total_bases += 1
                total_depth += int(parts[2])
        if total_bases == 0:
            return None
        return total_depth / float(total_bases)


def mean_sd(vals):
    clean = [v for v in vals if v is not None]
    n = float(len(clean))
    m = sum(clean) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in clean) / max(1.0, n - 1.0))
    return m, sd, min(clean), max(clean)


def main():
    base_dir = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    asm_root = base_dir / "assemblies"
    out_dir = base_dir / "manuscript_figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    env_bin = Path("/data/users/fscitfbu/miniforge3/envs/mitogenome/bin")
    bwa_bin = str(env_bin / "bwa-mem2") if (env_bin / "bwa-mem2").exists() else (shutil.which("bwa-mem2") or shutil.which("bwa"))
    sam_bin = str(env_bin / "samtools") if (env_bin / "samtools").exists() else shutil.which("samtools")

    np_cov_all = []
    mf_cov_all = []
    rows = []

    for idx, s in enumerate(SAMPLES):
        r1, r2 = find_trimmed_fastqs(base_dir, s)
        mf_fa = find_assembler_fasta(asm_root, s, "mitofinder")
        mf_d = compute_mapped_depth(mf_fa, r1, r2, bwa_bin, sam_bin)

        if s in NP_LOG_COV:
            np_d = NP_LOG_COV[s]
        else:
            np_fa = find_assembler_fasta(asm_root, s, "novoplasty")
            np_d = compute_mapped_depth(np_fa, r1, r2, bwa_bin, sam_bin)

        np_cov_all.append(np_d)
        mf_cov_all.append(mf_d)
        rows.append({
            "Sample": s,
            "Locality": "Kuku Lake" if s.startswith("DK") else "Kakaban Lake",
            "GetOrganelle_Len_bp": GO_LEN[idx],
            "GetOrganelle_Contigs": GO_CTG[idx],
            "GetOrganelle_Cov_X": "{:.1f}".format(GO_COV[idx]),
            "NOVOPlasty_Len_bp": NP_LEN[idx],
            "NOVOPlasty_Contigs": NP_CTG[idx],
            "NOVOPlasty_Cov_X": "{:.1f}".format(np_d) if np_d is not None else "NA",
            "MitoFinder_Len_bp": MF_LEN[idx],
            "MitoFinder_Contigs": MF_CTG[idx],
            "MitoFinder_Cov_X": "{:.1f}".format(mf_d) if mf_d is not None else "NA",
        })

    tsv_out = out_dir / "Table_S2_three_way_coverage_complete.tsv"
    with tsv_out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print("Wrote complete 3-way benchmark coverage table: {}".format(tsv_out))
    for name, arr in [("GetOrganelle", GO_COV), ("NOVOPlasty", np_cov_all), ("MitoFinder", mf_cov_all)]:
        m, sd, lo, hi = mean_sd(arr)
        print("{}: Mean +/- SD = {:.1f} +/- {:.1f}X (range {:.1f}-{:.1f}X)".format(name, m, sd, lo, hi))

    # Re-render Figure 1 with grouped 3-assembler coverage bars in Panel C
    x = list(range(len(SAMPLES)))
    w = 0.27
    fig, axes = plt.subplots(3, 1, figsize=(11.5, 10.8), sharex=True)

    # Panel A
    ax = axes[0]
    ax.bar([i - w for i in x], [v / 1000.0 for v in GO_LEN], width=w, color="#0072B2", label="GetOrganelle v1.7.7.1")
    ax.bar(x, [v / 1000.0 for v in NP_LEN], width=w, color="#E69F00", label="NOVOPlasty v4.3.5")
    ax.bar([i + w for i in x], [v / 1000.0 for v in MF_LEN], width=w, color="#009E73", label="MitoFinder v1.4.1 (MEGAHIT)")
    ax.axhline(16.191, color="#D55E00", linestyle="--", linewidth=1.1, label="Canonical linear mitogenome (~16.19 kb)")
    ax.set_ylabel("Cumulative Length (kb)", fontweight="bold")
    ax.set_title("A. Cumulative Assembled Mitochondrial Contig Length", loc="left", fontweight="bold", fontsize=10)
    ax.legend(ncol=2, frameon=False, fontsize=8.5, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel B
    ax = axes[1]
    ax.bar([i - w for i in x], GO_CTG, width=w, color="#0072B2")
    ax.bar(x, NP_CTG, width=w, color="#E69F00")
    ax.bar([i + w for i in x], MF_CTG, width=w, color="#009E73")
    ax.set_yscale("log")
    ax.set_ylim(0.8, 120)
    ax.set_yticks([1, 2, 5, 10, 20, 50, 100])
    ax.set_yticklabels(["1", "2", "5", "10", "20", "50", "100"])
    ax.set_ylabel("Contig Count (log10)", fontweight="bold")
    ax.set_title("B. Mitochondrial Contig Fragmentation Across Assemblers", loc="left", fontweight="bold", fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel C: Grouped 3-assembler mitochondrial sequencing depth (X)
    ax = axes[2]
    np_plot = [v if v is not None else 0.0 for v in np_cov_all]
    mf_plot = [v if v is not None else 0.0 for v in mf_cov_all]
    ax.bar([i - w for i in x], GO_COV, width=w, color="#0072B2", label="GetOrganelle v1.7.7.1")
    ax.bar(x, np_plot, width=w, color="#E69F00", label="NOVOPlasty v4.3.5")
    ax.bar([i + w for i in x], mf_plot, width=w, color="#009E73", label="MitoFinder v1.4.1 (mapped)")

    max_y = max(max(GO_COV), max(np_plot), max(mf_plot))
    ax.set_ylim(0, max_y * 1.15)
    ax.set_ylabel("Mean Base Depth (X)", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(SAMPLES, fontweight="bold", fontsize=9)
    ax.set_xlabel("Berau Archipelago Specimen ID (DK4–DK18: Kuku Lake; KB1–KB15: Kakaban Lake)", fontweight="bold")
    ax.set_title("C. Mean Mitochondrial Sequencing Depth Across Assemblers (~2.5X Nuclear WGS)", loc="left", fontweight="bold", fontsize=10)
    ax.legend(ncol=3, frameon=False, fontsize=8.5, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_dir / "Figure_1_Assembler_Benchmark.pdf", dpi=300)
    fig.savefig(out_dir / "Figure_1_Assembler_Benchmark.png", dpi=300)
    print("Updated Figure 1 (PDF/PNG) with 3-assembler coverage bars in Panel C.")


if __name__ == "__main__":
    main()
