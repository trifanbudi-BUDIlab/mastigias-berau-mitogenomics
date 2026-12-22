#!/usr/bin/env python3
"""
Map all 16 fastp-trimmed libraries directly against DK4 (16,192 bp) using scratch
space under /data/users/fscitfbu/jellyfish_mitogenome/tmp_map (avoiding /tmp limits):
  - True unbiased mitochondrial read depth per library (no GetOrganelle 500x cap)
  - Terminal read depth & soft-clip counts at the 5' (1..105 TIR) and 3' (16088..16192 TIR) ends
  - Per-site read depth and allele fractions across all KB7-private SNPs in KB7 and
    all other 15 libraries (excluding cross-lane contamination / index hopping)
"""

import csv
import re
import shutil
import subprocess
from pathlib import Path

SAMPLES = [
    "DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18",
    "KB1", "KB3", "KB5", "KB6", "KB7", "KB8", "KB13", "KB15",
]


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


def main():
    base_dir = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    fsa_path = base_dir / "genbank_submission/Mastigias_16_berau_mitogenomes.fsa"
    out_dir = base_dir / "manuscript_figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    env_bin = Path("/data/users/fscitfbu/miniforge3/envs/mitogenome/bin")
    bwa_bin = str(env_bin / "bwa-mem2") if (env_bin / "bwa-mem2").exists() else shutil.which("bwa-mem2")
    sam_bin = str(env_bin / "samtools") if (env_bin / "samtools").exists() else shutil.which("samtools")
    bcf_bin = str(env_bin / "bcftools") if (env_bin / "bcftools").exists() else shutil.which("bcftools")

    seqs, cur = {}, None
    for line in fsa_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(">"):
            cur = line[1:].strip().split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(re.sub(r"\s+", "", line).upper())
    seqs = {k: "".join(v) for k, v in seqs.items()}

    scratch = base_dir / "tmp_map_audit"
    if scratch.exists():
        shutil.rmtree(scratch)
    scratch.mkdir(parents=True)

    try:
        ref_fa = scratch / "DK4_ref.fa"
        ref_fa.write_text(f">DK4\n{seqs['DK4']}\n", encoding="utf-8")
        subprocess.run([bwa_bin, "index", str(ref_fa)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        subprocess.run([sam_bin, "faidx", str(ref_fa)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

        bam_list = []
        depth_rows = []
        for s in SAMPLES:
            r1, r2 = find_trimmed_fastqs(base_dir, s)
            if r1 is None or r2 is None:
                raise FileNotFoundError(f"Could not find trimmed FASTQs for {s}")

            bam_out = scratch / f"{s}.bam"
            sort_tmp = scratch / f"{s}_sort"
            # Retain only mapped reads (-F 4) in BAM to keep disk footprint tiny (<20 MB/sample)
            p1 = subprocess.Popen(
                [bwa_bin, "mem", "-t", "4", str(ref_fa), str(r1), str(r2)],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE
            )
            p2 = subprocess.Popen(
                [sam_bin, "view", "-b", "-F", "4", "-"],
                stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE
            )
            p3 = subprocess.Popen(
                [sam_bin, "sort", "-@", "2", "-T", str(sort_tmp), "-o", str(bam_out)],
                stdin=p2.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE
            )
            p1.stdout.close()
            p2.stdout.close()
            _, err3 = p3.communicate()
            _, err2 = p2.communicate()
            _, err1 = p1.communicate()
            if p1.returncode != 0 or p2.returncode != 0 or p3.returncode != 0:
                raise RuntimeError(
                    f"Mapping pipeline failed for {s}: bwa={p1.returncode} ({err1.decode(errors='replace')}), "
                    f"view={p2.returncode} ({err2.decode(errors='replace')}), "
                    f"sort={p3.returncode} ({err3.decode(errors='replace')})"
                )

            subprocess.run([sam_bin, "index", str(bam_out)], check=True)
            bam_list.append(str(bam_out))

            dep = subprocess.run([sam_bin, "depth", "-a", str(bam_out)], stdout=subprocess.PIPE, universal_newlines=True, check=True)
            depths = [int(line.split("\t")[2]) for line in dep.stdout.splitlines() if line.strip()]
            mean_all = sum(depths) / len(depths)
            mean_5p_tir = sum(depths[:105]) / 105.0
            mean_5p_1080 = sum(depths[:1080]) / 1080.0
            mean_3p_tir = sum(depths[16087:]) / len(depths[16087:])

            view = subprocess.run(
                [sam_bin, "view", "-F", "2308", str(bam_out), "DK4:1-15", "DK4:16178-16192"],
                stdout=subprocess.PIPE, universal_newlines=True
            )
            sc_5p = 0
            sc_3p = 0
            for aln in view.stdout.splitlines():
                cols = aln.split("\t")
                pos = int(cols[3])
                cigar = cols[5]
                if pos <= 5 and re.match(r"^\d+S", cigar):
                    sc_5p += 1
                if pos >= 16050 and re.search(r"\d+S$", cigar):
                    sc_3p += 1

            depth_rows.append({
                "Sample": s,
                "True_Mean_Depth_X": f"{mean_all:.1f}",
                "TIR_5p_1_105_X": f"{mean_5p_tir:.1f}",
                "Region_5p_1_1080_X": f"{mean_5p_1080:.1f}",
                "TIR_3p_16088_16192_X": f"{mean_3p_tir:.1f}",
                "SoftClip_5p_End": sc_5p,
                "SoftClip_3p_End": sc_3p,
            })
            print(
                f"{s:4s} | TrueDepth={mean_all:6.1f}X | 5'TIR={mean_5p_tir:6.1f}X | "
                f"5'(1..1080)={mean_5p_1080:6.1f}X | 3'TIR={mean_3p_tir:6.1f}X | "
                f"SoftClip(5'/3')={sc_5p}/{sc_3p}"
            )

        mp = subprocess.Popen(
            [bcf_bin, "mpileup", "-f", str(ref_fa), "-d", "2000", "-a", "FORMAT/AD,FORMAT/DP", "-Ou"] + bam_list,
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
        )
        call = subprocess.run(
            [bcf_bin, "call", "-mv", "--ploidy", "1", "-Ov"],
            stdin=mp.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True
        )
        mp.stdout.close()
        mp.wait()

        kb7_idx = SAMPLES.index("KB7")
        kb_other_idxs = [i for i, s in enumerate(SAMPLES) if s.startswith("KB") and s != "KB7"]
        dk_idxs = [i for i, s in enumerate(SAMPLES) if s.startswith("DK")]
        kb7_private_afs = []
        other_kb_max_af = 0.0
        dk_max_af = 0.0

        for line in call.stdout.splitlines():
            if line.startswith("#") or not line.strip():
                continue
            cols = line.split("\t")
            if len(cols[3]) != 1 or len(cols[4]) != 1:
                continue
            fmt = cols[8].split(":")
            if "AD" not in fmt:
                continue
            ad_i = fmt.index("AD")
            gts = [c.split(":")[0] for c in cols[9:]]
            ads = [[int(x) for x in c.split(":")[ad_i].split(",")] for c in cols[9:]]
            if gts[kb7_idx] == "1" and all(gts[i] == "0" for i in kb_other_idxs):
                tot_kb7 = sum(ads[kb7_idx])
                if tot_kb7 > 0:
                    kb7_private_afs.append(ads[kb7_idx][1] / float(tot_kb7))
                for i in kb_other_idxs:
                    tot_o = sum(ads[i])
                    if tot_o > 0:
                        other_kb_max_af = max(other_kb_max_af, ads[i][1] / float(tot_o))
                for i in dk_idxs:
                    tot_d = sum(ads[i])
                    if tot_d > 0:
                        dk_max_af = max(dk_max_af, ads[i][1] / float(tot_d))

        if kb7_private_afs:
            print(
                f"\nKB7-private biallelic SNPs verified by direct read mapping: n={len(kb7_private_afs)} | "
                f"Mean KB7 alt allele fraction = {sum(kb7_private_afs)/len(kb7_private_afs):.4f} "
                f"(min={min(kb7_private_afs):.4f}) | Max alt allele fraction in other 7 DKB = {other_kb_max_af:.4f} | "
                f"Max alt allele fraction in 8 DKK = {dk_max_af:.4f}"
            )

        out_tsv = out_dir / "Table_S2_true_mapped_depth_and_termini.tsv"
        with out_tsv.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(depth_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(depth_rows)
        print(f"Saved true mapped depth & terminal soft-clip table to {out_tsv}")
    finally:
        if scratch.exists():
            shutil.rmtree(scratch)


if __name__ == "__main__":
    main()
