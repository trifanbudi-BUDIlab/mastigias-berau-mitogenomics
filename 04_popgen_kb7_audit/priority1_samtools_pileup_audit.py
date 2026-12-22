#!/usr/bin/env python3
"""
Map all 16 fastp-trimmed libraries against DK4 (16,192 bp) and compute:
  1. True unbiased mitochondrial read depth & terminal soft-clip counts (exported to Table_S2)
  2. Exact per-site base counts & allele fractions via `samtools mpileup` (no bcftools required)
     across all KB7-private SNP positions in KB7, the other 7 DKB samples, and 8 DKK samples.
"""

import csv
import re
import shlex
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


def parse_pileup_bases(ref_base, pileup_str):
    """Count A, C, G, T observations from a samtools mpileup base string."""
    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    i = 0
    n = len(pileup_str)
    ref_u = ref_base.upper()
    while i < n:
        ch = pileup_str[i]
        if ch in ".,":
            if ref_u in counts:
                counts[ref_u] += 1
            i += 1
        elif ch in "ACGTacgt":
            counts[ch.upper()] += 1
            i += 1
        elif ch == "^":
            i += 2
        elif ch in "+-":
            i += 1
            num_s = ""
            while i < n and pileup_str[i].isdigit():
                num_s += pileup_str[i]
                i += 1
            indel_len = int(num_s) if num_s else 0
            i += indel_len
        else:
            i += 1
    return counts


def main():
    base_dir = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    fsa_path = base_dir / "genbank_submission/Mastigias_16_berau_mitogenomes.fsa"
    out_dir = base_dir / "manuscript_figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    env_bin = Path("/data/users/fscitfbu/miniforge3/envs/mitogenome/bin")
    bwa_bin = str(env_bin / "bwa-mem2") if (env_bin / "bwa-mem2").exists() else shutil.which("bwa-mem2")
    sam_bin = str(env_bin / "samtools") if (env_bin / "samtools").exists() else shutil.which("samtools")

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

            cmd = (
                f"set -o pipefail; "
                f"{shlex.quote(bwa_bin)} mem -t 4 {shlex.quote(str(ref_fa))} {shlex.quote(str(r1))} {shlex.quote(str(r2))} 2>/dev/null "
                f"| {shlex.quote(sam_bin)} view -b -F 4 - "
                f"| {shlex.quote(sam_bin)} sort -@ 2 -T {shlex.quote(str(sort_tmp))} -o {shlex.quote(str(bam_out))}"
            )
            subprocess.run(["bash", "-c", cmd], check=True)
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
            sc_5p = sum(1 for aln in view.stdout.splitlines() if int(aln.split("\t")[3]) <= 5 and re.match(r"^\d+S", aln.split("\t")[5]))
            sc_3p = sum(1 for aln in view.stdout.splitlines() if int(aln.split("\t")[3]) >= 16050 and re.search(r"\d+S$", aln.split("\t")[5]))

            depth_rows.append({
                "Sample": s,
                "True_Mean_Depth_X": f"{mean_all:.1f}",
                "TIR_5p_1_105_X": f"{mean_5p_tir:.1f}",
                "Region_5p_1_1080_X": f"{mean_5p_1080:.1f}",
                "TIR_3p_16088_16192_X": f"{mean_3p_tir:.1f}",
                "SoftClip_5p_End": sc_5p,
                "SoftClip_3p_End": sc_3p,
            })

        all_depths = [float(r["True_Mean_Depth_X"]) for r in depth_rows]
        dk_depths = [float(r["True_Mean_Depth_X"]) for r in depth_rows if r["Sample"].startswith("DK")]
        kb_depths = [float(r["True_Mean_Depth_X"]) for r in depth_rows if r["Sample"].startswith("KB")]
        mean_all_16 = sum(all_depths) / 16.0
        sd_all_16 = (sum((x - mean_all_16) ** 2 for x in all_depths) / 15.0) ** 0.5
        print(f"True mapped depth across all 16 libraries: {mean_all_16:.1f} ± {sd_all_16:.1f}X (DKK mean={sum(dk_depths)/8:.1f}X, DKB mean={sum(kb_depths)/8:.1f}X)")

        mp = subprocess.run(
            [sam_bin, "mpileup", "-f", str(ref_fa), "-d", "2000", "-q", "20", "-Q", "20"] + bam_list,
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True, check=True
        )

        kb7_idx = SAMPLES.index("KB7")
        kb_other_idxs = [i for i, s in enumerate(SAMPLES) if s.startswith("KB") and s != "KB7"]
        dk_idxs = [i for i, s in enumerate(SAMPLES) if s.startswith("DK")]

        kb7_private_afs = []
        kb7_private_dps = []
        kb7_core_leak_afs = []
        other_kb_max_af = 0.0
        dk_max_af = 0.0

        for line in mp.stdout.splitlines():
            cols = line.split("\t")
            if len(cols) < 3 + 3 * len(SAMPLES):
                continue
            ref_b = cols[2].upper()
            if ref_b not in "ACGT":
                continue

            sample_counts = []
            sample_major = []
            for idx in range(len(SAMPLES)):
                bases_str = cols[3 + idx * 3 + 1]
                cnts = parse_pileup_bases(ref_b, bases_str)
                sample_counts.append(cnts)
                maj_b = max(cnts, key=cnts.get)
                sample_major.append(maj_b if cnts[maj_b] > 0 else ref_b)

            kb7_b = sample_major[kb7_idx]
            other_kb_bs = {sample_major[i] for i in kb_other_idxs}
            if len(other_kb_bs) == 1:
                core_kb_b = next(iter(other_kb_bs))
                if kb7_b != core_kb_b:
                    c7 = sample_counts[kb7_idx]
                    tot7 = sum(c7.values())
                    if tot7 > 0:
                        kb7_private_afs.append(c7[kb7_b] / float(tot7))
                        kb7_private_dps.append(tot7)
                        kb7_core_leak_afs.append(c7[core_kb_b] / float(tot7))
                    for i in kb_other_idxs:
                        co = sample_counts[i]
                        toto = sum(co.values())
                        if toto > 0:
                            other_kb_max_af = max(other_kb_max_af, co[kb7_b] / float(toto))
                    for i in dk_idxs:
                        cd = sample_counts[i]
                        totd = sum(cd.values())
                        if totd > 0:
                            dk_max_af = max(dk_max_af, cd[kb7_b] / float(totd))

        if kb7_private_afs:
            print(
                f"KB7-private SNPs verified directly from read pileups: n={len(kb7_private_afs)} | "
                f"Mean KB7 site depth={sum(kb7_private_dps)/len(kb7_private_dps):.1f}X | "
                f"Mean KB7 alt AF={sum(kb7_private_afs)/len(kb7_private_afs):.4f} (min={min(kb7_private_afs):.4f}) | "
                f"Mean core-DKB allele fraction in KB7={sum(kb7_core_leak_afs)/len(kb7_core_leak_afs):.4f} | "
                f"Max KB7-allele fraction in other 7 DKB={other_kb_max_af:.4f} | "
                f"Max KB7-allele fraction in 8 DKK={dk_max_af:.4f}"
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
