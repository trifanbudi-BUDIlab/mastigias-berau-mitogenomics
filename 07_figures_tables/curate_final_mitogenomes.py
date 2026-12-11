#!/usr/bin/env python3
"""
Collect 15 complete GetOrganelle assemblies + NOVOPlasty KB7, standardize
strand orientation against Mastigias_albipunctata_PP763744.fasta via blastn,
and trim KB7 terminal overhangs to match GetOrganelle KB boundaries.
Compatible with Python 3.6+.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def normalize_sample_id(raw_id):
    m = re.search(r"(DK\d+|KB\d+)$", str(raw_id).strip(), re.IGNORECASE)
    return m.group(1).upper() if m else str(raw_id).strip()


def read_single_fasta(fasta_path):
    """Read the longest sequence record from a FASTA file."""
    records = []
    header, chunks = None, []
    with fasta_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            records.append((header, "".join(chunks).upper()))
    if not records:
        raise ValueError("No FASTA records found in {}".format(fasta_path))
    return max(records, key=lambda x: len(x[1]))


def write_fasta(path, header, seq, width=80):
    with path.open("w", encoding="utf-8") as fh:
        fh.write(">{}\n".format(header))
        for i in range(0, len(seq), width):
            fh.write(seq[i : i + width] + "\n")


def seq_stats(seq):
    n_count = seq.count("N")
    atgc = len(seq) - n_count
    gc = ((seq.count("G") + seq.count("C")) / float(atgc) * 100.0) if atgc > 0 else 0.0
    return len(seq), gc, n_count


def run_blastn_top_hsp(query_seq, subject_path):
    """Align query_seq against subject_path and return the highest-bitscore HSP."""
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        tf.write(">query\n{}\n".format(query_seq))
        qpath = Path(tf.name)
    try:
        cmd = [
            "blastn",
            "-task", "megablast",
            "-query", str(qpath),
            "-subject", str(subject_path),
            "-outfmt", "6 qstart qend sstart send sstrand pident length bitscore",
        ]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, check=True)
        hsps = []
        for line in res.stdout.splitlines():
            parts = line.strip().split("\t")
            if len(parts) == 8:
                hsps.append({
                    "qstart": int(parts[0]),
                    "qend": int(parts[1]),
                    "sstart": int(parts[2]),
                    "send": int(parts[3]),
                    "sstrand": parts[4],
                    "pident": float(parts[5]),
                    "length": int(parts[6]),
                    "bitscore": float(parts[7]),
                })
        if not hsps:
            raise RuntimeError("No blastn hits found against {}".format(subject_path))
        return max(hsps, key=lambda x: x["bitscore"])
    finally:
        if qpath.exists():
            qpath.unlink()


def find_getorganelle_fasta(go_dir, short_id):
    sdir = go_dir / short_id
    if not sdir.is_dir():
        raise FileNotFoundError("GetOrganelle directory not found: {}".format(sdir))
    fastas = sorted(sdir.glob("*.path_sequence.fasta"))
    if not fastas:
        raise FileNotFoundError("No *.path_sequence.fasta found in {}".format(sdir))
    return fastas[0]


def find_novoplasty_kb7(np_dir):
    """Locate the rescued ~17 kb NOVOPlasty KB7 assembly FASTA."""
    candidates = []
    for p in sorted(np_dir.rglob("*.fasta")):
        if "KB7" in str(p).upper() and "SEED" not in p.name.upper():
            _, seq = read_single_fasta(p)
            if len(seq) >= 15500:
                candidates.append((len(seq), p))
    if not candidates:
        raise FileNotFoundError(
            "Could not auto-locate NOVOPlasty KB7 FASTA (>=15.5 kb) in {}. Pass --kb7-fasta explicitly.".format(np_dir)
        )
    candidates.sort(key=lambda x: x[0], reverse=True)
    return candidates[0][1]


def main():
    parser = argparse.ArgumentParser(description="Curate, orient, and trim 16 finalized Mastigias mitogenomes.")
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/manifests/DK_KB_samples.txt"),
    )
    parser.add_argument(
        "--go-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/getorganelle_results"),
    )
    parser.add_argument(
        "--np-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/assemblies/novoplasty"),
    )
    parser.add_argument(
        "--kb7-fasta",
        type=Path,
        default=None,
        help="Optional explicit path to NOVOPlasty KB7 FASTA.",
    )
    parser.add_argument(
        "--reference",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/references/Mastigias_albipunctata_PP763744.fasta"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/assemblies/curated_final"),
    )
    args = parser.parse_args()

    if shutil.which("blastn") is None:
        sys.exit("Error: blastn not found in PATH. Activate your mitogenome or mitofinder environment first.")

    samples = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    indiv_dir = args.out_dir / "individual"
    indiv_dir.mkdir(parents=True, exist_ok=True)

    curated_seqs = {}
    audit_rows = []

    # Step 1: Orient all 15 GetOrganelle assemblies against PP763744
    for sample in samples:
        if sample == "KB7":
            continue
        fasta_path = find_getorganelle_fasta(args.go_dir, sample)
        _, raw_seq = read_single_fasta(fasta_path)
        hsp = run_blastn_top_hsp(raw_seq, args.reference)

        if hsp["sstrand"] == "minus":
            oriented_seq = revcomp(raw_seq)
            action = "Reverse_Complemented"
        else:
            oriented_seq = raw_seq
            action = "Kept_Forward"

        curated_seqs[sample] = oriented_seq
        out_fa = indiv_dir / "{}_curated.fasta".format(sample)
        write_fasta(out_fa, sample, oriented_seq)

        flen, fgc, fn = seq_stats(oriented_seq)
        audit_rows.append({
            "Sample": sample,
            "Source_Assembler": "GetOrganelle",
            "Original_Length_bp": len(raw_seq),
            "Strand_vs_PP763744": hsp["sstrand"],
            "Action_Taken": action,
            "Trim_5p_bp": 0,
            "Trim_3p_bp": 0,
            "Final_Length_bp": flen,
            "Final_GC_Percent": "{:.2f}".format(fgc),
            "N_Count": fn,
            "Source_FASTA": str(fasta_path),
        })

    # Step 2: Orient NOVOPlasty KB7 against PP763744, then trim overhangs to match oriented GetOrganelle KB1
    kb7_path = args.kb7_fasta if args.kb7_fasta else find_novoplasty_kb7(args.np_dir)
    _, kb7_raw = read_single_fasta(kb7_path)
    kb7_ref_hsp = run_blastn_top_hsp(kb7_raw, args.reference)

    if kb7_ref_hsp["sstrand"] == "minus":
        kb7_oriented = revcomp(kb7_raw)
        orient_action = "Reverse_Complemented"
    else:
        kb7_oriented = kb7_raw
        orient_action = "Kept_Forward"

    anchor_sample = "KB1" if "KB1" in curated_seqs else next(iter(curated_seqs))
    anchor_fa = indiv_dir / "{}_curated.fasta".format(anchor_sample)
    anchor_len = len(curated_seqs[anchor_sample])

    trim_hsp = run_blastn_top_hsp(kb7_oriented, anchor_fa)
    # Extrapolate 1-based coordinates to exact 5' and 3' boundaries of anchor_sample
    start_1based = max(1, trim_hsp["qstart"] - (trim_hsp["sstart"] - 1))
    end_1based = min(len(kb7_oriented), trim_hsp["qend"] + (anchor_len - trim_hsp["send"]))

    kb7_trimmed = kb7_oriented[start_1based - 1 : end_1based]
    trim_5p = start_1based - 1
    trim_3p = len(kb7_oriented) - end_1based

    curated_seqs["KB7"] = kb7_trimmed
    write_fasta(indiv_dir / "KB7_curated.fasta", "KB7", kb7_trimmed)

    flen, fgc, fn = seq_stats(kb7_trimmed)
    audit_rows.append({
        "Sample": "KB7",
        "Source_Assembler": "NOVOPlasty",
        "Original_Length_bp": len(kb7_raw),
        "Strand_vs_PP763744": kb7_ref_hsp["sstrand"],
        "Action_Taken": "{}+Trimmed_to_{}".format(orient_action, anchor_sample),
        "Trim_5p_bp": trim_5p,
        "Trim_3p_bp": trim_3p,
        "Final_Length_bp": flen,
        "Final_GC_Percent": "{:.2f}".format(fgc),
        "N_Count": fn,
        "Source_FASTA": str(kb7_path),
    })

    # Step 3: Write combined multi-FASTA in manifest order and export audit TSV
    combined_fa = args.out_dir / "Mastigias_16_curated_oriented.fasta"
    with combined_fa.open("w", encoding="utf-8") as fh:
        for sample in samples:
            seq = curated_seqs[sample]
            fh.write(">{}\n".format(sample))
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    audit_rows_ordered = sorted(audit_rows, key=lambda r: samples.index(r["Sample"]))
    audit_tsv = args.out_dir / "curation_audit_report.tsv"
    fieldnames = [
        "Sample", "Source_Assembler", "Original_Length_bp", "Strand_vs_PP763744",
        "Action_Taken", "Trim_5p_bp", "Trim_3p_bp", "Final_Length_bp",
        "Final_GC_Percent", "N_Count", "Source_FASTA",
    ]
    with audit_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(audit_rows_ordered)

    print("Wrote 16 individual curated FASTAs to: {}".format(indiv_dir))
    print("Wrote combined multi-FASTA to: {}".format(combined_fa))
    print("Wrote curation audit table to: {}".format(audit_tsv))


if __name__ == "__main__":
    main()
