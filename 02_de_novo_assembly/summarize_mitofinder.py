#!/usr/bin/env python3
"""
Parse MitoFinder Final_Results across all 16 Mastigias sp. samples,
filter for primary ~31-32% GC mitochondrial contigs, and export a TSV table.
"""

import argparse
import csv
import re
from pathlib import Path


def parse_infos_file(infos_path: Path):
    """Parse MitoFinder *_mtDNA_contig*.infos file into a list of contig dicts."""
    text = infos_path.read_text(encoding="utf-8", errors="replace")
    blocks = re.split(r"Statistics for contig\s+(\d+):", text)
    contigs = []
    # blocks: [prefix, contig_num, body, contig_num, body, ...]
    for i in range(1, len(blocks), 2):
        contig_idx = blocks[i].strip()
        body = blocks[i + 1]
        name_m = re.search(r"Initial contig name:\s*(\S+)", body)
        len_m = re.search(r"Length:\s*(\d+)", body)
        gc_m = re.search(r"GC content:\s*([\d.]+)%", body)
        if name_m and len_m and gc_m:
            contigs.append({
                "contig_idx": contig_idx,
                "initial_name": name_m.group(1),
                "length": int(len_m.group(1)),
                "gc": float(gc_m.group(1)),
            })
    return contigs


def count_ns_in_fasta(fasta_path: Path) -> int:
    """Count ambiguous N/n bases in a FASTA file."""
    if not fasta_path.is_file():
        return -1
    n_count = 0
    with fasta_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                n_count += line.strip().upper().count("N")
    return n_count


def parse_gff_features(gff_path: Path) -> dict:
    """Count CDS, rRNA, tRNA features and check for dpo and orf314."""
    stats = {"cds": 0, "rrna": 0, "trna": 0, "has_dpo": "No", "has_orf314": "No"}
    if not gff_path.is_file():
        return stats
    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ftype, attrs = parts[2], parts[8].lower()
            if ftype == "CDS":
                stats["cds"] += 1
                if "dpo" in attrs:
                    stats["has_dpo"] = "Yes"
                if "orf314" in attrs:
                    stats["has_orf314"] = "Yes"
            elif ftype == "rRNA":
                stats["rrna"] += 1
            elif ftype == "tRNA":
                stats["trna"] += 1
    return stats


def find_final_results_dir(base_dir: Path, sample: str):
    """Locate the MitoFinder Final_Results folder, prioritizing *_arwen runs."""
    candidates = [
        base_dir / f"{sample}_arwen",
        base_dir / sample,
    ]
    for cand in candidates:
        if not cand.is_dir():
            continue
        arwen_dirs = sorted(cand.glob("*arwen_Final_Results"))
        if arwen_dirs:
            return arwen_dirs[0]
        any_final = sorted(cand.glob("*Final_Results"))
        if any_final:
            return any_final[0]
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Summarize MitoFinder assemblies.")
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/manifests/DK_KB_samples.txt"),
    )
    parser.add_argument(
        "--mitofinder-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/assemblies/mitofinder"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/assemblies/mitofinder/mitofinder_benchmark_summary.tsv"),
    )
    parser.add_argument("--gc-min", type=float, default=28.0)
    parser.add_argument("--gc-max", type=float, default=36.0)
    args = parser.parse_args()

    samples = [
        line.split()[0]
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    fieldnames = [
        "Sample",
        "Status",
        "Total_Contigs",
        "mtDNA_Contigs_GC28_36",
        "OffTarget_Contigs",
        "Primary_Contig_ID",
        "Length_bp",
        "GC_Percent",
        "N_Count",
        "CDS_Count",
        "rRNA_Count",
        "tRNA_Count",
        "Has_dpo",
        "Has_orf314",
        "FASTA_Path",
    ]

    rows = []
    for sample in samples:
        res_dir = find_final_results_dir(args.mitofinder_dir, sample)
        if res_dir is None:
            rows.append({"Sample": sample, "Status": "Missing_Results"})
            continue

        infos_files = sorted(res_dir.glob("*_mtDNA_contig*.infos"))
        if not infos_files:
            rows.append({"Sample": sample, "Status": "No_mtDNA_Infos"})
            continue

        all_contigs = []
        for inf in infos_files:
            all_contigs.extend(parse_infos_file(inf))

        mtdna_contigs = [
            c for c in all_contigs if args.gc_min <= c["gc"] <= args.gc_max
        ]
        off_target = len(all_contigs) - len(mtdna_contigs)

        if not mtdna_contigs:
            rows.append({
                "Sample": sample,
                "Status": "No_Valid_GC_Contig",
                "Total_Contigs": len(all_contigs),
                "mtDNA_Contigs_GC28_36": 0,
                "OffTarget_Contigs": off_target,
            })
            continue

        primary = max(mtdna_contigs, key=lambda x: x["length"])
        idx = primary["contig_idx"]

        # Match single-contig (*_mtDNA_contig.fasta) or multi-contig (*_mtDNA_contig_1.fasta)
        fasta_matches = sorted(res_dir.glob(f"*_mtDNA_contig_{idx}.fasta")) or sorted(
            res_dir.glob("*_mtDNA_contig.fasta")
        )
        gff_matches = sorted(res_dir.glob(f"*_mtDNA_contig_{idx}.gff")) or sorted(
            res_dir.glob("*_mtDNA_contig.gff")
        )

        fasta_path = fasta_matches[0] if fasta_matches else Path("")
        gff_path = gff_matches[0] if gff_matches else Path("")

        n_count = count_ns_in_fasta(fasta_path) if fasta_matches else -1
        gff_stats = parse_gff_features(gff_path) if gff_matches else {}

        if len(mtdna_contigs) == 1 and primary["length"] >= 15500:
            status = "Complete_Single"
        elif len(mtdna_contigs) > 1:
            status = "Fragmented_mtDNA"
        else:
            status = "Truncated_mtDNA"

        rows.append({
            "Sample": sample,
            "Status": status,
            "Total_Contigs": len(all_contigs),
            "mtDNA_Contigs_GC28_36": len(mtdna_contigs),
            "OffTarget_Contigs": off_target,
            "Primary_Contig_ID": primary["initial_name"],
            "Length_bp": primary["length"],
            "GC_Percent": f"{primary['gc']:.2f}",
            "N_Count": n_count,
            "CDS_Count": gff_stats.get("cds", 0),
            "rRNA_Count": gff_stats.get("rrna", 0),
            "tRNA_Count": gff_stats.get("trna", 0),
            "Has_dpo": gff_stats.get("has_dpo", "No"),
            "Has_orf314": gff_stats.get("has_orf314", "No"),
            "FASTA_Path": str(fasta_path) if fasta_matches else "NA",
        })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", restval="NA")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} sample records to {args.out}")


if __name__ == "__main__":
    main()
