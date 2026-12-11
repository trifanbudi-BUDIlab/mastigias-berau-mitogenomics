import glob
import json
import os
import re

files = glob.glob("fastp_reports/*_fastp.json")

def natural_key(path):
    sample = os.path.basename(path).replace("KSGtEC_WGS_23112026_", "").replace("_fastp.json", "")
    m = re.match(r"([A-Za-z]+)(\d+)", sample)
    return (m.group(1), int(m.group(2))) if m else (sample, 0)

files.sort(key=natural_key)

headers = [
    "Sample ID",
    "Raw Reads",
    "Raw Bases (Gb)",
    "Clean Reads",
    "Clean Bases (Gb)",
    "Retention Rate (%)",
    "Clean Q20 (%)",
    "Clean Q30 (%)",
    "Clean GC (%)",
    "Duplication (%)"
]

rows = []
for f in files:
    sample_id = os.path.basename(f).replace("KSGtEC_WGS_23112026_", "").replace("_fastp.json", "")
    with open(f, "r") as fh:
        data = json.load(fh)
    
    before = data["summary"]["before_filtering"]
    after = data["summary"]["after_filtering"]
    dup_rate = data.get("duplication", {}).get("rate", 0.0) * 100
    
    raw_reads = before["total_reads"]
    clean_reads = after["total_reads"]
    retention = (clean_reads / raw_reads * 100) if raw_reads > 0 else 0.0
    
    rows.append([
        sample_id,
        f"{raw_reads:,}",
        f"{before['total_bases'] / 1e9:.2f}",
        f"{clean_reads:,}",
        f"{after['total_bases'] / 1e9:.2f}",
        f"{retention:.2f}",
        f"{after['q20_rate'] * 100:.2f}",
        f"{after['q30_rate'] * 100:.2f}",
        f"{after['gc_content'] * 100:.2f}",
        f"{dup_rate:.2f}"
    ])

# Write publication-ready TSV
with open("fastp_summary_publication.tsv", "w") as out:
    out.write("\t".join(headers) + "\n")
    for r in rows:
        out.write("\t".join(r) + "\n")

# Print Markdown table to stdout
print("| " + " | ".join(headers) + " |")
print("|" + "|".join(["---"] * len(headers)) + "|")
for r in rows:
    print("| " + " | ".join(r) + " |")
