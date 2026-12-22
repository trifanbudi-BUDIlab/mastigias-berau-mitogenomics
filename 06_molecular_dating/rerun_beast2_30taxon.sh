#!/usr/bin/env bash
#SBATCH --job-name=beast2_30tax
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=/data/users/fscitfbu/jellyfish_mitogenome/logs/beast2_30tax_%j.out
#SBATCH --error=/data/users/fscitfbu/jellyfish_mitogenome/logs/beast2_30tax_%j.err

set -euo pipefail

WORKDIR="/data/users/fscitfbu/jellyfish_mitogenome"
CONDA_BIN="/data/users/fscitfbu/miniforge3/envs/mitogenome/bin"
INPUT_XML="${WORKDIR}/divergence_time/beast2_strategy3/Mastigias_31taxa_Strategy3_BEAST2.xml"
OUT_DIR="${WORKDIR}/divergence_time/beast2_strategy3_30taxa"
OUT_PREFIX="Mastigias_30taxa_Strategy3_BEAST2"
XML_30="${OUT_DIR}/${OUT_PREFIX}.xml"
REMOVE_REGEX="^(DKB7|KB7)$"

export PATH="${CONDA_BIN}:${PATH}"
mkdir -p "${OUT_DIR}" "${WORKDIR}/logs"

if [[ ! -f "${INPUT_XML}" ]]; then
    echo "ERROR: INPUT_XML not found: ${INPUT_XML}" >&2
    exit 1
fi

echo "[1/4] Filtering ${INPUT_XML} to remove DKB7/KB7 and validate 30 taxa..."
python3 - "${INPUT_XML}" "${XML_30}" "${REMOVE_REGEX}" "${OUT_PREFIX}" << 'PYEOF'
import re
import sys
import xml.etree.ElementTree as ET

in_xml, out_xml, remove_pat, out_prefix = sys.argv[1:5]
rx = re.compile(remove_pat, re.IGNORECASE)

def is_target(val: str) -> bool:
    if not val:
        return False
    return bool(rx.match(val)) or any(rx.match(tok) for tok in re.split(r"[^A-Za-z0-9]+", val))

tree = ET.parse(in_xml)
root = tree.getroot()

removed_seqs = 0
removed_taxa = 0

for parent in root.iter():
    for child in list(parent):
        if child.tag == "sequence" and is_target(child.attrib.get("taxon", "")):
            parent.remove(child)
            removed_seqs += 1
        elif child.tag == "taxon" and is_target(child.attrib.get("id", "")):
            parent.remove(child)
            removed_taxa += 1

for parent in root.iter():
    for child in list(parent):
        if child.tag == "taxon" and is_target(child.attrib.get("idref", "")):
            parent.remove(child)
            removed_taxa += 1

for logger in root.iter("logger"):
    fn = logger.attrib.get("fileName", "")
    if fn.endswith(".log"):
        logger.attrib["fileName"] = f"{out_prefix}.log"
    elif fn.endswith(".trees"):
        logger.attrib["fileName"] = f"{out_prefix}.trees"

for data_node in root.iter("data"):
    seqs = [c.attrib.get("taxon", "") for c in data_node if c.tag == "sequence"]
    if seqs:
        print(f"Alignment id='{data_node.attrib.get('id', 'unnamed')}': {len(seqs)} sequences retained")
        if len(seqs) != 30:
            raise SystemExit(f"ERROR: Expected 30 taxa, found {len(seqs)}. Check REMOVE_REGEX or input XML.")

xml_str = ET.tostring(root, encoding="unicode")
if re.search(r'(?i)(?<![A-Za-z0-9])(DKB7|KB7)(?![A-Za-z0-9])', xml_str):
    raise SystemExit("ERROR: Residual DKB7/KB7 reference detected in filtered XML. Inspect manually.")

tree.write(out_xml, encoding="UTF-8", xml_declaration=True)
print(f"Removed {removed_seqs} <sequence> and {removed_taxa} <taxon> entries -> wrote {out_xml}")
PYEOF

echo "[2/4] Running BEAST v2.7.7 (8 threads)..."
cd "${OUT_DIR}"
beast -threads 8 -overwrite "${XML_30}"

echo "[3/4] Generating MCC chronogram (25% burn-in, median node heights)..."
treeannotator \
    -burnin 25 \
    -heights median \
    "${OUT_DIR}/${OUT_PREFIX}.trees" \
    "${OUT_DIR}/${OUT_PREFIX}_mcc.tree"

echo "[4/4] Computing ESS summary..."
if command -v loganalyser >/dev/null 2>&1; then
    loganalyser -burnin 25 "${OUT_DIR}/${OUT_PREFIX}.log" > "${OUT_DIR}/${OUT_PREFIX}_ess_summary.txt"
    head -n 40 "${OUT_DIR}/${OUT_PREFIX}_ess_summary.txt"
else
    echo "loganalyser not in PATH; inspect ${OUT_DIR}/${OUT_PREFIX}.log in Tracer (confirm ESS > 200)."
fi

echo "Done. Outputs in ${OUT_DIR}"
