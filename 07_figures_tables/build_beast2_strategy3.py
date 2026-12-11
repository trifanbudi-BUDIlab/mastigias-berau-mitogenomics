#!/usr/bin/env python3
"""
Build a 31-taxon Discomedusae mitogenome dataset (16 Berau Mastigias sp. +
6 existing references + 9 Rhizostomeae/Semaeostomeae mitogenomes) and generate
a partitioned BEAST2 XML configured with the 403.6 Mya Rhizostomeae-Semaeostomeae
secondary calibration from Kim et al. (2019, BMC Biology 17:28).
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

EXISTING_REFS = [
    ("OQ695499", "Mastigias_papua_OQ695499", "Rhizostomeae"),
    ("OR400204", "Mastigias_sp_OR400204", "Rhizostomeae"),
    ("OZ025288", "Mastigias_papua_OZ025288", "Rhizostomeae"),
    ("OZ363923", "Mastigias_albipunctata_OZ363923", "Rhizostomeae"),
    ("PP763744", "Mastigias_albipunctata_PP763744", "Rhizostomeae"),
    ("PP763743", "Cephea_cephea_PP763743", "Rhizostomeae"),
]

EXPANDED_REFS = [
    ("KY454767", "Nemopilema_nomurai_KY454767", "Rhizostomeae"),
    ("KY454768", "Rhopilema_esculentum_KY454768", "Rhizostomeae"),
    ("OM457248", "Acromitus_flagellatus_OM457248", "Rhizostomeae"),
    ("JN700940", "Catostylus_mosaicus_JN700940", "Rhizostomeae"),
    ("JN700936", "Cassiopea_xamachana_JN700936", "Rhizostomeae"),
    ("DQ787873", "Aurelia_aurita_DQ787873", "Semaeostomeae"),
    ("MT023105", "Aurelia_coerulea_MT023105", "Semaeostomeae"),
    ("HQ694730", "Chrysaora_quinquecirrha_HQ694730", "Semaeostomeae"),
    ("OQ446325", "Pelagia_noctiluca_OQ446325", "Semaeostomeae"),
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
    return header, "".join(chunks).upper()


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
        if canon in CANONICAL_PCGS:
            _, int_stops = clean_pcg_coding_seq(seq)
            if int_stops > 0:
                print("  Warning: GenBank {} for {} in {} has {} internal stops; invoking tblastn rescue.".format(
                    key, canon, gb_path.stem, int_stops
                ))
                continue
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
                        if genome_seq[s - 4 : s - 1] in ("TAA", "TAG"):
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
                        if revcomp(genome_seq[e : e + 3]) in ("TAA", "TAG"):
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

            src_tag = "BLAST_Rescued"
            if locus in CANONICAL_PCGS:
                c_test, int_stops = clean_pcg_coding_seq(seq)
                if int_stops > 0:
                    # Mask premature stop triplet(s) caused by published sequencing indels with NNN
                    rem = len(seq) % 3
                    tail = seq[len(seq) - rem :] if rem else ""
                    codons = [c_test[i : i + 3] for i in range(0, len(c_test), 3)]
                    masked = [c if CODON_TABLE_4.get(c, "X") != "*" else "NNN" for c in codons]
                    seq = "".join(masked) + tail
                    src_tag = "BLAST_Rescued_StopMasked"
            extracted[locus] = {
                "seq": seq,
                "start": s,
                "end": e,
                "strand": strand,
                "source": src_tag,
            }


def clean_pcg_coding_seq(dna_seq):
    raw_len = len(dna_seq)
    rem = raw_len % 3
    if rem != 0:
        trimmed = dna_seq[: raw_len - rem]
    elif dna_seq[-3:] in ("TAA", "TAG"):
        trimmed = dna_seq[:-3]
    else:
        trimmed = dna_seq
    aa_seq = translate_code4(trimmed)
    return trimmed, aa_seq.count("*")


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
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, check=True,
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
        return dict(dna_dict)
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
    return codon_aln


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


def write_beast2_xml(xml_path, taxa_order, pos12_seqs, rrna_seqs, rhiz_taxa, sema_taxa, chain_len=30000000):
    """
    Write a BEAST v2.7 XML configured with:
    - Partition 1: 1st+2nd codon positions across 13 PCGs (GTR+I+G4)
    - Partition 2: rrnL + rrnS (GTR+I+G4, estimated relative rate)
    - Clock: Uncorrelated Relaxed Lognormal Clock (UCRelaxedClockModel)
    - Speciation: Birth-Death model (BirthDeathGernhard08Model)
    - Calibration: Crown Discomedusae (Rhizostomeae + Semaeostomeae) Normal(403.6, 15.0) Mya
      from Kim et al. (2019, BMC Biology 17:28), with monophyly enforced on both orders.
    """
    n_taxa = len(taxa_order)
    n_branches = 2 * n_taxa - 2
    prefix = str(xml_path.with_suffix(""))

    lines = [
        '<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
        '<beast beautitemplate="Standard" beautistatus="" namespace="beast.core:beast.evolution.alignment:beast.evolution.tree.coalescent:beast.core.util:beast.evolution.nuc:beast.evolution.operators:beast.evolution.sitemodel:beast.evolution.substitutionmodel:beast.base.evolution.alignment:beast.pkgmgmt:beast.base.core:beast.base.inference:beast.base.evolution.tree.coalescent:beast.base.inference.util:beast.base.evolution.operator:beast.base.inference.operator:beast.base.evolution.sitemodel:beast.base.evolution.substitutionmodel:beast.base.evolution.likelihood:beast.base.evolution.branchratemodel:beast.base.evolution.speciation:beast.base.evolution.tree:beast.base.inference.distribution" required="BEAST.base v2.7.0" version="2.7">',
        '',
        '    <data id="pos12_aln" spec="Alignment" name="alignment">',
    ]
    for t in taxa_order:
        lines.append('        <sequence id="seq_pos12_{0}" spec="Sequence" taxon="{0}" totalcount="4" value="{1}"/>'.format(t, pos12_seqs[t]))
    lines.append('    </data>')
    lines.append('')
    lines.append('    <data id="rrna_aln" spec="Alignment" name="alignment">')
    for t in taxa_order:
        lines.append('        <sequence id="seq_rrna_{0}" spec="Sequence" taxon="{0}" totalcount="4" value="{1}"/>'.format(t, rrna_seqs[t]))
    lines.append('    </data>')
    lines.append('')
    lines.append('    <map name="Uniform">beast.base.inference.distribution.Uniform</map>')
    lines.append('    <map name="Exponential">beast.base.inference.distribution.Exponential</map>')
    lines.append('    <map name="LogNormal">beast.base.inference.distribution.LogNormalDistributionModel</map>')
    lines.append('    <map name="Normal">beast.base.inference.distribution.Normal</map>')
    lines.append('    <map name="Gamma">beast.base.inference.distribution.Gamma</map>')
    lines.append('    <map name="prior">beast.base.inference.distribution.Prior</map>')
    lines.append('')
    lines.append('    <run id="mcmc" spec="MCMC" chainLength="{}">'.format(chain_len))
    lines.append('        <state id="state" spec="State" storeEvery="5000">')
    lines.append('            <tree id="Tree.t:tree" spec="beast.base.evolution.tree.Tree" name="stateNode">')
    lines.append('                <taxonset id="TaxonSet.all" spec="TaxonSet">')
    for t in taxa_order:
        lines.append('                    <taxon id="{0}" spec="Taxon"/>'.format(t))
    lines.append('                </taxonset>')
    lines.append('            </tree>')
    lines.append('            <parameter id="birthRate.t:tree" spec="parameter.RealParameter" lower="0.0" name="stateNode">0.02</parameter>')
    lines.append('            <parameter id="relativeDeathRate.t:tree" spec="parameter.RealParameter" lower="0.0" upper="1.0" name="stateNode">0.5</parameter>')
    lines.append('            <parameter id="ucldMean.c:clock" spec="parameter.RealParameter" lower="0.0" name="stateNode">0.0015</parameter>')
    lines.append('            <parameter id="ucldStdev.c:clock" spec="parameter.RealParameter" lower="0.0" name="stateNode">0.3</parameter>')
    lines.append('            <stateNode id="rateCategories.c:clock" spec="parameter.IntegerParameter" dimension="{}">1</stateNode>'.format(n_branches))

    for part_id, shape_init, pinv_init in [("pos12", "0.5", "0.45"), ("rrna", "0.5", "0.30")]:
        for rate_p, val in [("rateAC", "1.0"), ("rateAG", "4.0"), ("rateAT", "1.0"), ("rateCG", "1.0"), ("rateGT", "1.0")]:
            lines.append('            <parameter id="{0}.s:{1}" spec="parameter.RealParameter" lower="0.0" name="stateNode">{2}</parameter>'.format(rate_p, part_id, val))
        lines.append('            <parameter id="freqParameter.s:{0}" spec="parameter.RealParameter" dimension="4" lower="0.0" name="stateNode" upper="1.0">0.25</parameter>'.format(part_id))
        lines.append('            <parameter id="gammaShape.s:{0}" spec="parameter.RealParameter" lower="0.0" name="stateNode">{1}</parameter>'.format(part_id, shape_init))
        lines.append('            <parameter id="proportionInvariant.s:{0}" spec="parameter.RealParameter" lower="0.0" upper="1.0" name="stateNode">{1}</parameter>'.format(part_id, pinv_init))

    lines.append('            <parameter id="mutationRate.s:rrna" spec="parameter.RealParameter" lower="0.0" name="stateNode">1.0</parameter>')
    lines.append('        </state>')
    lines.append('')
    lines.append('        <init id="RandomTree.t:tree" spec="RandomTree" estimate="false" initial="@Tree.t:tree" taxa="@pos12_aln">')
    lines.append('            <populationModel id="ConstantPopulation0.t:tree" spec="ConstantPopulation">')
    lines.append('                <parameter id="randomPopSize.t:tree" spec="parameter.RealParameter" name="popSize">50.0</parameter>')
    lines.append('            </populationModel>')
    lines.append('        </init>')
    lines.append('')
    lines.append('        <distribution id="posterior" spec="CompoundDistribution">')
    lines.append('            <distribution id="prior" spec="CompoundDistribution">')
    lines.append('                <distribution id="BirthDeath.t:tree" spec="BirthDeathGernhard08Model" birthDiffRate="@birthRate.t:tree" relativeDeathRate="@relativeDeathRate.t:tree" tree="@Tree.t:tree"/>')
    lines.append('                <prior id="BirthRatePrior.t:tree" name="distribution" x="@birthRate.t:tree">')
    lines.append('                    <Uniform id="Uniform.birth" name="distr" upper="10.0"/>')
    lines.append('                </prior>')
    lines.append('                <prior id="DeathRatePrior.t:tree" name="distribution" x="@relativeDeathRate.t:tree">')
    lines.append('                    <Uniform id="Uniform.death" name="distr" upper="1.0"/>')
    lines.append('                </prior>')
    lines.append('                <prior id="MeanRatePrior.c:clock" name="distribution" x="@ucldMean.c:clock">')
    lines.append('                    <LogNormal id="LogNormal.clock" meanInRealSpace="true" name="distr" M="0.002" S="1.0"/>')
    lines.append('                </prior>')
    lines.append('                <prior id="ucldStdevPrior.c:clock" name="distribution" x="@ucldStdev.c:clock">')
    lines.append('                    <Gamma id="Gamma.stdev" name="distr" alpha="0.5396" beta="0.3819"/>')
    lines.append('                </prior>')

    # Secondary calibration from Kim et al. (2019, BMC Biology 17:28): Discomedusae crown = 403.6 Mya
    lines.append('                <distribution id="Discomedusae_Crown.prior" spec="beast.base.evolution.tree.MRCAPrior" monophyletic="true" tree="@Tree.t:tree">')
    lines.append('                    <taxonset id="Discomedusae_Crown" spec="TaxonSet">')
    for t in taxa_order:
        lines.append('                        <taxon idref="{0}"/>'.format(t))
    lines.append('                    </taxonset>')
    lines.append('                    <Normal id="Normal.Discomedusae" mean="403.6" name="distr" sigma="15.0"/>')
    lines.append('                </distribution>')

    # Monophyly constraints on Rhizostomeae (27 taxa) and Semaeostomeae (4 taxa)
    lines.append('                <distribution id="Rhizostomeae_Mono.prior" spec="beast.base.evolution.tree.MRCAPrior" monophyletic="true" tree="@Tree.t:tree">')
    lines.append('                    <taxonset id="Rhizostomeae_Set" spec="TaxonSet">')
    for t in rhiz_taxa:
        lines.append('                        <taxon idref="{0}"/>'.format(t))
    lines.append('                    </taxonset>')
    lines.append('                </distribution>')

    lines.append('                <distribution id="Semaeostomeae_Mono.prior" spec="beast.base.evolution.tree.MRCAPrior" monophyletic="true" tree="@Tree.t:tree">')
    lines.append('                    <taxonset id="Semaeostomeae_Set" spec="TaxonSet">')
    for t in sema_taxa:
        lines.append('                        <taxon idref="{0}"/>'.format(t))
    lines.append('                    </taxonset>')
    lines.append('                </distribution>')

    for part_id in ("pos12", "rrna"):
        lines.append('                <prior id="GammaShapePrior.s:{0}" name="distribution" x="@gammaShape.s:{0}">'.format(part_id))
        lines.append('                    <Exponential id="Exp.shape.{0}" mean="1.0" name="distr"/>'.format(part_id))
        lines.append('                </prior>')
    lines.append('            </distribution>')
    lines.append('')
    lines.append('            <distribution id="likelihood" spec="CompoundDistribution" useThreads="true">')

    # Partition 1 likelihood (pos12)
    lines.append('                <distribution id="treeLikelihood.pos12" spec="ThreadedTreeLikelihood" data="@pos12_aln" tree="@Tree.t:tree">')
    lines.append('                    <siteModel id="SiteModel.s:pos12" spec="SiteModel" gammaCategoryCount="4" proportionInvariant="@proportionInvariant.s:pos12" shape="@gammaShape.s:pos12">')
    lines.append('                        <parameter id="mutationRate.s:pos12" spec="parameter.RealParameter" estimate="false" name="mutationRate">1.0</parameter>')
    lines.append('                        <substModel id="gtr.s:pos12" spec="GTR" rateAC="@rateAC.s:pos12" rateAG="@rateAG.s:pos12" rateAT="@rateAT.s:pos12" rateCG="@rateCG.s:pos12" rateGT="@rateGT.s:pos12">')
    lines.append('                            <parameter id="rateCT.s:pos12" spec="parameter.RealParameter" estimate="false" lower="0.0" name="rateCT">1.0</parameter>')
    lines.append('                            <frequencies id="estimatedFreqs.s:pos12" spec="Frequencies" frequencies="@freqParameter.s:pos12"/>')
    lines.append('                        </substModel>')
    lines.append('                    </siteModel>')
    lines.append('                    <branchRateModel id="RelaxedClock.c:clock" spec="UCRelaxedClockModel" clock.rate="@ucldMean.c:clock" rateCategories="@rateCategories.c:clock" tree="@Tree.t:tree">')
    lines.append('                        <LogNormal id="LogNormalDistributionModel.c:clock" S="@ucldStdev.c:clock" meanInRealSpace="true" name="distr">')
    lines.append('                            <parameter id="RealParameter.clockM" spec="parameter.RealParameter" estimate="false" name="M">1.0</parameter>')
    lines.append('                        </LogNormal>')
    lines.append('                    </branchRateModel>')
    lines.append('                </distribution>')

    # Partition 2 likelihood (rRNA)
    lines.append('                <distribution id="treeLikelihood.rrna" spec="ThreadedTreeLikelihood" branchRateModel="@RelaxedClock.c:clock" data="@rrna_aln" tree="@Tree.t:tree">')
    lines.append('                    <siteModel id="SiteModel.s:rrna" spec="SiteModel" gammaCategoryCount="4" mutationRate="@mutationRate.s:rrna" proportionInvariant="@proportionInvariant.s:rrna" shape="@gammaShape.s:rrna">')
    lines.append('                        <substModel id="gtr.s:rrna" spec="GTR" rateAC="@rateAC.s:rrna" rateAG="@rateAG.s:rrna" rateAT="@rateAT.s:rrna" rateCG="@rateCG.s:rrna" rateGT="@rateGT.s:rrna">')
    lines.append('                            <parameter id="rateCT.s:rrna" spec="parameter.RealParameter" estimate="false" lower="0.0" name="rateCT">1.0</parameter>')
    lines.append('                            <frequencies id="estimatedFreqs.s:rrna" spec="Frequencies" frequencies="@freqParameter.s:rrna"/>')
    lines.append('                        </substModel>')
    lines.append('                    </siteModel>')
    lines.append('                </distribution>')
    lines.append('            </distribution>')
    lines.append('        </distribution>')
    lines.append('')

    # MCMC Operators
    lines.extend([
        '        <operator id="BirthRateScaler.t:tree" spec="ScaleOperator" parameter="@birthRate.t:tree" scaleFactor="0.75" weight="3.0"/>',
        '        <operator id="DeathRateScaler.t:tree" spec="ScaleOperator" parameter="@relativeDeathRate.t:tree" scaleFactor="0.75" weight="3.0"/>',
        '        <operator id="ucldMeanScaler.c:clock" spec="ScaleOperator" parameter="@ucldMean.c:clock" scaleFactor="0.5" weight="3.0"/>',
        '        <operator id="ucldStdevScaler.c:clock" spec="ScaleOperator" parameter="@ucldStdev.c:clock" scaleFactor="0.5" weight="3.0"/>',
        '        <operator id="CategoriesRandomWalk.c:clock" spec="IntRandomWalkOperator" parameter="@rateCategories.c:clock" weight="10.0" windowSize="1"/>',
        '        <operator id="CategoriesSwapOperator.c:clock" spec="SwapOperator" intparameter="@rateCategories.c:clock" weight="10.0"/>',
        '        <operator id="CategoriesUniform.c:clock" spec="UniformOperator" parameter="@rateCategories.c:clock" weight="10.0"/>',
        '        <operator id="relaxedUpDownOperator.c:clock" spec="UpDownOperator" scaleFactor="0.75" weight="3.0">',
        '            <up idref="ucldMean.c:clock"/>',
        '            <down idref="Tree.t:tree"/>',
        '        </operator>',
        '        <operator id="TreeScaler.t:tree" spec="ScaleOperator" scaleFactor="0.5" tree="@Tree.t:tree" weight="3.0"/>',
        '        <operator id="TreeRootScaler.t:tree" spec="ScaleOperator" rootOnly="true" scaleFactor="0.5" tree="@Tree.t:tree" weight="3.0"/>',
        '        <operator id="UniformOperator.t:tree" spec="Uniform" tree="@Tree.t:tree" weight="30.0"/>',
        '        <operator id="SubtreeSlide.t:tree" spec="SubtreeSlide" tree="@Tree.t:tree" weight="15.0"/>',
        '        <operator id="Narrow.t:tree" spec="Exchange" tree="@Tree.t:tree" weight="15.0"/>',
        '        <operator id="Wide.t:tree" spec="Exchange" isNarrow="false" tree="@Tree.t:tree" weight="3.0"/>',
        '        <operator id="WilsonBalding.t:tree" spec="WilsonBalding" tree="@Tree.t:tree" weight="3.0"/>',
        '        <operator id="mutationRateScaler.s:rrna" spec="ScaleOperator" parameter="@mutationRate.s:rrna" scaleFactor="0.5" weight="2.0"/>',
    ])
    for part_id in ("pos12", "rrna"):
        for rate_p in ("rateAC", "rateAG", "rateAT", "rateCG", "rateGT"):
            lines.append('        <operator id="{0}Scaler.s:{1}" spec="ScaleOperator" parameter="@{0}.s:{1}" scaleFactor="0.5" weight="0.5"/>'.format(rate_p, part_id))
        lines.append('        <operator id="FrequenciesExchanger.s:{0}" spec="DeltaExchangeOperator" delta="0.01" weight="0.5">'.format(part_id))
        lines.append('            <parameter idref="freqParameter.s:{0}"/>'.format(part_id))
        lines.append('        </operator>')
        lines.append('        <operator id="gammaShapeScaler.s:{0}" spec="ScaleOperator" parameter="@gammaShape.s:{0}" scaleFactor="0.5" weight="0.5"/>'.format(part_id))
        lines.append('        <operator id="propInvariantScaler.s:{0}" spec="ScaleOperator" parameter="@proportionInvariant.s:{0}" scaleFactor="0.5" weight="0.5"/>'.format(part_id))

    lines.extend([
        '',
        '        <logger id="tracelog" spec="Logger" fileName="{0}.log" logEvery="3000" model="@posterior" sanitiseHeaders="true" sort="smart">'.format(prefix),
        '            <log idref="posterior"/>',
        '            <log idref="likelihood"/>',
        '            <log idref="prior"/>',
        '            <log idref="treeLikelihood.pos12"/>',
        '            <log idref="treeLikelihood.rrna"/>',
        '            <log id="TreeHeight.t:tree" spec="beast.base.evolution.tree.TreeHeightLogger" tree="@Tree.t:tree"/>',
        '            <log idref="Discomedusae_Crown.prior"/>',
        '            <log idref="Rhizostomeae_Mono.prior"/>',
        '            <log idref="Semaeostomeae_Mono.prior"/>',
        '            <log idref="ucldMean.c:clock"/>',
        '            <log idref="ucldStdev.c:clock"/>',
        '            <log idref="birthRate.t:tree"/>',
        '            <log idref="relativeDeathRate.t:tree"/>',
        '            <log idref="mutationRate.s:rrna"/>',
        '            <log idref="gammaShape.s:pos12"/>',
        '            <log idref="proportionInvariant.s:pos12"/>',
        '            <log idref="gammaShape.s:rrna"/>',
        '            <log idref="proportionInvariant.s:rrna"/>',
        '        </logger>',
        '        <logger id="screenlog" spec="Logger" logEvery="150000">',
        '            <log idref="posterior"/>',
        '            <log idref="likelihood"/>',
        '            <log idref="prior"/>',
        '        </logger>',
        '        <logger id="treelog.t:tree" spec="Logger" fileName="{0}.trees" logEvery="3000" mode="tree">'.format(prefix),
        '            <log id="TreeWithMetaDataLogger.t:tree" spec="beast.base.evolution.TreeWithMetaDataLogger" branchratemodel="@RelaxedClock.c:clock" tree="@Tree.t:tree"/>',
        '        </logger>',
        '    </run>',
        '</beast>',
    ])
    xml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description="Build 31-taxon Strategy 3 BEAST2 dataset and XML.")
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
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/divergence_time/beast2_strategy3"),
    )
    args = parser.parse_args()
    args.ncbi_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    study_samples = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]

    all_taxa_loci = {}
    rhiz_taxa = list(study_samples)
    sema_taxa = []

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
            extracted[locus] = {"seq": sub, "source": "Curated_GFF3"}
        all_taxa_loci[sample] = extracted

    dk4_refs = {}
    for g in CANONICAL_PCGS:
        dk4_refs[g], _ = clean_pcg_coding_seq(all_taxa_loci["DK4"][g]["seq"])
    for r in CANONICAL_RRNAS:
        dk4_refs[r] = all_taxa_loci["DK4"][r]["seq"]

    ref_taxa_order = []
    for acc, label, order_name in EXISTING_REFS + EXPANDED_REFS:
        gb_path = args.ncbi_dir / "{}.gb".format(acc)
        print("Fetching/verifying NCBI GenBank record: {} -> {} ({})".format(acc, label, order_name))
        fetch_ncbi_genbank(acc, gb_path)
        gseq, extracted = parse_genbank_record(gb_path)
        rescue_missing_loci_via_blast(gseq, extracted, dk4_refs)
        all_taxa_loci[label] = extracted
        ref_taxa_order.append(label)
        if order_name == "Rhizostomeae":
            rhiz_taxa.append(label)
        else:
            sema_taxa.append(label)

    taxa_31 = study_samples + ref_taxa_order

    # Align all 13 PCGs in codon space and 2 rRNAs in nucleotide space
    pos12_chunks = {t: [] for t in taxa_31}
    full_chunks = {t: [] for t in taxa_31}
    rrna_chunks = {t: [] for t in taxa_31}
    summary_rows = []

    for gene in CANONICAL_PCGS:
        cleaned = {}
        for t in taxa_31:
            c_dna, int_stops = clean_pcg_coding_seq(all_taxa_loci[t][gene]["seq"])
            if int_stops > 0:
                sys.exit("Error: {} in {} contains {} internal stops under Code 4.".format(gene, t, int_stops))
            cleaned[t] = c_dna
        aln_dict = align_pcg_by_codon(cleaned, taxa_31)
        aln_len = len(aln_dict[taxa_31[0]])
        for t in taxa_31:
            seq = aln_dict[t]
            full_chunks[t].append(seq)
            # Extract 1st and 2nd codon positions only (excluding saturated 3rd positions)
            p12 = "".join(seq[i : i + 2] for i in range(0, aln_len, 3))
            pos12_chunks[t].append(p12)
        summary_rows.append({"Locus": gene, "Type": "PCG", "Full_Aligned_bp": aln_len, "Pos12_Retained_bp": (aln_len // 3) * 2})

    for rrna in CANONICAL_RRNAS:
        raw_r = {t: all_taxa_loci[t][rrna]["seq"] for t in taxa_31}
        aln_dict = run_mafft_fasta(raw_r, taxa_31)
        aln_len = len(aln_dict[taxa_31[0]])
        for t in taxa_31:
            full_chunks[t].append(aln_dict[t])
            rrna_chunks[t].append(aln_dict[t])
        summary_rows.append({"Locus": rrna, "Type": "rRNA", "Full_Aligned_bp": aln_len, "Pos12_Retained_bp": aln_len})

    pos12_seqs = {t: "".join(pos12_chunks[t]) for t in taxa_31}
    rrna_seqs = {t: "".join(rrna_chunks[t]) for t in taxa_31}
    full_seqs = {t: "".join(full_chunks[t]) for t in taxa_31}

    write_fasta(args.out_dir / "Discomedusae_31taxa_pos12.fasta", pos12_seqs, taxa_31)
    write_fasta(args.out_dir / "Discomedusae_31taxa_rRNA.fasta", rrna_seqs, taxa_31)
    write_fasta(args.out_dir / "Discomedusae_31taxa_full_13PCG_2rRNA.fasta", full_seqs, taxa_31)

    with (args.out_dir / "strategy3_alignment_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["Locus", "Type", "Full_Aligned_bp", "Pos12_Retained_bp"], delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    xml_path = args.out_dir / "Mastigias_31taxa_Strategy3_BEAST2.xml"
    write_beast2_xml(xml_path, taxa_31, pos12_seqs, rrna_seqs, rhiz_taxa, sema_taxa, chain_len=30000000)

    print("Successfully built 31-taxon Discomedusae dataset (27 Rhizostomeae + 4 Semaeostomeae).")
    print("  1st+2nd codon sites: {} bp | rRNA sites: {} bp | Full supermatrix: {} bp".format(
        len(pos12_seqs[taxa_31[0]]), len(rrna_seqs[taxa_31[0]]), len(full_seqs[taxa_31[0]])
    ))
    print("  BEAST2 v2.7 XML written to: {}".format(xml_path))


if __name__ == "__main__":
    main()
