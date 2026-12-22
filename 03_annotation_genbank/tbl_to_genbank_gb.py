#!/usr/bin/env python3
"""
Convert Mastigias_Berau_n15_GenBank.fsa + Mastigias_Berau_n15_GenBank.tbl into a
standard multi-record GenBank flatfile (.gb) for direct import into Geneious Prime.
"""

from pathlib import Path

sub_dir = Path("/data/users/fscitfbu/jellyfish_mitogenome/genbank_submission_n15_clean")
fsa_path = sub_dir / "Mastigias_Berau_n15_GenBank.fsa"
tbl_path = sub_dir / "Mastigias_Berau_n15_GenBank.tbl"
gb_out = sub_dir / "Mastigias_Berau_n15_GenBank.gb"

# Parse FASTA
seqs = {}
cur = None
for line in fsa_path.read_text().splitlines():
    line = line.strip()
    if line.startswith(">"):
        cur = line[1:].split()[0]
        seqs[cur] = []
    elif line:
        seqs[cur].append(line.lower())
seqs = {k: "".join(v) for k, v in seqs.items()}

# Parse 5-column .tbl
features_by_seq = {}
cur = None
cur_feat = None
for raw in tbl_path.read_text().splitlines():
    if not raw.strip():
        continue
    if raw.startswith(">Feature "):
        cur = raw.split()[1].strip()
        features_by_seq[cur] = []
        cur_feat = None
    elif not raw.startswith("\t"):
        parts = raw.split("\t")
        s, e, ftype = int(parts[0]), int(parts[1]), parts[2].strip()
        cur_feat = {"start": s, "end": e, "type": ftype, "quals": []}
        features_by_seq[cur].append(cur_feat)
    else:
        parts = raw.strip().split("\t")
        if len(parts) == 2 and cur_feat is not None:
            cur_feat["quals"].append((parts[0], parts[1]))

with gb_out.open("w", encoding="utf-8") as out:
    for name, seq in seqs.items():
        lake = "Kuku Lake" if name.startswith("DK") else "Kakaban Lake"
        out.write(f"LOCUS       {name:<16} {len(seq)} bp    DNA     linear   INV 15-DEC-2026\n")
        out.write(f"DEFINITION  Mastigias sp. isolate {name} mitochondrion, nearly complete genome.\n")
        out.write(f"ACCESSION   {name}\n")
        out.write(f"VERSION     {name}.1\n")
        out.write("SOURCE      mitochondrion Mastigias sp.\n")
        out.write("  ORGANISM  Mastigias sp.\n")
        out.write("            Eukaryota; Metazoa; Cnidaria; Scyphozoa; Rhizostomeae; Mastigiidae; Mastigias.\n")
        out.write("FEATURES             Location/Qualifiers\n")
        out.write(f"     source          1..{len(seq)}\n")
        out.write('                     /organism="Mastigias sp."\n')
        out.write('                     /organelle="mitochondrion"\n')
        out.write('                     /mol_type="genomic DNA"\n')
        out.write(f'                     /isolate="{name}"\n')
        out.write(f'                     /geo_loc_name="Indonesia: East Kalimantan, Berau Archipelago, {lake}"\n')

        for feat in features_by_seq.get(name, []):
            s, e, ftype = feat["start"], feat["end"], feat["type"]
            loc = f"{s}..{e}" if s <= e else f"complement({e}..{s})"
            out.write(f"     {ftype:<15} {loc}\n")
            for qk, qv in feat["quals"]:
                if qk == "codon_start":
                    out.write(f"                     /{qk}={qv}\n")
                elif qk == "transl_table":
                    out.write(f"                     /{qk}={qv}\n")
                else:
                    out.write(f'                     /{qk}="{qv}"\n')

        out.write("ORIGIN\n")
        for i in range(0, len(seq), 60):
            chunk = seq[i : i + 60]
            blocks = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
            out.write(f"{i + 1:>9} {blocks}\n")
        out.write("//\n")

print(f"Created {gb_out} ({len(seqs)} records).")
