#!/usr/bin/env python3

from collections import Counter

gff = "final_DK4/annotation/DK4_MITOS2.gff"

features = []

with open(gff) as f:
    for line in f:
        if line.startswith("#") or not line.strip():
            continue

        fields = line.rstrip().split("\t")

        if len(fields) != 9:
            continue

        seqid, source, feature, start, end, score, strand, phase, attributes = fields

        if feature.lower() in ("gene", "cds", "trna", "rrna"):
            features.append({
                "type": feature.lower(),
                "start": int(start),
                "end": int(end),
                "strand": strand,
                "attributes": attributes
            })

counts = Counter(x["type"] for x in features)

print("=== DK4 MITOCHONDRIAL ANNOTATION ===")
print("Total annotated features:", len(features))

for feature, count in sorted(counts.items()):
    print(feature.upper(), count)

print("\n=== FEATURES IN GENOME ORDER ===")

for x in sorted(features, key=lambda z: z["start"]):
    print(
        f'{x["start"]:>7}-{x["end"]:<7}',
        f'{x["strand"]:>2}',
        f'{x["type"]:<6}',
        x["attributes"]
    )

print("\n=== STRAND DISTRIBUTION ===")

strand_counts = Counter(x["strand"] for x in features)

for strand, count in strand_counts.items():
    print(strand, count)

print("\n=== GENOME COVERAGE BY ANNOTATED FEATURES ===")

total = sum(x["end"] - x["start"] + 1 for x in features)

print("Sum of feature lengths:", total, "bp")

