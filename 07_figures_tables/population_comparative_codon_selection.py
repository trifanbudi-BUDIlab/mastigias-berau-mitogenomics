#!/usr/bin/env python3
"""
Population-level comparative mitogenome analysis between Kuku Lake (DK, n=8)
and Kakaban Lake (KB, n=8) Mastigias sp. under NCBI Genetic Code 4:
- Section 2.3: Base composition & AT/GC skewness + Mann-Whitney U comparison
- Section 2.4: RSCU (62 sense codons), GC12, GC3, GC3s, ENc, Neutrality
               regression, and P2 translational efficiency index
- Section 2.5: Hd, Pi, theta_W, K2P distance, Dxy, Da, Hudson's Fst, Tajima's D,
               Fu & Li's D* and F*, Nei-Gojobori Ka/Ks, McDonald-Kreitman counts,
               and exact 1-based genome coordinates of all SNPs and indels.
Compatible with Python 3.6+.
"""

import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
VALID_BASES = {"A", "C", "G", "T"}
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}

# NCBI Genetic Code 4 (Mold, Protozoan, Coelenterate Mitochondrial)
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

AA_TO_CODONS_4 = defaultdict(list)
for _c, _aa in sorted(CODON_TABLE_4.items()):
    if _aa != "*":
        AA_TO_CODONS_4[_aa].append(_c)

SENSE_CODONS_4 = sorted(c for c, aa in CODON_TABLE_4.items() if aa != "*")

CANONICAL_PCGS = [
    "cox1", "cox2", "atp8", "atp6", "cox3",
    "nad2", "nad5", "nad6", "nad3", "nad4l",
    "nad1", "nad4", "cob",
]

# P2 index codon sets (Gouy & Gautier 1982): W={A,T}, S={C,G}, Y={C,T}
WWY_SET = {"TTT", "TTC", "TAT", "TAC", "ATT", "ATC", "AAT", "AAC"}
WWC_SET = {"TTC", "TAC", "ATC", "AAC"}
SSY_SET = {"CCT", "CCC", "CGT", "CGC", "GCT", "GCC", "GGT", "GGC"}
SSU_SET = {"CCT", "CGT", "GCT", "GGT"}


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def fmt(val, digits=4):
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return "NA"
    return "{:.{}f}".format(val, digits)


def mean_sd(vals):
    clean = [v for v in vals if v is not None and not math.isnan(v)]
    if not clean:
        return float("nan"), float("nan")
    m = sum(clean) / float(len(clean))
    if len(clean) < 2:
        return m, 0.0
    sd = math.sqrt(sum((x - m) ** 2 for x in clean) / float(len(clean) - 1))
    return m, sd


def mann_whitney_u_test(x_vals, y_vals):
    """Two-sided Mann-Whitney U test with tie correction and normal approximation."""
    x = [v for v in x_vals if v is not None and not math.isnan(v)]
    y = [v for v in y_vals if v is not None and not math.isnan(v)]
    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0:
        return float("nan"), float("nan")
    combined = [(val, 0) for val in x] + [(val, 1) for val in y]
    combined.sort(key=lambda item: item[0])

    ranks = [0.0] * len(combined)
    tie_correction = 0.0
    i = 0
    N = len(combined)
    while i < N:
        j = i
        while j + 1 < N and combined[j + 1][0] == combined[i][0]:
            j += 1
        t = j - i + 1
        avg_rank = 0.5 * (i + 1 + j + 1)
        for k in range(i, j + 1):
            ranks[k] = avg_rank
        if t > 1:
            tie_correction += (t ** 3 - t)
        i = j + 1

    r1 = sum(ranks[k] for k in range(N) if combined[k][1] == 0)
    u1 = r1 - (n1 * (n1 + 1)) / 2.0
    u2 = (n1 * n2) - u1
    u_stat = min(u1, u2)

    mu_u = (n1 * n2) / 2.0
    denom_term = (N * (N - 1.0))
    if denom_term <= 0:
        return u_stat, 1.0
    var_u = (n1 * n2 / 12.0) * ((N + 1.0) - (tie_correction / denom_term))
    if var_u <= 0.0:
        return u_stat, 1.0
    z = (abs(u1 - mu_u) - 0.5) / math.sqrt(var_u)
    p_val = math.erfc(max(0.0, z) / math.sqrt(2.0))
    return u_stat, p_val


def normalize_sample_id(raw_id):
    m = re.search(r"(DK\d+|KB\d+)$", str(raw_id).strip(), re.IGNORECASE)
    return m.group(1).upper() if m else str(raw_id).strip()


def read_fasta_single(fasta_path):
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


def parse_final_gff3(gff_path, genome_seq):
    """Extract CDS, rRNA, and tRNA sense sequences and 1-based intervals."""
    by_name = {}
    by_cat = defaultdict(list)
    intervals = []
    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2].strip()
            if ftype not in ("CDS", "rRNA", "tRNA"):
                continue
            s, e, strand = int(parts[3]), int(parts[4]), parts[6].strip()
            attrs = dict(item.split("=", 1) for item in parts[8].split(";") if "=" in item)
            name = attrs.get("Name") or attrs.get("ID") or ftype
            # Standardize MiTFi 3' extension on KB6/KB13 rrnL
            if name == "rrnL" and s == 1251 and e == 2925:
                s = 1285
            sub = genome_seq[s - 1 : e]
            if strand == "-":
                sub = revcomp(sub)
            by_name[name] = (ftype, s, e, strand, sub)
            by_cat[ftype].append((name, sub))
            intervals.append((s, e, name, ftype, strand))
    return by_name, by_cat, sorted(intervals, key=lambda x: (x[0], x[1]))


def clean_coding_seq(dna_seq):
    """Strip complete (TAA/TAG) or incomplete (1-2 bp) terminal stops to keep length % 3 == 0."""
    rem = len(dna_seq) % 3
    if rem != 0:
        return dna_seq[: len(dna_seq) - rem]
    if dna_seq[-3:] in ("TAA", "TAG"):
        return dna_seq[:-3]
    return dna_seq


def calc_comp_and_skew(seq):
    counts = Counter(b for b in seq.upper() if b in VALID_BASES)
    total = sum(counts.values())
    if total == 0:
        return {
            "Length_bp": 0, "A_pct": 0.0, "T_pct": 0.0, "G_pct": 0.0, "C_pct": 0.0,
            "AT_pct": 0.0, "GC_pct": 0.0, "AT_skew": float("nan"), "GC_skew": float("nan"),
        }
    a, t, g, c = counts["A"], counts["T"], counts["G"], counts["C"]
    at_sum, gc_sum = a + t, g + c
    return {
        "Length_bp": total,
        "A_pct": 100.0 * a / total,
        "T_pct": 100.0 * t / total,
        "G_pct": 100.0 * g / total,
        "C_pct": 100.0 * c / total,
        "AT_pct": 100.0 * at_sum / total,
        "GC_pct": 100.0 * gc_sum / total,
        "AT_skew": (a - t) / float(at_sum) if at_sum > 0 else float("nan"),
        "GC_skew": (g - c) / float(gc_sum) if gc_sum > 0 else float("nan"),
    }


def compute_codon_usage(coding_dna):
    codons = [
        coding_dna[i : i + 3].upper()
        for i in range(0, len(coding_dna) - 2, 3)
        if coding_dna[i : i + 3].upper() in CODON_TABLE_4 and CODON_TABLE_4[coding_dna[i : i + 3].upper()] != "*"
    ]
    n_codons = len(codons)
    counts = Counter(codons)

    rscu = {}
    for aa, syn_codons in AA_TO_CODONS_4.items():
        k = len(syn_codons)
        tot_aa = sum(counts[c] for c in syn_codons)
        for c in syn_codons:
            rscu[c] = (counts[c] * k / float(tot_aa)) if tot_aa > 0 else 0.0

    gc1 = sum(1 for c in codons if c[0] in ("G", "C")) / float(n_codons)
    gc2 = sum(1 for c in codons if c[1] in ("G", "C")) / float(n_codons)
    gc12 = 0.5 * (gc1 + gc2)
    gc3 = sum(1 for c in codons if c[2] in ("G", "C")) / float(n_codons)

    syn_used = [c for c in codons if CODON_TABLE_4[c] != "M"]
    gc3s = sum(1 for c in syn_used if c[2] in ("G", "C")) / float(len(syn_used)) if syn_used else float("nan")

    # Wright (1990) ENc adapted for NCBI Genetic Code 4
    f_by_deg = defaultdict(list)
    for aa, syn_list in AA_TO_CODONS_4.items():
        deg = len(syn_list)
        if deg == 1:
            continue
        n_aa = sum(counts[c] for c in syn_list)
        if n_aa <= 1:
            continue
        sum_p2 = sum((counts[c] / float(n_aa)) ** 2 for c in syn_list)
        f_val = (n_aa * sum_p2 - 1.0) / float(n_aa - 1.0)
        if f_val > 0.0:
            f_by_deg[deg].append(f_val)

    def mean_f(deg):
        vals = f_by_deg.get(deg, [])
        return (sum(vals) / float(len(vals))) if vals else (1.0 / float(deg))

    enc_raw = 1.0 + (10.0 / mean_f(2)) + (1.0 / mean_f(3)) + (5.0 / mean_f(4)) + (3.0 / mean_f(6))
    enc = max(20.0, min(60.0, enc_raw))

    if not math.isnan(gc3s):
        denom = gc3s * gc3s + (1.0 - gc3s) * (1.0 - gc3s)
        enc_exp = min(60.0, 2.0 + gc3s + (29.0 / denom)) if denom > 0 else float("nan")
    else:
        enc_exp = float("nan")

    wwy = sum(counts[c] for c in WWY_SET)
    wwc = sum(counts[c] for c in WWC_SET)
    ssy = sum(counts[c] for c in SSY_SET)
    ssu = sum(counts[c] for c in SSU_SET)
    p2 = ((wwc + ssu) / float(wwy + ssy)) if (wwy + ssy) > 0 else float("nan")

    return {
        "Codons": n_codons,
        "GC1": gc1,
        "GC2": gc2,
        "GC12": gc12,
        "GC3": gc3,
        "GC3s": gc3s,
        "ENc": enc,
        "ENc_Expected": enc_exp,
        "ENc_Diff": (enc_exp - enc) if not math.isnan(enc_exp) else float("nan"),
        "P2": p2,
        "RSCU": rscu,
    }


def ols_regression_with_p(xs, ys):
    n = len(xs)
    if n < 3:
        return float("nan"), float("nan"), float("nan"), float("nan")
    mx = sum(xs) / float(n)
    my = sum(ys) / float(n)
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx == 0.0 or syy == 0.0:
        return float("nan"), float("nan"), float("nan"), float("nan")
    slope = sxy / sxx
    intercept = my - slope * mx
    r2 = (sxy * sxy) / (sxx * syy)
    # Approximate two-sided p-value via Fisher z-transformation for r
    r = max(-0.999999, min(0.999999, math.sqrt(r2)))
    z = 0.5 * math.log((1.0 + r) / (1.0 - r)) * math.sqrt(max(1.0, n - 3.0))
    p_val = math.erfc(abs(z) / math.sqrt(2.0))
    return slope, intercept, r2, p_val


# Precompute Nei & Gojobori (1986) synonymous/nonsynonymous site tables for Genetic Code 4
CODON_SITES_4 = {}
for _c in SENSE_CODONS_4:
    _aa = CODON_TABLE_4[_c]
    _sp, _np = 0, 0
    for _pos in range(3):
        for _b in ("A", "C", "G", "T"):
            if _b == _c[_pos]:
                continue
            _mut_aa = CODON_TABLE_4[_c[:_pos] + _b + _c[_pos + 1 :]]
            if _mut_aa == "*":
                continue
            if _mut_aa == _aa:
                _sp += 1
            else:
                _np += 1
    _tot = _sp + _np
    CODON_SITES_4[_c] = (3.0 * _sp / float(_tot), 3.0 * _np / float(_tot))

PAIR_DIFFS_4 = {}


def codon_pair_diffs_ng86(c1, c2):
    if (c1, c2) in PAIR_DIFFS_4:
        return PAIR_DIFFS_4[(c1, c2)]
    if c1 == c2:
        PAIR_DIFFS_4[(c1, c2)] = (0.0, 0.0)
        return (0.0, 0.0)
    diffs = [i for i in range(3) if c1[i] != c2[i]]
    paths = []
    for perm in permutations(diffs):
        curr = list(c1)
        ss, ns, stop = 0.0, 0.0, False
        for pos in perm:
            prev_aa = CODON_TABLE_4["".join(curr)]
            curr[pos] = c2[pos]
            next_aa = CODON_TABLE_4["".join(curr)]
            if next_aa == "*":
                stop = True
                break
            if next_aa == prev_aa:
                ss += 1.0
            else:
                ns += 1.0
        if not stop:
            paths.append((ss, ns))
    if not paths:
        ss = 1.0 if CODON_TABLE_4[c1] == CODON_TABLE_4[c2] else 0.0
        paths.append((ss, float(len(diffs)) - ss))
    res = (sum(p[0] for p in paths) / len(paths), sum(p[1] for p in paths) / len(paths))
    PAIR_DIFFS_4[(c1, c2)] = res
    return res


def pairwise_ng86_kaks(seq1, seq2):
    s1_tot, n1_tot, s2_tot, n2_tot, sd_tot, nd_tot = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    for i in range(0, min(len(seq1), len(seq2)) - 2, 3):
        c1, c2 = seq1[i : i + 3], seq2[i : i + 3]
        if c1 not in CODON_SITES_4 or c2 not in CODON_SITES_4:
            continue
        s1, n1 = CODON_SITES_4[c1]
        s2, n2 = CODON_SITES_4[c2]
        s1_tot += s1
        n1_tot += n1
        s2_tot += s2
        n2_tot += n2
        sd, nd = codon_pair_diffs_ng86(c1, c2)
        sd_tot += sd
        nd_tot += nd
    S = 0.5 * (s1_tot + s2_tot)
    N = 0.5 * (n1_tot + n2_tot)
    pS = sd_tot / S if S > 0 else 0.0
    pN = nd_tot / N if N > 0 else 0.0
    ks = (-0.75 * math.log(1.0 - (4.0 / 3.0) * pS)) if pS < 0.75 else float("nan")
    ka = (-0.75 * math.log(1.0 - (4.0 / 3.0) * pN)) if pN < 0.75 else float("nan")
    ratio = (ka / ks) if (not math.isnan(ka) and not math.isnan(ks) and ks > 0.0) else float("nan")
    return ka, ks, ratio


def pairwise_k2p(seq1, seq2):
    valid, ts, tv = 0, 0, 0
    for b1, b2 in zip(seq1, seq2):
        if b1 in VALID_BASES and b2 in VALID_BASES:
            valid += 1
            if b1 != b2:
                if (b1, b2) in TRANSITIONS:
                    ts += 1
                else:
                    tv += 1
    if valid == 0:
        return float("nan"), float("nan")
    p_dist = (ts + tv) / float(valid)
    P, Q = ts / float(valid), tv / float(valid)
    t1, t2 = 1.0 - 2.0 * P - Q, 1.0 - 2.0 * Q
    k2p = (-0.5 * math.log(t1) - 0.25 * math.log(t2)) if (t1 > 0.0 and t2 > 0.0) else float("nan")
    return p_dist, k2p


def calc_pop_neutrality_stats(seq_map, taxa_list):
    """Compute S, singletons eta_s, h, Hd, Pi, theta_W, K2P, Tajima's D, Fu & Li's D* and F*."""
    n = len(taxa_list)
    aln_len = len(seq_map[taxa_list[0]])
    valid_cols = [
        [seq_map[t][pos] for t in taxa_list]
        for pos in range(aln_len)
        if all(seq_map[t][pos] in VALID_BASES for t in taxa_list)
    ]
    L = len(valid_cols)
    S = 0
    eta_s = 0
    for col in valid_cols:
        counts = Counter(col)
        if len(counts) >= 2:
            S += 1
            if min(counts.values()) == 1:
                eta_s += 1

    haps = ["".join(col[i] for col in valid_cols) for i in range(n)]
    hap_counts = Counter(haps)
    h = len(hap_counts)
    Hd = (n / float(n - 1)) * (1.0 - sum((c / float(n)) ** 2 for c in hap_counts.values())) if n > 1 else 0.0

    p_vals, k2p_vals, diffs_list = [], [], []
    for i in range(n):
        for j in range(i + 1, n):
            d = sum(1 for a, b in zip(haps[i], haps[j]) if a != b)
            diffs_list.append(d)
            p_d, k2p_d = pairwise_k2p(haps[i], haps[j])
            p_vals.append(p_d)
            k2p_vals.append(k2p_d)

    k = sum(diffs_list) / float(len(diffs_list)) if diffs_list else 0.0
    Pi = k / float(L) if L > 0 else 0.0
    mean_k2p = sum(k2p_vals) / float(len(k2p_vals)) if k2p_vals else 0.0

    a1 = sum(1.0 / i for i in range(1, n))
    a2 = sum(1.0 / (i * i) for i in range(1, n))
    theta_W = (S / a1) / float(L) if (L > 0 and a1 > 0) else 0.0

    if S == 0 or n < 4:
        taj_D, fl_D_star, fl_F_star = float("nan"), float("nan"), float("nan")
    else:
        b1 = (n + 1.0) / (3.0 * (n - 1.0))
        b2 = (2.0 * (n * n + n + 3.0)) / (9.0 * n * (n - 1.0))
        c1 = b1 - (1.0 / a1)
        c2 = b2 - ((n + 2.0) / (a1 * n)) + (a2 / (a1 * a1))
        e1 = c1 / a1
        e2 = c2 / (a1 * a1 + a2)
        var_d = e1 * S + e2 * S * (S - 1.0)
        taj_D = (k - (S / a1)) / math.sqrt(var_d) if var_d > 0 else float("nan")

        # Fu & Li (1993) D* and F*
        a_n1 = a1 + (1.0 / n)
        cn = 2.0 * (n * a1 - 2.0 * (n - 1.0)) / float((n - 1.0) * (n - 2.0))
        dn = cn + ((n - 2.0) / ((n - 1.0) ** 2)) + (2.0 / (n - 1.0)) * (1.5 - ((2.0 * a_n1 - 3.0) / (n - 2.0)) - (1.0 / n))
        v_dstar = (((n / (n - 1.0)) ** 2) * a2 + (a1 ** 2) * dn - 2.0 * (n * a1 * (a1 + 1.0)) / ((n - 1.0) ** 2)) / (a1 ** 2 + a2)
        u_dstar = (n / (n - 1.0)) * (a1 - (n / (n - 1.0))) - v_dstar
        var_dstar = u_dstar * S + v_dstar * (S ** 2)
        fl_D_star = (((n / (n - 1.0)) * S) - a1 * eta_s) / math.sqrt(var_dstar) if var_dstar > 0 else float("nan")

        v_fstar = (dn + (2.0 * (n * n + n + 3.0)) / (9.0 * n * (n - 1.0)) - (2.0 / (n - 1.0)) * (4.0 * a2 - 6.0 + (8.0 / n))) / (a1 ** 2 + a2)
        u_fstar = (((n / (n - 1.0)) + ((n + 1.0) / (3.0 * (n - 1.0))) - (4.0 / (n * (n - 1.0))) + (2.0 * (n + 1.0) / ((n - 1.0) ** 2)) * (a_n1 - (2.0 * n / (n + 1.0)))) / a1) - v_fstar
        var_fstar = u_fstar * S + v_fstar * (S ** 2)
        fl_F_star = (k - ((n - 1.0) / n) * eta_s) / math.sqrt(var_fstar) if var_fstar > 0 else float("nan")

    return {
        "L": L, "S": S, "Singletons": eta_s, "h": h, "Hd": Hd, "Pi": Pi,
        "Theta_W": theta_W, "K2P": mean_k2p, "Tajimas_D": taj_D,
        "FuLi_D_star": fl_D_star, "FuLi_F_star": fl_F_star,
    }


def mcdonald_kreitman_counts(seq_map, dk_taxa, kb_taxa):
    """Classify coding codon sites into Pn, Ps (polymorphic within lakes) and Dn, Ds (fixed between lakes)."""
    seq_len = len(seq_map[dk_taxa[0]])
    pn, ps, dn, ds = 0, 0, 0, 0
    for i in range(0, seq_len - 2, 3):
        dk_codons = [seq_map[t][i : i + 3] for t in dk_taxa]
        kb_codons = [seq_map[t][i : i + 3] for t in kb_taxa]
        if any(c not in CODON_TABLE_4 for c in dk_codons + kb_codons):
            continue
        dk_set = set(dk_codons)
        kb_set = set(kb_codons)
        if len(dk_set | kb_set) <= 1:
            continue
        if len(dk_set) == 1 and len(kb_set) == 1 and dk_set != kb_set:
            c1, c2 = next(iter(dk_set)), next(iter(kb_set))
            if CODON_TABLE_4[c1] == CODON_TABLE_4[c2]:
                ds += 1
            else:
                dn += 1
        else:
            all_c = sorted(dk_set | kb_set)
            ref_aa = CODON_TABLE_4[all_c[0]]
            if any(CODON_TABLE_4[c] != ref_aa for c in all_c[1:]):
                pn += 1
            else:
                ps += 1
    ni = ((pn / float(ps)) / (dn / float(ds))) if (ps > 0 and dn > 0 and ds > 0) else float("nan")
    return pn, ps, dn, ds, ni


def run_mafft_dict(seq_dict, order):
    lengths = {len(seq_dict[k]) for k in order}
    if len(lengths) == 1:
        return dict(seq_dict)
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


def main():
    parser = argparse.ArgumentParser(description="Population-level comparative sequence, codon usage, and selection analysis.")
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
        "--out-dir",
        type=Path,
        default=Path("/data/users/fscitfbu/jellyfish_mitogenome/pop_comp_selection"),
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    samples = [
        normalize_sample_id(line.split()[0])
        for line in args.manifest.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    dk_taxa = [s for s in samples if s.startswith("DK")]
    kb_taxa = [s for s in samples if s.startswith("KB")]

    whole_genomes = {}
    sample_loci = {}
    dk4_intervals = []

    for s in samples:
        _, gseq = read_fasta_single(args.curated_dir / "{}_curated.fasta".format(s))
        whole_genomes[s] = gseq
        by_name, by_cat, intervals = parse_final_gff3(args.gff_dir / "{}_final.gff3".format(s), gseq)
        sample_loci[s] = (by_name, by_cat)
        if s == "DK4":
            dk4_intervals = intervals

    # 1. Section 2.3: Base composition & AT/GC skewness (individual + DK vs KB summary)
    comp_ind_rows = []
    region_metrics_by_pop = defaultdict(lambda: {"DK": [], "KB": []})

    region_order = [
        "Whole_Mitogenome", "Concatenated_13_PCGs", "PCG_Pos1", "PCG_Pos2", "PCG_Pos3",
        "Concatenated_rRNAs", "Concatenated_tRNAs",
    ] + CANONICAL_PCGS

    for s in samples:
        cohort = "DK" if s.startswith("DK") else "KB"
        by_name, by_cat = sample_loci[s]
        concat_13 = "".join(clean_coding_seq(by_name[g][4]) for g in CANONICAL_PCGS)
        pos1 = concat_13[0::3]
        pos2 = concat_13[1::3]
        pos3 = concat_13[2::3]
        concat_rrna = "".join(seq for _, seq in by_cat["rRNA"])
        concat_trna = "".join(seq for _, seq in by_cat["tRNA"])

        reg_seqs = {
            "Whole_Mitogenome": whole_genomes[s],
            "Concatenated_13_PCGs": concat_13,
            "PCG_Pos1": pos1,
            "PCG_Pos2": pos2,
            "PCG_Pos3": pos3,
            "Concatenated_rRNAs": concat_rrna,
            "Concatenated_tRNAs": concat_trna,
        }
        for g in CANONICAL_PCGS:
            reg_seqs[g] = clean_coding_seq(by_name[g][4])

        for rname in region_order:
            st = calc_comp_and_skew(reg_seqs[rname])
            region_metrics_by_pop[rname][cohort].append(st)
            comp_ind_rows.append({
                "Sample": s,
                "Cohort": cohort,
                "Genomic_Region": rname,
                "Length_bp": st["Length_bp"],
                "A_pct": fmt(st["A_pct"], 2),
                "T_pct": fmt(st["T_pct"], 2),
                "G_pct": fmt(st["G_pct"], 2),
                "C_pct": fmt(st["C_pct"], 2),
                "AT_pct": fmt(st["AT_pct"], 2),
                "GC_pct": fmt(st["GC_pct"], 2),
                "AT_skew": fmt(st["AT_skew"], 4),
                "GC_skew": fmt(st["GC_skew"], 4),
            })

    with (args.out_dir / "pop_nucleotide_composition_individual_16.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(comp_ind_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(comp_ind_rows)

    comp_sum_rows = []
    for rname in region_order:
        dk_list = region_metrics_by_pop[rname]["DK"]
        kb_list = region_metrics_by_pop[rname]["KB"]
        all_list = dk_list + kb_list
        dk_at, dk_at_sd = mean_sd([x["AT_pct"] for x in dk_list])
        kb_at, kb_at_sd = mean_sd([x["AT_pct"] for x in kb_list])
        al_at, al_at_sd = mean_sd([x["AT_pct"] for x in all_list])
        _, p_at = mann_whitney_u_test([x["AT_pct"] for x in dk_list], [x["AT_pct"] for x in kb_list])

        dk_ats, dk_ats_sd = mean_sd([x["AT_skew"] for x in dk_list])
        kb_ats, kb_ats_sd = mean_sd([x["AT_skew"] for x in kb_list])
        _, p_ats = mann_whitney_u_test([x["AT_skew"] for x in dk_list], [x["AT_skew"] for x in kb_list])

        dk_gcs, dk_gcs_sd = mean_sd([x["GC_skew"] for x in dk_list])
        kb_gcs, kb_gcs_sd = mean_sd([x["GC_skew"] for x in kb_list])
        _, p_gcs = mann_whitney_u_test([x["GC_skew"] for x in dk_list], [x["GC_skew"] for x in kb_list])

        comp_sum_rows.append({
            "Genomic_Region": rname,
            "DK_AT_pct_Mean_SD": "{:.2f} +/- {:.2f}".format(dk_at, dk_at_sd),
            "KB_AT_pct_Mean_SD": "{:.2f} +/- {:.2f}".format(kb_at, kb_at_sd),
            "All16_AT_pct_Mean_SD": "{:.2f} +/- {:.2f}".format(al_at, al_at_sd),
            "MWU_p_AT_pct": fmt(p_at, 4),
            "DK_AT_skew_Mean_SD": "{:.4f} +/- {:.4f}".format(dk_ats, dk_ats_sd),
            "KB_AT_skew_Mean_SD": "{:.4f} +/- {:.4f}".format(kb_ats, kb_ats_sd),
            "MWU_p_AT_skew": fmt(p_ats, 4),
            "DK_GC_skew_Mean_SD": "{:.4f} +/- {:.4f}".format(dk_gcs, dk_gcs_sd),
            "KB_GC_skew_Mean_SD": "{:.4f} +/- {:.4f}".format(kb_gcs, kb_gcs_sd),
            "MWU_p_GC_skew": fmt(p_gcs, 4),
        })

    with (args.out_dir / "pop_nucleotide_composition_DK_vs_KB_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(comp_sum_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(comp_sum_rows)

    # 2. Section 2.4: Codon usage bias (RSCU, GC12, GC3, GC3s, ENc, Neutrality, P2)
    ind_codon_rows = []
    rscu_by_sample = {}
    for s in samples:
        cohort = "DK" if s.startswith("DK") else "KB"
        by_name, _ = sample_loci[s]
        concat_13 = "".join(clean_coding_seq(by_name[g][4]) for g in CANONICAL_PCGS)
        cu = compute_codon_usage(concat_13)
        rscu_by_sample[s] = cu["RSCU"]
        ind_codon_rows.append({
            "Sample": s,
            "Cohort": cohort,
            "Sense_Codons": cu["Codons"],
            "GC1_pct": fmt(100.0 * cu["GC1"], 2),
            "GC2_pct": fmt(100.0 * cu["GC2"], 2),
            "GC12_pct": fmt(100.0 * cu["GC12"], 2),
            "GC3_pct": fmt(100.0 * cu["GC3"], 2),
            "GC3s_pct": fmt(100.0 * cu["GC3s"], 2),
            "ENc_Observed": fmt(cu["ENc"], 3),
            "ENc_Expected_Neutral": fmt(cu["ENc_Expected"], 3),
            "ENc_Diff_Exp_Minus_Obs": fmt(cu["ENc_Diff"], 3),
            "P2_Index": fmt(cu["P2"], 4),
        })

    with (args.out_dir / "pop_codon_indices_by_individual_16.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ind_codon_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ind_codon_rows)

    rscu_rows = []
    for codon in SENSE_CODONS_4:
        aa = CODON_TABLE_4[codon]
        dk_r, dk_sd = mean_sd([rscu_by_sample[s][codon] for s in dk_taxa])
        kb_r, kb_sd = mean_sd([rscu_by_sample[s][codon] for s in kb_taxa])
        al_r, al_sd = mean_sd([rscu_by_sample[s][codon] for s in samples])
        bias = "Preferred (>1)" if al_r > 1.0001 else ("Underrepresented (<1)" if al_r < 0.9999 else "Unbiased (=1)")
        rscu_rows.append({
            "Amino_Acid": aa,
            "Degeneracy_Code4": len(AA_TO_CODONS_4[aa]),
            "Codon": codon,
            "Third_Base": codon[2],
            "DK_RSCU_Mean_SD": "{:.4f} +/- {:.4f}".format(dk_r, dk_sd),
            "KB_RSCU_Mean_SD": "{:.4f} +/- {:.4f}".format(kb_r, kb_sd),
            "Berau16_RSCU_Mean": fmt(al_r, 4),
            "Berau16_RSCU_SD": fmt(al_sd, 4),
            "Usage_Class": bias,
        })

    with (args.out_dir / "pop_rscu_62codons_DK_vs_KB.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rscu_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rscu_rows)

    pcg_codon_rows = []
    neut_rows = []
    for pop_label, sub_taxa in [
        ("Kuku_Lake_DK (n=8)", dk_taxa),
        ("Kakaban_Lake_KB (n=8)", kb_taxa),
        ("Combined_Berau (n=16)", samples),
    ]:
        gc12_list, gc3_list = [], []
        for g in CANONICAL_PCGS:
            g_metrics = [compute_codon_usage(clean_coding_seq(sample_loci[s][0][g][4])) for s in sub_taxa]
            m_gc12 = sum(m["GC12"] for m in g_metrics) / len(g_metrics)
            m_gc3 = sum(m["GC3"] for m in g_metrics) / len(g_metrics)
            m_gc3s = sum(m["GC3s"] for m in g_metrics) / len(g_metrics)
            m_enc = sum(m["ENc"] for m in g_metrics) / len(g_metrics)
            m_exp = sum(m["ENc_Expected"] for m in g_metrics) / len(g_metrics)
            m_p2 = sum(m["P2"] for m in g_metrics) / len(g_metrics)
            gc12_list.append(m_gc12)
            gc3_list.append(m_gc3)
            pcg_codon_rows.append({
                "Population": pop_label,
                "PCG": g,
                "Codons": g_metrics[0]["Codons"],
                "GC12_pct": fmt(100.0 * m_gc12, 2),
                "GC3_pct": fmt(100.0 * m_gc3, 2),
                "GC3s_pct": fmt(100.0 * m_gc3s, 2),
                "ENc_Observed": fmt(m_enc, 3),
                "ENc_Expected": fmt(m_exp, 3),
                "P2_Index": fmt(m_p2, 4),
            })

        slope, intercept, r2, p_reg = ols_regression_with_p(gc3_list, gc12_list)
        neut_rows.append({
            "Population": pop_label,
            "PCGs_n": len(CANONICAL_PCGS),
            "Neutrality_Slope_GC12_vs_GC3": fmt(slope, 4),
            "Intercept": fmt(intercept, 4),
            "R_Squared": fmt(r2, 4),
            "Regression_p_value": fmt(p_reg, 4),
            "Mutation_Bias_pct": fmt(100.0 * abs(slope), 2),
            "Natural_Selection_pct": fmt(100.0 * (1.0 - abs(slope)), 2),
        })

    with (args.out_dir / "pop_codon_indices_by_pcg_DK_vs_KB.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pcg_codon_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pcg_codon_rows)

    with (args.out_dir / "pop_neutrality_regression_DK_vs_KB.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(neut_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(neut_rows)

    # 3. Section 2.5: Population diversity, divergence, Ka/Ks, and McDonald-Kreitman tests
    whole_aln = run_mafft_dict(whole_genomes, samples)

    locus_alignments = {}
    for g in CANONICAL_PCGS:
        locus_alignments[g] = (
            {s: clean_coding_seq(sample_loci[s][0][g][4]) for s in samples},
            True,
        )
    locus_alignments["Concatenated_13_PCGs"] = (
        {s: "".join(clean_coding_seq(sample_loci[s][0][g][4]) for g in CANONICAL_PCGS) for s in samples},
        True,
    )
    for rrna in ("rrnL", "rrnS"):
        raw_r = {s: sample_loci[s][0][rrna][4] for s in samples}
        locus_alignments[rrna] = (run_mafft_dict(raw_r, samples), False)
    locus_alignments["Whole_Mitogenome"] = (whole_aln, False)

    div_rows = []
    sel_rows = []

    analysis_loci_order = CANONICAL_PCGS + ["Concatenated_13_PCGs", "rrnL", "rrnS", "Whole_Mitogenome"]
    for locus in analysis_loci_order:
        aln_map, is_coding = locus_alignments[locus]
        dk_st = calc_pop_neutrality_stats(aln_map, dk_taxa)
        kb_st = calc_pop_neutrality_stats(aln_map, kb_taxa)
        al_st = calc_pop_neutrality_stats(aln_map, samples)

        # Between-lake divergence (Dxy, Da, K2P, Sf, Fst)
        valid_pos = [
            pos for pos in range(len(aln_map[samples[0]]))
            if all(aln_map[s][pos] in VALID_BASES for s in samples)
        ]
        L_shared = len(valid_pos)
        sf = 0
        for pos in valid_pos:
            a1 = {aln_map[s][pos] for s in dk_taxa}
            a2 = {aln_map[s][pos] for s in kb_taxa}
            if len(a1) == 1 and len(a2) == 1 and a1 != a2:
                sf += 1

        btw_p, btw_k2p = [], []
        for d in dk_taxa:
            for k in kb_taxa:
                sd_seq = "".join(aln_map[d][pos] for pos in valid_pos)
                sk_seq = "".join(aln_map[k][pos] for pos in valid_pos)
                p_d, k2p_d = pairwise_k2p(sd_seq, sk_seq)
                btw_p.append(p_d)
                btw_k2p.append(k2p_d)

        dxy = sum(btw_p) / float(len(btw_p))
        btw_k2p_mean = sum(btw_k2p) / float(len(btw_k2p))
        pi_w = 0.5 * (dk_st["Pi"] + kb_st["Pi"])
        da = dxy - pi_w
        fst = 1.0 - (pi_w / dxy) if dxy > 0 else 0.0

        div_rows.append({
            "Locus": locus,
            "Unambiguous_bp": L_shared,
            "DK_S": dk_st["S"],
            "DK_h": dk_st["h"],
            "DK_Hd": fmt(dk_st["Hd"], 4),
            "DK_Pi": fmt(dk_st["Pi"], 6),
            "DK_K2P": fmt(dk_st["K2P"], 6),
            "DK_Tajimas_D": fmt(dk_st["Tajimas_D"], 4),
            "DK_FuLi_D_star": fmt(dk_st["FuLi_D_star"], 4),
            "DK_FuLi_F_star": fmt(dk_st["FuLi_F_star"], 4),
            "KB_S": kb_st["S"],
            "KB_h": kb_st["h"],
            "KB_Hd": fmt(kb_st["Hd"], 4),
            "KB_Pi": fmt(kb_st["Pi"], 6),
            "KB_K2P": fmt(kb_st["K2P"], 6),
            "KB_Tajimas_D": fmt(kb_st["Tajimas_D"], 4),
            "KB_FuLi_D_star": fmt(kb_st["FuLi_D_star"], 4),
            "KB_FuLi_F_star": fmt(kb_st["FuLi_F_star"], 4),
            "Fixed_Diffs_Sf": sf,
            "Between_Dxy": fmt(dxy, 6),
            "Between_K2P": fmt(btw_k2p_mean, 6),
            "Net_Divergence_Da": fmt(da, 6),
            "Hudsons_Fst": fmt(fst, 4),
        })

        if is_coding:
            # Nei-Gojobori Ka/Ks across all 120 Berau pairs and 64 inter-lake DK vs KB pairs
            ka_all, ks_all, r_all = [], [], []
            for i in range(len(samples)):
                for j in range(i + 1, len(samples)):
                    ka, ks, ratio = pairwise_ng86_kaks(aln_map[samples[i]], aln_map[samples[j]])
                    if not math.isnan(ka):
                        ka_all.append(ka)
                    if not math.isnan(ks):
                        ks_all.append(ks)
                    if not math.isnan(ratio):
                        r_all.append(ratio)

            ka_btw, ks_btw, r_btw = [], [], []
            for d in dk_taxa:
                for k in kb_taxa:
                    ka, ks, ratio = pairwise_ng86_kaks(aln_map[d], aln_map[k])
                    if not math.isnan(ka):
                        ka_btw.append(ka)
                    if not math.isnan(ks):
                        ks_btw.append(ks)
                    if not math.isnan(ratio):
                        r_btw.append(ratio)

            m_ka_all = sum(ka_all) / len(ka_all) if ka_all else float("nan")
            m_ks_all = sum(ks_all) / len(ks_all) if ks_all else float("nan")
            m_r_all = (m_ka_all / m_ks_all) if (not math.isnan(m_ka_all) and not math.isnan(m_ks_all) and m_ks_all > 0) else float("nan")

            m_ka_btw = sum(ka_btw) / len(ka_btw) if ka_btw else float("nan")
            m_ks_btw = sum(ks_btw) / len(ks_btw) if ks_btw else float("nan")
            m_r_btw = (m_ka_btw / m_ks_btw) if (not math.isnan(m_ka_btw) and not math.isnan(m_ks_btw) and m_ks_btw > 0) else float("nan")

            pn, ps, dn, ds, ni = mcdonald_kreitman_counts(aln_map, dk_taxa, kb_taxa)

            if math.isnan(m_r_btw):
                regime = "Zero_Synonymous_Diffs (Ks=0)"
            elif m_r_btw < 1.0:
                regime = "Purifying_Selection (Ka/Ks < 1)"
            elif m_r_btw > 1.0:
                regime = "Positive_Selection (Ka/Ks > 1)"
            else:
                regime = "Neutral (Ka/Ks = 1)"

            sel_rows.append({
                "PCG": locus,
                "Coding_bp": len(aln_map[samples[0]]),
                "Berau16_Mean_Ka": fmt(m_ka_all, 6),
                "Berau16_Mean_Ks": fmt(m_ks_all, 6),
                "Berau16_Ka_Ks_Ratio": fmt(m_r_all, 4),
                "InterLake_DK_KB_Ka": fmt(m_ka_btw, 6),
                "InterLake_DK_KB_Ks": fmt(m_ks_btw, 6),
                "InterLake_DK_KB_Ka_Ks": fmt(m_r_btw, 4),
                "MK_Poly_Nonsyn_Pn": pn,
                "MK_Poly_Syn_Ps": ps,
                "MK_Fixed_Nonsyn_Dn": dn,
                "MK_Fixed_Syn_Ds": ds,
                "MK_Neutrality_Index_NI": fmt(ni, 4),
                "Selection_Interpretation": regime,
            })

    with (args.out_dir / "pop_diversity_divergence_DK_vs_KB.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(div_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(div_rows)

    with (args.out_dir / "pop_selection_kaks_mk_DK_vs_KB.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sel_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(sel_rows)

    # 4. Catalog every polymorphic nucleotide and indel across the 16 whole mitogenomes
    var_rows = []
    dk4_pos, kb1_pos = 0, 0
    for pos in range(len(whole_aln[samples[0]])):
        b_dk4 = whole_aln["DK4"][pos]
        b_kb1 = whole_aln["KB1"][pos]
        if b_dk4 != "-":
            dk4_pos += 1
        if b_kb1 != "-":
            kb1_pos += 1

        dk_alleles = Counter(whole_aln[s][pos] for s in dk_taxa)
        kb_alleles = Counter(whole_aln[s][pos] for s in kb_taxa)
        all_a = set(dk_alleles.keys()) | set(kb_alleles.keys())
        if len(all_a) <= 1:
            continue

        vtype = "Indel" if "-" in all_a else "SNP"
        dk_set, kb_set = set(dk_alleles.keys()), set(kb_alleles.keys())
        if len(dk_set) == 1 and len(kb_set) == 1 and dk_set != kb_set:
            dclass = "Fixed_InterLake_Difference"
        elif len(dk_set) > 1 and len(kb_set) == 1:
            dclass = "Kuku_DK_Polymorphic"
        elif len(dk_set) == 1 and len(kb_set) > 1:
            dclass = "Kakaban_KB_Polymorphic"
        else:
            dclass = "Shared_Polymorphism"

        c_dk4 = dk4_pos if b_dk4 != "-" else None
        if c_dk4 is None:
            loc_name, feat_cat = "Insertion_vs_DK4", "Indel"
        else:
            hits = [iv for iv in dk4_intervals if iv[0] <= c_dk4 <= iv[1]]
            if hits:
                loc_name = "/".join(h[2] for h in hits)
                feat_cat = "/".join(h[3] for h in hits)
            else:
                loc_name, feat_cat = "Intergenic_Spacer", "NonCoding"

        var_rows.append({
            "Alignment_Pos_1based": pos + 1,
            "DK4_Coord_1based": str(c_dk4) if c_dk4 is not None else "GAP",
            "KB1_Coord_1based": str(kb1_pos) if b_kb1 != "-" else "GAP",
            "Annotated_Locus": loc_name,
            "Feature_Category": feat_cat,
            "Variant_Type": vtype,
            "Divergence_Class": dclass,
            "DK_Alleles": ",".join("{}:{}".format(k, v) for k, v in sorted(dk_alleles.items())),
            "KB_Alleles": ",".join("{}:{}".format(k, v) for k, v in sorted(kb_alleles.items())),
        })

    with (args.out_dir / "pop_whole_genome_variants_DK_vs_KB.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(var_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(var_rows)

    print("Completed population-level comparative sequence, codon usage, and selection analysis (DK vs KB).")
    print("Output directory: {}".format(args.out_dir))


if __name__ == "__main__":
    main()
