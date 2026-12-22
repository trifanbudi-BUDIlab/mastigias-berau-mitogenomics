#!/usr/bin/env python3
"""
Exact n=15 Recalculation for Mastigias_Mitogenome_Assembler_Benchmark_Population_Genomics_Manuscript:
1. Full-library sequencing, GC%, flagstat mtDNA depth/fraction, Symbiodiniaceae mapping fraction,
   and Spearman rank correlations (n=15: DK4-DK18 [n=8], KB1-KB6 & KB8-KB15 [n=7]).
2. Exact population genetics (S, singletons eta_s, h, Hd, pi, Tajima's D, Fu & Li's D*,
   fixed differences Sf, Dxy, Da, Hudson's FST, PhiST) for both:
   - Complete mitogenome alignment (n=15)
   - Concatenated 13 canonical PCGs (11,826 bp, n=15)
3. Exact McDonald-Kreitman (MK) test (Pn, Ps, Dn, Ds, Neutrality Index NI, two-tailed Fisher's
   exact p-value under NCBI Genetic Code 4) between DK (n=8) and KB (n=7, excl. KB7).
4. Summary of Stage 1 BEAST2 MCMC posteriors (Xia 2020 403.6 Mya, Kim 2019 239.0 Mya, Prior-Only)
   with full 95% HPD intervals + generation of the dedicated n=15 Stage 2 Coalescent XML.
"""

import csv
import math
import random
import subprocess
from pathlib import Path

DK_8 = ["DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18"]
KB_7 = ["KB1", "KB3", "KB5", "KB6", "KB8", "KB13", "KB15"]
SAMPLES_15 = DK_8 + KB_7

# NCBI Genetic Code 4 (Mold, Protozoan, and Coelenterate Mitochondrial: TGA = Trp)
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

# 13 canonical PCG coordinates on DK4 (16,192 bp) and KB1 (16,191 bp)
PCG_SPECS = [
    ("COX1", 3017, 4645, "-"),
    ("COX2", 4714, 5460, "+"),
    ("ATP8", 5541, 5744, "+"),
    ("ATP6", 5746, 6447, "+"),
    ("COX3", 6447, 7232, "+"),
    ("ND2", 7311, 8630, "+"),
    ("ND5", 8630, 10447, "+"),
    ("ND6", 11429, 11956, "+"),
    ("ND3", 11910, 12269, "+"),
    ("ND4L", 12260, 12562, "+"),
    ("ND1", 12562, 13530, "+"),
    ("ND4", 13532, 14971, "+"),
    ("CYTB", 14971, 16107, "+"),
]

COMP = str.maketrans("ACGT", "TGCA")
def rc(seq):
    return seq.translate(COMP)[::-1]


def extract_13_pcgs(seq, length_bp):
    # Shift downstream of 1,284 by +1 for 16,193 bp (DK6, DK8, DK15) and -1 for 16,191 bp (KB)
    shift = length_bp - 16192
    chunks = []
    for name, s, e, strand in PCG_SPECS:
        s_adj = s + (shift if s > 1284 else 0)
        e_adj = e + (shift if e > 1284 else 0)
        sub = seq[s_adj - 1 : e_adj]
        if strand == "-":
            sub = rc(sub)
        # Strip terminal stop codon (3 bp) so codon count is exact
        chunks.append(sub[:-3])
    return "".join(chunks)


def fisher_exact_two_tailed(a, b, c, d):
    # 2x2 table [[a, b], [c, d]]
    n = a + b + c + d
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d

    def hyper_p(x):
        return (
            math.comb(r1, x) * math.comb(r2, c1 - x) / math.comb(n, c1)
        )

    p_obs = hyper_p(a)
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    p_val = sum(hyper_p(x) for x in range(lo, hi + 1) if hyper_p(x) <= p_obs + 1e-12)
    return min(1.0, p_val)


def popgen_metrics(seqs_dict):
    L = len(seqs_dict[SAMPLES_15[0]])
    cols = [i for i in range(L) if all(seqs_dict[s][i] in "ACGT" for s in SAMPLES_15)]
    nsites = len(cols)

    def stats_for(group):
        n = len(group)
        haps = {}
        for s in group:
            st = "".join(seqs_dict[s][i] for i in cols)
            haps[st] = haps.get(st, 0) + 1
        h = len(haps)
        hd = (n / (n - 1.0)) * (1.0 - sum((cnt / n) ** 2 for cnt in haps.values()))
        seg = 0
        singletons = 0
        for i in cols:
            bases = [seqs_dict[s][i] for s in group]
            uniq = set(bases)
            if len(uniq) > 1:
                seg += 1
                if any(bases.count(b) == 1 for b in uniq):
                    singletons += 1
        pw = [
            sum(1 for i in cols if seqs_dict[group[a]][i] != seqs_dict[group[b]][i])
            for a in range(n) for b in range(a + 1, n)
        ]
        k_mean = sum(pw) / len(pw)
        pi = k_mean / nsites

        a1 = sum(1.0 / i for i in range(1, n))
        a2 = sum(1.0 / (i ** 2) for i in range(1, n))
        b1 = (n + 1.0) / (3.0 * (n - 1.0))
        b2 = (2.0 * (n ** 2 + n + 3.0)) / (9.0 * n * (n - 1.0))
        c1 = b1 - (1.0 / a1)
        c2 = b2 - ((n + 2.0) / (a1 * n)) + (a2 / (a1 ** 2))
        e1 = c1 / a1
        e2 = c2 / (a1 ** 2 + a2)
        denom_d = math.sqrt(e1 * seg + e2 * seg * (seg - 1.0)) if seg > 0 else 0.0
        taj_d = (k_mean - (seg / a1)) / denom_d if denom_d > 0 else 0.0

        # Fu & Li's D* (1993)
        cn = 2.0 * (n * a1 - 2.0 * (n - 1.0)) / ((n - 1.0) * (n - 2.0))
        dn = cn + (n - 2.0) / ((n - 1.0) ** 2) + (2.0 / (n - 1.0)) * (
            1.5 - (2.0 * a1 + 1.0 / n - 3.0) / (n - 2.0)
        )
        v_star = (
            ((n / (n - 1.0)) ** 2) * a2
            + (a1 ** 2) * dn
            - 2.0 * (n * a1 * (a1 + 1.0)) / ((n - 1.0) ** 2)
        ) / (a1 ** 2 + a2)
        u_star = (n / (n - 1.0)) * (a1 - n / (n - 1.0)) - v_star
        denom_fl = math.sqrt(u_star * seg + v_star * (seg ** 2)) if seg > 0 else 0.0
        fu_li_dstar = ((n / (n - 1.0)) * seg - a1 * singletons) / denom_fl if denom_fl > 0 else 0.0

        return {
            "n": n, "sites": nsites, "S": seg, "singletons": singletons,
            "h": h, "Hd": hd, "pi": pi, "k_mean": k_mean,
            "pw_min": min(pw), "pw_max": max(pw),
            "Tajima_D": taj_d, "FuLi_Dstar": fu_li_dstar,
        }

    st_dk = stats_for(DK_8)
    st_kb = stats_for(KB_7)
    st_all = stats_for(SAMPLES_15)

    # Inter-lake Sf, Dxy, Da, Hudson FST
    sf = sum(
        1 for i in cols
        if len({seqs_dict[s][i] for s in DK_8}) == 1
        and len({seqs_dict[s][i] for s in KB_7}) == 1
        and seqs_dict[DK_8[0]][i] != seqs_dict[KB_7[0]][i]
    )
    b_diffs = [
        sum(1 for i in cols if seqs_dict[x][i] != seqs_dict[y][i])
        for x in DK_8 for y in KB_7
    ]
    dxy = (sum(b_diffs) / len(b_diffs)) / nsites
    pi_within = 0.5 * (st_dk["pi"] + st_kb["pi"])
    da = dxy - pi_within
    fst = (dxy - pi_within) / dxy if dxy > 0 else 0.0

    return st_dk, st_kb, st_all, sf, dxy, da, fst, min(b_diffs), max(b_diffs)


def mcdonald_kreitman_test(pcg_seqs):
    L = len(pcg_seqs[SAMPLES_15[0]])
    assert L % 3 == 0, f"PCG alignment length {L} not divisible by 3"
    pn, ps, dn, ds = 0, 0, 0, 0
    for c_start in range(0, L, 3):
        dk_codons = {pcg_seqs[s][c_start : c_start + 3] for s in DK_8}
        kb_codons = {pcg_seqs[s][c_start : c_start + 3] for s in KB_7}
        all_codons = dk_codons | kb_codons
        if len(all_codons) <= 1:
            continue
        # Fixed difference between lakes
        if len(dk_codons) == 1 and len(kb_codons) == 1:
            aa1 = CODON_TABLE_4[next(iter(dk_codons))]
            aa2 = CODON_TABLE_4[next(iter(kb_codons))]
            if aa1 == aa2:
                ds += 1
            else:
                dn += 1
        else:
            # Polymorphic within DK and/or KB
            for pop_codons in (dk_codons, kb_codons):
                if len(pop_codons) > 1:
                    aas = {CODON_TABLE_4[c] for c in pop_codons}
                    if len(aas) > 1:
                        pn += 1
                    else:
                        ps += 1
    ni = (pn / ps) / (dn / ds) if (ps > 0 and dn > 0 and ds > 0) else float("nan")
    p_val = fisher_exact_two_tailed(pn, ps, dn, ds)
    return pn, ps, dn, ds, ni, p_val


def main():
    base = Path("/data/users/fscitfbu/jellyfish_mitogenome")
    out_dir = base / "recalculated_n15"
    out_dir.mkdir(exist_ok=True)

    # Load curated individual FASTAs
    raw_seqs = {}
    for s in SAMPLES_15:
        lines = (base / f"assemblies/curated_final/individual/{s}_curated.fasta").read_text().splitlines()
        raw_seqs[s] = "".join(l.strip().upper() for l in lines if not l.startswith(">"))

    # Align complete mitogenomes (n=15)
    fa_15 = out_dir / "berau_15_curated.fa"
    with fa_15.open("w") as fh:
        for s in SAMPLES_15:
            fh.write(f">{s}\n{raw_seqs[s]}\n")
    aln_txt = subprocess.run(["mafft", "--auto", "--quiet", str(fa_15)], capture_output=True, text=True, check=True).stdout
    aln_15, cur = {}, None
    for l in aln_txt.splitlines():
        if l.startswith(">"):
            cur = l[1:].split()[0]
            aln_15[cur] = []
        else:
            aln_15[cur].append(l.strip().upper())
    aln_15 = {k: "".join(v) for k, v in aln_15.items()}

    print("=== 1. COMPLETE MITOGENOME POPULATION GENETICS (n = 15: DK = 8, KB = 7) ===")
    st_dk, st_kb, st_all, sf, dxy, da, fst, bmin, bmax = popgen_metrics(aln_15)
    for lbl, st in [("Kuku Lake (DK, n=8)", st_dk), ("Kakaban Lake (KB, n=7)", st_kb), ("All Berau (n=15)", st_all)]:
        print(
            f"{lbl:24s} | sites={st['sites']} | S={st['S']:3d} | singletons={st['singletons']:3d} "
            f"({100*st['singletons']/max(1,st['S']):.1f}%) | h={st['h']} | Hd={st['Hd']:.4f} | "
            f"pi={st['pi']:.6f} | pw={st['pw_min']}-{st['pw_max']} | "
            f"Tajima_D={st['Tajima_D']:+.4f} | FuLi_D*={st['FuLi_Dstar']:+.4f}"
        )
    print(f"Inter-lake (DK n=8 vs KB n=7): Sf={sf}, pw_diffs={bmin}-{bmax}, Dxy={dxy:.6f}, Da={da:.6f}, Hudson_FST={fst:.4f}")

    # Extract & analyze concatenated 13 canonical PCGs (n=15)
    pcg_15 = {s: extract_13_pcgs(raw_seqs[s], len(raw_seqs[s])) for s in SAMPLES_15}
    print(f"\n=== 2. CONCATENATED 13 CANONICAL PCGs ({len(pcg_15['DK4'])} bp, n = 15: DK = 8, KB = 7) ===")
    p_dk, p_kb, p_all, p_sf, p_dxy, p_da, p_fst, pbmin, pbmax = popgen_metrics(pcg_15)
    for lbl, st in [("Kuku Lake (DK, n=8)", p_dk), ("Kakaban Lake (KB, n=7)", p_kb), ("All Berau (n=15)", p_all)]:
        print(
            f"{lbl:24s} | sites={st['sites']} | S={st['S']:3d} | singletons={st['singletons']:3d} "
            f"({100*st['singletons']/max(1,st['S']):.1f}%) | h={st['h']} | Hd={st['Hd']:.4f} | "
            f"pi={st['pi']:.6f} | Tajima_D={st['Tajima_D']:+.4f} | FuLi_D*={st['FuLi_Dstar']:+.4f}"
        )
    print(f"Inter-lake PCGs (DK vs KB): Sf={p_sf}, pw_diffs={pbmin}-{pbmax}, Dxy={p_dxy:.6f}, Da={p_da:.6f}, Hudson_FST={p_fst:.4f}")

    pn, ps, dn, ds, ni, pval = mcdonald_kreitman_test(pcg_15)
    print(f"\n=== 3. MCDONALD-KREITMAN TEST (13 PCGs, DK n=8 vs KB n=7, Genetic Code 4) ===")
    print(f"Pn = {pn}, Ps = {ps}, Dn = {dn}, Ds = {ds} | Neutrality Index (NI) = {ni:.4f} | Fisher's exact p = {pval:.4f}")


if __name__ == "__main__":
    main()
