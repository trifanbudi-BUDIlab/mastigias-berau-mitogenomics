#!/usr/bin/env python3
from pathlib import Path
from itertools import combinations

def read_fasta(path):
    seqs, cur = {}, None
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}

def hudson_fst_from_matrix(var_cols, idx1, idx2, n_sites):
    n1, n2 = len(idx1), len(idx2)
    diff_between = diff_1 = diff_2 = 0
    for col in var_cols:
        # counts of each base in pop1 and pop2
        c1 = {}
        for i in idx1:
            b = col[i]
            c1[b] = c1.get(b, 0) + 1
        c2 = {}
        for i in idx2:
            b = col[i]
            c2[b] = c2.get(b, 0) + 1
        for b1, k1 in c1.items():
            for b2, k2 in c2.items():
                if b1 != b2:
                    diff_between += k1 * k2
        if len(c1) > 1:
            vals1 = list(c1.values())
            for a in range(len(vals1)):
                for b in range(a + 1, len(vals1)):
                    diff_1 += vals1[a] * vals1[b]
        if len(c2) > 1:
            vals2 = list(c2.values())
            for a in range(len(vals2)):
                for b in range(a + 1, len(vals2)):
                    diff_2 += vals2[a] * vals2[b]
    dxy = (diff_between / (n1 * n2)) / n_sites
    pi1 = (diff_1 / (n1 * (n1 - 1) / 2.0)) / n_sites
    pi2 = (diff_2 / (n2 * (n2 - 1) / 2.0)) / n_sites
    pi_within = 0.5 * (pi1 + pi2)
    return (dxy - pi_within) / dxy if dxy > 0 else 0.0

for label, path in [
    ("Whole_Mitogenome_Aligned", "pop_comp_selection/aligned/Mastigias_16_aligned.fa"),
    ("13PCG_2rRNA", "recalculated_n15/Discomedusae_30taxa_n15_full.fasta"),
]:
    seqs = read_fasta(path)
    dkk_keys = sorted([k for k in seqs if k.startswith("DK")])
    dkb_keys = sorted([k for k in seqs if k.startswith("KB") and k != "KB7"])
    all_keys = dkk_keys + dkb_keys
    n_total = len(all_keys)
    n1, n2 = len(dkk_keys), len(dkb_keys)
    vals = [seqs[k] for k in all_keys]
    L = min(len(s) for s in vals)

    var_cols = []
    unambig = 0
    for pos in range(L):
        col = [s[pos] for s in vals]
        if any(b not in "ACGT" for b in col):
            continue
        unambig += 1
        if len(set(col)) > 1:
            var_cols.append(col)

    obs_idx1 = list(range(n1))
    obs_idx2 = list(range(n1, n_total))
    obs_fst = hudson_fst_from_matrix(var_cols, obs_idx1, obs_idx2, unambig)

    all_idx = set(range(n_total))
    total_perms = 0
    ge_count = 0
    for comb in combinations(range(n_total), n2):
        idx2 = list(comb)
        idx1 = list(all_idx - set(comb))
        perm_fst = hudson_fst_from_matrix(var_cols, idx1, idx2, unambig)
        total_perms += 1
        if perm_fst >= obs_fst - 1e-12:
            ge_count += 1

    p_val = ge_count / total_perms
    print(f"{label}: n1={n1}, n2={n2}, sites={unambig}, obs_Hudson_Fst={obs_fst:.4f}, exact_p={p_val:.6f} ({ge_count}/{total_perms})")
