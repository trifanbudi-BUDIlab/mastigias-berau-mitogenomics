#!/usr/bin/env python3
"""
Parse BEAST2 trace log (.log) for ESS diagnostics and extract median node ages
(Mya and kya), 95% HPD intervals, and Bayesian posterior probabilities from the
TreeAnnotator Maximum Clade Credibility tree (Mastigias_31taxa_Strategy3_MCC.tre).
Compatible with Python 3.6+ standard library.
"""

import csv
import math
import re
from pathlib import Path


class MCCNode(object):
    def __init__(self, name="", length=0.0, meta=None, children=None):
        self.name = name
        self.length = length
        self.meta = meta if meta is not None else {}
        self.children = children if children is not None else []
        self.leaves = set()


def parse_meta_block(meta_str):
    meta = {}
    if not meta_str:
        return meta
    clean = meta_str.strip()
    if clean.startswith("[&"):
        clean = clean[2:]
    if clean.endswith("]"):
        clean = clean[:-1]
    parts = re.findall(r"([A-Za-z0-9_%.]+)=(\{[^}]*\}|[^,]+)", clean)
    for k, v in parts:
        meta[k.strip()] = v.strip()
    return meta


def parse_beast_nexus_tree(tre_path):
    raw = tre_path.read_text(encoding="utf-8")
    trans_map = {}
    t_match = re.search(r"translate\s+(.*?);", raw, re.IGNORECASE | re.DOTALL)
    if t_match:
        for item in t_match.group(1).split(","):
            parts = item.strip().split()
            if len(parts) >= 2:
                trans_map[parts[0].strip()] = parts[1].strip().strip("'\"")

    tree_m = re.search(r"tree\s+\S+\s*=\s*(?:\[[^\]]*\]\s*)?(\(.*?;)", raw, re.IGNORECASE | re.DOTALL)
    if not tree_m:
        raise ValueError("Could not locate tree string in {}".format(tre_path))
    s = tree_m.group(1).strip()
    if s.endswith(";"):
        s = s[:-1].strip()
    idx = [0]

    def _read_comment():
        if idx[0] < len(s) and s[idx[0]] == "[":
            end_c = s.find("]", idx[0])
            if end_c != -1:
                block = s[idx[0] : end_c + 1]
                idx[0] = end_c + 1
                return parse_meta_block(block)
        return {}

    def _parse():
        children = []
        if idx[0] < len(s) and s[idx[0]] == "(":
            idx[0] += 1
            while True:
                children.append(_parse())
                if idx[0] < len(s) and s[idx[0]] == ",":
                    idx[0] += 1
                elif idx[0] < len(s) and s[idx[0]] == ")":
                    idx[0] += 1
                    break
                else:
                    raise ValueError("Unexpected token at pos {}".format(idx[0]))

        lbl = []
        while idx[0] < len(s) and s[idx[0]] not in (",", ")", ":", "["):
            lbl.append(s[idx[0]])
            idx[0] += 1
        name = "".join(lbl).strip().strip("'\"")

        meta = _read_comment()
        length = 0.0
        if idx[0] < len(s) and s[idx[0]] == ":":
            idx[0] += 1
            meta.update(_read_comment())
            ln = []
            while idx[0] < len(s) and s[idx[0]] not in (",", ")", "["):
                ln.append(s[idx[0]])
                idx[0] += 1
            try:
                length = float("".join(ln).strip())
            except ValueError:
                length = 0.0
            meta.update(_read_comment())

        return MCCNode(name=name, length=length, meta=meta, children=children)

    root = _parse()

    def _remap(node):
        if not node.children and node.name in trans_map:
            node.name = trans_map[node.name]
        if not node.children:
            node.leaves = {node.name}
        else:
            res = set()
            for ch in node.children:
                res |= _remap(ch)
            node.leaves = res
        return node.leaves

    _remap(root)
    return root


def compute_ess(values):
    """Estimate Effective Sample Size (ESS) via initial positive sequence autocorrelation."""
    n = len(values)
    if n < 10:
        return float("nan")
    mean_v = sum(values) / float(n)
    centered = [v - mean_v for v in values]
    gamma0 = sum(x * x for x in centered) / float(n)
    if gamma0 <= 0.0:
        return float(n)
    max_lag = min(n // 2, 1000)
    tau = 1.0
    for lag in range(1, max_lag):
        g_lag = sum(centered[i] * centered[i + lag] for i in range(n - lag)) / float(n)
        rho = g_lag / gamma0
        if rho <= 0.0:
            break
        tau += 2.0 * rho
    return n / tau


def hpd_interval(values, alpha=0.05):
    s_vals = sorted(values)
    n = len(s_vals)
    span = int(math.floor((1.0 - alpha) * n))
    if span < 1 or span >= n:
        return s_vals[0], s_vals[-1]
    min_width = float("inf")
    best_lo, best_hi = s_vals[0], s_vals[-1]
    for i in range(n - span):
        w = s_vals[i + span] - s_vals[i]
        if w < min_width:
            min_width = w
            best_lo, best_hi = s_vals[i], s_vals[i + span]
    return best_lo, best_hi


def analyze_trace_log(log_path, out_tsv, burnin_frac=0.25):
    rows = []
    with log_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            rows.append(line.strip().split("\t"))
    header = rows[0]
    data = rows[1:]
    start_idx = int(len(data) * burnin_frac)
    post_data = data[start_idx:]

    summary = []
    for col_idx, col_name in enumerate(header):
        if col_name == "Sample":
            continue
        vals = [float(r[col_idx]) for r in post_data if r[col_idx] != "NA"]
        if not vals:
            continue
        s_vals = sorted(vals)
        med = s_vals[len(s_vals) // 2]
        mean_v = sum(vals) / float(len(vals))
        lo, hi = hpd_interval(vals, 0.05)
        ess = compute_ess(vals)
        summary.append({
            "Parameter": col_name,
            "Mean": "{:.6f}".format(mean_v),
            "Median": "{:.6f}".format(med),
            "HPD_95_Lower": "{:.6f}".format(lo),
            "HPD_95_Upper": "{:.6f}".format(hi),
            "ESS": "{:.1f}".format(ess),
        })

    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary)
    print("Wrote BEAST2 trace parameter & ESS summary ({} post-burnin samples): {}".format(len(post_data), out_tsv))


def extract_focal_node_ages(mcc_tre_path, out_tsv):
    root = parse_beast_nexus_tree(mcc_tre_path)
    nodes_by_clade = {}

    def _collect(node):
        if node.children:
            nodes_by_clade[frozenset(node.leaves)] = node
            for ch in node.children:
                _collect(ch)

    _collect(root)

    dk_set = {"DK4", "DK6", "DK8", "DK11", "DK14", "DK15", "DK16", "DK18"}
    kb_core = {"KB1", "KB3", "KB5", "KB6", "KB8", "KB13", "KB15"}
    kb_all = kb_core | {"KB7"}
    berau_all = dk_set | kb_all
    malb_core = {"Mastigias_albipunctata_PP763744", "Mastigias_albipunctata_OZ363923", "Mastigias_papua_OZ025288"}
    malb_or = malb_core | {"Mastigias_sp_OR400204"}
    mastigias_all = berau_all | malb_or | {"Mastigias_papua_OQ695499"}
    kolpophorae = mastigias_all | {"Cephea_cephea_PP763743", "Cassiopea_xamachana_JN700936"}
    rhizostomeae = kolpophorae | {
        "Nemopilema_nomurai_KY454767", "Rhopilema_esculentum_KY454768",
        "Acromitus_flagellatus_OM457248", "Catostylus_mosaicus_JN700940",
    }
    semaeostomeae = {
        "Aurelia_aurita_DQ787873", "Aurelia_coerulea_MT023105",
        "Chrysaora_quinquecirrha_HQ694730", "Pelagia_noctiluca_OQ446325",
    }
    discomedusae = rhizostomeae | semaeostomeae

    targets = [
        ("Crown Discomedusae (Calibrated Root, 403.6 Mya)", discomedusae),
        ("Crown Rhizostomeae (n = 27)", rhizostomeae),
        ("Crown Semaeostomeae (n = 4)", semaeostomeae),
        ("Crown Kolpophorae (Mastigias + Cephea + Cassiopea)", kolpophorae),
        ("Crown Mastigias (incl. M. papua OQ695499, n = 21)", mastigias_all),
        ("Berau Mastigias sp. + M. albipunctata Complex (n = 20)", berau_all | malb_or),
        ("M. albipunctata + Mastigias sp. OR400204 (n = 4)", malb_or),
        ("M. albipunctata Core (PP763744, OZ363923, OZ025288)", malb_core),
        ("Berau Marine Lakes Crown Clade (DK + KB, n = 16)", berau_all),
        ("Berau excl. KB7 (DK + Core KB, n = 15)", dk_set | kb_core),
        ("Kuku Lake Crown Clade (DK, n = 8)", dk_set),
        ("Kakaban Lake Core Crown Clade (KB excl. KB7, n = 7)", kb_core),
    ]

    rows = []
    for label, target_set in targets:
        node = nodes_by_clade.get(frozenset(target_set))
        if node is None:
            rows.append({
                "Evolutionary_Node": label,
                "Monophyletic_in_MCC": "No",
                "Posterior_Prob": "NA",
                "Median_Age_Mya": "NA",
                "HPD_95_Lower_Mya": "NA",
                "HPD_95_Upper_Mya": "NA",
                "Median_Age_kya": "NA",
            })
            continue
        med_str = node.meta.get("height_median") or node.meta.get("height") or "NA"
        hpd_raw = node.meta.get("height_95%_HPD", "{NA,NA}").strip("{}")
        hpd_parts = [x.strip() for x in hpd_raw.split(",")]
        pp_str = node.meta.get("posterior", "NA")
        try:
            med_val = float(med_str)
            med_kya = "{:.2f}".format(med_val * 1000.0)
            med_fmt = "{:.4f}".format(med_val)
        except ValueError:
            med_kya = "NA"
            med_fmt = med_str
        rows.append({
            "Evolutionary_Node": label,
            "Monophyletic_in_MCC": "Yes",
            "Posterior_Prob": pp_str,
            "Median_Age_Mya": med_fmt,
            "HPD_95_Lower_Mya": "{:.4f}".format(float(hpd_parts[0])) if len(hpd_parts) == 2 and hpd_parts[0] != "NA" else "NA",
            "HPD_95_Upper_Mya": "{:.4f}".format(float(hpd_parts[1])) if len(hpd_parts) == 2 and hpd_parts[1] != "NA" else "NA",
            "Median_Age_kya": med_kya,
        })

    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print("Wrote calibrated node-age summary table: {}".format(out_tsv))


def main():
    base = Path("/data/users/fscitfbu/jellyfish_mitogenome/divergence_time/beast2_strategy3")
    analyze_trace_log(base / "Mastigias_31taxa_Strategy3_BEAST2.log", base / "beast2_trace_ess_summary.tsv")
    extract_focal_node_ages(base / "Mastigias_31taxa_Strategy3_MCC.tre", base / "beast2_calibrated_node_ages.tsv")


if __name__ == "__main__":
    main()
