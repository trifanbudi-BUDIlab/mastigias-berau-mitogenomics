import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 8.5,
    "axes.linewidth": 0.8,
})

TREE_FILE = "Mastigias_30taxa_combined_MCC.tree"
OUT_PDF = "Figure_4B_BEAST2_30taxa_MCC.pdf"
OUT_PNG = "Figure_4B_BEAST2_30taxa_MCC.png"

with open(TREE_FILE) as f:
    text = f.read()

trans = {}
m_trans = re.search(r"Translate\s+(.*?);", text, re.S | re.I)
if m_trans:
    for line in m_trans.group(1).strip().splitlines():
        line = line.strip().rstrip(",")
        if not line:
            continue
        idx, name = line.split(None, 1)
        trans[idx] = name.strip().strip("'\"")

m_tree = re.search(r"^tree\s+TREE_MCC_median\s*=\s*(.*);$", text, re.M)
if not m_tree:
    raise SystemExit("TREE_MCC_median not found in " + TREE_FILE)
newick = m_tree.group(1).strip()

pos = 0
def parse_comment():
    global pos
    if pos < len(newick) and newick[pos] == "[":
        end = newick.index("]", pos)
        c = newick[pos + 1:end]
        pos = end + 1
        return c
    return ""

def parse_node():
    global pos
    node = {"children": [], "label": "", "comment": "", "leaves": set()}
    if newick[pos] == "(":
        pos += 1
        while True:
            ch = parse_node()
            node["children"].append(ch)
            node["leaves"] |= ch["leaves"]
            if newick[pos] == ",":
                pos += 1
            elif newick[pos] == ")":
                pos += 1
                break
    else:
        start = pos
        while pos < len(newick) and newick[pos] not in ",():[":
            pos += 1
        raw = newick[start:pos].strip()
        node["label"] = trans.get(raw, raw)
        node["leaves"].add(node["label"])
    node["comment"] = parse_comment()
    if pos < len(newick) and newick[pos] == ":":
        pos += 1
        while pos < len(newick) and newick[pos] not in ",()[":
            pos += 1
    return node

root = parse_node()

def extract_stats(n):
    c = n["comment"]
    pp = re.search(r"posterior=([0-9.eE+-]+)", c)
    hm = re.search(r"height_median=([0-9.eE+-]+)", c)
    hpd = re.search(r"height_95%_HPD=\{([0-9.eE+-]+),([0-9.eE+-]+)\}", c)
    n["pp"] = float(pp.group(1)) if pp else None
    n["age"] = float(hm.group(1)) if hm else 0.0
    n["lo"] = float(hpd.group(1)) if hpd else n["age"]
    n["hi"] = float(hpd.group(2)) if hpd else n["age"]
    for ch in n["children"]:
        extract_stats(ch)

extract_stats(root)

# Ladderize gently so largest clades sit cleanly
def sort_tree(n):
    for ch in n["children"]:
        sort_tree(ch)
    def _key(c):
        ls = c["leaves"]
        is_sem = all(any(k in x.lower() for k in ("aurelia", "chrysaora", "pelagia")) for x in ls)
        if is_sem:
            if any("pelagia" in x.lower() or "chrysaora" in x.lower() for x in ls):
                return (-2, 0 if any("pelagia" in x.lower() for x in ls) else 1)
            return (-1, 0 if any("aurita" in x.lower() for x in ls) else 1)
        return (0, len(ls))
    n["children"].sort(key=_key)

sort_tree(root)

# Assign tip y-positions
y_counter = [0]
def assign_y(n):
    if not n["children"]:
        n["y"] = y_counter[0]
        y_counter[0] += 1
    else:
        for ch in n["children"]:
            assign_y(ch)
        n["y"] = sum(ch["y"] for ch in n["children"]) / len(n["children"])

assign_y(root)

def clean_label(lbl):
    if re.fullmatch(r"DK\d+", lbl):
        return "DKK" + lbl[2:]
    if re.fullmatch(r"KB\d+", lbl):
        return "DKB" + lbl[2:]
    if lbl == "Mastigias_papua_OZ025288":
        return "M. albipunctata (OZ025288*)"
    parts = lbl.split("_")
    if len(parts) >= 3 and re.match(r"^[A-Z]{2}\d+", parts[-1]):
        acc = parts[-1]
        sp = " ".join(parts[:-1])
        sp = re.sub(r"^Mastigias ", "M. ", sp)
        return f"{sp} ({acc})"
    return lbl.replace("_", " ")

def clade_group(n):
    ls = n["leaves"]
    if all(re.fullmatch(r"DK\d+", x) for x in ls):
        return "DKK"
    if all(re.fullmatch(r"KB\d+", x) for x in ls):
        return "DKB"
    return "REF"

COLORS = {"DKK": "#e67e22", "DKB": "#2b8cbe", "REF": "#333333"}
FILL_DKK = "#fdbb84"
FILL_DKB = "#9ecae1"

fig, ax = plt.subplots(figsize=(10.2, 8.2))

# Subtle geological era shading (reverse axis: 450 -> 0 Mya)
eras = [
    (450, 251.9, "#f5f5f5", "Paleozoic"),
    (251.9, 66.0, "#eef3f7", "Mesozoic"),
    (66.0, 0.0, "#faf6ee", "Cenozoic"),
]
for x0, x1, col, name in eras:
    ax.axvspan(x0, x1, color=col, zorder=0, lw=0)
    ax.text((x0 + x1) / 2, y_counter[0] + 0.15, name,
            ha="center", va="bottom", fontsize=8, color="#555555", fontweight="bold")

def draw(n):
    col = COLORS[clade_group(n)]
    if n["children"]:
        ys = [ch["y"] for ch in n["children"]]
        # Vertical connector
        ax.plot([n["age"], n["age"]], [min(ys), max(ys)], color=col, lw=1.25, zorder=2)
        # 95% HPD bar
        if n["hi"] > n["lo"] and (n["hi"] - n["lo"]) > 0.25:
            ax.plot([n["lo"], n["hi"]], [n["y"], n["y"]],
                    color="#6b8ba4", lw=3.8, alpha=0.45, solid_capstyle="butt", zorder=1)
        # Branch lines to children
        for ch in n["children"]:
            ccol = COLORS[clade_group(ch)]
            ax.plot([n["age"], ch["age"]], [ch["y"], ch["y"]], color=ccol, lw=1.25, zorder=2)
            draw(ch)
        # Node label: median age & PP >= 0.70 for key clades (skip tiny <0.3 Mya internal splits to avoid clutter)
        if n["pp"] is not None and n["pp"] >= 0.70 and len(n["leaves"]) >= 2:
            if n["age"] >= 1.0 or len(n["leaves"]) in (7, 8):
                age_txt = f"{n['age']:.1f}" if n["age"] >= 10 else f"{n['age']:.2f}"
                lbl = f"{age_txt} Mya\nPP={n['pp']:.2f}"
                x_off = 12.0 if n["age"] < 1.0 else (18.0 if 4.5 < n["age"] < 7.0 else 3.0)
                ax.text(n["age"] + x_off, n["y"] + 0.12, lbl,
                        ha="right", va="bottom", fontsize=6.4, color="#222222")
    else:
        lbl = clean_label(n["label"])
        grp = clade_group(n)
        tcol = "#222222"
        if grp == "DKK":
            ax.plot(0, n["y"], "o", color=FILL_DKK, mec="#b35806", ms=5.0, mew=0.6, zorder=4)
        elif grp == "DKB":
            ax.plot(0, n["y"], "s", color=FILL_DKB, mec="#2166ac", ms=4.8, mew=0.6, zorder=4)
        ax.text(-4.5, n["y"], lbl, ha="left", va="center", fontsize=7.2, color=tcol,
                style="italic" if grp == "REF" else "normal")

draw(root)

ax.set_xlim(455, -135)
ax.set_ylim(-0.9, y_counter[0] + 0.8)
ax.set_xticks([400, 350, 300, 250, 200, 150, 100, 50, 0])
ax.set_yticks([])
ax.set_xlabel("Time before present (Mya)", fontsize=9.5, labelpad=6)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
ax.grid(axis="x", linestyle=":", linewidth=0.6, color="#bbbbbb", zorder=0)

handles = [
    mpatches.Patch(facecolor=FILL_DKK, edgecolor="#b35806", label="Kuku Lake (DKK, n = 8)"),
    mpatches.Patch(facecolor=FILL_DKB, edgecolor="#2166ac", label="Kakaban Lake (DKB, n = 7)"),
    mpatches.Patch(facecolor="#6b8ba4", alpha=0.5, label="95% HPD interval"),
]
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, -0.09),
          ncol=3, frameon=False, fontsize=8.0)

ax.set_title("B", loc="left", fontsize=12, fontweight="bold", pad=12)
plt.tight_layout()
plt.savefig(OUT_PDF, bbox_inches="tight")
plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
print(f"Saved {OUT_PDF} and {OUT_PNG}")
