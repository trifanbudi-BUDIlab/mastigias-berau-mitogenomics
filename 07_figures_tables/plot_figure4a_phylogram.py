import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

TREE_FILE = "/data/users/fscitfbu/jellyfish_mitogenome/recalculated_n15/Discomedusae_30taxa_n15_ml.treefile"
OUT_PDF = "Figure_4A_ML_30taxa_n15_phylogram.pdf"
OUT_PNG = "Figure_4A_ML_30taxa_n15_phylogram.png"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 8.5,
})

with open(TREE_FILE) as f:
    raw = f.read().strip()

m = re.search(r"(\(.*\));", raw, re.S)
if not m:
    raise SystemExit("No Newick tree found in " + TREE_FILE)
newick = m.group(1).strip()

class Node:
    _id = 0
    def __init__(self, label="", support="", length=0.0):
        self.id = Node._id
        Node._id += 1
        self.label = label
        self.support = support
        self.length = length
        self.children = []

def parse_newick(s):
    pos = [0]
    def _p():
        n = Node()
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                n.children.append(_p())
                if s[pos[0]] == ",":
                    pos[0] += 1
                elif s[pos[0]] == ")":
                    pos[0] += 1
                    break
            start = pos[0]
            while pos[0] < len(s) and s[pos[0]] not in ",():;":
                pos[0] += 1
            n.support = s[start:pos[0]].strip()
        else:
            start = pos[0]
            while pos[0] < len(s) and s[pos[0]] not in ",():;":
                pos[0] += 1
            n.label = s[start:pos[0]].strip().strip("'\"")
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += 1
            start = pos[0]
            while pos[0] < len(s) and s[pos[0]] not in ",():;":
                pos[0] += 1
            try:
                n.length = float(s[start:pos[0]].strip())
            except ValueError:
                n.length = 0.0
        return n
    return _p()

orig_root = parse_newick(newick)

adj = {}
all_nodes = {}
def collect(n):
    all_nodes[n.id] = n
    adj.setdefault(n.id, [])
    for ch in n.children:
        adj.setdefault(ch.id, [])
        adj[n.id].append((ch.id, ch.length, ch.support))
        adj[ch.id].append((n.id, ch.length, ch.support))
        collect(ch)

collect(orig_root)

SEMAE = {"Aurelia", "Chrysaora", "Pelagia"}
def is_semae(lbl):
    return any(k.lower() in lbl.lower() for k in SEMAE)

all_leaves = {nid for nid, n in all_nodes.items() if n.label != ""}
semae_leaves = {nid for nid in all_leaves if is_semae(all_nodes[nid].label)}

def leaves_on_side(start, blocked):
    seen, stack, out = set(), [start], set()
    while stack:
        u = stack.pop()
        if u in seen or u == blocked:
            continue
        seen.add(u)
        if all_nodes[u].label != "":
            out.add(u)
        for v, _, _ in adj[u]:
            if v not in seen and v != blocked:
                stack.append(v)
    return out

target_edge = None
for u in adj:
    for v, elen, esup in adj[u]:
        if u < v:
            side = leaves_on_side(u, v)
            if side == semae_leaves or (all_leaves - side) == semae_leaves:
                target_edge = (u, v, elen, esup)
                break
    if target_edge:
        break

u0, v0, elen0, esup0 = target_edge
root = Node(label="", support="", length=0.0)
def build_rooted(curr_id, parent_id, edge_len, edge_sup):
    orig = all_nodes[curr_id]
    n = Node(label=orig.label, support=edge_sup if orig.label == "" else "", length=edge_len)
    for nxt_id, nl, ns in adj[curr_id]:
        if nxt_id != parent_id:
            n.children.append(build_rooted(nxt_id, curr_id, nl, ns))
    return n

root.children = [build_rooted(u0, v0, elen0 / 2.0, esup0), build_rooted(v0, u0, elen0 / 2.0, esup0)]

def collapse_deg2(n):
    n.children = [collapse_deg2(ch) for ch in n.children]
    if n is not root and n.label == "" and len(n.children) == 1:
        ch = n.children[0]
        ch.length += n.length
        return ch
    return n

root = collapse_deg2(root)

# Remove duplicate root-edge support label from Semaeostomeae side
def get_leaves(n):
    if not n.children:
        n.leaves = {n.label}
    else:
        n.leaves = set()
        for ch in n.children:
            n.leaves |= get_leaves(ch)
    return n.leaves

get_leaves(root)
for ch in root.children:
    if all(is_semae(l) for l in ch.leaves):
        ch.support = ""

def is_dkk(l): return bool(re.fullmatch(r"(DK|DKK)\d+", l))
def is_dkb(l): return bool(re.fullmatch(r"(KB|DKB)\d+", l))

def sort_key(c):
    if any("pelagia" in l.lower() or "chrysaora" in l.lower() for l in c.leaves) and all(is_semae(l) for l in c.leaves):
        return (-1, 0 if any("pelagia" in l.lower() for l in c.leaves) else 1)
    if all(is_semae(l) for l in c.leaves):
        return (0, 0 if any("aurita" in l.lower() for l in c.leaves) else 1)
    if all(is_dkk(l) for l in c.leaves):
        return (3, len(c.leaves))
    if all(is_dkb(l) for l in c.leaves):
        return (2, len(c.leaves))
    if any(is_dkk(l) or is_dkb(l) for l in c.leaves):
        return (2.5, len(c.leaves))
    return (1, len(c.leaves))

def sort_tree(n):
    for ch in n.children:
        sort_tree(ch)
    n.children.sort(key=sort_key)

sort_tree(root)

# True cumulative ML branch lengths
def assign_x(n, x=0.0):
    n.x = x
    for ch in n.children:
        assign_x(ch, x + max(ch.length, 0.0))

assign_x(root, 0.0)

yc = [0]
def assign_y(n):
    if not n.children:
        n.y = yc[0]
        yc[0] += 1
    else:
        for ch in n.children:
            assign_y(ch)
        n.y = sum(ch.y for ch in n.children) / len(n.children)

assign_y(root)
n_leaves = yc[0]

def max_x(n):
    return n.x if not n.children else max(max_x(ch) for ch in n.children)

xmax = max_x(root)

def clean_label(lbl):
    if re.fullmatch(r"DK\d+", lbl):
        return "DKK" + lbl[2:]
    if re.fullmatch(r"KB\d+", lbl):
        return "DKB" + lbl[2:]
    if "OZ025288" in lbl:
        return "M. albipunctata (OZ025288*)"
    parts = lbl.split("_")
    if len(parts) >= 3 and re.match(r"^[A-Z]{2}\d+", parts[-1]):
        acc = parts[-1]
        sp = " ".join(parts[:-1])
        sp = re.sub(r"^Mastigias ", "M. ", sp)
        return f"{sp} ({acc})"
    return lbl.replace("_", " ")

def clade_group(n):
    if all(is_dkk(x) for x in n.leaves):
        return "DKK"
    if all(is_dkb(x) for x in n.leaves):
        return "DKB"
    return "REF"

COLORS = {"DKK": "#d95f02", "DKB": "#2b8cbe", "REF": "#222222"}
FILL_DKK = "#fdbb84"
FILL_DKB = "#9ecae1"

fig, ax = plt.subplots(figsize=(10.5, 9.2), facecolor="white")
ax.set_facecolor("white")

def draw(n):
    col = COLORS[clade_group(n)]
    if n.children:
        ys = [ch.y for ch in n.children]
        ax.plot([n.x, n.x], [min(ys), max(ys)], color=col, lw=1.35, zorder=2)
        for ch in n.children:
            ccol = COLORS[clade_group(ch)]
            ax.plot([n.x, ch.x], [ch.y, ch.y], color=ccol, lw=1.35, zorder=2)
            draw(ch)
        if n.support and n is not root:
            # Show SH-aLRT/UFBoot cleanly without crowding identical-length Lake tips
            if clade_group(n) == "REF" or n.support.endswith("/100") or n.support.endswith("/99"):
                ax.text(n.x - xmax * 0.008, n.y + 0.16, n.support,
                        ha="right", va="bottom", fontsize=5.9, color="#222222",
                        bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.84))
    else:
        lbl = clean_label(n.label)
        grp = clade_group(n)
        if grp == "DKK":
            ax.plot(n.x, n.y, "o", color=FILL_DKK, mec="#b35806", ms=4.8, mew=0.65, zorder=4)
        elif grp == "DKB":
            ax.plot(n.x, n.y, "s", color=FILL_DKB, mec="#2166ac", ms=4.6, mew=0.65, zorder=4)
        ax.text(n.x + xmax * 0.015, n.y, lbl, ha="left", va="center", fontsize=7.9,
                color="#111111", style="italic" if grp == "REF" else "normal")

draw(root)

# Scale bar: 0.05 substitutions/site
sb_len = 0.05
sb_y = n_leaves + 0.25
ax.plot([0, sb_len], [sb_y, sb_y], color="#222222", lw=1.4)
ax.plot([0, 0], [sb_y - 0.14, sb_y + 0.14], color="#222222", lw=1.2)
ax.plot([sb_len, sb_len], [sb_y - 0.14, sb_y + 0.14], color="#222222", lw=1.2)
ax.text(sb_len / 2, sb_y + 0.22, "0.05 substitutions/site", ha="center", va="bottom",
        fontsize=8.0, color="#222222")

handles = [
    mpatches.Patch(facecolor=FILL_DKK, edgecolor="#b35806", label="Kuku Lake (DKK, n = 8)"),
    mpatches.Patch(facecolor=FILL_DKB, edgecolor="#2166ac", label="Kakaban Lake (DKB, n = 7)"),
]
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, -0.01),
          ncol=2, frameon=False, fontsize=8.5)

ax.set_xlim(-xmax * 0.08, xmax * 1.38)
ax.set_ylim(-0.8, n_leaves + 0.95)
ax.axis("off")
ax.set_title("A", loc="left", fontsize=12, fontweight="bold", pad=8)

plt.tight_layout()
plt.savefig(OUT_PDF, bbox_inches="tight", facecolor="white")
plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight", facecolor="white")
print(f"Saved {OUT_PDF} and {OUT_PNG}")
