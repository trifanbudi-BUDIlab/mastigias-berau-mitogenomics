#!/usr/bin/env bash
set -euo pipefail

BASE="/data/users/fscitfbu/jellyfish_mitogenome"
PY_SCRIPT="${BASE}/scripts/plot_figure1_clean.py"
OUT_PREFIX="${BASE}/manuscript_figures_final/Figure_1_Berau_Sampling_Map"

if [[ $# -ge 1 ]]; then
    JSON_PATH="$1"
else
    JSON_PATH="$(find /data/users/fscitfbu "${HOME}" -type f -name "gadm41_IDN_4.json" 2>/dev/null | head -n 1 || true)"
fi

if [[ -z "${JSON_PATH}" || ! -f "${JSON_PATH}" ]]; then
    JSON_PATH="$(grep -oE '/[^"'"'"' ]*gadm41_IDN_[0-9]+\.json' "${BASE}/scripts/plot_sampling_map_gadm.py" 2>/dev/null | head -n 1 || true)"
fi

if [[ -z "${JSON_PATH}" || ! -f "${JSON_PATH}" ]]; then
    echo "ERROR: Could not find gadm41_IDN_4.json automatically."
    echo "Run: bash $0 /full/path/to/gadm41_IDN_4.json"
    exit 1
fi
echo "Using GeoJSON: ${JSON_PATH}"

cat << 'PYEOF' > "${PY_SCRIPT}"
#!/usr/bin/env python3
import json
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

GEOJSON_PATH = sys.argv[1]
OUT_PREFIX = sys.argv[2]

# Colors aligned with Figs. 3, 4, and S4
DKK_COLOR = "#fdbb84"  # Pastel orange (Kuku Lake)
DKB_COLOR = "#9ecae1"  # Pastel blue   (Kakaban Lake)

SITES = [
    {
        "legend": "Kuku Lake (Maratua Island) [DKK]",
        "lat": 2.228272,   # 02°13'41.78" N
        "lon": 118.580867, # 118°34'51.12" E
        "color": DKK_COLOR,
    },
    {
        "legend": "Kakaban Lake (Kakaban Island) [DKB]",
        "lat": 2.149444,   # 02°08'58.0" N
        "lon": 118.521333, # 118°31'16.8" E
        "color": DKB_COLOR,
    },
]

LAND_FILL = "#eee7d8"
LAND_EDGE = "#3f3f3f"
WATER_A = "#edf6fc"
WATER_B = "#dff0fb"

EXTENT_A = (105.5, 128.0, -7.5, 6.5)
EXTENT_B = (118.10, 118.80, 1.95, 2.46)


def extract_patches(data, lon_min, lon_max, lat_min, lat_max, stride=1):
    patches = []
    for feat in data.get("features", []):
        geom = feat.get("geometry") or {}
        gtype = geom.get("type")
        coords = geom.get("coordinates") or []
        polys = [coords] if gtype == "Polygon" else (coords if gtype == "MultiPolygon" else [])
        for poly in polys:
            if not poly:
                continue
            ext = np.asarray(poly[0], dtype=float)
            if ext.ndim != 2 or ext.shape[0] < 3:
                continue
            if (ext[:, 0].max() < lon_min or ext[:, 0].min() > lon_max or
                    ext[:, 1].max() < lat_min or ext[:, 1].min() > lat_max):
                continue
            pts = ext[::stride] if (stride > 1 and ext.shape[0] > stride * 4) else ext
            patches.append(mpatches.Polygon(pts, closed=True))
    return patches


def draw_clean_land(ax, patches, coast_lw=1.1, seal_lw=0.8, zorder_base=2):
    # Pass 1: crisp outer coastline silhouette
    ax.add_collection(PatchCollection(
        patches, facecolor=LAND_EDGE, edgecolor=LAND_EDGE,
        linewidths=coast_lw, zorder=zorder_base
    ))
    # Pass 2: solid fill with wider matching edge seals all Level-4 gaps
    ax.add_collection(PatchCollection(
        patches, facecolor=LAND_FILL, edgecolor=LAND_FILL,
        linewidths=seal_lw, zorder=zorder_base + 0.1
    ))


with open(GEOJSON_PATH, "r", encoding="utf-8") as fh:
    gadm = json.load(fh)

patches_a = extract_patches(gadm, EXTENT_A[0] - 1, EXTENT_A[1] + 1, EXTENT_A[2] - 1, EXTENT_A[3] + 1, stride=3)
patches_b = extract_patches(gadm, EXTENT_B[0] - 0.1, EXTENT_B[1] + 0.1, EXTENT_B[2] - 0.1, EXTENT_B[3] + 0.1, stride=1)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9.5,
    "axes.linewidth": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, (axA, axB) = plt.subplots(
    1, 2, figsize=(11.4, 4.7),
    gridspec_kw={"width_ratios": [1.05, 0.95], "wspace": 0.19}
)
fig.patch.set_facecolor("white")

# Panel A: Regional locator (no title, clean A label)
axA.set_facecolor(WATER_A)
axA.grid(True, linestyle="--", linewidth=0.45, color="#b7cad8", alpha=0.8, zorder=1)
draw_clean_land(axA, patches_a, coast_lw=1.1, seal_lw=0.85, zorder_base=2)

axA.set_xlim(EXTENT_A[0], EXTENT_A[1])
axA.set_ylim(EXTENT_A[2], EXTENT_A[3])
axA.set_aspect("equal", adjustable="box")

# Black inset rectangle
rect = mpatches.Rectangle(
    (EXTENT_B[0] - 0.35, EXTENT_B[2] - 0.35),
    (EXTENT_B[1] - EXTENT_B[0]) + 0.70,
    (EXTENT_B[3] - EXTENT_B[2]) + 0.70,
    linewidth=1.6, edgecolor="black", facecolor="none", zorder=5
)
axA.add_patch(rect)

# Black "Berau Archipelago" label cleanly above the box and away from Celebes Sea
axA.text(
    118.45, 3.12, "Berau Archipelago",
    color="black", fontsize=8.8, fontweight="bold", ha="center", va="bottom",
    bbox=dict(boxstyle="round,pad=0.15", facecolor=WATER_A, edgecolor="none", alpha=0.85),
    zorder=6
)
axA.text(114.2, 0.2, "Borneo\n(Kalimantan)", fontsize=9.0, color="#333333",
         ha="center", va="center", zorder=4)
axA.text(120.7, -1.5, "Sulawesi", fontsize=9.0, color="#333333",
         ha="center", va="center", zorder=4)
axA.text(123.6, 4.45, "Celebes Sea", fontsize=8.5, style="italic",
         color="#2b5f8c", ha="center", va="center", zorder=4)
axA.text(118.1, -2.5, "Makassar\nStrait", fontsize=8.2, style="italic",
         color="#2b5f8c", ha="center", va="center", zorder=4)

axA.set_xticks(np.arange(107, 128, 3))
axA.set_yticks(np.arange(-6, 7, 2))
axA.xaxis.set_major_formatter(lambda x, pos: f"{int(x)}°E")
axA.yaxis.set_major_formatter(
    lambda y, pos: "0°" if y == 0 else (f"{int(abs(y))}°N" if y > 0 else f"{int(abs(y))}°S")
)
axA.text(0.0, 1.03, "A", transform=axA.transAxes,
         fontsize=12.5, fontweight="bold", va="bottom", ha="left")

# Panel B: Berau Archipelago sampling sites (no title, no callout boxes)
axB.set_facecolor(WATER_B)
axB.grid(True, linestyle="--", linewidth=0.45, color="#b7cad8", alpha=0.8, zorder=1)
draw_clean_land(axB, patches_b, coast_lw=1.3, seal_lw=0.45, zorder_base=2)

axB.set_xlim(EXTENT_B[0], EXTENT_B[1])
axB.set_ylim(EXTENT_B[2], EXTENT_B[3])
axB.set_aspect("equal", adjustable="box")

for s in SITES:
    axB.scatter(
        [s["lon"]], [s["lat"]],
        s=130, facecolor=s["color"], edgecolor="#1a1a1a",
        linewidth=1.3, zorder=6
    )

axB.text(118.235, 2.285, "Derawan I.", fontsize=8.2, style="italic",
         color="#455a64", ha="left", va="center", zorder=5)
axB.text(118.405, 2.095, "Sangalaki I.", fontsize=8.2, style="italic",
         color="#455a64", ha="center", va="top", zorder=5)
axB.text(118.615, 2.255, "Maratua I.", fontsize=8.2, style="italic",
         color="#455a64", ha="left", va="center", zorder=5)
axB.text(118.545, 2.132, "Kakaban I.", fontsize=8.2, style="italic",
         color="#455a64", ha="left", va="top", zorder=5)

# Unobstructed North arrow
axB.annotate(
    "", xy=(118.745, 2.415), xytext=(118.745, 2.355),
    arrowprops=dict(arrowstyle="-|>", color="black", lw=1.8, mutation_scale=14),
    zorder=6
)
axB.text(118.745, 2.340, "N", fontsize=9.8, fontweight="bold", ha="center", va="top", zorder=6)

# 10 km scale bar
bar_lon0, bar_lat = 118.14, 1.99
bar_len = 10.0 / (111.320 * np.cos(np.radians(2.0)))
axB.plot([bar_lon0, bar_lon0 + bar_len], [bar_lat, bar_lat], color="black", lw=2.2, zorder=6)
axB.plot([bar_lon0, bar_lon0], [bar_lat - 0.007, bar_lat + 0.007], color="black", lw=1.8, zorder=6)
axB.plot([bar_lon0 + bar_len, bar_lon0 + bar_len], [bar_lat - 0.007, bar_lat + 0.007],
         color="black", lw=1.8, zorder=6)
axB.text(bar_lon0 + bar_len / 2.0, bar_lat + 0.012, "10 km",
         fontsize=8.8, fontweight="bold", ha="center", va="bottom", zorder=6)

axB.set_xticks(np.arange(118.10, 118.81, 0.10))
axB.set_yticks(np.arange(2.00, 2.41, 0.10))
axB.xaxis.set_major_formatter(FormatStrFormatter("%.2f°E"))
axB.yaxis.set_major_formatter(FormatStrFormatter("%.2f°N"))
axB.text(0.0, 1.03, "B", transform=axB.transAxes,
         fontsize=12.5, fontweight="bold", va="bottom", ha="left")

# Shared legend centered completely outside both map frames
legend_handles = [
    Line2D([0], [0], marker="o", color="none", label=s["legend"],
           markerfacecolor=s["color"], markeredgecolor="#1a1a1a",
           markeredgewidth=1.2, markersize=9.5)
    for s in SITES
]
fig.legend(
    handles=legend_handles, loc="lower center", ncol=2, frameon=False,
    fontsize=9.4, handletextpad=0.6, columnspacing=2.6, bbox_to_anchor=(0.5, 0.015)
)

fig.subplots_adjust(left=0.055, right=0.985, top=0.91, bottom=0.145)
fig.savefig(f"{OUT_PREFIX}.pdf", bbox_inches="tight", dpi=600)
fig.savefig(f"{OUT_PREFIX}.png", bbox_inches="tight", dpi=600)
plt.close(fig)
print(f"Saved: {OUT_PREFIX}.pdf and {OUT_PREFIX}.png")
PYEOF

python3 "${PY_SCRIPT}" "${JSON_PATH}" "${OUT_PREFIX}"
