"""
Convergent Evidence Heatmap
============================
Produces a publication-quality Gene x Evidence-Layer heatmap for all genes
that have structural annotations (the 14 pharmacogenomically curated genes).

Rows   : genes, sorted by Convergence_Score (desc) then final_score_new (desc)
Columns: the four evidence layers + convergence score
  1. Genetic Score (genetic_score_norm)
  2. Environmental Score (env_score)
  3. Structural Score (structural_score)
  4. Final Composite Score (final_score_new)
  5. Convergence Score (0-3, integer annotation column)

Thresholds shown as dashed lines on a colour-bar legend panel.

Output:
  figures/convergent_heatmap_final.png
"""

import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import Normalize, LinearSegmentedColormap

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


# ---------------------------------------------------------------
# Lightweight CSV helpers (no pandas — avoids ctypes/libffi DLL issues)
# ---------------------------------------------------------------
def read_csv_dict(path):
    """Return list-of-dicts from a CSV file."""
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def safe_float(val, default=0.0):
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


# ---------------------------------------------------------------
# Load data
# ---------------------------------------------------------------
struct_path = "results/structural_interpretation.csv"
if not os.path.exists(struct_path):
    raise FileNotFoundError(f"[ERROR] {struct_path} not found. Run build_structural_scores.py first.")

# 1. Structural scores  {Gene -> structural_score}
struct_rows = read_csv_dict(struct_path)
struct_map  = {r["Gene"]: safe_float(r.get("structural_score")) for r in struct_rows}
genes_all   = list(struct_map.keys())
print(f"[INFO] {len(genes_all)} genes with structural annotations")

# 2. Environmental scores  {Gene -> env_score}
env_path = "results/gene_env_scores.csv"
env_map  = {}
if os.path.exists(env_path):
    for r in read_csv_dict(env_path):
        gene = r.get("gene") or r.get("Gene", "")
        env_map[gene] = safe_float(r.get("env_score"))

# 3. Genetic + final scores  {Gene -> (genetic_score_norm, final_score_new)}
conv_path  = "results/convergent_evidence_table.csv"
gen_map    = {}
final_map  = {}
if os.path.exists(conv_path):
    seen = set()
    for r in read_csv_dict(conv_path):
        gene = r.get("Gene", "")
        if gene and gene not in seen:
            seen.add(gene)
            gen_map[gene]   = safe_float(r.get("genetic_score_norm"))
            final_map[gene] = safe_float(r.get("final_score_new"))

# 4. Build merged records
GENETIC_THRESH    = 0.10
ENV_THRESH        = 0.20
STRUCTURAL_THRESH = 0.50
_conv_labels = {3: "HIGH", 2: "MEDIUM", 1: "LOW", 0: "NONE"}

records = []
for gene in genes_all:
    g = gen_map.get(gene, 0.0)
    e = env_map.get(gene, 0.0)
    s = struct_map.get(gene, 0.0)
    f = final_map.get(gene, 0.0)
    cs = int(g > GENETIC_THRESH) + int(e > ENV_THRESH) + int(s > STRUCTURAL_THRESH)
    records.append({
        "Gene":                gene,
        "genetic_score_norm":  g,
        "env_score":           e,
        "structural_score":    s,
        "final_score_new":     f,
        "Convergence_Score":   cs,
        "Convergence_Level":   _conv_labels[cs],
    })

# Sort: Convergence_Score desc, then final_score_new desc
records.sort(key=lambda x: (-x["Convergence_Score"], -x["final_score_new"]))
print(f"[INFO] Plotting {len(records)} genes for heatmap")

# ---------------------------------------------------------------
# Build the heatmap matrix  (genes x score columns)
# ---------------------------------------------------------------
col_labels = ["Genetic Score\n(genetic_score_norm)",
              "Environmental\nScore",
              "Structural\nScore",
              "Composite\nFinal Score"]
score_keys = ["genetic_score_norm", "env_score", "structural_score", "final_score_new"]

matrix = np.array([[r[k] for k in score_keys] for r in records], dtype=float)
genes  = [r["Gene"] for r in records]

# Convergence labels for right-side annotation
conv_scores = [r["Convergence_Score"] for r in records]
conv_labels = [r["Convergence_Level"] for r in records]

n_genes, n_cols = matrix.shape

# ---------------------------------------------------------------
# Brand colour palette
#   Blue      #0070C0  — Genetic
#   Cyan      #18837E  — Environmental
#   Purple    #9E2896  — Structural
#   Dark Blue #002060  — Composite / Final
# ---------------------------------------------------------------
def _make_cmap(hex_dark, name):
    """White → brand colour linear colormap."""
    return LinearSegmentedColormap.from_list(
        name, ["#FFFFFF", hex_dark], N=256
    )

CMAP_LIST = [
    _make_cmap("#0070C0", "brand_blue"),    # Genetic
    _make_cmap("#18837E", "brand_cyan"),    # Environmental
    _make_cmap("#9E2896", "brand_purple"),  # Structural
    _make_cmap("#002060", "brand_darkblue"),# Final composite
]

CONV_COLOURS = {
    "HIGH":   "#002060",   # dark blue  — strongest signal
    "MEDIUM": "#0070C0",   # blue
    "LOW":    "#18837E",   # cyan
    "NONE":   "#C8DCF0",   # pale blue
}

# ---------------------------------------------------------------
# Figure layout
#   Main heatmap  | Convergence annotation strip | Colour-bar column
# ---------------------------------------------------------------
fig_h = max(6, n_genes * 0.55 + 2.0)
fig_w = 13

plt.rcParams["figure.facecolor"] = "#F2F2F2"
fig = plt.figure(figsize=(fig_w, fig_h), facecolor="#F2F2F2")
gs  = fig.add_gridspec(
    1, 3,
    width_ratios=[n_cols * 1.5, 0.6, 0.4],
    wspace=0.04,
    left=0.18, right=0.96, top=0.88, bottom=0.12
)

ax_heat  = fig.add_subplot(gs[0])
ax_conv  = fig.add_subplot(gs[1])
ax_cbar  = fig.add_subplot(gs[2])

# ---------------------------------------------------------------
# Draw heatmap cells (each column with its own normalisation)
# ---------------------------------------------------------------
cell_w = 1.0
cell_h = 1.0

ax_heat.set_xlim(0, n_cols)
ax_heat.set_ylim(0, n_genes)
ax_heat.set_aspect("auto")

for col_idx, (cmap, col_lbl) in enumerate(zip(CMAP_LIST, col_labels)):
    col_vals = matrix[:, col_idx]
    vmin, vmax = 0.0, max(col_vals.max(), 0.01)
    norm = Normalize(vmin=vmin, vmax=vmax)
    for row_idx in range(n_genes):
        val   = col_vals[row_idx]
        color = cmap(norm(val))
        rect  = mpatches.FancyBboxPatch(
            (col_idx * cell_w + 0.03, row_idx * cell_h + 0.03),
            cell_w - 0.06, cell_h - 0.06,
            boxstyle="round,pad=0.02",
            linewidth=0.4,
            edgecolor="white",
            facecolor=color
        )
        ax_heat.add_patch(rect)
        # Numeric annotation inside cell
        txt_color = "white" if norm(val) > 0.55 else "#333333"
        ax_heat.text(
            col_idx * cell_w + cell_w / 2,
            row_idx * cell_h + cell_h / 2,
            f"{val:.3f}",
            ha="center", va="center",
            fontsize=7.2, color=txt_color, fontweight="bold"
        )

# x-axis labels (column headers) at top
ax_heat.set_xticks([i + 0.5 for i in range(n_cols)])
ax_heat.set_xticklabels(col_labels, fontsize=8.5, fontweight="bold", ha="center")
ax_heat.xaxis.set_label_position("top")
ax_heat.xaxis.tick_top()

# y-axis labels (gene names)
ax_heat.set_yticks([i + 0.5 for i in range(n_genes)])
ax_heat.set_yticklabels(genes, fontsize=9, fontstyle="italic")
ax_heat.tick_params(axis="both", length=0)
ax_heat.spines[["top","bottom","left","right"]].set_visible(False)

# ---------------------------------------------------------------
# Convergence annotation strip
# ---------------------------------------------------------------
ax_conv.set_xlim(0, 1)
ax_conv.set_ylim(0, n_genes)
ax_conv.set_aspect("auto")

for row_idx in range(n_genes):
    clabel = str(conv_labels[row_idx]) if row_idx < len(conv_labels) else "NONE"
    cscore = conv_scores[row_idx] if row_idx < len(conv_scores) else 0
    colour = CONV_COLOURS.get(clabel, "#aec7e8")
    rect = mpatches.FancyBboxPatch(
        (0.05, row_idx * cell_h + 0.08), 0.90, cell_h - 0.16,
        boxstyle="round,pad=0.02",
        linewidth=0, facecolor=colour, alpha=0.85
    )
    ax_conv.add_patch(rect)
    ax_conv.text(0.5, row_idx + 0.5, str(cscore),
                 ha="center", va="center", fontsize=9, fontweight="bold",
                 color="white" if cscore >= 2 else "#333333")

ax_conv.set_xticks([0.5])
ax_conv.set_xticklabels(["Conv.\nScore"], fontsize=8.5, fontweight="bold")
ax_conv.xaxis.set_label_position("top")
ax_conv.xaxis.tick_top()
ax_conv.set_yticks([])
ax_conv.tick_params(axis="both", length=0)
ax_conv.spines[["top","bottom","left","right"]].set_visible(False)

# ---------------------------------------------------------------
# Legend / colour-bar panel (right side)
# ---------------------------------------------------------------
ax_cbar.axis("off")

legend_elements = [
    mpatches.Patch(facecolor=CONV_COLOURS["HIGH"],   label="HIGH (3/3)"),
    mpatches.Patch(facecolor=CONV_COLOURS["MEDIUM"], label="MEDIUM (2/3)"),
    mpatches.Patch(facecolor=CONV_COLOURS["LOW"],    label="LOW (1/3)"),
    mpatches.Patch(facecolor=CONV_COLOURS["NONE"],   label="NONE (0/3)"),
]
ax_cbar.legend(
    handles=legend_elements,
    title="Convergence\nLevel",
    title_fontsize=7.5,
    fontsize=7,
    loc="upper left",
    frameon=True,
    framealpha=0.7,
    edgecolor="#cccccc",
    bbox_to_anchor=(-0.1, 1.0)
)

# Threshold note
ax_cbar.text(0.0, 0.35,
    "Thresholds:\n"
    "  Genetic > 0.10\n"
    "  Env     > 0.20\n"
    "  Struct  > 0.50",
    transform=ax_cbar.transAxes,
    fontsize=6.5, va="top", color="#444444",
    fontfamily="monospace"
)

# ---------------------------------------------------------------
# Title
# ---------------------------------------------------------------
fig.suptitle(
    "Three-Layer Convergent Evidence — Indian Pharmacogenomics Biomarkers",
    fontsize=12, fontweight="bold", y=0.97, color="#002060"
)
fig.text(0.5, 0.005,
    "Rows: pharmacogenes with structural annotations  |  "
    "Score columns normalised independently  |  "
    "Convergence score = sum of 3 binary threshold tests",
    ha="center", fontsize=7, color="#444444", style="italic"
)

# ---------------------------------------------------------------
# Save
# ---------------------------------------------------------------
os.makedirs("figures", exist_ok=True)
out_path = "figures/convergent_heatmap_final.png"
fig.savefig(out_path, dpi=200, bbox_inches="tight", facecolor="#F2F2F2")
plt.close(fig)

print("\n" + "=" * 70)
print("[OK] Convergent evidence heatmap saved!")
print(f"[OUTPUT] {out_path}  ({n_genes} genes x {n_cols} score layers)")

# SVG for editability
out_svg = out_path.replace(".png", ".svg")
fig.savefig(out_svg, format="svg", bbox_inches="tight", facecolor="#F2F2F2")
print(f"[OUTPUT] {out_svg}  (editable SVG)")
conv_dist = {}
for lbl in conv_labels:
    conv_dist[str(lbl)] = conv_dist.get(str(lbl), 0) + 1
for lbl, count in sorted(conv_dist.items(), key=lambda x: -x[1]):
    print(f"         {lbl:<10}: {count} genes")
print("=" * 70)
