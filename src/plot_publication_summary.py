# -*- coding: utf-8 -*-
"""
Publication Summary Figures
============================
Generates two figures from the final 45-gene biomarker list:

  1. figures/risk_tier_distribution.png
     Bar chart showing gene counts per risk tier with score ranges.

  2. figures/top15_genes_scores.png
     Stacked bar chart of Env / Structural / functional contribution
     for the top 15 genes by composite score.

Run from project root:
    py -3.12 src/plot_publication_summary.py
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

os.makedirs("figures", exist_ok=True)

pub = pd.read_csv("results/top_biomarkers_publication.csv")

# Normalise Risk_Tier to four canonical labels for plotting
def _normalise_tier(t):
    t = str(t)
    if "PRIORITY VALIDATION" in t:
        return "PRIORITY VALIDATION"
    if "HIGH RISK" in t and "MODERATE" not in t:
        return "HIGH RISK"
    elif "MODERATE" in t:
        return "MODERATE RISK"
    else:
        return "LOW RISK"

pub["Risk_Tier_Plot"] = pub["Risk_Tier"].apply(_normalise_tier)

# ────────────────────────────────────────────────────────────────────────────────
# Figure 1: Risk-Tier Distribution
# ────────────────────────────────────────────────────────────────────────────────
print("[1] Risk-tier distribution figure")

tier_order  = ["HIGH RISK", "PRIORITY VALIDATION", "MODERATE RISK", "LOW RISK"]
tier_colors = ["#c0392b", "#7B2FBE", "#e67e22", "#27ae60"]
tier_counts = [len(pub[pub["Risk_Tier_Plot"] == t]) for t in tier_order]
tier_means  = [pub[pub["Risk_Tier_Plot"] == t]["Composite_Score"].mean() for t in tier_order]
tier_maxes  = [pub[pub["Risk_Tier_Plot"] == t]["Composite_Score"].max() for t in tier_order]
tier_mins   = [pub[pub["Risk_Tier_Plot"] == t]["Composite_Score"].min() for t in tier_order]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 6),
                                gridspec_kw={"width_ratios": [1.6, 1]})

# Left panel: bar chart of gene counts
bars = ax1.bar(tier_order, tier_counts, color=tier_colors, width=0.55,
               edgecolor="white", linewidth=1.5, zorder=3)
ax1.set_ylim(0, max(tier_counts) * 1.3)
ax1.grid(axis="y", linestyle="--", alpha=0.4, zorder=0)
ax1.set_ylabel("Number of biomarker genes", fontsize=12)
ax1.set_title("Indian PGx Biomarker Distribution by Risk Tier\n(n = 45 genes | Stage 1: Computational Discovery)", fontsize=12, fontweight="bold")
ax1.tick_params(axis="x", labelsize=11)
# Count labels on bars
for bar, cnt in zip(bars, tier_counts):
    ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.3,
             str(cnt), ha="center", va="bottom", fontsize=14, fontweight="bold")

# Right panel: composite score range per tier (min–mean–max)
# Guard against empty tiers (e.g. HIGH RISK = 0 genes)
y = np.arange(len(tier_order))
ranges  = [max(0, hi - lo) if not (np.isnan(hi) or np.isnan(lo)) else 0
           for hi, lo in zip(tier_maxes, tier_mins)]
safe_lo = [lo if not np.isnan(lo) else 0 for lo in tier_mins]
safe_me = [me if not np.isnan(me) else 0 for me in tier_means]
ax2.barh(y, ranges, left=safe_lo, height=0.5, color=tier_colors, alpha=0.55, edgecolor="white")
ax2.scatter(safe_me, y, color=tier_colors, s=160, zorder=5,
            edgecolors="white", linewidths=1.5, label="Mean score")
for i, (lo, hi, me, cnt) in enumerate(zip(safe_lo, tier_maxes, safe_me, tier_counts)):
    if cnt == 0:
        ax2.text(0.5, i, "none", ha="center", va="center", fontsize=9, color="#aaa", style="italic")
        continue
    ax2.text(me + 0.01, i + 0.22, f"μ={me:.2f}", fontsize=9, color=tier_colors[i], fontweight="bold")
    ax2.text(lo - 0.005, i, f"{lo:.2f}", ha="right", fontsize=8, color="#555")
    if not np.isnan(hi):
        ax2.text(hi + 0.005, i, f"{hi:.2f}", ha="left", fontsize=8, color="#555")

ax2.set_yticks(y)
ax2.set_yticklabels(["HIGH", "PRIORITY\nVALIDATION", "MODERATE", "LOW"], fontsize=10)
ax2.set_xlabel("Composite Score", fontsize=11)
ax2.set_title("Score Range per Tier", fontsize=12, fontweight="bold")
ax2.set_xlim(0.2, 0.85)
ax2.grid(axis="x", linestyle="--", alpha=0.4)

plt.tight_layout(pad=2)
fig.savefig("figures/risk_tier_distribution.png", dpi=200, bbox_inches="tight")
plt.close()
print("  Saved: figures/risk_tier_distribution.png")


# ─────────────────────────────────────────────────────────────────────────────
# Figure 2: Top-15 gene score breakdown (stacked / grouped bars)
# ─────────────────────────────────────────────────────────────────────────────
print("[2] Top-15 gene score breakdown figure")

top15 = pub.nlargest(15, "Composite_Score").reset_index(drop=True)

# Reconstruct individual score components from composite formula
# composite = 0.40*genetic + 0.25*env + 0.20*structural + 0.15*functional
# We have env_score and structural_score directly.
# genetic ≈ composite contribution; functional we back-calculate as residual.
# For visualisation, show the raw sub-scores (already in 0–1) side-by-side.

genes = top15["Gene"].tolist()
env_s  = top15["Env_Score"].tolist()
str_s  = top15["Structural_Score"].tolist()
comp_s = top15["Composite_Score"].tolist()

# Fold change → genetic score (same normalisation used in publication_analysis.py)
def fc_to_genetic(fc):
    try:
        fc = float(fc)
    except (ValueError, TypeError):
        fc = 1.0
    return np.log10(min(fc, 100) + 1) / np.log10(101)

if "Fold_Change_Indian" in top15.columns:
    gen_s = [fc_to_genetic(v) for v in top15["Fold_Change_Indian"]]
else:
    # Approximate: genetic = (composite - 0.25*env - 0.20*str) / 0.55 (assuming func~0)
    gen_s = [max(0, (c - 0.25 * e - 0.20 * s) / 0.55)
             for c, e, s in zip(comp_s, env_s, str_s)]

x = np.arange(len(genes))
width = 0.22

tier_color_map = {"HIGH RISK": "#c0392b", "PRIORITY VALIDATION": "#7B2FBE", "MODERATE RISK": "#e67e22", "LOW RISK": "#27ae60"}
bar_edge_colors = [tier_color_map.get(_normalise_tier(t), "#888") for t in top15["Risk_Tier"]]

fig, ax = plt.subplots(figsize=(15, 7))

b1 = ax.bar(x - width, gen_s,  width, label="Genetic enrichment",    color="#2980b9", alpha=0.85, edgecolor="white")
b2 = ax.bar(x,          env_s,  width, label="Environmental exposure", color="#e67e22", alpha=0.85, edgecolor="white")
b3 = ax.bar(x + width,  str_s,  width, label="Structural impact",      color="#8e44ad", alpha=0.85, edgecolor="white")

# Composite score as a line
ax.plot(x, comp_s, "D--", color="#c0392b", linewidth=2, markersize=7,
        label="Composite score", zorder=5)

# Risk tier coloured x-axis tick text
ax.set_xticks(x)
ax.set_xticklabels(genes, rotation=40, ha="right", fontsize=10.5, fontstyle="italic")
for tick, color in zip(ax.get_xticklabels(), bar_edge_colors):
    tick.set_color(color)

ax.set_ylim(0, 1.15)
ax.set_ylabel("Score (0–1)", fontsize=12)
ax.set_title("Top 15 Indian PGx Biomarkers — Multi-Layer Evidence Breakdown\n"
             "(X-axis coloured by risk tier: purple=PRIORITY VALIDATION, red=HIGH, orange=MODERATE, green=LOW)",
             fontsize=12, fontweight="bold")
ax.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
ax.legend(loc="upper right", fontsize=10, framealpha=0.92)

plt.tight_layout()
fig.savefig("figures/top15_genes_scores.png", dpi=200, bbox_inches="tight")
plt.close()
print("  Saved: figures/top15_genes_scores.png")

print("\n[DONE] All publication summary figures saved to figures/")
