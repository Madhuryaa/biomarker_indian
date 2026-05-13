# -*- coding: utf-8 -*-
"""
Figure 2: Exposure -> Gene -> Drug Network
==========================================
Static matplotlib network figure showing:
  Exposure nodes (left) -> Gene nodes (centre) -> Drug nodes (right)
Focus on top env-boosted PGx genes only.

Output: figures/env_gene_drug_network.png
"""

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 65)
print("[PLOT] Figure 2: Exposure -> Gene -> Drug Network")
print("=" * 65)

# ---------------------------------------------------------------
# Define the network from exposome + biomarker data (45-gene results)
# Focuses on HIGH RISK genes + key env-modulated PGx genes
# Updated to reflect current publication results
# ---------------------------------------------------------------
edges_exp_gene = [
    # HIGH RISK genes
    # NOTE: Gene corrected from SULT1A3 to MAPK3 (ANNOVAR annotates chr16:30128483 to MAPK3, not SULT1A3)
    ("Smoking",         "MAPK3"),
    ("Air Pollution",   "MAPK3"),
    ("Heavy Metals",    "SLC47A2"),
    ("Air Pollution",   "SLC47A2"),
    ("Air Pollution",   "MME"),
    ("Heavy Metals",    "MME"),
    ("Air Pollution",   "PDE4D"),
    ("Smoking",         "PDE4D"),
    ("Smoking",         "F12"),
    ("Air Pollution",   "F12"),
    ("Pesticides",      "ABCG2"),
    ("Air Pollution",   "ABCG2"),
    ("Diet/Phyto",      "ABCG2"),
    # Key MODERATE RISK env-linked genes
    ("Air Pollution",   "CYP1A2"),
    ("Smoking",         "CYP1A2"),
    ("Smoking",         "CYP2E1"),
    ("Alcohol",         "CYP2E1"),
    ("Heavy Metals",    "SLCO1B1"),
    ("Alcohol",         "SLCO1B1"),
    ("Smoking",         "ABCB1"),
    ("Heavy Metals",    "CYP2D6"),
    ("Pesticides",      "CYP2D6"),
    ("Diet/Phyto",      "VDR"),
    ("Air Pollution",   "XDH"),
    ("Alcohol",         "CYP3A4"),
    ("Heavy Metals",    "CYP2C19"),
]

edges_gene_drug = [
    # HIGH RISK genes (MAPK3 replaces former mis-labelled SULT1A3)
    ("MAPK3",    "Trametinib"),
    ("MAPK3",    "Vemurafenib"),
    ("SLC47A2",  "Metformin"),
    ("SLC47A2",  "Cisplatin"),
    ("MME",      "Sacubitril"),
    ("MME",      "Omapatrilat"),
    ("PDE4D",    "Roflumilast"),
    ("PDE4D",    "Theophylline"),
    ("F12",      "Bradykinin drugs"),
    ("F12",      "Factor XII inhib."),
    ("ABCG2",    "Rosuvastatin"),
    ("ABCG2",    "Sulfasalazine"),
    # Moderate/Low env-linked genes
    ("CYP1A2",   "Clozapine"),
    ("CYP1A2",   "Caffeine"),
    ("CYP2E1",   "Acetaminophen"),
    ("CYP2E1",   "Isoniazid"),
    ("SLCO1B1",  "Statins"),
    ("SLCO1B1",  "Methotrexate"),
    ("ABCB1",    "Morphine"),
    ("ABCB1",    "Digoxin"),
    ("CYP2D6",   "Codeine"),
    ("CYP2D6",   "Tamoxifen"),
    ("VDR",      "Calcitriol"),
    ("VDR",      "Rifampin"),
    ("XDH",      "Allopurinol"),
    ("CYP3A4",   "Cyclosporine"),
    ("CYP2C19",  "Clopidogrel"),
]

# ---------------------------------------------------------------
# Node positions: 3 columns
# ---------------------------------------------------------------
exposures = sorted(set(s for s, _ in edges_exp_gene))
genes     = sorted(set(g for _, g in edges_exp_gene))
drugs     = sorted(set(d for _, d in edges_gene_drug))

def positions(items, x):
    n = len(items)
    return {item: (x, 1 - i / max(n - 1, 1)) for i, item in enumerate(items)}

pos_exp  = positions(exposures, 0.0)
pos_gene = positions(genes,     0.5)
pos_drug = positions(drugs,     1.0)

# Color by node type
node_colors = {
    "exposure": "#e74c3c",   # red
    "gene":     "#3498db",   # blue
    "drug":     "#2ecc71",   # green
}

# PRIORITY VALIDATION + top env-modulated genes highlighted
# MAPK3 = PRIORITY VALIDATION (highest score 0.7012); others = top MODERATE RISK env genes
env_boosted = {"MAPK3", "SLC47A2", "MME", "ABCG2", "PDE4D", "F12", "CYP1A2"}

fig, ax = plt.subplots(figsize=(16, 10))
ax.set_xlim(-0.12, 1.12)
ax.set_ylim(-0.08, 1.08)
ax.axis("off")

# Draw edges exposure -> gene
for src, tgt in edges_exp_gene:
    x0, y0 = pos_exp[src]
    x1, y1 = pos_gene[tgt]
    lw = 2.0 if tgt in env_boosted else 0.8
    alpha = 0.6 if tgt in env_boosted else 0.25
    ax.plot([x0, x1], [y0, y1], "-", color="#e74c3c", linewidth=lw, alpha=alpha, zorder=1)

# Draw edges gene -> drug
for src, tgt in edges_gene_drug:
    x0, y0 = pos_gene[src]
    x1, y1 = pos_drug[tgt]
    lw = 2.0 if src in env_boosted else 0.8
    alpha = 0.6 if src in env_boosted else 0.25
    ax.plot([x0, x1], [y0, y1], "-", color="#3498db", linewidth=lw, alpha=alpha, zorder=1)

# Draw exposure nodes
for name, (x, y) in pos_exp.items():
    ax.scatter(x, y, s=400, color="#e74c3c", zorder=3, edgecolors="white", linewidths=1.5)
    ax.text(x - 0.01, y, name, ha="right", va="center", fontsize=8.5, fontweight="bold", color="#922b21")

# Draw gene nodes
for name, (x, y) in pos_gene.items():
    color = "#f39c12" if name in env_boosted else "#3498db"
    size  = 600 if name in env_boosted else 300
    ax.scatter(x, y, s=size, color=color, zorder=3, edgecolors="white", linewidths=1.5)
    ax.text(x, y + 0.04, name, ha="center", va="bottom", fontsize=9,
            fontweight="bold" if name in env_boosted else "normal",
            color="#d35400" if name in env_boosted else "#1a5276")

# Draw drug nodes
for name, (x, y) in pos_drug.items():
    ax.scatter(x, y, s=280, color="#2ecc71", zorder=3, edgecolors="white", linewidths=1.5)
    ax.text(x + 0.01, y, name, ha="left", va="center", fontsize=8.5, color="#1e8449")

# Column headers
for label, xpos in [("EXPOSURES", 0.0), ("PGx GENES", 0.5), ("DRUGS", 1.0)]:
    ax.text(xpos, 1.06, label, ha="center", va="bottom", fontsize=12,
            fontweight="bold", color="#2c3e50",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#ecf0f1", edgecolor="#bdc3c7"))

# Legend
legend_patches = [
    mpatches.Patch(color="#e74c3c", label="Exposure node"),
    mpatches.Patch(color="#f39c12", label="PRIORITY VALIDATION / top env gene (larger)"),
    mpatches.Patch(color="#3498db", label="Other PGx gene"),
    mpatches.Patch(color="#2ecc71", label="Drug node"),
]
ax.legend(handles=legend_patches, loc="lower center", ncol=4,
          fontsize=9, bbox_to_anchor=(0.5, -0.06))

ax.set_title("Environmental Modulation of Pharmacogenomic Biomarkers\n"
             "Exposure \u2192 Gene \u2192 Drug Network \u2014 45 Indian PGx Biomarkers (PRIORITY VALIDATION + top env genes highlighted)",
             fontsize=13, fontweight="bold", pad=12)

plt.tight_layout()
os.makedirs("figures", exist_ok=True)
plt.savefig("figures/env_gene_drug_network.png", dpi=300, bbox_inches="tight")
plt.close()

print("[OK] Saved: figures/env_gene_drug_network.png")
print("=" * 65)
