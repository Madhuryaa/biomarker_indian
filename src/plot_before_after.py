# -*- coding: utf-8 -*-
"""
Figure 1: Before vs After Ranking — Scatter + Lollipop
=======================================================
Shows how env integration re-ranks PGx genes.
Highlights: CYP1A2, SLCO1B1, CYP2D6, CYP2E1, ABCB1

Output: figures/before_after_ranking.png
"""

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 65)
print("[PLOT] Figure 1: Before vs After Ranking")
print("=" * 65)

df = pd.read_csv("results/before_after_ranking.csv")

# Keep only genes that appear in PGx genes list
pgx_genes = set()
with open("results/pgx_genes.txt", "r") as fh:
    for line in fh:
        for g in line.strip().split(","):
            g = g.strip()
            if g:
                pgx_genes.add(g)

df = df[df["Gene"].isin(pgx_genes)].copy()
print(f"   PGx genes in ranking: {len(df)}")

# Genes to highlight
highlight = {
    "CYP1A2":   ("#e74c3c", "CYP1A2\n(smoking/AhR)"),
    "SLCO1B1":  ("#e67e22", "SLCO1B1\n(heavy metals)"),
    "CYP2D6":   ("#9b59b6", "CYP2D6\n(pesticides)"),
    "CYP2E1":   ("#27ae60", "CYP2E1\n(alcohol/smoking)"),
    "ABCB1":    ("#2980b9", "ABCB1\n(P-gp induction)"),
}

fig, axes = plt.subplots(1, 2, figsize=(16, 7))
fig.suptitle("Impact of Exposome Integration on Pharmacogenomic Biomarker Ranking",
             fontsize=14, fontweight="bold", y=1.01)

# ---- LEFT: Scatter old_rank vs new_rank ----
ax1 = axes[0]
background = df[~df["Gene"].isin(highlight)]
ax1.scatter(background["Old_Rank"], background["New_Rank"],
            color="#bdc3c7", alpha=0.5, s=40, zorder=2, label="Other PGx genes")

# diagonal reference line
max_rank = max(df["Old_Rank"].max(), df["New_Rank"].max()) + 2
ax1.plot([1, max_rank], [1, max_rank], "k--", linewidth=0.8, alpha=0.4, label="No change")

# shade improvement zone
ax1.fill_between([1, max_rank], [1, max_rank], [max_rank, max_rank],
                 color="#d5f5e3", alpha=0.3)
ax1.text(max_rank * 0.55, max_rank * 0.15, "Rank improved\n(multi-score)",
         color="#1e8449", fontsize=8, alpha=0.7)

for gene, (color, label) in highlight.items():
    row = df[df["Gene"] == gene]
    if row.empty:
        continue
    x, y = row["Old_Rank"].values[0], row["New_Rank"].values[0]
    ax1.scatter(x, y, color=color, s=120, zorder=5, edgecolors="white", linewidths=0.8)
    # arrow annotation
    ax1.annotate(label, xy=(x, y), xytext=(x + 1.5, y - 3),
                 fontsize=7.5, color=color, fontweight="bold",
                 arrowprops=dict(arrowstyle="-", color=color, lw=0.8))

ax1.set_xlabel("Old Rank (Genetics Only)", fontsize=11)
ax1.set_ylabel("New Rank (Genetics + Env)", fontsize=11)
ax1.set_title("Rank Shift After Exposome Integration", fontsize=11)
ax1.legend(fontsize=8, loc="upper left")
ax1.invert_xaxis()
ax1.invert_yaxis()
ax1.grid(True, alpha=0.2)

# ---- RIGHT: Lollipop chart — rank change for top movers ----
ax2 = axes[1]
movers = df[df["Rank_Change"] != 0].sort_values("Rank_Change", ascending=False).head(15)

colors = [highlight.get(g, ("#7f8c8d", ""))[0] for g in movers["Gene"]]
y_pos = range(len(movers))

ax2.hlines(y_pos, 0, movers["Rank_Change"], linewidth=2,
           color=[c for c in colors])
ax2.scatter(movers["Rank_Change"], y_pos, color=colors, s=80, zorder=5)
ax2.axvline(0, color="black", linewidth=0.8, linestyle="--")

ax2.set_yticks(list(y_pos))
ax2.set_yticklabels(movers["Gene"], fontsize=9)
ax2.set_xlabel("Rank Improvement (positions gained)", fontsize=11)
ax2.set_title("Top Rank Improvements (Multi-Score Integration)", fontsize=11)
ax2.grid(True, alpha=0.2, axis="x")

# Legend for highlighted genes
patches = [mpatches.Patch(color=c, label=g) for g, (c, _) in highlight.items()]
ax2.legend(handles=patches, fontsize=8, loc="lower right")

plt.tight_layout()
os.makedirs("figures", exist_ok=True)
plt.savefig("figures/before_after_ranking.png", dpi=300, bbox_inches="tight")
plt.close()

print("[OK] Saved: figures/before_after_ranking.png")
print("=" * 65)
