"""
Generate Figure S1 — Pipeline overview schematic for the Indian PGx paper.
Outputs: figures/pipeline_schematic.png

Colour palette (brand specification):
  Blue       #0070C0  — data input boxes
  Cyan       #18837E  — processing / annotation
  Purple     #9E2896  — enrichment / analysis
  Green      #00884A  — scoring layer boxes
  Dark Blue  #002060  — composite & title accents
  Dark Green #00512A  — output tier (high confidence)
  Off-White  #F2F2F2  — slide / figure background
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

# ── Brand palette ─────────────────────────────────────────────────────────────
C_BLUE       = "#0070C0"
C_CYAN       = "#18837E"
C_PURPLE     = "#9E2896"
C_GREEN      = "#00884A"
C_DARKBLUE   = "#002060"
C_DARKGREEN  = "#00512A"
C_BG         = "#F2F2F2"
C_ARROW      = "#444444"
TXT_W        = "#F2F2F2"

# ── Canvas ────────────────────────────────────────────────────────────────────
FW, FH = 14, 10
fig, ax = plt.subplots(figsize=(FW, FH))
ax.set_xlim(0, 18)
ax.set_ylim(0, 13)  # data coords fixed; figsize controls physical size
ax.axis("off")
fig.patch.set_facecolor(C_BG)
ax.set_facecolor(C_BG)


# ════════════════════════════════════════════════════════════════════════════
#  Helper Functions
# ════════════════════════════════════════════════════════════════════════════

def rounded_box(ax, cx, cy, w, h, facecolor,
                label, sublabel=None, fontsize=10, pad=0.12):
    """Draw a rounded rectangle with optional two-line label."""
    x0, y0 = cx - w / 2, cy - h / 2
    # subtle white outline for depth
    shadow = FancyBboxPatch(
        (x0 + 0.06, y0 - 0.06), w, h,
        boxstyle=f"round,pad={pad}",
        linewidth=0, facecolor="#00000022", zorder=2
    )
    ax.add_patch(shadow)
    rect = FancyBboxPatch(
        (x0, y0), w, h,
        boxstyle=f"round,pad={pad}",
        linewidth=1.6,
        edgecolor="#FFFFFF",
        facecolor=facecolor,
        zorder=3,
        alpha=0.97
    )
    ax.add_patch(rect)
    if sublabel:
        ax.text(cx, cy + h * 0.16, label,
                ha="center", va="center", fontsize=fontsize,
                fontweight="bold", color=TXT_W, zorder=5)
        ax.text(cx, cy - h * 0.22, sublabel,
                ha="center", va="center", fontsize=fontsize - 1.5,
                color=TXT_W, zorder=5, style="italic",
                linespacing=1.35)
    else:
        ax.text(cx, cy, label,
                ha="center", va="center", fontsize=fontsize,
                fontweight="bold", color=TXT_W, zorder=5,
                linespacing=1.35)


def arrow(ax, x1, y1, x2, y2, color=C_ARROW, lw=1.8, style="-|>"):
    ax.annotate("",
                xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(
                    arrowstyle=style,
                    color=color,
                    lw=lw,
                    mutation_scale=20,
                ),
                zorder=2)


def badge(ax, cx, cy, text, facecolor, fontsize=8.5):
    """Small pill-shaped annotation badge."""
    ax.text(cx, cy, text,
            ha="center", va="center",
            fontsize=fontsize, color=TXT_W, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.35",
                      facecolor=facecolor,
                      edgecolor="#FFFFFF",
                      linewidth=1.2,
                      alpha=0.93),
            zorder=6)


def section_rule(ax, x0, x1, y, color, lw=1.0, ls="--"):
    ax.plot([x0, x1], [y, y], color=color, lw=lw, ls=ls,
            alpha=0.45, zorder=1)


# ════════════════════════════════════════════════════════════════════════════
#  TITLE BANNER
# ════════════════════════════════════════════════════════════════════════════
banner = FancyBboxPatch((0.15, 12.0), 17.7, 0.85,
                         boxstyle="round,pad=0.1", lw=0,
                         facecolor=C_DARKBLUE, zorder=3)
ax.add_patch(banner)
ax.text(9, 12.42,
        "Multi-Layer Indian Pharmacogenomic (PGx) Biomarker Discovery Pipeline",
        ha="center", va="center", fontsize=11, fontweight="bold",
        color=TXT_W, zorder=5)
ax.text(9, 12.10,
        "IndiGen WGS Cohort (n = 9,772)  \u00b7  641,264 variants  \u00b7  "
        "127 pharmacogenes  \u00b7  Composite scoring \u2192 45 tiered biomarkers",
        ha="center", va="center", fontsize=7.5,
        color="#A8C4E0", zorder=5, style="italic")


# ════════════════════════════════════════════════════════════════════════════
#  STAGE 1 — DATA INPUTS  (row y ≈ 11.0)
# ════════════════════════════════════════════════════════════════════════════
section_rule(ax, 0.2, 17.8, 11.55, C_BLUE)
ax.text(0.35, 11.48, "STAGE 1  ·  Data Inputs",
        fontsize=8, color=C_BLUE, fontweight="bold", va="top", zorder=4)

rounded_box(ax, 3.2, 10.85, 5.0, 1.0,
            C_BLUE,
            "IndiGen WGS Cohort",
            "n = 9,772 individuals (hg19) · 641,264 raw PGx-region variants\n"
            "BED-filtered to 127 CPIC/PharmGKB pharmacogenes",
            fontsize=8)

rounded_box(ax, 9.0, 10.85, 4.2, 1.0,
            C_BLUE,
            "gnomAD Reference Panel",
            "Non-South-Asian comparators: NFE \u00b7 AFR \u00b7 EAS \u00b7 AMR\n"
            "ExAC r1 sites VCF \u2014 allele frequency extraction",
            fontsize=8)

rounded_box(ax, 14.6, 10.85, 4.0, 1.0,
            C_BLUE,
            "Annotation Databases",
            "PharmGKB clinical variants \u00b7 CPIC guidelines\n"
            "UniProt \u00b7 CTD \u00b7 AlphaFold DB v4",
            fontsize=8)


# ════════════════════════════════════════════════════════════════════════════
#  STAGE 2 — VARIANT ANNOTATION  (row y ≈ 9.3)
# ════════════════════════════════════════════════════════════════════════════
arrow(ax, 3.2, 10.35, 3.2, 9.75)
arrow(ax, 9.0, 10.35, 6.1, 9.75)
arrow(ax, 14.6, 10.35, 11.9, 9.75)

section_rule(ax, 0.2, 17.8, 10.0, C_CYAN)
ax.text(0.35, 9.93, "STAGE 2  ·  Variant Annotation & Filtering",
        fontsize=6, color=C_CYAN, fontweight="bold", va="top", zorder=4)

rounded_box(ax, 5.0, 9.2, 5.6, 1.0,
            C_CYAN,
            "ANNOVAR Functional Annotation",
            "refGene hg19 \u00b7 SIFT \u00b7 PolyPhen-2 \u00b7 CADD \u00b7 dbNSFP 4.8\n"
            "5,698 nonsynonymous / splicing variants retained",
            fontsize=8)

rounded_box(ax, 13.0, 9.2, 5.6, 1.0,
            C_CYAN,
            "Variant \u2192 Drug Mapping",
            "PharmGKB RSIDs + star-allele nomenclature\n"
            "127 pharmacogenes \u00b7 932 drug\u2013variant pairs identified",
            fontsize=8)

badge(ax, 5.0, 8.60, "5,698 variants", C_CYAN, fontsize=7)
badge(ax, 13.0, 8.60, "932 drug pairs", C_CYAN, fontsize=7)


# ════════════════════════════════════════════════════════════════════════════
#  STAGE 3 — POPULATION ENRICHMENT  (row y ≈ 7.7)
# ════════════════════════════════════════════════════════════════════════════
arrow(ax, 5.0, 8.70, 5.0, 8.25)
arrow(ax, 13.0, 8.70, 13.0, 8.25)
arrow(ax, 5.0, 8.24, 9.0, 7.78)
arrow(ax, 13.0, 8.24, 9.0, 7.78)

section_rule(ax, 0.2, 17.8, 8.30, C_PURPLE)
ax.text(0.35, 8.23, "STAGE 3  ·  Indian Enrichment Analysis",
        fontsize=8, color=C_PURPLE, fontweight="bold", va="top", zorder=4)

rounded_box(ax, 9.0, 7.35, 7.2, 1.0,
            C_PURPLE,
            "Population-level Enrichment Testing",
            "Fisher's exact test · Benjamini–Hochberg FDR (α = 0.05)\n"
            "Indian AF vs. gnomAD non-SAS · log₂ fold-change ≥ 2",
            fontsize=8)

badge(ax, 5.5, 7.35,  "85 India-unique\n(absent globally)", C_PURPLE, fontsize=6.5)
badge(ax, 12.5, 7.35, "FDR < 0.05  ·  OR > 2", C_PURPLE, fontsize=6.5)


# ════════════════════════════════════════════════════════════════════════════
#  STAGE 4 — COMPOSITE SCORING  (row y ≈ 5.8 — 4.3)
# ════════════════════════════════════════════════════════════════════════════
arrow(ax, 9.0, 6.85, 9.0, 6.40)

section_rule(ax, 0.2, 17.8, 6.45, C_GREEN)
ax.text(0.35, 6.38, "STAGE 4  ·  Multi-Evidence Composite Scoring",
        fontsize=6, color=C_GREEN, fontweight="bold", va="top", zorder=4)

# Score formula header
formula_box = FancyBboxPatch((3.0, 5.90), 12.0, 0.55,
                              boxstyle="round,pad=0.12", lw=1.4,
                              edgecolor=C_DARKBLUE, facecolor="#DDE8F5",
                              zorder=3)
ax.add_patch(formula_box)
ax.text(9.0, 6.175,
        "Composite Score  =  0.40 × G  +  0.25 × E  +  0.20 × S  +  0.15 × F"
        "          [×0.5 penalty if E = 0  AND  S = 0]",
        ha="center", va="center", fontsize=8.5, fontweight="bold",
        color=C_DARKBLUE, zorder=5)

# 4 scoring layer boxes
score_y  = 4.85
score_xs = [2.4, 6.4, 11.6, 15.6]
score_data = [
    ("Genetic Enrichment\nScore  (G)",
     "log₂-normalised fold-change\nvs. gnomAD non-SAS panel\nFDR-adjusted p-value",
     "weight = 0.40"),
    ("Exposome Score  (E)",
     "CTD gene–chemical interactions\n442 associations · 112 pharmacogenes\nExposure relevance index",
     "weight = 0.25"),
    ("Structural Impact\nScore  (S)",
     "AlphaFold DB v4 pLDDT drop\n40 pharmacogene structures\nSIFT + PolyPhen-2 consensus",
     "weight = 0.20"),
    ("Functional\nEvidence Score  (F)",
     "CPIC / PharmGKB tier 1–2\nNonsynonymous / splicing class\nClinVar pathogenicity",
     "weight = 0.15"),
]

for lx, (lt, ls, lw) in zip(score_xs, score_data):
    arrow(ax, 9.0, 5.90, lx, 5.38, lw=1.4, color="#888888")
    rounded_box(ax, lx, score_y, 3.5, 1.55,
                C_GREEN, lt, ls, fontsize=7, pad=0.10)
    badge(ax, lx, score_y - 0.76, lw, C_DARKGREEN, fontsize=6.5)
    arrow(ax, lx, score_y - 0.90, 9.0, 3.97, lw=1.4, color="#888888")


# ════════════════════════════════════════════════════════════════════════════
#  STAGE 5 — COMPOSITE OUTPUT + PENALTY  (row y ≈ 3.7)
# ════════════════════════════════════════════════════════════════════════════
section_rule(ax, 0.2, 17.8, 4.05, C_DARKBLUE)
ax.text(0.35, 3.98, "STAGE 5  ·  Ranked Biomarker Output",
        fontsize=6, color=C_DARKBLUE, fontweight="bold", va="top", zorder=4)

rounded_box(ax, 9.0, 3.45, 7.5, 0.85,
            C_DARKBLUE,
            "Ranked Biomarker List  \u00b7  45 Candidates",
            "Composite score 0.00 \u2013 1.00 \u00b7 Penalty \u00d70.5 applied where E = 0 AND S = 0\n"
            "Top 15 published \u00b7 Validated against PharmGKB drug\u2013gene evidence",
            fontsize=8)

badge(ax, 5.8, 3.45, "45 candidates", C_DARKBLUE, fontsize=7)
badge(ax, 12.2, 3.45, "Top 15 published", C_DARKBLUE, fontsize=7)


# ════════════════════════════════════════════════════════════════════════════
#  STAGE 6 — RISK TIER CLASSIFICATION  (row y ≈ 2.1)
# ════════════════════════════════════════════════════════════════════════════
arrow(ax, 9.0, 3.02, 9.0, 2.62)

section_rule(ax, 0.2, 17.8, 2.70, "#555555")
ax.text(0.35, 2.63, "STAGE 6  ·  Risk Tier Classification",
        fontsize=6, color="#444444", fontweight="bold", va="top", zorder=4)

tier_data = [
    (3.3,  C_BLUE,       "HIGH CONFIDENCE",
     "Score ≥ 0.70\nn = 6 biomarkers\neg. ABCG2, CYP2C19, SLCO1B1"),
    (9.0,  C_CYAN,       "MODERATE CONFIDENCE",
     "Score 0.55 – 0.70\nn = 15 biomarkers\neg. CYP3A5, DPYD, UGT1A1"),
    (14.7, C_DARKGREEN,  "LOWER CONFIDENCE",
     "Score < 0.55\nn = 24 biomarkers\nnominal enrichment signal"),
]

for tx, tc, tl, ts in tier_data:
    arrow(ax, 9.0, 2.60, tx, 2.20, lw=1.4, color="#666666")
    rounded_box(ax, tx, 1.55, 4.8, 1.3,
                tc, tl, ts, fontsize=7.5, pad=0.11)


# ════════════════════════════════════════════════════════════════════════════
#  STAGE 7 — PATIENT PIPELINE NOTE  (bottom strip)
# ════════════════════════════════════════════════════════════════════════════
arrow(ax, 3.3, 0.90, 3.3, 0.55)
arrow(ax, 9.0, 0.90, 9.0, 0.55)

patient_strip = FancyBboxPatch((0.5, 0.08), 17.0, 0.52,
                                boxstyle="round,pad=0.08", lw=1.4,
                                edgecolor=C_DARKBLUE,
                                facecolor="#DDE8F5",
                                zorder=3)
ax.add_patch(patient_strip)
ax.text(9.0, 0.34,
        "▶  Patient-Level Reporting Pipeline  ·  Individual WGS VCF → "
        "variant scoring → risk-tier assignment → clinical PDF report",
        ha="center", va="center", fontsize=7.5,
        color=C_DARKBLUE, fontweight="bold", zorder=5)


# ── FIGURE CAPTION ────────────────────────────────────────────────────────────
ax.text(0.2, 0.01,
        "Figure S1  |  Indian PGx biomarker discovery pipeline — "
        "641,264 variants → 45 tiered candidates → patient reporting",
        ha="left", va="bottom", fontsize=6,
        color="#666666", style="italic", zorder=4)

plt.tight_layout(pad=0.3)

# ── PNG  (for embedding in presentations / documents) ────────────────────────
out_png = "figures/pipeline_schematic.png"
plt.savefig(out_png, dpi=200, bbox_inches="tight",
            facecolor=fig.get_facecolor())
print(f"Saved (raster):  {out_png}")

# ── SVG  (fully editable — open in Inkscape / Illustrator / PowerPoint) ──────
out_svg = "figures/pipeline_schematic.svg"
plt.savefig(out_svg, format="svg", bbox_inches="tight",
            facecolor=fig.get_facecolor())
print(f"Saved (editable SVG): {out_svg}")

# ── PDF  (vector — editable in Illustrator / Acrobat) ────────────────────────
out_pdf = "figures/pipeline_schematic.pdf"
plt.savefig(out_pdf, format="pdf", bbox_inches="tight",
            facecolor=fig.get_facecolor())  # vector, always sharp
print(f"Saved (vector PDF):   {out_pdf}")

print("\nTip: Open the .svg in Inkscape (free) or drag it into PowerPoint (Office 365)")
print("     to select, move, recolour, or relabel any element individually.")
