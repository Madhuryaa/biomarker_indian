"""
make_patent_ppt.py
==================
Generates a patent attorney briefing PPT covering:
  - What the invention is
  - The novel scoring formula
  - Multi-layer evidence pipeline
  - AlphaFold structural component
  - Score discrimination results
  - Prior art distinction

Run from project root:
    py -3.12 src/make_patent_ppt.py
"""

import os
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
import matplotlib
matplotlib.use("Agg")

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

prs = Presentation()
prs.slide_width  = Inches(13.33)
prs.slide_height = Inches(7.5)

DARK_BLUE  = RGBColor(0x00, 0x20, 0x60)
MID_BLUE   = RGBColor(0x00, 0x70, 0xC0)
PURPLE     = RGBColor(0x7B, 0x2F, 0xBE)
ORANGE     = RGBColor(0xE6, 0x7E, 0x22)
WHITE      = RGBColor(0xFF, 0xFF, 0xFF)
LIGHT_GREY = RGBColor(0xF2, 0xF2, 0xF2)
RED        = RGBColor(0xC0, 0x39, 0x2B)
TEAL       = RGBColor(0x18, 0x83, 0x7E)

blank = prs.slide_layouts[6]  # completely blank layout


def add_filled_rect(slide, l, t, w, h, color):
    shape = slide.shapes.add_shape(1, Inches(l), Inches(t), Inches(w), Inches(h))
    shape.fill.solid()
    shape.fill.fore_color.rgb = color
    shape.line.fill.background()
    return shape


def add_text(slide, text, l, t, w, h, size=14, bold=False, color=DARK_BLUE,
             align=PP_ALIGN.LEFT, italic=False):
    txb = slide.shapes.add_textbox(Inches(l), Inches(t), Inches(w), Inches(h))
    tf  = txb.text_frame
    tf.word_wrap = True
    p   = tf.paragraphs[0]
    p.alignment = align
    run = p.add_run()
    run.text = text
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = color
    return txb


def add_image_safe(slide, path, l, t, w, h):
    if os.path.exists(path):
        slide.shapes.add_picture(path, Inches(l), Inches(t), Inches(w), Inches(h))
    else:
        add_filled_rect(slide, l, t, w, h, LIGHT_GREY)
        add_text(slide, f"[Image not found:\n{path}]", l + 0.1, t + h / 2 - 0.3,
                 w - 0.2, 0.6, size=8, color=RED, align=PP_ALIGN.CENTER)


# ─────────────────────────────────────────────────────────────────────────────
# SLIDE 1 — Title
# ─────────────────────────────────────────────────────────────────────────────
s1 = prs.slides.add_slide(blank)
add_filled_rect(s1, 0, 0, 13.33, 7.5, DARK_BLUE)
add_filled_rect(s1, 0, 2.8, 13.33, 2.2, MID_BLUE)

add_text(s1, "CONFIDENTIAL — ATTORNEY-CLIENT PRIVILEGED",
         0.5, 0.2, 12.3, 0.5, size=11, bold=True, color=ORANGE, align=PP_ALIGN.CENTER)

add_text(s1,
         "Multi-Layer Pharmacogenomic Biomarker Scoring System\n"
         "for Indian Population Variant Prioritization",
         0.5, 0.9, 12.3, 1.6, size=26, bold=True, color=WHITE, align=PP_ALIGN.CENTER)

add_text(s1,
         "Patent Disclosure Briefing\n"
         "Inventor(s): [Your Name]  |  Date of Conception: April 2026",
         0.5, 3.0, 12.3, 0.9, size=16, color=WHITE, align=PP_ALIGN.CENTER)

add_text(s1,
         "Technology Area: Bioinformatics / Computational Pharmacogenomics\n"
         "This document contains proprietary methods — not for public disclosure",
         0.5, 4.2, 12.3, 0.8, size=12, italic=True, color=LIGHT_GREY, align=PP_ALIGN.CENTER)

add_filled_rect(s1, 0, 6.7, 13.33, 0.8, RGBColor(0x00, 0x10, 0x30))
add_text(s1, "Prepared for Patent Attorney Review Only — April 2026",
         0.5, 6.75, 12.3, 0.4, size=10, italic=True, color=LIGHT_GREY, align=PP_ALIGN.CENTER)

# ─────────────────────────────────────────────────────────────────────────────
# SLIDE 2 — The Invention in Plain Terms
# ─────────────────────────────────────────────────────────────────────────────
s2 = prs.slides.add_slide(blank)
add_filled_rect(s2, 0, 0, 13.33, 0.9, DARK_BLUE)
add_text(s2, "What Is the Invention?", 0.3, 0.1, 12.7, 0.7,
         size=22, bold=True, color=WHITE)

add_text(s2, "The Problem Being Solved:", 0.4, 1.05, 12.5, 0.35, size=13, bold=True, color=DARK_BLUE)
add_text(s2,
         "Current pharmacogenomic (PGx) tools (CPIC, PharmGKB, PolyPhen-2) rank drug-related genetic variants "
         "using SINGLE evidence layers — either population frequency, OR structural impact, OR database evidence — "
         "but NEVER all together in a population-specific context. Indian/South Asian populations are critically "
         "underrepresented in all existing tools.",
         0.4, 1.42, 12.5, 0.85, size=11, color=DARK_BLUE)

add_text(s2, "The Invention:", 0.4, 2.4, 12.5, 0.35, size=13, bold=True, color=DARK_BLUE)
add_text(s2,
         "A computational scoring method that integrates FOUR orthogonal evidence layers into a single composite "
         "biomarker priority score, with novel penalty and tier-cap rules, specifically validated against the "
         "IndiGen Indian whole-genome sequencing cohort (~8,256 individuals, GRCh37/hg19).",
         0.4, 2.77, 12.5, 0.75, size=11, color=DARK_BLUE)

# 4 evidence layer boxes
box_data = [
    ("1. Genetic\nEnrichment (G)",
     "How much more common is the variant in Indians vs global populations?\nlog10-normalized fold-change (FC), capped at 100x",
     MID_BLUE),
    ("2. Environmental\nExposome (E)",
     "How strongly does the gene respond to Indian-prevalent exposures:\ntobacco, heavy metals, pesticides, air pollution, dietary phytochemicals",
     TEAL),
    ("3. Structural\nImpact (S)",
     "How close is the variant to the protein's active site in 3D space?\nAlphaFold PDB v6, real Euclidean Calpha distances",
     PURPLE),
    ("4. Functional\nEvidence (F)",
     "What is the PharmGKB clinical evidence level + variant consequence severity?\n0.6 x consequence + 0.4 x PharmGKB_level",
     ORANGE),
]
for i, (title, desc, col) in enumerate(box_data):
    x = 0.3 + i * 3.2
    add_filled_rect(s2, x, 3.65, 3.0, 1.65, col)
    add_text(s2, title, x + 0.1, 3.7, 2.8, 0.55, size=11, bold=True, color=WHITE)
    add_text(s2, desc, x + 0.1, 4.28, 2.8, 0.95, size=9, color=WHITE)

add_filled_rect(s2, 0.3, 5.45, 12.7, 0.65, RGBColor(0xFF, 0xF0, 0xF0))
add_text(s2,
         "Novel Rule 1:  if Environmental Score = 0  AND  Structural Score = 0  →  final score x 0.5  (evidence penalty)\n"
         "Novel Rule 2:  PharmGKB Level 3 / unlisted genes  →  tier capped at MODERATE RISK regardless of composite score",
         0.4, 5.5, 12.5, 0.55, size=10.5, bold=True, color=RED)

add_text(s2,
         "Reduction to Practice: Working Python pipeline. Results validated against 3 CPIC Level 1A positive controls (ABCG2, CYP2D6, SLCO1B1).",
         0.3, 6.2, 12.7, 0.45, size=10, italic=True, color=DARK_BLUE)

# ─────────────────────────────────────────────────────────────────────────────
# SLIDE 3 — The Novel Scoring Formula
# ─────────────────────────────────────────────────────────────────────────────
s3 = prs.slides.add_slide(blank)
add_filled_rect(s3, 0, 0, 13.33, 0.9, DARK_BLUE)
add_text(s3, "The Novel Scoring Formula (Core Claim)", 0.3, 0.1, 12.7, 0.7,
         size=22, bold=True, color=WHITE)

add_filled_rect(s3, 0.3, 1.0, 12.7, 1.4, RGBColor(0xE8, 0xF0, 0xF8))
add_text(s3,
         "CompositeScore  =  0.40 x G  +  0.25 x E  +  0.20 x S  +  0.15 x F  x  penalty",
         0.5, 1.08, 12.3, 0.55, size=18, bold=True, color=DARK_BLUE, align=PP_ALIGN.CENTER)
add_text(s3,
         "G = log10(min(FC, 100) + 1) / log10(101)     |     E = env_score [0,1]     |     "
         "S = 0.5 x ASP + 0.3 x DRS + 0.2 x RES     |     F = 0.6 x consequence + 0.4 x PharmGKB_level\n"
         "penalty = 0.5  if  E=0 AND S=0,   else  penalty = 1.0",
         0.5, 1.65, 12.3, 0.65, size=10, color=DARK_BLUE, align=PP_ALIGN.CENTER)

add_text(s3, "Structural Sub-Formula (Novel Component — uses real 3D atomic coordinates from AlphaFold PDB):",
         0.3, 2.55, 12.7, 0.38, size=12, bold=True, color=DARK_BLUE)

sub_data = [
    ("ASP — Active-Site Proximity",
     "Real Euclidean Calpha distance to nearest\ncatalogued catalytic residue\n\n"
     "<=5 Angstrom  ->  1.00\n<=10 Angstrom ->  0.80\n<=15 Angstrom ->  0.60\n"
     "<=25 Angstrom ->  0.40\n >25 Angstrom  ->  0.20",
     "Weight: 0.50"),
    ("DRS — Domain Relevance Score",
     "Functional domain classification:\n\n"
     "Catalytic core      ->  1.00\nCofactor binding    ->  0.80\n"
     "Transmembrane/SRS   ->  0.60\nRegulatory region   ->  0.40",
     "Weight: 0.30"),
    ("RES — Residue Exposure",
     "Burial proxy: count of Calpha atoms\nwithin 10 Angstrom radius\n\n"
     ">=20 neighbours  ->  1.00\n>=14             ->  0.80\n"
     ">=8              ->  0.60\n>=4              ->  0.40\n"
     " <4              ->  0.20",
     "Weight: 0.20"),
]
for i, (title, desc, wt) in enumerate(sub_data):
    x = 0.3 + i * 4.35
    add_filled_rect(s3, x, 3.0, 4.1, 3.2, PURPLE)
    add_text(s3, title, x + 0.12, 3.05, 3.88, 0.45, size=11, bold=True, color=WHITE)
    add_filled_rect(s3, x + 0.1, 3.55, 3.9, 2.15, RGBColor(0x5A, 0x1A, 0x7E))
    add_text(s3, desc, x + 0.2, 3.6, 3.7, 2.05, size=9.5, color=WHITE)
    add_text(s3, wt, x + 0.12, 5.75, 3.88, 0.35, size=11, bold=True, color=ORANGE)

add_text(s3,
         "Key novelty: structural score uses REAL 3D Euclidean Calpha distances from AlphaFold v6 PDB files parsed with "
         "BioPython — NOT domain annotations or rule-based lookup tables alone.",
         0.3, 6.35, 12.7, 0.55, size=10.5, italic=True, color=RED)

# ─────────────────────────────────────────────────────────────────────────────
# SLIDE 4 — AlphaFold Structural Component (with image)
# ─────────────────────────────────────────────────────────────────────────────
s4 = prs.slides.add_slide(blank)
add_filled_rect(s4, 0, 0, 13.33, 0.9, DARK_BLUE)
add_text(s4, "Structural Evidence Layer — AlphaFold PDB Integration", 0.3, 0.1, 12.7, 0.7,
         size=22, bold=True, color=WHITE)

add_text(s4,
         "The structural score is computed by parsing real AlphaFold v6 PDB files using BioPython. "
         "For each Indian-enriched variant, the Calpha (CA) coordinates of the variant residue and all "
         "catalogued catalytic residues are extracted. Real Euclidean 3D distance is computed — not "
         "estimated from sequence position or domain annotation alone.",
         0.3, 1.0, 6.3, 1.3, size=10.5, color=DARK_BLUE)

add_text(s4, "14 Pharmacogenes Processed:", 0.3, 2.4, 6.3, 0.35, size=11, bold=True, color=DARK_BLUE)
genes_list = [
    "SLCO1B1 (Q9Y6L6) — S=1.00  Variant at TM5 active site",
    "CYP2C9  (P11712) — S=1.00  Ile359 IS the active site",
    "ABCB1   (P08183) — S=0.96  Ser893 in drug-binding cavity",
    "TPMT    (P51580) — S=0.96  Tyr240 in catalytic cleft",
    "DPYD    (Q12882) — S=0.90  Asp949 near [Fe-S] cluster",
    "CYP2C19 (P33261) — S=0.86  8.4A from SRS2 Ile205",
    "NAT2    (P11245) — S=0.76  12.8A from His107 catalytic",
    "CYP2D6  (P10635) — S=0.66  19.8A from Phe120",
    "ABCG2   (Q9UNQ0) — S=0.52  ~20A from Asp380 (ECL3)",
    "UGT1A1  (P22309) — S=0.62  Near His37 N-terminal domain",
    "CYP1A2  (P05177) — S=0.52  32.7A from heme-binding",
    "CYP2E1  (P05181) — S=0.20  Regulatory variant",
    "VKORC1  (Q9BQB6) — S=0.20  Promoter variant",
    "CYP3A4  (P08684) — S=0.20  Intronic variant",
]
for i, g in enumerate(genes_list):
    col = i % 2
    row = i // 2
    x = 0.3 + col * 3.1
    y = 2.82 + row * 0.43
    bg = RGBColor(0xE8, 0xF0, 0xF8) if i % 2 == 0 else LIGHT_GREY
    add_filled_rect(s4, x, y, 3.0, 0.38, bg)
    add_text(s4, g, x + 0.08, y + 0.03, 2.88, 0.33, size=8, color=DARK_BLUE)

add_image_safe(s4, "figures/alphafold_real_pdb.png", 6.7, 1.0, 6.3, 5.6)

# ─────────────────────────────────────────────────────────────────────────────
# SLIDE 5 — Score Component Profile
# ─────────────────────────────────────────────────────────────────────────────
s5 = prs.slides.add_slide(blank)
add_filled_rect(s5, 0, 0, 13.33, 0.9, DARK_BLUE)
add_text(s5, "Score Component Profile & Convergent Evidence", 0.3, 0.1, 12.7, 0.7,
         size=22, bold=True, color=WHITE)

add_image_safe(s5, "figures/score_interpretation_demo.png", 0.3, 1.0, 6.3, 3.8)
add_image_safe(s5, "figures/convergent_heatmap_final.png",  6.8, 1.0, 6.2, 3.8)

add_text(s5, "Score Component Profile (left):", 0.3, 4.95, 6.3, 0.35, size=11, bold=True, color=DARK_BLUE)
add_text(s5,
         "Blue bar = Genetic enrichment (G)  |  Orange bar = Environmental score (E)  |  Purple bar = Structural score (S)\n"
         "Red diamond line = composite score. Shows formula distinguishes evidence layers independently per gene.",
         0.3, 5.32, 6.3, 0.65, size=9.5, color=DARK_BLUE)

add_text(s5, "Convergent Evidence Heatmap (right):", 6.8, 4.95, 6.2, 0.35, size=11, bold=True, color=DARK_BLUE)
add_text(s5,
         "Rows = 14 pharmacogenes sorted by convergence score.  Colour intensity = sub-score magnitude.\n"
         "Right strip = convergence count (0-3: number of layers exceeding threshold). Demonstrates orthogonality.",
         6.8, 5.32, 6.2, 0.65, size=9.5, color=DARK_BLUE)

add_filled_rect(s5, 0.3, 6.1, 12.7, 0.7, RGBColor(0xFF, 0xF0, 0xF0))
add_text(s5,
         "Key validation: ABCG2 (PharmGKB Level 1A) correctly ranks #7 despite moderate genetic enrichment — "
         "rescued by Structural (S=0.52) + Environmental (E=0.83) scores. "
         "CYP2D6 +14 rank positions, SLCO1B1 +13 rank positions after multi-layer integration.",
         0.4, 6.15, 12.5, 0.58, size=10.5, italic=True, color=RED)

# ─────────────────────────────────────────────────────────────────────────────
# SLIDE 6 — Prior Art Distinction
# ─────────────────────────────────────────────────────────────────────────────
s6 = prs.slides.add_slide(blank)
add_filled_rect(s6, 0, 0, 13.33, 0.9, DARK_BLUE)
add_text(s6, "Prior Art Distinction", 0.3, 0.1, 12.7, 0.7,
         size=22, bold=True, color=WHITE)

# Table header
headers  = ["Prior Art Tool",   "Evidence Layers",      "Indian/South\nAsian Specific?", "Real 3D Structural\nDistance?", "Exposome\nLayer?",   "Gap Addressed by Invention"]
col_w    = [2.2,                 1.85,                   1.55,                            1.85,                            1.35,                  4.0]
col_x    = [0.2]
for w in col_w[:-1]:
    col_x.append(col_x[-1] + w + 0.04)

y_hdr = 1.0
for hdr, x, w in zip(headers, col_x, col_w):
    add_filled_rect(s6, x, y_hdr, w, 0.5, DARK_BLUE)
    add_text(s6, hdr, x + 0.05, y_hdr + 0.03, w - 0.1, 0.44, size=8.5, bold=True, color=WHITE)

table_rows = [
    ["CPIC Guidelines",         "1 (clinical evidence)",   "No",        "No",         "No",   "No genetic enrichment, no structural, no exposome"],
    ["PharmGKB",                "1 (literature curation)", "No",        "No",         "No",   "No population frequency, no structural scoring"],
    ["PolyPhen-2 / SIFT",       "1 (evolutionary cons.)", "No",        "Partial",    "No",   "No drug context, no exposome, no pop. specificity"],
    ["gnomAD / ClinVar",        "1 (frequency/clinical)", "Partial",   "No",         "No",   "No composite scoring, no structural, no exposome"],
    ["AlphaFold DB alone",      "1 (structural only)",    "No",        "Confidence\nonly","No","No genetic, no exposome, no drug-gene weighting"],
    ["THIS INVENTION",          "4 (G + E + S + F)",      "YES\n(IndiGen WGS)","YES\n(real Ca dist.)","YES","All gaps addressed + novel penalty + tier-cap rules"],
]
row_bgs = [LIGHT_GREY, RGBColor(0xE8,0xF0,0xF8), LIGHT_GREY, RGBColor(0xE8,0xF0,0xF8), LIGHT_GREY, MID_BLUE]
row_fg  = [DARK_BLUE,  DARK_BLUE,                 DARK_BLUE,  DARK_BLUE,                 DARK_BLUE,  WHITE]

for ri, (row, bg, fg) in enumerate(zip(table_rows, row_bgs, row_fg)):
    y = 1.55 + ri * 0.72
    for val, x, w in zip(row, col_x, col_w):
        add_filled_rect(s6, x, y, w, 0.68, bg)
        add_text(s6, val, x + 0.05, y + 0.04, w - 0.1, 0.6, size=9,
                 bold=(ri == 5), color=fg)

add_filled_rect(s6, 0.2, 6.5, 12.9, 0.65, RED)
add_text(s6,
         "CONFIDENTIAL — All formulas, data, and results in this presentation are proprietary and subject to patent protection.",
         0.3, 6.58, 12.7, 0.45, size=11, bold=True, color=WHITE, align=PP_ALIGN.CENTER)

# ─────────────────────────────────────────────────────────────────────────────
# SLIDE 7 — Reduction to Practice Evidence
# ─────────────────────────────────────────────────────────────────────────────
s7 = prs.slides.add_slide(blank)
add_filled_rect(s7, 0, 0, 13.33, 0.9, DARK_BLUE)
add_text(s7, "Reduction to Practice — Working Evidence", 0.3, 0.1, 12.7, 0.7,
         size=22, bold=True, color=WHITE)

add_image_safe(s7, "figures/before_after_ranking.png", 0.3, 1.0, 5.8, 3.8)

add_text(s7, "Validated Results (April 2026):", 6.4, 1.0, 6.6, 0.38, size=13, bold=True, color=DARK_BLUE)

evidence = [
    ("42 final ranked biomarkers",         "From 641,264 raw variants → 146 nonsynonymous → multi-layer scoring → 42 unique genes"),
    ("MAPK3 #1  (score 0.7012)",            "61x Indian-enriched | PRIORITY VALIDATION tier | acetaminophen/tramadol"),
    ("SLC47A2 #2  (score 0.6820)",          "108x Indian-enriched | metformin transporter | MODERATE RISK"),
    ("ABCG2 recovered to #7",              "Was rank #21 genetics-only → multi-layer formula restores correct clinical rank"),
    ("CYP2D6 +14 rank positions",          "Rank #31 → #17 after structural + environmental integration"),
    ("SLCO1B1 +13 rank positions",         "Rank #32 → #19 — CPIC Level 1A statin myopathy gene recovered"),
    ("Sensitivity: Spearman rho 0.97-1.00","Top ranking stable under 5 weight configurations (results/sensitivity_analysis.csv)"),
    ("14 AlphaFold PDB files parsed",      "Real Ca distance computation validated; all 14 pharmacogenes processed"),
    ("3 CPIC Level 1A controls pass",      "ABCG2, CYP2D6, SLCO1B1 all rank in top 20 — confirms formula correctness"),
]

for i, (title, detail) in enumerate(evidence):
    y = 1.48 + i * 0.57
    add_filled_rect(s7, 6.4, y, 6.7, 0.52, LIGHT_GREY if i % 2 == 0 else RGBColor(0xE8, 0xF0, 0xF8))
    add_text(s7, f"checkmark  {title}", 6.5, y + 0.03, 6.5, 0.26, size=9.5, bold=True, color=DARK_BLUE)
    add_text(s7, detail, 6.6, y + 0.27, 6.4, 0.24, size=8.5, color=RGBColor(0x33, 0x33, 0x33))

add_text(s7,
         "All output files timestamped April 2026. Source code in src/. Data in results/. "
         "Available for inventor declaration, third-party verification and laboratory notebooks.",
         0.3, 5.95, 12.7, 0.55, size=10.5, italic=True, color=DARK_BLUE)

add_filled_rect(s7, 0, 6.6, 13.33, 0.9, DARK_BLUE)
add_text(s7, "CONFIDENTIAL — ATTORNEY-CLIENT PRIVILEGED  |  Do not distribute",
         0.3, 6.68, 12.7, 0.45, size=11, bold=True, color=ORANGE, align=PP_ALIGN.CENTER)

# ─────────────────────────────────────────────────────────────────────────────
# Save
# ─────────────────────────────────────────────────────────────────────────────
out = "patent_attorney_briefing.pptx"
prs.save(out)
print(f"[DONE] Saved: {out}")
print(f"       7 slides | Images embedded from figures/")
print(f"       Slides: Title | Invention | Formula | AlphaFold | Evidence | Prior Art | Reduction to Practice")
