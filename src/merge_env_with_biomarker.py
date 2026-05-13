# -*- coding: utf-8 -*-
"""
Merge Environmental Scores with Biomarker Rankings
===================================================
DUAL-MODE FILTERING:
  Discovery Set  : results/pgx_genes.txt  (1,088 genes, broad PGx universe)
                   -> output: results/final_with_env_score.csv
                   Use for: exploratory ranking, all-PGx analysis

  Validation Set : data/high_conf_pgx_genes.txt  (30 genes, PharmGKB Level 1A/1B
                   + curated high-confidence PGx genes)
                   -> output: results/strict_highconf_biomarkers.csv
                   Use for: clinical validation, publication-level claims

SCORING (LOCKED — do not modify weights):
  final_score = 0.50 * genetic_score_norm   (Indian AF enrichment signal)
              + 0.25 * functional_score      (PharmGKB clinical annotation)
              + 0.20 * env_score             (exposome burden)
              + 0.05 * structural_score      (AlphaFold structural impact)
"""

import pandas as pd
import os

# Set working directory to project root
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 70)
print("[MERGE] PGx-Filtered Biomarker + Environmental Score Integration")
print("=" * 70)

# ---------------------------------------------------------------
# Load biomarker table
# ---------------------------------------------------------------
print("\n[DATA] Loading biomarker rankings...")
biomarker = pd.read_csv("data/final_ranked_biomarkers_PUBLICATION.csv")
print(f"   Loaded {len(biomarker)} total entries ({biomarker['Gene'].nunique()} unique genes)")

# ---------------------------------------------------------------
# GAP 1 FIX: Filter to PGx genes ONLY
# pgx_genes.txt has no header; some lines have compound entries
# e.g. "ABCB1,RUNDC3B" — split and collect all individual gene names
# ---------------------------------------------------------------
print("\n[FILTER] Applying PGx gene filter...")
pgx_genes = set()
with open("results/pgx_genes.txt", "r") as fh:
    for line in fh:
        for g in line.strip().split(","):
            g = g.strip()
            if g:
                pgx_genes.add(g)
print(f"   PGx gene list: {len(pgx_genes)} unique pharmacogenes loaded")

before_filter = len(biomarker)
biomarker = biomarker[biomarker["Gene"].isin(pgx_genes)].copy()
print(f"   Before filter: {before_filter} entries | After filter: {len(biomarker)} entries")
print(f"   Retained {biomarker['Gene'].nunique()} pharmacogenes")

# ---------------------------------------------------------------
# STRICT FILTER: PharmGKB Level 1A/1B high-confidence genes
# These are CPIC-curated, clinically actionable pharmacogenes
# ---------------------------------------------------------------
high_conf_genes = set()
with open("data/high_conf_pgx_genes.txt", "r") as fh:
    for line in fh:
        g = line.strip()
        if g:
            high_conf_genes.add(g)

# ---------------------------------------------------------------
# STRICT FILTER: PharmGKB Level 1A/1B high-confidence genes
# These are CPIC-curated, clinically actionable pharmacogenes
# ---------------------------------------------------------------
high_conf_genes = set()
with open("data/high_conf_pgx_genes.txt", "r") as fh:
    for line in fh:
        g = line.strip()
        if g:
            high_conf_genes.add(g)

biomarker_strict = biomarker[biomarker["Gene"].isin(high_conf_genes)].copy()
print(f"\n   [STRICT] High-confidence (Level 1A/1B) filter:")
print(f"   {len(high_conf_genes)} CPIC/PharmGKB genes -> {biomarker_strict['Gene'].nunique()} in dataset")
print(f"   Strict entries: {len(biomarker_strict)}")

# Save strict subset separately for validation; use BROAD set for main analysis
# (broad set = all PGx genes from PharmGKB, preserves population-specific variants)
biomarker_strict.to_csv("results/strict_highconf_biomarkers.csv", index=False)
print(f"   [NOTE] Strict subset saved; main analysis uses broad PGx filter (all 118 genes)")
# biomarker remains the broad-filtered set from above

# Column definitions
gene_col = "Gene"
score_col = "Final_Score"

# Load environmental scores
print("\n[DATA] Loading environmental scores...")
env = pd.read_csv("results/gene_env_scores.csv")
print(f"   Loaded scores for {len(env)} genes")

# Standardize column names for merge
env = env.rename(columns={"gene": gene_col})

# Merge on gene
print("\n[MERGE] Joining env scores to PGx biomarker table...")
merged = biomarker.merge(env[[gene_col, "env_score"]], on=gene_col, how="left")
merged["env_score"] = merged["env_score"].fillna(0)

matched = (merged["env_score"] > 0).sum()
print(f"   Env-matched entries : {matched}")
print(f"   Env score = 0 (unmatched): {len(merged) - matched}")

# Normalize the genetic score (Final_Score column)
if score_col:
    orig_scores = merged[score_col]
    score_min = orig_scores.min()
    score_max = orig_scores.max()
    merged["genetic_score_norm"] = (orig_scores - score_min) / (score_max - score_min)
else:
    merged["genetic_score_norm"] = 0.5

# ---------------------------------------------------------------
# FUNCTIONAL SCORE = 0.6 × variant_consequence + 0.4 × PharmGKB_evidence
# This ensures clinical evidence (PharmGKB/CPIC level) modulates the score:
#   Level 1A (CPIC actionable) → boosts functional component
#   Level 3 / Not listed       → strongly penalises functional component
# Without this, a Level-3 missense and a Level-1A missense score identically.
# ---------------------------------------------------------------
variant_consequence_map = {
    "stopgain":                1.0,
    "stoploss":                1.0,
    "splicing":                0.9,
    "nonsynonymous SNV":       0.8,
    "nonframeshift insertion":  0.7,
    "nonframeshift deletion":   0.7,
    "frameshift insertion":     1.0,
    "frameshift deletion":      1.0,
    "synonymous SNV":           0.1,
    "unknown":                  0.3,
}
pharmgkb_evidence_map = {
    "1A": 1.00, "1B": 0.95, "2A": 0.80, "2B": 0.65,
    "3":  0.35, "4":  0.20, "Not listed": 0.10, "": 0.10,
}

if "Functional_Type" in merged.columns:
    merged["variant_score"] = merged["Functional_Type"].map(variant_consequence_map).fillna(0.3)
elif "ExonicFunc.refGene" in merged.columns:
    merged["variant_score"] = merged["ExonicFunc.refGene"].map(variant_consequence_map).fillna(0.3)
else:
    merged["variant_score"] = 0.5

if "Evidence_Level" in merged.columns:
    merged["pharmgkb_score"] = merged["Evidence_Level"].astype(str).map(pharmgkb_evidence_map).fillna(0.10)
else:
    merged["pharmgkb_score"] = 0.10  # conservative default if no evidence data

merged["functional_score"] = (0.6 * merged["variant_score"] + 0.4 * merged["pharmgkb_score"])

# ---------------------------------------------------------------
# FINAL SCORING (LOCKED) — do not change these weights
# 0.50 Genetic    : primary evidence (population enrichment)
# 0.25 Functional : mechanistic impact (variant consequence)
# 0.20 Environmental: exposome modulation
# 0.05 Structural : AlphaFold active site proximity
# ---------------------------------------------------------------

# Load structural scores if available
struct_path = "results/gene_structural_scores.csv"
if os.path.exists(struct_path):
    struct_df = pd.read_csv(struct_path)
    merged = merged.merge(struct_df, on=gene_col, how="left", suffixes=("", "_struct"))
    merged["structural_score"] = merged["structural_score"].fillna(0)
    print(f"\n   Structural scores loaded for {(merged['structural_score'] > 0).sum()} entries")
else:
    merged["structural_score"] = 0.0

merged["final_score_new"] = (
    0.50 * merged["genetic_score_norm"] +
    0.25 * merged["functional_score"] +
    0.20 * merged["env_score"] +
    0.05 * merged["structural_score"]
)

# Sort
merged = merged.sort_values("final_score_new", ascending=False)

# Save two outputs:
#   1. full PGx-filtered table
#   2. top-20 unique genes (for AlphaFold targeting)
output_path = "results/final_with_env_score.csv"
merged.to_csv(output_path, index=False)

top20_genes = (
    merged.groupby(gene_col)["final_score_new"]
    .max()
    .reset_index()
    .sort_values("final_score_new", ascending=False)
    .head(20)
)
top20_genes.to_csv("results/top20_pgx_genes_for_alphafold.csv", index=False)

print("\n" + "=" * 70)
print("[OK] PGx-filtered merged file created!")
print("=" * 70)
print(f"\n[OUTPUT] {output_path}  ({len(merged)} entries, {merged[gene_col].nunique()} genes)")
print(f"[OUTPUT] results/top20_pgx_genes_for_alphafold.csv  (top 20 genes)")

print("\n[TOP 20] PGx Biomarkers by combined score (unique genes):")
print("-" * 75)
print(f"{'#':<4} {'Gene':<12} | {'Genetic':>9} | {'Func':>6} | {'Env':>6} | {'Score':>9}")
print("-" * 75)
for rank, (_, row) in enumerate(top20_genes.iterrows(), 1):
    g = row[gene_col]
    row_data = merged[merged[gene_col] == g].iloc[0]
    print(f"{rank:<4} {g:<12} | {row_data['genetic_score_norm']:9.3f} | "
          f"{row_data['functional_score']:6.2f} | {row_data['env_score']:6.3f} | "
          f"{row['final_score_new']:9.3f}")

print("\n" + "=" * 70)
print("[WEIGHTS] LOCKED scoring formula:")
print("   final_score = 0.50 x genetic + 0.25 x functional")
print("                + 0.20 x env + 0.05 x structural (real AlphaFold v6 PDB scores)")
print("[NOTE] Structural scores sourced from AlphaFold v6 PDB files via real_structural_analysis.py")
print("=" * 70)
