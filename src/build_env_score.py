# -*- coding: utf-8 -*-
"""
Environmental Score Builder for Pharmacogenomics Pipeline
=========================================================
Calculates gene-level environmental scores based on exposome data.

Scoring methodology:
- Effect weight: Based on type of gene expression/activity change
- Evidence weight: Based on database/source reliability
- Omics weight: Based on type of experimental evidence

Output: Gene-level aggregated and normalized environmental scores
"""

import pandas as pd
import json
import os

# Set working directory to project root
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 60)
print("[ENV] Environmental Score Builder")
print("=" * 60)

# Load exposome data
print("\n[DATA] Loading exposome data...")
df = pd.read_csv("data/exposome.csv")
print(f"   Loaded {len(df)} exposure-gene associations")
print(f"   Unique genes: {df['gene'].nunique()}")
print(f"   Unique exposures: {df['exposure'].nunique()}")

# Load weights configuration
print("\n[WEIGHTS] Loading weights configuration...")
with open("config/weights.json") as f:
    weights = json.load(f)

# Map weights to dataframe
print("\n[CALC] Calculating component scores...")
df["effect_score"] = df["effect"].map(weights["effect_weight"])
df["evidence_score"] = df["evidence"].map(weights["evidence_weight"])
df["omics_score"] = df["omics"].map(weights["omics_weight"])

# Fill missing values with neutral weight
df.fillna(0.5, inplace=True)

# Calculate combined row score (multiplicative model)
df["env_row_score"] = (
    df["effect_score"] *
    df["evidence_score"] *
    df["omics_score"]
)

print(f"   Row scores range: {df['env_row_score'].min():.3f} - {df['env_row_score'].max():.3f}")

# Aggregate per gene (sum of all exposure effects)
print("\n[AGG] Aggregating scores per gene...")
gene_env = df.groupby("gene")["env_row_score"].sum().reset_index()

# ---------------------------------------------------------------
# IMPROVEMENT 1: Exposure Diversity Bonus
# More unique exposure types = broader environmental impact
# Bonus: log2(n_exposures) / log2(max_exposures), scaled 0-1
# ---------------------------------------------------------------
import math
exposure_diversity = (
    df.groupby("gene")["exposure"]
    .nunique()
    .reset_index()
    .rename(columns={"exposure": "n_exposures"})
)
gene_env = gene_env.merge(exposure_diversity, on="gene", how="left")
max_exp = gene_env["n_exposures"].max()
gene_env["exposure_diversity"] = gene_env["n_exposures"].apply(
    lambda x: math.log2(x + 1) / math.log2(max_exp + 1)
)

# ---------------------------------------------------------------
# IMPROVEMENT 2: Mechanism Diversity Bonus
# Different mechanisms (AhR, ROS, transporter inhibition, etc.)
# = stronger multi-pathway evidence
# ---------------------------------------------------------------
mechanism_diversity = (
    df.groupby("gene")["mechanism"]
    .nunique()
    .reset_index()
    .rename(columns={"mechanism": "n_mechanisms"})
)
gene_env = gene_env.merge(mechanism_diversity, on="gene", how="left")
max_mech = gene_env["n_mechanisms"].max()
gene_env["mechanism_diversity"] = gene_env["n_mechanisms"].apply(
    lambda x: math.log2(x + 1) / math.log2(max_mech + 1)
)

# ---------------------------------------------------------------
# COMBINED RAW SCORE:
# base_score * (1 + 0.25*exposure_diversity + 0.25*mechanism_diversity)
# Diversity bonuses add up to 50% on top of base score
# ---------------------------------------------------------------
gene_env["env_row_score_enriched"] = (
    gene_env["env_row_score"] *
    (1 + 0.25 * gene_env["exposure_diversity"] + 0.25 * gene_env["mechanism_diversity"])
)

print(f"   Exposure diversity range: {gene_env['n_exposures'].min()} - {gene_env['n_exposures'].max()} unique exposures")
print(f"   Mechanism diversity range: {gene_env['n_mechanisms'].min()} - {gene_env['n_mechanisms'].max()} unique mechanisms")

# Normalize enriched score to 0-1 scale
gene_env["env_score"] = (
    gene_env["env_row_score_enriched"] - gene_env["env_row_score_enriched"].min()
) / (
    gene_env["env_row_score_enriched"].max() - gene_env["env_row_score_enriched"].min()
)

# Sort by score
gene_env = gene_env.sort_values("env_score", ascending=False)

# Keep clean output columns
output_cols = ["gene", "env_row_score", "n_exposures", "n_mechanisms",
               "exposure_diversity", "mechanism_diversity",
               "env_row_score_enriched", "env_score"]
gene_env_out = gene_env[output_cols]

# Save results
output_path = "results/gene_env_scores.csv"
gene_env_out.to_csv(output_path, index=False)

print("\n" + "=" * 60)
print("[OK] Environmental scores generated successfully!")
print("=" * 60)
print(f"\n[OUTPUT] Saved to: {output_path}")
print(f"   Total genes scored: {len(gene_env)}")

print("\n[TOP 10] Top 10 genes by environmental score (with diversity):")
print("-" * 75)
print(f"   {'Gene':<12} | {'Env Score':>9} | {'Exposures':>9} | {'Mechanisms':>10} | {'Exp Div':>7} | {'Mech Div':>8}")
print("-" * 75)
for i, row in gene_env.head(10).iterrows():
    print(f"   {row['gene']:<12} | {row['env_score']:9.3f} | {int(row['n_exposures']):9d} | "
          f"{int(row['n_mechanisms']):10d} | {row['exposure_diversity']:7.3f} | {row['mechanism_diversity']:8.3f}")

print("\n[METHOD NOTE]")
print("  Environmental scores computed by integrating exposure-gene associations")
print("  weighted by effect direction, evidence source, and omics support,")
print("  with diversity bonuses for breadth of exposure types and mechanisms,")
print("  followed by normalization at the gene level.")
print("\n" + "=" * 60)
