# -*- coding: utf-8 -*-
"""
Convergent Evidence Table: Genetic + Environmental + Structural
================================================================
Connects all three evidence layers for each top pharmacogene.

For each gene:
  - Genetic layer  : Indian enrichment, allele frequency, fold change
  - Environmental  : key exposures, mechanisms, env_score
  - Structural     : variant position, domain, structural impact

Output: results/convergent_evidence_table.csv
"""

import pandas as pd
import os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 70)
print("[CONVERGENT] 3-Layer Evidence Integration")
print("=" * 70)

# ---------------------------------------------------------------
# Load all three layers
# ---------------------------------------------------------------
merged   = pd.read_csv("results/final_with_env_score.csv")
env_df   = pd.read_csv("results/gene_env_scores.csv")
struct_df = pd.read_csv("results/structural_interpretation.csv")
exposome = pd.read_csv("data/exposome.csv")

# ---------------------------------------------------------------
# Genetic layer: best variant per gene
# ---------------------------------------------------------------
print("\n[GENETIC] Extracting best variant per gene...")
genetic = (
    merged
    .sort_values("final_score_new", ascending=False)
    .groupby("Gene")
    .first()
    .reset_index()
)[["Gene", "variant_id", "Indian_AF", "Global_AF_nonSAS",
   "Fold_Change", "Enrichment_Class", "FDR",
   "Functional_Type", "genetic_score_norm", "env_score", "final_score_new"]]

print(f"   Genes with genetic data: {len(genetic)}")

# ---------------------------------------------------------------
# Environmental layer: key exposures per gene
# ---------------------------------------------------------------
print("[ENV] Summarising exposures per gene...")
env_summary = (
    exposome.groupby("gene")
    .agg(
        n_exposures   = ("exposure",   "nunique"),
        n_mechanisms  = ("mechanism",  "nunique"),
        exposures_list = ("exposure",  lambda x: " | ".join(sorted(x.unique()))),
        mechanisms_list = ("mechanism", lambda x: " | ".join(sorted(x.unique()))),
        drugs_affected  = ("drug",     lambda x: " | ".join(sorted(x.unique())[:5])),
    )
    .reset_index()
    .rename(columns={"gene": "Gene"})
)

# Merge env_score
env_summary = env_summary.merge(
    env_df.rename(columns={"gene": "Gene"})[["Gene", "env_score"]],
    on="Gene", how="left"
)

# ---------------------------------------------------------------
# Merge all three layers
# ---------------------------------------------------------------
conv = genetic.merge(env_summary, on="Gene", how="left", suffixes=("", "_env"))
conv = conv.merge(
    struct_df[["Gene", "Key_Variant", "Variant_Position", "Domain_Region",
               "Active_Site", "Proximity_to_Active_Site",
               "Structural_Impact", "Env_Amplification", "structural_score", "Confidence"]],
    on="Gene", how="left"
)

# ---------------------------------------------------------------
# Compute quantitative convergence score (0-3):
#   +1 if genetic_score_norm > 0.1  (variant has meaningful genetic signal)
#   +1 if env_score         > 0.2   (gene has substantial exposome burden)
#   +1 if structural_score  > 0.5   (variant has functional structural impact)
#
# Convergence_Score  -> Convergence_Label
#        3           ->  HIGH   (all 3 independent layers agree)
#        2           ->  MEDIUM (2 layers agree)
#        1           ->  LOW    (genetic signal only)
#        0           ->  NONE
# ---------------------------------------------------------------
GENETIC_THRESH    = 0.10
ENV_THRESH        = 0.20
STRUCTURAL_THRESH = 0.50

_conv_labels = {3: "HIGH", 2: "MEDIUM", 1: "LOW", 0: "NONE"}

def convergence_score(row):
    env_val    = row.get("env_score_env", row.get("env_score", 0)) or 0
    struct_val = row.get("structural_score", 0) or 0
    gen_val    = row.get("genetic_score_norm", 0) or 0
    score = (int(gen_val    > GENETIC_THRESH)    +
             int(env_val    > ENV_THRESH)         +
             int(struct_val > STRUCTURAL_THRESH))
    return score

conv["Convergence_Score"] = conv.apply(convergence_score, axis=1)
conv["Convergence_Level"] = conv["Convergence_Score"].map(_conv_labels)

print(f"\n[THRESHOLDS] genetic>{GENETIC_THRESH}  env>{ENV_THRESH}  structural>{STRUCTURAL_THRESH}")
print("[CONVERGENCE DISTRIBUTION]")
print(conv.groupby(["Convergence_Score", "Convergence_Level"]).size().reset_index(name="n_genes").to_string(index=False))

# Tidy up column names
env_score_col = "env_score_env" if "env_score_env" in conv.columns else "env_score"

output_cols = [
    "Gene", "Convergence_Score", "Convergence_Level",
    # Genetic
    "variant_id", "Indian_AF", "Global_AF_nonSAS", "Fold_Change",
    "Enrichment_Class", "FDR", "Functional_Type", "genetic_score_norm",
    # Environmental
    env_score_col, "n_exposures", "n_mechanisms", "exposures_list",
    "mechanisms_list", "drugs_affected",
    # Structural
    "Key_Variant", "Variant_Position", "Domain_Region",
    "Proximity_to_Active_Site", "Structural_Impact",
    "Env_Amplification", "structural_score", "Confidence",
    # Combined
    "final_score_new",
]
output_cols = [c for c in output_cols if c in conv.columns]
conv = conv[output_cols].sort_values("final_score_new", ascending=False)

conv.to_csv("results/convergent_evidence_table.csv", index=False)

# ---------------------------------------------------------------
# Print 3-layer summary for top genes
# ---------------------------------------------------------------
print("\n" + "=" * 70)
print("THREE-LAYER CONVERGENT EVIDENCE — TOP PHARMACOGENES")
print("=" * 70)

focus_genes = ["CYP2D6", "SLCO1B1", "CYP2E1", "CYP1A2", "CYP2C19",
               "ABCB1", "ABCG2", "CYP2C9", "UGT1A1", "NAT2",
               "DPYD", "TPMT", "VKORC1", "CYP3A4"]

for gene in focus_genes:
    row = conv[conv["Gene"] == gene]
    if row.empty:
        continue
    row = row.iloc[0]

    env_s   = row.get(env_score_col, 0)
    struct_s = row.get("structural_score", 0)
    gen_s    = row.get("genetic_score_norm", 0)

    print(f"\n{'='*65}")
    print(f"  GENE: {gene}  |  Convergence: {row.get('Convergence_Level','?')}  (score={row.get('Convergence_Score',0)}/3)")
    print(f"{'='*65}")
    print(f"  [GENETIC]")
    print(f"    Variant     : {row.get('variant_id', '?')}")
    print(f"    Indian AF   : {row.get('Indian_AF', '?'):.4f}" if pd.notna(row.get('Indian_AF')) else "    Indian AF   : ?")
    print(f"    Enrichment  : {row.get('Enrichment_Class', '?')}")
    print(f"    Genetic Score: {gen_s:.3f}")
    print(f"  [ENVIRONMENTAL]")
    print(f"    Env Score   : {env_s:.3f}")
    print(f"    Exposures   : {row.get('exposures_list', 'none')}")
    print(f"    Mechanisms  : {row.get('mechanisms_list', 'none')}")
    print(f"  [STRUCTURAL]")
    print(f"    Key Variant : {row.get('Key_Variant', 'see AlphaFold')}")
    print(f"    Domain      : {row.get('Domain_Region', '?')}")
    print(f"    Impact      : {row.get('Proximity_to_Active_Site', '?')}")
    print(f"    Struct Score: {struct_s:.2f}" if pd.notna(struct_s) else "    Struct Score: 0")
    print(f"  [CONCLUSION]")
    print(f"    {row.get('Env_Amplification', 'Environmental modulation compounds genetic vulnerability')}")
    print(f"    FINAL SCORE : {row.get('final_score_new', 0):.3f}")

print("\n" + "=" * 70)
print("[OK] Convergent evidence table saved!")
print(f"[OUTPUT] results/convergent_evidence_table.csv ({len(conv)} genes)")
print("=" * 70)
