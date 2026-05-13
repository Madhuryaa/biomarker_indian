# -*- coding: utf-8 -*-
"""
Step 2: Before vs After Ranking Analysis
=========================================
Compares gene rankings BEFORE (genetics only) and AFTER (genetics + env)
exposome integration to show impact of environmental modulation.

Output:
  - results/before_after_ranking.csv
  - figures/before_after_ranking.png (lollipop/bump chart)
"""

import pandas as pd
import os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 70)
print("STEP 2: BEFORE vs AFTER RANKING ANALYSIS")
print("=" * 70)

# ---------------------------------------------------------------
# Load data
# ---------------------------------------------------------------
old = pd.read_csv("data/final_ranked_biomarkers_PUBLICATION.csv")
new = pd.read_csv("results/final_with_env_score.csv")
env = pd.read_csv("results/gene_env_scores.csv")

# Get gene-level rank (old) - use max Final_Score per gene
old_gene_score = (
    old.groupby("Gene")["Final_Score"]
    .max()
    .reset_index()
    .sort_values("Final_Score", ascending=False)
    .reset_index(drop=True)
)
old_gene_score["Old_Rank"] = old_gene_score.index + 1

# Get gene-level rank (new)
new_gene_score = (
    new.groupby("Gene")["final_score_new"]
    .max()
    .reset_index()
    .sort_values("final_score_new", ascending=False)
    .reset_index(drop=True)
)
new_gene_score["New_Rank"] = new_gene_score.index + 1

# Merge old + new ranks
merged = old_gene_score[["Gene", "Final_Score", "Old_Rank"]].merge(
    new_gene_score[["Gene", "final_score_new", "New_Rank"]],
    on="Gene", how="inner"
)

# Add env score
merged = merged.merge(env[["gene", "env_score"]], left_on="Gene", right_on="gene", how="left")
merged["env_score"] = merged["env_score"].fillna(0)
merged = merged.drop(columns=["gene"])

# Calculate rank change
merged["Rank_Change"] = merged["Old_Rank"] - merged["New_Rank"]
merged["Direction"] = merged["Rank_Change"].apply(
    lambda x: "UP" if x > 0 else ("DOWN" if x < 0 else "UNCHANGED")
)

# Reason for change (curated for all genes with meaningful env scores).
# Covers every gene with env_score > 0 in gene_env_scores.csv.
reason_map = {
    # Level 1A / established high-evidence genes
    "SLCO1B1":  "Heavy metals, air pollution inhibit OATP1B1 transporter (env_score 0.83)",
    "CYP2D6":   "Pesticide exposure modulates CYP2D6 enzyme activity (env_score 1.00)",
    "CYP2E1":   "Alcohol + smoking strongly induce CYP2E1 expression (env_score 1.00)",
    "CYP1A2":   "Smoking is strongest inducer via AhR pathway (env_score 1.00)",
    "ABCG2":    "Air pollution oxidative stress degrades ABCG2 surface expression (env_score 0.83)",
    "ABCB1":    "Smoking induces P-glycoprotein / ABCB1 expression (env_score 0.67)",
    # Level 2A / 2B
    "SLC47A2":  "Heavy metals inhibit MATE2-K renal transporter (env_score 0.50)",
    "CYP11B2":  "PM2.5/air pollution stress on aldosterone synthase pathway (env_score 0.50)",
    "LPA":      "Moderate env exposure modulates LPA lipoprotein pathway (env_score 0.33)",
    # Level 3 discovery candidates
    "MME":      "Heavy metals chelate MME zinc active site; tobacco reduces expression (env_score 0.33)",
    "OASL":     "Air pollution modulates innate antiviral OAS-like response (env_score 0.25)",
    "PTPRD":    "Mild env exposure via oxidative stress signalling (env_score 0.25)",
    "RHBDF2":   "Mild env exposure via inflammatory cytokine modulation (env_score 0.25)",
    "DROSHA":   "Weak env support — minimal documented environmental modulation (env_score 0.17)",
    "DOCK8":    "Weak env support — minimal documented environmental modulation (env_score 0.17)",
    "PLEKHH2":  "Weak env support — minimal documented environmental modulation (env_score 0.17)",
    "CFAP44":   "Weak env support — minimal documented environmental modulation (env_score 0.17)",
    "NUMA1":    "Weak env support — minimal documented environmental modulation (env_score 0.17)",
    "PDIA2":    "Weak env support — minimal documented environmental modulation (env_score 0.17)",
    "ASPH":     "Weak env support — minimal documented environmental modulation (env_score 0.17)",
    "ASTN2":    "Weak env support — minimal documented environmental modulation (env_score 0.17)",
    # Other PGx genes with env evidence
    "NAT2":     "Heavy metals + alcohol increase NAT2 oxidative burden; reduce acetylation (env_score 0.75)",
    "CYP3A4":   "Diet phytochemicals + alcohol continuously modulate CYP3A4 via PXR/CAR (env_score 0.75)",
    "ABCA1":    "Air pollution and phytochemicals affect ABCA1 cholesterol efflux (env_score 0.42)",
    "ADRB2":    "Tobacco/catecholamine environment modulates beta-2-adrenergic signalling (env_score 0.42)",
    "CACNA1C":  "Heavy metal modulation of L-type calcium channel (env_score 0.42)",
    "CYP1A1":   "Pesticide exposure activates AhR -> CYP1A1 induction (env_score 0.42)",
    "DPYD":     "Pesticide/metal exposure inhibits DPYD -> fluorouracil toxicity risk (env_score 0.42)",
    "F12":      "Environmental modulation of coagulation contact pathway (env_score 0.42)",
    "FMO1":     "Tobacco smoke/pesticide modulates FMO1 N-oxidation activity (env_score 0.42)",
    "MTOR":     "PM2.5/air pollution activates mTOR oxidative stress signalling (env_score 0.50)",
    "POLG":     "Pesticide/heavy metal mitochondrial oxidative stress (env_score 0.42)",
    "POR":      "Pesticide/phytochemical modulation of cytochrome P450 reductase (env_score 0.42)",
    "PDE4D":    "Tobacco smoke induces PDE4D expression via cAMP signalling (env_score 0.42)",
    "SLC22A6":  "Heavy metals/phytochemicals modulate OAT1 organic anion transporter (env_score 0.42)",
    "SLCO2B1":  "Air pollution and phytochemicals affect OATP2B1 transporter (env_score 0.42)",
    "CYP2A13":  "Tobacco/smoke induction of CYP2A13 (env_score 0.33)",
    "CYP2C19":  "Heavy metals inhibit CYP2C19 -> reduced clopidogrel activation (env_score 0.58)",
    "CYP2C9":   "Tobacco/pesticide modulation of CYP2C9 warfarin metabolism (env_score 0.58)",
    "ITPA":     "Tobacco smoke ROS oxidises ITP pool; amplifies nucleotide imbalance (env_score 0.33)",
    "KCNQ1":    "Heavy metal/PM2.5 cardiac channel electrolyte modulation (env_score 0.50)",
    "LDLR":     "Dietary phytochemicals and air pollution affect LDLR expression (env_score 0.58)",
    "MTRR":     "Alcohol + folate deficiency deplete cobalamin; amplifies MTRR deficiency (env_score 0.50)",
    "SLC6A4":   "Tobacco smoke modulates serotonin transporter expression (env_score 0.58)",
    "TH":       "Heavy metals inhibit tyrosine hydroxylase catecholamine synthesis (env_score 0.42)",
    "TLR4":     "Heavy metal/PM2.5 innate immune TLR4 modulation (env_score 0.42)",
    "VKORC1":   "Dietary vitamin K variability + smoking alter warfarin sensitivity (env_score 0.50)",
    "VDR":      "Heavy metal/air pollution modulates VDR vitamin D signalling (env_score 0.58)",
    "XDH":      "Oxidative stress environment modulates XDH purine catabolism (env_score 0.50)",
    "TYMS":     "Dietary folate depletion amplifies TYMS-related fluorouracil sensitivity (env_score 0.58)",
    "TYMSOS":   "Dietary folate depletion amplifies TYMS-related fluorouracil sensitivity (env_score 0.58)",
    "ANGPTL7":  "PM2.5/air pollution activates ANGPTL7 signalling pathway (env_score 0.50)",
    "MAPK3":    "Air pollution/tobacco PAHs activate Ras-ERK1/2 MAPK3 signalling (env_score 0.50)",
    "SCN2A":    "Environmental oxidative stress modulates sodium channel gating (env_score 0.33)",
    "APOC3":    "Dietary phytochemicals modulate APOC3 lipid homeostasis (env_score 0.33)",
    "ADRA1A":   "Catecholamine/tobacco environment modulates alpha-1A adrenergic signalling (env_score 0.33)",
    "ADRA2A":   "Catecholamine/tobacco environment modulates alpha-2A adrenergic signalling (env_score 0.33)",
    "TNFRSF11A":"Heavy metal/PM2.5 modulates RANK signalling (env_score 0.33)",
    "THBD":     "Air pollution and heavy metals modulate thrombomodulin coagulation (env_score 0.33)",
    "PYGL":     "Environmental metabolic stress modulates hepatic glycogen phosphorylase (env_score 0.33)",
    "NOS1AP":   "PM2.5 oxidative stress modulates neuronal NOS adaptor signalling (env_score 0.33)",
    "GNMT":     "Methyl-donor dietary phytochemicals modulate glycine methyltransferase (env_score 0.33)",
    "FOLH1":    "Dietary phytochemicals modulate PSMA/folate hydrolase activity (env_score 0.33)",
    "ATIC":     "Folate pathway cofactor modulated by environmental phytochemicals (env_score 0.33)",
    "CYP3A5":   "Tobacco smoke modulates CYP3A5 tacrolimus metabolism (env_score 0.33)",
}
merged["Reason_for_Change"] = merged["Gene"].map(reason_map).fillna("No significant env exposure in dataset")

# Sort by new rank
merged = merged.sort_values("New_Rank")

# Save
merged.to_csv("results/before_after_ranking.csv", index=False)

# ---------------------------------------------------------------
# Print comparison table (top 30)
# ---------------------------------------------------------------
top30 = merged.head(30)

print("\nBEFORE vs AFTER: Top 30 Genes")
print("-" * 90)
print(f"{'Gene':<12} | {'Old Rank':>8} | {'New Rank':>8} | {'Change':>7} | {'Dir':<9} | Env Score")
print("-" * 90)

for _, row in top30.iterrows():
    change_str = f"+{int(row['Rank_Change'])}" if row['Rank_Change'] > 0 else str(int(row['Rank_Change']))
    dir_marker = "[UP]  " if row["Direction"] == "UP" else ("[DOWN]" if row["Direction"] == "DOWN" else "[----]")
    print(f"{row['Gene']:<12} | {int(row['Old_Rank']):>8} | {int(row['New_Rank']):>8} | "
          f"{change_str:>7} | {dir_marker:<9} | {row['env_score']:.3f}")

# ---------------------------------------------------------------
# Print biggest movers
# ---------------------------------------------------------------
print("\n" + "=" * 70)
print("BIGGEST RANK IMPROVEMENTS (Multi-Score Integration — genetics + pharmacogene evidence + env):")
print("-" * 70)
top_movers = merged[merged["Direction"] == "UP"].sort_values("Rank_Change", ascending=False).head(10)
for _, row in top_movers.iterrows():
    print(f"  {row['Gene']:<12}  Rank {int(row['Old_Rank'])} -> {int(row['New_Rank'])}"
          f"  (+{int(row['Rank_Change'])} positions)")
    print(f"             Reason: {row['Reason_for_Change']}")

print("\n" + "=" * 70)
print("[OK] Before/After table saved to: results/before_after_ranking.csv")
print("=" * 70)
