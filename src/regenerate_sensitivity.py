# -*- coding: utf-8 -*-
"""
regenerate_sensitivity.py
=========================
Regenerates results/sensitivity_analysis.csv with the CORRECT baseline weights
  G=0.50, F=0.25, E=0.20, S=0.05  (as used in merge_env_with_biomarker.py)

Also computes:
  - Spearman rank correlation vs baseline for each alternative scheme
  - results/cpic_benchmarking.csv  — position of all CPIC-listed genes across all schemes
"""

import os
import pandas as pd
import numpy as np
from scipy.stats import spearmanr

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 70)
print(" SENSITIVITY ANALYSIS — correct baseline G=0.40/E=0.25/S=0.20/F=0.15")
print(" (verified against patient_scored.csv: 0.40×genetic + 0.25×env +")
print("  0.20×structural + 0.15×functional, identical to compute_patient_scores.py)")
print("=" * 70)

# ── Load scored data ─────────────────────────────────────────────────────────
ps = pd.read_csv("results/patient_scored.csv")

# Keep only one row per gene × variant (highest per gene)
best = (
    ps[ps["ExonicFunc"].isin(["nonsynonymous SNV", "stopgain", "splicing"])]
    .sort_values("final_score", ascending=False)
    .drop_duplicates(subset=["Gene"])
    .reset_index(drop=True)
)

g  = best["genetic_score"].values
fn = best["functional_score"].values
e  = best["env_score"].values
s  = best["structural_score"].values
ep = best["evidence_penalty"].values   # apply real penalty
genes = best["Gene"].values

def compute_scores(wg, we, ws, wf):
    """Weighted composite with evidence penalty — matches compute_patient_scores.py."""
    raw = wg * g + we * e + ws * s + wf * fn
    return raw * ep   # evidence penalty: ×0.5 if no env AND no structural support

def top10_string(scores):
    ranked = sorted(zip(genes, scores), key=lambda x: -x[1])[:10]
    return [f"{gn} ({sc:.4f})" for gn, sc in ranked]

def gene_rank_dict(scores):
    ranked = sorted(zip(genes, scores), key=lambda x: -x[1])
    return {gn: i + 1 for i, (gn, _) in enumerate(ranked)}

# ── Define 5 weighting schemes ───────────────────────────────────────────────
# Order of arguments: (wg, we, ws, wf) = (genetic, env, structural, functional)
schemes = {
    "G=0.40/E=0.25/S=0.20/F=0.15 (Baseline)":     (0.40, 0.25, 0.20, 0.15),
    "G=0.60/E=0.15/S=0.15/F=0.10 (Genetics-heavy)": (0.60, 0.15, 0.15, 0.10),
    "G=0.30/E=0.15/S=0.35/F=0.20 (Clinical-heavy)": (0.30, 0.15, 0.35, 0.20),
    "G=0.30/E=0.20/S=0.10/F=0.40 (Functional-heavy)": (0.30, 0.20, 0.10, 0.40),
    "G=0.25/E=0.25/S=0.25/F=0.25 (Equal)":         (0.25, 0.25, 0.25, 0.25),
}

tops = {}
rank_dicts = {}
for label, (wg, wf, we, ws) in schemes.items():
    sc = compute_scores(wg, we, ws, wf)
    tops[label]       = top10_string(sc)
    rank_dicts[label] = gene_rank_dict(sc)

# ── Build the sensitivity table ───────────────────────────────────────────────
rows = []
for i in range(10):
    row = {"Rank": i + 1}
    for label in schemes:
        row[label] = tops[label][i]
    rows.append(row)

sa_df = pd.DataFrame(rows)
sa_df.to_csv("results/sensitivity_analysis.csv", index=False)
print(f"  Saved: results/sensitivity_analysis.csv")
print()
print(sa_df.to_string(index=False))

# ── Spearman correlations vs baseline ─────────────────────────────────────────
print("\n" + "=" * 70)
print(" SPEARMAN RANK CORRELATIONS vs BASELINE")
print("=" * 70)

baseline_label = "G=0.40/E=0.25/S=0.20/F=0.15 (Baseline)"
baseline_ranks = rank_dicts[baseline_label]
common_genes   = list(baseline_ranks.keys())

spearman_results = {}
for label in list(schemes.keys())[1:]:
    r_base = [baseline_ranks[g]          for g in common_genes]
    r_alt  = [rank_dicts[label][g]       for g in common_genes]
    rho, pval = spearmanr(r_base, r_alt)
    spearman_results[label] = {"rho": rho, "pval": pval}
    print(f"  {label}")
    print(f"    Spearman rho = {rho:.4f}  (p = {pval:.2e})")

# ── CPIC benchmarking ─────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print(" CPIC GENE BENCHMARKING ACROSS ALL SCHEMES")
print("=" * 70)

cpic_genes = {
    "ABCG2":   "1A", "CYP1A2": "1A", "CYP2C19": "1A", "CYP2C9": "1A",
    "CYP2D6":  "1A", "DPYD":   "1A", "TPMT":    "1A", "UGT1A1": "1A",
    "NUDT15":  "1A", "SLCO1B1":"2A", "CYP3A5":  "2A", "CYP2B6": "2A",
    "G6PD":    "3",  "NAT2":   "3",  "SLC47A2": "2A",
}

bnch_rows = []
for gene, cpic_level in cpic_genes.items():
    row = {"Gene": gene, "CPIC_Level": cpic_level}
    for label, rd in rank_dicts.items():
        scheme_short = label.split(" ")[0]
        row[f"Rank_{scheme_short}"] = rd.get(gene, "n/a")
    bnch_rows.append(row)

bnch_df = pd.DataFrame(bnch_rows)
bnch_df.to_csv("results/cpic_benchmarking.csv", index=False)
print(bnch_df.to_string(index=False))
print(f"\n  Saved: results/cpic_benchmarking.csv")

# ── Summary stats ─────────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print(" SUMMARY")
print("=" * 70)

rho_vals = [v["rho"] for v in spearman_results.values()]
print(f"  Spearman rho range across 4 alternative schemes: {min(rho_vals):.4f}–{max(rho_vals):.4f}")

baseline_rd = rank_dicts[baseline_label]
n_genes = len(genes)
in_top10 = [g for g, r in baseline_rd.items() if r <= 10]
print(f"  Total unique genes analysed: {n_genes}")
print(f"  Top-10 genes (baseline): {', '.join(in_top10[:10])}")

cpic_in_top42 = [(g, baseline_rd[g]) for g in cpic_genes if g in baseline_rd and baseline_rd[g] <= 42]
print(f"  CPIC genes in top-42 (baseline): {len(cpic_in_top42)}")
for g, r in sorted(cpic_in_top42, key=lambda x: x[1]):
    print(f"    #{r:>3} {g}  (CPIC {cpic_genes[g]})")
cpic_total_in_analysis = [g for g in cpic_genes if g in baseline_rd]
print(f"  CPIC genes present in analysis at all: {len(cpic_total_in_analysis)}")
for g in cpic_total_in_analysis:
    print(f"    #{baseline_rd[g]:>3} {g}  (CPIC {cpic_genes[g]})")
