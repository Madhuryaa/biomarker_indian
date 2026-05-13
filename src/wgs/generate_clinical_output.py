# -*- coding: utf-8 -*-
"""
generate_clinical_output.py
===========================
Takes the fully scored patient DataFrame and produces:
  1. results/patient_report.csv   – high/moderate risk variants with drug impact
  2. A formatted summary printed to stdout for immediate review
"""

import pandas as pd
import os


_REPORT_COLS = [
    "Gene", "variant_id", "Drug", "Evidence_Level",
    "Enrichment_Class", "Indian_AF", "Fold_Change",
    "env_score", "structural_score", "final_score", "risk_tier",
    "ExonicFunc", "AAChange",
]


def generate_summary(df: pd.DataFrame, out_path: str = "results/patient_report.csv") -> pd.DataFrame:
    """
    Filter and format high-confidence pharmacogenomic findings.

    Parameters
    ----------
    df       : scored DataFrame from compute_scores()
    out_path : where to write the clinical report CSV

    Returns
    -------
    pd.DataFrame  filtered and sorted report
    """
    # Keep moderate-risk and above
    report = df[df["final_score"] >= 0.45].copy()

    # Select only the columns that exist in df
    cols = [c for c in _REPORT_COLS if c in report.columns]
    report = report[cols]

    # De-duplicate: one row per (variant, drug) – already sorted by final_score desc
    report = report.drop_duplicates(subset=["variant_id", "Drug"]).reset_index(drop=True)

    os.makedirs(os.path.dirname(out_path) if os.path.dirname(out_path) else ".", exist_ok=True)
    report.to_csv(out_path, index=False)
    print(f"\n[generate_summary] Report written: {out_path}  ({len(report)} findings)")

    # ── Pretty-print top 10 to console ──────────────────────────────────────
    print("\n" + "=" * 80)
    print("  PATIENT PHARMACOGENOMIC RISK REPORT  —  TOP FINDINGS")
    print("=" * 80)
    print(f"{'Gene':<12} {'Variant':<22} {'Drug':<28} {'Score':>6}  {'Risk'}")
    print("-" * 80)
    for _, row in report.head(20).iterrows():
        gene    = str(row.get("Gene", ""))[:11]
        var     = str(row.get("variant_id", ""))[:21]
        drug    = str(row.get("Drug", ""))[:27]
        score   = f"{row.get('final_score', 0):.4f}"
        tier    = str(row.get("risk_tier", ""))
        print(f"{gene:<12} {var:<22} {drug:<28} {score:>6}  {tier}")
    print("=" * 80 + "\n")

    return report
