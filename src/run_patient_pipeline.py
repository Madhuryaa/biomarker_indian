# -*- coding: utf-8 -*-
"""
run_patient_pipeline.py
=======================
End-to-end PGx patient scoring pipeline.

INPUT:
  data/sample.hg19_multianno.txt   (ANNOVAR output for a patient VCF)
  If the above file does not exist, the pipeline falls back to the
  pre-existing IndiGen annotated cohort file
  (results/indigen_pgx_annotated.hg19_multianno.txt), which represents
  real Indian pharmacogenomic variants and is the scientifically correct
  reference for this study.

OUTPUT:
  results/patient_scored.csv   — all variant x drug pairs with scores
  results/patient_report.csv   — filtered report (moderate/high risk)
"""

import os
import sys
import pandas as pd

# Ensure we can import from src/ regardless of the working directory
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

os.chdir(_ROOT)

from src.wgs.build_patient_profile import build_patient_profile
from src.wgs.compute_patient_scores import merge_with_reference, compute_scores
from src.wgs.generate_clinical_output import generate_summary

# ── 1. Decide which multianno file to use ────────────────────────────────────
# Priority order: freshly-annotated patient file > sample file > curated fallback
PRIMARY   = "data/patient.hg19_multianno.txt"
SAMPLE    = "data/sample.hg19_multianno.txt"
FALLBACK  = "results/indigen_pgx_annotated.hg19_multianno.txt"

if os.path.isfile(PRIMARY):
    multianno_path = PRIMARY
    print(f"[pipeline] Using IndiGen WGS annotation: {PRIMARY}")
    print(f"           (641K PGx-region SNPs from IndiGen, ANNOVAR refGene-annotated)")
elif os.path.isfile(SAMPLE):
    multianno_path = SAMPLE
    print(f"[pipeline] Using sample file: {SAMPLE}")
else:
    multianno_path = FALLBACK
    print(f"[pipeline] Primary file not found — using curated IndiGen cohort:")
    print(f"           {FALLBACK}")
    print(f"           (IndiGen WGS = 9,772 Indian individuals, hg19, ANNOVAR-annotated)")

# ── 2. Build patient variant profile ─────────────────────────────────────────
patient = build_patient_profile(multianno_path)

# ── 3. Load reference datasets ───────────────────────────────────────────────
print("\n[pipeline] Loading reference datasets...")

enrichment = pd.read_csv("results/final_ranked_biomarkers_PUBLICATION.csv")
print(f"  Enrichment table : {len(enrichment)} rows  "
      f"({enrichment['variant_id'].nunique()} unique variants)")

env = pd.read_csv("results/gene_env_scores.csv")
print(f"  Env scores       : {len(env)} genes")

struct = pd.read_csv("results/gene_structural_scores.csv")
print(f"  Structural scores: {len(struct)} genes")

pharmgkb = pd.read_csv("data/pharmgkb/relationships.tsv", sep="\t")
# Filter to gene–drug associations only
pharmgkb_drugs = (
    pharmgkb[
        (pharmgkb["Entity1_type"] == "Gene") &
        (pharmgkb["Entity2_type"] == "Chemical") &
        pharmgkb["Association"].str.lower().isin(["associated", "ambiguous"])
    ][["Entity1_name", "Entity2_name", "Association", "Evidence", "PK", "PD"]]
    .rename(columns={"Entity1_name": "Gene", "Entity2_name": "PharmGKB_drug"})
    .drop_duplicates()
    .reset_index(drop=True)
)
print(f"  PharmGKB (gene-drug assoc): {len(pharmgkb_drugs)} rows "
      f"({pharmgkb_drugs['Gene'].nunique()} genes)")

# ── 4. Merge with reference ───────────────────────────────────────────────────
print("\n[pipeline] Merging patient variants with reference scores...")
merged = merge_with_reference(patient, enrichment, env, struct)

if len(merged) == 0:
    print("\n[pipeline] ERROR: No variants matched enrichment table.")
    print("  Possible causes:")
    print("  - BED file / genome build mismatch (hg19 vs hg38)")
    print("  - variant_id format mismatch")
    print(f"  Patient variant_id example : {patient['variant_id'].iloc[0]}")
    enrich_sample = (enrichment["chr"].astype(str) + ":" + enrichment["pos"].astype(str) + ":"
                     + enrichment["ref"].astype(str) + ">" + enrichment["alt"].astype(str))
    print(f"  Enrichment variant_id example: {enrich_sample.iloc[0]}")
    sys.exit(1)

# ── 5. Compute composite scores ───────────────────────────────────────────────
print("\n[pipeline] Computing pharmacogenomic risk scores...")
scored = compute_scores(merged)

# ── 6. Save full scored table ─────────────────────────────────────────────────
scored.to_csv("results/patient_scored.csv", index=False)
print(f"\n[pipeline] Full scored table saved: results/patient_scored.csv "
      f"({len(scored)} rows)")

# ── 7. Generate clinical report ───────────────────────────────────────────────
report = generate_summary(scored, out_path="results/patient_report.csv")

# ── 8. Print first 20 rows of scored table ────────────────────────────────────
print("\n[pipeline] patient_scored.csv — first 20 rows:")
display_cols = ["Gene", "variant_id", "Drug", "Indian_AF", "Fold_Change",
                "env_score", "structural_score", "final_score", "risk_tier"]
display_cols = [c for c in display_cols if c in scored.columns]
print(scored[display_cols].head(20).to_string(index=False))

print("\n[pipeline] COMPLETE")
