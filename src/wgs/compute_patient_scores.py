# -*- coding: utf-8 -*-
"""
compute_patient_scores.py
=========================
Merges per-variant patient data with the Indian PGx reference tables
(enrichment, environmental, structural) and computes a composite
pharmacogenomic risk score for each variant/drug pair.

Scoring formula (0–1 scale):
    final_score = 0.40 * genetic_score
                + 0.25 * env_score_norm
                + 0.20 * structural_score_norm
                + 0.15 * functional_score

Where:
    genetic_score     = log10(min(Fold_Change, 100) + 1) normalised to [0, 1]
                        Fold_Change is capped at 100 to prevent extreme values
                        dominating the ranking (Fix 2)
    env_score_norm    = env_score from gene_env_scores.csv (already [0, 1])
    structural_score_norm = structural_score from gene_structural_scores.csv
    functional_score  = 1.0 if nonsynonymous, 0.5 if splicing/UTR, 0.0 otherwise

Additional rules:
    Fix 1 — evidence penalty: if both env_score == 0 and structural_score == 0,
             final_score is multiplied by 0.5 (genetic-only signal penalised)
    Fix 3 — biological filter: only exonic or splicing variants are scored;
             intronic/intergenic variants are dropped before scoring
"""

import pandas as pd
import numpy as np
import os


def _norm01(series: pd.Series) -> pd.Series:
    """Min-max normalise a numeric series to [0, 1]."""
    mn, mx = series.min(), series.max()
    if mx == mn:
        return pd.Series(np.zeros(len(series)), index=series.index)
    return (series - mn) / (mx - mn)


def merge_with_reference(
    patient_df: pd.DataFrame,
    enrichment_df: pd.DataFrame,
    env_df: pd.DataFrame,
    struct_df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Merge patient variant table with three reference datasets.

    Parameters
    ----------
    patient_df    : output of build_patient_profile()
    enrichment_df : final_ranked_biomarkers_PUBLICATION.csv
    env_df        : gene_env_scores.csv
    struct_df     : gene_structural_scores.csv

    Returns
    -------
    pd.DataFrame  merged table (variant × feature)
    """
    # ── 1. Match patient variants to enrichment table via variant_id ──────────
    enrich_sub = enrichment_df.copy()

    # Build variant_id for enrichment table if not already present
    if "variant_id" not in enrich_sub.columns:
        enrich_sub["variant_id"] = (
            enrich_sub["chr"].astype(str) + ":" +
            enrich_sub["pos"].astype(str) + ":" +
            enrich_sub["ref"].astype(str) + ">" +
            enrich_sub["alt"].astype(str)
        )

    # Deduplicate: keep highest Final_Score per (variant_id, Drug) pair
    enrich_sub = (
        enrich_sub
        .sort_values("Final_Score", ascending=False)
        .drop_duplicates(subset=["variant_id", "Drug"])
        .reset_index(drop=True)
    )

    # Direct variant merge
    merged = patient_df.merge(
        enrich_sub[["variant_id", "Gene", "Drug", "Indian_AF",
                    "Global_AF_nonSAS", "Fold_Change", "Odds_Ratio",
                    "FDR", "Enrichment_Class", "Evidence_Level",
                    "Final_Score"]],
        on="variant_id",
        how="inner",
        suffixes=("_patient", "_enrich"),
    )

    # Resolve duplicate Gene column
    if "Gene_patient" in merged.columns:
        merged["Gene"] = merged["Gene_enrich"].fillna(merged["Gene_patient"])
        merged.drop(columns=["Gene_patient", "Gene_enrich"], inplace=True)

    print(f"[merge] Patient variants matched to enrichment: "
          f"{merged['variant_id'].nunique()} variants, "
          f"{len(merged)} variant×drug pairs")

    # ── 2. Merge environmental scores (gene level) ────────────────────────────
    env_clean = env_df.rename(columns={"gene": "Gene"})[
        ["Gene", "env_score"]
    ].drop_duplicates("Gene")

    merged = merged.merge(env_clean, on="Gene", how="left")
    merged["env_score"] = merged["env_score"].fillna(0.0)

    # ── 3. Merge structural scores (gene level) ───────────────────────────────
    struct_clean = struct_df[["Gene", "structural_score"]].drop_duplicates("Gene")
    merged = merged.merge(struct_clean, on="Gene", how="left")
    merged["structural_score"] = merged["structural_score"].fillna(0.0)

    print(f"[merge] Genes with env score:        "
          f"{(merged['env_score'] > 0).sum()} rows")
    print(f"[merge] Genes with structural score: "
          f"{(merged['structural_score'] > 0).sum()} rows")

    # ── FIX 3: Biological filter — keep only exonic or splicing variants ──────
    before = len(merged)
    func_col = "Func" if "Func" in merged.columns else None
    exonic_col = "ExonicFunc" if "ExonicFunc" in merged.columns else None

    if func_col:
        bio_mask = (
            merged[func_col].str.contains("exonic|splicing", case=False, na=False)
        )
        merged = merged[bio_mask].reset_index(drop=True)
        print(f"[merge] Biological filter (exonic/splicing): "
              f"{before} → {len(merged)} rows "
              f"({before - len(merged)} intronic/intergenic dropped)")
    else:
        print("[merge] Biological filter skipped (Func column not found)")

    return merged


def compute_scores(merged: pd.DataFrame) -> pd.DataFrame:
    """
    Compute composite pharmacogenomic risk score for each variant×drug row.

    Parameters
    ----------
    merged : output of merge_with_reference()

    Returns
    -------
    pd.DataFrame with 'final_score' column added
    """
    df = merged.copy()

    # ── FIX 2: Cap Fold_Change at 100 before log-normalization ───────────────
    # Prevents extreme enrichment values (e.g. 788x) dominating ranking
    FC_CAP = 100.0
    fc = pd.to_numeric(df["Fold_Change"], errors="coerce").fillna(0.0).clip(upper=FC_CAP)
    df["genetic_score"] = _norm01(pd.Series(np.log10(fc.clip(lower=1) + 1), index=fc.index))

    # ── Functional component (variant consequence × PharmGKB evidence) ────────
    # functional_score = 0.6 × variant_consequence + 0.4 × pharmgkb_evidence
    # Rationale: a PharmGKB Level-1A missense and a Level-3 missense are NOT
    # clinically equivalent.  Without this, MAPK3 (Level 3) and ABCG2 (Level 1A)
    # receive identical functional contribution despite vastly different evidence.
    _variant_score_map = {
        "nonsynonymous snv": 0.8, "stopgain": 1.0, "stoploss": 1.0,
        "frameshift insertion": 1.0, "frameshift deletion": 1.0,
        "nonframeshift insertion": 0.7, "nonframeshift deletion": 0.7,
        "splicing": 0.9, "utr3": 0.5, "utr5": 0.5, "upstream": 0.3,
    }
    _pharmgkb_map = {
        "1A": 1.00, "1B": 0.95, "2A": 0.80, "2B": 0.65,
        "3":  0.35, "4":  0.20, "Not listed": 0.10, "nan": 0.10, "": 0.10,
    }

    exonic_col = "ExonicFunc" if "ExonicFunc" in df.columns else "Func"
    df["_variant_score"] = df[exonic_col].apply(
        lambda x: _variant_score_map.get(str(x).lower().strip(), 0.3)
    )
    if "Evidence_Level" in df.columns:
        df["_pharmgkb_score"] = df["Evidence_Level"].astype(str).map(_pharmgkb_map).fillna(0.10)
    else:
        df["_pharmgkb_score"] = 0.10
    df["functional_score"] = (0.6 * df["_variant_score"] + 0.4 * df["_pharmgkb_score"])
    df.drop(columns=["_variant_score", "_pharmgkb_score"], inplace=True)

    # ── Composite score ──────────────────────────────────────────────────────
    raw_score = (
        0.40 * df["genetic_score"] +
        0.25 * df["env_score"].clip(0, 1) +
        0.20 * df["structural_score"].clip(0, 1) +
        0.15 * df["functional_score"]
    )

    # ── FIX 1: Evidence penalty ───────────────────────────────────────────────
    # Variants with no environmental AND no structural support get 50% penalty.
    # Avoids ranking purely on population enrichment without biological context.
    no_evidence = (df["env_score"] == 0.0) & (df["structural_score"] == 0.0)
    penalty = np.where(no_evidence, 0.5, 1.0)
    df["evidence_penalty"] = penalty
    df["final_score"] = (raw_score * penalty).round(4)

    n_penalised = int(no_evidence.sum())
    print(f"[compute_scores] Evidence penalty applied to {n_penalised} rows "
          f"(no env + no structural support)")

    # Add interpretation tier
    # Tier cap: genes with no established PharmGKB/CPIC evidence (Level 3 or
    # Not listed) cannot be designated HIGH RISK regardless of composite score.
    # They represent enriched discovery candidates requiring wet-lab validation.
    _HIGH_EVIDENCE_LEVELS = {"1A", "1B", "2A", "2B"}

    def _tier(row) -> str:
        score = row["final_score"]
        level = str(row.get("Evidence_Level", "")).strip()
        if score >= 0.70 and level in _HIGH_EVIDENCE_LEVELS:
            return "HIGH RISK"
        if score >= 0.70 and level not in _HIGH_EVIDENCE_LEVELS:
            return "PRIORITY VALIDATION"  # high computational score; awaits clinical validation
        if score >= 0.45:
            return "MODERATE RISK"
        return "LOW RISK"

    df["risk_tier"] = df.apply(_tier, axis=1)

    print(f"[compute_scores] Scored {len(df)} variant\u00d7drug pairs")
    print(f"  HIGH RISK          : {(df['risk_tier'] == 'HIGH RISK').sum()}")
    print(f"  PRIORITY VALIDATION: {(df['risk_tier'] == 'PRIORITY VALIDATION').sum()}")
    print(f"  MODERATE RISK      : {(df['risk_tier'] == 'MODERATE RISK').sum()}")
    print(f"  LOW RISK           : {(df['risk_tier'] == 'LOW RISK').sum()}")
    print(f"  Score range   : {df['final_score'].min():.4f} – {df['final_score'].max():.4f}")

    return df.sort_values("final_score", ascending=False).reset_index(drop=True)
