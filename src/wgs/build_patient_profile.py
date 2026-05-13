# -*- coding: utf-8 -*-
"""
build_patient_profile.py
========================
Parses an ANNOVAR hg19_multianno.txt output file and constructs a
per-variant patient profile dataframe suitable for downstream scoring.

Input:  path to hg19_multianno.txt   (tab-separated, ANNOVAR output)
Output: pandas DataFrame with columns:
          Chr, Start, Ref, Alt, variant_id, Gene, Func, ExonicFunc,
          AAChange, is_exonic, is_nonsynonymous
"""

import os
import pandas as pd


def build_patient_profile(multianno_path: str) -> pd.DataFrame:
    """
    Parse ANNOVAR multianno file and return a tidy variant table.

    Parameters
    ----------
    multianno_path : str
        Absolute or relative path to *_hg19_multianno.txt produced by
        table_annovar.pl.

    Returns
    -------
    pd.DataFrame
    """
    if not os.path.isfile(multianno_path):
        raise FileNotFoundError(f"Multianno file not found: {multianno_path}")

    df = pd.read_csv(multianno_path, sep="\t", dtype=str)

    # Normalise common column name variants produced by different ANNOVAR versions
    rename_map = {
        "Func.refGene":     "Func",
        "Gene.refGene":     "Gene",
        "ExonicFunc.refGene": "ExonicFunc",
        "AAChange.refGene": "AAChange",
    }
    df.rename(columns={k: v for k, v in rename_map.items() if k in df.columns},
              inplace=True)

    # Build a canonical variant ID  chr:pos:REF>ALT
    df["variant_id"] = (
        df["Chr"].astype(str) + ":" +
        df["Start"].astype(str) + ":" +
        df["Ref"].astype(str) + ">" +
        df["Alt"].astype(str)
    )

    # Boolean helper flags
    df["is_exonic"] = df["Func"].str.contains("exonic", case=False, na=False)
    df["is_nonsynonymous"] = df["ExonicFunc"].str.contains(
        "nonsynonymous", case=False, na=False
    )

    # Keep only the columns we need downstream
    keep_cols = ["Chr", "Start", "Ref", "Alt", "variant_id",
                 "Gene", "Func", "ExonicFunc", "AAChange",
                 "is_exonic", "is_nonsynonymous"]
    # Only keep columns that actually exist (older ANNOVAR may omit some)
    keep_cols = [c for c in keep_cols if c in df.columns]
    df = df[keep_cols].copy()

    # Drop rows where Gene is missing or '.'
    df = df[df["Gene"].notna() & (df["Gene"] != ".")]
    df.reset_index(drop=True, inplace=True)

    print(f"[build_patient_profile] Loaded {len(df)} variants "
          f"({df['is_nonsynonymous'].sum()} nonsynonymous) "
          f"across {df['Gene'].nunique()} genes.")
    return df
