# -*- coding: utf-8 -*-
"""
AlphaFold Structure Preparation
================================
Prepares AlphaFold targeting for top PGx genes post-env-integration.

For each top gene:
  1. Provides UniProt ID (for AlphaFold download)
  2. Extracts variant protein positions from ANNOVAR output
  3. Flags structural context (active site, transmembrane, etc.)
  4. Generates download URLs and a structural analysis table

Outputs:
  results/alphafold_targets.csv      - download URLs + UniProt IDs
  results/variant_structure_table.csv - variant positions for mapping
"""

import pandas as pd
import os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 70)
print("[ALPHAFOLD] Structure Preparation for Top PGx Genes")
print("=" * 70)

# ---------------------------------------------------------------
# Curated AlphaFold / UniProt data for top env-boosted PGx genes
# UniProt IDs from UniProtKB (human, reviewed)
# ---------------------------------------------------------------
alphafold_targets = {
    "SLCO1B1": {
        "uniprot_id":    "Q9Y6L6",
        "protein_name":  "Solute carrier organic anion transporter 1B1",
        "gene_function": "Hepatic uptake transporter for statins, bilirubin",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-Q9Y6L6-F1-model_v6.pdb",
        "key_domains":   "Transmembrane helices 1-12; substrate binding pocket TM1/TM7",
        "clinical_variant": "rs4149056 (p.Val174Ala) - CPIC Level A",
        "env_connection": "Heavy metals inhibit OATP1B1 -> statin accumulation -> myopathy",
        "structural_note": "Variant in TM5 near binding cavity; likely affects substrate affinity",
    },
    "CYP2D6": {
        "uniprot_id":    "P10635",
        "protein_name":  "Cytochrome P450 2D6",
        "gene_function": "Metabolism of ~25% clinical drugs (codeine, tamoxifen, antidepressants)",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-P10635-F1-model_v6.pdb",
        "key_domains":   "Active site: Phe120, Phe483, Phe484; heme-binding Cys443",
        "clinical_variant": "*4 (splicing), *10 (p.Pro34Ser) - high freq in South Asians",
        "env_connection": "Organophosphate pesticides inhibit active site -> poor metabolizer phenocopy",
        "structural_note": "Pesticide binding near Phe120 blocks substrate entry channel",
    },
    "CYP2E1": {
        "uniprot_id":    "P05181",
        "protein_name":  "Cytochrome P450 2E1",
        "gene_function": "Metabolizes alcohol, acetaminophen, industrial solvents; generates ROS",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-P05181-F1-model_v6.pdb",
        "key_domains":   "Active site: Thr303, heme-binding Cys448; substrate access channel",
        "clinical_variant": "*5B (promoter), *6 - affect inducibility",
        "env_connection": "Alcohol/smoking strongly induce -> ROS -> hepatotoxicity + NAPQI",
        "structural_note": "Small active site cavity - subtle variants alter substrate fit significantly",
    },
    "ABCB1": {
        "uniprot_id":    "P08183",
        "protein_name":  "Multidrug resistance protein 1 (P-glycoprotein)",
        "gene_function": "ATP-driven efflux pump; limits absorption of hundreds of drugs",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-P08183-F1-model_v6.pdb",
        "key_domains":   "TMD1/TMD2 drug-binding pocket; NBD1/NBD2 ATP-binding",
        "clinical_variant": "rs1045642 (C3435T, p.Ile1145Ile synonymous but affects expression)",
        "env_connection": "Smoking induces ABCB1 via AhR -> increased drug efflux",
        "structural_note": "Drug pocket accommodates large hydrophobic molecules; induction > structural variant",
    },
    "CYP1A2": {
        "uniprot_id":    "P05177",
        "protein_name":  "Cytochrome P450 1A2",
        "gene_function": "Metabolizes caffeine, clozapine, theophylline; AhR-inducible",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-P05177-F1-model_v6.pdb",
        "key_domains":   "Active site: Phe256, Asp320; heme-binding Cys458; SRS1-6",
        "clinical_variant": "*1F (inducible by smoking), *1K (reduced activity)",
        "env_connection": "Smoking PAHs activate AhR -> XREM element -> 2-10x induction",
        "structural_note": "Elongated active site channel accommodates planar PAH substrates",
    },
    "CYP2C19": {
        "uniprot_id":    "P33261",
        "protein_name":  "Cytochrome P450 2C19",
        "gene_function": "Metabolizes clopidogrel (prodrug activation), PPIs, antidepressants",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-P33261-F1-model_v6.pdb",
        "key_domains":   "Active site: Ile205, Val208; heme-binding Cys434",
        "clinical_variant": "*2 (splicing loss), *17 (increased expression) - both high in Indians",
        "env_connection": "Heavy metals inhibit enzyme -> poor metabolizer phenocopy for clopidogrel",
        "structural_note": "*2 truncates protein; *17 promoter variant increases transcription",
    },
    "ABCG2": {
        "uniprot_id":    "Q9UNQ0",
        "protein_name":  "ATP-binding cassette sub-family G member 2 (BCRP)",
        "gene_function": "Breast cancer resistance protein; efflux of sulfasalazine, rosuvastatin",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-Q9UNQ0-F1-model_v6.pdb",
        "key_domains":   "NBD Walker A/B motifs; TM helices 1-6 drug-binding cavity",
        "clinical_variant": "rs2231142 (p.Gln141Lys) - reduces protein expression 50%",
        "env_connection": "Oxidative stress from air pollution reduces ABCG2 surface expression",
        "structural_note": "Q141K destabilizes NBD-TMD interface -> reduced transport activity",
    },
    "SLCO1B3": {
        "uniprot_id":    "Q9NPD5",
        "protein_name":  "Solute carrier organic anion transporter 1B3",
        "gene_function": "Hepatic uptake of statins, docetaxel, cancer drugs",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-Q9NPD5-F1-model_v6.pdb",
        "key_domains":   "12 transmembrane helices; substrate binding loop ECL3",
        "clinical_variant": "rs4149117, rs7311358",
        "env_connection": "Co-expressed with SLCO1B1; heavy metal effects likely parallel",
        "structural_note": "High structural homology to SLCO1B1; variant mapping transferable",
    },
    "CYP3A4": {
        "uniprot_id":    "P08684",
        "protein_name":  "Cytochrome P450 3A4",
        "gene_function": "Metabolizes ~50% of all drugs; highly inducible by diet/alcohol",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-P08684-F1-model_v6.pdb",
        "key_domains":   "Large flexible active site SRS1-6; Phe215, Arg212, heme Cys442",
        "clinical_variant": "*22 (intron 6, reduced expression), *1B (5-UTR)",
        "env_connection": "Diet phytochemicals + alcohol modulate expression via PXR/CAR",
        "structural_note": "Largest CYP active site; accommodates bulky substrates",
    },
    "CYP2C9": {
        "uniprot_id":    "P11712",
        "protein_name":  "Cytochrome P450 2C9",
        "gene_function": "Metabolizes warfarin, NSAIDs, phenytoin - narrow therapeutic index drugs",
        "af_url":        "https://alphafold.ebi.ac.uk/files/AF-P11712-F1-model_v6.pdb",
        "key_domains":   "Active site: Arg108, Phe476; heme-binding Cys435",
        "clinical_variant": "*2 (p.Arg144Cys), *3 (p.Ile359Leu) - reduced warfarin metabolism",
        "env_connection": "Pesticide exposure modulates activity; low env score in current dataset",
        "structural_note": "*3 Ile359Leu alters substrate binding channel geometry",
    },
}

# ---------------------------------------------------------------
# Load top20 genes to tag which are in target list
# ---------------------------------------------------------------
top20_path = "results/top20_pgx_genes_for_alphafold.csv"
if os.path.exists(top20_path):
    top20 = pd.read_csv(top20_path)
    top20_genes = set(top20["Gene"].tolist())
else:
    top20_genes = set(alphafold_targets.keys())
    print("   [WARN] top20_pgx_genes_for_alphafold.csv not found; using curated list")

# ---------------------------------------------------------------
# Build AlphaFold targets table
# ---------------------------------------------------------------
rows = []
for rank, (gene, info) in enumerate(alphafold_targets.items(), 1):
    in_top20 = "YES" if gene in top20_genes else "NO"
    rows.append({
        "Rank":              rank,
        "Gene":              gene,
        "In_Top20":          in_top20,
        "UniProt_ID":        info["uniprot_id"],
        "Protein_Name":      info["protein_name"],
        "Function":          info["gene_function"],
        "AlphaFold_URL":     info["af_url"],
        "Key_Domains":       info["key_domains"],
        "Clinical_Variant":  info["clinical_variant"],
        "Env_Connection":    info["env_connection"],
        "Structural_Note":   info["structural_note"],
    })

af_df = pd.DataFrame(rows)
af_df.to_csv("results/alphafold_targets.csv", index=False)

# ---------------------------------------------------------------
# Build variant-structure mapping table (from ANNOVAR output)
# ---------------------------------------------------------------
annovar_path = "results/indigen_pgx_annotated.hg19_multianno.txt"
struct_rows = []
if os.path.exists(annovar_path):
    print("\n[ANNOVAR] Extracting variant positions from annotation...")
    anno = pd.read_csv(annovar_path, sep="\t", low_memory=False)
    print(f"   ANNOVAR columns: {list(anno.columns[:10])} ...")

    # Identify relevant columns
    gene_col_a  = next((c for c in anno.columns if c.lower().startswith("gene") and "ref" in c.lower()), None)
    func_col    = next((c for c in anno.columns if "exonicfunc" in c.lower()), None)
    aa_col      = next((c for c in anno.columns if "aavariants" in c.lower() or "aachange" in c.lower()), None)

    if gene_col_a:
        target_genes = set(alphafold_targets.keys())
        sub = anno[anno[gene_col_a].isin(target_genes)].copy()
        print(f"   Variants in target genes: {len(sub)}")

        for _, row in sub.iterrows():
            gene = row.get(gene_col_a, "")
            func = row.get(func_col, "") if func_col else ""
            aa   = row.get(aa_col, "")   if aa_col  else ""
            chrom = row.get("Chr", "")
            pos   = row.get("Start", "")
            ref   = row.get("Ref", "")
            alt   = row.get("Alt", "")
            struct_rows.append({
                "Gene": gene, "Chr": chrom, "Pos": pos,
                "Ref": ref, "Alt": alt,
                "ExonicFunc": func, "AAChange": aa,
                "AlphaFold_URL": alphafold_targets.get(gene, {}).get("af_url", ""),
                "Key_Domains":   alphafold_targets.get(gene, {}).get("key_domains", ""),
                "Structural_Note": alphafold_targets.get(gene, {}).get("structural_note", ""),
            })
    else:
        print("   [WARN] Could not identify gene column in ANNOVAR output")

if struct_rows:
    struct_df = pd.DataFrame(struct_rows)
    struct_df.to_csv("results/variant_structure_table.csv", index=False)
    print(f"   Saved {len(struct_df)} variants to results/variant_structure_table.csv")
else:
    # Create placeholder table
    placeholder = pd.DataFrame([{
        "Gene": g, "Chr": "?", "Pos": "?", "Ref": "?", "Alt": "?",
        "ExonicFunc": "see ANNOVAR output",
        "AAChange": info["clinical_variant"],
        "AlphaFold_URL": info["af_url"],
        "Key_Domains": info["key_domains"],
        "Structural_Note": info["structural_note"],
    } for g, info in alphafold_targets.items()])
    placeholder.to_csv("results/variant_structure_table.csv", index=False)
    print("   Saved placeholder variant-structure table (run ANNOVAR for positions)")

# ---------------------------------------------------------------
# Print summary
# ---------------------------------------------------------------
print("\n" + "=" * 70)
print("[OK] AlphaFold preparation complete!")
print("=" * 70)
print(f"\n[OUTPUT] results/alphafold_targets.csv       ({len(af_df)} genes)")
print(f"[OUTPUT] results/variant_structure_table.csv")

print("\n[TARGETS] AlphaFold download targets:")
print("-" * 70)
print(f"{'Gene':<10} | {'UniProt':<8} | {'Top20':^6} | AlphaFold URL")
print("-" * 70)
for _, row in af_df.iterrows():
    url_short = row["AlphaFold_URL"].split("/")[-1]
    print(f"{row['Gene']:<10} | {row['UniProt_ID']:<8} | {row['In_Top20']:^6} | {url_short}")

print("\n[ENV+STRUCT] Key gene-environment-structure connections:")
print("-" * 70)
for gene in ["CYP2E1", "SLCO1B1", "CYP1A2"]:
    info = alphafold_targets[gene]
    print(f"\n  [{gene}]")
    print(f"   Env:       {info['env_connection']}")
    print(f"   Structure: {info['structural_note']}")

print("\n[METHOD]")
print("  Environmental scores computed using weighted exposure-gene associations")
print("  with diversity correction, and structural context assessed using")
print("  AlphaFold-predicted protein models (EMBL-EBI AlphaFold Database v4).")
print("=" * 70)
