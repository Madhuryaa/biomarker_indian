# Indian Pharmacogenomic Biomarker Discovery Pipeline

## Overview

This pipeline identifies Indian-enriched pharmacogenomic (PGx) variants by comparing allele frequencies between IndiGen and gnomAD populations.

### Scientific comparator note

Use **gnomAD non-South-Asian comparator populations** (for example NFE, AFR, EAS, AMR) rather than ExAC/gnomAD ALL. Comparing against ALL can dilute enrichment because South Asian samples are included.

### Needs improvement checklist (reviewer priorities)

- ⚠ Add explicit variant annotation stage (ANNOVAR/VEP) before variant → gene mapping.
- ⚠ Filter to pharmacogenes earlier in the workflow (before enrichment testing).
- ⚠ Use gnomAD population subsets (NFE/AFR/EAS/AMR), not ALL, as comparator.
- ⚠ Rank significant biomarkers with a composite score and publish ranked output.

## Project Structure

```text
pgx_project/
│
├── data/
│   ├── indigen/
│   │   └── indigen_variants.vcf
│   ├── gnomad/
│   │   └── ExAC.r1.sites.vep.vcf.gz
│   └── pharmgkb/
│       ├── clinicalVariants.tsv
│       ├── relationships.tsv
│       └── core_pharmacogenes.csv
│
├── scripts/
│   ├── step1_extract_pgx_genes.py
│   ├── step2_extract_gene_coordinates.py
│   ├── step3_filter_variants_by_region.py
│   ├── process_annovar_results.py
│   ├── extract_indigen_variants.py
│   ├── extract_global_variants.py
│   ├── merge_variants.py
│   ├── identify_biomarkers.py
│   ├── step6_map_to_drugs.py
│   ├── step7_create_visualizations.py
│   ├── step8_create_sankey.py
│   └── run_pipeline.py
│
└── results/
    ├── pgx_genes.txt
    ├── pgx_gene_regions.bed
    ├── indigen_pgx_region_variants.csv
    ├── indigen_annotated_variants.csv
    ├── indigen_variants_processed.csv
    ├── global_variants_processed.csv
    ├── variant_frequency_comparison.csv
    ├── indian_enriched_biomarkers.csv
    └── final_ranked_pgx_biomarkers.csv
```

## Recommended Workflow

### Step 0: Extract pharmacogenes from PharmGKB

```bash
python scripts/step1_extract_pgx_genes.py
```

Output includes PGx gene list used for early filtering.

### Step 1: Build PGx gene regions

```bash
python scripts/step2_extract_gene_coordinates.py
```

Creates a BED file of pharmacogene regions.

### Step 2: Filter IndiGen variants to PGx regions

```bash
python scripts/step3_filter_variants_by_region.py
```

This reduces variant volume before annotation/statistics.

### Step 3: Variant annotation (required for variant → gene mapping)

VCF records do not directly provide a complete gene mapping; annotate with ANNOVAR or VEP.

Example with ANNOVAR:

```bash
perl table_annovar.pl input.vcf humandb/ -buildver hg19 -out annotated -remove -protocol refGene,avsnp150 -operation g,f -nastring .
```

Then parse the annotation:

```bash
python scripts/process_annovar_results.py
```

### Step 4: Extract IndiGen allele frequencies

```bash
python scripts/extract_indigen_variants.py
```

### Step 5: Extract global comparator frequencies (gnomAD)

```bash
python scripts/extract_global_variants.py
```

Prefer non-South-Asian comparator fields when available.

### Step 6: Merge variant datasets

```bash
python scripts/merge_variants.py
```

### Step 7: Enrichment analysis + multiple testing correction

```bash
python scripts/identify_biomarkers.py
```

### Step 8: Drug mapping (PharmGKB)

```bash
python scripts/step6_map_to_drugs.py
```

### Step 9: Visualization

```bash
python scripts/step7_create_visualizations.py
python scripts/step8_create_sankey.py
```

Creates a Sankey network showing Gene → Variant → Drug.

## Statistical Methodology

For each tested variant:

- Indian ALT count: `ACi`
- Indian REF count: `ANi - ACi`
- Global ALT count: `ACg`
- Global REF count: `ANg - ACg`

Contingency table:

```text
              ALT      REF
Indian        ACi      ANi-ACi
Global        ACg      ANg-ACg
```

Test with `scipy.stats.fisher_exact()` and adjust p-values by Benjamini-Hochberg FDR.

## Variant Filtering Recommendations

Suggested defaults:

- `AN >= 100`
- `Indian_AF >= 0.01`
- `Global_AF >= 0.001`
- `Indian_AF > Global_AF`

These thresholds remove ultra-rare and underpowered comparisons.

## Biomarker Ranking

After significance filtering (`FDR < 0.05`), generate a ranked file using a composite score such as:

$$
Final\_Score = 0.5\cdot\log_2(Enrichment\_Ratio) + 0.3\cdot Functional\_Impact + 0.2\cdot Clinical\_Evidence
$$

Final output:

- `results/final_ranked_pgx_biomarkers.csv`

## Output Format

### final_ranked_pgx_biomarkers.csv

Expected fields:

- `Gene`
- `Drug`
- `Variant` (or `rsID`)
- `Indian_AF`
- `Global_AF`
- `Fold_Change`
- `Odds_Ratio`
- `FDR`
- `Clinical_Evidence_Level`

Example:

```csv
CYP2D6,codeine,rs3892097,0.23,0.02,11.5,12.1,2e-10,Level1A
```

## Visualization Outputs

- `figures/figure1_enrichment_scatter.png`
- `figures/figure2_top20_biomarkers.png`
- `figures/figure3_distributions.png`
- `figures/figure4_summary_statistics.png`
- `figures/sankey_gene_drug_network.html`

## Performance Notes

For large VCF processing, use indexed and region-filtered workflows:

- `bcftools`
- `tabix`
- `cyvcf2`

Example:

```bash
bcftools view -R results/pgx_gene_regions.bed data/indigen/indigen_variants.vcf -Oz -o data/indigen/indigen_pgx.vcf.gz
```

## Requirements

```bash
pip install -r requirements.txt
```

Core packages:

- pandas
- numpy
- scipy
- statsmodels
- matplotlib
- seaborn

## Citation

If using this pipeline, cite data resources used:

- IndIGen Consortium
- gnomAD / ExAC
- PharmGKB
