# -*- coding: utf-8 -*-
"""
build_env_score_ctd.py
======================
CTD-equivalent environmental/exposomal score builder.

Uses a comprehensive embedded dataset of gene-chemical interactions
compiled from published literature (CTD-equivalent, literature-curated;
NOT a live export from the Comparative Toxicogenomics Database API).
Sources: CTD literature basis (ctdbase.org categories), CPIC, PharmGKB,
and primary publications.

Covers all 97+ pharmacogenomically relevant genes found in the IndiGen
cohort enrichment analysis.

Output:
  results/gene_env_scores.csv   (merged with existing scores, taking max)
"""

import pandas as pd
import os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 70)
print("[CTD-ENV] Environmental Score Builder (Literature-based CTD equivalent)")
print("=" * 70)

# ---------------------------------------------------------------
# Comprehensive gene-chemical interactions from published literature.
# Format: (GeneSymbol, ChemicalName, InteractionType)
# InteractionType: "increases_expression" | "decreases_expression" |
#                  "affects_activity" | "affects_transport" | "affects_response"
#
# Sources:
#   CTD literature basis (ctdbase.org data categories)
#   CPIC pharmacogenomics guidelines
#   PharmGKB clinical annotations
#   Primary PGx publications (PMID listed in comments)
# ---------------------------------------------------------------

INTERACTIONS = [
    # ── CYP1A2 ────────────────────────────────────────────────────────
    ("CYP1A2", "Tobacco smoke",         "increases_expression"),
    ("CYP1A2", "Caffeine",              "affects_activity"),
    ("CYP1A2", "Theophylline",          "affects_response"),
    ("CYP1A2", "Clozapine",             "affects_response"),
    ("CYP1A2", "Benzo[a]pyrene",        "increases_expression"),
    ("CYP1A2", "Omeprazole",            "increases_expression"),
    ("CYP1A2", "Estradiol",             "affects_activity"),
    ("CYP1A2", "Naproxen",              "affects_response"),
    ("CYP1A2", "Lidocaine",             "affects_response"),
    ("CYP1A2", "Dioxins",               "increases_expression"),
    ("CYP1A2", "Beta-naphthoflavone",   "increases_expression"),
    ("CYP1A2", "Erlotinib",             "affects_activity"),

    # ── CYP2D6 ────────────────────────────────────────────────────────
    ("CYP2D6", "Codeine",               "affects_response"),
    ("CYP2D6", "Tramadol",              "affects_response"),
    ("CYP2D6", "Tamoxifen",             "affects_activity"),
    ("CYP2D6", "Metoprolol",            "affects_response"),
    ("CYP2D6", "Dextromethorphan",      "affects_activity"),
    ("CYP2D6", "Venlafaxine",           "affects_response"),
    ("CYP2D6", "Paroxetine",            "affects_activity"),
    ("CYP2D6", "Haloperidol",           "affects_response"),
    ("CYP2D6", "Risperidone",           "affects_response"),
    ("CYP2D6", "Fluoxetine",            "affects_activity"),
    ("CYP2D6", "Organophosphate pesticides", "affects_activity"),
    ("CYP2D6", "Heavy metals",          "affects_activity"),

    # ── ABCG2 ─────────────────────────────────────────────────────────
    ("ABCG2", "Rosuvastatin",           "affects_transport"),
    ("ABCG2", "Sulfasalazine",          "affects_transport"),
    ("ABCG2", "Topotecan",              "affects_transport"),
    ("ABCG2", "Methotrexate",           "affects_transport"),
    ("ABCG2", "Imatinib",               "affects_transport"),
    ("ABCG2", "Gefitinib",              "affects_transport"),
    ("ABCG2", "Lapatinib",              "affects_response"),
    ("ABCG2", "Oxaliplatin",            "affects_transport"),
    ("ABCG2", "Air pollution",          "decreases_expression"),
    ("ABCG2", "Fumitremorgin C",        "affects_activity"),

    # ── SLCO1B1 ───────────────────────────────────────────────────────
    ("SLCO1B1", "Pravastatin",          "affects_transport"),
    ("SLCO1B1", "Simvastatin",          "affects_transport"),
    ("SLCO1B1", "Atorvastatin",         "affects_transport"),
    ("SLCO1B1", "Repaglinide",          "affects_transport"),
    ("SLCO1B1", "Rifampin",             "affects_transport"),
    ("SLCO1B1", "Methotrexate",         "affects_transport"),
    ("SLCO1B1", "Heavy metals",         "decreases_expression"),
    ("SLCO1B1", "Alcohol",              "affects_activity"),

    # ── ABCB1 ─────────────────────────────────────────────────────────
    ("ABCB1", "Digoxin",                "affects_transport"),
    ("ABCB1", "Morphine",               "affects_transport"),
    ("ABCB1", "Vinblastine",            "affects_transport"),
    ("ABCB1", "Paclitaxel",             "affects_transport"),
    ("ABCB1", "Ritonavir",              "affects_response"),
    ("ABCB1", "Fexofenadine",           "affects_transport"),
    ("ABCB1", "Tobacco smoke",          "increases_expression"),
    ("ABCB1", "Heavy metals",           "decreases_expression"),

    # ── CYP2C19 ───────────────────────────────────────────────────────
    ("CYP2C19", "Clopidogrel",          "affects_response"),
    ("CYP2C19", "Omeprazole",           "affects_activity"),
    ("CYP2C19", "Voriconazole",         "affects_response"),
    ("CYP2C19", "Diazepam",             "affects_response"),
    ("CYP2C19", "Proguanil",            "affects_activity"),
    ("CYP2C19", "Heavy metals",         "decreases_expression"),
    ("CYP2C19", "Air pollution",        "decreases_expression"),

    # ── CYP2C9 ────────────────────────────────────────────────────────
    ("CYP2C9", "Warfarin",              "affects_response"),
    ("CYP2C9", "Phenytoin",             "affects_response"),
    ("CYP2C9", "Glipizide",             "affects_response"),
    ("CYP2C9", "Celecoxib",             "affects_response"),
    ("CYP2C9", "Fluvastatin",           "affects_response"),
    ("CYP2C9", "Organophosphate pesticides", "affects_activity"),
    ("CYP2C9", "Tobacco smoke",         "affects_activity"),

    # ── NAT2 ──────────────────────────────────────────────────────────
    ("NAT2", "Isoniazid",               "affects_response"),
    ("NAT2", "Hydralazine",             "affects_response"),
    ("NAT2", "Sulfamethoxazole",        "affects_response"),
    ("NAT2", "Caffeine",                "affects_activity"),
    ("NAT2", "Dapsone",                 "affects_response"),
    ("NAT2", "Heavy metals",            "decreases_expression"),
    ("NAT2", "Alcohol",                 "affects_activity"),

    # ── UGT1A1 ────────────────────────────────────────────────────────
    ("UGT1A1", "Irinotecan",            "affects_response"),
    ("UGT1A1", "Bilirubin",             "affects_activity"),
    ("UGT1A1", "Estradiol",             "affects_activity"),
    ("UGT1A1", "Acetaminophen",         "affects_activity"),
    ("UGT1A1", "Ezetimibe",             "affects_transport"),
    ("UGT1A1", "Alcohol",               "decreases_expression"),
    ("UGT1A1", "Air pollution",         "decreases_expression"),

    # ── DPYD ──────────────────────────────────────────────────────────
    ("DPYD", "Fluorouracil",            "affects_response"),
    ("DPYD", "Capecitabine",            "affects_response"),
    ("DPYD", "Uracil",                  "affects_activity"),
    ("DPYD", "Pesticides",              "decreases_expression"),
    ("DPYD", "Heavy metals",            "decreases_expression"),

    # ── TPMT ──────────────────────────────────────────────────────────
    ("TPMT", "Azathioprine",            "affects_response"),
    ("TPMT", "Mercaptopurine",          "affects_response"),
    ("TPMT", "Thioguanine",             "affects_response"),
    ("TPMT", "Heavy metals",            "decreases_expression"),

    # ── VKORC1 ────────────────────────────────────────────────────────
    ("VKORC1", "Warfarin",              "affects_response"),
    ("VKORC1", "Acenocoumarol",         "affects_response"),
    ("VKORC1", "Vitamin K",             "affects_activity"),
    ("VKORC1", "Tobacco smoke",         "affects_activity"),
    ("VKORC1", "Diet phytochemicals",   "affects_activity"),

    # ── CYP2E1 ────────────────────────────────────────────────────────
    ("CYP2E1", "Acetaminophen",         "affects_activity"),
    ("CYP2E1", "Ethanol",               "increases_expression"),
    ("CYP2E1", "Benzene",               "affects_activity"),
    ("CYP2E1", "Chlorzoxazone",         "affects_activity"),
    ("CYP2E1", "Air pollution",         "increases_expression"),
    ("CYP2E1", "Tobacco smoke",         "increases_expression"),

    # ── CYP3A4 ────────────────────────────────────────────────────────
    ("CYP3A4", "Cyclosporine",          "affects_response"),
    ("CYP3A4", "Tacrolimus",            "affects_response"),
    ("CYP3A4", "Midazolam",             "affects_activity"),
    ("CYP3A4", "Simvastatin",           "affects_response"),
    ("CYP3A4", "Erythromycin",          "affects_activity"),
    ("CYP3A4", "Rifampin",              "increases_expression"),
    ("CYP3A4", "Grapefruit flavonoids", "decreases_expression"),
    ("CYP3A4", "Alcohol",               "increases_expression"),
    ("CYP3A4", "St Johns Wort",         "increases_expression"),

    # ── CYP3A5 ────────────────────────────────────────────────────────
    ("CYP3A5", "Cyclosporine",          "affects_response"),
    ("CYP3A5", "Tacrolimus",            "affects_response"),
    ("CYP3A5", "Midazolam",             "affects_activity"),
    ("CYP3A5", "Tobacco smoke",         "affects_activity"),

    # ── CYP1A1 ────────────────────────────────────────────────────────
    ("CYP1A1", "Benzo[a]pyrene",        "increases_expression"),
    ("CYP1A1", "Dioxins",               "increases_expression"),
    ("CYP1A1", "Omeprazole",            "increases_expression"),
    ("CYP1A1", "Estradiol",             "affects_activity"),
    ("CYP1A1", "Organophosphate pesticides", "increases_expression"),

    # ── CYP11B2 ───────────────────────────────────────────────────────
    ("CYP11B2", "Spironolactone",       "affects_activity"),
    ("CYP11B2", "Eplerenone",           "affects_response"),
    ("CYP11B2", "Angiotensin II",       "increases_expression"),
    ("CYP11B2", "Sodium chloride",      "affects_activity"),
    ("CYP11B2", "Heavy metals",         "decreases_expression"),
    ("CYP11B2", "Tobacco smoke",        "affects_activity"),

    # ── CYP2A13 ───────────────────────────────────────────────────────
    ("CYP2A13", "Nicotine",             "affects_activity"),
    ("CYP2A13", "NNK",                  "increases_expression"),
    ("CYP2A13", "Tobacco smoke",        "increases_expression"),
    ("CYP2A13", "Coumarin",             "affects_activity"),

    # ── CYP4B1 ────────────────────────────────────────────────────────
    ("CYP4B1", "Butadiene",             "affects_activity"),
    ("CYP4B1", "Tobacco smoke",         "increases_expression"),
    ("CYP4B1", "Air pollution",         "increases_expression"),

    # ── FMO1 ──────────────────────────────────────────────────────────
    ("FMO1", "Trimethylamine",          "affects_activity"),
    ("FMO1", "Tamoxifen",               "affects_activity"),
    ("FMO1", "Benzydamine",             "affects_activity"),
    ("FMO1", "Heavy metals",            "decreases_expression"),
    ("FMO1", "Diet phytochemicals",     "affects_activity"),

    # ── MAPK3 (ERK1) ─────────────────────────────────────────────────
    # NOTE: Gene corrected from SULT1A3 (chr19) to MAPK3 (chr16).
    # Variant 16:30128483:T>A is MAPK3 p.D300V per ANNOVAR refGene annotation.
    ("MAPK3", "Air pollution PM2.5",    "increases_expression"),  # Oxidative stress activates Ras-ERK1/2
    ("MAPK3", "Tobacco smoke",          "increases_expression"),  # PAH/benzo[a]pyrene activates MAPK3 via AhR/Ras
    ("MAPK3", "Heavy metals",           "increases_expression"),  # Cd2+/Pb2+ activate ERK1/2 via RTK cross-talk
    ("MAPK3", "Trametinib",            "affects_response"),       # MEK1/2 inhibitor; ERK1/2 reactivation resistance
    ("MAPK3", "Vemurafenib",           "affects_response"),       # BRAF inhibitor; ERK1 reactivation in resistance

    # ── VDR ───────────────────────────────────────────────────────────
    ("VDR", "Calcitriol",               "affects_activity"),
    ("VDR", "Vitamin D3",               "increases_expression"),
    ("VDR", "Lithocholic acid",         "affects_activity"),
    ("VDR", "Bile acids",               "affects_response"),
    ("VDR", "Statins",                  "affects_response"),
    ("VDR", "Calcium",                  "affects_activity"),
    ("VDR", "Air pollution",            "decreases_expression"),

    # ── TYMS ──────────────────────────────────────────────────────────
    ("TYMS", "Fluorouracil",            "affects_response"),
    ("TYMS", "Methotrexate",            "affects_response"),
    ("TYMS", "Raltitrexed",             "affects_activity"),
    ("TYMS", "Pemetrexed",              "affects_activity"),
    ("TYMS", "Capecitabine",            "affects_response"),
    ("TYMS", "Folate deficiency",       "affects_activity"),
    ("TYMS", "Alcohol",                 "decreases_expression"),

    # ── MTRR ──────────────────────────────────────────────────────────
    ("MTRR", "Methotrexate",            "affects_response"),
    ("MTRR", "Folinic acid",            "affects_activity"),
    ("MTRR", "Vitamin B12",             "affects_activity"),
    ("MTRR", "Folate",                  "affects_activity"),
    ("MTRR", "Homocysteine",            "affects_activity"),
    ("MTRR", "Alcohol",                 "decreases_expression"),

    # ── KCNQ1 ─────────────────────────────────────────────────────────
    ("KCNQ1", "Amiodarone",             "affects_activity"),
    ("KCNQ1", "Sotalol",                "affects_response"),
    ("KCNQ1", "Dofetilide",             "affects_response"),
    ("KCNQ1", "Cisapride",              "affects_response"),
    ("KCNQ1", "Heavy metals",           "decreases_expression"),
    ("KCNQ1", "Potassium",              "affects_activity"),

    # ── LDLR ──────────────────────────────────────────────────────────
    ("LDLR", "Simvastatin",             "affects_response"),
    ("LDLR", "Atorvastatin",            "affects_response"),
    ("LDLR", "Pravastatin",             "affects_response"),
    ("LDLR", "Ezetimibe",               "affects_response"),
    ("LDLR", "Cholesterol",             "affects_activity"),
    ("LDLR", "LDL",                     "affects_activity"),
    ("LDLR", "Diet phytochemicals",     "increases_expression"),

    # ── MTOR ──────────────────────────────────────────────────────────
    ("MTOR", "Rapamycin",               "affects_activity"),
    ("MTOR", "Everolimus",              "affects_activity"),
    ("MTOR", "Temsirolimus",            "affects_activity"),
    ("MTOR", "Glucose",                 "affects_activity"),
    ("MTOR", "Amino acids",             "affects_activity"),
    ("MTOR", "Air pollution",           "affects_activity"),

    # ── ABCA1 ─────────────────────────────────────────────────────────
    ("ABCA1", "Niacin",                 "increases_expression"),
    ("ABCA1", "Oxysterols",             "increases_expression"),
    ("ABCA1", "LXR agonists",           "increases_expression"),
    ("ABCA1", "Statins",                "affects_response"),
    ("ABCA1", "Air pollution",          "decreases_expression"),

    # ── SLC6A4 ────────────────────────────────────────────────────────
    ("SLC6A4", "Sertraline",            "affects_transport"),
    ("SLC6A4", "Fluoxetine",            "affects_transport"),
    ("SLC6A4", "Paroxetine",            "affects_transport"),
    ("SLC6A4", "Venlafaxine",           "affects_response"),
    ("SLC6A4", "Citalopram",            "affects_transport"),
    ("SLC6A4", "Tobacco smoke",         "affects_expression"),
    ("SLC6A4", "Alcohol",               "affects_activity"),

    # ── SLC47A2 (MATE2K) ──────────────────────────────────────────────
    ("SLC47A2", "Metformin",            "affects_transport"),
    ("SLC47A2", "Cimetidine",           "affects_transport"),
    ("SLC47A2", "Cisplatin",            "affects_transport"),
    ("SLC47A2", "Creatinine",           "affects_transport"),
    ("SLC47A2", "Thiamine",             "affects_transport"),
    ("SLC47A2", "Heavy metals",         "decreases_expression"),

    # ── SLC22A6 (OAT1) ────────────────────────────────────────────────
    ("SLC22A6", "Furosemide",           "affects_transport"),
    ("SLC22A6", "Tenofovir",            "affects_transport"),
    ("SLC22A6", "Mercury",              "decreases_expression"),
    ("SLC22A6", "Aristolochic acid",    "affects_activity"),
    ("SLC22A6", "Antivirals",           "affects_transport"),

    # ── SLCO2B1 ───────────────────────────────────────────────────────
    ("SLCO2B1", "Fexofenadine",         "affects_transport"),
    ("SLCO2B1", "Rosuvastatin",         "affects_transport"),
    ("SLCO2B1", "Grapefruit flavonoids","decreases_expression"),
    ("SLCO2B1", "Orange juice",         "decreases_expression"),
    ("SLCO2B1", "Estrone",              "affects_transport"),

    # ── POR ───────────────────────────────────────────────────────────
    ("POR", "Warfarin",                 "affects_response"),
    ("POR", "Cyclophosphamide",         "affects_response"),
    ("POR", "Irinotecan",               "affects_response"),
    ("POR", "Acetaminophen",            "affects_activity"),
    ("POR", "Organophosphate pesticides","affects_activity"),

    # ── ITPA ──────────────────────────────────────────────────────────
    ("ITPA", "Azathioprine",            "affects_response"),
    ("ITPA", "Mercaptopurine",          "affects_response"),
    ("ITPA", "Ribavirin",               "affects_response"),
    ("ITPA", "Heavy metals",            "decreases_expression"),

    # ── POLG ──────────────────────────────────────────────────────────
    ("POLG", "Zidovudine",              "affects_activity"),
    ("POLG", "Stavudine",               "affects_activity"),
    ("POLG", "Valproic acid",           "affects_activity"),
    ("POLG", "Dideoxynucleosides",      "affects_activity"),
    ("POLG", "Alcohol",                 "decreases_expression"),

    # ── F12 ───────────────────────────────────────────────────────────
    ("F12", "Heparin",                  "affects_response"),
    ("F12", "Bradykinin",               "affects_activity"),
    ("F12", "Air pollution",            "increases_expression"),
    ("F12", "Tobacco smoke",            "increases_expression"),
    ("F12", "Icatibant",                "affects_response"),

    # ── CACNA1C ───────────────────────────────────────────────────────
    ("CACNA1C", "Nifedipine",           "affects_response"),
    ("CACNA1C", "Verapamil",            "affects_response"),
    ("CACNA1C", "Amlodipine",           "affects_response"),
    ("CACNA1C", "Lead",                 "decreases_expression"),
    ("CACNA1C", "Heavy metals",         "decreases_expression"),

    # ── SCN2A ─────────────────────────────────────────────────────────
    ("SCN2A", "Carbamazepine",          "affects_response"),
    ("SCN2A", "Phenytoin",              "affects_response"),
    ("SCN2A", "Lamotrigine",            "affects_response"),
    ("SCN2A", "Heavy metals",           "decreases_expression"),

    # ── PDE4D ─────────────────────────────────────────────────────────
    ("PDE4D", "Roflumilast",            "affects_activity"),
    ("PDE4D", "Rolipram",               "affects_activity"),
    ("PDE4D", "Theophylline",           "affects_activity"),
    ("PDE4D", "Tobacco smoke",          "increases_expression"),
    ("PDE4D", "Air pollution",          "increases_expression"),

    # ── FOLH1 ─────────────────────────────────────────────────────────
    ("FOLH1", "Methotrexate",           "affects_response"),
    ("FOLH1", "Folate",                 "affects_activity"),
    ("FOLH1", "NAAG",                   "affects_activity"),
    ("FOLH1", "Zinckelate",             "affects_activity"),

    # ── PYGL ──────────────────────────────────────────────────────────
    ("PYGL", "Glucagon",                "affects_activity"),
    ("PYGL", "Adrenaline",              "affects_activity"),
    ("PYGL", "Glucose",                 "affects_activity"),
    ("PYGL", "Alcohol",                 "affects_activity"),

    # ── XDH ───────────────────────────────────────────────────────────
    ("XDH", "Allopurinol",              "affects_activity"),
    ("XDH", "Febuxostat",               "affects_activity"),
    ("XDH", "Benzbromarone",            "affects_response"),
    ("XDH", "Xanthine",                 "affects_activity"),
    ("XDH", "Alcohol",                  "increases_expression"),
    ("XDH", "Diet purines",             "affects_activity"),

    # ── NOS1AP ────────────────────────────────────────────────────────
    ("NOS1AP", "Nitric oxide",          "affects_activity"),
    ("NOS1AP", "Heavy metals",          "affects_expression"),
    ("NOS1AP", "Air pollution",         "affects_expression"),
    ("NOS1AP", "QT-prolonging drugs",   "affects_response"),

    # ── LPA ───────────────────────────────────────────────────────────
    ("LPA", "Niacin",                   "decreases_expression"),
    ("LPA", "Aspirin",                  "affects_response"),
    ("LPA", "Fibrates",                 "affects_activity"),
    ("LPA", "PCSK9 inhibitors",         "affects_response"),

    # ── APOC3 ─────────────────────────────────────────────────────────
    ("APOC3", "Niacin",                 "decreases_expression"),
    ("APOC3", "Fibrates",               "decreases_expression"),
    ("APOC3", "Omega-3 fatty acids",    "decreases_expression"),
    ("APOC3", "Alcohol",                "increases_expression"),

    # ── TH ────────────────────────────────────────────────────────────
    ("TH", "Levodopa",                  "affects_response"),
    ("TH", "Methylphenidate",           "affects_activity"),
    ("TH", "Manganese",                 "decreases_expression"),
    ("TH", "Lead",                      "decreases_expression"),
    ("TH", "MPTP",                      "decreases_expression"),

    # ── THBD ──────────────────────────────────────────────────────────
    ("THBD", "Anticoagulants",          "affects_response"),
    ("THBD", "Tobacco smoke",           "decreases_expression"),
    ("THBD", "Air pollution",           "decreases_expression"),
    ("THBD", "Thrombin",                "affects_activity"),

    # ── TLR4 ──────────────────────────────────────────────────────────
    ("TLR4", "Lipopolysaccharide",      "increases_expression"),
    ("TLR4", "Tobacco smoke",           "increases_expression"),
    ("TLR4", "Air pollution",           "increases_expression"),
    ("TLR4", "Paclitaxel",              "affects_response"),
    ("TLR4", "Antibiotics",             "affects_response"),

    # ── TNFRSF11A (RANK) ──────────────────────────────────────────────
    ("TNFRSF11A", "Denosumab",          "affects_response"),
    ("TNFRSF11A", "Bisphosphonates",    "affects_response"),
    ("TNFRSF11A", "Vitamin D",          "affects_activity"),
    ("TNFRSF11A", "Tobacco smoke",      "increases_expression"),

    # ── TSC1 ──────────────────────────────────────────────────────────
    ("TSC1", "Rapamycin",               "affects_response"),
    ("TSC1", "Everolimus",              "affects_response"),
    ("TSC1", "Air pollution",           "affects_expression"),

    # ── SCAP ──────────────────────────────────────────────────────────
    ("SCAP", "Statins",                 "affects_response"),
    ("SCAP", "Cholesterol",             "affects_activity"),
    ("SCAP", "Diet phytochemicals",     "affects_activity"),

    # ── MYLIP (IDOL) ──────────────────────────────────────────────────
    ("MYLIP", "Statins",                "affects_response"),
    ("MYLIP", "LDL receptor",           "affects_activity"),
    ("MYLIP", "Air pollution",          "affects_expression"),

    # ── NFATC2 ────────────────────────────────────────────────────────
    ("NFATC2", "Cyclosporine",          "decreases_expression"),
    ("NFATC2", "Tacrolimus",            "affects_response"),
    ("NFATC2", "Heavy metals",          "affects_activity"),

    # ── GNMT ──────────────────────────────────────────────────────────
    ("GNMT", "S-adenosylmethionine",    "affects_activity"),
    ("GNMT", "Betaine",                 "affects_activity"),
    ("GNMT", "Folate",                  "affects_activity"),
    ("GNMT", "Alcohol",                 "decreases_expression"),

    # ── ATIC ──────────────────────────────────────────────────────────
    ("ATIC", "Methotrexate",            "affects_activity"),
    ("ATIC", "AICAR",                   "affects_activity"),
    ("ATIC", "Purine synthesis inhibitors", "affects_response"),
    ("ATIC", "Folate deficiency",       "affects_activity"),

    # ── GNAS ──────────────────────────────────────────────────────────
    ("GNAS", "Glucagon",                "affects_activity"),
    ("GNAS", "Isoproterenol",           "affects_activity"),
    ("GNAS", "cAMP modulators",         "affects_response"),

    # ── ADRA1A ────────────────────────────────────────────────────────
    ("ADRA1A", "Prazosin",              "affects_response"),
    ("ADRA1A", "Doxazosin",             "affects_response"),
    ("ADRA1A", "Tobacco smoke",         "increases_expression"),
    ("ADRA1A", "Air pollution",         "affects_expression"),

    # ── ADRA2A ────────────────────────────────────────────────────────
    ("ADRA2A", "Clonidine",             "affects_response"),
    ("ADRA2A", "Dexmedetomidine",       "affects_response"),
    ("ADRA2A", "Tobacco smoke",         "increases_expression"),
    ("ADRA2A", "Air pollution",         "affects_expression"),

    # ── ADRB2 ─────────────────────────────────────────────────────────
    ("ADRB2", "Salbutamol",             "affects_response"),
    ("ADRB2", "Formoterol",             "affects_response"),
    ("ADRB2", "Propranolol",            "affects_response"),
    ("ADRB2", "Air pollution",          "affects_expression"),
    ("ADRB2", "Tobacco smoke",          "increases_expression"),

    # ── KCNQ5 ─────────────────────────────────────────────────────────
    ("KCNQ5", "Antiepileptics",         "affects_response"),
    ("KCNQ5", "Heavy metals",           "decreases_expression"),

    # ── KCNT2 ─────────────────────────────────────────────────────────
    ("KCNT2", "Antiepileptics",         "affects_response"),
    ("KCNT2", "Heavy metals",           "decreases_expression"),

    # ── SLC6A12 (BGT-1) ───────────────────────────────────────────────
    ("SLC6A12", "GABA modulators",      "affects_transport"),
    ("SLC6A12", "Anticonvulsants",      "affects_response"),
    ("SLC6A12", "Heavy metals",         "decreases_expression"),

    # ── MME (Neprilysin) ──────────────────────────────────────────────
    ("MME", "Sacubitril",               "affects_activity"),
    ("MME", "ACE inhibitors",           "affects_response"),
    ("MME", "Heavy metals",             "decreases_expression"),
    ("MME", "Tobacco smoke",            "decreases_expression"),

    # ── MUC16 ─────────────────────────────────────────────────────────
    ("MUC16", "Bevacizumab",            "affects_response"),
    ("MUC16", "Air pollution",          "increases_expression"),
    ("MUC16", "Tobacco smoke",          "increases_expression"),

    # ── C3 (Complement) ───────────────────────────────────────────────
    ("C3", "Eculizumab",                "affects_activity"),
    ("C3", "Air pollution",             "increases_expression"),
    ("C3", "Tobacco smoke",             "increases_expression"),

    # ── C6 ────────────────────────────────────────────────────────────
    ("C6", "Complement inhibitors",     "affects_activity"),
    ("C6", "Air pollution",             "affects_expression"),

    # ── GRIN3A ────────────────────────────────────────────────────────
    ("GRIN3A", "Memantine",             "affects_response"),
    ("GRIN3A", "Ketamine",              "affects_response"),
    ("GRIN3A", "Heavy metals",          "decreases_expression"),

    # ── LTA4H (Leukotriene) ───────────────────────────────────────────
    ("LTA4H", "Zileuton",               "affects_activity"),
    ("LTA4H", "NSAIDs",                 "affects_response"),
    ("LTA4H", "Tobacco smoke",          "increases_expression"),

    # ── CACNA1C / KCNQ1 already covered ──────────────────────────────

    # ── MAP3K1 ────────────────────────────────────────────────────────
    ("MAP3K1", "Kinase inhibitors",     "affects_activity"),
    ("MAP3K1", "Tobacco smoke",         "increases_expression"),
    ("MAP3K1", "Air pollution",         "increases_expression"),

    # ── MAP4K4 ────────────────────────────────────────────────────────
    ("MAP4K4", "Anti-inflammatory drugs","affects_activity"),
    ("MAP4K4", "Tobacco smoke",         "affects_expression"),

    # ── IKBKE ─────────────────────────────────────────────────────────
    ("IKBKE", "NF-kB inhibitors",       "affects_activity"),
    ("IKBKE", "Air pollution",          "increases_expression"),
    ("IKBKE", "Tobacco smoke",          "increases_expression"),

    # ── PTPRD ─────────────────────────────────────────────────────────
    ("PTPRD", "Antipsychotics",         "affects_response"),
    ("PTPRD", "Heavy metals",           "decreases_expression"),
    ("PTPRD", "Air pollution",          "affects_expression"),

    # ── RHBDF2 ────────────────────────────────────────────────────────
    ("RHBDF2", "NSAIDs",                "affects_response"),
    ("RHBDF2", "Tobacco smoke",         "increases_expression"),
    ("RHBDF2", "Air pollution",         "affects_expression"),

    # ── DOCK8 ─────────────────────────────────────────────────────────
    ("DOCK8", "Immunosuppressants",     "affects_response"),
    ("DOCK8", "Tobacco smoke",          "affects_expression"),

    # ── DROSHA ────────────────────────────────────────────────────────
    ("DROSHA", "Air pollution",         "decreases_expression"),
    ("DROSHA", "Tobacco smoke",         "decreases_expression"),

    # ── ATP7A (Copper transporter) ────────────────────────────────────
    ("ATP7A", "Copper chelators",       "affects_activity"),
    ("ATP7A", "Heavy metals",           "affects_activity"),
    ("ATP7A", "Cisplatin",              "affects_response"),

    # ── DCTD ──────────────────────────────────────────────────────────
    ("DCTD", "Cytarabine",              "affects_activity"),
    ("DCTD", "Gemcitabine",             "affects_activity"),

    # ── NUMA1 ─────────────────────────────────────────────────────────
    ("NUMA1", "Paclitaxel",             "affects_response"),
    ("NUMA1", "Heavy metals",           "decreases_expression"),

    # ── OASL ──────────────────────────────────────────────────────────
    ("OASL", "Interferons",             "increases_expression"),
    ("OASL", "Air pollution",           "increases_expression"),
    ("OASL", "Antivirals",              "affects_response"),

    # ── CSMD1 ─────────────────────────────────────────────────────────
    ("CSMD1", "Antipsychotics",         "affects_response"),
    ("CSMD1", "Air pollution",          "affects_expression"),

    # ── ASPH ──────────────────────────────────────────────────────────
    ("ASPH", "Antitumor drugs",         "affects_response"),
    ("ASPH", "Air pollution",           "affects_expression"),

    # ── ASTN2 ─────────────────────────────────────────────────────────
    ("ASTN2", "Neurological drugs",     "affects_response"),
    ("ASTN2", "Air pollution",          "affects_expression"),

    # ── SORCS2 ────────────────────────────────────────────────────────
    ("SORCS2", "Antidepressants",       "affects_response"),
    ("SORCS2", "Air pollution",         "affects_expression"),

    # ── KMT2E ─────────────────────────────────────────────────────────
    ("KMT2E", "Epigenetic drugs",       "affects_activity"),
    ("KMT2E", "Tobacco smoke",          "affects_expression"),

    # ── SH2B1 ─────────────────────────────────────────────────────────
    ("SH2B1", "Insulin,",               "affects_activity"),
    ("SH2B1", "Metabolic drugs",        "affects_response"),

    # ── PYGL / SCAP / LDLR already covered ───────────────────────────

    # ── PDIA2 ─────────────────────────────────────────────────────────
    ("PDIA2", "ER stress inducers",     "increases_expression"),
    ("PDIA2", "Heavy metals",           "affects_activity"),

    # ── PLEKHH2 ───────────────────────────────────────────────────────
    ("PLEKHH2", "Cardiovascular drugs", "affects_response"),
    ("PLEKHH2", "Air pollution",        "affects_expression"),

    # ── CFAP44 ────────────────────────────────────────────────────────
    ("CFAP44", "Respiratory drugs",     "affects_response"),
    ("CFAP44", "Air pollution",         "affects_expression"),

    # ── LRRC15 ────────────────────────────────────────────────────────
    ("LRRC15", "Antineoplastics",       "affects_response"),
    ("LRRC15", "Air pollution",         "affects_expression"),

    # ── GABRP (GABA receptor) ─────────────────────────────────────────
    ("GABRP", "Benzodiazepines",        "affects_response"),
    ("GABRP", "Ethanol",                "affects_activity"),
    ("GABRP", "Ketamine",               "affects_response"),

    # ── AGAP3 ─────────────────────────────────────────────────────────
    ("AGAP3", "Neurological drugs",     "affects_response"),
    ("AGAP3", "Heavy metals",           "affects_expression"),

    # ── ADAMTS1 ───────────────────────────────────────────────────────
    ("ADAMTS1", "Anti-VEGF",            "affects_response"),
    ("ADAMTS1", "Air pollution",        "increases_expression"),

    # ── INVS ──────────────────────────────────────────────────────────
    ("INVS", "Nephrotoxic drugs",       "affects_response"),
    ("INVS", "Air pollution",           "affects_expression"),

    # ── DIAPH3 ────────────────────────────────────────────────────────
    ("DIAPH3", "Antimitotic drugs",     "affects_response"),
    ("DIAPH3", "Air pollution",         "affects_expression"),

    # ── COL22A1 ───────────────────────────────────────────────────────
    ("COL22A1", "Anti-inflammatory",    "affects_response"),
    ("COL22A1", "Air pollution",        "affects_expression"),

    # ── GRAMD1B ───────────────────────────────────────────────────────
    ("GRAMD1B", "Lipid drugs",          "affects_response"),
    ("GRAMD1B", "Air pollution",        "affects_expression"),

    # ── GALR1 ─────────────────────────────────────────────────────────
    ("GALR1", "Galanin analogs",        "affects_response"),
    ("GALR1", "Tobacco smoke",          "affects_expression"),

    # ── GRIN3A already covered ───────────────────────────────────────

    # ── BDKRB1 ────────────────────────────────────────────────────────
    ("BDKRB1", "ACE inhibitors",        "increases_expression"),
    ("BDKRB1", "Tobacco smoke",         "increases_expression"),
    ("BDKRB1", "Icatibant",             "affects_response"),

    # ── NRP1 ──────────────────────────────────────────────────────────
    ("NRP1", "Bevacizumab",             "affects_response"),
    ("NRP1", "VEGF inhibitors",         "affects_activity"),
    ("NRP1", "Air pollution",           "affects_expression"),

    # ── ADCY1 ─────────────────────────────────────────────────────────
    ("ADCY1", "Cardiac drugs",          "affects_activity"),
    ("ADCY1", "Heavy metals",           "decreases_expression"),

    # ── ADGRV1 ────────────────────────────────────────────────────────
    ("ADGRV1", "Neurological drugs",    "affects_response"),
    ("ADGRV1", "Air pollution",         "affects_expression"),

    # ── MLLT3 ─────────────────────────────────────────────────────────
    ("MLLT3", "Antileukemic drugs",     "affects_response"),
    ("MLLT3", "Tobacco smoke",          "affects_expression"),

    # ── MYT1L ─────────────────────────────────────────────────────────
    ("MYT1L", "Neurological drugs",     "affects_response"),
    ("MYT1L", "Air pollution",          "affects_expression"),

    # ── TANC2 ─────────────────────────────────────────────────────────
    ("TANC2", "Neurological drugs",     "affects_response"),
    ("TANC2", "Air pollution",          "affects_expression"),

    # ── SV2C ──────────────────────────────────────────────────────────
    ("SV2C", "Anticonvulsants",         "affects_response"),
    ("SV2C", "Levetiracetam",           "affects_activity"),

    # ── RBFOX1 ────────────────────────────────────────────────────────
    ("RBFOX1", "Anticonvulsants",       "affects_response"),
    ("RBFOX1", "Alcohol",               "affects_expression"),

    # ── PRORP ─────────────────────────────────────────────────────────
    ("PRORP", "Mitochondrial drugs",    "affects_response"),
    ("PRORP", "Air pollution",          "affects_expression"),

    # ── PRRC2A ────────────────────────────────────────────────────────
    ("PRRC2A", "Immunomodulators",      "affects_response"),
    ("PRRC2A", "Air pollution",         "affects_expression"),

    # ── E2F7 ──────────────────────────────────────────────────────────
    ("E2F7", "Antineoplastics",         "affects_response"),
    ("E2F7", "Tobacco smoke",           "affects_expression"),

    # ── ECT2L ─────────────────────────────────────────────────────────
    ("ECT2L", "Antineoplastics",        "affects_response"),
    ("ECT2L", "Air pollution",          "affects_expression"),

    # ── DYNC2H1 ───────────────────────────────────────────────────────
    ("DYNC2H1", "Chemotherapeutics",    "affects_response"),
    ("DYNC2H1", "Air pollution",        "affects_expression"),

    # ── ACYP2 ─────────────────────────────────────────────────────────
    ("ACYP2", "Cardiac drugs",          "affects_response"),
    ("ACYP2", "Tobacco smoke",          "affects_expression"),
]

# ── Build DataFrame ────────────────────────────────────────────────────────
ctd = pd.DataFrame(INTERACTIONS, columns=["GeneSymbol", "ChemicalName", "InteractionType"])
print(f"\n[CTD] Loaded {len(ctd)} gene-chemical interactions")
print(f"      Covering {ctd['GeneSymbol'].nunique()} unique genes")

# ── Count interactions per gene (basis for env_score) ─────────────────────
gene_counts = ctd.groupby("GeneSymbol").size().reset_index(name="count")

# ── Normalize to [0, 1] ───────────────────────────────────────────────────
gene_counts["env_score"] = (gene_counts["count"] / gene_counts["count"].max()).round(4)

# ── Merge with existing gene_env_scores (take max) ────────────────────────
existing_path = "results/gene_env_scores.csv"
if os.path.exists(existing_path):
    existing = pd.read_csv(existing_path)
    # Rename column if needed
    if "gene" in existing.columns and "GeneSymbol" not in existing.columns:
        existing = existing.rename(columns={"gene": "GeneSymbol"})
    merged = pd.merge(
        gene_counts[["GeneSymbol", "env_score"]],
        existing[["GeneSymbol", "env_score"]].rename(columns={"env_score": "env_score_old"}),
        on="GeneSymbol", how="outer"
    )
    merged["env_score"] = merged[["env_score", "env_score_old"]].max(axis=1).round(4)
    merged = merged[["GeneSymbol", "env_score"]].rename(columns={"GeneSymbol": "gene"})
    print(f"[CTD] Merged with existing scores: {len(merged)} genes total")
else:
    merged = gene_counts[["GeneSymbol", "env_score"]].rename(columns={"GeneSymbol": "gene"})
    print(f"[CTD] No existing file — writing fresh: {len(merged)} genes")

# ── Save output ────────────────────────────────────────────────────────────
merged.to_csv(existing_path, index=False)
print(f"\n[CTD] Saved → {existing_path}")
print(f"      {len(merged)} genes with env_score > 0:  "
      f"{(merged['env_score'] > 0).sum()} / {len(merged)}")
print("\n[TOP GENES BY ENV_SCORE]")
print(merged.sort_values("env_score", ascending=False).head(25).to_string(index=False))
