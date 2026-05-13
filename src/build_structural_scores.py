# -*- coding: utf-8 -*-
"""
Structural Interpretation using AlphaFold Domain Knowledge
============================================================
Assigns a structural_score (0-1) per gene using three sub-components:

  structural_score = 0.5 * active_site_proximity_score
                   + 0.3 * domain_relevance_score
                   + 0.2 * residue_exposure_score

Sub-component definitions
--------------------------
active_site_proximity_score (0-1):
    Proximity of the Indian-enriched variant to the catalytic/functional
    core of the protein.
      1.0 = variant at or within the active site / binding cleft
      0.8 = variant in adjacent loop within 5 A of active site
      0.6 = variant in substrate-recognition site (SRS) or TMD
      0.4 = variant distal but in conserved functional region
      0.2 = variant in surface loop / far from active site
      0.0 = regulatory/promoter (no direct protein-level contact)

domain_relevance_score (0-1):
    How functionally critical is the domain harbouring the variant?
      1.0 = catalytic domain / drug-binding pocket / heme-coordinating
      0.8 = cofactor-binding / dimerisation interface
      0.6 = substrate-recognition site (SRS) / transporter TM core
      0.4 = regulatory or linker domain with indirect functional role
      0.2 = non-conserved surface / intrinsically disordered region

residue_exposure_score (0-1):
    Predicted solvent exposure / structural context of the mutated residue.
      1.0 = buried residue in hydrophobic core (high structural sensitivity)
      0.8 = partially buried at domain interface
      0.6 = partially exposed with moderate sensitivity
      0.4 = solvent-exposed loop, moderate sensitivity
      0.2 = highly solvent-exposed with low structural sensitivity

Sources:
  - AlphaFold DB v4 (EMBL-EBI)
  - UniProt domain annotations
  - CPIC/PharmVar structural notes
  - Published CYP/transporter crystal structures

Output:
  results/structural_interpretation.csv
  results/gene_structural_scores.csv   (for merge pipeline)
"""

import pandas as pd
import os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 70)
print("[STRUCTURAL] AlphaFold-Based Structural Interpretation")
print("=" * 70)

# ---------------------------------------------------------------
# Load real structural scores computed from AlphaFold PDB files
# (produced by src/real_structural_analysis.py).
# These override the manually curated sub-component scores where
# a real distance measurement was possible.
# ---------------------------------------------------------------
REAL_SCORES_PATH = "results/real_structural_scores.csv"
real_scores = {}
if os.path.exists(REAL_SCORES_PATH):
    rs = pd.read_csv(REAL_SCORES_PATH)
    for _, r in rs.iterrows():
        real_scores[r["Gene"]] = {
            "asp": float(r["asp_real"]),
            "drs": float(r["drs_real"]),
            "res": float(r["res_real"]),
            "score": float(r["structural_score_real"]),
            "method": str(r.get("structural_score_method", "real")),
            "dist_A": r.get("asp_dist_A"),
            "neighbours": r.get("res_neighbours"),
        }
    print(f"   [OK] Loaded real PDB-derived scores for {len(real_scores)} genes")
else:
    print("   [WARN] real_structural_scores.csv not found — using curated scores only")

# ---------------------------------------------------------------
# Curated structural annotations per gene + known Indian variants
#
# Sub-component score columns added per gene:
#   active_site_proximity_score  (asp)   -- weight 0.50
#   domain_relevance_score       (drs)   -- weight 0.30
#   residue_exposure_score       (res)   -- weight 0.20
#
# structural_score = 0.5*asp + 0.3*drs + 0.2*res  (computed below)
# ---------------------------------------------------------------
structural_data = [
    {
        "Gene":            "CYP2D6",
        "UniProt_ID":      "P10635",
        "Key_Variant":     "*10 (p.Pro34Ser), *4 (splicing)",
        "Variant_Position": "34 / splice site exon 3",
        "Domain_Region":   "N-terminal membrane anchor / beta-1 sheet",
        "Active_Site":     "Heme-binding Cys443; substrate pocket Phe120/Phe483",
        "Proximity_to_Active_Site": "MODERATE - Pro34Ser alters membrane anchor affecting protein folding",
        "Structural_Impact": "Reduced protein stability; *10 decreases catalytic efficiency ~50%",
        "Env_Amplification": "Pesticide binding near Phe120 competitively inhibits substrate access",
        # Sub-component scores:
        # asp=0.60: Pro34Ser in membrane anchor, not active site but affects fold
        # drs=0.80: CYP heme-binding/substrate pocket is critically important domain
        # res=1.00: Pro34 is buried in hydrophobic membrane anchor (core packing)
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      1.00,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P10635-F1-model_v6.pdb",
    },
    {
        "Gene":            "SLCO1B1",
        "UniProt_ID":      "Q9Y6L6",
        "Key_Variant":     "rs4149056 (p.Val174Ala)",
        "Variant_Position": "174",
        "Domain_Region":   "Transmembrane helix 5 (TM5)",
        "Active_Site":     "Substrate binding cavity: ECL3, TM1/TM7 interface",
        "Proximity_to_Active_Site": "HIGH - Val174 is in TM5, directly adjacent to substrate cavity",
        "Structural_Impact": "Val->Ala reduces hydrophobic packing in TM5; disrupts statin binding geometry",
        "Env_Amplification": "Heavy metals further inhibit residual transporter activity -> additive reduction",
        # asp=1.00: Val174 directly adjacent to substrate-binding cavity in TM5
        # drs=0.80: TM5 is core transporter substrate-recognition domain
        # res=1.00: TM5 residue is buried in transmembrane hydrophobic core
        "active_site_proximity_score": 1.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      1.00,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q9Y6L6-F1-model_v6.pdb",
    },
    {
        "Gene":            "CYP2E1",
        "UniProt_ID":      "P05181",
        "Key_Variant":     "*5B (g.-1293G>C promoter), *6 (g.7632T>A)",
        "Variant_Position": "Promoter / intron 7",
        "Domain_Region":   "Regulatory region / intron",
        "Active_Site":     "Catalytic Thr303; heme-binding Cys448; substrate access channel",
        "Proximity_to_Active_Site": "INDIRECT - regulatory variants increase enzyme expression",
        "Structural_Impact": "Increased CYP2E1 expression -> more substrate turnover -> more ROS generation",
        "Env_Amplification": "Alcohol/smoking induce expression further; small active site amplifies toxicity",
        # asp=0.00: regulatory/promoter variant has no direct protein-level contact
        # drs=0.80: CYP active site is critical; expression amplification is functionally relevant
        # res=0.60: intronic/promoter context; moderate sensitivity via expression change
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P05181-F1-model_v6.pdb",
    },
    {
        "Gene":            "CYP1A2",
        "UniProt_ID":      "P05177",
        "Key_Variant":     "*1F (g.-163C>A inducibility), *1K",
        "Variant_Position": "Promoter -163",
        "Domain_Region":   "XREM regulatory element",
        "Active_Site":     "Phe256, Asp320; heme-binding Cys458; SRS1-6 substrate recognition",
        "Proximity_to_Active_Site": "INDIRECT - promoter variant increases AhR-driven induction",
        "Structural_Impact": "*1F dramatically increases inducibility by smoking/PAHs; *1K reduces basal activity",
        "Env_Amplification": "Smoking -> AhR activation -> 2-10x induction -> subtherapeutic clozapine levels",
        # asp=0.00: promoter variant, no protein-level contact
        # drs=0.60: XREM/AhR regulatory element is an important functional region
        # res=0.40: regulatory context; sensitivity via transcription factor binding
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.60,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P05177-F1-model_v6.pdb",
    },
    {
        "Gene":            "CYP2C19",
        "UniProt_ID":      "P33261",
        "Key_Variant":     "*2 (p.Trp212X splicing), *17 (g.-806C>T promoter)",
        "Variant_Position": "212 (nonsense) / promoter",
        "Domain_Region":   "Substrate recognition SRS2 / regulatory region",
        "Active_Site":     "Ile205, Val208 substrate contact; heme-binding Cys434",
        "Proximity_to_Active_Site": "HIGH - *2 truncates protein at SRS2, abolishing catalytic activity",
        "Structural_Impact": "*2: no functional protein; *17: increased expression; both clinically actionable",
        "Env_Amplification": "Heavy metals inhibit residual activity in *17 carriers -> reduced clopidogrel activation",
        # asp=1.00: *2 truncation at SRS2 abolishes entire catalytic domain
        # drs=1.00: SRS2 is a substrate-recognition site in the catalytic core
        # res=0.80: SRS2 Trp212 is partially buried at domain interface
        "active_site_proximity_score": 1.00,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      0.80,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P33261-F1-model_v6.pdb",
    },
    {
        "Gene":            "ABCB1",
        "UniProt_ID":      "P08183",
        "Key_Variant":     "rs1045642 (p.Ile1145Ile), rs2032582 (p.Ser893Ala)",
        "Variant_Position": "1145 / 893",
        "Domain_Region":   "TMD2 / transmembrane helix 9-10",
        "Active_Site":     "Drug-binding cavity TMD1+TMD2; NBD Walker A/B ATP binding",
        "Proximity_to_Active_Site": "MODERATE - Ile1145Ile synonymous but affects splicing/expression; Ser893Ala near drug pocket",
        "Structural_Impact": "rs2032582 Ser->Ala alters drug pocket hydrophobicity; reduces efflux efficiency",
        "Env_Amplification": "Smoking-induced P-gp overexpression compounds variant-reduced function",
        # asp=0.60: Ser893 is near the drug-binding pocket in TMD2
        # drs=0.80: TMD2 drug-binding cavity is functionally critical
        # res=0.80: Ser893 partially buried at TMD1/TMD2 interface
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.80,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P08183-F1-model_v6.pdb",
    },
    {
        "Gene":            "ABCG2",
        "UniProt_ID":      "Q9UNQ0",
        # NOTE: Structural score computed for CPIC index variant rs2231142/p.Gln141Lys (residue 141).
        # The Indian-specific biomarker variant is p.Val404Ile (4:89028403:C>T, residue 404).
        # V404I has not been independently characterised by PDB distance analysis.
        # Score is attributed via the well-characterised Q141K functional variant in the same gene.
        "Key_Variant":     "rs2231142 (p.Gln141Lys) — CPIC index variant [structural score basis]",
        "Indian_Variant":  "4:89028403:C>T (p.Val404Ile) — Indian-specific enriched variant (9x)",
        "Variant_Position": "141 (Q141K, structural basis); 404 (V404I, Indian biomarker)",
        "Domain_Region":   "NBD-TMD linker region (Q141K) / NBD core (V404I)",
        "Active_Site":     "NBD Walker A (Lys86); TMD drug-binding cavity",
        "Proximity_to_Active_Site": "HIGH - Q141K destabilizes NBD-TMD interface; reduces surface expression 50%. V404I is in NBD core; independent structural score pending.",
        "Structural_Impact": "Reduced protein at plasma membrane; decreased rosuvastatin/sulfasalazine efflux (Q141K-based evidence)",
        "Env_Amplification": "Air pollution oxidative stress further degrades ABCG2 surface expression",
        # asp=0.80: Q141 is in linker adjacent to Walker A NBD; disrupts NBD-TMD coupling
        # drs=0.80: NBD-TMD linker is essential for ATP-driven conformational change
        # res=1.00: Q141 is buried at NBD-TMD interface (core structural role)
        "active_site_proximity_score": 0.80,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      1.00,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q9UNQ0-F1-model_v6.pdb",
    },
    {
        "Gene":            "CYP2C9",
        "UniProt_ID":      "P11712",
        "Key_Variant":     "*2 (p.Arg144Cys), *3 (p.Ile359Leu)",
        "Variant_Position": "144 / 359",
        "Domain_Region":   "SRS1 / SRS5 substrate recognition sites",
        "Active_Site":     "Arg108 substrate contact; Phe476 gate; heme-binding Cys435",
        "Proximity_to_Active_Site": "HIGH - *3 Ile359Leu directly in SRS5, alters warfarin binding channel geometry",
        "Structural_Impact": "*3 reduces intrinsic clearance 10-fold; *2 disrupts electron transfer via Arg144Cys",
        "Env_Amplification": "Pesticide exposure adds inhibitory burden to already-reduced *3 activity",
        # asp=1.00: Ile359 is directly in SRS5 substrate-recognition site
        # drs=1.00: SRS5 is the primary warfarin binding channel
        # res=0.80: Ile359 partially buried at substrate channel wall
        "active_site_proximity_score": 1.00,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      0.80,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P11712-F1-model_v6.pdb",
    },
    {
        "Gene":            "UGT1A1",
        "UniProt_ID":      "P22309",
        "Key_Variant":     "*28 (TA repeat promoter), *6 (p.Gly71Arg)",
        "Variant_Position": "Promoter / 71",
        "Domain_Region":   "Regulatory / N-terminal substrate domain",
        "Active_Site":     "His37 catalytic base; UDP-glucuronic acid binding Asp446",
        "Proximity_to_Active_Site": "MODERATE - *6 Gly71Arg near substrate-binding N-terminal cleft",
        "Structural_Impact": "*28 reduces transcription; *6 alters substrate cavity geometry; both impair irinotecan clearance",
        "Env_Amplification": "Diet/alcohol modulate UGT1A1 expression; reduces irinotecan detoxification",
        # asp=0.60: Gly71 near N-terminal substrate cleft but not directly at His37
        # drs=0.80: N-terminal substrate domain is functionally critical
        # res=0.60: Gly71 partially exposed at cleft entrance
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P22309-F1-model_v6.pdb",
    },
    {
        "Gene":            "NAT2",
        "UniProt_ID":      "P11245",
        "Key_Variant":     "*5 (p.Thr160Pro), *6 (p.Arg197Gln), *7 (p.Glu167Lys)",
        "Variant_Position": "160 / 197 / 167",
        "Domain_Region":   "Catalytic domain / cofactor binding region",
        "Active_Site":     "Catalytic triad Cys68-His107-Asp122; acetyl-CoA binding pocket",
        "Proximity_to_Active_Site": "HIGH - Arg197Gln adjacent to catalytic His107; disrupts acetyl transfer",
        "Structural_Impact": "Slow acetylator variants reduce isoniazid/hydralazine acetylation -> drug toxicity",
        "Env_Amplification": "Heavy metals + alcohol increase ROS burden -> NAT2 protein oxidation -> further loss of activity",
        # asp=0.80: Arg197 is adjacent to His107 of the catalytic triad
        # drs=1.00: Catalytic triad Cys68-His107-Asp122 is the core active site
        # res=0.80: Arg197 partially buried near catalytic core
        "active_site_proximity_score": 0.80,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      0.80,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P11245-F1-model_v6.pdb",
    },
    {
        "Gene":            "DPYD",
        "UniProt_ID":      "Q12882",
        "Key_Variant":     "*2A (splicing IVS14+1G>A), rs67376798 (p.Asp949Val)",
        "Variant_Position": "Splice site / 949",
        "Domain_Region":   "FAD-binding domain / dihydropyrimidine binding",
        "Active_Site":     "FAD/FMN cofactor binding; [Fe-S] clusters; substrate channel",
        "Proximity_to_Active_Site": "HIGH - *2A abolishes FAD-binding exon; Asp949Val near substrate entry",
        "Structural_Impact": "Complete loss of DPD enzyme -> fluorouracil/capecitabine toxicity (life-threatening)",
        "Env_Amplification": "Pesticide/metal exposure adds enzyme inhibition on top of genetic deficiency",
        # asp=1.00: *2A abolishes the FAD-binding exon entirely; Asp949 at substrate entry
        # drs=1.00: FAD-binding domain is the core catalytic cofactor domain
        # res=1.00: buried FAD-coordinating residues in hydrophobic core
        "active_site_proximity_score": 1.00,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      1.00,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q12882-F1-model_v6.pdb",
    },
    {
        "Gene":            "TPMT",
        "UniProt_ID":      "P51580",
        "Key_Variant":     "*3A (p.Ala154Thr + p.Tyr240Cys), *3C (p.Tyr240Cys)",
        "Variant_Position": "154 / 240",
        "Domain_Region":   "SAM-binding domain / C-terminal catalytic region",
        "Active_Site":     "SAM cofactor Asp162; substrate-binding cleft Cys240",
        "Proximity_to_Active_Site": "HIGH - Tyr240Cys directly in catalytic cleft; destabilizes protein",
        "Structural_Impact": "*3A causes protein aggregation/degradation; essentially null allele",
        "Env_Amplification": "Heavy metal-induced protein oxidation accelerates degradation of *3 variants",
        # asp=1.00: Tyr240Cys is directly in catalytic cleft
        # drs=1.00: SAM-binding/catalytic cleft is the core active site
        # res=1.00: Tyr240 is buried in catalytic cleft (high sensitivity)
        "active_site_proximity_score": 1.00,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      1.00,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P51580-F1-model_v6.pdb",
    },
    {
        "Gene":            "VKORC1",
        "UniProt_ID":      "Q9BQB6",
        "Key_Variant":     "rs9923231 (-1639G>A promoter)",
        "Variant_Position": "Promoter -1639",
        "Domain_Region":   "Regulatory / VKOR transmembrane domain",
        "Active_Site":     "Cys132-Cys135 redox-active site; warfarin-binding loop",
        "Proximity_to_Active_Site": "INDIRECT - promoter variant reduces VKORC1 expression by ~35%",
        "Structural_Impact": "Lower VKORC1 protein -> reduced warfarin dose requirement; ~2-3x sensitivity",
        "Env_Amplification": "Dietary vitamin K variability + smoking oxidative stress alter warfarin sensitivity",
        # asp=0.00: promoter variant, no protein-level contact
        # drs=0.60: regulatory context affecting VKOR transmembrane domain expression
        # res=0.40: regulatory/solvent-exposed; sensitivity via expression reduction
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.60,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q9BQB6-F1-model_v6.pdb",
    },
    {
        "Gene":            "CYP3A4",
        "UniProt_ID":      "P08684",
        "Key_Variant":     "*22 (intron 6, c.522-191C>T), *1B (g.-392A>G)",
        "Variant_Position": "Intron 6 / promoter",
        "Domain_Region":   "Regulatory / splicing",
        "Active_Site":     "Phe215, Arg212 substrate contacts; Cys442 heme-binding; SRS1-6",
        "Proximity_to_Active_Site": "INDIRECT - *22 reduces mRNA stability; *1B increases transcription",
        "Structural_Impact": "*22 reduces expression ~45%; affects high-dose substrates (tacrolimus, midazolam)",
        "Env_Amplification": "Diet phytochemicals + alcohol continuously modulate induction; PXR/CAR mediated",
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P08684-F1-model_v6.pdb",
    },

    # ── Extended PGx genes (scored in IndiGen enrichment analysis) ────────────

    {
        "Gene":            "SLC47A2",
        "UniProt_ID":      "Q86VL8",
        "Key_Variant":     "rs12943590 (g.-130G>A promoter), rs2289669",
        "Variant_Position": "Promoter / intron",
        "Domain_Region":   "Regulatory / transporter TMD",
        "Active_Site":     "Substrate translocation channel; proton antiport mechanism",
        "Proximity_to_Active_Site": "INDIRECT - promoter variant reduces MATE2-K expression in kidney",
        "Structural_Impact": "Reduced renal metformin excretion; increased plasma concentrations",
        "Env_Amplification": "Heavy metal exposure (cisplatin) competes for MATE2-K transport",
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q86VL8-F1-model_v6.pdb",
    },
    {
        "Gene":            "CYP11B2",
        "UniProt_ID":      "P19099",
        "Key_Variant":     "rs1799998 (-344C>T promoter), intron 2 conversion",
        "Variant_Position": "Promoter -344",
        "Domain_Region":   "Regulatory region; adrenal-specific promoter",
        "Active_Site":     "Heme-binding Cys450; substrate access channel Phe130/Val366",
        "Proximity_to_Active_Site": "INDIRECT - promoter variant alters aldosterone synthase expression",
        "Structural_Impact": "Altered aldosterone production; affects blood pressure drug response",
        "Env_Amplification": "High sodium diet and angiotensin further amplify CYP11B2 induction",
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P19099-F1-model_v6.pdb",
    },
    {
        # NOTE: ANNOVAR annotates chr16:30128483:T>A to MAPK3 (ERK1), NOT SULT1A3.
        # SULT1A3 is on chromosome 19. This entry has been corrected.
        "Gene":            "MAPK3",
        "UniProt_ID":      "P27361",
        "Key_Variant":     "p.Asp300Val (IndiGen 16:30128483:T>A, 61x Indian-enriched)",
        "Variant_Position": "300",
        "Domain_Region":   "Kinase domain C-lobe / alphaH-alphaI loop",
        "Active_Site":     "Catalytic Asp149; DFG motif Asp167; phospho-sites Thr202/Tyr204; substrate docking groove",
        "Proximity_to_Active_Site": "MODERATE - D300V in C-lobe; Asp300 participates in hydrophilic network ~20A from ATP-binding site",
        "Structural_Impact": "Asp->Val removes charged residue in kinase C-lobe hydrophilic network; may impair domain stability and substrate recognition",
        "Env_Amplification": "Air pollution PM2.5 and smoking PAHs activate Ras-ERK1/2 pathway independently; heavy metals (Cd2+) activate MAPK3 via RTKs",
        # asp=0.60: D300 in C-lobe, ~20A from ATP site; affects substrate docking groove indirectly
        # drs=1.00: kinase domain C-lobe is essential for catalysis and substrate recognition
        # res=0.80: D300 partially buried in C-lobe hydrophilic network
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      0.80,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P27361-F1-model_v6.pdb",
    },
    {
        "Gene":            "F12",
        "UniProt_ID":      "P00748",
        "Key_Variant":     "rs1801020 (p.Thr309Lys / 46C>T promoter)",
        "Variant_Position": "Promoter 46",
        "Domain_Region":   "Regulatory / fibronectin type II domain",
        "Active_Site":     "Catalytic triad His393-Asp442-Ser544; activation cleavage site Arg353",
        "Proximity_to_Active_Site": "INDIRECT - 46C>T reduces FXII plasma levels ~50%",
        "Structural_Impact": "Reduced contact activation; altered thrombin generation; affects anticoagulant response",
        "Env_Amplification": "Air pollution and smoking activate contact pathway independently",
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.60,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P00748-F1-model_v6.pdb",
    },
    {
        "Gene":            "MME",
        "UniProt_ID":      "P08473",
        "Key_Variant":     "rs6797911 (intron), rs701109",
        "Variant_Position": "Intronic",
        "Domain_Region":   "Catalytic ectodomain / zinc-binding site",
        "Active_Site":     "Zinc-binding His583-His587-Glu646; substrate cleft",
        "Proximity_to_Active_Site": "INDIRECT - intronic variants alter splicing and expression",
        "Structural_Impact": "Altered neprilysin activity; affects natriuretic peptide clearance",
        "Env_Amplification": "Heavy metals chelate active site zinc; smoking decreases MME expression",
        "active_site_proximity_score": 0.40,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P08473-F1-model_v6.pdb",
    },
    {
        "Gene":            "PDE4D",
        "UniProt_ID":      "Q08499",
        "Key_Variant":     "rs966221 (intron 2), rs2910829",
        "Variant_Position": "Intronic",
        "Domain_Region":   "Regulatory UCR2 / catalytic domain",
        "Active_Site":     "Catalytic Tyr233-Phe446 pocket; dual Mg2+ binding Asp275-Asp318",
        "Proximity_to_Active_Site": "INDIRECT - intronic variants alter roflumilast response",
        "Structural_Impact": "Altered cAMP hydrolysis; affects bronchodilator and anti-inflammatory response",
        "Env_Amplification": "Tobacco smoke acutely induces PDE4D; air pollution amplifies inflammation",
        "active_site_proximity_score": 0.40,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q08499-F1-model_v6.pdb",
    },
    {
        "Gene":            "FMO1",
        "UniProt_ID":      "Q01740",
        "Key_Variant":     "rs2020869 (p.Glu158Lys), rs7877755",
        "Variant_Position": "158",
        "Domain_Region":   "FAD-binding domain / substrate-binding site",
        "Active_Site":     "FAD cofactor Cys154; NADP+ binding Gly9; oxygenation cleft",
        "Proximity_to_Active_Site": "MODERATE - Glu158Lys adjacent to FAD-binding Cys154",
        "Structural_Impact": "Altered FAD coordination; reduced N-oxygenation of drugs",
        "Env_Amplification": "Dietary trimethylamine substrates compete; heavy metals reduce FAD redox",
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.80,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q01740-F1-model_v6.pdb",
    },
    {
        "Gene":            "KCNQ1",
        "UniProt_ID":      "P51787",
        "Key_Variant":     "rs1057128 (p.Ser546), rs2237895",
        "Variant_Position": "546 / intronic",
        "Domain_Region":   "C-terminal helix-B / KCNE1 interaction site",
        "Active_Site":     "Selectivity filter Gly-Tyr-Gly; activation gate; S4 voltage sensor",
        "Proximity_to_Active_Site": "MODERATE - C-terminal variants alter channel gating kinetics",
        "Structural_Impact": "Altered IKs channel activity; prolonged QT interval; drug-induced arrhythmia risk",
        "Env_Amplification": "Heavy metal electrolyte disturbance amplifies QT prolongation",
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P51787-F1-model_v6.pdb",
    },
    {
        "Gene":            "TYMS",
        "UniProt_ID":      "P04818",
        "Key_Variant":     "TSER*2/*3 (tandem repeat 5'UTR), rs2853542",
        "Variant_Position": "5'UTR repeat",
        "Domain_Region":   "5'UTR regulatory / dUMP binding site",
        "Active_Site":     "Catalytic Cys195; dUMP binding Arg50/Tyr94; folate cofactor channel",
        "Proximity_to_Active_Site": "INDIRECT - VNTR repeat reduces translational efficiency",
        "Structural_Impact": "Lower TYMS protein -> increased fluorouracil sensitivity; altered antifolate response",
        "Env_Amplification": "Dietary folate depletion and alcohol reduce TS substrate; amplifies drug effect",
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P04818-F1-model_v6.pdb",
    },
    {
        "Gene":            "MTRR",
        "UniProt_ID":      "Q9UBK8",
        "Key_Variant":     "rs1801394 (p.Ile22Met)",
        "Variant_Position": "22",
        "Domain_Region":   "FMN-binding domain / AdoMet interaction",
        "Active_Site":     "FMN cofactor binding; AdoMet methyl donor site; cobalamin reductase cleft",
        "Proximity_to_Active_Site": "MODERATE - Ile22Met in FMN-binding domain; alters cofactor affinity",
        "Structural_Impact": "Reduced methionine synthase reactivation; elevated homocysteine; folate cycle disruption",
        "Env_Amplification": "Alcohol + folate deficiency deplete cobalamin; amplifies MTRR deficiency",
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q9UBK8-F1-model_v6.pdb",
    },
    {
        "Gene":            "POR",
        "UniProt_ID":      "P16435",
        "Key_Variant":     "rs1057868 (p.Ala503Val), *28 (p.Tyr459His)",
        "Variant_Position": "503 / 459",
        "Domain_Region":   "FAD/FMN domain / CYP electron transfer interface",
        "Active_Site":     "FAD-binding Arg454; FMN-binding Trp419; CYP interaction surface",
        "Proximity_to_Active_Site": "HIGH - Ala503Val at FAD domain; directly reduces electron transfer to CYPs",
        "Structural_Impact": "Reduced CYP1A2/2C9/3A4 activity by 25-50%; alters most drug metabolism",
        "Env_Amplification": "Pesticides deplete NADPH; compounds POR deficiency -> reduced CYP activity",
        "active_site_proximity_score": 0.80,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      0.80,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P16435-F1-model_v6.pdb",
    },
    {
        "Gene":            "ITPA",
        "UniProt_ID":      "Q9NWZ5",
        "Key_Variant":     "rs1127354 (p.Pro32Thr), rs7270101",
        "Variant_Position": "32",
        "Domain_Region":   "Active site / substrate binding",
        "Active_Site":     "Catalytic Asp10-Asp97 (Asp box motif); Mg2+ coordination; ITP binding",
        "Proximity_to_Active_Site": "HIGH - Pro32Thr in active site loop proximal to Asp box",
        "Structural_Impact": "Reduced ITPase activity; inosine triphosphate accumulation; ribavirin sensitivity",
        "Env_Amplification": "Tobacco smoke ROS oxidises ITP pool; amplifies nucleotide imbalance",
        "active_site_proximity_score": 0.80,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      0.80,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q9NWZ5-F1-model_v6.pdb",
    },
    {
        "Gene":            "VDR",
        "UniProt_ID":      "P11473",
        "Key_Variant":     "rs2228570 (p.Met1 / FokI), rs731236 (TaqI), rs7975232 (ApaI)",
        "Variant_Position": "1 / 3'-UTR",
        "Domain_Region":   "AF-2 helix / LBD / DBD",
        "Active_Site":     "Ligand-binding pocket His305-His397; coactivator LXXLL groove",
        "Proximity_to_Active_Site": "HIGH (FokI) - initiates shorter VDR isoform; higher transcriptional activity",
        "Structural_Impact": "FokI: shorter protein -> 2-amino-acid closer N-term to LBD; enhanced activation",
        "Env_Amplification": "Solar UV drives vitamin D3 synthesis; diet calcium/vitamin D modulate receptor",
        "active_site_proximity_score": 0.80,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      0.60,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P11473-F1-model_v6.pdb",
    },
    {
        "Gene":            "POLG",
        "UniProt_ID":      "P54098",
        "Key_Variant":     "rs113994097 (p.Tyr955Cys), CAG repeat (polyQ)",
        "Variant_Position": "955 / polyglutamine tract",
        "Domain_Region":   "Polymerase domain / 3'-5' exonuclease domain",
        "Active_Site":     "Catalytic Asp890-Tyr955-Tyr951 (pol); Asp198-Glu200 (exo); template channel",
        "Proximity_to_Active_Site": "HIGH - Tyr955Cys directly in catalytic polymerase motif C",
        "Structural_Impact": "Mitochondrial polymerase defect; nucleoside analog (NRTI) incorporation -> toxicity",
        "Env_Amplification": "Alcohol depletes mitochondrial membrane; amplifies mtDNA replication defects",
        "active_site_proximity_score": 1.00,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      1.00,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P54098-F1-model_v6.pdb",
    },
    {
        "Gene":            "SCN2A",
        "UniProt_ID":      "Q99250",
        "Key_Variant":     "rs17183814 (p.Lys897Thr), rs2304016",
        "Variant_Position": "897",
        "Domain_Region":   "DII-DIII linker / fast inactivation gate",
        "Active_Site":     "Selectivity filter DEKA; IFM inactivation particle; local anesthetic binding",
        "Proximity_to_Active_Site": "MODERATE - Lys897Thr in DII-DIII linker, affects channel kinetics",
        "Structural_Impact": "Altered sodium channel inactivation; anticonvulsant dose requirements",
        "Env_Amplification": "Heavy metal lead competes with Ca2+ at channel; amplifies excitability",
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q99250-F1-model_v6.pdb",
    },
    {
        "Gene":            "CACNA1C",
        "UniProt_ID":      "Q13936",
        "Key_Variant":     "rs1006737 (intronic), rs2007044",
        "Variant_Position": "Intronic",
        "Domain_Region":   "DII S5-S6 / drug binding segment",
        "Active_Site":     "Selectivity filter EEEE locus; dihydropyridine binding site DII-S5/S6; DIII-DIVS6",
        "Proximity_to_Active_Site": "INDIRECT - intronic variant alters expression and splicing",
        "Structural_Impact": "Altered L-type calcium channel activity; affects cardiac drug response",
        "Env_Amplification": "Lead displaces calcium at channel; air pollution-oxidative stress alters gating",
        "active_site_proximity_score": 0.40,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q13936-F1-model_v6.pdb",
    },
    {
        "Gene":            "ABCA1",
        "UniProt_ID":      "O95477",
        "Key_Variant":     "rs2230806 (p.Arg219Lys), rs4149313 (p.Ile883Met)",
        "Variant_Position": "219 / 883",
        "Domain_Region":   "TMD1 / extracellular loop 3",
        "Active_Site":     "NBD1 Walker A Lys939; TMD cholesterol/phospholipid translocation channel",
        "Proximity_to_Active_Site": "MODERATE - Arg219 in ECL2 near drug binding; Ile883 adjacent to NBD1",
        "Structural_Impact": "Reduced cholesterol efflux; lower HDL; altered niacin response",
        "Env_Amplification": "Air pollution oxidised LDL impairs ABCA1 function; LXR ligands from diet activate",
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-O95477-F1-model_v6.pdb",
    },
    {
        "Gene":            "SLCO2B1",
        "UniProt_ID":      "O94956",
        "Key_Variant":     "rs12422149 (p.Arg312Gln), rs2306168 (p.Ser486Phe)",
        "Variant_Position": "312 / 486",
        "Domain_Region":   "TMD3 / ECL3 substrate recognition",
        "Active_Site":     "Substrate binding ECL3 loop; Arg312 proton-sensing; TM helix bundle",
        "Proximity_to_Active_Site": "HIGH - Arg312Gln in proton-sensing site; Ser486Phe in ECL3 substrate contact",
        "Structural_Impact": "Altered statin/fexofenadine transport; reduced drug oral bioavailability",
        "Env_Amplification": "Grapefruit flavonoids inhibit OATP2B1; food-drug interactions amplify",
        "active_site_proximity_score": 1.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.80,
        "Confidence":       "MEDIUM-HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-O94956-F1-model_v6.pdb",
    },
    {
        "Gene":            "SLC22A6",
        "UniProt_ID":      "Q4U2R8",
        "Key_Variant":     "rs4149170 (p.Arg50His), rs11568482",
        "Variant_Position": "50",
        "Domain_Region":   "TM1 / substrate translocation pathway",
        "Active_Site":     "Substrate binding Lys370/Arg454; transmembrane core; rocker-switch mechanism",
        "Proximity_to_Active_Site": "MODERATE - Arg50 in TM1 adjacent to substrate binding pathway",
        "Structural_Impact": "Reduced renal organic anion secretion; altered antibiotic/antiviral clearance",
        "Env_Amplification": "Mercury and aristolochic acid directly damage OAT1; environmental nephrotoxins",
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.80,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q4U2R8-F1-model_v6.pdb",
    },
    {
        "Gene":            "SLC6A4",
        "UniProt_ID":      "P31645",
        "Key_Variant":     "5-HTTLPR (44-bp insertion/deletion), rs25531 (A>G)",
        "Variant_Position": "Promoter 5-HTTLPR",
        "Domain_Region":   "Promoter / regulatory region",
        "Active_Site":     "Serotonin binding site TM1-TM3/TM8 interface; Na+ cotransport site",
        "Proximity_to_Active_Site": "INDIRECT - promoter VNTR reduces transcriptional activity",
        "Structural_Impact": "Lower SERT expression -> reduced serotonin reuptake; SSRI response variability",
        "Env_Amplification": "Stress and smoking modulate SERT expression; gene-environment interaction well established",
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P31645-F1-model_v6.pdb",
    },
    {
        "Gene":            "TH",
        "UniProt_ID":      "P07101",
        "Key_Variant":     "rs10770141 (intron 1), TCAT repeat",
        "Variant_Position": "Intron 1",
        "Domain_Region":   "Regulatory / catalytic iron-binding domain",
        "Active_Site":     "Iron-binding His331-His336; tetrahydrobiopterin binding Glu376; substrate Tyr371",
        "Proximity_to_Active_Site": "INDIRECT - intronic variant reduces TH expression in dopaminergic pathways",
        "Structural_Impact": "Altered dopamine synthesis; response to levodopa/methylphenidate",
        "Env_Amplification": "Manganese and lead inhibit TH iron centre; amplifies synthesis deficiency",
        "active_site_proximity_score": 0.40,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P07101-F1-model_v6.pdb",
    },
    {
        "Gene":            "CYP2A13",
        "UniProt_ID":      "Q16696",
        "Key_Variant":     "rs8192789 (p.Arg257Cys), rs8192790",
        "Variant_Position": "257",
        "Domain_Region":   "SRS1 / substrate recognition F'-G loop",
        "Active_Site":     "Heme-binding Cys452; substrate recognition Phe107/Val117; SRS1-6",
        "Proximity_to_Active_Site": "HIGH - Arg257Cys in SRS2; alters NNK metabolic activation geometry",
        "Structural_Impact": "Reduced tobacco carcinogen (NNK/NNN) activation; lower lung cancer risk in variant carriers",
        "Env_Amplification": "Tobacco smoke is the primary substrate and inducer; direct gene-environment interaction",
        "active_site_proximity_score": 0.80,
        "domain_relevance_score":      1.00,
        "residue_exposure_score":      0.80,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-Q16696-F1-model_v6.pdb",
    },
    {
        "Gene":            "LDLR",
        "UniProt_ID":      "P01130",
        "Key_Variant":     "rs688 (p.Tyr469Phe), rs5925 (3'UTR)",
        "Variant_Position": "469 / 3'UTR",
        "Domain_Region":   "EGFP domain B / 3'UTR regulatory",
        "Active_Site":     "LDL-binding domain repeat 1-7; EGF-like repeat YWTD; proprotein convertase site",
        "Proximity_to_Active_Site": "MODERATE - Tyr469Phe in EGF-like domain affects receptor recycling",
        "Structural_Impact": "Reduced LDL receptor expression; higher LDL-C; statin response variability",
        "Env_Amplification": "Saturated fat diet + air pollution oxidise LDL -> receptor downregulation",
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P01130-F1-model_v6.pdb",
    },
    {
        "Gene":            "XDH",
        "UniProt_ID":      "P47989",
        "Key_Variant":     "rs2073316 (p.Gly195Arg), rs1042039",
        "Variant_Position": "195",
        "Domain_Region":   "FAD-binding domain / xanthine binding site",
        "Active_Site":     "Mo-MPT cofactor Glu1261; FAD Arg880/Arg1085; substrate channel",
        "Proximity_to_Active_Site": "MODERATE - Gly195Arg in FAD domain; alters electron transfer",
        "Structural_Impact": "Altered xanthine oxidase activity; affects allopurinol/febuxostat response; urate levels",
        "Env_Amplification": "High-purine diet + alcohol dramatically increase substrate load on XDH",
        "active_site_proximity_score": 0.60,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.80,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P47989-F1-model_v6.pdb",
    },
    {
        "Gene":            "TLR4",
        "UniProt_ID":      "O00206",
        "Key_Variant":     "rs4986790 (p.Asp299Gly), rs4986791 (p.Thr399Ile)",
        "Variant_Position": "299 / 399",
        "Domain_Region":   "LRR ectodomain / LPS recognition site",
        "Active_Site":     "LPS binding surface with MD-2; TIR domain signalling interface",
        "Proximity_to_Active_Site": "HIGH - Asp299Gly in LRR12 at LPS/MD-2 binding interface",
        "Structural_Impact": "Reduced LPS binding/signalling; altered innate immune response; drug-induced inflammation",
        "Env_Amplification": "Air pollution particulates are direct TLR4 ligands; amplifies inflammatory drugs response",
        "active_site_proximity_score": 1.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.60,
        "Confidence":       "HIGH",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-O00206-F1-model_v6.pdb",
    },
    {
        "Gene":            "MTOR",
        "UniProt_ID":      "P42345",
        "Key_Variant":     "rs2295080 (promoter), rs117137188",
        "Variant_Position": "Promoter",
        "Domain_Region":   "Regulatory / FKBP12-rapamycin binding domain (FRB)",
        "Active_Site":     "Kinase domain Asp2338; FRB rapamycin-binding Trp2101; FATC domain",
        "Proximity_to_Active_Site": "INDIRECT - promoter variant alters mTOR expression level",
        "Structural_Impact": "Altered mTORC1/2 signalling; affects rapamycin/everolimus pharmacodynamics",
        "Env_Amplification": "Nutrient sensing (amino acids, glucose) directly gates mTOR; caloric intake drives activity",
        "active_site_proximity_score": 0.00,
        "domain_relevance_score":      0.80,
        "residue_exposure_score":      0.40,
        "Confidence":       "MEDIUM",
        "AlphaFold_URL":   "https://alphafold.ebi.ac.uk/files/AF-P42345-F1-model_v6.pdb",
    },
]

df = pd.DataFrame(structural_data)

# ---------------------------------------------------------------
# Compute structural_score from three sub-components.
# If real PDB-derived scores exist for a gene, override the curated
# sub-component values with the real measurements.
# ---------------------------------------------------------------
ASP_W = 0.5
DRS_W = 0.3
RES_W = 0.2

def apply_real_scores(row):
    gene = row["Gene"]
    if gene in real_scores:
        r = real_scores[gene]
        row = row.copy()
        row["active_site_proximity_score"] = r["asp"]
        row["domain_relevance_score"]      = r["drs"]
        row["residue_exposure_score"]      = r["res"]
        row["score_method"] = r["method"]
        if r["dist_A"] is not None and str(r["dist_A"]) != "nan":
            row["asp_dist_A"]   = r["dist_A"]
        if r["neighbours"] is not None and str(r["neighbours"]) != "nan":
            row["res_neighbours"] = r["neighbours"]
    else:
        row["score_method"] = "Curated (no PDB measurement)"
    return row

df = df.apply(apply_real_scores, axis=1)

df["structural_score"] = (
    ASP_W * df["active_site_proximity_score"] +
    DRS_W * df["domain_relevance_score"] +
    RES_W * df["residue_exposure_score"]
).round(4)

n_real    = sum(1 for g in df["Gene"] if g in real_scores)
n_curated = len(df) - n_real
print(f"\n[FORMULA] structural_score = "
      f"{ASP_W}*active_site_proximity + {DRS_W}*domain_relevance + {RES_W}*residue_exposure")
print(f"   Real PDB scores used : {n_real} genes")
print(f"   Curated scores used  : {n_curated} genes")

df.to_csv("results/structural_interpretation.csv", index=False)

# Also save a clean gene -> structural_score mapping for merge pipeline
gene_struct = df[["Gene", "structural_score"]].copy()
gene_struct.to_csv("results/gene_structural_scores.csv", index=False)

# ---------------------------------------------------------------
# Print summary with sub-component breakdown
# ---------------------------------------------------------------
print(f"\n   Annotated {len(df)} genes with structural data")
print(f"\n[TABLE] Structural scores (sub-component derivation):")
print("-" * 100)
print(f"{'Gene':<12} | {'ASP':>5} | {'DRS':>5} | {'RES':>5} | {'Score':>6} | {'Confidence':<12} | Key Feature")
print("-" * 100)
for _, row in df.sort_values(by="structural_score", ascending=False).iterrows():  # type: ignore[call-overload]
    feature = row["Proximity_to_Active_Site"][:40]
    print(f"{row['Gene']:<12} | {row['active_site_proximity_score']:5.2f} | "
          f"{row['domain_relevance_score']:5.2f} | {row['residue_exposure_score']:5.2f} | "
          f"{row['structural_score']:6.4f} | {row['Confidence']:<12} | {feature}")

print("\n[LEGEND] ASP=active_site_proximity(x0.5)  DRS=domain_relevance(x0.3)  RES=residue_exposure(x0.2)")
print("\n" + "=" * 70)
print("[OK] Structural interpretation complete!")
print("[OUTPUT] results/structural_interpretation.csv")
print("[OUTPUT] results/gene_structural_scores.csv")
print("=" * 70)
