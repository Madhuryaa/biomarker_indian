"""
make_patent_speaker_notes.py
=============================
Generates a Word document with exact speaker notes for each slide
of the patent_attorney_briefing.pptx.

Run from project root:
    py -3.12 src/make_patent_speaker_notes.py
"""

import os
from docx import Document
from docx.shared import Pt, RGBColor, Inches, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

doc = Document()

# ── Page margins ──────────────────────────────────────────────────────────────
section = doc.sections[0]
section.top_margin    = Cm(2)
section.bottom_margin = Cm(2)
section.left_margin   = Cm(2.5)
section.right_margin  = Cm(2.5)

# ── Styles helpers ────────────────────────────────────────────────────────────
def set_heading(para, text, level=1, color=(0x00, 0x20, 0x60)):
    para.clear()
    run = para.add_run(text)
    run.font.size = Pt(16 if level == 1 else 13)
    run.font.bold = True
    run.font.color.rgb = RGBColor(*color)
    para.paragraph_format.space_before = Pt(14 if level == 1 else 8)
    para.paragraph_format.space_after  = Pt(4)

def add_heading(doc, text, level=1, color=(0x00, 0x20, 0x60)):
    p = doc.add_paragraph()
    set_heading(p, text, level, color)
    return p

def add_body(doc, text="", indent=False, bold=False, italic=False, color=(0x00,0x00,0x00)):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after  = Pt(3)
    if indent:
        p.paragraph_format.left_indent = Inches(0.3)
    run = p.add_run(text)
    run.font.size = Pt(11)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = RGBColor(*color)
    return p

def add_bullet(doc, text, bold_prefix=None):
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.space_before = Pt(1)
    p.paragraph_format.space_after  = Pt(1)
    if bold_prefix:
        run = p.add_run(bold_prefix + " ")
        run.font.bold = True
        run.font.size = Pt(11)
        run.font.color.rgb = RGBColor(0x00, 0x20, 0x60)
        run2 = p.add_run(text)
        run2.font.size = Pt(11)
    else:
        run = p.add_run(text)
        run.font.size = Pt(11)
    return p

def add_divider(doc):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(6)
    p.paragraph_format.space_after  = Pt(6)
    run = p.add_run("─" * 90)
    run.font.size = Pt(8)
    run.font.color.rgb = RGBColor(0xBB, 0xBB, 0xBB)

def add_callout(doc, text, color=(0xC0, 0x39, 0x2B)):
    p = doc.add_paragraph()
    p.paragraph_format.left_indent  = Inches(0.2)
    p.paragraph_format.space_before = Pt(4)
    p.paragraph_format.space_after  = Pt(4)
    run = p.add_run("  " + text + "  ")
    run.font.size  = Pt(10.5)
    run.font.bold  = True
    run.font.italic = True
    run.font.color.rgb = RGBColor(*color)
    return p

# ══════════════════════════════════════════════════════════════════════════════
# COVER PAGE
# ══════════════════════════════════════════════════════════════════════════════
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = p.add_run("PATENT ATTORNEY BRIEFING — SPEAKER NOTES")
run.font.size = Pt(20)
run.font.bold = True
run.font.color.rgb = RGBColor(0x00, 0x20, 0x60)

p2 = doc.add_paragraph()
p2.alignment = WD_ALIGN_PARAGRAPH.CENTER
run2 = p2.add_run("Multi-Layer Pharmacogenomic Biomarker Scoring System\nfor Indian Population Variant Prioritization")
run2.font.size = Pt(14)
run2.font.color.rgb = RGBColor(0x00, 0x70, 0xC0)

p3 = doc.add_paragraph()
p3.alignment = WD_ALIGN_PARAGRAPH.CENTER
run3 = p3.add_run("CONFIDENTIAL — ATTORNEY-CLIENT PRIVILEGED\nApril 2026  |  For Patent Disclosure Meeting Only")
run3.font.size = Pt(11)
run3.font.italic = True
run3.font.color.rgb = RGBColor(0xC0, 0x39, 0x2B)

doc.add_paragraph()
add_body(doc,
    "This document contains verbatim speaker notes for each slide in patent_attorney_briefing.pptx. "
    "Read these notes as your speaking script during the attorney meeting. "
    "Text in [BRACKETS] should be personalised before the meeting.",
    italic=True, color=(0x44, 0x44, 0x44))

doc.add_page_break()

# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 1 — TITLE
# ══════════════════════════════════════════════════════════════════════════════
add_heading(doc, "SLIDE 1 — Title Slide")
add_body(doc, "What to say:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"Good [morning/afternoon]. Thank you for meeting with me today. '
    'My name is [Your Name], and I am the inventor of the system described in this briefing. '
    'Everything we discuss today is confidential and covered by attorney-client privilege."')

add_body(doc, "Then say:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"The invention is a computational method for identifying which genetic variants in the Indian population '
    'are most likely to affect how patients respond to medications — what we call pharmacogenomic biomarkers. '
    'The key innovation is that we combine four completely different types of evidence into one scoring system, '
    'which no existing tool currently does."')

add_callout(doc,
    "Tip: Keep this slide on screen for no more than 60 seconds. Move to slide 2 once introductions are done.",
    color=(0x00, 0x70, 0xC0))

add_divider(doc)

# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 2 — THE INVENTION
# ══════════════════════════════════════════════════════════════════════════════
add_heading(doc, "SLIDE 2 — What Is the Invention?")
add_body(doc, "Opening — the problem:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"Let me start with the problem we are solving. When a doctor prescribes a drug, the dose and safety depend partly '
    'on the patient\'s genetics. The field that studies this is called pharmacogenomics, or PGx. '
    'Existing tools like CPIC guidelines, PharmGKB, or PolyPhen-2 each look at ONE type of evidence — '
    'either how common a variant is in a population, OR whether it disrupts a protein structure, OR whether '
    'it appears in a drug database. None of them combine all of these together."')

add_body(doc)
add_body(doc, "The gap — Indian population:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"Critically, the Indian population — over 1.4 billion people — is severely underrepresented in '
    'all global genomic databases. Variants that are rare globally may be common in Indians and vice versa. '
    'This means existing tools give wrong risk assessments for Indian patients."')

add_body(doc)
add_body(doc, "The invention:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"Our invention solves this by integrating four evidence layers into one composite score, '
    'specifically calibrated for the Indian population using the IndiGen whole-genome sequencing cohort '
    'of approximately 8,256 individuals. The four layers are:"')

add_bullet(doc, "Genetic enrichment — how much more common is this variant in Indians compared to global populations", "Layer 1:")
add_bullet(doc, "Environmental exposome — how strongly does the gene respond to Indian-prevalent pollutants like tobacco, heavy metals, and pesticides", "Layer 2:")
add_bullet(doc, "Structural impact — using AlphaFold predicted protein structures, how close is the variant to the protein's active site in 3D space", "Layer 3:")
add_bullet(doc, "Functional evidence — the PharmGKB clinical evidence rating combined with the variant's consequence type", "Layer 4:")

add_body(doc)
add_body(doc, "The novel rules:", bold=True, color=(0xC0, 0x39, 0x2B))
add_body(doc,
    '"We also invented two novel decision rules. First, an evidence penalty: if both the environmental and structural '
    'scores are zero — meaning there is no corroborating evidence — the composite score is halved. '
    'This prevents purely database-enriched variants from being over-ranked. '
    'Second, a tier-cap rule: genes with only low-quality database evidence cannot be classified as HIGH RISK '
    'regardless of their genetic enrichment. This prevents inflation of clinical risk designations."')

add_callout(doc,
    "Attorney question likely here: 'What makes the weighting novel?' — Answer: The specific combination of weights "
    "(0.40/0.25/0.20/0.15), the penalty rule, and the tier-cap rule applied to this specific population context "
    "are all novel. No prior art uses all of these together.")

add_divider(doc)

# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 3 — THE SCORING FORMULA
# ══════════════════════════════════════════════════════════════════════════════
add_heading(doc, "SLIDE 3 — The Novel Scoring Formula")
add_body(doc, "Introduce the formula:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"This slide shows the exact formula at the heart of the invention. The composite score is:"')
add_body(doc,
    '"0.40 times the genetic score, plus 0.25 times the environmental score, plus 0.20 times the structural score, '
    'plus 0.15 times the functional score, multiplied by a penalty factor."',
    indent=True, bold=True)

add_body(doc)
add_body(doc, "Explain each term:", bold=True, color=(0x00, 0x20, 0x60))
add_bullet(doc,
    "The genetic score G is computed as log base 10 of the fold-change capped at 100, "
    "divided by log base 10 of 101. This normalises variants enriched anywhere from 2-fold to 100-fold into a 0-to-1 scale.")
add_bullet(doc,
    "The environmental score E comes from our curated gene-exposure matrix covering six Indian-prevalent "
    "exposome stressors: tobacco smoke, air pollution, heavy metals, alcohol, pesticides, and dietary phytochemicals.")
add_bullet(doc,
    "The structural score S is the novel part. It is computed from real AlphaFold PDB atomic coordinates. "
    "It is a weighted sum of three sub-scores — I will explain these in detail.")
add_bullet(doc,
    "The functional score F combines the variant type — missense, nonsense, splicing — with the "
    "PharmGKB evidence level on a 0-to-1 scale.")

add_body(doc)
add_body(doc, "Explain the structural sub-formula in detail:", bold=True, color=(0x7B, 0x2F, 0xBE))
add_body(doc,
    '"The structural score has three components, which I want to highlight because this is the most technically '
    'novel part of the invention."')
add_bullet(doc,
    "ASP — Active Site Proximity. We download the AlphaFold v6 PDB file for the gene's protein. "
    "We use BioPython to parse the 3D atomic coordinates. We extract the alpha-carbon atom — the backbone carbon — "
    "of the variant residue, and we compute the real Euclidean distance in Angstroms to every catalogued catalytic residue. "
    "If the distance is 5 Angstroms or less, the score is 1.0. Up to 10 Angstroms gives 0.8, and so on. "
    "This is weighted 50 percent in the structural score.")
add_bullet(doc,
    "DRS — Domain Relevance Score. We classify which functional domain the variant falls in: "
    "catalytic core scores 1.0, cofactor binding 0.8, transmembrane or substrate recognition 0.6, "
    "regulatory region 0.4. Weighted 30 percent.")
add_bullet(doc,
    "RES — Residue Exposure Score. We count how many other alpha-carbon atoms are within 10 Angstroms of the variant. "
    "This is a burial proxy — deeply buried residues that are highly packed are more likely to be functionally critical. "
    "20 or more neighbours scores 1.0, fewer than 4 scores 0.2. Weighted 20 percent.")

add_callout(doc,
    "Key talking point: No existing PGx tool computes real 3D Euclidean distances from AlphaFold PDB coordinates "
    "as part of a composite biomarker score. This is the core technical novelty.")

add_divider(doc)

# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 4 — ALPHAFOLD
# ══════════════════════════════════════════════════════════════════════════════
add_heading(doc, "SLIDE 4 — AlphaFold Structural Evidence Layer")
add_body(doc, "Introduce the image:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"This slide shows three actual protein backbone visualisations generated by our pipeline. '
    'These are real AlphaFold version 6 structures — the current public version — for three of our '
    'top-ranked pharmacogenes: ABCG2, CYP2D6, and ABCB1."')

add_body(doc)
add_body(doc, "Explain what the image shows:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"Each panel shows the protein backbone as a trace of alpha-carbon atoms projected from 3D to 2D '
    'using principal component analysis — we take the covariance matrix of the 3D coordinates and project '
    'onto the first two principal components, which gives the most informative view of the protein shape. '
    'The colour of each atom reflects the pLDDT confidence score — blue means high confidence, white means lower. '
    'The gold diamond markers show the catalogued active site residues. '
    'The coloured star shows where the Indian-enriched variant falls in the structure."')

add_body(doc)
add_body(doc, "Why this matters for the patent:", bold=True, color=(0xC0, 0x39, 0x2B))
add_body(doc,
    '"The left panel of gene names and scores shows all fourteen pharmacogenes we processed. "')
add_body(doc,
    '"Notice that SLCO1B1 and CYP2C9 both score 1.00 — that means the variant residue IS the active site residue, '
    'at zero Angstroms distance. ABCG2 scores 0.52 — the variant is about 20 Angstroms from the nearest '
    'catalytic residue, in the extracellular loop 3 domain. CYP2E1, VKORC1, and CYP3A4 score 0.20 because '
    'their Indian variants are in regulatory regions with no direct structural position to measure."')

add_callout(doc,
    "If attorney asks about AlphaFold licensing: AlphaFold structures are freely available under Creative Commons "
    "CC BY 4.0 from EMBL-EBI. Our invention is the METHOD of using these structures — the distance computation, "
    "the scoring formula, and the population-specific integration — not the structures themselves.")

add_divider(doc)

# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 5 — SCORE COMPONENT PROFILE + HEATMAP
# ══════════════════════════════════════════════════════════════════════════════
add_heading(doc, "SLIDE 5 — Score Component Profile and Convergent Evidence")
add_body(doc, "Left figure — Score Component Profile:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"The left chart shows the score component profile. Each gene has three bars: '
    'the blue bar is the genetic enrichment score, the orange bar is the environmental score, '
    'and the purple bar is the structural impact score. '
    'The red diamond line is the final composite score."')

add_body(doc)
add_body(doc, "Key insight to communicate:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"Notice that the composite score does NOT simply follow the tallest bar. '
    'A gene can have a very high genetic enrichment bar but a lower composite score if its structural and '
    'environmental scores are low. This reflects the penalty rule in action. '
    'Conversely, ABCG2 has a relatively modest genetic bar but ranks highly because its environmental bar '
    'is 0.83 — meaning it is heavily modulated by Indian-prevalent pollutants — and its structural score '
    'is 0.52. This combination correctly recovers it as a clinically important pharmacogene."')

add_body(doc)
add_body(doc, "Right figure — Convergent Evidence Heatmap:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"The right heatmap shows all fourteen pharmacogenes as rows. The four columns show the scores for each '
    'evidence layer. The colour intensity represents the score — darker means higher. '
    'The right-side strip shows the convergence score, which is simply how many of the three primary layers '
    'exceed their threshold: genetic above 0.10, environmental above 0.20, structural above 0.50. '
    'A convergence score of 3 means all three layers agree this gene is important — that is the strongest signal."')

add_body(doc)
add_body(doc, "Validation statement:", bold=True, color=(0xC0, 0x39, 0x2B))
add_body(doc,
    '"This is our internal validation result: ABCG2, CYP2D6, and SLCO1B1 are all PharmGKB Level 1A genes — '
    'the highest tier of clinical pharmacogenomic evidence globally. Using only genetic enrichment, '
    'these genes ranked 21st, 31st, and 32nd. After applying our multi-layer formula, they jump to '
    '7th, 17th, and 19th respectively. This proves the formula correctly re-ranks established clinical '
    'pharmacogenes upward, which is exactly what a well-designed scoring system should do."')

add_callout(doc,
    "Attorney question likely here: 'Is this validated against clinical outcomes?' — Answer: This is a "
    "Stage 1 computational discovery pipeline. Clinical validation is the next step. The positive controls "
    "(Level 1A CPIC genes) serve as proxy validation that the formula is correctly calibrated.")

add_divider(doc)

# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 6 — PRIOR ART
# ══════════════════════════════════════════════════════════════════════════════
add_heading(doc, "SLIDE 6 — Prior Art Distinction")
add_body(doc, "Introduce the table:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"This slide summarises how our invention differs from existing tools. I want to walk you through '
    'each row so we can identify the strongest claims."')

add_body(doc)
add_body(doc, "Row by row:", bold=True, color=(0x00, 0x20, 0x60))

add_bullet(doc,
    "CPIC Guidelines use one evidence layer — clinical trial and literature evidence. "
    "They do not use population-specific allele frequencies from Indian cohorts. "
    "They have no structural component and no environmental component. "
    "Our invention addresses all of these gaps.",
    "CPIC:")
add_bullet(doc,
    "PharmGKB curates literature evidence but similarly uses only one layer. "
    "It has no genetic enrichment computation, no structural scoring, and no exposome layer.",
    "PharmGKB:")
add_bullet(doc,
    "PolyPhen-2 and SIFT predict structural impact from evolutionary conservation — but only for protein function, "
    "not for drug response. They have no population specificity, no drug-gene pairing, and no exposome.",
    "PolyPhen-2/SIFT:")
add_bullet(doc,
    "gnomAD and ClinVar provide population frequencies and clinical classifications respectively, "
    "but neither performs composite scoring, structural distance computation, or exposome integration.",
    "gnomAD/ClinVar:")
add_bullet(doc,
    "The AlphaFold database itself provides protein structures but does NOT score variants or integrate "
    "genetic enrichment, environmental or functional evidence. Our use of AlphaFold as one input to a "
    "multi-layer composite scorer is the novel application.",
    "AlphaFold DB:")

add_body(doc)
add_body(doc, "Summarise the claim:", bold=True, color=(0xC0, 0x39, 0x2B))
add_body(doc,
    '"Therefore, the novel elements of our invention are: '
    '(1) the specific four-layer composite formula with its defined weights; '
    '(2) the evidence penalty rule; '
    '(3) the tier-cap rule; '
    '(4) the use of real 3D alpha-carbon coordinates from AlphaFold PDB files to compute variant-to-active-site '
    'Euclidean distance as a scoring component; and '
    '(5) the entire method applied specifically to Indian population variant prioritization. '
    'No prior art combines all five of these elements."')

add_callout(doc,
    "Attorney will likely ask you to identify the single most defensible claim. "
    "Strongest answer: the structural sub-formula (ASP + DRS + RES using real PDB Calpha distances) "
    "integrated into a population-specific composite PGx scorer. This is computationally specific and "
    "not derivable from any single prior art reference.")

add_divider(doc)

# ══════════════════════════════════════════════════════════════════════════════
# SLIDE 7 — REDUCTION TO PRACTICE
# ══════════════════════════════════════════════════════════════════════════════
add_heading(doc, "SLIDE 7 — Reduction to Practice")
add_body(doc, "Open with the key legal point:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"This final slide is important for the patent filing because it demonstrates reduction to practice — '
    'meaning the invention is not just a concept, it is a working system that has produced results."')

add_body(doc)
add_body(doc, "Explain the before/after chart:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"The chart on the left shows gene rankings before and after applying the multi-layer formula. '
    'Each line represents a gene. A line moving upward from left to right means the gene improved its rank '
    'when we added the structural and environmental evidence layers. '
    'The most dramatic improvements are in genes already known to be clinically important — '
    'exactly what we want to see if the formula is working correctly."')

add_body(doc)
add_body(doc, "Key validated numbers — state these explicitly:", bold=True, color=(0x00, 0x20, 0x60))
add_bullet(doc, "We processed 641,264 raw genetic variants from the IndiGen whole-genome sequencing cohort.")
add_bullet(doc, "After filtering to nonsynonymous and splicing variants in pharmacogenes, we retained 146 variants.")
add_bullet(doc, "After applying the multi-layer scoring pipeline, we identified 42 final ranked biomarker genes.")
add_bullet(doc, "The top-ranked gene, MAPK3, has a composite score of 0.7012 and is enriched 61-fold in Indians versus global populations.")
add_bullet(doc, "SLC47A2, ranked second at 0.6820, is the metformin transporter gene — enriched 108-fold in Indians.")
add_bullet(doc, "ABCG2, a PharmGKB Level 1A gene critical for leflunomide and allopurinol dosing, moved from rank 21 under genetics-only to rank 7 under our formula.")
add_bullet(doc, "CYP2D6 moved from rank 31 to rank 17 — a gain of 14 positions.")
add_bullet(doc, "SLCO1B1 moved from rank 32 to rank 19 — a gain of 13 positions.")
add_bullet(doc, "Sensitivity analysis under 5 different weight configurations gives Spearman correlation of 0.97 to 1.00 versus the baseline — the ranking is stable.")
add_bullet(doc, "All 14 AlphaFold PDB structures were successfully parsed and real Calpha distances computed.")

add_body(doc)
add_body(doc, "Close with:", bold=True, color=(0x00, 0x20, 0x60))
add_body(doc,
    '"All of this work is implemented in Python, all source files are timestamped April 2026, '
    'and all results are saved and available for inspection. I can provide the full codebase, '
    'result files, and any supporting data you need for the inventor declaration."')

add_body(doc)
add_body(doc,
    '"I am happy to answer any questions about the technical details, the data sources, or how any part of '
    'the invention works. What would you like to discuss first?"')

add_callout(doc,
    "Final tip: If the attorney asks about data ownership — the IndiGen cohort data is publicly released by "
    "CSIR-IGIB (BioProject PRJNA663992). The AlphaFold structures are publicly available from EMBL-EBI. "
    "The INVENTION is our METHOD — the formula, the rules, the integration pipeline — not the underlying data.",
    color=(0x00, 0x20, 0x60))

add_divider(doc)

# ══════════════════════════════════════════════════════════════════════════════
# APPENDIX — LIKELY Q&A
# ══════════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading(doc, "APPENDIX — Likely Attorney Questions and Suggested Answers")

qa_pairs = [
    (
        "Q: When exactly was this invention conceived?",
        "A: The core scoring formula was first implemented in April 2026. "
           "The AlphaFold structural sub-formula using real 3D Calpha distances was implemented and validated "
           "in the same month. All code files and result CSVs are timestamped accordingly."
    ),
    (
        "Q: Is there a publication that describes the same method?",
        "A: No. Existing publications use single-layer PGx tools. The combination of "
           "Indian population-specific genetic enrichment, CTD-equivalent environmental scoring, "
           "AlphaFold real 3D structural distance computation, and PharmGKB functional evidence "
           "in a single composite scorer with penalty and tier-cap rules has not been published."
    ),
    (
        "Q: Can you patent a formula?",
        "A: The formula itself as pure mathematics is not patentable. However, the METHOD — "
           "the specific application of this formula to rank pharmacogenomic biomarkers in a specific "
           "population using specific data types and specific processing steps — is patentable as a "
           "method claim in bioinformatics. The structural distance computation step using PDB files "
           "is particularly strong as it is tied to a specific technical implementation."
    ),
    (
        "Q: Do you own the IndiGen data?",
        "A: The IndiGen dataset is publicly available under BioProject PRJNA663992 released by CSIR-IGIB. "
           "The AlphaFold structures are publicly available under CC BY 4.0 from EMBL-EBI. "
           "The patent covers our METHOD of processing and integrating these data sources, not the data itself."
    ),
    (
        "Q: What is the commercial application?",
        "A: The scoring system could be licensed to: (1) hospital PGx diagnostic labs in India for "
           "pre-prescription variant screening; (2) pharmaceutical companies running Indian clinical trials "
           "who need population-specific PGx stratification; (3) insurers or health systems building "
           "population-specific drug dosing guidelines."
    ),
    (
        "Q: Has anyone else at your institution seen this work?",
        "A: [Answer honestly based on your situation — e.g., supervisors, collaborators, "
           "whether it has been presented at any internal seminars, and whether any NDAs are in place.]"
    ),
    (
        "Q: Are there co-inventors?",
        "A: [Answer honestly. If supervisors or collaborators contributed to conception of the formula or "
           "the novel rules, they may need to be listed as co-inventors. Contribution to implementation "
           "alone does not constitute inventorship — contribution to the CONCEPT does.]"
    ),
]

for q, a in qa_pairs:
    p_q = doc.add_paragraph()
    p_q.paragraph_format.space_before = Pt(8)
    r_q = p_q.add_run(q)
    r_q.font.bold = True
    r_q.font.size = Pt(11)
    r_q.font.color.rgb = RGBColor(0x00, 0x20, 0x60)

    p_a = doc.add_paragraph()
    p_a.paragraph_format.left_indent = Inches(0.3)
    p_a.paragraph_format.space_after = Pt(4)
    r_a = p_a.add_run(a)
    r_a.font.size = Pt(11)
    r_a.font.color.rgb = RGBColor(0x22, 0x22, 0x22)

# Footer
doc.add_paragraph()
p_footer = doc.add_paragraph()
p_footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
r_f = p_footer.add_run(
    "CONFIDENTIAL — ATTORNEY-CLIENT PRIVILEGED\n"
    "Do not distribute. Do not share digitally outside privileged communication.\n"
    "April 2026"
)
r_f.font.size = Pt(9)
r_f.font.italic = True
r_f.font.color.rgb = RGBColor(0xC0, 0x39, 0x2B)

# ─────────────────────────────────────────────────────────────────────────────
out = "patent_speaker_notes.docx"
doc.save(out)
print(f"[DONE] Saved: {out}")
print(f"       Slides 1-7 speaker notes + Q&A appendix")
