# -*- coding: utf-8 -*-
"""
Real AlphaFold-Based Structural Analysis
==========================================
Reads downloaded PDB files from 'alphafold structures/' and computes
real structural features for each variant position using BioPython.

Features computed per variant position:
  1. active_site_proximity_score  (asp)
     Real Euclidean distance from variant CA atom to nearest catalytic
     residue CA atom. Converted to 0-1 score:
       dist <= 5  A  -> 1.0  (at/in active site)
       dist <= 10 A  -> 0.8  (adjacent)
       dist <= 15 A  -> 0.6  (SRS / near active site)
       dist <= 25 A  -> 0.4  (same domain, distal)
       dist >  25 A  -> 0.2  (far / surface)
       no protein contact (regulatory) -> 0.0

  2. residue_exposure_score  (res)
     Burial proxy: count CA atoms within 10 A of variant CA.
     Highly buried = many neighbours = high structural sensitivity.
       neighbours >= 20 -> 1.0  (buried core)
       neighbours >= 14 -> 0.8  (partially buried, domain interface)
       neighbours >=  8 -> 0.6  (partially exposed)
       neighbours >=  4 -> 0.4  (loop, moderate)
       neighbours <   4 -> 0.2  (highly solvent-exposed)

  3. domain_relevance_score  (drs)
     Rule-based from residue position vs known functional regions
     (catalogue kept in GENE_CATALOGUE below). Score 0.4-1.0.

All three scores are then combined:
  structural_score = 0.5*asp + 0.3*drs + 0.2*res

Output:
  results/real_structural_scores.csv
    columns: Gene, Variant_Position, asp_real, drs_real, res_real,
             asp_dist_A, res_neighbours, structural_score_real,
             structural_score_method

PDB files are stored in: alphafold structures/  (AlphaFold v6, manually downloaded)
"""

import os
import math
import pandas as pd
from Bio.PDB import PDBParser  # type: ignore[import-untyped]

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

PDB_DIR = "alphafold structures"

print("=" * 70)
print("[STRUCTURAL] Real AlphaFold Structural Analysis")
print("=" * 70)

# ---------------------------------------------------------------
# Resolve the actual PDB file path for a given UniProt ID.
# AlphaFold uses: AF-<UniProt>-F1-model_v<N>.pdb
# Some large proteins are split: AF-<UniProt>-2-F1-model_v<N>.pdb
# Downloaded as v6; accept any version number.
# ---------------------------------------------------------------
def find_pdb(uniprot: str) -> str | None:
    """Return path to the first matching PDB file, or None."""
    candidates = sorted(os.listdir(PDB_DIR))
    # Prefer the primary fragment (F1 without -2- infix)
    for fname in candidates:
        if fname.endswith(".pdb") and f"AF-{uniprot}-F1-" in fname and "(1)" not in fname:
            return os.path.join(PDB_DIR, fname)
    # Fall back to fragment-2 split files (e.g. AF-P11712-2-F1-...)
    for fname in candidates:
        if fname.endswith(".pdb") and f"AF-{uniprot}-" in fname and "(1)" not in fname:
            return os.path.join(PDB_DIR, fname)
    return None

# ---------------------------------------------------------------
# Gene catalogue
# Each entry: Gene -> {
#   uniprot:   str
#   variants:  list of (aachange_label, residue_number)
#   catalytic: list of residue numbers that form the active site
#   domains:   list of (start, end, relevance_score, domain_name)
# }
# Catalytic residue numbers from UniProt + published crystal structures
# ---------------------------------------------------------------
GENE_CATALOGUE = {
    "CYP2D6": {
        "uniprot":   "P10635",
        "variants":  [("p.Arg278Cys (IndiGen)", 278),
                      ("p.Arg329Cys (IndiGen)", 329),
                      ("*10 p.Pro34Ser (CPIC)",  34)],
        "catalytic": [443, 120, 483, 374],   # Cys443 heme; Phe120/Phe483 substrate
        "domains":   [(1,  50, 0.6, "N-terminal membrane anchor"),
                      (51, 120, 0.8, "beta-sheet / B-C loop"),
                      (121,220, 1.0, "SRS1 substrate recognition / heme access"),
                      (221,370, 1.0, "Core CYP fold / I-helix"),
                      (371,460, 1.0, "Heme-binding / L-M loop (Cys443)"),
                      (461,497, 0.8, "C-terminal helix")],
    },
    "SLCO1B1": {
        "uniprot":   "Q9Y6L6",
        "variants":  [("p.Val174Ala rs4149056 (CPIC)", 174),
                      ("p.Cys489Ser (IndiGen)",         489)],
        "catalytic": [174, 550, 580, 290],   # TM5 Val174; ECL3 loop; substrate cavity
        "domains":   [(1,   49, 0.4, "N-terminal cytoplasmic domain"),
                      (50, 100, 0.6, "TM1"),
                      (101,180, 1.0, "TM2-TM5 transmembrane core / substrate cavity"),
                      (181,280, 0.8, "ECL1-ECL2 extracellular loops"),
                      (281,400, 1.0, "TM6-TM9 transport core"),
                      (401,500, 0.8, "TM10-TM12 / cytoplasmic loops"),
                      (501,691, 0.4, "C-terminal regulatory tail")],
    },
    "CYP2E1": {
        "uniprot":   "P05181",
        "variants":  [("*5B promoter g.-1293G>C", None),   # regulatory, no protein pos
                      ("*6 intron 7 g.7632T>A",   None)],  # intronic
        "catalytic": [303, 448, 367, 120],
        "domains":   [(1,  50, 0.4, "Membrane anchor"),
                      (51, 300, 0.8, "CYP core fold"),
                      (301,380, 1.0, "I-helix / active site Thr303"),
                      (381,490, 1.0, "Heme-binding region Cys448")],
    },
    "CYP1A2": {
        "uniprot":   "P05177",
        "variants":  [("*1F g.-163C>A promoter", None),    # regulatory
                      ("p.Thr349Ile (IndiGen)",   349)],
        "catalytic": [256, 320, 458],
        "domains":   [(1,  50, 0.4, "Membrane anchor"),
                      (51, 250, 0.8, "CYP core"),
                      (251,330, 1.0, "SRS1/SRS2 active site Phe256/Asp320"),
                      (331,500, 1.0, "Heme-binding Cys458")],
    },
    "CYP2C19": {
        "uniprot":   "P33261",
        "variants":  [("*2 p.Trp212X splicing (CPIC)", 212),
                      ("p.Gly117Gly synonymous (IndiGen)", 117)],
        "catalytic": [205, 208, 434],
        "domains":   [(1,  50, 0.4, "Membrane anchor"),
                      (51, 200, 0.8, "CYP core fold"),
                      (201,250, 1.0, "SRS2 substrate recognition Ile205/Val208"),
                      (251,480, 1.0, "I-helix / heme-binding Cys434")],
    },
    "ABCB1": {
        "uniprot":   "P08183",
        "variants":  [("p.Ile1145Ile rs1045642 (CPIC)", 1145),
                      ("p.Ser893Ala rs2032582 (CPIC)",   893)],
        "catalytic": [555, 1200, 893, 430],  # NBD1 Walker A; NBD2 Walker A; drug pocket
        "domains":   [(1,   430, 0.6, "TMD1 transmembrane helices 1-6"),
                      (431, 630, 1.0, "NBD1 ATP-binding Walker A/B (Lys555)"),
                      (631, 900, 1.0, "TMD2 / drug-binding cavity (Ser893)"),
                      (901,1100, 0.8, "Linker + regulatory region"),
                      (1101,1280,1.0, "NBD2 ATP-binding Walker A/B")],
    },
    "ABCG2": {
        "uniprot":   "Q9UNQ0",
        "variants":  [("p.Gln141Lys rs2231142 (CPIC/IndiGen)", 141),
                      ("p.Val404Ile (IndiGen)",                 404)],
        "catalytic": [86, 141, 330, 380],   # Walker A Lys86; NBD-TMD linker Gln141
        "domains":   [(1,   88, 1.0, "NBD / Walker A ATP binding (Lys86)"),
                      (89,  180, 1.0, "NBD-TMD linker (Gln141) — critical interface"),
                      (181, 360, 1.0, "TMD drug-binding cavity / TM helices"),
                      (361, 655, 0.8, "Extracellular loops / regulatory")],
    },
    "CYP2C9": {
        "uniprot":   "P11712",
        "variants":  [("*2 p.Arg144Cys (CPIC)", 144),
                      ("*3 p.Ile359Leu (CPIC)", 359)],
        "catalytic": [108, 359, 435, 476],
        "domains":   [(1,  50, 0.4, "Membrane anchor"),
                      (51, 150, 0.8, "SRS1 / Arg108 substrate"),
                      (151,350, 0.8, "CYP core I-helix"),
                      (351,380, 1.0, "SRS5 substrate recognition / Ile359"),
                      (381,490, 1.0, "Heme-binding Cys435")],
    },
    "UGT1A1": {
        "uniprot":   "P22309",
        "variants":  [("*28 promoter TA repeat", None),
                      ("*6 p.Gly71Arg (CPIC)",   71)],
        "catalytic": [37, 446],
        "domains":   [(1,   100, 1.0, "N-terminal substrate domain (His37)"),
                      (101, 300, 0.8, "Central binding cleft"),
                      (301, 450, 1.0, "UDP-glucuronic acid binding (Asp446)"),
                      (451, 533, 0.4, "C-terminal transmembrane anchor")],
    },
    "NAT2": {
        "uniprot":   "P11245",
        "variants":  [("*5 p.Thr160Pro (CPIC)",  160),
                      ("*6 p.Arg197Gln (CPIC)",  197),
                      ("*7 p.Glu167Lys (CPIC)",  167)],
        "catalytic": [68, 107, 122],   # Cys68-His107-Asp122 catalytic triad
        "domains":   [(1,   80, 1.0, "N-terminal domain Cys68"),
                      (81,  180, 1.0, "Catalytic core His107-Asp122 / substrate"),
                      (181, 290, 0.8, "C-terminal helical domain")],
    },
    "DPYD": {
        "uniprot":   "Q12882",
        "variants":  [("*2A splicing IVS14+1G>A (CPIC)", None),  # intronic
                      ("p.Asp949Val rs67376798 (CPIC)",   949)],
        "catalytic": [668, 949, 150, 300],  # FAD coord; substrate entry Asp949
        "domains":   [(1,   200, 0.8, "N-terminal [Fe-S] cluster I"),
                      (201, 450, 1.0, "FAD-binding domain (critical cofactor)"),
                      (451, 700, 1.0, "FMN / dihydropyrimidine substrate channel"),
                      (701,1025, 0.8, "C-terminal [Fe-S] cluster II")],
    },
    "TPMT": {
        "uniprot":   "P51580",
        "variants":  [("*3A p.Ala154Thr+p.Tyr240Cys (CPIC)", 240),
                      ("*3C p.Tyr240Cys (CPIC)",               240)],
        "catalytic": [162, 240],
        "domains":   [(1,  100, 0.6, "N-terminal domain"),
                      (101,200, 1.0, "SAM-binding domain (Asp162)"),
                      (201,240, 1.0, "Catalytic cleft Tyr240"),
                      (241,290, 0.8, "C-terminal regulatory helix")],
    },
    "VKORC1": {
        "uniprot":   "Q9BQB6",
        "variants":  [("rs9923231 -1639G>A promoter", None)],  # regulatory
        "catalytic": [132, 135, 51],
        "domains":   [(1,   20, 1.0, "TM1 / Cys51"),
                      (21,  45, 1.0, "Luminal loop Cys132-Cys135 redox site"),
                      (46,  85, 0.8, "TM2-TM4"),
                      (86, 163, 0.6, "C-terminal cytoplasmic")],
    },
    "CYP3A4": {
        "uniprot":   "P08684",
        "variants":  [("*22 intron 6 c.522-191C>T", None),  # intronic
                      ("*1B promoter g.-392A>G",    None)],  # regulatory
        "catalytic": [215, 212, 442, 484],
        "domains":   [(1,  50, 0.4, "Membrane anchor"),
                      (51, 210, 0.8, "CYP core"),
                      (211,260, 1.0, "SRS1 Phe215/Arg212 substrate contacts"),
                      (261,480, 1.0, "I-helix / heme Cys442 / SRS2-6"),
                      (481,503, 0.6, "C-terminal helix")],
    },
}

# ---------------------------------------------------------------
# Helper: Euclidean distance between two CA atoms
# ---------------------------------------------------------------
def ca_distance(res_a, res_b):
    try:
        return float(res_a["CA"] - res_b["CA"])
    except KeyError:
        return None

# ---------------------------------------------------------------
# Helper: distance -> active_site_proximity_score
# ---------------------------------------------------------------
def dist_to_asp(dist_A):
    if dist_A is None:
        return 0.0
    if dist_A <=  5: return 1.0
    if dist_A <= 10: return 0.8
    if dist_A <= 15: return 0.6
    if dist_A <= 25: return 0.4
    return 0.2

# ---------------------------------------------------------------
# Helper: neighbour count -> residue_exposure_score
# ---------------------------------------------------------------
def neighbours_to_res(n):
    if n >= 20: return 1.0
    if n >= 14: return 0.8
    if n >=  8: return 0.6
    if n >=  4: return 0.4
    return 0.2

# ---------------------------------------------------------------
# Helper: residue number -> domain_relevance_score
# ---------------------------------------------------------------
def position_to_drs(gene, pos):
    domains = GENE_CATALOGUE[gene]["domains"]
    for start, end, score, name in domains:
        if start <= pos <= end:
            return score, name
    return 0.4, "uncharacterised region"

# ---------------------------------------------------------------
# Main analysis loop
# ---------------------------------------------------------------
parser  = PDBParser(QUIET=True)
results = []

for gene, info in GENE_CATALOGUE.items():
    uniprot  = info["uniprot"]
    pdb_path = find_pdb(uniprot)

    if pdb_path is None:
        print(f"  [MISSING] {gene} ({uniprot}) — no PDB found in '{PDB_DIR}', skipping")
        continue

    print(f"\n  [PARSE]  {gene} ({uniprot})")
    try:
        structure = parser.get_structure(gene, pdb_path)
    except Exception as e:
        print(f"           ERROR parsing PDB: {e}")
        continue

    # Collect all residues from model 0, chain A
    residues = {}
    try:
        chain = structure[0]["A"]
        for res in chain:
            res_id = res.get_id()[1]
            residues[res_id] = res
    except (KeyError, StopIteration):
        print(f"           ERROR: chain A not found")
        continue

    print(f"           {len(residues)} residues loaded")

    catalytic_res = info["catalytic"]
    # Get CA coords of catalytic residues (skip missing)
    cat_residues = [residues[r] for r in catalytic_res if r in residues]

    for variant_label, var_pos in info["variants"]:
        row = {
            "Gene":           gene,
            "UniProt":        uniprot,
            "Variant":        variant_label,
            "Variant_Position": var_pos,
            "PDB_Found":      True,
        }

        if var_pos is None:
            # Regulatory / intronic variant — no protein position
            row.update({
                "asp_real":        0.0,
                "asp_dist_A":      None,
                "res_real":        0.4,
                "res_neighbours":  None,
                "drs_real":        0.4,
                "domain_name":     "Regulatory/non-coding",
                "structural_score_real": 0.5*0.0 + 0.3*0.4 + 0.2*0.4,
                "structural_score_method": "Rule-based (regulatory variant)",
            })
            results.append(row)
            print(f"    {variant_label[:45]:45s}  -> regulatory, asp=0.00")
            continue

        if var_pos not in residues:
            print(f"    {variant_label[:45]:45s}  -> pos {var_pos} not in structure")
            row["PDB_Found"] = False
            results.append(row)
            continue

        var_res = residues[var_pos]

        # --- 1. Active-site proximity (real distance) ---
        min_dist = None
        nearest_cat = None
        for cat_res in cat_residues:
            d = ca_distance(var_res, cat_res)
            if d is not None and (min_dist is None or d < min_dist):
                min_dist = d
                nearest_cat = cat_res.get_id()[1]

        asp = dist_to_asp(min_dist)

        # --- 2. Burial proxy (CA neighbour count within 10 A) ---
        n_neighbours = 0
        try:
            var_ca = var_res["CA"].get_vector()
            for other_pos, other_res in residues.items():
                if abs(other_pos - var_pos) < 2:
                    continue   # skip self and immediate peptide neighbours
                try:
                    other_ca = other_res["CA"].get_vector()
                    dist = math.sqrt(sum((a - b)**2 for a, b in
                                        zip(var_ca, other_ca)))
                    if dist <= 10.0:
                        n_neighbours += 1
                except KeyError:
                    pass
        except KeyError:
            pass

        res_score = neighbours_to_res(n_neighbours)

        # --- 3. Domain relevance ---
        drs, domain_name = position_to_drs(gene, var_pos)

        # --- Composite ---
        struct_score = round(0.5 * asp + 0.3 * drs + 0.2 * res_score, 4)

        row.update({
            "asp_real":        round(asp, 2),
            "asp_dist_A":      round(min_dist, 1) if min_dist is not None else None,
            "nearest_catalytic_residue": nearest_cat,
            "res_real":        round(res_score, 2),
            "res_neighbours":  n_neighbours,
            "drs_real":        round(drs, 2),
            "domain_name":     domain_name,
            "structural_score_real": struct_score,
            "structural_score_method": "AlphaFold PDB + BioPython (real distance + burial)",
        })
        results.append(row)
        print(f"    {variant_label[:45]:45s}  pos={var_pos:4d}  "
              f"dist={min_dist:5.1f}A  nbrs={n_neighbours:2d}  "
              f"asp={asp:.2f}  res={res_score:.2f}  drs={drs:.2f}  "
              f"score={struct_score:.3f}")

# ---------------------------------------------------------------
# Save
# ---------------------------------------------------------------
if not results:
    print("\n[WARNING] No results generated — no PDB files found in 'alphafold structures/'.")
    print(f"[ACTION]  Download AlphaFold v6 PDB files from https://alphafold.ebi.ac.uk")
    print(f"          and place them in the 'alphafold structures/' folder, then re-run.")
else:
    df = pd.DataFrame(results)
    # Per gene: take the variant with highest structural_score as representative.
    # Exclude only rows where the residue position was absent from the PDB structure
    # (PDB_Found=False). Regulatory/intronic variants (PDB_Found=True, pos=None)
    # are kept because they still carry a valid rule-based score.
    best_per_gene = (df[df["PDB_Found"] != False]  # noqa: E712  (intentional: catches NaN too)
                     .sort_values("structural_score_real", ascending=False)
                     .drop_duplicates("Gene"))
    best_per_gene.to_csv("results/real_structural_scores.csv", index=False)
    df.to_csv("results/real_structural_scores_all_variants.csv", index=False)

    print(f"\n[OUTPUT] results/real_structural_scores.csv ({len(best_per_gene)} genes)")
    print(f"[OUTPUT] results/real_structural_scores_all_variants.csv ({len(df)} variants)")
    print("\n[TABLE] Per-gene real structural scores:")
    print("-" * 80)
    print(f"{'Gene':<10} | {'Variant':<30} | {'dist(A)':>7} | "
          f"{'asp':>5} | {'res':>5} | {'drs':>5} | {'Score':>6}")
    print("-" * 80)
    for _, r in best_per_gene.sort_values("structural_score_real", ascending=False).iterrows():
        dist_str = f"{r['asp_dist_A']:5.1f}" if r['asp_dist_A'] is not None else "  N/A"
        print(f"{r['Gene']:<10} | {str(r['Variant'])[:30]:<30} | {dist_str} | "
              f"{r['asp_real']:5.2f} | {r['res_real']:5.2f} | {r['drs_real']:5.2f} | "
              f"{r['structural_score_real']:6.4f}")

print("\n" + "=" * 70)
print("[DONE] Real structural analysis complete.")
print("=" * 70)
