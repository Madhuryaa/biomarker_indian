"""
render_all_alphafold.py
========================
Renders real AlphaFold PDB backbone traces for all 14 pharmacogenes
with actual PDB files. Outputs:
  figures/alphafold/  — one PNG per gene
  figures/alphafold_overview_grid.png — 3×5 overview panel

Run from project root:
    py -3.12 src/render_all_alphafold.py
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from Bio.PDB.PDBParser import PDBParser
import warnings, os, math
warnings.filterwarnings("ignore")

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

AF_DIR  = "alphafold structures"
OUT_DIR = "figures/alphafold"
os.makedirs(OUT_DIR, exist_ok=True)

# ── Gene registry: UniProt → full metadata ─────────────────────────────────
GENES = [
    dict(gene="SLCO1B1", uniprot="Q9Y6L6", pdb="AF-Q9Y6L6-F1-model_v6.pdb",
         variant_res=174,  variant_label="p.V174A\n(CPIC rs4149056)",
         active_sites=[174, 291, 390],
         domain="TM2-TM5 transmembrane core / substrate cavity",
         struct_score=1.00, score_col="#c0392b",
         drug="Statins / Methotrexate",
         note="100× Indian-enriched | OATP1B1 uptake transporter"),

    dict(gene="CYP2C9",  uniprot="P11712", pdb="AF-P11712-F1-model_v6.pdb",
         variant_res=359,  variant_label="p.I359L\n(CPIC *3)",
         active_sites=[359, 476, 216],
         domain="SRS5 substrate recognition / Ile359",
         struct_score=1.00, score_col="#c0392b",
         drug="Warfarin / NSAIDs / Phenytoin",
         note="CPIC Level 1A | Directly at active site"),

    dict(gene="ABCB1",   uniprot="P08183", pdb="AF-P08183-F1-model_v6.pdb",
         variant_res=893,  variant_label="p.S893A\n(CPIC rs2032582)",
         active_sites=[893, 339, 986],
         domain="TMD2 / drug-binding cavity (Ser893)",
         struct_score=0.96, score_col="#c0392b",
         drug="Digoxin / HIV drugs / Anticancer",
         note="Air-pollution modulated | P-glycoprotein efflux"),

    dict(gene="TPMT",    uniprot="P51580", pdb="AF-P51580-F1-model_v6.pdb",
         variant_res=240,  variant_label="p.Y240C\n(CPIC *3C)",
         active_sites=[240, 213, 107],
         domain="Catalytic cleft Tyr240",
         struct_score=0.96, score_col="#c0392b",
         drug="Mercaptopurine / Azathioprine",
         note="CPIC Level 1A | Thiopurine methyltransferase"),

    dict(gene="DPYD",    uniprot="Q12882", pdb="AF-Q12882-F1-model_v6.pdb",
         variant_res=949,  variant_label="p.D949V\n(rs67376798)",
         active_sites=[949, 668, 872],
         domain="C-terminal [Fe-S] cluster II",
         struct_score=0.90, score_col="#e74c3c",
         drug="5-Fluorouracil / Capecitabine",
         note="CPIC Level 1A | DPD deficiency → fluorouracil toxicity"),

    dict(gene="CYP2C19", uniprot="P33261", pdb="AF-P33261-F1-model_v6.pdb",
         variant_res=212,  variant_label="p.W212X\n(CPIC *2)",
         active_sites=[208, 205, 490],
         domain="SRS2 substrate recognition Ile205/Val208",
         struct_score=0.86, score_col="#e74c3c",
         drug="Clopidogrel / PPIs / Antidepressants",
         note="42% of Indians carry *2 | Poor metaboliser"),

    dict(gene="NAT2",    uniprot="P11245", pdb="AF-P11245-F1-model_v6.pdb",
         variant_res=160,  variant_label="p.T160P\n(CPIC *5)",
         active_sites=[107, 122, 286],
         domain="Catalytic core His107-Asp122",
         struct_score=0.76, score_col="#e67e22",
         drug="Isoniazid (TB) / Hydralazine",
         note="54% of Indians are slow acetylators"),

    dict(gene="CYP2D6",  uniprot="P10635", pdb="AF-P10635-F1-model_v6.pdb",
         variant_res=278,  variant_label="p.R278C\n(IndiGen)",
         active_sites=[120, 216, 374],
         domain="Core CYP fold / I-helix",
         struct_score=0.66, score_col="#e67e22",
         drug="Codeine / Tamoxifen / Antidepressants",
         note="Metabolises ~25% of all drugs"),

    dict(gene="ABCG2",   uniprot="Q9UNQ0", pdb="AF-Q9UNQ0-F1-model_v6.pdb",
         variant_res=404,  variant_label="p.V404I\n(IndiGen 4:89028403)",
         active_sites=[380, 211, 86],
         domain="ECL3 / TMD-NBD junction (residues 361-655)",
         struct_score=0.52, score_col="#3498db",
         drug="Leflunomide / Allopurinol / Chemo",
         note="PharmGKB Level 1A | 5× Indian-enriched"),

    dict(gene="UGT1A1",  uniprot="P22309", pdb="AF-P22309-F1-model_v6.pdb",
         variant_res=71,   variant_label="p.G71R\n(CPIC *6)",
         active_sites=[37,  86, 394],
         domain="N-terminal substrate domain (His37)",
         struct_score=0.62, score_col="#3498db",
         drug="Irinotecan / Atazanavir",
         note="Common in East/South Asians | Gilbert syndrome"),

    dict(gene="CYP1A2",  uniprot="P05177", pdb="AF-P05177-F1-model_v6.pdb",
         variant_res=349,  variant_label="p.T349I\n(IndiGen)",
         active_sites=[458, 321, 121],
         domain="Heme-binding / substrate channel",
         struct_score=0.52, score_col="#3498db",
         drug="Clozapine / Theophylline / Caffeine",
         note="Strongest smoking induction via AhR pathway"),

    dict(gene="CYP2E1",  uniprot="P05181", pdb="AF-P05181-F1-model_v6.pdb",
         variant_res=None, variant_label="Regulatory variant\n(intron 7)",
         active_sites=[365, 129, 297],
         domain="Heme-binding / substrate channel",
         struct_score=0.20, score_col="#27ae60",
         drug="Paracetamol / Ethanol / Anaesthetics",
         note="Regulatory variant — no direct structural impact"),

    dict(gene="VKORC1",  uniprot="Q9BQB6", pdb="AF-Q9BQB6-F1-model_v6.pdb",
         variant_res=None, variant_label="Promoter variant\n(-1639G>A)",
         active_sites=[51,  56,  65],
         domain="Endoplasmic reticulum membrane",
         struct_score=0.20, score_col="#27ae60",
         drug="Warfarin / Acenocoumarol",
         note="~40% lower VKORC1 expression in variant carriers"),

    dict(gene="CYP3A4",  uniprot="P08684", pdb="AF-P08684-F1-model_v6.pdb",
         variant_res=None, variant_label="Intronic variant\n(*22 c.522-191C>T)",
         active_sites=[369, 373, 120],
         domain="SRS1-SRS6 substrate recognition",
         struct_score=0.20, score_col="#27ae60",
         drug="Statins / Immunosuppressants / ~50% of drugs",
         note="Most important drug-metabolising enzyme"),
]

# Score colour bar labels
def score_to_label(s):
    if s >= 0.90: return "Direct active-site hit"
    if s >= 0.70: return "Near active site (high impact)"
    if s >= 0.50: return "Moderate proximity"
    return "Distal / regulatory"

parser = PDBParser(QUIET=True)

def get_ca_data(pdb_path):
    struct  = parser.get_structure("X", pdb_path)
    if struct is None:
        raise ValueError(f"Could not parse PDB: {pdb_path}")
    model   = struct[0]
    chain   = list(model.get_chains())[0]
    xs, ys, zs, bfs, resnums = [], [], [], [], []
    for res in chain.get_residues():
        if "CA" in res:
            ca    = res["CA"]
            coord = ca.get_vector().get_array()
            xs.append(coord[0]); ys.append(coord[1]); zs.append(coord[2])
            bfs.append(ca.get_bfactor())
            resnums.append(res.get_id()[1])
    return (np.array(xs), np.array(ys), np.array(zs),
            np.array(bfs), np.array(resnums))

def project_pca(xs, ys, zs):
    coords = np.stack([xs, ys, zs], axis=1)
    coords -= coords.mean(axis=0)
    _, eigvecs = np.linalg.eigh(np.cov(coords.T))
    pc1, pc2 = eigvecs[:, -1], eigvecs[:, -2]
    return coords @ pc1, coords @ pc2

def render_single(ax, cfg, pdb_path, dark_bg=True):
    bg = "#0d1117" if dark_bg else "white"
    ax.set_facecolor(bg)
    ax.axis("off")

    xs, ys, zs, bfs, resnums = get_ca_data(pdb_path)
    px, py = project_pca(xs, ys, zs)
    span_x = px.max() - px.min() or 1
    span_y = py.max() - py.min() or 1

    # Backbone
    ax.plot(px, py, "-", color="#21262d" if dark_bg else "#dddddd",
            lw=0.5, zorder=1, alpha=0.6)

    # Residues by pLDDT
    ax.scatter(px, py, c=bfs, cmap="Blues", vmin=50, vmax=100,
               s=10, zorder=2, alpha=0.85, rasterized=True)

    # Active sites
    for i, ar in enumerate(cfg["active_sites"]):
        mask = resnums == ar
        if mask.any():
            ax.scatter(px[mask], py[mask], s=180, color="#f0a500",
                       zorder=5, edgecolors="white", linewidths=1.2, marker="D")
            if i == 0:
                ax.annotate("Active\nsite",
                    xy=(px[mask][0], py[mask][0]),
                    xytext=(px[mask][0] - span_x * 0.16,
                            py[mask][0] - span_y * 0.12),
                    color="#f0a500", fontsize=6.5,
                    arrowprops=dict(arrowstyle="->", color="#f0a500", lw=1.0),
                    zorder=8)

    # Variant residue
    if cfg["variant_res"] is not None:
        vmask = resnums == cfg["variant_res"]
        if vmask.any():
            ax.scatter(px[vmask], py[vmask], s=380, color=cfg["score_col"],
                       zorder=6, edgecolors="white", linewidths=1.8, marker="*")
            ax.annotate(cfg["variant_label"],
                xy=(px[vmask][0], py[vmask][0]),
                xytext=(px[vmask][0] + span_x * 0.1,
                        py[vmask][0] + span_y * 0.12),
                color=cfg["score_col"], fontsize=6.5, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=cfg["score_col"], lw=1.2),
                zorder=9)
    else:
        # Regulatory — mark centre
        cx, cy = px.mean(), py.mean()
        ax.scatter([cx], [cy], s=220, color=cfg["score_col"],
                   marker="X", zorder=6, edgecolors="white", linewidths=1.2)
        ax.text(cx, cy + span_y * 0.08, "Regulatory\nvariant",
                ha="center", fontsize=6, color=cfg["score_col"])

    txt_col = "white" if dark_bg else "#2c3e50"
    muted   = "#8b949e" if dark_bg else "#666666"
    ax.set_title(
        f"{cfg['gene']}  ({cfg['uniprot']})\n"
        f"Score: {cfg['struct_score']}  |  {score_to_label(cfg['struct_score'])}",
        color=txt_col, fontsize=9, fontweight="bold", pad=6)
    ax.text(0.02, 0.05, cfg["domain"],
            transform=ax.transAxes, color=muted, fontsize=6, style="italic")
    ax.text(0.02, 0.01, cfg["drug"],
            transform=ax.transAxes, color=cfg["score_col"], fontsize=6.5, fontweight="bold")

    return len(resnums), bfs.min(), bfs.max()

# ── 1. Individual PNGs ─────────────────────────────────────────────────────
print("Rendering individual gene structures...")
for cfg in GENES:
    pdb_path = os.path.join(AF_DIR, cfg["pdb"])
    if not os.path.exists(pdb_path):
        print(f"  SKIP {cfg['gene']} — PDB not found")
        continue

    fig, ax = plt.subplots(figsize=(7, 6))
    fig.patch.set_facecolor("#0d1117")

    n_res, plddt_min, plddt_max = render_single(ax, cfg, pdb_path)

    # pLDDT colourbar
    sm = ScalarMappable(cmap="Blues", norm=Normalize(vmin=50, vmax=100))
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.02, shrink=0.6)
    cbar.set_label("pLDDT confidence", color="#8b949e", fontsize=8, labelpad=4)
    cbar.ax.tick_params(colors="#8b949e", labelsize=7)
    plt.setp(plt.getp(cbar.ax.axes, "yticklabels"), color="#8b949e")

    # Info block
    info = (f"UniProt: {cfg['uniprot']}   |   Residues: {n_res}   |   "
            f"pLDDT: {plddt_min:.0f}–{plddt_max:.0f}\n"
            f"{cfg['note']}")
    fig.text(0.5, 0.01, info, ha="center", fontsize=7.5,
             color="#8b949e", style="italic")

    # Legend
    leg = [
        plt.scatter([], [], s=120, color=cfg["score_col"], marker="*",
                    label="Variant residue"),
        plt.scatter([], [], s=80,  color="#f0a500", marker="D",
                    label="Active site residues"),
        plt.scatter([], [], s=60,  color="#388bfd", marker="o",
                    label="pLDDT > 90 (high confidence)"),
    ]
    ax.legend(handles=leg, loc="upper right", fontsize=7,
              facecolor="#161b22", edgecolor="#30363d",
              labelcolor="white", framealpha=0.92)

    fig.suptitle(
        f"AlphaFold v4 Structure  —  {cfg['gene']}\n"
        f"Cα backbone trace  |  Coloured by pLDDT confidence",
        color="white", fontsize=11, fontweight="bold", y=0.98)

    plt.tight_layout(rect=(0, 0.04, 1, 0.95))
    out = os.path.join(OUT_DIR, f"{cfg['gene']}_alphafold.png")
    fig.savefig(out, dpi=200, bbox_inches="tight",
                facecolor=fig.get_facecolor())
    plt.close()
    print(f"  Saved: figures/alphafold/{cfg['gene']}_alphafold.png  "
          f"({n_res} residues, pLDDT {plddt_min:.0f}-{plddt_max:.0f})")

# ── 2. Overview grid (3 columns × 5 rows = 15 panels, last blank) ─────────
print("\nRendering overview grid...")
n_cols = 3
n_rows = math.ceil(len(GENES) / n_cols)   # 5

fig, axes = plt.subplots(n_rows, n_cols, figsize=(18, n_rows * 4.2))
fig.patch.set_facecolor("#0d1117")
axes_flat = axes.flatten()

for i, cfg in enumerate(GENES):
    ax = axes_flat[i]
    pdb_path = os.path.join(AF_DIR, cfg["pdb"])
    if os.path.exists(pdb_path):
        render_single(ax, cfg, pdb_path)
    else:
        ax.set_facecolor("#0d1117"); ax.axis("off")
        ax.text(0.5, 0.5, f"{cfg['gene']}\n(PDB not found)",
                ha="center", va="center", color="red",
                transform=ax.transAxes)

# Hide any unused panels
for j in range(len(GENES), len(axes_flat)):
    axes_flat[j].set_facecolor("#0d1117")
    axes_flat[j].axis("off")

# Shared pLDDT colourbar
sm = ScalarMappable(cmap="Blues", norm=Normalize(vmin=50, vmax=100))
sm.set_array([])
cbar_ax = fig.add_axes((0.92, 0.15, 0.012, 0.70))
cbar = fig.colorbar(sm, cax=cbar_ax)
cbar.set_label("pLDDT confidence", color="#8b949e", fontsize=10, labelpad=6)
cbar.ax.tick_params(colors="#8b949e", labelsize=8)
plt.setp(plt.getp(cbar.ax.axes, "yticklabels"), color="#8b949e")

fig.suptitle(
    "AlphaFold v4 Real PDB Backbone Traces  —  All 14 Pharmacogenes\n"
    "Cα atoms coloured by pLDDT  |  ★ = Indian-enriched variant  |  "
    "◆ = Active site residues  |  Score colour = structural impact level",
    color="white", fontsize=13, fontweight="bold", y=0.995)

plt.subplots_adjust(left=0.01, right=0.91, top=0.96, bottom=0.01,
                    hspace=0.45, wspace=0.15)
out_grid = "figures/alphafold_overview_grid.png"
fig.savefig(out_grid, dpi=180, bbox_inches="tight",
            facecolor=fig.get_facecolor())
plt.close()
print(f"Saved: {out_grid}")

print("\n[DONE] All AlphaFold structure images saved.")
print(f"  Individual: figures/alphafold/  ({len(GENES)} files)")
print(f"  Overview:   figures/alphafold_overview_grid.png")
