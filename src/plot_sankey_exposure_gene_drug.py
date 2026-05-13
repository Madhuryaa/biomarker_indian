# -*- coding: utf-8 -*-
"""
Sankey Diagram: Exposure -> Gene -> Drug Network
=================================================
Reads real data from:
  - data/exposome.csv        (Exposure-Gene-Drug links + mechanism)
  - results/gene_env_scores.csv  (env_score per gene → link weight)

Link thickness scaled by gene env_score.
Distinct colour palettes per layer:
  Exposure : warm amber/orange
  Gene     : teal/blue-green
  Drug     : purple/violet

Output: figures/sankey_gene_drug_network.html
"""

import os
import pandas as pd
import plotly.graph_objects as go

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

print("=" * 65)
print("[PLOT] Sankey: Exposure -> Gene -> Drug (real data)")
print("=" * 65)

# ---------------------------------------------------------------
# Load data
# ---------------------------------------------------------------
expo = pd.read_csv("data/exposome.csv")
env  = pd.read_csv("results/gene_env_scores.csv")[["gene", "env_score"]]
env_map = dict(zip(env["gene"], env["env_score"]))

# Clean up exposure labels
label_map = {
    "smoking":             "Smoking",
    "alcohol":             "Alcohol",
    "air_pollution":       "Air Pollution",
    "heavy_metals":        "Heavy Metals",
    "pesticide_exposure":  "Pesticides",
    "diet_phytochemicals": "Diet/Phyto",
}
expo["exposure_label"] = expo["exposure"].map(label_map).fillna(expo["exposure"].str.title())

# Capitalise drug names nicely
expo["drug_label"] = expo["drug"].str.title()

# ---------------------------------------------------------------
# Build unique ordered node lists
# ---------------------------------------------------------------
exposures = sorted(expo["exposure_label"].unique())
genes     = sorted(expo["gene"].unique())
drugs     = sorted(expo["drug_label"].unique())

all_nodes  = exposures + genes + drugs
node_index = {n: i for i, n in enumerate(all_nodes)}

print(f"  Exposures : {len(exposures)}")
print(f"  Genes     : {len(genes)}")
print(f"  Drugs     : {len(drugs)}")

# ---------------------------------------------------------------
# Per-exposure colour (solid for nodes, rgba for links)
# Each exposure gets its own hue; genes/drugs inherit the colour
# of whichever exposure contributes most to them.
# ---------------------------------------------------------------
exposure_solid = {
    "Smoking":       "#E74C3C",   # red
    "Alcohol":       "#E67E22",   # orange
    "Air Pollution": "#3498DB",   # blue
    "Heavy Metals":  "#8E44AD",   # purple
    "Pesticides":    "#27AE60",   # green
    "Diet/Phyto":    "#F1C40F",   # yellow
}
# rgba versions at low alpha for thin links
def to_rgba(hex_col, alpha=0.22):
    h = hex_col.lstrip("#")
    r, g, b = int(h[0:2],16), int(h[2:4],16), int(h[4:6],16)
    return f"rgba({r},{g},{b},{alpha})"

exposure_rgba = {k: to_rgba(v) for k, v in exposure_solid.items()}

# Assign each gene its dominant exposure colour
# (exposure with highest env_score contribution, else first appearance)
gene_dominant_exposure = {}
for _, row in expo.iterrows():
    g = row["gene"]
    e = row["exposure_label"]
    sc = env_map.get(g, 0)
    if g not in gene_dominant_exposure:
        gene_dominant_exposure[g] = (e, sc)
    else:
        if sc > gene_dominant_exposure[g][1]:
            gene_dominant_exposure[g] = (e, sc)

gene_color  = {g: exposure_solid[info[0]]  for g, info in gene_dominant_exposure.items()}
gene_rgba   = {g: exposure_rgba[info[0]]   for g, info in gene_dominant_exposure.items()}

# Drug colour = colour of the gene that connects to it (first encountered)
drug_color = {}
drug_rgba  = {}
for _, row in expo.iterrows():
    dl = row["drug_label"]
    g  = row["gene"]
    if dl not in drug_color:
        drug_color[dl] = gene_color.get(g, "#95A5A6")
        drug_rgba[dl]  = gene_rgba.get(g,  "rgba(149,165,166,0.22)")

# Build node colour list
node_colors = (
    [exposure_solid[e] for e in exposures] +
    [gene_color.get(g, "#95A5A6") for g in genes] +
    [drug_color.get(d, "#95A5A6") for d in drugs]
)

# ---------------------------------------------------------------
# Build Sankey links – very thin (weight scaled 0.4–2.5)
# ---------------------------------------------------------------
max_score = max(env_map.values()) if env_map else 1.0

def weight(gene):
    s = env_map.get(gene, 0.05)
    return max(0.4, round(s / max_score * 2.5, 2))

sources, targets, values, link_colors, link_hover = [], [], [], [], []

# --- Exposure → Gene ---
eg_seen = {}
for _, row in expo.iterrows():
    key = (row["exposure_label"], row["gene"])
    if key not in eg_seen:
        eg_seen[key] = {"weight": weight(row["gene"]), "mechs": set()}
    eg_seen[key]["mechs"].add(row["mechanism"])

for (exp_lbl, gene), info in eg_seen.items():
    sources.append(node_index[exp_lbl])
    targets.append(node_index[gene])
    values.append(info["weight"])
    link_colors.append(exposure_rgba[exp_lbl])
    mechs = ", ".join(sorted(info["mechs"]))
    link_hover.append(
        f"<b>{exp_lbl} → {gene}</b><br>"
        f"Mechanism(s): {mechs}<br>"
        f"env_score: {env_map.get(gene, 'N/A'):.3f}"
    )

# --- Gene → Drug ---
gd_seen = {}
for _, row in expo.iterrows():
    key = (row["gene"], row["drug_label"])
    if key not in gd_seen:
        gd_seen[key] = {"weight": weight(row["gene"]),
                        "effects": set(), "evidence": set()}
    gd_seen[key]["effects"].add(row["effect"])
    gd_seen[key]["evidence"].add(row["evidence"])

for (gene, drug_lbl), info in gd_seen.items():
    sources.append(node_index[gene])
    targets.append(node_index[drug_lbl])
    values.append(info["weight"])
    link_colors.append(gene_rgba.get(gene, "rgba(149,165,166,0.22)"))
    effects  = ", ".join(sorted(info["effects"]))
    evidence = ", ".join(sorted(info["evidence"]))
    link_hover.append(
        f"<b>{gene} → {drug_lbl}</b><br>"
        f"Effect: {effects}<br>"
        f"Evidence: {evidence}"
    )

# ---------------------------------------------------------------
# Build figure
# ---------------------------------------------------------------
fig = go.Figure(go.Sankey(
    arrangement="snap",
    node=dict(
        pad=18,
        thickness=18,
        line=dict(color="white", width=1.2),
        label=all_nodes,
        color=node_colors,
        hovertemplate="<b>%{label}</b><extra></extra>",
    ),
    link=dict(
        source=sources,
        target=targets,
        value=values,
        color=link_colors,
        customdata=link_hover,
        hovertemplate="%{customdata}<extra></extra>",
    ),
))

# ---------------------------------------------------------------
# Layout
# ---------------------------------------------------------------
fig.update_layout(
    title=dict(
        text=(
            "<b>Environmental Modulation of Pharmacogenomic Biomarkers</b><br>"
            "<span style='font-size:13px;color:#636e72'>"
            "Exposure → Gene → Drug Network &nbsp;|&nbsp; Indian Population"
            "</span>"
        ),
        font=dict(size=17, color="#2d3436", family="Arial, sans-serif"),
        x=0.5,
        xanchor="center",
    ),
    font=dict(size=11, family="Arial, sans-serif", color="#2d3436"),
    paper_bgcolor="#F8F9FA",
    plot_bgcolor="#F8F9FA",
    height=900,
    width=1500,
    margin=dict(l=30, r=30, t=110, b=70),
    annotations=[
        dict(x=0.01, y=-0.055, xref="paper", yref="paper",
             text="<b>◀ EXPOSURES</b>",
             showarrow=False, font=dict(size=12, color="#2d3436")),
        dict(x=0.50, y=-0.055, xref="paper", yref="paper",
             text="<b>PGx GENES</b>",
             showarrow=False, font=dict(size=12, color="#2d3436")),
        dict(x=0.99, y=-0.055, xref="paper", yref="paper",
             text="<b>DRUGS ▶</b>",
             showarrow=False, font=dict(size=12, color="#2d3436")),
        # Colour legend for exposures
        dict(x=0.5, y=-0.08, xref="paper", yref="paper",
             text=(
                 "<span style='color:#E74C3C'>■ Smoking</span>  "
                 "<span style='color:#E67E22'>■ Alcohol</span>  "
                 "<span style='color:#3498DB'>■ Air Pollution</span>  "
                 "<span style='color:#8E44AD'>■ Heavy Metals</span>  "
                 "<span style='color:#27AE60'>■ Pesticides</span>  "
                 "<span style='color:#F1C40F'>■ Diet/Phyto</span>"
             ),
             showarrow=False, font=dict(size=11)),
        dict(x=0.5, y=-0.10, xref="paper", yref="paper",
             text="Link width proportional to gene environmental score  |  Gene & drug node colours inherit dominant exposure",
             showarrow=False, font=dict(size=9, color="#636e72")),
    ],
)

# ---------------------------------------------------------------
# Save
# ---------------------------------------------------------------
os.makedirs("figures", exist_ok=True)
out_path = "figures/sankey_gene_drug_network.html"
fig.write_html(out_path, include_plotlyjs="cdn")

# ---------------------------------------------------------------
# Post-process: fix HTML linting warnings (meta-viewport, title,
# lang attribute, inline styles moved to <style> block)
# ---------------------------------------------------------------
with open(out_path, "r", encoding="utf-8") as f:
    html = f.read()

# Replace bare <html> and <head> with proper attributes
html = html.replace(
    "<html>",
    '<html lang="en">'
)
html = html.replace(
    "<head><meta charset=\"utf-8\" /></head>",
    (
        "<head>\n"
        '<meta charset="utf-8" />\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1.0" />\n'
        "<title>Exposure → Gene → Drug | PGx Sankey Network</title>\n"
        "<style>\n"
        "  .plotly-graph-div { display: block; margin: 0 auto; }\n"
        "</style>\n"
        "</head>"
    )
)

# Move inline style from the div to the CSS class above
html = html.replace(
    'class="plotly-graph-div" style="height:900px; width:1500px;"',
    'class="plotly-graph-div"'
)

with open(out_path, "w", encoding="utf-8") as f:
    f.write(html)

print(f"  Exposure→Gene links : {len(eg_seen)}")
print(f"  Gene→Drug links     : {len(gd_seen)}")
print(f"[OK] Saved: {out_path}")
print("=" * 65)
