"""Draw GO co-annotation network for k1, highlighting top-5 GO-enriched genes."""
import re
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import networkx as nx
import numpy as np
import pandas as pd
import scipy.io

BASE = Path(__file__).resolve().parent
OUT  = BASE / "hESC_k1_output"

# ── Load data ──────────────────────────────────────────────────────────────────
mat = scipy.io.loadmat(
    BASE.parent / "500_ChIP-seq_hESC"
    / "3.Build a gene network" / "results"
    / "prewavelet-k1-hESC.mat"
)
genes = []
for n in mat["name"].flatten():
    m = re.search(r"'([^']+)'", str(n))
    genes.append(m.group(1) if m else str(n))

fea     = pd.read_csv(BASE / "GO_BP_hESC_k1_basic.csv")
summary = pd.read_csv(BASE / "hESC_k1_gene_summary.csv")

# top-5 genes by GO_term_count (most enriched)
top5 = summary.sort_values("GO_term_count", ascending=False).head(5)["gene_name"].tolist()
go_counts = dict(zip(summary["gene_name"], summary["GO_term_count"]))
log2fc    = dict(zip(summary["gene_name"], summary["log2FC"]))
print("Top-5 GO-enriched genes:", top5)

# ── Build GO co-annotation network ───────────────────────────────────────────
idx = {g: i for i, g in enumerate(genes)}
G = nx.Graph()
G.add_nodes_from(genes)

# edge weight = number of shared GO terms
shared: dict[tuple, int] = {}
for _, row in fea.iterrows():
    gs = [g for g in str(row["GeneID"]).split("/") if g in idx]
    for a, b in combinations(gs, 2):
        key = (a, b) if a < b else (b, a)
        shared[key] = shared.get(key, 0) + 1

for (a, b), w in shared.items():
    G.add_edge(a, b, weight=w)

# ── Remove isolated nodes (no GO edges) ──────────────────────────────────────
isolated = [n for n in G.nodes if G.degree(n) == 0]
G.remove_nodes_from(isolated)
print(f"Nodes after removing isolated: {G.number_of_nodes()}, Edges: {G.number_of_edges()}")

# ── Layout ────────────────────────────────────────────────────────────────────
np.random.seed(42)
# spring layout, weight drives closer placement
pos = nx.spring_layout(G, weight="weight", k=1.8, iterations=120, seed=42)

# ── Visual attributes ─────────────────────────────────────────────────────────
node_list = list(G.nodes)
degrees   = dict(G.degree())

node_sizes  = []
node_colors = []
node_edges  = []
linewidths  = []

for g in node_list:
    deg = degrees[g]
    # size scales with degree
    size = 180 + deg * 22
    if g in top5:
        node_sizes.append(size + 600)
        node_colors.append("#d62728")   # red
        node_edges.append("#8b0000")
        linewidths.append(2.5)
    else:
        node_sizes.append(size)
        # color by log2FC direction
        fc = log2fc.get(g, 0)
        node_colors.append("#4393c3" if fc < 0 else "#f4a582")
        node_edges.append("#2166ac" if fc < 0 else "#b2182b")
        linewidths.append(1.0)

# edge alpha and width by shared term count
edge_list   = list(G.edges(data=True))
edge_widths = [0.3 + d["weight"] * 0.25 for _, _, d in edge_list]
edge_alphas = [min(0.15 + d["weight"] * 0.07, 0.65) for _, _, d in edge_list]

# ── Draw ──────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(14, 11))
fig.patch.set_facecolor("#f8f8f8")
ax.set_facecolor("#f8f8f8")

# edges (draw in batches by alpha group to approximate per-edge alpha)
for (u, v, d), w, a in zip(edge_list, edge_widths, edge_alphas):
    nx.draw_networkx_edges(
        G, pos, edgelist=[(u, v)], width=w, alpha=a,
        edge_color="#666666", ax=ax
    )

# nodes
nx.draw_networkx_nodes(
    G, pos,
    nodelist=node_list,
    node_size=node_sizes,
    node_color=node_colors,
    edgecolors=node_edges,
    linewidths=linewidths,
    ax=ax
)

# labels: top5 always visible + large; others shown if degree >= 10
label_nodes = {
    g: g for g in node_list
    if g in top5 or degrees[g] >= 12
}
# separate font sizes
top5_labels  = {g: g for g in label_nodes if g in top5}
other_labels = {g: g for g in label_nodes if g not in top5}

nx.draw_networkx_labels(
    G, pos, labels=top5_labels,
    font_size=11, font_weight="bold", font_color="white", ax=ax
)
nx.draw_networkx_labels(
    G, pos, labels=other_labels,
    font_size=7.5, font_color="#222222", ax=ax
)

# ── Legend ────────────────────────────────────────────────────────────────────
legend_handles = [
    mpatches.Patch(color="#d62728", label=f"Top-5 GO-enriched genes ({', '.join(top5)})"),
    mpatches.Patch(color="#4393c3", label="Other genes — downregulated (log2FC < 0)"),
    mpatches.Patch(color="#f4a582", label="Other genes — upregulated (log2FC > 0)"),
    mpatches.Patch(color="#cccccc", label="5 isolated genes hidden (no GO edges)"),
]
ax.legend(handles=legend_handles, loc="lower left", fontsize=9,
          framealpha=0.85, edgecolor="#aaaaaa")

ax.set_title(
    "GO Co-annotation Network — hESC k1 subnetwork\n"
    "Edge weight ∝ number of shared significant GO BP terms  |  "
    "Node size ∝ GO network degree",
    fontsize=12, fontweight="bold", pad=12
)
ax.axis("off")

# annotation box
stats_txt = (
    f"Nodes: {G.number_of_nodes()}  |  Edges: {G.number_of_edges()}\n"
    f"Isolated (no GO): {len(isolated)}  |  Total GO terms: 32"
)
ax.text(0.99, 0.01, stats_txt, transform=ax.transAxes,
        ha="right", va="bottom", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.7, edgecolor="#aaaaaa"))

plt.tight_layout()
out_path = OUT / "FigS_GO_network.png"
plt.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="#f8f8f8")
plt.close()
print(f"Saved: {out_path}")
