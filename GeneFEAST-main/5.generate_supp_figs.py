"""Generate Fig. S1 (A-D) for k1 supplementary materials."""
import re
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import scipy.io

BASE = Path(__file__).resolve().parent
OUT = BASE / "hESC_k1_output"

# ── Panel A-C data ────────────────────────────────────────────────────────────
GCN_EDGES = 284
GO_EDGES = 333
TP, FP, FN = 182, 151, 102
PREC = 0.5465
REC = 0.6408
F1 = 0.5900
PREC_S = 0.5595
REC_S = 0.4965
F1_S = 0.5261

gene_data = [
    ("SOX2", 0.8846, 0.8519, 0.92),
    ("TFAP2A", 0.8679, 0.8846, 0.8519),
    ("GRHL2", 0.8000, 0.7692, 0.8333),
    ("NFE2L3", 0.7917, 0.7600, 0.8261),
    ("HESX1", 0.7826, 0.6923, 0.9000),
    ("ARNT2", 0.7600, 0.7037, 0.8261),
    ("ZNF165", 0.7234, 0.6800, 0.7727),
    ("ELAVL2", 0.7234, 0.7727, 0.6800),
    ("PER3", 0.6957, 0.6667, 0.7273),
    ("TEAD4", 0.6809, 0.6400, 0.7273),
]
genes = [d[0] for d in gene_data]
f1_vals = [d[1] for d in gene_data]
pr_vals = [d[2] for d in gene_data]
re_vals = [d[3] for d in gene_data]

COL_TP = "#4393c3"
COL_FP = "#d6604d"
COL_FN = "#92c5de"
COL_P = "#2166ac"
COL_R = "#d6604d"
COL_F1 = "#4dac26"
GREY = "#888888"


def extract_genes(name_array) -> list[str]:
    genes_out = []
    for n in name_array.flatten():
        m = re.search(r"'([^']+)'", str(n))
        genes_out.append(m.group(1) if m else str(n))
    return genes_out


def build_go_network():
    mat_path = BASE.parent / "3.Build a gene network" / "prewavelet-k1-hESC.mat"
    if mat_path.exists():
        mat = scipy.io.loadmat(mat_path)
        gene_list = extract_genes(mat["name"])
    else:
        gene_list = pd.read_csv(BASE / "hESC_k1_goi.csv")["gene_name"].tolist()
    fea = pd.read_csv(BASE / "GO_BP_hESC_k1_basic.csv")
    summary = pd.read_csv(BASE / "hESC_k1_gene_summary.csv")

    top5 = summary.sort_values("GO_term_count", ascending=False).head(5)["gene_name"].tolist()
    log2fc = dict(zip(summary["gene_name"], summary["log2FC"]))
    idx = {g: i for i, g in enumerate(gene_list)}

    graph = nx.Graph()
    graph.add_nodes_from(gene_list)
    for _, row in fea.iterrows():
        gs = [g for g in str(row["GeneID"]).split("/") if g in idx]
        for a, b in combinations(gs, 2):
            key = (a, b) if a < b else (b, a)
            if graph.has_edge(*key):
                graph[key[0]][key[1]]["weight"] += 1
            else:
                graph.add_edge(key[0], key[1], weight=1)

    isolated = [n for n in graph.nodes if graph.degree(n) == 0]
    graph.remove_nodes_from(isolated)
    return graph, top5, log2fc, isolated


def draw_panel_d(ax, graph, top5, log2fc, isolated):
    np.random.seed(42)
    pos = nx.spring_layout(graph, weight="weight", k=1.8, iterations=120, seed=42)
    degrees = dict(graph.degree())
    node_list = list(graph.nodes)

    node_sizes, node_colors, node_edges, linewidths = [], [], [], []
    for g in node_list:
        deg = degrees[g]
        size = 120 + deg * 16
        if g in top5:
            node_sizes.append(size + 400)
            node_colors.append("#d62728")
            node_edges.append("#8b0000")
            linewidths.append(2.0)
        else:
            node_sizes.append(size)
            fc = log2fc.get(g, 0)
            node_colors.append("#4393c3" if fc < 0 else "#f4a582")
            node_edges.append("#2166ac" if fc < 0 else "#b2182b")
            linewidths.append(0.8)

    edge_list = list(graph.edges(data=True))
    for u, v, d in edge_list:
        w = 0.2 + d["weight"] * 0.18
        a = min(0.12 + d["weight"] * 0.05, 0.5)
        nx.draw_networkx_edges(graph, pos, edgelist=[(u, v)], width=w, alpha=a, edge_color="#666666", ax=ax)

    nx.draw_networkx_nodes(
        graph, pos,
        nodelist=node_list,
        node_size=node_sizes,
        node_color=node_colors,
        edgecolors=node_edges,
        linewidths=linewidths,
        ax=ax,
    )

    top5_labels = {g: g for g in node_list if g in top5}
    other_labels = {g: g for g in node_list if g not in top5 and degrees[g] >= 12}
    nx.draw_networkx_labels(graph, pos, labels=top5_labels, font_size=8, font_weight="bold", font_color="white", ax=ax)
    nx.draw_networkx_labels(graph, pos, labels=other_labels, font_size=6, font_color="#222222", ax=ax)

    legend_handles = [
        mpatches.Patch(color="#d62728", label=f"Top-5 GO-enriched ({', '.join(top5)})"),
        mpatches.Patch(color="#4393c3", label="Downregulated (log2FC < 0)"),
        mpatches.Patch(color="#f4a582", label="Upregulated (log2FC > 0)"),
    ]
    ax.legend(handles=legend_handles, loc="lower left", fontsize=7, framealpha=0.85, edgecolor="#aaaaaa")
    ax.set_title(
        "(D)  GO co-annotation network (29 nodes, 333 edges)",
        fontsize=10, fontweight="bold", pad=6,
    )
    ax.text(
        0.99, 0.01,
        f"Isolated hidden: {len(isolated)}  |  GO terms: 32",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.7, edgecolor="#aaaaaa"),
    )
    ax.axis("off")


def main() -> None:
    graph, top5, log2fc, isolated = build_go_network()

    fig = plt.figure(figsize=(16, 9))
    fig.patch.set_facecolor("white")
    gs = gridspec.GridSpec(2, 3, figure=fig, height_ratios=[1, 1.15], hspace=0.38, wspace=0.32)

    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[0, 2])
    ax4 = fig.add_subplot(gs[1, :])

    # Panel A
    ax1.barh(0, TP, left=0, color=COL_TP, label=f"Shared (TP={TP})")
    ax1.barh(0, FN, left=TP, color=COL_FN, label=f"GCN-only (FN={FN})")
    ax1.barh(1, TP, left=0, color=COL_TP)
    ax1.barh(1, FP, left=TP, color=COL_FP, label=f"GO-only (FP={FP})")
    ax1.set_yticks([0, 1])
    ax1.set_yticklabels(["GCN network\n(ground truth)\n284 edges", "GO network\n(predicted)\n333 edges"], fontsize=8)
    ax1.set_xlabel("Number of gene-gene edges", fontsize=8)
    ax1.set_title("(A)  Edge overlap: GCN vs GO network", fontsize=10, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=7, framealpha=0.7)
    ax1.set_xlim(0, 380)
    ax1.spines[["top", "right"]].set_visible(False)
    ax1.text(TP / 2, 0, f"TP={TP}", ha="center", va="center", fontsize=7, color="white", fontweight="bold")
    ax1.text(TP + FN / 2, 0, f"FN={FN}", ha="center", va="center", fontsize=7, color="white")
    ax1.text(TP / 2, 1, f"TP={TP}", ha="center", va="center", fontsize=7, color="white", fontweight="bold")
    ax1.text(TP + FP / 2, 1, f"FP={FP}", ha="center", va="center", fontsize=7, color="white")

    # Panel B
    x = np.arange(3)
    width = 0.35
    labels = ["Precision", "Recall", "F1"]
    vals_relax = [PREC, REC, F1]
    vals_strict = [PREC_S, REC_S, F1_S]
    bars1 = ax2.bar(x - width / 2, vals_relax, width, color=[COL_P, COL_R, COL_F1], alpha=0.9, label="Relaxed (>=1 shared term)")
    bars2 = ax2.bar(x + width / 2, vals_strict, width, color=[COL_P, COL_R, COL_F1], alpha=0.4, label="Strict (>=2 shared terms)")
    for bar in bars1:
        ax2.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.01, f"{bar.get_height():.2f}", ha="center", va="bottom", fontsize=8, fontweight="bold")
    for bar in bars2:
        ax2.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.01, f"{bar.get_height():.2f}", ha="center", va="bottom", fontsize=8, color=GREY)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=9)
    ax2.set_ylabel("Score", fontsize=8)
    ax2.set_ylim(0, 0.85)
    ax2.set_title("(B)  Overall network consistency metrics", fontsize=10, fontweight="bold")
    ax2.legend(fontsize=7, framealpha=0.7)
    ax2.axhline(0.5, color=GREY, lw=0.8, ls="--", alpha=0.5)
    ax2.spines[["top", "right"]].set_visible(False)

    # Panel C
    y = np.arange(len(genes))
    ax3.barh(y, f1_vals, color=COL_F1, alpha=0.85, label="F1", height=0.55)
    ax3.plot(pr_vals, y, "o", color=COL_P, markersize=5, label="Precision", zorder=3)
    ax3.plot(re_vals, y, "s", color=COL_R, markersize=5, label="Recall", zorder=3)
    ax3.set_yticks(y)
    ax3.set_yticklabels(genes, fontsize=8)
    ax3.set_xlabel("Score", fontsize=8)
    ax3.set_xlim(0, 1.05)
    ax3.set_title("(C)  Per-gene F1 (top 10 hub genes)", fontsize=10, fontweight="bold")
    ax3.legend(loc="lower right", fontsize=7, framealpha=0.7)
    ax3.axvline(0.5, color=GREY, lw=0.8, ls="--", alpha=0.5)
    ax3.invert_yaxis()
    ax3.spines[["top", "right"]].set_visible(False)
    for i, f in enumerate(f1_vals):
        ax3.text(f + 0.01, i, f"{f:.3f}", va="center", fontsize=7, color=COL_F1)

    # Panel D
    draw_panel_d(ax4, graph, top5, log2fc, isolated)

    fig.suptitle(
        "Fig. S1  GCN network vs GO co-annotation network - hESC k1 subnetwork",
        fontsize=12, fontweight="bold", y=0.98,
    )

    out_path = OUT / "FigS1_network_consistency.png"
    plt.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    out_eps = OUT / "FigS1_network_consistency.eps"
    plt.savefig(out_eps, format="eps", bbox_inches="tight", facecolor="white")
    plt.close()
    print(f"Saved: {out_path}")
    print(f"Saved: {out_eps}")


if __name__ == "__main__":
    main()
