"""
Multi-threshold validation: ChIP-seq gold standard + GO co-annotation.
Outputs a comparison table and F1 curve figure.
"""
import re
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import scipy.io

BASE = Path(__file__).resolve().parent
REPO = BASE.parent
NET_DIR = REPO / "3.Build a gene network"
OUT_DIR = REPO / "threshold_validation_output"
OUT_DIR.mkdir(exist_ok=True)

THRESHOLDS = [0.4, 0.5, 0.6, 0.7, 0.8]


# ── Helpers ──────────────────────────────────────────────────────────────────

def extract_genes(arr):
    genes = []
    for n in arr.flatten():
        m = re.search(r"'([^']+)'", str(n))
        genes.append(m.group(1) if m else str(n))
    return genes


def build_gcn_edges(genes, adj):
    edges = set()
    for i in range(len(genes)):
        for j in range(i + 1, len(genes)):
            if adj[i, j] == 1 or adj[j, i] == 1:
                pair = (genes[i], genes[j]) if genes[i] < genes[j] else (genes[j], genes[i])
                edges.add(pair)
    return edges


def build_go_edges_relaxed(fea_df):
    edges = set()
    for gs in fea_df["GeneID"]:
        gene_list = [g for g in str(gs).split("/") if g]
        for a, b in combinations(sorted(gene_list), 2):
            edges.add((a, b))
    return edges


def build_go_edges_strict(fea_df, genes):
    term_genes = {row["ID"]: set(str(row["GeneID"]).split("/"))
                  for _, row in fea_df.iterrows()}
    strict = set()
    for a, b in combinations(genes, 2):
        shared = sum(1 for gs in term_genes.values() if a in gs and b in gs)
        if shared >= 2:
            strict.add((a, b) if a < b else (b, a))
    return strict


def edge_metrics(pred, truth):
    tp = len(pred & truth)
    fp = len(pred - truth)
    fn = len(truth - pred)
    p  = tp / (tp + fp) if tp + fp else 0.0
    r  = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * p * r / (p + r) if p + r else 0.0
    return {"TP": tp, "FP": fp, "FN": fn,
            "edges": len(pred),
            "Precision": round(p, 4),
            "Recall":    round(r, 4),
            "F1":        round(f1, 4)}


# ── Load reference data ───────────────────────────────────────────────────────

# k1 gene order from goi
goi      = pd.read_csv(BASE / "hESC_k1_goi.csv")
k1_genes = goi["gene_name"].tolist()
k1_set   = set(k1_genes)
n        = len(k1_genes)
max_edges = n * (n - 1) // 2

# ChIP-seq gold standard
chip_df = pd.read_csv(REPO / "1.Data preprocessing" / "500_ChIP-seq_hESC-network.csv")
chip_edges = set()
for _, row in chip_df.iterrows():
    a, b = row["Gene1"], row["Gene2"]
    if a in k1_set and b in k1_set:
        chip_edges.add((a, b) if a < b else (b, a))

# GO co-annotation
fea          = pd.read_csv(BASE / "GO_BP_hESC_k1_basic.csv")
go_relaxed   = build_go_edges_relaxed(fea)
go_strict    = build_go_edges_strict(fea, k1_genes)

print(f"k1 genes: {n}  |  max edges: {max_edges}")
print(f"ChIP-seq edges (k1): {len(chip_edges)}")
print(f"GO relaxed edges:    {len(go_relaxed)}")
print(f"GO strict edges:     {len(go_strict)}")
print()


# ── Load adjacency matrices for each threshold ────────────────────────────────

def load_adj(tau):
    """Return (genes, adj_ndarray) for a given threshold."""
    if tau == 0.6:
        mat   = scipy.io.loadmat(NET_DIR / "prewavelet-k1-hESC.mat")
        genes = extract_genes(mat["name"])
        adj   = mat["maprho"]
    else:
        xlsx  = NET_DIR / f"hESC-averaged_final_adj-k1-{tau}.xlsx"
        adj   = pd.read_excel(xlsx, header=None).to_numpy()
        genes = k1_genes          # goi order matches xlsx
    return genes, adj


# ── Compute metrics for all thresholds ───────────────────────────────────────

rows = []
for tau in THRESHOLDS:
    genes, adj = load_adj(tau)
    gcn = build_gcn_edges(genes, adj)
    density = len(gcn) / max_edges * 100

    chip_m   = edge_metrics(gcn, chip_edges)
    go_rel_m = edge_metrics(go_relaxed, gcn)   # GO as pred, GCN as truth
    go_str_m = edge_metrics(go_strict,  gcn)

    rows.append({
        "Threshold":       tau,
        "GCN_edges":       len(gcn),
        "Density_%":       round(density, 1),
        # ChIP-seq
        "ChIP_Prec":       chip_m["Precision"],
        "ChIP_Rec":        chip_m["Recall"],
        "ChIP_F1":         chip_m["F1"],
        # GO relaxed
        "GO_Rel_Prec":     go_rel_m["Precision"],
        "GO_Rel_Rec":      go_rel_m["Recall"],
        "GO_Rel_F1":       go_rel_m["F1"],
        # GO strict
        "GO_Str_Prec":     go_str_m["Precision"],
        "GO_Str_Rec":      go_str_m["Recall"],
        "GO_Str_F1":       go_str_m["F1"],
    })

df = pd.DataFrame(rows)
df.to_csv(OUT_DIR / "threshold_metrics.csv", index=False)

# Pretty print
print("=" * 78)
print(f"{'tau':>5}  {'edges':>6}  {'density':>8}  "
      f"{'ChIP_P':>7}  {'ChIP_R':>7}  {'ChIP_F1':>8}  "
      f"{'GO_rel_F1':>10}  {'GO_str_F1':>10}")
print("-" * 78)
for r in rows:
    print(f"{r['Threshold']:>5}  {r['GCN_edges']:>6}  {r['Density_%']:>7.1f}%  "
          f"{r['ChIP_Prec']:>7.4f}  {r['ChIP_Rec']:>7.4f}  {r['ChIP_F1']:>8.4f}  "
          f"{r['GO_Rel_F1']:>10.4f}  {r['GO_Str_F1']:>10.4f}")
print("=" * 78)
print(f"Saved table: {OUT_DIR / 'threshold_metrics.csv'}")


# ── Plot ─────────────────────────────────────────────────────────────────────

taus    = [r["Threshold"]  for r in rows]
chip_f1 = [r["ChIP_F1"]   for r in rows]
go_rel  = [r["GO_Rel_F1"] for r in rows]
go_str  = [r["GO_Str_F1"] for r in rows]
edges   = [r["GCN_edges"]  for r in rows]
density = [r["Density_%"]  for r in rows]

fig, axes = plt.subplots(1, 2, figsize=(13, 5))
fig.patch.set_facecolor("white")

# ── Panel A: F1 curves ────────────────────────────────────────────────────────
ax = axes[0]
ax.plot(taus, chip_f1, "o-", color="#d62728", linewidth=2,
        markersize=8, label="ChIP-seq F1 (experimental gold standard)")
ax.plot(taus, go_rel,  "s--", color="#4393c3", linewidth=1.8,
        markersize=7, label="GO co-annotation F1 (relaxed ≥1 term)")
ax.plot(taus, go_str,  "^:", color="#2166ac", linewidth=1.8,
        markersize=7, label="GO co-annotation F1 (strict ≥2 terms)")

# Highlight τ = 0.6
best_tau = 0.6
best_idx = taus.index(best_tau)
ax.axvline(best_tau, color="#888888", linewidth=1.2, linestyle="--", alpha=0.7)
ax.annotate(
    f"τ = {best_tau}\nChIP F1 = {chip_f1[best_idx]:.3f}",
    xy=(best_tau, chip_f1[best_idx]),
    xytext=(best_tau + 0.04, chip_f1[best_idx] + 0.02),
    fontsize=8.5,
    arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
    color="#d62728",
)

ax.set_xlabel("Binarization threshold τ", fontsize=11)
ax.set_ylabel("F1 score", fontsize=11)
ax.set_title("(A)  F1 vs threshold\n(GCN network vs reference networks)",
             fontsize=11, fontweight="bold")
ax.set_xticks(taus)
ax.set_ylim(0, 0.9)
ax.yaxis.set_minor_locator(ticker.MultipleLocator(0.05))
ax.legend(fontsize=8.5, framealpha=0.85)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", alpha=0.3)

# ── Panel B: Edge count / density bar ────────────────────────────────────────
ax2 = axes[1]
colors = ["#d73027" if t == 0.4 else
          "#fee090" if t == 0.5 else
          "#4dac26" if t == 0.6 else
          "#abd9e9" if t == 0.7 else
          "#d73027" for t in taus]
bars = ax2.bar([str(t) for t in taus], edges, color=colors,
               edgecolor="#444444", linewidth=0.8, width=0.55)
ax2.axhline(max_edges, color="#888888", linewidth=1.2, linestyle="--",
            label=f"Max possible ({max_edges})")
ax2.axhline(len(chip_edges), color="#d62728", linewidth=1.2, linestyle=":",
            label=f"ChIP-seq edges ({len(chip_edges)})")
for bar, e, d in zip(bars, edges, density):
    label = f"{e}\n({d:.0f}%)" if e > 0 else "0\n(empty)"
    ax2.text(bar.get_x() + bar.get_width() / 2,
             bar.get_height() + 8, label,
             ha="center", va="bottom", fontsize=8.5,
             color="#8b0000" if d >= 90 or e == 0 else "#222222")

ax2.set_xlabel("Binarization threshold τ", fontsize=11)
ax2.set_ylabel("Number of edges", fontsize=11)
ax2.set_title("(B)  GCN network edge count per threshold\n(red = biologically implausible)",
              fontsize=11, fontweight="bold")
ax2.legend(fontsize=8.5, framealpha=0.85)
ax2.spines[["top", "right"]].set_visible(False)
ax2.set_ylim(0, max_edges * 1.18)

# Patch color legend
from matplotlib.patches import Patch
legend_patches = [
    Patch(color="#d73027", label="Fully connected / Empty (invalid)"),
    Patch(color="#4dac26", label="τ = 0.6 (selected)"),
    Patch(color="#fee090", label="τ = 0.5"),
    Patch(color="#abd9e9", label="τ = 0.7"),
]
ax2.legend(handles=legend_patches, fontsize=8, framealpha=0.85, loc="upper right")

fig.suptitle(
    "Threshold sensitivity analysis — hESC k1 subnetwork (34 genes)\n"
    "GCN adjacency matrix validated against ChIP-seq gold standard and GO co-annotation",
    fontsize=11, fontweight="bold", y=1.01,
)
plt.tight_layout()
out_fig = OUT_DIR / "threshold_F1_curve.png"
plt.savefig(out_fig, dpi=300, bbox_inches="tight", facecolor="white")
out_eps = OUT_DIR / "threshold_F1_curve.eps"
plt.savefig(out_eps, format="eps", bbox_inches="tight", facecolor="white")
plt.close()
print(f"Saved figure: {out_fig}")
print(f"Saved figure: {out_eps}")
