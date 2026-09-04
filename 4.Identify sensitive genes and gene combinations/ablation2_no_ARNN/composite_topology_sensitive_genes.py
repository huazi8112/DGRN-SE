# Ablation 2 (v2): remove the ARNN-LNE entropy/perturbation pipeline
# (c_index0.m -> raodong_point.m -> final_test.m, i.e. steps 4.1-4.3) and
# screen sensitive genes directly from the GAE-reconstructed network stored
# in `prewavelet-kX-hESC.mat` (maprho), using graph-topology centrality
# measures instead of degree centrality alone.
#
# Six metrics are computed and reported for every gene:
#
#   - degree centrality       : direct connections (local hub-ness)
#   - betweenness centrality  : how often the gene sits on shortest paths
#                                between other genes ("bridge" / mediator)
#   - eigenvector centrality  : importance weighted by neighbours' importance
#                                (falls back to PageRank if it fails to
#                                converge, which can happen on disconnected
#                                or highly regular graphs)
#   - closeness centrality    : average shortest-path distance to all
#                                other genes (how fast perturbations spread)
#   - clustering coefficient  : how interconnected the gene's neighbours are
#                                (low value + high degree -> bridging hub)
#   - core number (k-core)    : how deep into the network's dense core the
#                                gene sits
#
# All six are rescaled to [0, 1] and written to the ranking CSV (see
# add_composite_score for how -- each metric's own theoretical ceiling is
# used, not the observed sample max, so a gene must approach a genuine
# structural extreme to score near 1.0, rather than merely being the
# highest of the ~30 genes in this cluster). Only the subset listed in
# WEIGHTS enters composite_score -- see the collinearity note next to
# WEIGHTS for why scoring on all six double-counts the same underlying
# structure. Genes are ranked by composite_score; no ARNN, no perturbation
# simulation, no entropy calculation is used anywhere.
#
# Input:  "3.Build a gene network/prewavelet-kX-hESC.mat"
#         (Rec_time = expression, maprho = GAE-reconstructed adjacency,
#          name = gene names) -- the normal (non-ablated) GAE output.
# Output (per cluster X):
#   hESC_kX_topology_ranking.csv          (all genes, full ranking + all metrics)
#   hESC_kX_sensitive_genes_composite.csv (top sensitive genes by composite_score)

import argparse
import re
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
import scipy.io

BASE = Path(__file__).resolve().parent
MAT_DIR = BASE.parent.parent / "3.Build a gene network"

TOP_N = 10  # Same count as the ARNN-pipeline-derived hESC_k1_sensitive_genes.csv, for comparability

# Every metric is computed, normalised and reported, regardless of whether it
# is used for scoring, so that the ranking CSV stays auditable.
METRICS = (
    "degree_centrality",
    "betweenness_centrality",
    "eigenvector_centrality",
    "closeness_centrality",
    "clustering_coefficient",
    "core_number",
)

# Scoring scheme: two metrics, equal weights.
#
# Rationale -- the six metrics are not six independent pieces of evidence.
# Spearman correlations on the hESC k1 network collapse them onto two axes:
#
#   reach axis   : degree ~ closeness (rho 0.99), degree ~ eigenvector (0.98),
#                  eigenvector ~ closeness (0.97), and all three ~ core
#                  number (0.90) -- four near-interchangeable measures of
#                  "how many / how well-connected neighbours a gene has"
#   bridge axis  : betweenness ~ clustering coefficient (rho -0.93) -- the
#                  same property with opposite sign
#
# Scoring on all six therefore counts the reach axis four times and lets
# betweenness and clustering partially cancel each other. Keeping one
# representative per axis removes that redundancy and leaves nothing to
# tune: core number for reach, betweenness for bridging, 0.50 each.
#
# Interpretation: a sensitive gene must sit inside the dense k-core AND
# lie on many shortest paths, i.e. perturbations are forced to propagate
# through it. The clustering coefficient is deliberately absent from the
# score -- densely interconnected neighbours mean redundant local paths,
# which buffer a perturbation rather than transmit it, so high clustering
# is not evidence of sensitivity.
#
# Previous six-metric scheme, kept for reference:
#   degree 0.05, betweenness 0.30, eigenvector 0.05,
#   closeness 0.05, clustering 0.40, core number 0.15
WEIGHTS = {
    "betweenness_centrality": 0.50,
    "core_number": 0.50,
}


def extract_genes(name_array) -> list[str]:
    genes = []
    for n in name_array.flatten():
        match = re.search(r"'([^']+)'", str(n))
        genes.append(match.group(1) if match else str(n))
    return genes


def compute_metrics(adj: np.ndarray, genes: list[str]) -> pd.DataFrame:
    G = nx.from_numpy_array(adj)
    G = nx.relabel_nodes(G, {i: gene for i, gene in enumerate(genes)})

    degree_c = nx.degree_centrality(G)
    betweenness_c = nx.betweenness_centrality(G)
    closeness_c = nx.closeness_centrality(G)
    clustering_c = nx.clustering(G)
    core_c = nx.core_number(G)

    try:
        eigen_c = nx.eigenvector_centrality(G, max_iter=1000)
    except nx.PowerIterationFailedConvergence:
        print("Eigenvector centrality failed to converge; falling back to PageRank.")
        eigen_c = nx.pagerank(G)

    df = pd.DataFrame(
        {
            "gene_name": genes,
            "network_degree": [int(adj[i].sum()) for i in range(len(genes))],
            "degree_centrality": [degree_c[g] for g in genes],
            "betweenness_centrality": [betweenness_c[g] for g in genes],
            "eigenvector_centrality": [eigen_c[g] for g in genes],
            "closeness_centrality": [closeness_c[g] for g in genes],
            "clustering_coefficient": [clustering_c[g] for g in genes],
            "core_number": [core_c[g] for g in genes],
        }
    )
    return df


def add_composite_score(df: pd.DataFrame) -> pd.DataFrame:
    # Normalise against each metric's own theoretical ceiling, not the
    # observed sample max/min.
    #
    # degree_centrality, betweenness_centrality (normalized=True, the nx
    # default) and closeness_centrality are already defined by networkx to
    # lie in [0, 1] (1 = a perfect star centre). clustering_coefficient is
    # in [0, 1] by definition. eigenvector_centrality is a unit-norm vector,
    # so every component is already <= 1. None of these five need rescaling.
    #
    # core_number is the one metric with no built-in [0, 1] scale (it is a
    # raw integer), so it is divided by its theoretical ceiling n-1 (the
    # coreness of a complete graph).
    #
    # Rescaling every metric to the OBSERVED sample max/min (as before)
    # forces the top-ranked gene on any given metric to read exactly 1.0,
    # which overstates how extreme it really is -- a gene merely has to be
    # the highest of 34 to get "1.0", not to reach the metric's true
    # ceiling. Using the theoretical ceiling instead means composite_score
    # only approaches 1.0 if a gene is genuinely close to a perfect
    # star/clique member, which essentially never happens on real networks.
    n = len(df)
    for col in METRICS:
        if col == "core_number":
            df[f"{col}_norm"] = df[col] / (n - 1)
        else:
            df[f"{col}_norm"] = df[col]

    df["composite_score"] = sum(
        WEIGHTS[col] * df[f"{col}_norm"] for col in WEIGHTS
    ).round(4)
    return df


def process_cluster(k: int) -> None:
    mat_file = MAT_DIR / f"prewavelet-k{k}-hESC.mat"
    if not mat_file.exists():
        print(f"[k{k}] skipped: {mat_file} not found")
        return

    mat = scipy.io.loadmat(mat_file)
    genes = extract_genes(mat["name"])
    adj = mat["maprho"]

    df = compute_metrics(adj, genes)
    df = add_composite_score(df)

    df = df.sort_values("composite_score", ascending=False).reset_index(drop=True)
    df["composite_rank"] = df.index + 1

    ranking_out = BASE / f"hESC_k{k}_topology_ranking.csv"
    df.to_csv(ranking_out, index=False)

    sensitive = df.head(TOP_N).copy()
    sensitive_out = BASE / f"hESC_k{k}_sensitive_genes_composite.csv"
    sensitive.to_csv(sensitive_out, index=False)

    print(f"\n[k{k}] Full topology ranking: {ranking_out} ({len(df)} genes)")
    print(f"[k{k}] Top-{TOP_N} sensitive genes (composite topology score): {sensitive_out}")
    print(
        sensitive[
            [
                "composite_rank",
                "gene_name",
                "composite_score",
                "network_degree",
                "betweenness_centrality",
                "eigenvector_centrality",
                "closeness_centrality",
                "clustering_coefficient",
                "core_number",
            ]
        ].to_string(index=False)
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--clusters", type=int, nargs="+", default=[1])
    args = parser.parse_args()

    for k in args.clusters:
        process_cluster(k)


if __name__ == "__main__":
    main()
