# Ablation 2 (v2): remove the ARNN-LNE entropy/perturbation pipeline
# (c_index0.m -> raodong_point.m -> final_test.m, i.e. steps 4.1-4.3) and
# screen sensitive genes directly from the GAE-reconstructed network stored
# in `prewavelet-kX-hESC.mat` (maprho), using a WEIGHTED COMBINATION of
# graph-topology centrality measures instead of degree centrality alone:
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
# Each metric is min-max normalised to [0, 1] and combined via WEIGHTS into
# a single composite_score. Genes are ranked by composite_score; no ARNN,
# no perturbation simulation, no entropy calculation is used anywhere.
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

# Weighting scheme -- adjust here to emphasise particular metrics.
#
# NOTE on de-emphasising pure hub genes (e.g. ESRP1 in hESC k1):
# genes like ESRP1 rank at the very top on degree/closeness/eigenvector
# centrality (all direct or indirect measures of "how many/how well-
# connected neighbours it has"), but rank low on clustering_coefficient
# (its neighbours are not densely interconnected -- a "bridging hub"
# rather than a "core clique" member) and only mid-pack on betweenness.
# Down-weighting degree/closeness/eigenvector and up-weighting
# clustering_coefficient/betweenness/core_number will push such
# pure-hub genes down the ranking in favour of genes embedded in denser
# local neighbourhoods. The scheme below reflects that choice; revert to
# equal weights (1/6 each) for a "no opinion" composite score.
WEIGHTS = {
    "degree_centrality": 0.05,
    "betweenness_centrality": 0.30,
    "eigenvector_centrality": 0.05,
    "closeness_centrality": 0.05,
    "clustering_coefficient": 0.40,
    "core_number": 0.15,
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
    for col in WEIGHTS:
        vmin, vmax = df[col].min(), df[col].max()
        if vmax > vmin:
            df[f"{col}_norm"] = (df[col] - vmin) / (vmax - vmin)
        else:
            df[f"{col}_norm"] = 0.0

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
