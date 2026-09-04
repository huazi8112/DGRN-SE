# Ablation 2: remove the ARNN-LNE entropy/perturbation pipeline
# (c_index0.m -> raodong_point.m -> final_test.m, i.e. steps 4.1-4.3) and
# screen sensitive genes directly from the GAE-reconstructed network stored
# in `prewavelet-k1-hESC.mat` (maprho), using node degree centrality as the
# sensitivity criterion.
#
# Input:  "3.Build a gene network/prewavelet-k1-hESC.mat"
#         (Rec_time = expression, maprho = GAE-reconstructed k1 adjacency,
#          name = k1 gene names) -- the normal (non-ablated) GAE output.
# Output: "hESC_k1_degree_ranking.csv"       (all genes, full ranking)
#         "hESC_k1_sensitive_genes_no_ARNN.csv"  (top sensitive genes)

import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io

BASE = Path(__file__).resolve().parent
MAT_FILE = BASE.parent.parent / "3.Build a gene network" / "prewavelet-k1-hESC.mat"
RANKING_OUTPUT = BASE / "hESC_k1_degree_ranking.csv"
SENSITIVE_OUTPUT = BASE / "hESC_k1_sensitive_genes_no_ARNN.csv"

TOP_N = 10  # Same count as the ARNN-pipeline-derived hESC_k1_sensitive_genes.csv, for comparability


def extract_genes(name_array) -> list[str]:
    genes = []
    for n in name_array.flatten():
        match = re.search(r"'([^']+)'", str(n))
        genes.append(match.group(1) if match else str(n))
    return genes


def main() -> None:
    mat = scipy.io.loadmat(MAT_FILE)
    genes = extract_genes(mat["name"])
    adj = mat["maprho"]
    expr = mat["Rec_time"]

    n = adj.shape[0]
    degree = adj.sum(axis=1).astype(int)
    degree_norm = degree / (n - 1)  # fraction of the other k1 genes each gene connects to
    expr_std = expr.std(axis=1)

    df = pd.DataFrame(
        {
            "gene_name": genes,
            "network_degree": degree,
            "degree_centrality": degree_norm.round(4),
            "expr_std": expr_std.round(4),
        }
    )

    df = df.sort_values("network_degree", ascending=False).reset_index(drop=True)
    df["degree_rank"] = df.index + 1
    df.to_csv(RANKING_OUTPUT, index=False)

    sensitive = df.head(TOP_N).copy()
    sensitive.to_csv(SENSITIVE_OUTPUT, index=False)

    print(f"Full degree ranking: {RANKING_OUTPUT} ({len(df)} genes)")
    print(f"Top-{TOP_N} sensitive genes (no ARNN, degree-only): {SENSITIVE_OUTPUT}")
    print()
    print(sensitive.to_string(index=False))


if __name__ == "__main__":
    main()
