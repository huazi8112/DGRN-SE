"""Merge 34 k1 genes into one summary table and rank sensitive genes."""
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io

BASE = Path(__file__).resolve().parent
MAT_FILE = (
    BASE.parent
    / "500_ChIP-seq_hESC"
    / "3.Build a gene network"
    / "results"
    / "prewavelet-k1-hESC.mat"
)
GOI_FILE = BASE / "hESC_k1_goi.csv"
FEA_FILE = BASE / "GO_BP_hESC_k1_basic.csv"
OUTPUT = BASE / "hESC_k1_gene_summary.csv"
SENSITIVE_OUTPUT = BASE / "hESC_k1_sensitive_genes.csv"


def extract_genes(name_array) -> list[str]:
    genes = []
    for n in name_array.flatten():
        match = re.search(r"'([^']+)'", str(n))
        genes.append(match.group(1) if match else str(n))
    return genes


def count_go_terms(fea_df: pd.DataFrame) -> dict[str, int]:
    counts: dict[str, int] = {}
    for genes in fea_df["GeneID"]:
        for gene in str(genes).split("/"):
            counts[gene] = counts.get(gene, 0) + 1
    return counts


def main() -> None:
    mat = scipy.io.loadmat(MAT_FILE)
    genes = extract_genes(mat["name"])
    expr = mat["Rec_time"]
    adj = mat["maprho"]

    goi = pd.read_csv(GOI_FILE)
    fea = pd.read_csv(FEA_FILE)
    go_counts = count_go_terms(fea)

    rows = []
    for i, gene in enumerate(genes):
        log2fc = float(goi.loc[goi["gene_name"] == gene, "log2FC"].iloc[0])
        degree = int(adj[i].sum())
        expr_std = float(expr[i].std())
        expr_range = float(expr[i].max() - expr[i].min())
        go_term_count = go_counts.get(gene, 0)

        rows.append(
            {
                "gene_name": gene,
                "log2FC": round(log2fc, 4),
                "abs_log2FC": round(abs(log2fc), 4),
                "direction": "up" if log2fc > 0 else "down",
                "network_degree": degree,
                "expr_std": round(expr_std, 4),
                "expr_range": round(expr_range, 4),
                "GO_term_count": go_term_count,
            }
        )

    df = pd.DataFrame(rows)

    # Normalize key metrics to 0-1 for composite sensitivity score
    for col in ["abs_log2FC", "network_degree", "expr_std", "GO_term_count"]:
        vmin, vmax = df[col].min(), df[col].max()
        if vmax > vmin:
            df[f"{col}_norm"] = (df[col] - vmin) / (vmax - vmin)
        else:
            df[f"{col}_norm"] = 0.0

    df["sensitivity_score"] = (
        0.35 * df["abs_log2FC_norm"]
        + 0.25 * df["network_degree_norm"]
        + 0.20 * df["expr_std_norm"]
        + 0.20 * df["GO_term_count_norm"]
    ).round(4)

    df = df.sort_values("sensitivity_score", ascending=False).reset_index(drop=True)
    df["sensitivity_rank"] = df.index + 1

    df.to_csv(OUTPUT, index=False)

    # Top sensitive genes: score >= median + 0.15, or top 10
    threshold = max(df["sensitivity_score"].median() + 0.15, df["sensitivity_score"].quantile(0.7))
    sensitive = df[df["sensitivity_score"] >= threshold].copy()
    if len(sensitive) < 8:
        sensitive = df.head(10).copy()
    sensitive.to_csv(SENSITIVE_OUTPUT, index=False)

    print(f"Summary table: {OUTPUT} ({len(df)} genes)")
    print(f"Sensitive genes: {SENSITIVE_OUTPUT} ({len(sensitive)} genes)")
    print("\nTop 10 sensitive genes:")
    print(
        sensitive[
            [
                "sensitivity_rank",
                "gene_name",
                "sensitivity_score",
                "log2FC",
                "network_degree",
                "GO_term_count",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
