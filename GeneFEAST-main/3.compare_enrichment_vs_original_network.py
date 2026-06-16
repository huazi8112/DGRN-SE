"""Compare GO-enrichment implied network vs original GCN network (maprho)."""
import argparse
import re
from itertools import combinations

import numpy as np
import pandas as pd
import scipy.io

from cluster_config import get_cluster


def extract_genes(name_array) -> list[str]:
    genes = []
    for n in name_array.flatten():
        match = re.search(r"'([^']+)'", str(n))
        genes.append(match.group(1) if match else str(n))
    return genes


def build_go_coannotation_edges(fea_df: pd.DataFrame) -> set[tuple[str, str]]:
    """Connect gene pairs that share at least one significant GO term."""
    edges: set[tuple[str, str]] = set()
    for genes in fea_df["GeneID"]:
        gene_list = [g for g in str(genes).split("/") if g]
        for a, b in combinations(sorted(gene_list), 2):
            edges.add((a, b))
    return edges


def build_adjacency_edges(genes: list[str], adj: np.ndarray) -> set[tuple[str, str]]:
    edges: set[tuple[str, str]] = set()
    for i in range(len(genes)):
        for j in range(i + 1, len(genes)):
            if adj[i, j] == 1 or adj[j, i] == 1:
                edges.add((genes[i], genes[j]) if genes[i] < genes[j] else (genes[j], genes[i]))
    return edges


def edge_metrics(pred: set[tuple[str, str]], truth: set[tuple[str, str]]) -> dict:
    tp = len(pred & truth)
    fp = len(pred - truth)
    fn = len(truth - pred)
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    jaccard = tp / len(pred | truth) if (pred | truth) else 0.0
    return {
        "TP": tp,
        "FP": fp,
        "FN": fn,
        "predicted_edges": len(pred),
        "true_edges": len(truth),
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "jaccard": jaccard,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare GO co-annotation network vs GCN maprho network."
    )
    parser.add_argument("--cluster", choices=["k1", "k2"], default="k1")
    args = parser.parse_args()
    cfg = get_cluster(args.cluster)

    mat = scipy.io.loadmat(cfg["mat"])
    genes = extract_genes(mat["name"])
    adj = mat["maprho"]

    fea = pd.read_csv(cfg["fea"])
    go_edges = build_go_coannotation_edges(fea)
    gcn_edges = build_adjacency_edges(genes, adj)

    overall = edge_metrics(go_edges, gcn_edges)

    gene_rows = []
    for g in genes:
        pred_n = {e for e in go_edges if g in e}
        truth_n = {e for e in gcn_edges if g in e}
        m = edge_metrics(pred_n, truth_n)
        gene_rows.append(
            {
                "gene_name": g,
                "true_degree": len(truth_n),
                "go_predicted_degree": len(pred_n),
                "TP": m["TP"],
                "FP": m["FP"],
                "FN": m["FN"],
                "precision": round(m["precision"], 4),
                "recall": round(m["recall"], 4),
                "f1": round(m["f1"], 4),
            }
        )
    gene_df = pd.DataFrame(gene_rows).sort_values("f1", ascending=False)
    gene_df.to_csv(cfg["precision_report"], index=False)

    term_to_genes: dict[str, set[str]] = {}
    for _, row in fea.iterrows():
        term_to_genes[row["ID"]] = set(str(row["GeneID"]).split("/"))
    strict_edges: set[tuple[str, str]] = set()
    for a, b in combinations(genes, 2):
        shared = sum(1 for gs in term_to_genes.values() if a in gs and b in gs)
        if shared >= 2:
            pair = (a, b) if a < b else (b, a)
            strict_edges.add(pair)
    strict_metrics = edge_metrics(strict_edges, gcn_edges)

    mat_name = cfg["mat"].name
    lines = [
        f"{cfg['label']} network precision: GO co-annotation network vs GCN maprho network",
        "=" * 72,
        "",
        "Definitions",
        f"- Original network: {mat_name} -> maprho ({len(genes)}x{len(genes)} GCN adjacency)",
        "- GO enrichment network: undirected edge if two genes share >=1 significant GO term",
        "- Strict GO network: edge if two genes share >=2 significant GO terms",
        "- Precision = TP / (TP + FP): fraction of GO-predicted edges that exist in GCN",
        "- Recall    = TP / (TP + FN): fraction of GCN edges recovered by GO network",
        "",
        "Overall comparison (GO >=1 shared term)",
        f"  GCN edges (ground truth):     {overall['true_edges']}",
        f"  GO-implied edges (predicted): {overall['predicted_edges']}",
        f"  TP / FP / FN:                 {overall['TP']} / {overall['FP']} / {overall['FN']}",
        f"  Precision:                    {overall['precision']:.4f} ({overall['precision']*100:.2f}%)",
        f"  Recall:                       {overall['recall']:.4f} ({overall['recall']*100:.2f}%)",
        f"  F1:                           {overall['f1']:.4f}",
        f"  Jaccard:                      {overall['jaccard']:.4f}",
        "",
        "Strict comparison (GO >=2 shared terms)",
        f"  GO-implied edges (predicted): {strict_metrics['predicted_edges']}",
        f"  TP / FP / FN:                 {strict_metrics['TP']} / {strict_metrics['FP']} / {strict_metrics['FN']}",
        f"  Precision:                    {strict_metrics['precision']:.4f} ({strict_metrics['precision']*100:.2f}%)",
        f"  Recall:                       {strict_metrics['recall']:.4f} ({strict_metrics['recall']*100:.2f}%)",
        f"  F1:                           {strict_metrics['f1']:.4f}",
        "",
        "Top genes by edge-level F1 (GO>=1 vs GCN)",
    ]
    for _, r in gene_df.head(10).iterrows():
        lines.append(
            f"  {r['gene_name']:12s}  F1={r['f1']:.3f}  "
            f"Prec={r['precision']:.3f}  Rec={r['recall']:.3f}  "
            f"GCN_deg={int(r['true_degree'])}  GO_deg={int(r['go_predicted_degree'])}"
        )

    cfg["precision_summary"].write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"\nPer-gene report: {cfg['precision_report']}")


if __name__ == "__main__":
    main()
