"""Shared file paths for hESC k1/k2 GeneFEAST pipelines."""
from pathlib import Path

BASE = Path(__file__).resolve().parent
RESULTS = (
    BASE.parent
    / "500_ChIP-seq_hESC"
    / "3.Build a gene network"
    / "results"
)

CLUSTERS = {
    "k1": {
        "label": "hESC k1",
        "mat": RESULTS / "prewavelet-k1-hESC.mat",
        "enrichr_go": BASE / "GO_Biological_Process_2026_table.txt",
        "fea": BASE / "GO_BP_hESC_k1_basic.csv",
        "goi": BASE / "hESC_k1_goi.csv",
        "gene_summary": BASE / "hESC_k1_gene_summary.csv",
        "sensitive": BASE / "hESC_k1_sensitive_genes.csv",
        "precision_report": BASE / "hESC_k1_network_precision_report.csv",
        "precision_summary": BASE / "hESC_k1_network_precision_summary.txt",
    },
    "k2": {
        "label": "hESC k2",
        "mat": RESULTS / "prewavelet-k2-hESC.mat",
        "enrichr_go": BASE / "GO_Biological_Process_2026_table -k2.txt",
        "fea": BASE / "GO_BP_hESC_k2_basic.csv",
        "goi": BASE / "hESC_k2_goi.csv",
        "gene_summary": BASE / "hESC_k2_gene_summary.csv",
        "sensitive": BASE / "hESC_k2_sensitive_genes.csv",
        "precision_report": BASE / "hESC_k2_network_precision_report.csv",
        "precision_summary": BASE / "hESC_k2_network_precision_summary.txt",
    },
}


def get_cluster(name: str) -> dict:
    key = name.lower()
    if key not in CLUSTERS:
        raise ValueError(f"Unknown cluster {name!r}; choose from {list(CLUSTERS)}")
    return CLUSTERS[key]
