"""Convert Enrichr GO Biological Process table to GeneFEAST basic FEA CSV."""
import argparse
import re

import pandas as pd

from cluster_config import get_cluster

P_ADJ_THRESH = 0.05


def main() -> None:
    parser = argparse.ArgumentParser(description="Convert Enrichr GO table to GeneFEAST FEA CSV.")
    parser.add_argument("--cluster", choices=["k1", "k2"], default="k1")
    args = parser.parse_args()
    cfg = get_cluster(args.cluster)

    df = pd.read_csv(cfg["enrichr_go"], sep="\t")
    df = df[df["Adjusted P-value"] < P_ADJ_THRESH].copy()

    rows = []
    for _, row in df.iterrows():
        term = str(row["Term"])
        match = re.search(r"\(GO:(\d+)\)", term)
        go_id = f"GO:{match.group(1)}" if match else term
        desc = re.sub(r"\s*\(GO:\d+\)\s*$", "", term).strip()
        genes = str(row["Genes"]).replace(";", "/")
        if genes and genes != "nan":
            rows.append(
                {
                    "Type": "GO",
                    "ID": go_id,
                    "Description": desc,
                    "GeneID": genes,
                }
            )

    fea = pd.DataFrame(rows)
    fea.to_csv(cfg["fea"], index=False)
    print(f"[{cfg['label']}] Saved {len(fea)} GO terms to {cfg['fea']}")


if __name__ == "__main__":
    main()
