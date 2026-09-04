#!/usr/bin/env python3
"""Build PIDC weight_matrix-k4-hESC.mat (Python port of calculate_pidc_maprho99.m)."""

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

HERE = Path(__file__).resolve().parent
DATASETS = HERE.parents[1] / "datasets"
K = 4
DATASET = "hESC"


def main():
    mat_file = DATASETS / f"prewavelet-k{K}-{DATASET}.mat"
    tsv_file = HERE / f"inferred_network-k{K}-{DATASET}.txt"
    out_file = HERE / f"weight_matrix-k{K}-{DATASET}.mat"

    names = [str(x[0]).strip() for x in sio.loadmat(mat_file)["name"].flatten()]
    gene_to_idx = {g.lower(): i for i, g in enumerate(names)}
    n = len(names)
    w = np.zeros((n, n))

    df = pd.read_csv(tsv_file, sep="\t", header=None, names=["tf", "target", "weight"])
    skipped = 0
    for _, row in df.iterrows():
        a = str(row.tf).strip().lower()
        b = str(row.target).strip().lower()
        if a == b:
            continue
        ia = gene_to_idx.get(a)
        ib = gene_to_idx.get(b)
        if ia is None or ib is None:
            skipped += 1
            continue
        w[ia, ib] = abs(float(row.weight))

    w = (w + w.T) / 2.0
    np.fill_diagonal(w, 0.0)

    gene_names = np.array(names, dtype=object)
    sio.savemat(out_file, {"weight_matrix": w, "gene_names": gene_names}, do_compression=True)
    print(f"Saved {out_file} ({n}x{n}), non-zero={np.count_nonzero(w)}, skipped={skipped}")


if __name__ == "__main__":
    main()
