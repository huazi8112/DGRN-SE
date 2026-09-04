"""Re-evaluate PPCOR and PIDC on hESC K5 using the K5 random seeds.

Background
----------
In k5-hESC-925 the GCN and DEEPSEM runs used the K5 seed set while PPCOR and
PIDC were evaluated on splits generated from the K1 seed set, so the four
methods could not be compared with paired statistics. All split files in
k5-hESC-925/datasets carry the K5 gene set (92 genes, matching
prewavelet-k5-hESC.mat) regardless of the "k1"/"k5" tag in their file name,
and every file already stores the per-fold test pairs and labels. PPCOR and
PIDC produce one weight matrix for the whole dataset, so re-evaluating them on
the K5 seeds only requires re-reading their scores at the saved test pairs -
no retraining is involved.

This script ports calculate_performance_metrics / calculate_pr_curve from
evaluate_grn_performance.m to Python and verifies the port by reproducing the
existing MATLAB CSV numbers before writing the new K5-seed results.
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import scipy.io as sio
from sklearn.metrics import roc_auc_score

try:
    import h5py
except ImportError:  # pragma: no cover
    h5py = None

BASE = os.path.dirname(os.path.abspath(__file__))
K5_DIR = os.path.join(BASE, "k5-hESC-925")
DATASETS = os.path.join(K5_DIR, "datasets")
RESULTS = os.path.join(K5_DIR, "results")

K5_SEEDS = [1177968425, 1440773101, 1606329747, 1718278316, 1895777231,
            205806490, 208588912, 2143429926, 554090586, 603743146]
K1_SEEDS = [111911480, 160893627, 218216293, 514370836, 593700270,
            689591766, 1194035488, 1282768393, 1339453477, 2130945402]


def load_mat(path: str) -> dict:
    """Load a .mat file saved as either v7 or v7.3."""
    try:
        return sio.loadmat(path)
    except NotImplementedError:
        out = {}
        with h5py.File(path, "r") as handle:
            for key in handle:
                if key == "#refs#":
                    continue
                out[key] = _read_h5(handle, handle[key])
        return out


def _read_h5(root, node):
    array = np.array(node)
    if array.dtype == object or (hasattr(node, "dtype") and node.dtype.kind == "O"):
        return [_read_h5(root, root[ref]) for ref in array.ravel()]
    return array


def load_test_split(seed: int) -> tuple[list[np.ndarray], np.ndarray]:
    """Return per-fold test pairs (0-based) and the concatenated label vector."""
    path = os.path.join(DATASETS, f"test_data-k1-hESC-seed-{seed}.mat")
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    data = load_mat(path)
    folds = [np.asarray(f, dtype=float) for f in data["all_test_pairs"]]
    # MATLAB writes arrays transposed into HDF5; make every fold (n_pairs, 2).
    folds = [f.T if f.shape[0] == 2 else f for f in folds]
    folds = [f.astype(int) - 1 for f in folds]
    labels = np.asarray(data["all_test_labels"], dtype=float).ravel()
    return folds, labels


def pr_curve(scores: np.ndarray, labels: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Port of calculate_pr_curve from evaluate_grn_performance.m."""
    order = np.argsort(-scores, kind="stable")
    sorted_labels = labels[order]
    n_positives = float(np.sum(labels))
    n_total = len(labels)

    precision = np.zeros(n_total + 2)
    recall = np.zeros(n_total + 2)
    precision[0] = 1.0
    recall[0] = 0.0

    tp = fp = 0
    for i in range(n_total):
        if sorted_labels[i] == 1:
            tp += 1
        else:
            fp += 1
        precision[i + 1] = tp / (tp + fp)
        recall[i + 1] = tp / n_positives if n_positives > 0 else 0.0

    precision[-1] = n_positives / max(1, n_total)
    recall[-1] = 1.0

    # MATLAB unique() returns sorted values and first-occurrence indices.
    _, first_idx = np.unique(recall, return_index=True)
    first_idx = np.sort(first_idx)
    recall_u = recall[first_idx]
    precision_u = precision[first_idx]
    order_u = np.argsort(recall_u, kind="stable")
    recall_u = recall_u[order_u]
    precision_u = precision_u[order_u]

    if recall_u[0] > 0:
        recall_u = np.concatenate([[0.0], recall_u])
        precision_u = np.concatenate([[1.0], precision_u])
    return precision_u, recall_u


def performance_metrics(scores: np.ndarray, labels: np.ndarray) -> dict:
    """Port of calculate_performance_metrics (bootstrap CI omitted)."""
    binary = (labels == 1).astype(float)
    prior = float(np.mean(binary))

    auroc = float(roc_auc_score(binary, scores))
    precision, recall = pr_curve(scores, binary)
    auprc = float(np.trapezoid(precision, recall))
    epr = float(precision[int(np.argmin(np.abs(recall - 0.1)))])
    aupr_ratio = auprc / prior if prior > 0 else np.nan
    return {"AUROC": auroc, "AUPRC": auprc, "EPR": epr, "AUPR_ratio": aupr_ratio}


def load_ppcor_matrix() -> np.ndarray:
    path = os.path.join(K5_DIR, "methods", "PPCOR", "ppcor-adjacency_matrix-hESC-k5.xlsx")
    frame = pd.read_excel(path, header=None)
    matrix = frame.to_numpy()
    if matrix.dtype == object:
        frame = pd.read_excel(path, header=0, index_col=0)
        matrix = frame.to_numpy()
    return np.asarray(matrix, dtype=float)


def load_pidc_matrix() -> np.ndarray:
    data = load_mat(os.path.join(K5_DIR, "methods", "PIDC", "weight_matrix-k5-hESC.mat"))
    key = "weight_matrix" if "weight_matrix" in data else [k for k in data if not k.startswith("__")][0]
    return np.asarray(data[key], dtype=float)


def score_runs(matrix: np.ndarray, seeds: list[int]) -> pd.DataFrame:
    rows = []
    for run, seed in enumerate(seeds, start=1):
        folds, labels = load_test_split(seed)
        scores = []
        for pairs in folds:
            for a, b in pairs:
                if 0 <= a < matrix.shape[0] and 0 <= b < matrix.shape[1]:
                    scores.append(matrix[a, b])
                else:
                    scores.append(0.0)
        scores = np.asarray(scores, dtype=float)
        if len(scores) != len(labels):
            raise ValueError(f"seed {seed}: {len(scores)} scores vs {len(labels)} labels")
        metrics = performance_metrics(scores, labels)
        rows.append({"run": run, "seed": seed, **metrics})
    return pd.DataFrame(rows)


def verify(matrix: np.ndarray, method: str) -> bool:
    """Reproduce the existing MATLAB CSV (K1 seeds) to validate the port."""
    reference = pd.read_csv(os.path.join(RESULTS, f"hESC_k1_{method}_fixed_runs.csv"))
    computed = score_runs(matrix, reference["seed"].tolist())
    merged = reference.merge(computed, on="seed", suffixes=("_matlab", "_python"))
    ok = True
    print(f"\n[verify] {method.upper()} against MATLAB output (K1 seeds)")
    for metric in ["AUROC", "AUPRC", "EPR", "AUPR_ratio"]:
        delta = np.abs(merged[f"{metric}_matlab"] - merged[f"{metric}_python"]).max()
        status = "OK" if delta < 1e-6 else "MISMATCH"
        if delta >= 1e-6:
            ok = False
        print(f"   {metric:<11} max|diff| = {delta:.3e}  {status}")
    return ok


def main():
    matrices = {"ppcor": load_ppcor_matrix(), "pidc": load_pidc_matrix()}
    for method, matrix in matrices.items():
        print(f"{method.upper()} matrix shape: {matrix.shape}")

    all_ok = all(verify(matrix, method) for method, matrix in matrices.items())
    if not all_ok:
        print("\nPort does not reproduce the MATLAB numbers; not writing new results.")
        return

    print("\nPort reproduces MATLAB exactly. Writing K5-seed results.")
    for method, matrix in matrices.items():
        frame = score_runs(matrix, K5_SEEDS)
        out = os.path.join(RESULTS, f"hESC_k5_{method}_fixed_runs.csv")
        frame.to_csv(out, index=False)
        means = frame[["AUROC", "AUPRC", "EPR", "AUPR_ratio"]].mean()
        print(f"   {method.upper():<8} -> {os.path.relpath(out, BASE)}   "
              f"AUROC={means['AUROC']:.4f} AUPRC={means['AUPRC']:.4f} "
              f"EPR={means['EPR']:.4f} AUPR-ratio={means['AUPR_ratio']:.4f}")


if __name__ == "__main__":
    main()
