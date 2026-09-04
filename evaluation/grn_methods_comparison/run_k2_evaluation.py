#!/usr/bin/env python3
"""Run k2 GRN evaluation (Python port of evaluate_grn_performance.m)."""

from __future__ import annotations

import glob
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
import h5py
from sklearn.metrics import auc, roc_curve

ROOT = Path(__file__).resolve().parent
DATASETS = ROOT / "datasets"
METHODS = ROOT / "methods"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

VIRTUAL_SEEDS = [
    111911480, 160893627, 218216293, 514370836, 593700270,
    689591766, 1194035488, 1282768393, 1339453477, 2130945402,
]


def load_gene_names() -> list[str]:
    mat = sio.loadmat(DATASETS / "prewavelet-k2-hESC.mat")
    names = mat["name"].flatten()
    return [str(x[0]).strip() if hasattr(x, "str") or isinstance(x, np.ndarray) else str(x).strip() for x in names]


def calculate_pr_curve(scores: np.ndarray, labels: np.ndarray):
    order = np.argsort(-scores)
    sorted_labels = labels[order]
    n_pos = labels.sum()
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
        precision[i + 1] = tp / (tp + fp) if (tp + fp) else 0.0
        recall[i + 1] = tp / n_pos if n_pos else 0.0

    precision[-1] = n_pos / max(1, n_total)
    recall[-1] = 1.0

    recall_u, idx = np.unique(recall, return_index=True)
    precision_u = precision[idx]
    if recall_u[0] > 0:
        recall_u = np.concatenate([[0.0], recall_u])
        precision_u = np.concatenate([[1.0], precision_u])
    if recall_u[-1] < 1:
        recall_u = np.concatenate([recall_u, [1.0]])
        precision_u = np.concatenate([precision_u, [n_pos / max(1, n_total)]])
    return precision_u, recall_u


def calculate_performance_metrics(scores: np.ndarray, labels: np.ndarray):
    binary = (labels == 1).astype(float)
    prior = binary.mean()

    fpr, tpr, _ = roc_curve(binary, scores)
    auroc = auc(fpr, tpr)

    precision, recall = calculate_pr_curve(scores, binary)
    auprc = float(np.trapezoid(precision, recall))

    idx = np.argmin(np.abs(recall - 0.1))
    epr = float(precision[idx])

    aupr_ratio = auprc / prior if prior > 0 else float("nan")
    return auroc, auprc, epr, aupr_ratio


def calculate_grn_performance(fold_matrices: list[np.ndarray], gene_names: list[str], seed: int):
    rng = np.random.default_rng(seed)

    gt = pd.read_csv(DATASETS / "500_ChIP-seq_hESC-network.csv", header=None, names=["g1", "g2"])
    gene_to_idx = {g.lower(): i for i, g in enumerate(gene_names)}
    n_genes = len(gene_names)

    valid_pairs = set()
    for _, row in gt.iterrows():
        g1, g2 = str(row.g1).strip(), str(row.g2).strip()
        i = gene_to_idx.get(g1.lower())
        j = gene_to_idx.get(g2.lower())
        if i is None or j is None or i == j:
            continue
        valid_pairs.add((min(i, j), max(i, j)))
    valid_pairs_idx = np.array(sorted(valid_pairs), dtype=int)
    n_pos = len(valid_pairs_idx)

    ii, jj = np.triu_indices(n_genes, k=1)
    all_pairs = np.column_stack([ii, jj])
    pos_set = {tuple(p) for p in valid_pairs_idx}
    neg_mask = np.array([tuple(p) not in pos_set for p in all_pairs])
    neg_candidates = all_pairs[neg_mask]

    if n_pos == 0:
        raise RuntimeError("No positive edges in ground truth for k2 gene set.")

    if len(neg_candidates) >= n_pos:
        sel = rng.choice(len(neg_candidates), n_pos, replace=False)
    else:
        sel = rng.choice(len(neg_candidates), n_pos, replace=True)
    neg_pairs = neg_candidates[sel]

    pos_order = rng.permutation(n_pos)
    neg_order = rng.permutation(n_pos)
    n_folds = 3
    pos_fold = max(1, n_pos // n_folds)
    neg_fold = max(1, n_pos // n_folds)

    all_scores = []
    all_labels = []

    for fold in range(n_folds):
        ps = fold * pos_fold
        pe = min((fold + 1) * pos_fold, n_pos) if fold < n_folds - 1 else n_pos
        ns = fold * neg_fold
        ne = min((fold + 1) * neg_fold, n_pos) if fold < n_folds - 1 else n_pos

        test_pos = valid_pairs_idx[pos_order[ps:pe]]
        test_neg = neg_pairs[neg_order[ns:ne]]

        maprho = np.abs(np.asarray(fold_matrices[fold], dtype=float))
        scores = []
        labels = []

        for a, b in test_pos:
            scores.append(maprho[a, b] if a < maprho.shape[0] and b < maprho.shape[1] else 0.0)
            labels.append(1)
        for a, b in test_neg:
            scores.append(maprho[a, b] if a < maprho.shape[0] and b < maprho.shape[1] else 0.0)
            labels.append(0)

        all_scores.extend(scores)
        all_labels.extend(labels)

    return calculate_performance_metrics(np.array(all_scores), np.array(all_labels))


def extract_seed(path: str) -> int:
    m = re.search(r"seed-(\d+)", Path(path).name)
    if not m:
        raise ValueError(f"No seed in filename: {path}")
    return int(m.group(1))


def list_seed_files(pattern: str) -> list[tuple[int, str]]:
    files = sorted(glob.glob(pattern))
    files = [f for f in files if "_diag" not in f.replace("\\", "/")]
    out = []
    for f in files:
        out.append((extract_seed(f), f))
    return out


def load_gcn(path: str) -> list[np.ndarray]:
    data = sio.loadmat(path)
    if all(k in data for k in ("fold1", "fold2", "fold3")):
        return [np.abs(data["fold1"]), np.abs(data["fold2"]), np.abs(data["fold3"])]
    scores = data.get("output_avg_scores")
    if scores is not None:
        flat = scores.flatten()
        mats = [np.abs(flat[i]) for i in range(min(3, len(flat)))]
        if len(mats) == 3:
            return mats
    raise KeyError(f"GCN file missing folds: {path}")


def load_mat_v73(path: str, key: str) -> np.ndarray:
    with h5py.File(path, "r") as f:
        ds = f[key]
        return np.array(f[ds[0, 0]] if ds.ndim == 2 else f[ds[0]])


def load_deepsem(path: str) -> list[np.ndarray]:
    try:
        data = sio.loadmat(path)
        cell = data["maprho_cell"].flatten()
    except NotImplementedError:
        with h5py.File(path, "r") as f:
            refs = f["maprho_cell"]
            cell = [np.array(f[refs[0, i]]) for i in range(3)]
    mats = []
    for i in range(3):
        raw = np.asarray(cell[i], dtype=float)
        sym = (raw + raw.T) / 2.0
        np.fill_diagonal(sym, 0.0)
        mats.append(sym)
    return mats


def load_ppcor() -> list[np.ndarray]:
    xlsx = METHODS / "PPCOR" / "ppcor-adjacency_matrix-hESC-k2.xlsx"
    mat = pd.read_excel(xlsx, header=None).values.astype(float)
    return [mat, mat, mat]


def load_pidc() -> list[np.ndarray]:
    mat_path = METHODS / "PIDC" / "weight_matrix-k2-hESC.mat"
    try:
        w = sio.loadmat(mat_path)["weight_matrix"]
    except NotImplementedError:
        with h5py.File(mat_path, "r") as f:
            w = np.array(f["weight_matrix"])
    return [w, w, w]


def run_method(method: str, gene_names: list[str], use_fixed_seeds: bool = True):
    loaders = {
        "GCN": (list_seed_files(str(METHODS / "GCN" / "gcn-confidence_weights-hESC-k2-seed-*.mat")), load_gcn),
        "DEEPSEM": (list_seed_files(str(METHODS / "DEEPSEM" / "deepsem_results_train_labels-k2-hESC-seed-*.mat")), load_deepsem),
    }

    if method in loaders:
        items, loader = loaders[method]
        if not items:
            raise FileNotFoundError(f"No k2 result files for {method}")
    elif method == "PPCOR":
        items = [(s, "") for s in VIRTUAL_SEEDS]
        loader = lambda _: load_ppcor()
    elif method == "PIDC":
        items = [(s, "") for s in VIRTUAL_SEEDS]
        loader = lambda _: load_pidc()
    else:
        raise ValueError(method)

    rng = np.random.default_rng(42)
    rows = []
    for run_idx, (file_seed, path) in enumerate(items, start=1):
        eval_seed = file_seed if use_fixed_seeds else int(rng.integers(1, 2**31 - 1))
        folds = loader(path) if path else loader("")
        auroc, auprc, epr, aupr_ratio = calculate_grn_performance(folds, gene_names, eval_seed)
        rows.append({
            "run": run_idx,
            "seed": eval_seed,
            "AUROC": auroc,
            "AUPRC": auprc,
            "EPR": epr,
            "AUPR_ratio": aupr_ratio,
        })
        print(f"  Run {run_idx}/{len(items)} seed={eval_seed} -> AUROC={auroc:.4f} AUPRC={auprc:.4f} EPR={epr:.4f} AUPR-ratio={aupr_ratio:.4f}")

    df = pd.DataFrame(rows)
    mode = "fixed" if use_fixed_seeds else "random"
    out_prefix = f"hESC_k2_{method.lower()}_{mode}"
    csv_path = RESULTS / f"{out_prefix}_runs.csv"
    df.to_csv(csv_path, index=False)

    summary = df[["AUROC", "AUPRC", "EPR", "AUPR_ratio"]].agg(["mean", "std"])
    print(f"\n=== {method} k2 Summary (n={len(df)}) ===")
    for col in summary.columns:
        print(f"{col:10s}: {summary.loc['mean', col]:.4f} ± {summary.loc['std', col]:.4f}")
    print(f"Saved: {csv_path}\n")
    return df, summary


def main():
    gene_names = load_gene_names()
    print(f"k2 evaluation: {len(gene_names)} genes\n")
    all_summary = {}
    for method in ["GCN", "DEEPSEM", "PPCOR", "PIDC"]:
        print(f"=== {method} Method Evaluation (k2) ===")
        _, summary = run_method(method, gene_names, use_fixed_seeds=True)
        all_summary[method] = summary.loc["mean"]

    print("=== All methods (k2, fixed seeds) ===")
    comp = pd.DataFrame(all_summary).T
    print(comp.to_string(float_format=lambda x: f"{x:.4f}"))
    comp.to_csv(RESULTS / "hESC_k2_all_methods_summary.csv")


if __name__ == "__main__":
    main()
