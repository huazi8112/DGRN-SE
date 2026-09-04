#!/usr/bin/env python3
"""Generate k-cluster random seeds via evaluate_grn_performance.m logic (run_multiple_runs)."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
from sklearn.metrics import auc, roc_curve

HERE = Path(__file__).resolve().parent
DATASETS = HERE / "datasets"
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)

N_RUNS = 10
SAVE_TO_DATASETS = True


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate random train/test seed splits for a k-cluster.")
    parser.add_argument("--cluster", default="k4", help="Cluster tag in file names, e.g. k3 or k4 (default: k4).")
    parser.add_argument("--dataset", default="hESC", help="Dataset tag, e.g. hESC or mESC (default: hESC).")
    parser.add_argument("--n-runs", type=int, default=N_RUNS, help="Number of random seeds to generate.")
    parser.add_argument(
        "--no-save-datasets",
        action="store_true",
        help="Write train/test mats to results/temp_data instead of datasets/.",
    )
    return parser.parse_args()


def _gene_name(raw) -> str:
    if isinstance(raw, str):
        return raw.strip()
    if isinstance(raw, np.ndarray) and raw.dtype.kind in "US":
        return str(raw.item()).strip()
    if hasattr(raw, "__len__") and not isinstance(raw, (str, bytes)):
        return str(raw[0]).strip()
    return str(raw).strip()


def network_csv_name(dataset: str) -> str:
    if dataset == "GM-318":
        return "500_ChIP-seq_mHSC-GM-network.csv"
    return f"500_ChIP-seq_{dataset}-network.csv"


def load_ground_truth(dataset: str) -> pd.DataFrame:
    path = DATASETS / network_csv_name(dataset)
    df = pd.read_csv(path)
    if {"Gene1", "Gene2"}.issubset(df.columns):
        return df[["Gene1", "Gene2"]].rename(columns={"Gene1": "g1", "Gene2": "g2"})
    return pd.read_csv(path, header=None, names=["g1", "g2"]).iloc[:, :2]


def load_gene_names_and_maprho(cluster: str, dataset: str) -> tuple[list[str], np.ndarray]:
    mat = sio.loadmat(DATASETS / f"prewavelet-{cluster}-{dataset}.mat")
    names = [_gene_name(x) for x in mat["name"].flatten()]
    maprho = np.abs(np.asarray(mat["maprho"], dtype=float))
    return names, maprho


def calculate_pr_curve(scores: np.ndarray, labels: np.ndarray):
    order = np.argsort(-scores)
    sorted_labels = labels[order]
    n_pos = labels.sum()
    n_total = len(labels)

    precision = np.zeros(n_total + 2)
    recall = np.zeros(n_total + 2)
    precision[0] = 1.0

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


def calculate_grn_performance(
    fold_matrices: list[np.ndarray],
    gene_names: list[str],
    seed: int,
    cluster: str,
    dataset: str,
    save_to_datasets: bool,
) -> tuple[float, float, float, float, dict]:
    rng = np.random.default_rng(seed)

    gt = load_ground_truth(dataset)
    gene_to_idx = {g.lower(): i for i, g in enumerate(gene_names)}
    n_genes = len(gene_names)

    valid_pairs = set()
    for _, row in gt.iterrows():
        i = gene_to_idx.get(str(row.g1).strip().lower())
        j = gene_to_idx.get(str(row.g2).strip().lower())
        if i is None or j is None or i == j:
            continue
        valid_pairs.add((min(i, j), max(i, j)))
    valid_pairs_idx = np.array(sorted(valid_pairs), dtype=int)
    n_pos = len(valid_pairs_idx)

    ii, jj = np.triu_indices(n_genes, k=1)
    all_pairs = np.column_stack([ii, jj])
    pos_set = {tuple(p) for p in valid_pairs_idx}
    neg_candidates = all_pairs[[tuple(p) not in pos_set for p in all_pairs]]

    sel = rng.choice(len(neg_candidates), n_pos, replace=len(neg_candidates) < n_pos)
    neg_pairs = neg_candidates[sel]

    pos_order = rng.permutation(n_pos)
    neg_order = rng.permutation(n_pos)
    n_folds = 3
    pos_fold = max(1, n_pos // n_folds)
    neg_fold = max(1, n_pos // n_folds)

    all_scores = []
    all_labels = []
    all_train_labels_mats = []
    all_test_pairs = []

    for fold in range(n_folds):
        ps = fold * pos_fold
        pe = min((fold + 1) * pos_fold, n_pos) if fold < n_folds - 1 else n_pos
        ns = fold * neg_fold
        ne = min((fold + 1) * neg_fold, n_pos) if fold < n_folds - 1 else n_pos

        test_pos = valid_pairs_idx[pos_order[ps:pe]]
        test_neg = neg_pairs[neg_order[ns:ne]]
        train_pos = valid_pairs_idx[np.setdiff1d(np.arange(n_pos), pos_order[ps:pe])]
        train_neg = neg_pairs[np.setdiff1d(np.arange(n_pos), neg_order[ns:ne])]

        n_train_pos, n_train_neg = len(train_pos), len(train_neg)
        if n_train_pos > n_train_neg > 0:
            train_pos = train_pos[rng.permutation(n_train_pos)[:n_train_neg]]
        elif n_train_neg > n_train_pos > 0:
            train_neg = train_neg[rng.permutation(n_train_neg)[:n_train_pos]]

        train_labels_mat = np.zeros((n_genes, n_genes))
        for a, b in train_pos:
            train_labels_mat[a, b] = train_labels_mat[b, a] = 1
        for a, b in train_neg:
            train_labels_mat[a, b] = train_labels_mat[b, a] = -1
        all_train_labels_mats.append(train_labels_mat)

        maprho = np.asarray(fold_matrices[fold], dtype=float)
        fold_scores = []
        fold_labels = []
        for a, b in test_pos:
            fold_scores.append(maprho[a, b] if a < maprho.shape[0] and b < maprho.shape[1] else 0.0)
            fold_labels.append(1)
        for a, b in test_neg:
            fold_scores.append(maprho[a, b] if a < maprho.shape[0] and b < maprho.shape[1] else 0.0)
            fold_labels.append(0)

        all_scores.extend(fold_scores)
        all_labels.extend(fold_labels)
        all_test_pairs.append(np.vstack([test_pos, test_neg]) if len(test_neg) else test_pos)

    save_payload = {
        "all_train_labels_mats": all_train_labels_mats,
        "all_test_pairs": all_test_pairs,
        "all_test_scores": np.array(all_scores),
        "all_test_labels": np.array(all_labels),
        "gene_names": np.array(gene_names, dtype=object),
        "seed": seed,
    }

    if save_to_datasets:
        train_path = DATASETS / f"train_labels-{cluster}-{dataset}-seed-{seed}.mat"
        test_path = DATASETS / f"test_data-{cluster}-{dataset}-seed-{seed}.mat"
    else:
        temp = RESULTS / "temp_data"
        temp.mkdir(exist_ok=True)
        train_path = temp / f"train_labels-{cluster}-{dataset}-seed-{seed}.mat"
        test_path = temp / f"test_data-{cluster}-{dataset}-seed-{seed}.mat"

    train_stack = np.stack(all_train_labels_mats, axis=2)  # (n_genes, n_genes, 3) for MATLAB/DEEPSEM
    sio.savemat(
        train_path,
        {"all_train_labels_mats": train_stack, "gene_names": np.array(gene_names, dtype=object)},
        do_compression=True,
    )
    sio.savemat(test_path, save_payload, do_compression=True)

    metrics = calculate_performance_metrics(np.array(all_scores), np.array(all_labels))
    return (*metrics, save_payload)


def main():
    args = parse_args()
    cluster = args.cluster
    dataset = args.dataset
    n_runs = args.n_runs
    save_to_datasets = not args.no_save_datasets

    gene_names, maprho = load_gene_names_and_maprho(cluster, dataset)
    fold_matrices = [maprho, maprho, maprho]
    print(f"Generating {n_runs} random seeds for {cluster}-{dataset} ({len(gene_names)} genes)\n")

    rng = np.random.default_rng()
    rows = []
    seeds = []
    for run in range(1, n_runs + 1):
        seed = int(rng.integers(1, 2**31 - 1))
        while seed in seeds:
            seed = int(rng.integers(1, 2**31 - 1))
        seeds.append(seed)

        auroc, auprc, epr, aupr_ratio, _ = calculate_grn_performance(
            fold_matrices, gene_names, seed, cluster, dataset, save_to_datasets
        )
        rows.append({"run": run, "seed": seed, "AUROC": auroc, "AUPRC": auprc, "EPR": epr, "AUPR_ratio": aupr_ratio})
        print(f"Run {run}/{n_runs} seed={seed} -> AUROC={auroc:.4f} AUPRC={auprc:.4f}")

    df = pd.DataFrame(rows)
    out_csv = RESULTS / f"{dataset}_{cluster}_random_runs.csv"
    df.to_csv(out_csv, index=False)

    seeds_txt = RESULTS / f"{dataset}_{cluster}_seeds.txt"
    seeds_txt.write_text("\n".join(str(s) for s in seeds) + "\n", encoding="utf-8")

    print(f"\n=== {cluster} random seeds ===")
    print(", ".join(str(s) for s in seeds))
    print(f"\nSaved CSV : {out_csv}")
    print(f"Saved list: {seeds_txt}")
    print(f"Saved train/test mats to: {DATASETS if save_to_datasets else RESULTS / 'temp_data'}")


if __name__ == "__main__":
    main()
