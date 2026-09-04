"""Train GCN per seed/fold and save gcn-confidence_weights-hESC-k4-seed-*.mat
for the GRN method comparison benchmark (consumed by evaluate_grn_performance.m).

For each fixed seed this script:
  1. loads the K-gene expression matrix (Rec_time from prewavelet-k4-hESC.mat)
     and the prior adjacency `maprho`;
  2. loads the corresponding datasets/train_labels-k4-hESC-seed-{seed}.mat,
     which holds the 3-fold train edge labels (+1 positive / -1 negative / 0
     unlabeled) produced by evaluate_grn_performance.m;
  3. for each fold, trains a GCN to reconstruct the whole adjacency matrix whose
     entries were overridden by that fold's train labels, and averages ROUNDS
     independent runs;
  4. saves the 3 fold score matrices as gcn-confidence_weights-hESC-k4-seed-{seed}.mat
     (fields: fold1, fold2, fold3), matching the files evaluate_grn_performance.m
     already expects in this folder.
"""

from __future__ import annotations

import argparse
import os
import random
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io as sio
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.preprocessing import StandardScaler

SCRIPT_DIR = Path(__file__).resolve().parent
EVAL_ROOT = SCRIPT_DIR.parents[1]          # evaluation/grn_methods_comparison
REPO_ROOT = EVAL_ROOT.parents[1]           # repository root
DATASETS_DIR = EVAL_ROOT / "datasets"

DATASET = "hESC"
K = 8
# The 10 fixed seeds for k8/hESC (train_labels-k8-hESC-seed-*.mat in datasets/)
SEEDS = [
    1212153040, 1102357680, 983260668, 701838053, 1912642286,
    1477396153, 1953925699, 1861835860, 210883051, 215962348,
]

OUTPUT_DIM = 200
HIDDEN_DIM = 300
DROPOUT = 0.3
ROUNDS = 3
EPOCHS = 500
LEARNING_RATE = 0.001
WEIGHT_DECAY = 5e-6
THRESHOLD = 0.6
BCE_WEIGHT = 0.05


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Deterministically train gcn-confidence_weights-hESC-k4-seed-*.mat for GRN evaluation."
    )
    parser.add_argument("--seeds", nargs="*", type=int, default=None, help="Specific seeds to run (default: all 10 fixed seeds).")
    parser.add_argument("--rounds", type=int, default=ROUNDS, help="Training repetitions per fold.")
    parser.add_argument("--epochs", type=int, default=EPOCHS, help="Epochs per repetition.")
    parser.add_argument(
        "--device",
        choices=("cpu", "cuda", "auto"),
        default="cpu",
        help="Training device (default: cpu for strongest reproducibility).",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Quick smoke test: 1 round, 50 epochs, first seed only (unless --seeds given).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=SCRIPT_DIR,
        help="Where to write the confidence_weights .mat files (default: this script's folder).",
    )
    parser.add_argument("--dataset", type=str, default=None, help="Cell line tag, e.g. hESC or mESC.")
    parser.add_argument("--cluster", type=int, default=None, help="Cluster index K (1-8).")
    return parser.parse_args()


def configure_determinism() -> None:
    """Use deterministic kernels so repeated runs are stable on the same environment."""
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = True


def set_run_seed(seed: int) -> None:
    """Seed every RNG used by model initialization and dropout."""
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def model_run_seed(dataset_seed: int, fold_idx: int, run_idx: int) -> int:
    """Derive an order-independent RNG seed for one fold/repetition."""
    return (dataset_seed + fold_idx * 100_003 + run_idx * 1_009) % (2**31 - 1)


def load_train_label_folds(label_path: Path) -> list[np.ndarray]:
    """Load the 3 fold label matrices from train_labels-k4-hESC-seed-*.mat (v7 or v7.3)."""

    def _as_folds(raw) -> list[np.ndarray]:
        if isinstance(raw, np.ndarray) and raw.dtype == object:
            folds = [np.asarray(raw.flat[i], dtype=float) for i in range(raw.size)]
        elif isinstance(raw, np.ndarray) and raw.ndim == 3:
            if raw.shape[0] == 3 and raw.shape[1] == raw.shape[2]:
                folds = [raw[i, :, :].astype(float) for i in range(3)]
            elif raw.shape[2] == 3 and raw.shape[0] == raw.shape[1]:
                folds = [raw[:, :, i].astype(float) for i in range(3)]
            else:
                folds = [raw[:, :, i].astype(float) for i in range(raw.shape[2])]
        else:
            folds = [np.asarray(raw, dtype=float)]
        if len(folds) < 3:
            folds.extend([folds[-1]] * (3 - len(folds)))
        return folds[:3]

    try:
        data = sio.loadmat(label_path, squeeze_me=True, struct_as_record=False)
        return _as_folds(data["all_train_labels_mats"])
    except NotImplementedError:
        with h5py.File(label_path, "r") as handle:
            refs = np.array(handle["all_train_labels_mats"][()]).ravel()
            return [np.array(handle[ref][()], dtype=float) for ref in refs[:3]]


def load_expression_and_maprho() -> tuple[np.ndarray, np.ndarray]:
    """Load expression and prior maprho from prewavelet-k{K}-hESC.mat."""
    prewavelet_path = DATASETS_DIR / f"prewavelet-k{K}-{DATASET}.mat"
    if not prewavelet_path.exists():
        raise FileNotFoundError(f"Missing prewavelet file: {prewavelet_path}")

    pre = sio.loadmat(prewavelet_path, squeeze_me=True)
    maprho = np.asarray(pre["maprho"], dtype=float)
    n_genes = maprho.shape[0]

    node_features = None
    if K == 1:
        xlsx_path = REPO_ROOT / "3.Build a gene network" / "1.xlsx"
        if xlsx_path.exists():
            df = pd.read_excel(xlsx_path)
            candidate = df.iloc[:, 1:].to_numpy(dtype=float)
            if candidate.shape[0] == n_genes:
                node_features = candidate

    if node_features is None:
        node_features = np.asarray(pre["Rec_time"], dtype=float)

    if node_features.shape[0] != n_genes:
        node_features = node_features[:n_genes, :]

    return node_features, maprho


def normalize_adj(adj: np.ndarray) -> np.ndarray:
    """Symmetric normalization of the adjacency matrix."""
    adj = adj + np.eye(adj.shape[0])
    rowsum = np.array(adj.sum(1)).flatten()
    d_inv_sqrt = np.power(rowsum, -0.5)
    d_inv_sqrt[np.isinf(d_inv_sqrt)] = 0.0
    d_mat_inv_sqrt = np.diag(d_inv_sqrt)
    return adj.dot(d_mat_inv_sqrt).T.dot(d_mat_inv_sqrt)


def build_base_adjacency(node_features: np.ndarray, maprho: np.ndarray) -> np.ndarray:
    """Correlation graph fused with the prior `maprho`, used as the GCN's input graph."""
    corr_adj = (np.abs(np.corrcoef(node_features)) > THRESHOLD).astype(float)
    np.fill_diagonal(corr_adj, 0.0)
    adj = corr_adj + maprho
    adj[adj == 2] = 1
    np.fill_diagonal(adj, 0.0)
    return adj


def fold_supervision(label_mat: np.ndarray, base_adj: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Build the fold-specific supervision target/mask from train_labels (+1 / -1 / 0)."""
    labels = np.asarray(label_mat, dtype=float)
    mask = labels != 0
    target = base_adj.copy()
    target[(labels == 1) | (labels.T == 1)] = 1.0
    target[(labels == -1) | (labels.T == -1)] = 0.0
    return target, mask


class GraphConv(nn.Module):
    def __init__(self, input_dim: int, output_dim: int):
        super().__init__()
        self.weight = nn.Parameter(torch.empty(input_dim, output_dim))
        self.bias = nn.Parameter(torch.empty(output_dim))
        self.reset_parameters()

    def reset_parameters(self) -> None:
        nn.init.xavier_uniform_(self.weight)
        nn.init.zeros_(self.bias)

    def forward(self, adj: torch.Tensor, x: torch.Tensor) -> torch.Tensor:
        support = torch.mm(x, self.weight)
        output = torch.mm(adj, support)
        return output + self.bias


class GCN(nn.Module):
    def __init__(self, n_feat: int, n_hid: int, n_output_dim: int, dropout: float = DROPOUT):
        super().__init__()
        self.gc1 = GraphConv(n_feat, n_hid)
        self.gc2 = GraphConv(n_hid, n_output_dim)
        self.dropout = dropout
        self.decoder_weight = nn.Parameter(torch.empty(n_output_dim, n_output_dim))
        self.reset_parameters()

    def reset_parameters(self) -> None:
        nn.init.xavier_uniform_(self.decoder_weight)

    def forward(self, adj: torch.Tensor, x: torch.Tensor) -> torch.Tensor:
        x = F.relu(self.gc1(adj, x))
        x = F.dropout(x, self.dropout, training=self.training)
        x = F.relu(self.gc2(adj, x))
        return x @ self.decoder_weight @ x.t()


def train_one_fold(
    node_features: np.ndarray,
    graph_adj: np.ndarray,
    target_adj: np.ndarray,
    dataset_seed: int,
    fold_idx: int,
    rounds: int,
    epochs: int,
    device: torch.device,
) -> np.ndarray:
    n_feat = node_features.shape[1]
    hidden_dim = min(HIDDEN_DIM, n_feat)
    output_dim = min(OUTPUT_DIM, hidden_dim)

    feature_tensor = torch.as_tensor(node_features, dtype=torch.float32, device=device)
    adj_tensor = torch.as_tensor(graph_adj, dtype=torch.float32, device=device)
    target_tensor = torch.as_tensor(target_adj, dtype=torch.float32, device=device)

    score_collection: list[torch.Tensor] = []
    for run_idx in range(rounds):
        run_seed = model_run_seed(dataset_seed, fold_idx, run_idx)
        set_run_seed(run_seed)
        print(f"    run {run_idx + 1}/{rounds} model_seed={run_seed}")
        model = GCN(n_feat, hidden_dim, output_dim).to(device)
        optimizer = torch.optim.Adam(model.parameters(), lr=LEARNING_RATE, weight_decay=WEIGHT_DECAY)

        for epoch in range(epochs):
            model.train()
            optimizer.zero_grad()
            score = model(adj_tensor, feature_tensor)
            loss = F.mse_loss(score, target_tensor) + BCE_WEIGHT * F.binary_cross_entropy_with_logits(
                score, target_tensor
            )
            loss.backward()
            optimizer.step()

            if epoch == epochs - 1 or (epoch + 1) % max(epochs // 5, 1) == 0:
                print(f"    run {run_idx + 1}/{rounds} epoch {epoch + 1}/{epochs} loss={loss.item():.4f}")

        with torch.no_grad():
            model.eval()
            final_score = model(adj_tensor, feature_tensor).detach().cpu()
        score_collection.append(final_score)

    avg_score = torch.mean(torch.stack(score_collection), dim=0)
    avg_score = (avg_score + avg_score.T) / 2
    avg_score.fill_diagonal_(0.0)
    return avg_score.numpy().astype(np.float32)


def process_seed(seed: int, rounds: int, epochs: int, device: torch.device, out_dir: Path) -> None:
    label_path = DATASETS_DIR / f"train_labels-k{K}-{DATASET}-seed-{seed}.mat"
    if not label_path.exists():
        raise FileNotFoundError(f"Missing train_labels file: {label_path}")
    out_path = out_dir / f"gcn-confidence_weights-{DATASET}-k{K}-seed-{seed}.mat"

    print(f"\n=== seed {seed} ===")
    print(f"  labels: {label_path.name}")

    node_features, maprho = load_expression_and_maprho()
    base_adj = build_base_adjacency(node_features, maprho)
    scaler = StandardScaler()
    node_features = scaler.fit_transform(node_features)
    graph_adj = normalize_adj(base_adj.copy())
    fold_labels = load_train_label_folds(label_path)

    fold_scores: dict[str, np.ndarray] = {}
    for fold_idx, label_mat in enumerate(fold_labels, start=1):
        if label_mat.shape[0] != base_adj.shape[0]:
            raise ValueError(
                f"Label matrix shape {label_mat.shape} != expression/maprho shape {base_adj.shape} "
                f"for seed {seed}, fold {fold_idx}"
            )
        target_adj, supervision_mask = fold_supervision(label_mat, base_adj)
        n_supervised = int(supervision_mask.sum())
        print(f"  fold {fold_idx}: label-overridden entries={n_supervised}")
        fold_scores[f"fold{fold_idx}"] = train_one_fold(
            node_features,
            graph_adj,
            target_adj,
            dataset_seed=seed,
            fold_idx=fold_idx,
            rounds=rounds,
            epochs=epochs,
            device=device,
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    sio.savemat(out_path, fold_scores, do_compression=True)
    print(f"  saved: {out_path}")


def main() -> None:
    global DATASET, K, SEEDS
    args = parse_args()
    if args.dataset is not None:
        DATASET = args.dataset
    if args.cluster is not None:
        K = args.cluster
    configure_determinism()
    seeds = args.seeds
    rounds = args.rounds
    epochs = args.epochs

    if args.quick:
        seeds = seeds or [SEEDS[0]]
        rounds, epochs = 1, 50
        print(f"Quick test mode: seeds={seeds}, 1 round, 50 epochs")
    elif seeds is None:
        seeds = SEEDS

    if args.device == "auto":
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    elif args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("--device cuda was requested, but CUDA is not available")
    else:
        device = torch.device(args.device)
    print(f"Device: {device}")
    print(f"Dataset={DATASET}, k={K}, seeds={seeds}")
    print(f"Output dir: {args.out_dir}")

    for seed in seeds:
        process_seed(seed, rounds, epochs, device, args.out_dir)

    print("\nDone.")


if __name__ == "__main__":
    main()
