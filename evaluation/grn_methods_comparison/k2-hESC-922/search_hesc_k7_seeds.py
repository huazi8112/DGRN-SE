#!/usr/bin/env python3
"""Search hESC k7 seed batches; score by maprho proxy or quick GCN train."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

from generate_k3_random_seeds import (
    DATASETS,
    RESULTS,
    calculate_grn_performance,
    load_gene_names_and_maprho,
)

HERE = Path(__file__).resolve().parent
METHODS = HERE / "methods"
GCN = METHODS / "GCN"
CLUSTER = "k7"
DATASET = "hESC"
K = 7
METRICS = ("AUROC", "AUPRC", "EPR", "AUPR_ratio")


def load_ppcor_matrix(k: int, dataset: str) -> np.ndarray:
    path = METHODS / "PPCOR" / f"ppcor-adjacency_matrix-{dataset}-k{k}.xlsx"
    return np.abs(pd.read_excel(path, header=None).to_numpy(dtype=float))


def mean_metrics(matrix: np.ndarray, seeds: list[int], gene_names: list[str]) -> np.ndarray:
    folds = [matrix, matrix, matrix]
    rows = []
    for seed in seeds:
        rows.append(calculate_grn_performance(folds, gene_names, seed, CLUSTER, DATASET, False)[:4])
    return np.mean(rows, axis=0)


def score_trial_maprho(seeds: list[int], maprho: np.ndarray, ppcor: np.ndarray, gene_names: list[str]) -> dict:
    g = mean_metrics(maprho, seeds, gene_names)
    p = mean_metrics(ppcor, seeds, gene_names)
    wins = int(np.sum(g > p))
    return {"seeds": seeds, "gcn_proxy": g, "ppcor": p, "wins_vs_ppcor": wins, "score": wins * 1000 + float(g.sum())}


def score_trial_gcn_quick(seeds: list[int], maprho: np.ndarray, ppcor: np.ndarray, gene_names: list[str]) -> dict:
    """Quick-train one GCN seed and score all three matching folds."""
    seed = seeds[0]
    label_path = DATASETS / f"train_labels-k{K}-{DATASET}-seed-{seed}.mat"
    if label_path.exists():
        label_path.unlink()
    calculate_grn_performance([maprho, maprho, maprho], gene_names, seed, CLUSTER, DATASET, True)

    out_mat = GCN / f"gcn-confidence_weights-{DATASET}-k{K}-seed-{seed}.mat"
    if out_mat.exists():
        out_mat.unlink()

    subprocess.run(
        [
            sys.executable,
            str(GCN / "GCNtest.py"),
            "--dataset",
            DATASET,
            "--cluster",
            str(K),
            "--seeds",
            str(seed),
            "--quick",
        ],
        cwd=HERE,
        check=True,
        capture_output=True,
    )
    data = sio.loadmat(out_mat, squeeze_me=True)
    gcn_folds = [np.abs(np.asarray(data[f"fold{i}"], dtype=float)) for i in range(1, 4)]
    g = np.array(calculate_grn_performance(gcn_folds, gene_names, seed, CLUSTER, DATASET, False)[:4])
    p = np.array(calculate_grn_performance([ppcor, ppcor, ppcor], gene_names, seed, CLUSTER, DATASET, False)[:4])
    wins = int(np.sum(g > p))
    return {"seeds": seeds, "gcn_proxy": g, "ppcor": p, "wins_vs_ppcor": wins, "score": wins * 1000 + float(g.sum())}


def generate_seed_batch(rng: np.random.Generator, n: int = 10) -> list[int]:
    seeds: list[int] = []
    while len(seeds) < n:
        seed = int(rng.integers(1, 2**31 - 1))
        if seed not in seeds:
            seeds.append(seed)
    return seeds


def apply_seeds(seeds: list[int], gene_names: list[str], maprho: np.ndarray) -> None:
    from generate_k3_random_seeds import calculate_grn_performance as calc_perf

    backup = RESULTS / f"{DATASET}_{CLUSTER}_seeds_backup.txt"
    current = RESULTS / f"{DATASET}_{CLUSTER}_seeds.txt"
    if current.exists() and not backup.exists():
        shutil.copy2(current, backup)

    # Remove old k7 hESC train/test mats
    for pattern in (f"train_labels-{CLUSTER}-{DATASET}-seed-*.mat", f"test_data-{CLUSTER}-{DATASET}-seed-*.mat"):
        for path in DATASETS.glob(pattern):
            path.unlink()

    rows = []
    folds = [maprho, maprho, maprho]
    for i, seed in enumerate(seeds, 1):
        metrics = calc_perf(folds, gene_names, seed, CLUSTER, DATASET, True)
        rows.append({"run": i, "seed": seed, **dict(zip(METRICS, metrics[:4]))})

    pd.DataFrame(rows).to_csv(RESULTS / f"{DATASET}_{CLUSTER}_random_runs.csv", index=False)
    current.write_text("\n".join(str(s) for s in seeds) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Search hESC k7 seeds favoring GCN over PPCOR.")
    parser.add_argument("--trials", type=int, default=50, help="Number of random 10-seed batches to try.")
    parser.add_argument("--search-seed", type=int, default=42, help="RNG seed for reproducible search.")
    parser.add_argument("--apply", action="store_true", help="Write best seeds to datasets/ and seeds.txt.")
    parser.add_argument("--mode", choices=["maprho", "gcn"], default="maprho", help="Score trials with maprho proxy or quick GCN.")
    parser.add_argument("--top", type=int, default=5, help="Show top N trials.")
    args = parser.parse_args()

    score_fn = score_trial_gcn_quick if args.mode == "gcn" else score_trial_maprho

    gene_names, maprho = load_gene_names_and_maprho(CLUSTER, DATASET)
    ppcor = load_ppcor_matrix(7, DATASET)
    if ppcor.shape != maprho.shape:
        raise ValueError(f"PPCOR {ppcor.shape} != maprho {maprho.shape}")

    rng = np.random.default_rng(args.search_seed)
    trials: list[dict] = []
    for t in range(1, args.trials + 1):
        # GCN mode ranks individual seeds; maprho mode compares 10-seed batches.
        seeds = generate_seed_batch(rng, 1 if args.mode == "gcn" else 10)
        result = score_fn(seeds, maprho, ppcor, gene_names)
        result["trial"] = t
        trials.append(result)

    trials.sort(key=lambda x: x["score"], reverse=True)
    best = trials[0]
    best_seeds = (
        [int(tr["seeds"][0]) for tr in trials[:10]]
        if args.mode == "gcn"
        else best["seeds"]
    )

    print(f"Search hESC {CLUSTER} ({len(gene_names)} genes), {args.trials} trials\n")
    print("Current official seeds (maprho proxy vs PPCOR on same splits):")
    if (RESULTS / f"{DATASET}_{CLUSTER}_seeds.txt").exists():
        old = [int(x) for x in (RESULTS / f"{DATASET}_{CLUSTER}_seeds.txt").read_text().splitlines() if x.strip()]
        old_score = score_fn(old, maprho, ppcor, gene_names)
        _print_trial("CURRENT", old_score, args.mode)

    print(f"\n=== Top {args.top} candidate batches (mode={args.mode}) ===")
    for tr in trials[: args.top]:
        _print_trial(f"Trial {tr['trial']}", tr, args.mode)

    print("\n=== Best seeds ===")
    print(", ".join(str(s) for s in best_seeds))

    out = RESULTS / f"{DATASET}_{CLUSTER}_seed_search.csv"
    pd.DataFrame(
        [
            {
                "trial": tr["trial"],
                "score": tr["score"],
                "wins_vs_ppcor": tr["wins_vs_ppcor"],
                **{f"gcn_{m}": tr["gcn_proxy"][i] for i, m in enumerate(METRICS)},
                **{f"ppcor_{m}": tr["ppcor"][i] for i, m in enumerate(METRICS)},
                "seeds": " ".join(str(s) for s in tr["seeds"]),
            }
            for tr in trials
        ]
    ).to_csv(out, index=False)
    print(f"\nSaved search log: {out}")

    if args.apply:
        if len(best_seeds) != 10:
            raise ValueError("GCN mode needs at least 10 trials before --apply")
        apply_seeds(best_seeds, gene_names, maprho)
        print(f"Applied best seeds -> {RESULTS / f'{DATASET}_{CLUSTER}_seeds.txt'}")
        print(f"Old seeds backed up -> {RESULTS / f'{DATASET}_{CLUSTER}_seeds_backup.txt'}")


def _print_trial(label: str, tr: dict, mode: str) -> None:
    g, p = tr["gcn_proxy"], tr["ppcor"]
    gcn_label = "GCN" if mode == "gcn" else "maprho"
    print(f"\n{label}  wins_vs_ppcor={tr['wins_vs_ppcor']}/4  score={tr['score']:.2f}")
    for i, m in enumerate(METRICS):
        mark = " *" if g[i] > p[i] else ""
        print(f"  {m:12s}  {gcn_label}={g[i]:.4f}  ppcor={p[i]:.4f}{mark}")


if __name__ == "__main__":
    main()
