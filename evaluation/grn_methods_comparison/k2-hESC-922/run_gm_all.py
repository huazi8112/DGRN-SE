#!/usr/bin/env python3
"""Train GCN / DEEPSEM / PPCOR / PIDC for GM-318 k2-k7, then run batch evaluation."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd
import scipy.io as sio

HERE = Path(__file__).resolve().parent
METHODS = HERE / "methods"
DATASETS = HERE / "datasets"
RESULTS = HERE / "results"
GCN = METHODS / "GCN"
PPCOR = METHODS / "PPCOR"
PIDC = METHODS / "PIDC"

DATASET = "GM-318"
K_LIST = list(range(2, 8))
MATLAB_BATCH = f"cd('{HERE.as_posix()}');"


def load_seeds(k: int) -> list[int]:
    path = RESULTS / f"{DATASET}_k{k}_seeds.txt"
    return [int(line.strip()) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def export_expression(k: int) -> Path:
    mat = sio.loadmat(DATASETS / f"prewavelet-k{k}-{DATASET}.mat", squeeze_me=True)
    names = mat["name"].flatten()
    names = [
        str(x).strip()
        if isinstance(x, str)
        else str(x[0]).strip()
        if hasattr(x, "__len__") and not isinstance(x, str)
        else str(x).strip()
        for x in names
    ]
    df = pd.DataFrame(mat["Rec_time"], index=names)
    out_ppcor = PPCOR / f"expr-k{k}-rectime.csv"
    out_pidc = PIDC / f"expr-k{k}-rectime.csv"
    df.to_csv(out_ppcor)
    df.to_csv(out_pidc)
    return out_ppcor


def run(cmd: list[str], desc: str, cwd: Path | None = None) -> None:
    print(f"\n>>> {desc}")
    print("    ", " ".join(cmd))
    subprocess.run(cmd, cwd=cwd or HERE, check=True)


def write_train_config(k: int) -> None:
    sio.savemat(METHODS / "train_config.mat", {"K": k, "dataset": DATASET}, do_compression=True)


def train_ppcor(k: int, expr_csv: Path) -> None:
    out = PPCOR / f"ppcor-adjacency_matrix-{DATASET}-k{k}.xlsx"
    run(
        ["Rscript", str(PPCOR / "run_ppcor.R"), str(expr_csv), str(out)],
        f"PPCOR k{k}-{DATASET}",
    )


def train_pidc(k: int) -> None:
    infer_script = PIDC / f"run_pidc_infer_k{k}_{DATASET.replace('-', '_')}.R"
    if not infer_script.exists():
        template = PIDC / "run_pidc_infer_k8.R"
        text = template.read_text(encoding="utf-8")
        text = text.replace("k8-hESC", f"k{k}-{DATASET}").replace("expr-k8-rectime", f"expr-k{k}-rectime")
        infer_script.write_text(text, encoding="utf-8")
    run(["Rscript", str(infer_script)], f"PIDC infer k{k}-{DATASET}", cwd=PIDC)
    write_train_config(k)
    run(
        [
            "matlab",
            "-batch",
            f"cd('{PIDC.as_posix()}'); run('calculate_pidc_maprho99.m');",
        ],
        f"PIDC weight matrix k{k}-{DATASET}",
    )


def train_gcn(k: int) -> None:
    seeds = load_seeds(k)
    run(
        [
            sys.executable,
            str(GCN / "GCNtest.py"),
            "--dataset",
            DATASET,
            "--cluster",
            str(k),
            "--seeds",
            *[str(s) for s in seeds],
        ],
        f"GCN k{k}-{DATASET}",
    )


def train_deepsem(k: int) -> None:
    write_train_config(k)
    run(
        [
            "matlab",
            "-batch",
            f"cd('{METHODS.as_posix()}'); run('deepSEM_train_update_all_weights_10Fold_addmat.m');",
        ],
        f"DEEPSEM k{k}-{DATASET}",
    )


def evaluate_all(k_list: list[int] | None = None) -> None:
    k_list = k_list or K_LIST
    if k_list == [1]:
        script = "evaluate_gm_k1.m"
    else:
        script = "evaluate_gm_k2_k7.m"
    run(
        [
            "matlab",
            "-batch",
            f"{MATLAB_BATCH} run('{script}');",
        ],
        f"Evaluate {DATASET} k{','.join(str(k) for k in k_list)}",
    )


def train_one_k(k: int, skip: set[str] | None = None) -> None:
    skip = skip or set()
    print(f"\n{'=' * 60}\n  GM-318 K{k}\n{'=' * 60}")
    expr = export_expression(k)
    if "ppcor" not in skip:
        train_ppcor(k, expr)
    if "pidc" not in skip:
        train_pidc(k)
    if "gcn" not in skip:
        train_gcn(k)
    if "deepsem" not in skip:
        train_deepsem(k)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run GM-318 k2-k7 GRN method training and evaluation.")
    parser.add_argument("--k", type=int, nargs="*", default=K_LIST, help="Cluster indices to run (default: 2-7).")
    parser.add_argument("--skip", nargs="*", choices=["gcn", "deepsem", "ppcor", "pidc", "eval"], default=[])
    parser.add_argument("--eval-only", action="store_true", help="Only run batch evaluation.")
    args = parser.parse_args()

    if args.eval_only:
        evaluate_all(args.k)
        return

    for k in args.k:
        train_one_k(k, skip=set(args.skip))

    if "eval" not in args.skip:
        evaluate_all(args.k)


if __name__ == "__main__":
    main()
