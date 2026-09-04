#!/usr/bin/env python3
"""Train GCN / DEEPSEM / PPCOR / PIDC for hESC k7 and evaluate."""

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

DATASET = "hESC"
K = 7
MATLAB_BATCH = f"cd('{HERE.as_posix()}');"


def load_seeds() -> list[int]:
    path = RESULTS / f"{DATASET}_k{K}_seeds.txt"
    return [int(line.strip()) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def export_expression() -> Path:
    mat = sio.loadmat(DATASETS / f"prewavelet-k{K}-{DATASET}.mat", squeeze_me=True)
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
    out_ppcor = PPCOR / f"expr-k{K}-rectime.csv"
    out_pidc = PIDC / f"expr-k{K}-rectime.csv"
    df.to_csv(out_ppcor)
    df.to_csv(out_pidc)
    return out_ppcor


def run(cmd: list[str], desc: str, cwd: Path | None = None) -> None:
    print(f"\n>>> {desc}")
    print("    ", " ".join(cmd))
    subprocess.run(cmd, cwd=cwd or HERE, check=True)


def write_train_config() -> None:
    sio.savemat(METHODS / "train_config.mat", {"K": K, "dataset": DATASET}, do_compression=True)


def train_ppcor(expr_csv: Path) -> None:
    out = PPCOR / f"ppcor-adjacency_matrix-{DATASET}-k{K}.xlsx"
    run(
        ["Rscript", str(PPCOR / "run_ppcor.R"), str(expr_csv), str(out)],
        f"PPCOR k{K}-{DATASET}",
    )


def train_pidc() -> None:
    infer_script = PIDC / f"run_pidc_infer_k{K}_{DATASET}.R"
    if not infer_script.exists():
        template = PIDC / "run_pidc_infer_k8.R"
        text = template.read_text(encoding="utf-8")
        text = text.replace("k8-hESC", f"k{K}-{DATASET}").replace("expr-k8-rectime", f"expr-k{K}-rectime")
        infer_script.write_text(text, encoding="utf-8")
    run(["Rscript", str(infer_script)], f"PIDC infer k{K}-{DATASET}", cwd=PIDC)
    write_train_config()
    run(
        ["matlab", "-batch", f"cd('{PIDC.as_posix()}'); run('calculate_pidc_maprho99.m');"],
        f"PIDC weight matrix k{K}-{DATASET}",
    )


def train_gcn() -> None:
    seeds = load_seeds()
    run(
        [
            sys.executable,
            str(GCN / "GCNtest.py"),
            "--dataset",
            DATASET,
            "--cluster",
            str(K),
            "--seeds",
            *[str(s) for s in seeds],
        ],
        f"GCN k{K}-{DATASET}",
    )


def train_deepsem() -> None:
    write_train_config()
    run(
        ["matlab", "-batch", f"cd('{METHODS.as_posix()}'); run('deepSEM_train_update_all_weights_10Fold_addmat.m');"],
        f"DEEPSEM k{K}-{DATASET}",
    )


def evaluate() -> None:
    run(
        ["matlab", "-batch", f"{MATLAB_BATCH} run('evaluate_hesc_k7.m');"],
        f"Evaluate {DATASET} k{K}",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Run hESC k7 GRN training and evaluation.")
    parser.add_argument("--skip", nargs="*", choices=["gcn", "deepsem", "ppcor", "pidc", "eval"], default=[])
    parser.add_argument("--eval-only", action="store_true")
    args = parser.parse_args()

    if args.eval_only:
        evaluate()
        return

    expr = export_expression()
    if "ppcor" not in args.skip:
        train_ppcor(expr)
    if "pidc" not in args.skip:
        train_pidc()
    if "gcn" not in args.skip:
        train_gcn()
    if "deepsem" not in args.skip:
        train_deepsem()
    if "eval" not in args.skip:
        evaluate()


if __name__ == "__main__":
    main()
