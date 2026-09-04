#!/usr/bin/env python
"""
run_pipeline.py — end-to-end DGRN-SE workflow orchestrator.

Runs the full pipeline described in README.md, Section 5 ("Execution
Pipeline"), for a single dataset:

  Step 0  0.Data_pipeline/run_all_generateExpInputs.py   [Python]
  Step 1  1.Data preprocessing/preprocess.m               [MATLAB]
  Step 2  2.kmeans++/kmeans_plusplus1.m                    [MATLAB]
  Step 3  3.Build a gene network/GCNtest.py                [Python]
  Step 4  3.Build a gene network/getpre.m                  [MATLAB]
  Step 5  4.../4.1.Initial network entropy index calculation/c_index0.m       [MATLAB]
  Step 6  4.../4.2.Disturbance handling/raodong_point.m                       [MATLAB]
  Step 7  4.../4.3.Subnetwork exploration/final_test.m                       [MATLAB]
  Step 8  5.Draw gene subnetworks/Gplot.m                  [MATLAB, optional]
  Step 9  GeneFEAST-main/ GO-enrichment pipeline           [Python + genefeast]

Usage examples (PowerShell / Windows):
    python run_pipeline.py --list
    python run_pipeline.py                          # run every step for hESC
    python run_pipeline.py --steps 0,3,9            # only Python-only steps
    python run_pipeline.py --skip-matlab            # skip all .m steps
    python run_pipeline.py --dataset hESC --cluster k1
    python run_pipeline.py --dry-run

Notes
-----
* MATLAB steps are invoked as ``matlab -batch "<script_name>"`` with the
  working directory set to the folder containing the .m file (mirrors
  double-clicking the script in MATLAB and pressing Run). If ``matlab`` is
  not found on PATH, the step is skipped with instructions to run it
  manually inside MATLAB — the pipeline then continues, relying on the
  .mat/.xlsx outputs already checked into this repository for the hESC
  dataset.
* The ".mat files must be copied between folders" note in the README is
  handled automatically here: this script copies each step's key outputs
  into the next step's folder before invoking it.
* Step 9 (GeneFEAST) requires a *separate* Python ==3.12.* environment (see
  the OPTIONAL block in requirements.txt / environment.yml, or
  `pip install genefeast==1.0.1` in a fresh venv). This script shells out to
  whichever Python is on PATH inside that environment if activated, or
  falls back to the current interpreter (only steps 1-6 of the GeneFEAST
  scripts, which do not need the `genefeast` package itself, will succeed
  in that case).
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent


# ──────────────────────────────────────────────────────────────────────────
# Dataset-aware path resolution
#
# README.md documents a multi-dataset layout (500_ChIP-seq_<dataset>/1.Data
# preprocessing/, .../2.kmeans++/, ...). The dataset actually checked into
# this copy of the repo uses a flat, single-dataset layout (1.Data
# preprocessing/, 2.kmeans++/, ...). Both are supported transparently.
# ──────────────────────────────────────────────────────────────────────────
def dataset_root(dataset: str) -> Path:
    nested = REPO / f"500_ChIP-seq_{dataset}"
    return nested if nested.is_dir() else REPO


def p(dataset: str, *parts: str) -> Path:
    return dataset_root(dataset).joinpath(*parts)


# ──────────────────────────────────────────────────────────────────────────
# Step runners
# ──────────────────────────────────────────────────────────────────────────
class StepError(RuntimeError):
    pass


def run_python(script: Path, args: list[str], cwd: Path, dry_run: bool) -> None:
    if not script.exists():
        raise StepError(f"missing script: {script}")
    cmd = [sys.executable, str(script), *args]
    print(f"  $ {' '.join(cmd)}   (cwd={cwd})")
    if dry_run:
        return
    result = subprocess.run(cmd, cwd=cwd)
    if result.returncode != 0:
        raise StepError(f"{script.name} exited with code {result.returncode}")


def run_matlab(script: Path, matlab_exe: str, dry_run: bool, skip_matlab: bool) -> bool:
    """Returns True if the step actually ran, False if it was skipped."""
    if not script.exists():
        raise StepError(f"missing script: {script}")

    if skip_matlab:
        print(f"  [skip-matlab] would run: {matlab_exe} -batch \"{script.stem}\"  (cwd={script.parent})")
        return False

    matlab_path = shutil.which(matlab_exe)
    if matlab_path is None:
        print(f"  ! '{matlab_exe}' not found on PATH.")
        print(f"    Open MATLAB manually, cd to:\n      {script.parent}")
        print(f"    and run:\n      {script.stem}")
        print("    Continuing with any outputs already present in the repo.")
        return False

    cmd = [matlab_path, "-batch", script.stem]
    print(f"  $ {' '.join(cmd)}   (cwd={script.parent})")
    if dry_run:
        return True
    result = subprocess.run(cmd, cwd=script.parent)
    if result.returncode != 0:
        raise StepError(f"{script.name} exited with code {result.returncode}")
    return True


def copy_if_exists(src: Path, dst_dir: Path, dry_run: bool) -> None:
    if not src.exists():
        return
    dst = dst_dir / src.name
    if dst.resolve() == src.resolve():
        return
    print(f"  copy {src.name} -> {dst_dir}")
    if not dry_run:
        dst_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)


# ──────────────────────────────────────────────────────────────────────────
# Steps
# ──────────────────────────────────────────────────────────────────────────
def step0_data_pipeline(args, dry_run: bool) -> None:
    script = REPO / "0.Data_pipeline" / "run_all_generateExpInputs.py"
    extra = ["--copy-to-project"] if (REPO / f"500_ChIP-seq_{args.dataset}").is_dir() else []
    run_python(script, extra, cwd=script.parent, dry_run=dry_run)


def step1_preprocess(args, dry_run: bool) -> bool:
    folder = p(args.dataset, "1.Data preprocessing")
    return run_matlab(folder / "preprocess.m", args.matlab_exe, dry_run, args.skip_matlab)


def step2_kmeans(args, dry_run: bool) -> bool:
    folder = p(args.dataset, "2.kmeans++")
    src = p(args.dataset, "1.Data preprocessing", f"t_wavelet-{args.dataset}.mat")
    copy_if_exists(src, folder, dry_run)
    return run_matlab(folder / "kmeans_plusplus1.m", args.matlab_exe, dry_run, args.skip_matlab)


def step3_gae(args, dry_run: bool) -> None:
    folder = p(args.dataset, "3.Build a gene network")
    script = folder / "GCNtest.py"
    print(
        "  NOTE: GCNtest.py trains for ROUNDS=3 x EPOCHS=3000 (hard-coded); "
        "this can take several minutes to hours on CPU."
    )
    run_python(script, [], cwd=folder, dry_run=dry_run)


def step4_getpre(args, dry_run: bool) -> bool:
    folder = p(args.dataset, "3.Build a gene network")
    for name in (f"t_wavelet-{args.dataset}.mat", f"kmeans_wavelet-{args.dataset}.mat"):
        copy_if_exists(p(args.dataset, "2.kmeans++", name), folder, dry_run)
    return run_matlab(folder / "getpre.m", args.matlab_exe, dry_run, args.skip_matlab)


def step5_entropy(args, dry_run: bool) -> bool:
    folder = p(
        args.dataset,
        "4.Identify sensitive genes and gene combinations",
        "4.1.Initial network entropy index calculation",
    )
    build_dir = p(args.dataset, "3.Build a gene network")
    for name in (
        f"t_wavelet-{args.dataset}.mat",
        f"kmeans_wavelet-{args.dataset}.mat",
        f"merged_data-{args.dataset}.mat",
    ):
        copy_if_exists(build_dir / name, folder, dry_run)
        copy_if_exists(p(args.dataset, "2.kmeans++", name), folder, dry_run)
    for k in range(1, 9):
        copy_if_exists(build_dir / f"prewavelet-k{k}-{args.dataset}.mat", folder, dry_run)
    return run_matlab(folder / "c_index0.m", args.matlab_exe, dry_run, args.skip_matlab)


def step6_perturbation(args, dry_run: bool) -> bool:
    folder = p(
        args.dataset,
        "4.Identify sensitive genes and gene combinations",
        "4.2.Disturbance handling",
    )
    entropy_dir = p(
        args.dataset,
        "4.Identify sensitive genes and gene combinations",
        "4.1.Initial network entropy index calculation",
    )
    for f in entropy_dir.glob("*.mat"):
        copy_if_exists(f, folder, dry_run)
    return run_matlab(folder / "raodong_point.m", args.matlab_exe, dry_run, args.skip_matlab)


def step7_subnetwork(args, dry_run: bool) -> bool:
    folder = p(
        args.dataset,
        "4.Identify sensitive genes and gene combinations",
        "4.3.Subnetwork exploration",
    )
    disturbance_dir = p(
        args.dataset,
        "4.Identify sensitive genes and gene combinations",
        "4.2.Disturbance handling",
    )
    for f in disturbance_dir.glob("*.mat"):
        copy_if_exists(f, folder, dry_run)
    return run_matlab(folder / "final_test.m", args.matlab_exe, dry_run, args.skip_matlab)


def step8_subnetwork_plot(args, dry_run: bool) -> bool:
    folder = p(args.dataset, "5.Draw gene subnetworks")
    return run_matlab(folder / "Gplot.m", args.matlab_exe, dry_run, args.skip_matlab)


def step9_go_enrichment(args, dry_run: bool) -> None:
    folder = REPO / "GeneFEAST-main"
    cluster = args.cluster
    print(
        "  NOTE: steps 1-3 and 4-6 below only need pandas/numpy/scipy/matplotlib/networkx "
        "(root requirements.txt). Running `python -m genefeast <setup.yml>` in between "
        "requires a separate Python 3.12 env — see the OPTIONAL block in requirements.txt."
    )
    run_python(folder / "1.convert_enrichr_to_genefeast.py", ["--cluster", cluster], folder, dry_run)
    run_python(folder / "2.build_gene_summary_table.py", [], folder, dry_run)
    run_python(folder / "3.compare_enrichment_vs_original_network.py", ["--cluster", cluster], folder, dry_run)
    print(
        f"  --> manual step: cd GeneFEAST-main && python -m genefeast {cluster.replace('k', args.dataset + '_k')}"
        f"... (activate the separate genefeast Python 3.12 env first); see GeneFEAST-main/README section 4.7"
    )
    run_python(folder / "4.draw_go_network.py", [], folder, dry_run)
    run_python(folder / "5.generate_supp_figs.py", [], folder, dry_run)
    run_python(folder / "6.threshold_comparison.py", [], folder, dry_run)


STEPS = [
    ("0", "Data pipeline (generate 6 input CSVs)", step0_data_pipeline),
    ("1", "Data preprocessing (wavelet transform)", step1_preprocess),
    ("2", "K-means++ clustering", step2_kmeans),
    ("3", "Gene network reconstruction (GAE, PyTorch)", step3_gae),
    ("4", "Generate prewavelet-kx mat files (getpre.m)", step4_getpre),
    ("5", "Initial network entropy calculation", step5_entropy),
    ("6", "Gene perturbation analysis", step6_perturbation),
    ("7", "Subnetwork exploration & sensitive genes", step7_subnetwork),
    ("8", "Draw gene subnetworks (optional)", step8_subnetwork_plot),
    ("9", "GO enrichment analysis (GeneFEAST)", step9_go_enrichment),
]


def parse_steps(spec: str | None) -> list[str]:
    if not spec:
        return [s[0] for s in STEPS]
    wanted = {s.strip() for s in spec.split(",") if s.strip()}
    unknown = wanted - {s[0] for s in STEPS}
    if unknown:
        raise SystemExit(f"Unknown step id(s): {sorted(unknown)}. Use --list to see valid ids.")
    return [s[0] for s in STEPS if s[0] in wanted]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dataset", default="hESC", choices=["hESC", "mESC", "mHSC-GM"])
    parser.add_argument("--cluster", default="k1", help="Cluster id for the GeneFEAST step (default: k1)")
    parser.add_argument("--steps", default=None, help="Comma-separated step ids to run, e.g. 0,3,9 (default: all)")
    parser.add_argument("--skip-matlab", action="store_true", help="Skip all MATLAB (.m) steps")
    parser.add_argument("--matlab-exe", default="matlab", help="Path/name of the MATLAB executable (default: matlab)")
    parser.add_argument("--dry-run", action="store_true", help="Print the commands without executing them")
    parser.add_argument("--list", action="store_true", help="List all steps and exit")
    args = parser.parse_args()

    if args.list:
        for step_id, desc, _ in STEPS:
            print(f"  {step_id}: {desc}")
        return 0

    step_ids = parse_steps(args.steps)
    print(f"DGRN-SE pipeline | dataset={args.dataset} | cluster={args.cluster} | steps={','.join(step_ids)}")
    if args.dry_run:
        print("(dry run — no commands will actually be executed)\n")

    funcs = {s[0]: s[2] for s in STEPS}
    descs = {s[0]: s[1] for s in STEPS}

    for step_id in step_ids:
        print(f"\n=== Step {step_id}: {descs[step_id]} ===")
        try:
            funcs[step_id](args, args.dry_run)
        except StepError as exc:
            print(f"  ERROR: {exc}", file=sys.stderr)
            return 1

    print("\nPipeline finished (see notes above for any manually-skipped MATLAB/GeneFEAST steps).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
