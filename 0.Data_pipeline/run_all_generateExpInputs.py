"""
Run generateExpInputs.py for all three datasets (hESC, mESC, mHSC-GM).

Equivalent to 03_run_generateExpInputs.sh but works on Windows without bash.

Output (default: six CSVs in 0.Data_pipeline/):
  500_ChIP-seq_hESC-ExpressionData.csv
  500_ChIP-seq_hESC-network.csv
  ... (mESC, mHSC-GM)

Use --legacy-benchmark to approximate the pre-2026 mESC 1027-gene BEELINE benchmark
without reading project reference CSVs (537 sig TFs + top-490 non-TFs).
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd


# ── Paths ────────────────────────────────────────────────────────────────────
SCRIPT_DIR = Path(__file__).parent.resolve()
GEN_SCRIPT = SCRIPT_DIR / "generateExpInputs.py"
# Default: official Zenodo intermediate files (BEELINE-data.zip).
# Override with --zenodo-dir to use 02_beeline_preprocess.R output (zenodo_style/).
ZENODO = SCRIPT_DIR / "BEELINE-data" / "BEELINE-data" / "inputs" / "scRNA-Seq"
# Default: BEELINE-Networks.zip extraction layout BEELINE-Networks/BEELINE-Networks/.
# Override with --networks-dir if your extraction is a single level (BEELINE-Networks/).
NETWORKS = SCRIPT_DIR / "BEELINE-Networks" / "BEELINE-Networks"
TMP = SCRIPT_DIR / "_tmp_mouse"

PVAL = 0.01
NUM_GENES = 500
LEGACY_NUM_GENES = 490
OUT_DIR = SCRIPT_DIR  # default: save six CSVs in 0.Data_pipeline/

# Approximates the smaller 2020 BEELINE mouse-TF list for mESC.
# Current mouse-tfs.csv treats these 83 as TFs; the legacy benchmark did not.
# With numGenes=490 this yields 537 + 490 = 1027 genes on current Zenodo mESC data.
LEGACY_MESC_EXCLUDED_TFS = frozenset({
    "Arid1a", "Arid3b", "Arid5b", "Arl6ip5", "Ash1l", "Ash2l", "Baz1a", "Cdc5l",
    "Cnot6l", "Cramp1l", "Dcp1a", "E2f1", "E2f2", "E2f4", "E2f6", "Gatad2b",
    "Gtf2a1l", "Gtf2h3", "Gtf2h4", "Gtf2i", "Gtf3c1", "Gtf3c5", "H1f0", "Hif1a",
    "Hif3a", "Hist1h2bb", "Hnf1b", "Hnf4a", "Hsf2bp", "Jmjd1c", "L3mbtl2", "Mef2a",
    "Mef2c", "Mef2d", "Mis18bp1", "Mybbp1a", "Nfatc2ip", "Nfe2l1", "Nfe2l2",
    "Nr1d1", "Nr1d2", "Nr1h2", "Nr2c1", "Nr2f2", "Nr2f6", "Nr3c1", "Nr4a1",
    "Nr5a2", "Pa2g4", "Polr1a", "Polr1b", "Polr1c", "Polr1e", "Polr2a", "Polr2b",
    "Polr2e", "Polr2h", "Polr2i", "Polr2j", "Polr2k", "Polr3b", "Polr3d", "Polr3f",
    "Pou2f1", "Pou4f1", "Pou4f2", "Pou6f1", "Rad54b", "Rnf19a", "Sin3a", "Sin3b",
    "Stat5a", "Stat5b", "Taf1a", "Taf6l", "Tbl1x", "Tcf7l2", "Tfap2c", "Tgfb1i1",
    "Top2b", "Trp53bp1", "Zbtb7a", "Zfp36l1",
})


# ── Post-processing fixes ────────────────────────────────────────────────────
def fix_hesc_orf_casing(prefix: str) -> None:
    """Rename C{n}orf{m} → C{n}ORF{m} in hESC expression, then filter network."""
    def _fix(name: str) -> str:
        return re.sub(
            r"(C\d+)(orf)(\d+)",
            lambda m: m.group(1) + "ORF" + m.group(3),
            name,
            flags=re.IGNORECASE,
        )

    exp_path = OUT_DIR / f"{prefix}-ExpressionData.csv"
    net_path = OUT_DIR / f"{prefix}-network.csv"

    exp = pd.read_csv(exp_path, index_col=0)
    exp.index = [_fix(g) for g in exp.index]
    exp.to_csv(exp_path)

    gene_set = set(exp.index)
    net = pd.read_csv(net_path)
    net = net[net.Gene1.isin(gene_set) & net.Gene2.isin(gene_set)]
    net = net[net.Gene1 != net.Gene2].drop_duplicates(keep="first")
    net.to_csv(net_path, index=False)


# ── Helpers for mouse gene-symbol harmonization ───────────────────────────────
def harmonize(names: pd.Series, expr_index: pd.Index) -> pd.Series:
    lookup = {g.upper(): g for g in expr_index}
    return names.map(lambda x: lookup.get(str(x).upper(), str(x)))


def make_mouse_tf_file(
    tf_src: Path,
    exp_file: Path,
    out: Path,
    exclude_tfs: frozenset[str] | None = None,
) -> None:
    expr = pd.read_csv(exp_file, index_col=0)
    tfs = pd.read_csv(tf_src)
    col = tfs.columns[0]
    tfs[col] = harmonize(tfs[col], expr.index)
    tfs = tfs[tfs[col].isin(expr.index)]
    if exclude_tfs:
        exclude_u = {g.upper() for g in exclude_tfs}
        tfs = tfs[~tfs[col].map(lambda x: str(x).upper() in exclude_u)]
    tfs.to_csv(out, index=False)


def make_mouse_net_file(net_src: Path, exp_file: Path, out: Path) -> None:
    expr = pd.read_csv(exp_file, index_col=0)
    lookup = {g.upper(): g for g in expr.index}
    net = pd.read_csv(net_src)
    net["Gene1"] = net["Gene1"].map(lambda x: lookup.get(str(x).upper(), str(x)))
    net["Gene2"] = net["Gene2"].map(lambda x: lookup.get(str(x).upper(), str(x)))
    net.to_csv(out, index=False)


def run_generate(
    exp_file: Path,
    gene_file: Path,
    tf_file: Path,
    net_file: Path,
    prefix: str,
    out_dir: Path,
    num_genes: int = NUM_GENES,
) -> None:
    """Call generateExpInputs.py; write outputs to out_dir (default: script folder)."""
    subprocess.run(
        [
            sys.executable, str(GEN_SCRIPT),
            "--expFile", str(exp_file),
            "--geneOrderingFile", str(gene_file),
            "--TFFile", str(tf_file),
            "--netFile", str(net_file),
            "--pVal", str(PVAL),
            "--numGenes", str(num_genes),
            "--outPrefix", prefix,
        ],
        cwd=SCRIPT_DIR,
        check=True,
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    for suffix in ("ExpressionData.csv", "network.csv"):
        src = SCRIPT_DIR / f"{prefix}-{suffix}"
        dst = out_dir / f"{prefix}-{suffix}"
        if src.resolve() != dst.resolve():
            shutil.copy2(src, dst)
            src.unlink(missing_ok=True)
    print(f"  -> {out_dir}/")


# ── Path override (used when called from 03_run_generateExpInputs.ps1) ───────
def _override_paths(zenodo_dir: "Path | None", networks_dir: "Path | None") -> None:
    global ZENODO, NETWORKS
    if zenodo_dir is not None:
        ZENODO = zenodo_dir.resolve()
    if networks_dir is not None:
        NETWORKS = networks_dir.resolve()


# ── 1. hESC (human) ──────────────────────────────────────────────────────────
def run_hesc() -> None:
    print("\n" + "=" * 60)
    print("hESC  (human, H9 → definitive endoderm)")
    print("=" * 60)

    prefix = "500_ChIP-seq_hESC"
    exp_file = ZENODO / "hESC" / "ExpressionData.csv"
    gene_file = ZENODO / "hESC" / "GeneOrdering.csv"
    tf_file = NETWORKS / "human-tfs.csv"
    net_file = NETWORKS / "Networks" / "human" / "hESC-ChIP-seq-network.csv"
    run_generate(exp_file, gene_file, tf_file, net_file, prefix, OUT_DIR)
    fix_hesc_orf_casing(prefix)


# ── 2. mESC (mouse) ──────────────────────────────────────────────────────────
def run_mesc(*, legacy_benchmark: bool = False) -> None:
    print("\n" + "=" * 60)
    print("mESC  (mouse → primitive endoderm)")
    if legacy_benchmark:
        print("  mode: legacy benchmark (~1027 genes)")
    print("=" * 60)

    TMP.mkdir(exist_ok=True)
    prefix = "500_ChIP-seq_mESC"
    exp_file = ZENODO / "mESC" / "ExpressionData.csv"
    gene_file = ZENODO / "mESC" / "GeneOrdering.csv"
    net_src = NETWORKS / "Networks" / "mouse" / "mESC-ChIP-seq-network.csv"
    tf_file = TMP / "mESC-mouse-tfs.csv"
    net_file = TMP / "mESC-network.csv"

    num_genes = LEGACY_NUM_GENES if legacy_benchmark else NUM_GENES
    exclude_tfs = LEGACY_MESC_EXCLUDED_TFS if legacy_benchmark else None
    make_mouse_tf_file(NETWORKS / "mouse-tfs.csv", exp_file, tf_file, exclude_tfs)
    make_mouse_net_file(net_src, exp_file, net_file)
    run_generate(
        exp_file, gene_file, tf_file, net_file, prefix, OUT_DIR,
        num_genes=num_genes,
    )

    if legacy_benchmark:
        exp = pd.read_csv(OUT_DIR / f"{prefix}-ExpressionData.csv", index_col=0)
        net = pd.read_csv(OUT_DIR / f"{prefix}-network.csv")
        print(
            "  legacy result: %d genes, %d network edges"
            % (exp.shape[0], net.shape[0])
        )
        print(
            "  note: expression gene set matches the 1027-gene benchmark; "
            "network edges may exceed the published ~21,315 because the "
            "original benchmark network was not rebuilt from the current ChIP file."
        )


# ── 3. mHSC-GM (mouse) ───────────────────────────────────────────────────────
def run_mhsc_gm() -> None:
    print("\n" + "=" * 60)
    print("mHSC-GM  (mouse, granulocyte–monocyte lineage)")
    print("=" * 60)

    TMP.mkdir(exist_ok=True)
    prefix = "500_ChIP-seq_mHSC-GM"
    exp_file = ZENODO / "mHSC-GM" / "ExpressionData.csv"
    gene_file = ZENODO / "mHSC-GM" / "GeneOrdering.csv"
    net_src = NETWORKS / "Networks" / "mouse" / "mHSC-ChIP-seq-network.csv"
    tf_file = TMP / "mHSC-GM-mouse-tfs.csv"
    net_file = TMP / "mHSC-GM-network.csv"
    make_mouse_tf_file(NETWORKS / "mouse-tfs.csv", exp_file, tf_file)
    make_mouse_net_file(net_src, exp_file, net_file)
    run_generate(exp_file, gene_file, tf_file, net_file, prefix, OUT_DIR)


# ── Main ──────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Run generateExpInputs.py for hESC, mESC, and mHSC-GM."
    )
    parser.add_argument(
        "--output-dir", type=Path, default=SCRIPT_DIR,
        help="Directory for the six output CSVs (default: 0.Data_pipeline/)",
    )
    parser.add_argument(
        "--legacy-benchmark",
        action="store_true",
        help=(
            "Approximate the pre-2026 mESC 1027-gene BEELINE benchmark: "
            "numGenes=490 and exclude 83 newer mouse-TF annotations "
            "(no project reference CSV required)"
        ),
    )
    parser.add_argument(
        "--copy-to-project",
        action="store_true",
        help="Also copy outputs into each 500_ChIP-seq_*/1.Data preprocessing/ folder",
    )
    parser.add_argument(
        "--zenodo-dir", type=Path, default=None,
        help=(
            "Override the intermediate scRNA-Seq directory. "
            "Use this to point at 02_beeline_preprocess.R output: "
            "--zenodo-dir zenodo_style  "
            "(expects sub-folders hESC/, mESC/, mHSC-GM/ each with "
            "ExpressionData.csv and GeneOrdering.csv)"
        ),
    )
    parser.add_argument(
        "--networks-dir", type=Path, default=None,
        help=(
            "Override the BEELINE-Networks root directory. "
            "Default expects the double-nested layout "
            "BEELINE-Networks/BEELINE-Networks/. "
            "Use --networks-dir BEELINE-Networks/BEELINE-Networks if your "
            "extraction is already at that level, or "
            "--networks-dir BEELINE-Networks if it is single-level."
        ),
    )
    args = parser.parse_args()
    OUT_DIR = args.output_dir.resolve()

    _override_paths(args.zenodo_dir, args.networks_dir)

    num_genes_msg = LEGACY_NUM_GENES if args.legacy_benchmark else NUM_GENES
    print(
        "generateExpInputs pipeline  |  pVal=%s  |  mESC numGenes=%d"
        % (PVAL, num_genes_msg)
    )
    if args.legacy_benchmark:
        print("Legacy benchmark mode enabled for mESC")
    print("Output directory: %s" % OUT_DIR)

    missing = []
    for p in [
        GEN_SCRIPT,
        ZENODO / "hESC" / "ExpressionData.csv",
        ZENODO / "hESC" / "GeneOrdering.csv",
        ZENODO / "mESC" / "ExpressionData.csv",
        ZENODO / "mESC" / "GeneOrdering.csv",
        ZENODO / "mHSC-GM" / "ExpressionData.csv",
        ZENODO / "mHSC-GM" / "GeneOrdering.csv",
        NETWORKS / "human-tfs.csv",
        NETWORKS / "mouse-tfs.csv",
        NETWORKS / "Networks" / "human" / "hESC-ChIP-seq-network.csv",
        NETWORKS / "Networks" / "mouse" / "mESC-ChIP-seq-network.csv",
        NETWORKS / "Networks" / "mouse" / "mHSC-ChIP-seq-network.csv",
    ]:
        if not p.exists():
            missing.append(str(p))

    if missing:
        print("\nERROR: the following required files are missing:")
        for f in missing:
            print("  ", f)
        sys.exit(1)

    run_hesc()
    run_mesc(legacy_benchmark=args.legacy_benchmark)
    run_mhsc_gm()

    if args.copy_to_project:
        project_dirs = {
            "500_ChIP-seq_hESC-ExpressionData.csv": SCRIPT_DIR.parent / "500_ChIP-seq_hESC" / "1.Data preprocessing",
            "500_ChIP-seq_hESC-network.csv": SCRIPT_DIR.parent / "500_ChIP-seq_hESC" / "1.Data preprocessing",
            "500_ChIP-seq_mESC-ExpressionData.csv": SCRIPT_DIR.parent / "500_ChIP-seq_mESC" / "1.Data preprocessing",
            "500_ChIP-seq_mESC-network.csv": SCRIPT_DIR.parent / "500_ChIP-seq_mESC" / "1.Data preprocessing",
            "500_ChIP-seq_mHSC-GM-ExpressionData.csv": SCRIPT_DIR.parent / "500_ChIP-seq_mHSC-GM" / "1.Data preprocessing",
            "500_ChIP-seq_mHSC-GM-network.csv": SCRIPT_DIR.parent / "500_ChIP-seq_mHSC-GM" / "1.Data preprocessing",
        }
        for name, dest_dir in project_dirs.items():
            src = OUT_DIR / name
            dest_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest_dir / name)
        print("\nCopied six files to project 1.Data preprocessing/ folders.")

    print("\n" + "=" * 60)
    print("All six output files generated successfully.")
    print("=" * 60)
    print()
    print("Expected dimensions:")
    print("  hESC    ExpressionData  ~910 genes  × 758 cells   | network ~4,526 edges")
    if args.legacy_benchmark:
        print("  mESC    ExpressionData  ~1,027 genes × 421 cells  | network ~24,346 edges  (legacy mode)")
    else:
        print("  mESC    ExpressionData  ~1,120 genes × 421 cells  | network ~29,613 edges  (2026 BEELINE script)")
        print("          Use --legacy-benchmark for ~1,027 genes without project reference CSVs.")
    print("  mHSC-GM ExpressionData  ~632 genes  × 889 cells   | network ~7,364 edges")
