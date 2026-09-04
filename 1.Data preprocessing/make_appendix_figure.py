"""Assemble a single publication-ready supplementary figure validating the
5x linear interpolation step in preprocess.m, from the already-computed
outputs in interpolation_validation_output/.

Panels
------
A. An example gene trajectory: the interpolant passes through every real
   observation (no synthetic values are invented between two neighbours).
B. Equivalence (TOST) forest plot for 9 gene-level properties: all changes
   fall inside the pre-specified equivalence zone.
C. Gene-gene co-expression is preserved after interpolation.
D. The correlation-vs-distance relationship along pseudotime is unchanged
   (matched real-cell-distance autocorrelation, original vs interpolated).

Usage
-----
    python "make_appendix_figure.py"
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from interpolation_hypothesis_test import (
    INTERP_FACTOR,
    build_pre_interpolation_matrix,
    linear_interpolate,
    upper_triangle,
)

HERE = Path(__file__).resolve().parent
VALIDATION_DIR = HERE.parent / "interpolation_validation_output"
OUT_DIR = HERE.parent / "response_to_reviewers"
OUTPUT_STEM = "FigS1_interpolation_validation"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PANEL_LABEL_KW = dict(fontsize=13, fontweight="bold", ha="left", va="top")


def panel_a(ax: plt.Axes, original: np.ndarray, interpolated: np.ndarray, genes: np.ndarray) -> None:
    n_show = 60
    n_cols = original.shape[1]
    start = max(0, (n_cols - n_show) // 3)
    window = original[:, start : start + n_show]
    # avoid genes with a long flat run of (near-)zero values inside the window
    non_degenerate = np.min(window, axis=1) > 0.5 * np.median(original[original > 0])
    candidates = np.where(non_degenerate)[0]
    pool = candidates if candidates.size else np.arange(original.shape[0])
    gene_idx = int(pool[np.argmax(window[pool].std(axis=1))])

    dense_x = np.linspace(1, n_cols, interpolated.shape[1])
    mask = (dense_x >= start + 1) & (dense_x <= start + n_show)
    ax.plot(dense_x[mask], interpolated[gene_idx][mask], "-", lw=1.3, color="#c0392b",
            label="linear interpolation (5x)", zorder=1)
    ax.plot(np.arange(start + 1, start + n_show + 1), original[gene_idx, start : start + n_show],
            "o", ms=4.5, color="#2c3e50", label="original observation", zorder=2)
    ax.set_xlabel("cell index along pseudotime")
    ax.set_ylabel("expression, 10\u00b7log(1+x)")
    ax.set_title(f"Interpolant passes through every observed value\n(gene {genes[gene_idx]})",
                 fontsize=9)
    ax.legend(frameon=False, fontsize=7.5, loc="best")


def panel_b(ax: plt.Axes, equivalence_csv: Path) -> None:
    table = pd.read_csv(equivalence_csv)
    sub = table[table["comparison"] == "interpolation"].copy()
    sub["std_delta"] = sub["mean_delta"] / (sub["margin"] / sub["margin_fraction"])
    sub["std_lo"] = sub["ci90_low"] / (sub["margin"] / sub["margin_fraction"])
    sub["std_hi"] = sub["ci90_high"] / (sub["margin"] / sub["margin_fraction"])
    sub = sub.iloc[::-1]
    y = np.arange(len(sub))
    margin_fraction = float(sub["margin_fraction"].iloc[0])
    ax.axvspan(-margin_fraction, margin_fraction, color="#2ecc71", alpha=0.15,
               label="equivalence zone")
    ax.errorbar(sub["std_delta"], y,
                xerr=[sub["std_delta"] - sub["std_lo"], sub["std_hi"] - sub["std_delta"]],
                fmt="o", ms=4, color="#2c3e50", capsize=3, lw=1.2)
    ax.axvline(0, color="#7f8c8d", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(sub["property_label"], fontsize=7.5)
    ax.set_xlabel("standardised change (units of between-gene SD), 90% CI", fontsize=8.5)
    ax.set_title("All 9 gene-level properties are\nstatistically equivalent (TOST)", fontsize=9)
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")


def panel_c(ax: plt.Axes, original: np.ndarray, interpolated: np.ndarray) -> None:
    v_ref = upper_triangle(np.corrcoef(original))
    v_cand = upper_triangle(np.corrcoef(interpolated))
    hb = ax.hexbin(v_ref, v_cand, gridsize=60, bins="log", cmap="viridis", mincnt=1)
    lim = [-1, 1]
    ax.plot(lim, lim, "--", lw=1, color="#e74c3c")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("gene-gene correlation (original)", fontsize=8.5)
    ax.set_ylabel("gene-gene correlation (interpolated)", fontsize=8.5)
    r = float(np.corrcoef(v_ref, v_cand)[0, 1])
    ax.set_title(f"Co-expression structure preserved\n(r = {r:.4f})", fontsize=9)
    cbar = plt.colorbar(hb, ax=ax, fraction=0.046, pad=0.04)
    cbar.ax.tick_params(labelsize=7)
    cbar.set_label("gene-pair count", fontsize=7.5)


def panel_d(ax: plt.Axes, ess: dict) -> None:
    acf = ess["acf_by_real_cell_lag"]
    lags = acf["lags"]
    ax.plot(lags, acf["original"], "o-", ms=5, color="#2c3e50",
            label="original (k cells apart)")
    ax.plot(lags, acf["interpolated_matched_distance"], "s--", ms=5, color="#c0392b",
            label=f"interpolated ({INTERP_FACTOR}k columns apart,\nsame real distance)")
    ax.set_xlabel("distance along pseudotime (real cells)", fontsize=8.5)
    ax.set_ylabel("pooled autocorrelation", fontsize=8.5)
    ax.set_title(
        "Correlation-distance relationship preserved\n"
        f"(max |diff| = {ess['autocorr_max_abs_diff_matched_distance']:.3f})",
        fontsize=9,
    )
    ax.legend(frameon=False, fontsize=7.5)


def main() -> None:
    csv_path = HERE / "500_ChIP-seq_hESC-ExpressionData.csv"
    print("rebuilding pre-interpolation matrix ...")
    original, genes, _ = build_pre_interpolation_matrix(csv_path)
    interpolated = linear_interpolate(original)

    summary = json.loads((VALIDATION_DIR / "summary.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.6))
    (ax_a, ax_b), (ax_c, ax_d) = axes

    panel_a(ax_a, original, interpolated, genes)
    panel_b(ax_b, VALIDATION_DIR / "equivalence_tests.csv")
    panel_c(ax_c, original, interpolated)
    panel_d(ax_d, summary["effective_sample_size"])

    for ax, label in zip([ax_a, ax_b, ax_c, ax_d], "ABCD"):
        ax.text(-0.14, 1.08, label, transform=ax.transAxes, **PANEL_LABEL_KW)

    fig.tight_layout()

    for ext in ("png", "eps", "pdf"):
        kwargs = {"dpi": 300, "facecolor": "white"} if ext == "png" else {"facecolor": "white"}
        fig.savefig(OUT_DIR / f"{OUTPUT_STEM}.{ext}",
                    format=ext, bbox_inches="tight", **kwargs)
    plt.close(fig)
    print(f"done -> {OUT_DIR / f'{OUTPUT_STEM}.png'}")


if __name__ == "__main__":
    main()
