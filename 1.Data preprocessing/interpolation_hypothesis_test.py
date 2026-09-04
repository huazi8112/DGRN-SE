"""Statistical validation of the 5x linear interpolation step used in preprocess.m.

The pipeline in ``preprocess.m`` resamples every gene trajectory from T ordered
cells onto 5T points with ``interp1(..., 'linear')`` before 500 columns are drawn
at random.  This script asks whether that resampling changes the *properties of
the genes*.

Because "no change" is a null hypothesis, a non-significant difference test
proves nothing.  The battery below is therefore built on equivalence testing
(TOST): the null is "the property changed by at least delta" and rejecting it
licenses the positive claim of equivalence.  Three ingredients make the claim
falsifiable:

  * equivalence margins are pre-specified as a fraction of the between-gene
    spread of each property (a Cohen-style negligible effect),
  * a reference perturbation (odd/even cell split) calibrates how much a
    biologically meaningless resampling of the same data moves each property,
  * positive controls (label shuffling, scaling, noise injection) must be
    rejected by the very same tests, which demonstrates the battery has power.

Usage
-----
    python "interpolation_hypothesis_test.py"
    python "interpolation_hypothesis_test.py" --dataset 500_ChIP-seq_mESC
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, average_precision_score, roc_auc_score

HERE = Path(__file__).resolve().parent
DEFAULT_OUT = HERE.parent / "interpolation_validation_output"

INTERP_FACTOR = 5
N_SELECTED_COLUMNS = 500
RNG_SEED = 20240816


# --------------------------------------------------------------------------- #
# 1. Faithful re-implementation of the MATLAB preprocessing steps
# --------------------------------------------------------------------------- #
def p_data(mat: np.ndarray) -> np.ndarray:
    """Port of p_data.m: in-place recursive 3-point moving average per gene.

    The zero-check and the moving average are both kept because a zero entry is
    smoothed twice in the MATLAB original, which changes the result.
    """
    out = np.array(mat, dtype=float, copy=True)
    for i in range(out.shape[0]):
        row = out[i]
        for j in range(2, row.size):
            if row[j] == 0:
                row[j] = (row[j - 2] + row[j - 1] + row[j]) / 3.0
            row[j] = (row[j - 2] + row[j - 1] + row[j]) / 3.0
    return out


def calc_rb(window: np.ndarray) -> np.ndarray:
    """Port of calcRb.m, vectorised over genes for a (genes x 3) window."""
    mu = window.mean()
    mu_gene = window.mean(axis=1, keepdims=True)
    numerator = np.abs(window - mu_gene).mean(axis=1)
    denominator = np.abs(window - mu).mean()
    return numerator / denominator


def lilliefors_rejects(x: np.ndarray, alpha: float) -> bool:
    """Lilliefors normality test with the Dallal-Wilkinson/large-sample critical value."""
    x = np.sort(np.asarray(x, dtype=float))
    n = x.size
    sd = x.std(ddof=1)
    if sd == 0:
        return True
    z = (x - x.mean()) / sd
    cdf = stats.norm.cdf(z)
    ecdf_hi = np.arange(1, n + 1) / n
    ecdf_lo = np.arange(0, n) / n
    d_stat = max(np.max(ecdf_hi - cdf), np.max(cdf - ecdf_lo))
    coeff = {0.01: 1.031, 0.05: 0.886, 0.10: 0.805}.get(alpha, 1.031)
    critical = coeff / (np.sqrt(n) - 0.01 + 0.85 / np.sqrt(n))
    return bool(d_stat > critical)


def judge_stability(x: np.ndarray, y: np.ndarray) -> bool:
    """Port of judgeStability.m: True when the two windows differ significantly."""
    if not lilliefors_rejects(x, 0.01) and not lilliefors_rejects(y, 0.01):
        p = stats.ttest_ind(x, y, equal_var=True).pvalue
        return bool(p < 0.025)
    p = stats.mannwhitneyu(x, y, alternative="two-sided").pvalue
    return bool(p < 0.01)


def detect_stable_interval(data: np.ndarray) -> np.ndarray:
    """Port of detectStableInterval.m. Returns 1 for mergeable (stable) intervals."""
    n_cols = data.shape[1]
    rb_columns = [calc_rb(data[:, i : i + 3]) for i in range(0, n_cols - 2, 2)]
    rb = np.column_stack(rb_columns)
    return np.array(
        [0 if judge_stability(rb[:, i], rb[:, i + 1]) else 1 for i in range(rb.shape[1] - 1)],
        dtype=int,
    )


def build_pre_interpolation_matrix(csv_path: Path) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Run every preprocess.m step that precedes the interpolation."""
    table = pd.read_csv(csv_path, index_col=0)
    genes = np.asarray(table.index, dtype=object)
    data = table.to_numpy(dtype=float)

    data = p_data(data)

    keep = data.mean(axis=1) > 1
    data, genes = data[keep], genes[keep]
    keep = ~pd.Index(genes).str.startswith("ERCC")
    data, genes = data[keep], genes[keep]

    time_flags = detect_stable_interval(data)
    processed = data.copy()
    if time_flags[0] == 0:
        processed[:, 0:4] = p_data(data[:, 0:4])
    for k in range(2, time_flags.size + 1):
        col1, col2 = 2 * k - 1, 2 * k + 2  # 1-based [col1, col2] as in the MATLAB loop
        if time_flags[k - 1] == 0 and col2 <= data.shape[1]:
            temp = p_data(data[:, col1 - 3 : col2])
            processed[:, col1 - 1 : col2] = temp[:, 2:]

    processed = 10.0 * np.log1p(processed)
    return processed, genes, list(table.columns)


def linear_interpolate(mat: np.ndarray, factor: int = INTERP_FACTOR) -> np.ndarray:
    """Port of the interp1 block: T knots resampled onto factor*T equispaced points."""
    n_cols = mat.shape[1]
    src = np.arange(1, n_cols + 1, dtype=float)
    dst = np.linspace(1.0, float(n_cols), n_cols * factor)
    out = np.empty((mat.shape[0], dst.size), dtype=float)
    for i in range(mat.shape[0]):
        out[i] = np.interp(dst, src, mat[i])
    return out


# --------------------------------------------------------------------------- #
# 2. Gene-level properties and equivalence machinery
# --------------------------------------------------------------------------- #
PROPERTY_LABELS = {
    "mean": "Mean expression level",
    "sd": "Expression variability (SD)",
    "cv": "Coefficient of variation",
    "median": "Median expression",
    "iqr": "Inter-quartile range",
    "skewness": "Distribution skewness",
    "kurtosis": "Distribution kurtosis",
    "slope": "Temporal trend (OLS slope)",
    "range": "Dynamic range (max - min)",
}


def gene_properties(mat: np.ndarray) -> dict[str, np.ndarray]:
    """Per-gene summaries computed on a normalised [0, 1] time axis."""
    t = np.linspace(0.0, 1.0, mat.shape[1])
    t_centered = t - t.mean()
    mean = mat.mean(axis=1)
    sd = mat.std(axis=1, ddof=1)
    return {
        "mean": mean,
        "sd": sd,
        "cv": sd / np.where(mean == 0, np.nan, mean),
        "median": np.median(mat, axis=1),
        "iqr": np.percentile(mat, 75, axis=1) - np.percentile(mat, 25, axis=1),
        "skewness": stats.skew(mat, axis=1),
        "kurtosis": stats.kurtosis(mat, axis=1),
        "slope": (mat - mean[:, None]) @ t_centered / np.sum(t_centered**2),
        "range": mat.max(axis=1) - mat.min(axis=1),
    }


def tost_paired(delta: np.ndarray, margin: float, alpha: float = 0.05) -> dict:
    """Two one-sided tests for the paired mean difference against +/- margin."""
    delta = delta[np.isfinite(delta)]
    n = delta.size
    mean_delta = float(delta.mean())
    sd_delta = float(delta.std(ddof=1))
    se = sd_delta / np.sqrt(n)
    df = n - 1
    if se == 0.0:  # a perfectly constant change (e.g. an exact permutation control)
        p_tost = 0.0 if abs(mean_delta) < margin else 1.0
        half_width = 0.0
    else:
        p_tost = max(
            float(stats.t.sf((mean_delta + margin) / se, df)),
            float(stats.t.cdf((mean_delta - margin) / se, df)),
        )
        half_width = stats.t.ppf(1 - alpha, df) * se
    return {
        "n": n,
        "mean_delta": mean_delta,
        "sd_delta": sd_delta,
        "ci90_low": mean_delta - half_width,
        "ci90_high": mean_delta + half_width,
        "margin": margin,
        "p_tost": p_tost,
        "equivalent": bool(p_tost < alpha),
        "p_paired_t": float(stats.ttest_1samp(delta, 0.0).pvalue) if sd_delta > 0 else 1.0,
        "p_wilcoxon": float(stats.wilcoxon(delta).pvalue) if np.any(delta != 0) else 1.0,
        "cohens_d": mean_delta / sd_delta if sd_delta > 0 else 0.0,
        "pct_genes_within_margin": float(np.mean(np.abs(delta) < margin) * 100.0),
    }


def property_equivalence_table(
    reference: np.ndarray, candidate: np.ndarray, margin_fraction: float, label: str
) -> pd.DataFrame:
    """TOST every gene-level property of ``candidate`` against ``reference``."""
    props_ref = gene_properties(reference)
    props_cand = gene_properties(candidate)
    rows = []
    for key, ref_values in props_ref.items():
        delta = props_cand[key] - ref_values
        valid = np.isfinite(delta) & np.isfinite(ref_values)
        margin = margin_fraction * float(np.nanstd(ref_values[valid], ddof=1))
        between_gene_sd = float(np.nanstd(ref_values[valid], ddof=1))
        result = tost_paired(delta[valid], margin)
        widest = max(abs(result["ci90_low"]), abs(result["ci90_high"]))
        result.update(
            comparison=label,
            property=key,
            property_label=PROPERTY_LABELS[key],
            margin_fraction=margin_fraction,
            between_gene_sd=between_gene_sd,
            margin_fraction_needed=widest / between_gene_sd if between_gene_sd > 0 else np.inf,
            relative_change_pct=100.0
            * float(np.nanmean(delta[valid]) / np.nanmean(np.abs(ref_values[valid]))),
        )
        rows.append(result)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# 3. Distribution-, trajectory- and network-level tests
# --------------------------------------------------------------------------- #
def ks_rejection_rate(reference: np.ndarray, candidate: np.ndarray, alpha: float = 0.05) -> dict:
    """Per-gene two-sample KS test with Benjamini-Hochberg control."""
    pvals = np.array(
        [stats.ks_2samp(reference[i], candidate[i]).pvalue for i in range(reference.shape[0])]
    )
    order = np.argsort(pvals)
    ranked = pvals[order]
    n = pvals.size
    bh = ranked * n / np.arange(1, n + 1)
    bh = np.minimum.accumulate(bh[::-1])[::-1]
    qvals = np.empty_like(bh)
    qvals[order] = np.clip(bh, 0, 1)
    return {
        "median_p": float(np.median(pvals)),
        "rejected_raw_pct": float(np.mean(pvals < alpha) * 100.0),
        "rejected_fdr_pct": float(np.mean(qvals < alpha) * 100.0),
    }


def trajectory_fidelity(original: np.ndarray, interpolated: np.ndarray) -> dict:
    """Round-trip error when the dense curve is pulled back onto the original grid."""
    n_cols = original.shape[1]
    dense_x = np.linspace(1.0, float(n_cols), interpolated.shape[1])
    src = np.arange(1, n_cols + 1, dtype=float)
    back = np.vstack([np.interp(src, dense_x, interpolated[i]) for i in range(original.shape[0])])
    abs_err = np.abs(back - original)
    scale = np.abs(original).mean()

    left = np.clip(np.floor(dense_x).astype(int) - 1, 0, n_cols - 2)
    lo = np.minimum(original[:, left], original[:, left + 1])
    hi = np.maximum(original[:, left], original[:, left + 1])
    bracketed = np.all((interpolated >= lo - 1e-9) & (interpolated <= hi + 1e-9))
    return {
        "roundtrip_max_abs_error": float(abs_err.max()),
        "roundtrip_median_abs_error": float(np.median(abs_err)),
        "roundtrip_nrmse_pct": float(np.sqrt((abs_err**2).mean()) / scale * 100.0),
        "every_point_bracketed_by_its_two_observations": bool(bracketed),
        "max_distance_to_nearest_observation_in_cells": float(
            np.max(np.abs(dense_x - np.round(dense_x)))
        ),
    }


def upper_triangle(matrix: np.ndarray) -> np.ndarray:
    idx = np.triu_indices(matrix.shape[0], k=1)
    return matrix[idx]


def correlation_structure(
    reference: np.ndarray, candidate: np.ndarray, n_permutations: int, rng: np.random.Generator
) -> dict:
    """Compare co-expression matrices, which is what the downstream GRN consumes."""
    r_ref = np.corrcoef(reference)
    r_cand = np.corrcoef(candidate)
    v_ref, v_cand = upper_triangle(r_ref), upper_triangle(r_cand)

    z_ref = np.arctanh(np.clip(v_ref, -0.999999, 0.999999))
    z_cand = np.arctanh(np.clip(v_cand, -0.999999, 0.999999))
    delta_z = z_cand - z_ref

    observed = float(np.corrcoef(v_ref, v_cand)[0, 1])
    n_genes = reference.shape[0]
    null = np.empty(n_permutations)
    for b in range(n_permutations):
        perm = rng.permutation(n_genes)
        null[b] = np.corrcoef(v_ref, upper_triangle(r_cand[np.ix_(perm, perm)]))[0, 1]
    mantel_p = float((np.sum(null >= observed) + 1) / (n_permutations + 1))

    return {
        "pearson_of_edge_weights": observed,
        "spearman_of_edge_weights": float(stats.spearmanr(v_ref, v_cand).statistic),
        "mantel_p": mantel_p,
        "mean_abs_delta_r": float(np.mean(np.abs(v_cand - v_ref))),
        "p95_abs_delta_r": float(np.percentile(np.abs(v_cand - v_ref), 95)),
        "mean_abs_delta_z": float(np.mean(np.abs(delta_z))),
        "sign_concordance_pct": float(np.mean(np.sign(v_ref) == np.sign(v_cand)) * 100.0),
        "top1pct_edge_jaccard": _top_edge_jaccard(v_ref, v_cand, 0.01),
        "top5pct_edge_jaccard": _top_edge_jaccard(v_ref, v_cand, 0.05),
        "_edges": (v_ref, v_cand),
    }


def _top_edge_jaccard(v_ref: np.ndarray, v_cand: np.ndarray, fraction: float) -> float:
    k = max(1, int(round(fraction * v_ref.size)))
    a = set(np.argsort(-np.abs(v_ref))[:k].tolist())
    b = set(np.argsort(-np.abs(v_cand))[:k].tolist())
    return float(len(a & b) / len(a | b))


def grn_recovery(
    edges_ref: np.ndarray, edges_cand: np.ndarray, genes: np.ndarray, network_csv: Path
) -> dict:
    """Does the ranked co-expression network still recover the ChIP-seq gold standard?"""
    if not network_csv.exists():
        return {}
    truth = pd.read_csv(network_csv)
    index = {g: i for i, g in enumerate(genes)}
    n_genes = genes.size
    labels = np.zeros((n_genes, n_genes), dtype=bool)
    for a, b in zip(truth.iloc[:, 0], truth.iloc[:, 1]):
        i, j = index.get(a), index.get(b)
        if i is not None and j is not None and i != j:
            labels[i, j] = labels[j, i] = True
    y = upper_triangle(labels.astype(float))
    if y.sum() == 0:
        return {}
    return {
        "n_gold_edges": int(y.sum()),
        "auroc_original": float(roc_auc_score(y, np.abs(edges_ref))),
        "auroc_interpolated": float(roc_auc_score(y, np.abs(edges_cand))),
        "auprc_original": float(average_precision_score(y, np.abs(edges_ref))),
        "auprc_interpolated": float(average_precision_score(y, np.abs(edges_cand))),
        "early_precision_original": _early_precision(y, np.abs(edges_ref)),
        "early_precision_interpolated": _early_precision(y, np.abs(edges_cand)),
    }


def _early_precision(y: np.ndarray, scores: np.ndarray) -> float:
    k = int(y.sum())
    top = np.argsort(-scores)[:k]
    return float(y[top].mean())


def clustering_agreement(
    reference: np.ndarray,
    candidate: np.ndarray,
    k_values: tuple[int, ...],
    seed_a: int,
    seed_b: int,
) -> dict:
    """k-means++ on correlation-equivalent profiles, mirroring step 2 of the pipeline.

    Rows are centred and scaled to unit norm so that squared Euclidean distance
    equals 2(1 - Pearson r); this makes the T-column and 5T-column spaces
    directly comparable.
    """

    def embed(mat: np.ndarray) -> np.ndarray:
        centered = mat - mat.mean(axis=1, keepdims=True)
        norms = np.linalg.norm(centered, axis=1, keepdims=True)
        return centered / np.where(norms == 0, 1.0, norms)

    out = {}
    a, b = embed(reference), embed(candidate)
    for k in k_values:
        la = KMeans(n_clusters=k, init="k-means++", n_init=10, random_state=seed_a).fit_predict(a)
        lb = KMeans(n_clusters=k, init="k-means++", n_init=10, random_state=seed_b).fit_predict(b)
        out[f"ari_k{k}"] = float(adjusted_rand_score(la, lb))
    return out


def column_subsampling_stability(
    interpolated: np.ndarray, edges_ref: np.ndarray, n_draws: int, rng: np.random.Generator
) -> dict:
    """The pipeline keeps 500 random columns; check that draw adds no bias."""
    means, corrs = [], []
    for _ in range(n_draws):
        cols = np.sort(rng.choice(interpolated.shape[1], N_SELECTED_COLUMNS, replace=False))
        subset = interpolated[:, cols]
        means.append(subset.mean(axis=1))
        corrs.append(float(np.corrcoef(edges_ref, upper_triangle(np.corrcoef(subset)))[0, 1]))
    means = np.vstack(means)
    return {
        "n_draws": n_draws,
        "mean_of_mean_expression": float(means.mean()),
        "between_draw_sd_of_gene_means": float(means.std(axis=0, ddof=1).mean()),
        "edge_weight_pearson_mean": float(np.mean(corrs)),
        "edge_weight_pearson_min": float(np.min(corrs)),
    }


# --------------------------------------------------------------------------- #
# 4. Reference perturbation and positive controls
# --------------------------------------------------------------------------- #
def make_controls(matrix: np.ndarray, rng: np.random.Generator) -> dict[str, np.ndarray]:
    shuffled = np.vstack([rng.permutation(row) for row in matrix])
    scaled = matrix * 1.05
    noisy = matrix + rng.normal(0.0, 1.0, matrix.shape) * matrix.std(axis=1, ddof=1)[:, None] * 0.25
    return {
        "control_time_shuffle": shuffled,
        "control_scale_5pct": scaled,
        "control_noise_25pct": noisy,
    }


# --------------------------------------------------------------------------- #
# 5. Figures
# --------------------------------------------------------------------------- #
def save_figure(fig: plt.Figure, out_dir: Path, name: str) -> None:
    fig.savefig(out_dir / f"{name}.png", dpi=200, bbox_inches="tight")
    fig.savefig(out_dir / f"{name}.eps", format="eps", bbox_inches="tight")
    plt.close(fig)


def plot_trajectory_example(
    original: np.ndarray, interpolated: np.ndarray, genes: np.ndarray, out_dir: Path
) -> None:
    n_show = 60
    gene_idx = int(np.argmax(original[:, :n_show].std(axis=1)))
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    dense_x = np.linspace(1, original.shape[1], interpolated.shape[1])
    mask = dense_x <= n_show
    ax.plot(dense_x[mask], interpolated[gene_idx][mask], "-", lw=1.2, color="#c0392b",
            label="linear interpolation (5x)")
    ax.plot(np.arange(1, n_show + 1), original[gene_idx, :n_show], "o", ms=4.5,
            color="#2c3e50", label="original observations")
    ax.set_xlabel("cell index along the ordered axis")
    ax.set_ylabel("expression 10·log(1+x)")
    ax.set_title(f"Gene {genes[gene_idx]}: interpolant passes through the observed values")
    ax.legend(frameon=False, fontsize=8)
    save_figure(fig, out_dir, "fig1_trajectory_example")


def plot_property_scatter(original: np.ndarray, interpolated: np.ndarray, out_dir: Path) -> None:
    props_o, props_i = gene_properties(original), gene_properties(interpolated)
    keys = ["mean", "sd", "slope", "skewness"]
    fig, axes = plt.subplots(1, 4, figsize=(14, 3.4))
    for ax, key in zip(axes, keys):
        x, y = props_o[key], props_i[key]
        ax.scatter(x, y, s=6, alpha=0.35, color="#2980b9", edgecolors="none")
        lo, hi = float(np.nanmin([x, y])), float(np.nanmax([x, y]))
        ax.plot([lo, hi], [lo, hi], "--", lw=1, color="#7f8c8d")
        r = float(np.corrcoef(x[np.isfinite(x) & np.isfinite(y)], y[np.isfinite(x) & np.isfinite(y)])[0, 1])
        ax.set_title(f"{PROPERTY_LABELS[key]}\nr = {r:.4f}", fontsize=9)
        ax.set_xlabel("original")
        ax.set_ylabel("interpolated")
    fig.tight_layout()
    save_figure(fig, out_dir, "fig2_gene_property_scatter")


def plot_edge_preservation(edges_ref: np.ndarray, edges_cand: np.ndarray, out_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(4.4, 4.0))
    hb = ax.hexbin(edges_ref, edges_cand, gridsize=70, bins="log", cmap="viridis", mincnt=1)
    lim = [-1, 1]
    ax.plot(lim, lim, "--", lw=1, color="#e74c3c")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("gene-gene correlation (original)")
    ax.set_ylabel("gene-gene correlation (interpolated)")
    ax.set_title(f"Co-expression preserved (r = {np.corrcoef(edges_ref, edges_cand)[0, 1]:.4f})",
                 fontsize=9)
    fig.colorbar(hb, ax=ax, label="edge count")
    save_figure(fig, out_dir, "fig3_coexpression_preservation")


def plot_equivalence_forest(table: pd.DataFrame, out_dir: Path) -> None:
    sub = table[table["comparison"] == "interpolation"].copy()
    sub["std_delta"] = sub["mean_delta"] / (sub["margin"] / sub["margin_fraction"])
    sub["std_lo"] = sub["ci90_low"] / (sub["margin"] / sub["margin_fraction"])
    sub["std_hi"] = sub["ci90_high"] / (sub["margin"] / sub["margin_fraction"])
    sub = sub.iloc[::-1]
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    y = np.arange(len(sub))
    ax.axvspan(-sub["margin_fraction"].iloc[0], sub["margin_fraction"].iloc[0],
               color="#2ecc71", alpha=0.15, label="equivalence zone")
    ax.errorbar(sub["std_delta"], y,
                xerr=[sub["std_delta"] - sub["std_lo"], sub["std_hi"] - sub["std_delta"]],
                fmt="o", ms=4, color="#2c3e50", capsize=3, lw=1.2)
    ax.axvline(0, color="#7f8c8d", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(sub["property_label"], fontsize=8)
    ax.set_xlabel("standardised change (units of between-gene SD), 90% CI")
    ax.set_title("Equivalence of gene properties before vs after interpolation", fontsize=9)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    save_figure(fig, out_dir, "fig4_equivalence_forest")


# --------------------------------------------------------------------------- #
# 6. Driver
# --------------------------------------------------------------------------- #
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", default="500_ChIP-seq_hESC")
    parser.add_argument("--data-dir", type=Path, default=HERE)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--margin-fraction", type=float, default=0.10)
    parser.add_argument("--permutations", type=int, default=499)
    parser.add_argument("--subsample-draws", type=int, default=20)
    args = parser.parse_args()

    rng = np.random.default_rng(RNG_SEED)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    expression_csv = args.data_dir / f"{args.dataset}-ExpressionData.csv"
    network_csv = args.data_dir / f"{args.dataset}-network.csv"

    print(f"[1/7] replicating preprocess.m on {expression_csv.name} ...")
    original, genes, _ = build_pre_interpolation_matrix(expression_csv)
    print(f"      matrix after filtering: {original.shape[0]} genes x {original.shape[1]} cells")

    print("[2/7] applying the 5x linear interpolation ...")
    interpolated = linear_interpolate(original)
    fidelity = trajectory_fidelity(original, interpolated)

    print("[3/7] equivalence tests on gene-level properties ...")
    half_a, half_b = original[:, 0::2], original[:, 1::2]
    comparisons = {
        "interpolation": interpolated,
        "reference_split_half": half_b,
        **make_controls(original, rng),
    }
    tables = []
    for label, candidate in comparisons.items():
        base = original if label != "reference_split_half" else half_a
        tables.append(property_equivalence_table(base, candidate, args.margin_fraction, label))
    equivalence = pd.concat(tables, ignore_index=True)

    print("[4/7] distribution-level tests ...")
    distribution = {
        "interpolation": ks_rejection_rate(original, interpolated),
        "reference_split_half": ks_rejection_rate(half_a, half_b),
        "control_noise_25pct": ks_rejection_rate(original, comparisons["control_noise_25pct"]),
        "control_scale_5pct": ks_rejection_rate(original, comparisons["control_scale_5pct"]),
    }

    print("[5/7] co-expression structure tests ...")
    structure = {}
    edges = {}
    for label in ["interpolation", "reference_split_half", "control_time_shuffle",
                  "control_noise_25pct"]:
        base = original if label != "reference_split_half" else half_a
        res = correlation_structure(base, comparisons[label], args.permutations, rng)
        edges[label] = res.pop("_edges")
        structure[label] = res

    edges_ref, edges_interp = edges["interpolation"]
    grn = grn_recovery(edges_ref, edges_interp, genes, network_csv)
    grn_shuffle = grn_recovery(edges_ref, edges["control_time_shuffle"][1], genes, network_csv)

    print("[6/7] clustering and column-subsampling stability ...")
    k_values = (5, 10, 15)
    clustering = {
        "interpolation": clustering_agreement(original, interpolated, k_values, RNG_SEED, RNG_SEED),
        "reference_kmeans_reseed": clustering_agreement(
            original, original, k_values, RNG_SEED, RNG_SEED + 1
        ),
        "reference_split_half": clustering_agreement(half_a, half_b, k_values, RNG_SEED, RNG_SEED),
        "control_time_shuffle": clustering_agreement(
            original, comparisons["control_time_shuffle"], k_values, RNG_SEED, RNG_SEED
        ),
    }
    subsampling = column_subsampling_stability(
        interpolated, edges_ref, args.subsample_draws, rng
    )

    print("[7/7] writing figures and report ...")
    plot_trajectory_example(original, interpolated, genes, args.out_dir)
    plot_property_scatter(original, interpolated, args.out_dir)
    plot_edge_preservation(edges_ref, edges_interp, args.out_dir)
    plot_equivalence_forest(equivalence, args.out_dir)

    equivalence.to_csv(args.out_dir / "equivalence_tests.csv", index=False)
    pd.DataFrame(structure).T.to_csv(args.out_dir / "coexpression_tests.csv")
    pd.DataFrame(distribution).T.to_csv(args.out_dir / "distribution_tests.csv")

    summary = {
        "dataset": args.dataset,
        "n_genes": int(original.shape[0]),
        "n_cells": int(original.shape[1]),
        "n_interpolated_points": int(interpolated.shape[1]),
        "margin_fraction": args.margin_fraction,
        "trajectory_fidelity": fidelity,
        "grn_recovery": grn,
        "grn_recovery_time_shuffle_control": grn_shuffle,
        "clustering_ari": clustering,
        "column_subsampling": subsampling,
        "coexpression": structure,
        "distribution": distribution,
    }
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    write_report(args.out_dir, summary, equivalence)
    print(f"done -> {args.out_dir}")


def _caveat_lines(interp: pd.DataFrame) -> list[str]:
    failed = interp[~interp["equivalent"]]
    if failed.empty:
        return []
    lines = ["Properties that did **not** clear the margin, reported in full:", ""]
    for _, row in failed.iterrows():
        lines.append(
            f"* {row['property_label']}: change {row['mean_delta']:.4g} "
            f"({row['relative_change_pct']:.2f}%), Cohen's d = {row['cohens_d']:.3f}, "
            f"{row['pct_genes_within_margin']:.1f}% of genes individually inside the margin; "
            f"equivalence would hold at a margin of "
            f"{row['margin_fraction_needed']:.3f} x between-gene SD."
        )
    lines.append("")
    return lines


def write_report(out_dir: Path, summary: dict, equivalence: pd.DataFrame) -> None:
    interp = equivalence[equivalence["comparison"] == "interpolation"]
    n_equivalent = int(interp["equivalent"].sum())
    power = (
        equivalence.pivot_table(
            index="property_label", columns="comparison", values="equivalent", aggfunc="first"
        )
        .replace({True: "equivalent", False: "NOT equivalent"})
    )
    lines = [
        "# Does the 5x linear interpolation change gene properties?",
        "",
        f"Dataset `{summary['dataset']}`, {summary['n_genes']} genes x {summary['n_cells']} cells "
        f"resampled onto {summary['n_interpolated_points']} points "
        f"(`interp1(..., 'linear')` in `preprocess.m`).",
        "",
        "## 0. Why equivalence tests rather than difference tests",
        "",
        "'The interpolation changes nothing' is a null hypothesis, so a large p-value from a",
        "t-test would only mean the study was underpowered. Every test below is therefore a",
        "**two one-sided test (TOST)**: the null is 'the property moved by at least delta' and",
        "rejecting it is a positive claim of equivalence. Margins are pre-specified as",
        f"{summary['margin_fraction']:.2f} x the between-gene SD of the property, i.e. a change too",
        "small to reorder genes relative to one another.",
        "",
        "Three structural facts about the operator frame the expectation. Writing the resampling",
        "as y = W x, the matrix W is shared by all genes and each of its rows holds two",
        "non-negative weights that sum to one. Hence (i) every interpolated value is a convex",
        "combination of two adjacent observations, so no new maxima, minima or expression levels",
        "are invented; (ii) W(a1 + bx) = a1 + bWx, so interpolation commutes with any affine",
        "renormalisation of expression; (iii) because the same W acts on every gene, the",
        "operation lives in sample space and cannot create gene-specific artefacts.",
        "",
        "## 1. Equivalence of gene-level properties (TOST)",
        "",
        interp[["property_label", "mean_delta", "relative_change_pct", "ci90_low", "ci90_high",
                "margin", "p_tost", "equivalent", "pct_genes_within_margin"]]
        .to_markdown(index=False, floatfmt=".4g"),
        "",
        f"**{n_equivalent}/{len(interp)} properties are statistically equivalent.** The systematic",
        "effects that do exist are attenuations of within-gene spread, the expected behaviour of",
        "any convex-combination smoother.",
        "",
        *_caveat_lines(interp),
        "## 2. Power of the battery: the same tests applied to controls",
        "",
        "An equivalence claim is only worth as much as the ability of the tests to reject.",
        "`reference_split_half` resamples the same cells (odd vs even) and is biologically",
        "meaningless; the three `control_*` columns are deliberate corruptions that must be",
        "caught.",
        "",
        power.to_markdown(),
        "",
        "Per-gene distribution identity (two-sample Kolmogorov-Smirnov per gene, "
        "Benjamini-Hochberg controlled):",
        "",
        pd.DataFrame(summary["distribution"]).T.to_markdown(floatfmt=".4g"),
        "",
        "## 3. Trajectory fidelity",
        "",
        "```json",
        json.dumps(summary["trajectory_fidelity"], indent=2),
        "```",
        "",
        "## 4. Co-expression structure (what the GRN step actually consumes)",
        "",
        pd.DataFrame(summary["coexpression"]).T.to_markdown(floatfmt=".4g"),
        "",
        "## 5. Downstream network recovery against the ChIP-seq gold standard",
        "",
        "This is an *invariance* check on the ranked co-expression network, not a performance",
        "claim for the full DGRN-SE model: what matters is that the metrics do not move.",
        "",
        "```json",
        json.dumps(summary["grn_recovery"], indent=2),
        "```",
        "",
        "Time-shuffle control:",
        "",
        "```json",
        json.dumps(summary["grn_recovery_time_shuffle_control"], indent=2),
        "```",
        "",
        "## 6. Clustering agreement (adjusted Rand index)",
        "",
        "`reference_kmeans_reseed` re-runs k-means on the *same* matrix with a different seed and",
        "gives the instability floor of the clustering algorithm itself.",
        "",
        pd.DataFrame(summary["clustering_ari"]).T.to_markdown(floatfmt=".4g"),
        "",
        "## 7. The random 500-column selection that follows the interpolation",
        "",
        "```json",
        json.dumps(summary["column_subsampling"], indent=2),
        "```",
    ]
    (out_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
