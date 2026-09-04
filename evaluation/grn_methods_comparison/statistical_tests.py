"""Statistical significance testing for the GRN method benchmark.

Addresses the reviewer concern that performance comparisons rely on
single-point estimates. For every (dataset, K) group this script reports:

  1. Descriptive statistics   - mean, SD, 95% CI over the 10 fixed-seed runs
  2. Paired comparisons       - GCN vs each baseline on seed-matched runs,
                                paired t-test + Wilcoxon signed-rank,
                                mean difference with 95% CI, Cohen's d_z
  3. Multiplicity control     - Holm-Bonferroni within each (group, metric)
                                family of 3 comparisons, plus Benjamini-Hochberg
                                FDR across the whole study
  4. Omnibus across datasets  - Friedman test over all groups per metric,
                                average ranks, Nemenyi critical difference,
                                and pairwise Wilcoxon-Holm post-hoc

Runs are matched by random seed, not by row order, because the per-method
CSV files are not written in a consistent order. When the seed sets of two
methods do not overlap the comparison falls back to unpaired tests
(Welch t-test + Mann-Whitney U) and is flagged in the output.

Outputs are written to stats/ next to this script.
"""

from __future__ import annotations

import os
import warnings

import numpy as np
import pandas as pd
from scipy import stats

BASE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE, "stats")

METRICS = ["AUROC", "AUPRC", "EPR", "AUPR_ratio"]
METRIC_LABELS = {"AUROC": "AUROC", "AUPRC": "AUPRC", "EPR": "EPR", "AUPR_ratio": "AUPR-ratio"}
REFERENCE = "GCN"
BASELINES = ["DEEPSEM", "PPCOR", "PIDC"]
ALL_METHODS = [REFERENCE] + BASELINES
ALPHA = 0.05

# (display name, results folder relative to BASE, file-name prefix, in_paper_figure)
# The paper figure (plot_methods_comparison.py) reports nine groups. hESC K3 is
# carried along as a supplementary group: it is analysed and reported per group
# but kept out of the across-dataset omnibus so the omnibus matches the figure.
GROUPS = [
    ("hESC K1", "results", "hESC_k1", True),
    ("hESC K5", os.path.join("k5-hESC-925", "results"), "hESC_k5", True),
    ("hESC K7", os.path.join("k2-hESC-922", "results"), "hESC_k7", True),
    ("mESC K2", os.path.join("k2-hESC-922", "results"), "mESC_k2", True),
    ("mESC K4", os.path.join("k2-hESC-922", "results"), "mESC_k4", True),
    ("mESC K6", os.path.join("k2-hESC-922", "results"), "mESC_k6", True),
    ("GM K3", os.path.join("k2-hESC-922", "results"), "GM-318_k3", True),
    ("GM K4", os.path.join("k2-hESC-922", "results"), "GM-318_k4", True),
    ("GM K5", os.path.join("k2-hESC-922", "results"), "GM-318_k5", True),
    ("hESC K3", "results", "hESC_k3", False),
]
PAPER_GROUPS = [g for g, _, _, in_paper in GROUPS if in_paper]

# Studentized range statistic / sqrt(2) at alpha = 0.05, indexed by number of
# methods being compared (Demsar 2006, Table 5).
NEMENYI_Q05 = {2: 1.960, 3: 2.343, 4: 2.569, 5: 2.728, 6: 2.850, 7: 2.949, 8: 3.031, 9: 3.102, 10: 3.164}


def load_group(folder: str, prefix: str) -> dict[str, pd.DataFrame]:
    """Return {METHOD: dataframe indexed by seed} for one (dataset, K) group."""
    out = {}
    for method in ALL_METHODS:
        path = os.path.join(BASE, folder, f"{prefix}_{method.lower()}_fixed_runs.csv")
        if not os.path.exists(path):
            continue
        df = pd.read_csv(path)
        df["seed"] = df["seed"].astype(np.int64)
        out[method] = df.set_index("seed").sort_index()
    return out


def mean_ci(values: np.ndarray, alpha: float = ALPHA) -> tuple[float, float, float, float]:
    """Mean, SD (ddof=1) and two-sided t-based confidence interval."""
    n = len(values)
    mean = float(np.mean(values))
    sd = float(np.std(values, ddof=1)) if n > 1 else 0.0
    if n > 1 and sd > 0:
        half = stats.t.ppf(1 - alpha / 2, n - 1) * sd / np.sqrt(n)
    else:
        half = 0.0
    return mean, sd, mean - half, mean + half


def holm(pvalues: list[float]) -> list[float]:
    """Holm-Bonferroni step-down adjusted p-values."""
    n = len(pvalues)
    order = np.argsort(pvalues)
    adjusted = np.empty(n)
    running = 0.0
    for rank, idx in enumerate(order):
        value = (n - rank) * pvalues[idx]
        running = max(running, value)
        adjusted[idx] = min(running, 1.0)
    return adjusted.tolist()


def benjamini_hochberg(pvalues: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR adjusted p-values."""
    n = len(pvalues)
    order = np.argsort(pvalues)
    adjusted = np.empty(n)
    running = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        value = n * pvalues[idx] / (rank + 1)
        running = min(running, value)
        adjusted[idx] = min(running, 1.0)
    return adjusted.tolist()


def stars(p: float) -> str:
    if not np.isfinite(p):
        return "n/a"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def compare(reference: np.ndarray, baseline: np.ndarray, paired: bool) -> dict:
    """Compare reference against baseline and return test statistics."""
    diff = reference - baseline if paired else None
    result = {"paired": paired, "n": len(reference)}

    if paired:
        mean_d, sd_d, lo_d, hi_d = mean_ci(diff)
        result.update({"mean_diff": mean_d, "diff_ci_low": lo_d, "diff_ci_high": hi_d})
        result["cohens_dz"] = mean_d / sd_d if sd_d > 0 else np.nan

        if np.allclose(diff, 0):
            result.update({"t_stat": np.nan, "p_ttest": 1.0, "w_stat": np.nan, "p_wilcoxon": 1.0})
        else:
            t_stat, p_t = stats.ttest_rel(reference, baseline)
            result.update({"t_stat": float(t_stat), "p_ttest": float(p_t)})
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    w_stat, p_w = stats.wilcoxon(reference, baseline, zero_method="wilcox")
                    result.update({"w_stat": float(w_stat), "p_wilcoxon": float(p_w)})
                except ValueError:
                    result.update({"w_stat": np.nan, "p_wilcoxon": 1.0})
    else:
        mean_r = float(np.mean(reference))
        mean_b = float(np.mean(baseline))
        pooled_sd = np.sqrt((np.var(reference, ddof=1) + np.var(baseline, ddof=1)) / 2)
        result.update({
            "mean_diff": mean_r - mean_b,
            "diff_ci_low": np.nan,
            "diff_ci_high": np.nan,
            "cohens_dz": (mean_r - mean_b) / pooled_sd if pooled_sd > 0 else np.nan,
        })
        t_stat, p_t = stats.ttest_ind(reference, baseline, equal_var=False)
        result.update({"t_stat": float(t_stat), "p_ttest": float(p_t)})
        try:
            u_stat, p_u = stats.mannwhitneyu(reference, baseline, alternative="two-sided")
            result.update({"w_stat": float(u_stat), "p_wilcoxon": float(p_u)})
        except ValueError:
            result.update({"w_stat": np.nan, "p_wilcoxon": 1.0})

    return result


def run_analysis():
    descriptive_rows = []
    pairwise_rows = []
    group_means = {}

    for display, folder, prefix, _ in GROUPS:
        data = load_group(folder, prefix)
        if REFERENCE not in data:
            print(f"[skip] {display}: no {REFERENCE} results found")
            continue

        for method, df in data.items():
            for metric in METRICS:
                mean, sd, lo, hi = mean_ci(df[metric].to_numpy())
                descriptive_rows.append({
                    "group": display, "method": method, "metric": METRIC_LABELS[metric],
                    "n": len(df), "mean": mean, "sd": sd, "ci_low": lo, "ci_high": hi,
                })
                group_means[(display, method, metric)] = mean

        ref_df = data[REFERENCE]
        for metric in METRICS:
            family = []
            for baseline in BASELINES:
                if baseline not in data:
                    continue
                base_df = data[baseline]
                shared = ref_df.index.intersection(base_df.index)
                paired = len(shared) == len(ref_df) == len(base_df)
                if paired:
                    ref_vals = ref_df.loc[shared, metric].to_numpy()
                    base_vals = base_df.loc[shared, metric].to_numpy()
                else:
                    ref_vals = ref_df[metric].to_numpy()
                    base_vals = base_df[metric].to_numpy()

                res = compare(ref_vals, base_vals, paired)
                res.update({
                    "group": display, "metric": METRIC_LABELS[metric],
                    "reference": REFERENCE, "baseline": baseline,
                    "mean_reference": float(np.mean(ref_vals)),
                    "mean_baseline": float(np.mean(base_vals)),
                })
                family.append(res)

            for key, adjusted_key in (("p_ttest", "p_ttest_holm"), ("p_wilcoxon", "p_wilcoxon_holm")):
                adjusted = holm([r[key] for r in family])
                for r, value in zip(family, adjusted):
                    r[adjusted_key] = value
            pairwise_rows.extend(family)

    descriptive = pd.DataFrame(descriptive_rows)
    pairwise = pd.DataFrame(pairwise_rows)

    for key, adjusted_key in (("p_ttest", "p_ttest_bh"), ("p_wilcoxon", "p_wilcoxon_bh")):
        pairwise[adjusted_key] = benjamini_hochberg(pairwise[key].tolist())

    pairwise["significant_holm"] = pairwise["p_wilcoxon_holm"] < ALPHA
    pairwise["stars_wilcoxon_holm"] = pairwise["p_wilcoxon_holm"].map(stars)

    omnibus_rows, rank_rows, posthoc_rows = omnibus_across_datasets(group_means)

    os.makedirs(OUT_DIR, exist_ok=True)
    descriptive.to_csv(os.path.join(OUT_DIR, "descriptive_stats.csv"), index=False)
    pairwise.to_csv(os.path.join(OUT_DIR, "pairwise_tests.csv"), index=False)
    pd.DataFrame(omnibus_rows).to_csv(os.path.join(OUT_DIR, "friedman_tests.csv"), index=False)
    pd.DataFrame(rank_rows).to_csv(os.path.join(OUT_DIR, "average_ranks.csv"), index=False)
    pd.DataFrame(posthoc_rows).to_csv(os.path.join(OUT_DIR, "posthoc_across_datasets.csv"), index=False)

    return descriptive, pairwise, omnibus_rows, rank_rows, posthoc_rows, group_means


def omnibus_across_datasets(group_means: dict):
    """Friedman test + average ranks + Nemenyi CD + pairwise Wilcoxon-Holm."""
    groups = [g for g in PAPER_GROUPS if (g, REFERENCE, METRICS[0]) in group_means]
    omnibus_rows, rank_rows, posthoc_rows = [], [], []

    for metric in METRICS:
        matrix = np.array([[group_means[(g, m, metric)] for m in ALL_METHODS] for g in groups])
        n_datasets, n_methods = matrix.shape

        chi2, p_friedman = stats.friedmanchisquare(*[matrix[:, i] for i in range(n_methods)])
        # Ranks are assigned so that rank 1 = best (highest score) on each dataset.
        ranks = np.array([stats.rankdata(-row) for row in matrix])
        avg_ranks = ranks.mean(axis=0)

        q = NEMENYI_Q05.get(n_methods)
        cd = q * np.sqrt(n_methods * (n_methods + 1) / (6 * n_datasets)) if q else np.nan

        omnibus_rows.append({
            "metric": METRIC_LABELS[metric], "n_datasets": n_datasets, "n_methods": n_methods,
            "friedman_chi2": float(chi2), "p_friedman": float(p_friedman),
            "nemenyi_cd_alpha05": float(cd),
        })
        for method, rank in zip(ALL_METHODS, avg_ranks):
            rank_rows.append({"metric": METRIC_LABELS[metric], "method": method, "avg_rank": float(rank)})

        family = []
        for j, baseline in enumerate(ALL_METHODS):
            if baseline == REFERENCE:
                continue
            ref_col = matrix[:, ALL_METHODS.index(REFERENCE)]
            base_col = matrix[:, j]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    _, p_w = stats.wilcoxon(ref_col, base_col, zero_method="wilcox")
                except ValueError:
                    p_w = 1.0
            rank_gap = abs(avg_ranks[ALL_METHODS.index(REFERENCE)] - avg_ranks[j])
            family.append({
                "metric": METRIC_LABELS[metric], "reference": REFERENCE, "baseline": baseline,
                "rank_difference": float(rank_gap),
                "exceeds_nemenyi_cd": bool(rank_gap > cd) if np.isfinite(cd) else False,
                "p_wilcoxon": float(p_w),
                "n_datasets": n_datasets,
            })
        for r, adj in zip(family, holm([r["p_wilcoxon"] for r in family])):
            r["p_wilcoxon_holm"] = adj
            r["stars"] = stars(adj)
        posthoc_rows.extend(family)

    return omnibus_rows, rank_rows, posthoc_rows


def write_report(descriptive, pairwise, omnibus_rows, rank_rows, posthoc_rows):
    lines = []
    lines.append("# Statistical evaluation of the GRN method benchmark\n")
    lines.append(
        f"All numbers are computed from the per-run CSV files (n = 10 fixed random seeds per group). "
        f"Significance level alpha = {ALPHA}. Paired tests match runs by seed; unpaired fallbacks are flagged.\n"
    )

    lines.append("\n## 1. Descriptive statistics (mean +/- SD, 95% CI)\n")
    for group in descriptive["group"].unique():
        lines.append(f"\n### {group}\n")
        lines.append("| Method | " + " | ".join(METRIC_LABELS[m] for m in METRICS) + " |")
        lines.append("|---|" + "---|" * len(METRICS))
        for method in ALL_METHODS:
            sub = descriptive[(descriptive["group"] == group) & (descriptive["method"] == method)]
            if sub.empty:
                continue
            cells = []
            for metric in METRICS:
                row = sub[sub["metric"] == METRIC_LABELS[metric]].iloc[0]
                cells.append(f"{row['mean']:.4f} ± {row['sd']:.4f} [{row['ci_low']:.4f}, {row['ci_high']:.4f}]")
            lines.append(f"| {method} | " + " | ".join(cells) + " |")

    lines.append("\n\n## 2. GCN vs baselines (paired tests, Holm-corrected within group x metric)\n")
    lines.append("| Group | Metric | Baseline | Mean diff [95% CI] | Cohen's dz | p (t) | p (Wilcoxon) | Holm p | Sig |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for _, r in pairwise.iterrows():
        ci = (
            f"[{r['diff_ci_low']:.4f}, {r['diff_ci_high']:.4f}]"
            if np.isfinite(r["diff_ci_low"]) else "unpaired"
        )
        lines.append(
            f"| {r['group']} | {r['metric']} | {r['baseline']} | {r['mean_diff']:+.4f} {ci} | "
            f"{r['cohens_dz']:.2f} | {r['p_ttest']:.4g} | {r['p_wilcoxon']:.4g} | "
            f"{r['p_wilcoxon_holm']:.4g} | {r['stars_wilcoxon_holm']} |"
        )

    lines.append("\n\n## 2b. Holm-corrected p-values per metric (GCN vs baseline)\n")
    lines.append("A leading `-` marks a comparison where the baseline, not GCN, is better.\n")
    for metric in METRICS:
        label = METRIC_LABELS[metric]
        lines.append(f"\n**{label}**\n")
        lines.append("| Group | " + " | ".join(f"vs {b}" for b in BASELINES) + " |")
        lines.append("|---|" + "---|" * len(BASELINES))
        for group in pairwise["group"].unique():
            cells = []
            for baseline in BASELINES:
                sub = pairwise[
                    (pairwise["group"] == group)
                    & (pairwise["metric"] == label)
                    & (pairwise["baseline"] == baseline)
                ]
                if sub.empty:
                    cells.append("-")
                    continue
                r = sub.iloc[0]
                sign = "" if r["mean_diff"] > 0 else "-"
                cells.append(f"{sign}{r['p_wilcoxon_holm']:.4g} {r['stars_wilcoxon_holm']}")
            lines.append(f"| {group} | " + " | ".join(cells) + " |")

    lines.append("\n\n## 3. Omnibus comparison across datasets\n")
    lines.append(
        f"Computed over the {len(PAPER_GROUPS)} groups reported in the paper figure "
        f"({', '.join(PAPER_GROUPS)}).\n"
    )
    lines.append("| Metric | Friedman chi2 | p | Nemenyi CD (alpha=0.05) |")
    lines.append("|---|---|---|---|")
    for r in omnibus_rows:
        lines.append(
            f"| {r['metric']} | {r['friedman_chi2']:.3f} | {r['p_friedman']:.4g} | {r['nemenyi_cd_alpha05']:.3f} |"
        )

    lines.append("\n### Average ranks (1 = best)\n")
    ranks = pd.DataFrame(rank_rows)
    lines.append("| Metric | " + " | ".join(ALL_METHODS) + " |")
    lines.append("|---|" + "---|" * len(ALL_METHODS))
    for metric in METRICS:
        sub = ranks[ranks["metric"] == METRIC_LABELS[metric]]
        cells = [f"{sub[sub['method'] == m]['avg_rank'].iloc[0]:.2f}" for m in ALL_METHODS]
        lines.append(f"| {METRIC_LABELS[metric]} | " + " | ".join(cells) + " |")

    lines.append("\n### Post-hoc: GCN vs each baseline across datasets\n")
    lines.append("| Metric | Baseline | Rank gap | Exceeds CD | p (Wilcoxon) | Holm p | Sig |")
    lines.append("|---|---|---|---|---|---|---|")
    for r in posthoc_rows:
        lines.append(
            f"| {r['metric']} | {r['baseline']} | {r['rank_difference']:.2f} | "
            f"{'yes' if r['exceeds_nemenyi_cd'] else 'no'} | {r['p_wilcoxon']:.4g} | "
            f"{r['p_wilcoxon_holm']:.4g} | {r['stars']} |"
        )

    unpaired = pairwise[~pairwise["paired"]]
    if not unpaired.empty:
        lines.append("\n\n## 4. Data caveats\n")
        affected = sorted(set(zip(unpaired["group"], unpaired["baseline"])))
        lines.append(
            "The following comparisons could not be paired because the two methods were evaluated "
            "on different random seeds; unpaired Welch t-test and Mann-Whitney U were used instead, "
            "which is less powerful and assumes the splits are exchangeable:\n"
        )
        for group, baseline in affected:
            lines.append(f"- {group}: {REFERENCE} vs {baseline}")

    path = os.path.join(OUT_DIR, "STATISTICAL_REPORT.md")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    print(f"Saved: {os.path.relpath(path, BASE)}")


def make_figure(descriptive, pairwise):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"GCN": "#2E7D32", "DEEPSEM": "#8C8C8C", "PPCOR": "#C0C0C0", "PIDC": "#5B8DEF"}
    groups = [g for g, _, _, _ in GROUPS if g in set(descriptive["group"])]

    fig, axes = plt.subplots(2, 2, figsize=(16, 9.5))
    axes = axes.ravel()
    width = 0.8 / len(ALL_METHODS)
    x = np.arange(len(groups))

    for ax, metric in zip(axes, METRICS):
        label = METRIC_LABELS[metric]
        top = 0.0
        for i, method in enumerate(ALL_METHODS):
            means, errs = [], []
            for group in groups:
                sub = descriptive[
                    (descriptive["group"] == group)
                    & (descriptive["method"] == method)
                    & (descriptive["metric"] == label)
                ]
                if sub.empty:
                    means.append(0.0)
                    errs.append(0.0)
                    continue
                row = sub.iloc[0]
                means.append(row["mean"])
                errs.append(row["mean"] - row["ci_low"])
            offset = (i - (len(ALL_METHODS) - 1) / 2) * width
            ax.bar(
                x + offset, means, width, yerr=errs, capsize=2.5,
                label=method, color=colors[method], edgecolor="white", linewidth=0.5,
                error_kw={"elinewidth": 0.8, "ecolor": "#333333"},
            )
            top = max(top, max(np.array(means) + np.array(errs)))

        # Significance of GCN vs its strongest baseline, Holm-corrected.
        # A down arrow means the baseline, not GCN, is the significantly better one.
        for gi, group in enumerate(groups):
            sub = pairwise[(pairwise["group"] == group) & (pairwise["metric"] == label)]
            if sub.empty:
                continue
            best = sub.loc[sub["mean_baseline"].idxmax()]
            marker = stars(best["p_wilcoxon_holm"])
            gcn_wins = best["mean_diff"] > 0
            if marker == "ns":
                color = "#888888"
            elif gcn_wins:
                color = "#2E7D32"
            else:
                marker = f"{marker}\u25bc"
                color = "#C62828"
            gcn_row = descriptive[
                (descriptive["group"] == group)
                & (descriptive["method"] == REFERENCE)
                & (descriptive["metric"] == label)
            ]
            if gcn_row.empty:
                continue
            height = max(gcn_row.iloc[0]["ci_high"], best["mean_baseline"]) + top * 0.04
            ax.text(gi, height, marker, ha="center", va="bottom", fontsize=9, color=color)

        if metric == "AUROC":
            ax.axhline(0.5, color="black", linestyle="--", linewidth=0.8, alpha=0.6)
        elif metric == "AUPR_ratio":
            ax.axhline(1.0, color="black", linestyle="--", linewidth=0.8, alpha=0.6)

        ax.set_title(label, fontsize=13, fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels(groups, rotation=40, ha="right", fontsize=9)
        ax.set_ylabel(f"{label} (mean, 95% CI)", fontsize=10)
        ax.set_ylim(0, top * 1.18)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", linestyle=":", alpha=0.4)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=len(ALL_METHODS),
               bbox_to_anchor=(0.5, 1.02), frameon=False, fontsize=11)
    fig.suptitle(
        "GRN method comparison with 95% confidence intervals (n = 10 seeds per group)\n"
        "Stars: GCN vs strongest baseline, Wilcoxon signed-rank, Holm-corrected "
        "(*** p<0.001, ** p<0.01, * p<0.05, ns not significant; "
        "red with \u25bc = baseline significantly better than GCN)",
        fontsize=12, y=1.09,
    )
    fig.tight_layout()

    png = os.path.join(OUT_DIR, "benchmark_with_ci.png")
    eps = os.path.join(OUT_DIR, "benchmark_with_ci.eps")
    fig.savefig(png, dpi=200, bbox_inches="tight")
    fig.savefig(eps, format="eps", bbox_inches="tight")
    print(f"Saved: {os.path.relpath(png, BASE)}")
    print(f"Saved: {os.path.relpath(eps, BASE)}")


if __name__ == "__main__":
    descriptive, pairwise, omnibus_rows, rank_rows, posthoc_rows, _ = run_analysis()
    write_report(descriptive, pairwise, omnibus_rows, rank_rows, posthoc_rows)
    make_figure(descriptive, pairwise)

    print("\nOmnibus Friedman test across datasets:")
    for r in omnibus_rows:
        print(f"  {r['metric']:<11} chi2={r['friedman_chi2']:.3f}  p={r['p_friedman']:.4g}")
    print("\nAverage ranks (1 = best):")
    ranks = pd.DataFrame(rank_rows)
    for metric in METRICS:
        sub = ranks[ranks["metric"] == METRIC_LABELS[metric]]
        cells = "  ".join(f"{m}={sub[sub['method'] == m]['avg_rank'].iloc[0]:.2f}" for m in ALL_METHODS)
        print(f"  {METRIC_LABELS[metric]:<11} {cells}")
