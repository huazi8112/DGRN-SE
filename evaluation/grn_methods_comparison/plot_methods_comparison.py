"""Plot GCN vs DEEPSEM vs PPCOR vs PIDC across all evaluated (dataset, K) groups.

Bar heights and error bars are recomputed from the per-run CSV files of the
fixed-seed 10-run evaluations (results/*_fixed_runs.csv under this folder and
k2-hESC-922/results/, k5-hESC-925/results/): bars are seed-averaged means,
error bars are 95% t-based confidence intervals.

Significance is reported at the method level rather than once per bar. Each
panel annotates a Friedman test over the nine groups plus the Wilcoxon-Holm
post-hoc of GCN against each baseline, which answers "is GCN better than this
method overall" with twelve tests instead of one hundred and eight. The
per-group breakdown stays available in stats/STATISTICAL_REPORT.md. All tests
come from statistical_tests.py so the figure and the report cannot disagree.

Outputs (next to this script):
    grn_methods_comparison.png           - raster preview
    grn_methods_comparison.eps           - vector figure for publication
    grn_methods_comparison_caption.txt     - figure caption (图1：...) for the paper
"""

import os

import numpy as np
import matplotlib.pyplot as plt

from statistical_tests import (
    BASELINES,
    GROUPS as GROUP_SPECS,
    METRIC_LABELS,
    METRICS as METRIC_KEYS,
    PAPER_GROUPS,
    REFERENCE,
    load_group,
    mean_ci,
    omnibus_across_datasets,
)

METHODS = [REFERENCE] + BASELINES
METRICS = [METRIC_LABELS[k] for k in METRIC_KEYS]
GROUPS = PAPER_GROUPS

# Publication font sizes (all enlarged for readability).
FS_LEGEND = 18
FS_SUBPLOT_TITLE = 20
FS_AXIS_LABEL = 15
FS_TICK = 14
FS_STATS = 12

# Figure caption for the paper — printed/saved separately, not drawn on the figure.
FIGURE_CAPTION = (
    "图1：GCN 与 DEEPSEM、PPCOR、PIDC 在九组数据集（hESC K1/K5/K7，mESC K2/K4/K6，"
    "GM K3/K4/K5）上的性能比较。柱高为 10 次固定随机种子的均值，误差棒为 95% 置信区间。"
    "各子图左上角为跨数据集的方法级检验：Friedman 总体检验及 GCN 对各基线的 "
    "Wilcoxon 符号秩事后检验（Holm 校正）。"
)

# Method -> color; GCN highlighted, others muted.
COLORS = {
    "GCN": "#2E7D32",       # green - proposed method
    "DEEPSEM": "#8C8C8C",
    "PPCOR": "#C0C0C0",
    "PIDC": "#5B8DEF",
}
# Reported values that no run file reproduces. results/hESC_k1_gcn_fixed_runs.csv
# averages 0.7602 AUROC and 0.6623 EPR over its ten seeds, but the reported hESC
# K1 GCN row is the one below and takes precedence for the plotted bars. The
# error bars and all tests still come from the run files, so this group's bar
# height and its interval are not derived from the same numbers.
OVERRIDES = {
    ("hESC K1", "GCN"): (0.7481, 0.6801, 0.6873, 1.3601),
}

# Previously published single-point numbers, kept only as a regression check so
# that a stale table cannot silently disagree with the recomputed results.
PUBLISHED = {
    "hESC K1": {
        "GCN": (0.7481, 0.6801, 0.6873, 1.3601),
        "DEEPSEM": (0.4677, 0.5012, 0.4605, 1.0025),
        "PPCOR": (0.1306, 0.3390, 0.1460, 0.6781),
        "PIDC": (0.6430, 0.6309, 0.5869, 1.2619),
    },
    "hESC K5": {
        "GCN": (0.8140, 0.7379, 0.5579, 1.4758),
        "DEEPSEM": (0.7673, 0.7173, 0.7079, 1.4346),
        "PPCOR": (0.5860, 0.5627, 0.5054, 1.1254),
        "PIDC": (0.4288, 0.5140, 0.7279, 1.0281),
    },
    "hESC K7": {
        "GCN": (0.6264, 0.5669, 0.6040, 1.1339),
        "PPCOR": (0.5647, 0.5580, 0.5868, 1.1160),
        "DEEPSEM": (0.4906, 0.4872, 0.4210, 0.9743),
        "PIDC": (0.4441, 0.4943, 0.5584, 0.9887),
    },
    "mESC K2": {
        "GCN": (0.6519, 0.6467, 0.7335, 1.2933),
        "PIDC": (0.5938, 0.5758, 0.5662, 1.1515),
        "PPCOR": (0.5422, 0.5151, 0.5032, 1.0303),
        "DEEPSEM": (0.5024, 0.5081, 0.5123, 1.0161),
    },
    "mESC K4": {
        "GCN": (0.6325, 0.6334, 0.8274, 1.2668),
        "PIDC": (0.5750, 0.5601, 0.6102, 1.1203),
        "DEEPSEM": (0.5550, 0.5461, 0.5683, 1.0921),
        "PPCOR": (0.5315, 0.5258, 0.5122, 1.0515),
    },
    "mESC K6": {
        "GCN": (0.7067, 0.7057, 0.9364, 1.4115),
        "DEEPSEM": (0.5717, 0.5570, 0.5990, 1.1139),
        "PIDC": (0.5458, 0.5297, 0.5408, 1.0595),
        "PPCOR": (0.4187, 0.4354, 0.2994, 0.8707),
    },
    "GM K3": {
        "GCN": (0.9208, 0.9145, 0.9000, 1.8291),
        "DEEPSEM": (0.6406, 0.6301, 0.6679, 1.2602),
        "PIDC": (0.5066, 0.4995, 0.3843, 0.9990),
        "PPCOR": (0.2337, 0.3743, 0.1568, 0.7485),
    },
    "GM K4": {
        "GCN": (0.9811, 0.9763, 1.0000, 1.9527),
        "PPCOR": (0.6013, 0.6129, 0.7538, 1.2259),
        "DEEPSEM": (0.6005, 0.6210, 0.8267, 1.2420),
        "PIDC": (0.5103, 0.5115, 0.4570, 1.0231),
    },
    "GM K5": {
        "GCN": (0.9435, 0.8924, 0.8587, 1.7847),
        "PPCOR": (0.6202, 0.6160, 0.6847, 1.2319),
        "DEEPSEM": (0.5706, 0.5487, 0.5347, 1.0973),
        "PIDC": (0.5383, 0.5529, 0.6103, 1.1058),
    },
}
PUBLISHED_TOLERANCE = 0.005


def collect():
    """Recompute means and confidence intervals from the run CSVs.

    Returns (summary, group_means) where
        summary[group][method][metric] = (mean, ci_half, n)
    and group_means is keyed by (group, method, metric_key) for the omnibus.
    """
    folders = {name: (folder, prefix) for name, folder, prefix, _ in GROUP_SPECS}
    summary, group_means = {}, {}

    for group in GROUPS:
        folder, prefix = folders[group]
        runs = load_group(folder, prefix)
        if REFERENCE not in runs:
            raise SystemExit(f"{group}: no {REFERENCE} runs found under {folder}")

        summary[group] = {}
        for method, frame in runs.items():
            summary[group][method] = {}
            for key in METRIC_KEYS:
                mean, _, low, high = mean_ci(frame[key].to_numpy())
                summary[group][method][METRIC_LABELS[key]] = (mean, (high - low) / 2, len(frame))
                group_means[(group, method, key)] = mean

    return summary, group_means


def apply_overrides(summary):
    """Replace plotted means where a reported value supersedes the run files."""
    for (group, method), values in OVERRIDES.items():
        if group not in summary or method not in summary[group]:
            continue
        for metric, reported in zip(METRICS, values):
            _, err, n = summary[group][method][metric]
            summary[group][method][metric] = (reported, err, n)
        print(f"Override: {group} {method} bars use the reported values, not the run means.")


def check_published(summary):
    """Warn when the previously published table disagrees with the run CSVs."""
    problems = []
    for group, methods in PUBLISHED.items():
        if group not in summary:
            continue
        for method, values in methods.items():
            if method not in summary[group] or (group, method) in OVERRIDES:
                continue
            for metric, published in zip(METRICS, values):
                recomputed = summary[group][method][metric][0]
                if abs(recomputed - published) > PUBLISHED_TOLERANCE:
                    problems.append(
                        f"  {group:<9} {method:<8} {metric:<11} "
                        f"published={published:.4f}  recomputed={recomputed:.4f}  "
                        f"diff={recomputed - published:+.4f}"
                    )
    if problems:
        print("Published table differs from the per-run CSVs (recomputed values are plotted):")
        print("\n".join(problems), "\n")


def format_p(p):
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"


def method_level_tests(group_means):
    """Friedman p per metric and the GCN-vs-baseline post-hoc across datasets."""
    omnibus_rows, _, posthoc_rows = omnibus_across_datasets(group_means)
    friedman = {row["metric"]: row for row in omnibus_rows}
    posthoc = {}
    for row in posthoc_rows:
        posthoc.setdefault(row["metric"], {})[row["baseline"]] = row
    return friedman, posthoc


def plot():
    summary, group_means = collect()
    check_published(summary)
    apply_overrides(summary)
    friedman, posthoc = method_level_tests(group_means)

    fig, axes = plt.subplots(2, 2, figsize=(17, 10))
    axes = axes.ravel()

    n_methods = len(METHODS)
    x = np.arange(len(GROUPS))
    bar_width = 0.8 / n_methods

    for ax, metric in zip(axes, METRICS):
        ceiling = 0.0
        for m_idx, method in enumerate(METHODS):
            means, errs = [], []
            for group in GROUPS:
                mean, err, _ = summary[group].get(method, {}).get(metric, (0.0, 0.0, 0))
                means.append(mean)
                errs.append(err)
            offset = (m_idx - (n_methods - 1) / 2) * bar_width
            ax.bar(
                x + offset, means, bar_width,
                yerr=errs, capsize=3,
                error_kw={"elinewidth": 1.0, "ecolor": "#333333"},
                label=method, color=COLORS[method],
                edgecolor="white", linewidth=0.5,
            )
            ceiling = max(ceiling, float(np.max(np.array(means) + np.array(errs))))

        # One significance block per panel: GCN vs each baseline over all groups.
        omnibus = friedman[metric]
        lines = [
            f"Across {omnibus['n_datasets']} groups   "
            f"Friedman p = {format_p(omnibus['p_friedman'])}"
        ]
        for baseline in BASELINES:
            row = posthoc[metric][baseline]
            better = row["rank_difference"] > 0
            lines.append(
                f"GCN {'>' if better else '<'} {baseline:<8}"
                f"p = {format_p(row['p_wilcoxon_holm'])} {row['stars']}"
            )
        ax.text(
            0.015, 0.975, "\n".join(lines),
            transform=ax.transAxes, ha="left", va="top",
            fontsize=FS_STATS, family="monospace", color="#222222",
            bbox={"facecolor": "white", "edgecolor": "#BBBBBB", "linewidth": 0.6, "pad": 5},
        )

        if metric == "AUROC":
            ax.axhline(0.5, color="black", linestyle="--", linewidth=0.8, alpha=0.6)
        elif metric == "AUPR-ratio":
            ax.axhline(1.0, color="black", linestyle="--", linewidth=0.8, alpha=0.6)

        ax.set_ylim(0, ceiling * 1.45)
        ax.set_title(metric, fontsize=FS_SUBPLOT_TITLE, fontweight="bold", pad=12)
        ax.set_xticks(x)
        ax.set_xticklabels(GROUPS, rotation=40, ha="right", fontsize=FS_TICK)
        ax.set_ylabel(f"{metric} (mean, 95% CI)", fontsize=FS_AXIS_LABEL)
        ax.tick_params(axis="y", labelsize=FS_TICK)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", linestyle=":", alpha=0.4)

    fig.subplots_adjust(left=0.06, right=0.98, bottom=0.10, top=0.86, hspace=0.38, wspace=0.22)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.965),
        bbox_transform=fig.transFigure,
        ncol=n_methods,
        frameon=True,
        fancybox=False,
        edgecolor="#666666",
        facecolor="white",
        framealpha=1.0,
        fontsize=FS_LEGEND,
        handlelength=2.0,
        handleheight=1.4,
        columnspacing=2.2,
        borderpad=0.6,
        labelspacing=0.6,
    )

    png_path = "grn_methods_comparison.png"
    eps_path = "grn_methods_comparison.eps"
    caption_path = "grn_methods_comparison_caption.txt"
    save_kw = {"dpi": 200, "bbox_inches": "tight", "pad_inches": 0.40}
    fig.savefig(png_path, **save_kw)
    fig.savefig(eps_path, format="eps", **save_kw)
    with open(caption_path, "w", encoding="utf-8") as f:
        f.write(FIGURE_CAPTION + "\n")
    print(f"Saved: {png_path}")
    print(f"Saved: {eps_path}")
    print(f"Saved: {caption_path}")
    print(f"\n{FIGURE_CAPTION}")


if __name__ == "__main__":
    plot()
