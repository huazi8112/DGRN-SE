"""Plot GCN vs DEEPSEM vs PPCOR vs PIDC across all evaluated (dataset, K) groups.

Reads the summary numbers reported in the fixed-seed 10-run evaluations
(see results/*_fixed_runs.csv under this folder and k2-hESC-922/results/,
k5-hESC-925/results/) and renders a 2x2 grid of grouped bar charts, one
subplot per metric (AUROC, AUPRC, EPR, AUPR-ratio).

Outputs (next to this script):
    grn_methods_comparison.png  - raster preview
    grn_methods_comparison.eps  - vector figure for publication
"""

import matplotlib.pyplot as plt
import numpy as np

METHODS = ["GCN", "DEEPSEM", "PPCOR", "PIDC"]
METRICS = ["AUROC", "AUPRC", "EPR", "AUPR-ratio"]
GROUPS = [
    "hESC K1", "hESC K5", "hESC K7",
    "mESC K2", "mESC K4", "mESC K6",
    "GM K3", "GM K4", "GM K5",
]

# data[group][method] = (AUROC, AUPRC, EPR, AUPR-ratio)
DATA = {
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

# Method -> color; GCN highlighted, others muted.
COLORS = {
    "GCN": "#2E7D32",       # green - proposed method
    "DEEPSEM": "#8C8C8C",
    "PPCOR": "#C0C0C0",
    "PIDC": "#5B8DEF",
}


def plot():
    fig, axes = plt.subplots(2, 2, figsize=(15, 9))
    axes = axes.ravel()

    n_methods = len(METHODS)
    n_groups = len(GROUPS)
    x = np.arange(n_groups)
    bar_width = 0.8 / n_methods

    for ax_idx, metric in enumerate(METRICS):
        ax = axes[ax_idx]
        metric_idx = METRICS.index(metric)

        for m_idx, method in enumerate(METHODS):
            values = []
            for g in GROUPS:
                vals = DATA[g].get(method)
                values.append(vals[metric_idx] if vals else 0)
            offset = (m_idx - (n_methods - 1) / 2) * bar_width
            ax.bar(
                x + offset, values, bar_width,
                label=method, color=COLORS[method],
                edgecolor="white", linewidth=0.5,
            )

        if metric == "AUROC":
            ax.axhline(0.5, color="black", linestyle="--", linewidth=0.8, alpha=0.6)
        elif metric == "AUPR-ratio":
            ax.axhline(1.0, color="black", linestyle="--", linewidth=0.8, alpha=0.6)

        ax.set_title(metric, fontsize=13, fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels(GROUPS, rotation=40, ha="right", fontsize=9)
        ax.set_ylabel(metric, fontsize=10)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", linestyle=":", alpha=0.4)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="upper center", ncol=n_methods,
        bbox_to_anchor=(0.5, 1.02), frameon=False, fontsize=11,
    )
    fig.suptitle(
        "GRN Method Comparison: GCN vs DEEPSEM / PPCOR / PIDC\n"
        "(10-run seed-averaged results across hESC / mESC / GM datasets)",
        fontsize=13, y=1.08,
    )
    fig.tight_layout()

    png_path = "grn_methods_comparison.png"
    eps_path = "grn_methods_comparison.eps"
    fig.savefig(png_path, dpi=200, bbox_inches="tight")
    fig.savefig(eps_path, format="eps", bbox_inches="tight")
    print(f"Saved: {png_path}")
    print(f"Saved: {eps_path}")


if __name__ == "__main__":
    plot()
