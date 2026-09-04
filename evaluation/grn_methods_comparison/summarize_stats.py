"""Console summary of the significance testing results."""

import os

import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
pairwise = pd.read_csv(os.path.join(BASE, "stats", "pairwise_tests.csv"))
BASELINES = ["DEEPSEM", "PPCOR", "PIDC"]
METRICS = ["AUROC", "AUPRC", "EPR", "AUPR-ratio"]

print("Unpaired comparisons remaining:", int((~pairwise["paired"]).sum()))

for metric in METRICS:
    print(f"\n=== {metric}: GCN vs baseline, Holm-corrected p (Wilcoxon signed-rank) ===")
    print(f"  {'group':<9} " + " ".join(f"{'vs ' + b:>20}" for b in BASELINES))
    for group in pairwise["group"].unique():
        cells = []
        for baseline in BASELINES:
            sub = pairwise[
                (pairwise["group"] == group)
                & (pairwise["metric"] == metric)
                & (pairwise["baseline"] == baseline)
            ]
            if sub.empty:
                cells.append(f"{'-':>20}")
                continue
            r = sub.iloc[0]
            direction = "" if r["mean_diff"] > 0 else "LOSS "
            cells.append(f"{direction + format(r['p_wilcoxon_holm'], '.4g') + ' ' + r['stars_wilcoxon_holm']:>20}")
        print(f"  {group:<9} " + " ".join(cells))

print("\n=== GCN outcome per group (12 comparisons = 3 baselines x 4 metrics) ===")
print(f"  {'group':<9} {'sig. wins':>9} {'sig. losses':>12} {'not sig.':>9}")
for group in pairwise["group"].unique():
    sub = pairwise[pairwise["group"] == group]
    wins = int(((sub["mean_diff"] > 0) & (sub["p_wilcoxon_holm"] < 0.05)).sum())
    losses = int(((sub["mean_diff"] < 0) & (sub["p_wilcoxon_holm"] < 0.05)).sum())
    print(f"  {group:<9} {wins:>9} {losses:>12} {12 - wins - losses:>9}")
