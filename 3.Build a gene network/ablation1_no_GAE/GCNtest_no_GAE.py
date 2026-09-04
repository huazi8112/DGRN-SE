# Ablation 1 (v2): remove the GAE (Graph Autoencoder) step AND the
# prior-knowledge network fusion.
#
# The original pipeline (`../GCNtest.py`) builds an initial adjacency matrix
# `your_adj_matrix_AM` from (1) thresholded expression correlation and
# (2) the prior-knowledge network `hESC-maprho-k1.xlsx`, and then trains a
# graph autoencoder (GCN encoder + bilinear decoder) to *refine* that matrix
# into `hESC-averaged_final_adj-k1.xlsx`.
#
# This script skips the GAE training AND the prior-network fusion, keeping
# only the pure expression-correlation adjacency:
#
#   your_adj_matrix_AM = (abs(corrcoef(node_features)) > THRESHOLD)
#   your_adj_matrix_AM[diagonal] = 0
#
# (no "+ maprho" step), for cluster k1, swept across several correlation
# thresholds. Each threshold's result is written as
# `hESC-averaged_final_adj-k1-noGAE-noPrior-<threshold>.xlsx` (suffixed with
# the threshold), in the same layout as the original
# `hESC-averaged_final_adj-k1.xlsx` (square 0/1 matrix, no header/index), so
# each can be dropped straight into `getpre_no_GAE.m` in place of the GAE
# output.

from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
PARENT_DIR = SCRIPT_DIR.parent  # "3.Build a gene network"

THRESHOLDS = [0.4, 0.5, 0.6, 0.7, 0.8]

# Load data (same inputs as the original GCNtest.py, cluster k1 / hESC)
df = pd.read_excel(PARENT_DIR / '1.xlsx')
node_features = df.iloc[0:, 1:].values

corr = np.abs(np.corrcoef(node_features))

for threshold in THRESHOLDS:
    your_adj_matrix_AM = (corr > threshold).astype(int)
    np.fill_diagonal(your_adj_matrix_AM, 0)

    n_edges = int(your_adj_matrix_AM.sum())
    print(f'[threshold={threshold}] shape: {your_adj_matrix_AM.shape}, edges: {n_edges}')

    out_path = SCRIPT_DIR / f'hESC-averaged_final_adj-k1-noGAE-noPrior-{threshold}.xlsx'
    pd.DataFrame(your_adj_matrix_AM).to_excel(out_path, index=False, header=False)
    print(f'[threshold={threshold}] Saved: {out_path}')
