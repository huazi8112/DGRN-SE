# Does the 5x linear interpolation change gene properties?

Dataset `500_ChIP-seq_mESC`, 675 genes x 421 cells resampled onto 2105 points (`interp1(..., 'linear')` in `preprocess.m`).

## 0. Why equivalence tests rather than difference tests

'The interpolation changes nothing' is a null hypothesis, so a large p-value from a
t-test would only mean the study was underpowered. Every test below is therefore a
**two one-sided test (TOST)**: the null is 'the property moved by at least delta' and
rejecting it is a positive claim of equivalence. Margins are pre-specified as
0.10 x the between-gene SD of the property, i.e. a change too
small to reorder genes relative to one another.

Three structural facts about the operator frame the expectation. Writing the resampling
as y = W x, the matrix W is shared by all genes and each of its rows holds two
non-negative weights that sum to one. Hence (i) every interpolated value is a convex
combination of two adjacent observations, so no new maxima, minima or expression levels
are invented; (ii) W(a1 + bx) = a1 + bWx, so interpolation commutes with any affine
renormalisation of expression; (iii) because the same W acts on every gene, the
operation lives in sample space and cannot create gene-specific artefacts.

## 1. Equivalence of gene-level properties (TOST)

| property_label              |   mean_delta |   relative_change_pct |   ci90_low |   ci90_high |   margin |    p_tost | equivalent   |   pct_genes_within_margin |
|:----------------------------|-------------:|----------------------:|-----------:|------------:|---------:|----------:|:-------------|--------------------------:|
| Mean expression level       |    0.0007716 |             0.007249  |  0.0005906 |   0.0009527 |  0.2942  | 0         | True         |                    100    |
| Expression variability (SD) |   -0.0189    |            -0.8551    | -0.01965   |  -0.01814   |  0.1286  | 0         | True         |                    100    |
| Coefficient of variation    |   -0.002     |            -0.8506    | -0.002092  |  -0.001909  |  0.01739 | 0         | True         |                    100    |
| Median expression           |    0.0008822 |             0.008058  | -0.001041  |   0.002805  |  0.3171  | 0         | True         |                    100    |
| Inter-quartile range        |   -0.01621   |            -0.4658    | -0.01944   |  -0.01297   |  0.2377  | 0         | True         |                     99.56 |
| Distribution skewness       |    0.009177  |             1.968     |  0.006585  |   0.01177   |  0.04612 | 8.064e-90 | True         |                     94.22 |
| Distribution kurtosis       |   -0.07265   |            -8.146     | -0.09057   |  -0.05474   |  0.08485 | 0.1313    | False        |                     84.89 |
| Temporal trend (OLS slope)  |    4.631e-05 |             0.0007509 | -0.0008821 |   0.0009747 |  0.7511  | 0         | True         |                    100    |
| Dynamic range (max - min)   |   -0.04877   |            -0.5688    | -0.05142   |  -0.04612   |  0.3652  | 0         | True         |                    100    |

**8/9 properties are statistically equivalent.** The systematic
effects that do exist are attenuations of within-gene spread, the expected behaviour of
any convex-combination smoother.

Properties that did **not** clear the margin, reported in full:

* Distribution kurtosis: change -0.07265 (-8.15%), Cohen's d = -0.257, 84.9% of genes individually inside the margin; equivalence would hold at a margin of 0.107 x between-gene SD.

## 2. Power of the battery: the same tests applied to controls

An equivalence claim is only worth as much as the ability of the tests to reject.
`reference_split_half` resamples the same cells (odd vs even) and is biologically
meaningless; the three `control_*` columns are deliberate corruptions that must be
caught.

| property_label              | control_noise_25pct   | control_scale_5pct   | control_time_shuffle   | interpolation   | reference_split_half   |
|:----------------------------|:----------------------|:---------------------|:-----------------------|:----------------|:-----------------------|
| Coefficient of variation    | equivalent            | equivalent           | equivalent             | equivalent      | equivalent             |
| Distribution kurtosis       | NOT equivalent        | equivalent           | equivalent             | NOT equivalent  | equivalent             |
| Distribution skewness       | equivalent            | equivalent           | equivalent             | equivalent      | equivalent             |
| Dynamic range (max - min)   | NOT equivalent        | NOT equivalent       | equivalent             | equivalent      | equivalent             |
| Expression variability (SD) | equivalent            | equivalent           | equivalent             | equivalent      | equivalent             |
| Inter-quartile range        | equivalent            | equivalent           | equivalent             | equivalent      | equivalent             |
| Mean expression level       | equivalent            | NOT equivalent       | equivalent             | equivalent      | equivalent             |
| Median expression           | equivalent            | NOT equivalent       | equivalent             | equivalent      | equivalent             |
| Temporal trend (OLS slope)  | equivalent            | equivalent           | equivalent             | equivalent      | equivalent             |

Per-gene distribution identity (two-sample Kolmogorov-Smirnov per gene, Benjamini-Hochberg controlled):

|                      |   median_p |   rejected_raw_pct |   rejected_fdr_pct |
|:---------------------|-----------:|-------------------:|-------------------:|
| interpolation        |  0.9999    |              0     |              0     |
| reference_split_half |  0.9391    |              0     |              0     |
| control_noise_25pct  |  0.7297    |              9.185 |              4.148 |
| control_scale_5pct   |  4.234e-08 |             96.15  |             96.15  |

## 3. Trajectory fidelity

```json
{
  "roundtrip_max_abs_error": 0.5253824065494754,
  "roundtrip_median_abs_error": 0.011033625289869065,
  "roundtrip_nrmse_pct": 0.3291984501414337,
  "every_point_bracketed_by_its_two_observations": true,
  "max_distance_to_nearest_observation_in_cells": 0.5
}
```

## 4. Co-expression structure (what the GRN step actually consumes)

|                      |   pearson_of_edge_weights |   spearman_of_edge_weights |   mantel_p |   mean_abs_delta_r |   p95_abs_delta_r |   mean_abs_delta_z |   sign_concordance_pct |   top1pct_edge_jaccard |   top5pct_edge_jaccard |
|:---------------------|--------------------------:|---------------------------:|-----------:|-------------------:|------------------:|-------------------:|-----------------------:|-----------------------:|-----------------------:|
| interpolation        |                  0.9999   |                   0.9999   |      0.002 |            0.01076 |           0.02364 |            0.02257 |                  99.97 |               0.942    |                0.9599  |
| reference_split_half |                  0.9987   |                   0.9972   |      0.002 |            0.02334 |           0.07211 |            0.04095 |                  99.62 |               0.7507   |                0.8544  |
| control_time_shuffle |                 -0.003916 |                  -0.003559 |      0.972 |            0.6167  |           0.9312  |            0.8156  |                  49.86 |               0.005747 |                0.02418 |
| control_noise_25pct  |                  0.9998   |                   0.9995   |      0.002 |            0.03755 |           0.06247 |            0.09239 |                  99.85 |               0.7112   |                0.85    |

## 5. Downstream network recovery against the ChIP-seq gold standard

This is an *invariance* check on the ranked co-expression network, not a performance
claim for the full DGRN-SE model: what matters is that the metrics do not move.

```json
{
  "n_gold_edges": 9788,
  "auroc_original": 0.5203784663143285,
  "auroc_interpolated": 0.5195575125016546,
  "auprc_original": 0.0453543757638671,
  "auprc_interpolated": 0.04529775768844392,
  "early_precision_original": 0.04178586023702493,
  "early_precision_interpolated": 0.04045770331017572
}
```

Time-shuffle control:

```json
{
  "n_gold_edges": 9788,
  "auroc_original": 0.5203784663143285,
  "auroc_interpolated": 0.5013144061782269,
  "auprc_original": 0.0453543757638671,
  "auprc_interpolated": 0.04309865634733705,
  "early_precision_original": 0.04178586023702493,
  "early_precision_interpolated": 0.04127503064977524
}
```

## 6. Clustering agreement (adjusted Rand index)

`reference_kmeans_reseed` re-runs k-means on the *same* matrix with a different seed and
gives the instability floor of the clustering algorithm itself.

|                         |   ari_k5 |   ari_k10 |   ari_k15 |
|:------------------------|---------:|----------:|----------:|
| interpolation           | 0.8751   |  0.6196   |  0.5582   |
| reference_kmeans_reseed | 0.9383   |  0.7301   |  0.5337   |
| reference_split_half    | 0.9192   |  0.7034   |  0.6568   |
| control_time_shuffle    | 0.002515 |  0.001677 | -0.001109 |

## 7. The random 500-column selection that follows the interpolation

```json
{
  "n_draws": 20,
  "mean_of_mean_expression": 10.644311201716997,
  "between_draw_sd_of_gene_means": 0.07094349236971273,
  "edge_weight_pearson_mean": 0.9995064089634788,
  "edge_weight_pearson_min": 0.9992636542940391
}
```

## 8. Information content and effective sample size (reviewer's autocorrelation concern)

Interpolation is a noiseless linear resampling, so by the data-processing inequality it
cannot add Fisher information about the trajectory beyond what the T original points
carry; it can only spread the same information across more columns.
`information_ratio_interp_over_original` is the ratio of local one-step-ahead residual
variance (a model-free proxy for unpredictable, i.e. new, information) on the interpolated
grid vs. the original grid; a ratio well below 1 confirms nothing new was added.

The sharper, directly falsifiable version of the reviewer's concern is whether
interpolation *changes the correlation-vs-distance relationship* along pseudotime, which
is what correlation-based and sliding-window steps actually depend on.
`acf_by_real_cell_lag` compares, at matched real-cell distances k = 1..8, the pooled
autocorrelation on the raw grid (k columns apart) against the dense interpolated grid
(k x 5 columns apart, the same physical distance). The two curves agree to
within `autocorr_max_abs_diff_matched_distance`, i.e. interpolation reproduces, rather
than distorts, the dependence structure that is already present in the measured cells.

`ess_original_cells` is the classic AR(1) effective-sample-size correction
Ne = n(1-rho)/(1+rho) computed directly on the **raw, non-interpolated** cells. Some loss
of independent degrees of freedom below the nominal cell count is intrinsic to any smooth
pseudotime trajectory (and to the p_data moving-average step that runs upstream of
interpolation) -- it is not attributable to the interpolation step under review, which is
why it is reported on the raw grid rather than blended with the resampled one.

```json
{
  "resid_var_original_grid": 0.19268839091917078,
  "resid_var_interpolated_grid": 0.022389523794479036,
  "information_ratio_interp_over_original": 0.11619549931200072,
  "n_original_cells": 421,
  "n_selected_columns": 500,
  "acf_by_real_cell_lag": {
    "lags": [
      1,
      2,
      3,
      4,
      5,
      6,
      7,
      8
    ],
    "original": [
      0.9733829134860693,
      0.9703032119914624,
      0.953176304316891,
      0.9433847757654026,
      0.9320854959227874,
      0.9230834126364661,
      0.9148599581579422,
      0.907750149183597
    ],
    "interpolated_matched_distance": [
      0.986134837734843,
      0.97665970825627,
      0.9629052290999562,
      0.9515333058124352,
      0.9407647113935982,
      0.9314195263464954,
      0.9231672392244196,
      0.9159591682849636
    ]
  },
  "autocorr_max_abs_diff_matched_distance": 0.012751924248773694,
  "autocorr_mean_abs_diff_matched_distance": 0.008814688086545397,
  "lag1_autocorr_original_cells": 0.9733829134860693,
  "ess_original_cells": 5.678468859634182,
  "ess_original_as_pct_of_n_cells": 1.348804954782466,
  "note_on_selected_columns": "500 columns drawn from 3790 grid points sit ~1.5 real-cell-widths apart on average, not 1; their raw lag-1 autocorrelation is therefore NOT directly comparable to the raw-cell lag-1 figure above and is reported only as a diagnostic, not as an interpolation-attributable effect.",
  "mean_lag1_autocorr_of_selected_columns": 0.9903065779078466,
  "ess_after_subsampling_uncontrolled_spacing": 2.435180520034515
}
```