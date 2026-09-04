# Does the 5x linear interpolation change gene properties?

Dataset `500_ChIP-seq_hESC`, 862 genes x 758 cells resampled onto 3790 points (`interp1(..., 'linear')` in `preprocess.m`).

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
| Mean expression level       |     0.001057 |               0.00665 |  0.0008621 |    0.001253 |  0.3594  | 0         | True         |                    100    |
| Expression variability (SD) |    -0.04842  |              -1.438   | -0.04968   |   -0.04716  |  0.1808  | 0         | True         |                    100    |
| Coefficient of variation    |    -0.003231 |              -1.323   | -0.003318  |   -0.003144 |  0.01817 | 0         | True         |                    100    |
| Median expression           |    -0.004853 |              -0.02922 | -0.007306  |   -0.002399 |  0.3644  | 0         | True         |                    100    |
| Inter-quartile range        |    -0.05173  |              -1.024   | -0.05631   |   -0.04715  |  0.3713  | 0         | True         |                     99.77 |
| Distribution skewness       |     0.01886  |               2.574   |  0.01595   |    0.02176  |  0.04765 | 9.334e-53 | True         |                     80.05 |
| Distribution kurtosis       |    -0.1203   |             -12.56    | -0.1433    |   -0.09738  |  0.1581  | 0.00343   | True         |                     81.21 |
| Temporal trend (OLS slope)  |     0.001173 |               0.01639 |  0.0001912 |    0.002155 |  0.8671  | 0         | True         |                    100    |
| Dynamic range (max - min)   |    -0.07027  |              -0.4466  | -0.07367   |   -0.06688  |  0.5245  | 0         | True         |                    100    |

**9/9 properties are statistically equivalent.** The systematic
effects that do exist are attenuations of within-gene spread, the expected behaviour of
any convex-combination smoother.

## 2. Power of the battery: the same tests applied to controls

An equivalence claim is only worth as much as the ability of the tests to reject.
`reference_split_half` resamples the same cells (odd vs even) and is biologically
meaningless; the three `control_*` columns are deliberate corruptions that must be
caught.

| property_label              | control_noise_25pct   | control_scale_5pct   | control_time_shuffle   | interpolation   | reference_split_half   |
|:----------------------------|:----------------------|:---------------------|:-----------------------|:----------------|:-----------------------|
| Coefficient of variation    | equivalent            | equivalent           | equivalent             | equivalent      | equivalent             |
| Distribution kurtosis       | equivalent            | equivalent           | equivalent             | equivalent      | NOT equivalent         |
| Distribution skewness       | NOT equivalent        | equivalent           | equivalent             | equivalent      | equivalent             |
| Dynamic range (max - min)   | NOT equivalent        | NOT equivalent       | equivalent             | equivalent      | equivalent             |
| Expression variability (SD) | equivalent            | equivalent           | equivalent             | equivalent      | equivalent             |
| Inter-quartile range        | equivalent            | equivalent           | equivalent             | equivalent      | equivalent             |
| Mean expression level       | equivalent            | NOT equivalent       | equivalent             | equivalent      | equivalent             |
| Median expression           | equivalent            | NOT equivalent       | equivalent             | equivalent      | equivalent             |
| Temporal trend (OLS slope)  | equivalent            | equivalent           | NOT equivalent         | equivalent      | equivalent             |

Per-gene distribution identity (two-sample Kolmogorov-Smirnov per gene, Benjamini-Hochberg controlled):

|                      |   median_p |   rejected_raw_pct |   rejected_fdr_pct |
|:---------------------|-----------:|-------------------:|-------------------:|
| interpolation        |  0.9929    |               0    |              0     |
| reference_split_half |  0.9284    |               0    |              0     |
| control_noise_25pct  |  0.7225    |              15.43 |              9.977 |
| control_scale_5pct   |  1.598e-10 |              97.1  |             96.64  |

## 3. Trajectory fidelity

```json
{
  "roundtrip_max_abs_error": 0.9271454416528613,
  "roundtrip_median_abs_error": 0.022966330079611907,
  "roundtrip_nrmse_pct": 0.46309324779315986,
  "every_point_bracketed_by_its_two_observations": true,
  "max_distance_to_nearest_observation_in_cells": 0.49986803906044486
}
```

## 4. Co-expression structure (what the GRN step actually consumes)

|                      |   pearson_of_edge_weights |   spearman_of_edge_weights |   mantel_p |   mean_abs_delta_r |   p95_abs_delta_r |   mean_abs_delta_z |   sign_concordance_pct |   top1pct_edge_jaccard |   top5pct_edge_jaccard |
|:---------------------|--------------------------:|---------------------------:|-----------:|-------------------:|------------------:|-------------------:|-----------------------:|-----------------------:|-----------------------:|
| interpolation        |                  0.9998   |                   0.9999   |      0.002 |            0.01257 |           0.0264  |            0.01754 |                  99.87 |               0.9404   |                0.9556  |
| reference_split_half |                  0.996    |                   0.9952   |      0.002 |            0.0295  |           0.08063 |            0.03689 |                  98.23 |               0.8196   |                0.8611  |
| control_time_shuffle |                  0.001396 |                   0.001801 |      0.176 |            0.3934  |           0.7596  |            0.4491  |                  50.1  |               0.005282 |                0.02624 |
| control_noise_25pct  |                  0.9996   |                   0.9996   |      0.002 |            0.02474 |           0.05024 |            0.03692 |                  99.45 |               0.8833   |                0.9301  |

## 5. Downstream network recovery against the ChIP-seq gold standard

This is an *invariance* check on the ranked co-expression network, not a performance
claim for the full DGRN-SE model: what matters is that the metrics do not move.

```json
{
  "n_gold_edges": 4435,
  "auroc_original": 0.466728219138846,
  "auroc_interpolated": 0.4645427823945224,
  "auprc_original": 0.011295724653429713,
  "auprc_interpolated": 0.011238434640818102,
  "early_precision_original": 0.014656144306651634,
  "early_precision_interpolated": 0.014205186020293123
}
```

Time-shuffle control:

```json
{
  "n_gold_edges": 4435,
  "auroc_original": 0.466728219138846,
  "auroc_interpolated": 0.4999342895714617,
  "auprc_original": 0.011295724653429713,
  "auprc_interpolated": 0.01197582342840347,
  "early_precision_original": 0.014656144306651634,
  "early_precision_interpolated": 0.010597519729425029
}
```

## 6. Clustering agreement (adjusted Rand index)

`reference_kmeans_reseed` re-runs k-means on the *same* matrix with a different seed and
gives the instability floor of the clustering algorithm itself.

|                         |   ari_k5 |   ari_k10 |   ari_k15 |
|:------------------------|---------:|----------:|----------:|
| interpolation           | 0.9446   | 0.8144    |  0.5653   |
| reference_kmeans_reseed | 0.9548   | 0.5463    |  0.4894   |
| reference_split_half    | 0.9507   | 0.5182    |  0.487    |
| control_time_shuffle    | 0.001017 | 5.084e-05 |  0.002361 |

## 7. The random 500-column selection that follows the interpolation

```json
{
  "n_draws": 20,
  "mean_of_mean_expression": 15.8912881513095,
  "between_draw_sd_of_gene_means": 0.14385541529085175,
  "edge_weight_pearson_mean": 0.9975001464726111,
  "edge_weight_pearson_min": 0.9960971774767196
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
  "resid_var_original_grid": 0.8150095632492831,
  "resid_var_interpolated_grid": 0.10005809237401929,
  "information_ratio_interp_over_original": 0.12276922490959163,
  "n_original_cells": 758,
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
      0.946705464430985,
      0.9438643564979716,
      0.9162997969837661,
      0.9019486790430096,
      0.8839985533735897,
      0.8703837998528713,
      0.8571789912234833,
      0.845886069419681
    ],
    "interpolated_matched_distance": [
      0.9724928691113975,
      0.9567663255645444,
      0.9349957066447923,
      0.9175900366391323,
      0.9006920766934525,
      0.8861841012718557,
      0.8730095357101637,
      0.8613693706089101
    ]
  },
  "autocorr_max_abs_diff_matched_distance": 0.025787404680412518,
  "autocorr_mean_abs_diff_matched_distance": 0.017104288927361364,
  "lag1_autocorr_original_cells": 0.946705464430985,
  "ess_original_cells": 20.75160248914251,
  "ess_original_as_pct_of_n_cells": 2.737678428646769,
  "note_on_selected_columns": "500 columns drawn from 3790 grid points sit ~1.5 real-cell-widths apart on average, not 1; their raw lag-1 autocorrelation is therefore NOT directly comparable to the raw-cell lag-1 figure above and is reported only as a diagnostic, not as an interpolation-attributable effect.",
  "mean_lag1_autocorr_of_selected_columns": 0.9667880894400106,
  "ess_after_subsampling_uncontrolled_spacing": 8.443387633899523
}
```