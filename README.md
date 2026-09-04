# DGRN-SE: Stability-aware Inference of Gene Regulatory Networks and Sensitive Genes from scRNA-seq Data

## Framework Overview

![DGRN-SE Framework](images/framework.png)

**Fig. 1** Schematic overview of the DGRN-SE framework. The methodology integrates two sequential components: (1) GRN reconstruction via an enhanced Graph Autoencoder (GAE) that combines prior knowledge and expression data through a graph convolutional encoder and a scoring-based decoder, and (2) entropy-driven sensitive gene mining, in which network entropy dynamics are modeled under perturbation using the ARNN-LNE algorithm. Key regulatory genes and their combinations are subsequently identified through statistical screening of entropy variation patterns.

---

## 1. System Requirements

- **MATLAB** R2024a (or later) on Windows 11
- **Python** 3.10/3.11 for the core pipeline, **Python 3.12** for the GO-enrichment step (see §1a)
  - Core pipeline: `torch`, `pandas`, `numpy`, `scipy`, `scikit-learn`, `networkx`, `matplotlib`, `openpyxl`
  - Data pipeline (`0.Data_pipeline/`): `pandas`, `numpy`
  - GO analysis (`GeneFEAST-main/`): `genefeast` (pulls in `goatools`, `seaborn`, `upsetplot`, `pycircos`, ...), `pandas`, `numpy`, `scipy`, `networkx`, `matplotlib`
- **R** 4.x (optional, only for Step 2 of `0.Data_pipeline/` — full GEO rebuild)
  - Packages: `slingshot`, `SingleCellExperiment`, `destiny`, `scran`, `gam`, `data.table`, `Rtsne`, `cluster`

> The GAE encoder shipped in this repo (`GCNtest.py`) is implemented with
> plain `torch.nn` layers; it does not import `torch_geometric`, so PyTorch
> Geometric is not required to reproduce the provided scripts.

### 1a. Reproducibility artifacts (pinned environment, demo, one-shot runner)

| Artifact | Purpose |
|---|---|
| [`requirements.txt`](requirements.txt) | pip-pinned Python environment for the whole repo (core pipeline pins, plus a documented optional block for the GeneFEAST/R steps) |
| [`environment.yml`](environment.yml) | conda equivalent of `requirements.txt` (env name `dgrn-se`, Python 3.10) |
| [`demo/DGRN_SE_Demo.ipynb`](demo/DGRN_SE_Demo.ipynb) | end-to-end demo notebook on the hESC dataset (live GAE + GO-enrichment steps; MATLAB steps loaded from provided outputs) |
| [`run_pipeline.py`](run_pipeline.py) | CLI orchestrator that runs every pipeline step (Python steps directly, MATLAB steps via `matlab -batch`) in order |

**Quick start:**

```bash
# 1. Core environment
conda env create -f environment.yml && conda activate dgrn-se
# or: pip install -r requirements.txt

# 2. Try the demo notebook
jupyter lab demo/DGRN_SE_Demo.ipynb

# 3. Or run the full pipeline end-to-end
python run_pipeline.py --list
python run_pipeline.py                # every step, hESC, cluster k1
python run_pipeline.py --skip-matlab  # Python-only steps (data pipeline, GAE, GO enrichment)

# 4. GO-enrichment step needs its own env (Python ==3.12.* exactly, pinned
#    by the `genefeast` package) — see the OPTIONAL block in requirements.txt
python -m venv GeneFEAST-main/genefeast_env
GeneFEAST-main/genefeast_env/Scripts/activate   # Windows
pip install genefeast==1.0.1
```

---

## 2. Overview

DGRN-SE is a computational framework for inferring dynamic gene regulatory networks and identifying sensitive genes and gene combinations from single-cell RNA sequencing (scRNA-seq) data.

The pipeline integrates:
- Wavelet-based data preprocessing
- K-means++ clustering
- Graph autoencoder-based network construction
- Network entropy analysis
- Perturbation-based sensitivity evaluation
- Subnetwork exploration

The framework is validated on three datasets: **hESC**, **mESC**, and **GM**. The main difference between dataset programs lies in the different input data. The following file descriptions apply to all three datasets.

---

## 3. Repository Structure

`500_ChIP-seq_<dataset>/` is the general, multi-dataset layout. **This
checked-in copy of the repo holds the hESC dataset directly at the repo
root** (a flat, single-dataset layout — i.e. `1.Data preprocessing/` instead
of `500_ChIP-seq_hESC/1.Data preprocessing/`); `run_pipeline.py` and the
GeneFEAST scripts auto-detect whichever layout is present.

```
DGRN-SE/
│
├── environment.yml, requirements.txt  # Core Python env (see §1a)
├── run_pipeline.py                    # End-to-end pipeline orchestrator (see §1a)
├── demo/
│   └── DGRN_SE_Demo.ipynb             # Demo notebook (see §1a)
├── 0.Data_pipeline/                   # Data preparation pipeline (GEO → 6 input CSVs)
├── 500_ChIP-seq_hESC/                 # hESC dataset analysis (multi-dataset layout only)
│   ├── 1.Data preprocessing/
│   ├── 2.kmeans++/
│   ├── 3.Build a gene network/
│   ├── 4.Identify sensitive genes and gene combinations/
│   └── 5.Draw gene subnetworks/
├── 500_ChIP-seq_mESC/                 # mESC dataset analysis (same structure)
├── 500_ChIP-seq_mHSC-GM/              # mHSC-GM dataset analysis (same structure)
├── GeneFEAST-main/                    # GO enrichment analysis & supplementary figures
│   ├── GeneFEAST-main/                # Official GeneFEAST tool (upstream repo)
│   ├── 1.convert_enrichr_to_genefeast.py
│   ├── 2.build_gene_summary_table.py
│   ├── 3.compare_enrichment_vs_original_network.py
│   ├── 4.draw_go_network.py
│   ├── 5.generate_supp_figs.py
│   ├── 6.threshold_comparison.py
│   ├── cluster_config.py
│   └── hESC_k1_output/                # GeneFEAST reports and supplementary figures
├── images/                            # Figures and diagrams
├── plot/                              # Plotting utilities and visualization scripts
└── Readme.txt                         # Legacy readme
```

---

## 4. File Descriptions

### 4.0 Data Pipeline &nbsp;(`0.Data_pipeline/`)

The six CSV files consumed by `1.Data preprocessing/` are produced by this
folder's pipeline. **Full details are in `0.Data_pipeline/README.md`.**

#### How the six input CSVs are generated

```
NCBI GEO raw data   +   Zenodo BEELINE-data.zip / BEELINE-Networks.zip
        ↓
0.Data_pipeline/run_all_generateExpInputs.py
        ↓
500_ChIP-seq_hESC-ExpressionData.csv      (~910 genes  × 758 cells)
500_ChIP-seq_hESC-network.csv             (~4,526 TF→target edges)
500_ChIP-seq_mESC-ExpressionData.csv      (~1,120 genes × 421 cells)
500_ChIP-seq_mESC-network.csv             (~29,613 TF→target edges)
500_ChIP-seq_mHSC-GM-ExpressionData.csv   (~632 genes  × 889 cells)
500_ChIP-seq_mHSC-GM-network.csv          (~7,364 TF→target edges)
```

The pipeline has three steps:

| Step | Script | What it does |
|------|--------|--------------|
| 1 | `01_download_GEO.py` | Download raw expression files from NCBI GEO into `raw_data/` |
| 2 | `02_beeline_preprocess.R` | log(1+x) transform, gene filter, Slingshot pseudotime, GAM gene ordering → `zenodo_style/` |
| 3 | `run_all_generateExpInputs.py` | Bonferroni-filtered gene selection (all significant TFs + top 500 non-TF genes by variance), network pruning → 6 CSVs |

**Quickest path on Windows (Steps 1–2 already done, or using Zenodo
pre-built files):**

```powershell
# Using official Zenodo BEELINE-data (default):
python 0.Data_pipeline/run_all_generateExpInputs.py --copy-to-project

# Or with local zenodo_style/ from Step 2:
.\0.Data_pipeline\03_run_generateExpInputs.ps1
```

The six output CSVs are written to `0.Data_pipeline/` and copied to each
`500_ChIP-seq_*/1.Data preprocessing/` folder.

---

### 4.1 Data Preprocessing &nbsp;(`1.Data preprocessing/`)

**Scripts:**

| File | Description |
|------|-------------|
| `preprocess.m` | Main script for data preprocessing |
| `p_data.m` | Preprocessing function (zero-value averaging, moving average smoothing) |
| `calcRb.m` | Calculates RB values for gene expression |
| `detectStableInterval.m` | Detects stable time intervals in gene expression |
| `judgeStability.m` | Judges stability of gene expression intervals |
| `preWAVE.m` | Processes time-series data using wavelet transforms |

**Data Files:**

| File | Description |
|------|-------------|
| `500_ChIP-seq_(dataset)-ExpressionData.csv` | Raw expression data for processing |
| `500_ChIP-seq_(dataset)-network.csv` | Validated gene-gene interaction network |
| `t_wavelet-(dataset).mat` | Post-processing data from preprocessing |
| `t_wavelet-(dataset)-ori.mat` | Original wavelet-processed data |
| `processed_data_numeric_labels_wavelet-(dataset).xlsx` | Processed data with labels |

---

### 4.2 K-means++ Clustering &nbsp;(`2.kmeans++/`)

**Scripts:**

| File | Description |
|------|-------------|
| `kmeans_plusplus1.m` | K-means++ clustering algorithm script |
| `transition.m` | Transforms gene expression time series into gene dynamics (expression distribution) functions |
| `setHandel.m` | Sets the drawing window size |
| `outpng.m` | Exports figures as PNG images |

**Output Files:**

| File | Description |
|------|-------------|
| `kmeans_wavelet-(dataset).mat` | K-means++ clustering results on wavelet data |
| `kmeans_wavelet-(dataset).fig` | Visualization of clustering results |

---

### 4.3 Gene Network Construction &nbsp;(`3.Build a gene network/`)

**Scripts:**

| File | Description |
|------|-------------|
| `GCNtest.py` | Implements a graph autoencoder (GAE) to reconstruct gene interaction networks from preprocessed data and validated edges |
| `getpre.m` | Generates `prewavelet-kx-(dataset).mat` files |
| `outpng.m` | Exports figures as PNG images |

**Output Files:**

| File | Description |
|------|-------------|
| `prewavelet-kx-(dataset).mat` | Network construction results for Class x |
| `(dataset)-averaged_final_adj-kx.xlsx` | Averaged adjacency matrices per class |
| `(dataset)-maprho-kx.xlsx` | Correlation mapping matrices per class |
| `(dataset)-averaged_final_adj-merge.xlsx` | Merged adjacency matrix |
| `(dataset)-maprho-merge.xlsx` | Merged correlation mapping |
| `merged_data-(dataset).mat` | Merged data across all classes |

---

### 4.4 Identify Sensitive Genes and Gene Combinations &nbsp;(`4.Identify sensitive genes and gene combinations/`)

#### 4.4.1 Initial Network Entropy Index Calculation &nbsp;(`4.1.Initial network entropy index calculation/`)

**Scripts:**

| File | Description |
|------|-------------|
| `c_index0.m` | Calculates the initial network entropy index |
| `refine_Main_ARNN.m` | ARNN (Auto-Regressive Neural Network) function |
| `NN_F2.m` | Data processing function for ARNN prediction |
| `Stem3D.m` | Draws 3D stem diagrams |

**Output Files:**

| File | Description |
|------|-------------|
| `error.mat` | ARNN prediction error |
| `init_indext_wavelet-kx-(dataset).mat` | Initial network entropy for Class x |

#### 4.4.2 Disturbance Handling &nbsp;(`4.2.Disturbance handling/`)

**Scripts:**

| File | Description |
|------|-------------|
| `raodong_point.m` | Perturbs each gene at varying degrees and evaluates the significance of impact on the system |
| `Butterfly.m` | Draws butterfly diagrams |
| `StackedButterflyPlot.m` | Draws stacked butterfly diagrams |

**Output Files:**

| File | Description |
|------|-------------|
| `adduwaveletkx-500-(all)-(dataset)` | Perturbation results for Class x |

#### 4.4.3 Subnetwork Exploration &nbsp;(`4.3.Subnetwork exploration/`)

**Scripts:**

| File | Description |
|------|-------------|
| `final_test.m` | Generates subgraph vertex combinations, performs perturbation processing, and identifies functional influence of gene combinations |
| `net_train.m` | Calculates initial network entropy for subgraphs |

**Output Files:**

| File | Description |
|------|-------------|
| `final_result1_wavelet-kx(t)-(dataset).mat` | Subnetwork analysis results for Class x |

---

### 4.5 Gene Subnetwork Visualization &nbsp;(`5.Draw gene subnetworks/`)

**Scripts:**

| File | Description |
|------|-------------|
| `Gplot.m` | Draws gene subnetwork diagrams |
| `setHandel.m` | Sets the drawing window size |
| `outpng.m` | Exports figures as PNG images |

**Output Files:**

| File | Description |
|------|-------------|
| `Subnets1.png` | Example subnetwork visualization |
| `geneconb-(dataset).fig` | Gene combination subnetwork figures |

---

### 4.6 Plotting Utilities &nbsp;(`plot/`)

**Scripts:**

| File | Description |
|------|-------------|
| `bar_plot.m` | Main script for clustered grouped bar charts |
| `bar_figure.m` | Function for drawing clustered grouped bar charts |
| `psortBar.m` | Draws histogram of average p-values for gene combinations |
| `FilledPlot3.m` | Function for 3D filled line charts |
| `t_FilledPlot3.m` | Script for 3D filled line chart of gene expression (TPM) of each sensitive gene |
| `SankeyChart.m` | Function for drawing Sankey diagrams |
| `SankeyPlot.m` | Script for Sankey diagram of relationships between sensitive genes and diseases |

**Data Files:**

| File | Description |
|------|-------------|
| `data-(dataset).xlsx` | Data tables required for Sankey diagrams |

---

### 4.7 GO Enrichment Analysis &nbsp;(`GeneFEAST-main/`)

This folder contains the downstream GO enrichment analysis and supplementary
figure generation for the hESC k1 (and planned k2) subnetwork. It uses the
[GeneFEAST](https://github.com/avigailtaylor/GeneFEAST) tool to summarise
and visualise functional enrichment results.

#### How the GO enrichment results are produced

```
prewavelet-k1-hESC.mat          (output of Step 3 → getpre.m in 3.Build a gene network)
        ↓  [submit k1 gene list to Enrichr]
GO_Biological_Process_2026_table.txt   (downloaded from Enrichr manually)
        ↓  1.convert_enrichr_to_genefeast.py
GO_BP_hESC_k1_basic.csv               (GeneFEAST-format FEA CSV)
        ↓  GeneFEAST tool (hESC_k1_setup.yml)
hESC_k1_output/                        (HTML reports, heatmaps, silhouette plots)
```

#### Scripts (run in order for each cluster)

| Script | Input | Output | What it does |
|--------|-------|--------|--------------|
| `cluster_config.py` | — | — | Shared path configuration for k1 / k2; all other scripts import this |
| `1.convert_enrichr_to_genefeast.py` | `GO_Biological_Process_2026_table.txt` (Enrichr TSV, manual download) | `GO_BP_hESC_k1_basic.csv` | Filters GO terms at adj. p < 0.05, reformats gene lists to GeneFEAST CSV |
| `2.build_gene_summary_table.py` | `prewavelet-k1-hESC.mat`, `hESC_k1_goi.csv`, `GO_BP_hESC_k1_basic.csv` | `hESC_k1_gene_summary.csv`, `hESC_k1_sensitive_genes.csv` | Merges log2FC, network degree, expression variability, and GO term count per gene; computes a composite sensitivity score |
| `3.compare_enrichment_vs_original_network.py` | `prewavelet-k1-hESC.mat`, `GO_BP_hESC_k1_basic.csv` | `hESC_k1_network_precision_report.csv`, `hESC_k1_network_precision_summary.txt` | Builds a GO co-annotation network and compares it to the GCN maprho network (precision / recall / F1) |
| `4.draw_go_network.py` | `prewavelet-k1-hESC.mat`, `GO_BP_hESC_k1_basic.csv`, `hESC_k1_gene_summary.csv` | `hESC_k1_output/FigS_GO_network.png` | Draws the GO co-annotation network (edge weight ∝ shared GO terms); highlights top-5 GO-enriched genes |
| `5.generate_supp_figs.py` | same as above + hardcoded metrics | `hESC_k1_output/FigS1_network_consistency.png/.eps` | Generates Fig. S1 (4-panel): edge overlap bar chart, overall P/R/F1, per-gene F1 top-10, GO co-annotation network |
| `6.threshold_comparison.py` | `hESC_k1_goi.csv`, `GO_BP_hESC_k1_basic.csv`, `500_ChIP-seq_hESC-network.csv`, adjacency xlsx / mat | `../threshold_validation_output/threshold_metrics.csv`, `threshold_F1_curve.png/.eps` | Multi-threshold validation (τ = 0.4–0.8): computes Precision / Recall / F1 vs ChIP-seq gold standard and GO co-annotation; plots F1 curves and edge-count bar chart |

**Run order for hESC k1:**

```bash
cd GeneFEAST-main

# 0. (Manual) Submit k1 gene list to https://maayanlab.cloud/Enrichr/
#    → download GO Biological Process 2026 table as GO_Biological_Process_2026_table.txt

python 1.convert_enrichr_to_genefeast.py --cluster k1
python 2.build_gene_summary_table.py
python 3.compare_enrichment_vs_original_network.py --cluster k1

# Run GeneFEAST on the converted FEA CSV:
cd GeneFEAST-main
python -m genefeast hESC_k1_setup.yml

cd ..
python 4.draw_go_network.py
python 5.generate_supp_figs.py
python 6.threshold_comparison.py
```

To analyse k2, re-run steps 1 and 3 with `--cluster k2` after preparing
`GO_Biological_Process_2026_table -k2.txt` and `hESC_k2_goi.csv`.

#### Key intermediate and output files

| File | Description |
|------|-------------|
| `GO_Biological_Process_2026_table.txt` | Raw Enrichr GO BP 2026 results for k1 genes (296 terms before filtering) |
| `hESC_k1_goi.csv` | Genes of interest with log2FC values for k1 |
| `GO_BP_hESC_k1_basic.csv` | GeneFEAST-format FEA input (adj. p < 0.05 filtered) |
| `hESC_k1_gene_summary.csv` | Per-gene table: log2FC, network degree, expression variability, GO term count, composite sensitivity score |
| `hESC_k1_sensitive_genes.csv` | Top sensitive genes (score ≥ median + 0.15 or top 10) |
| `hESC_k1_network_precision_report.csv` | Per-gene P / R / F1 comparing GO co-annotation vs GCN |
| `hESC_k1_network_precision_summary.txt` | Overall and strict GO vs GCN network comparison summary |
| `hESC_k1_setup.yml` | GeneFEAST configuration for hESC k1 |
| `hESC_k1_output/` | GeneFEAST HTML reports, silhouette / parameter-comparison plots, heatmaps, `FigS_GO_network.png`, `FigS1_network_consistency.png` |

#### Sensitivity score formula (Script 2)

```
sensitivity_score = 0.35 × |log2FC|_norm
                  + 0.25 × network_degree_norm
                  + 0.20 × expr_std_norm
                  + 0.20 × GO_term_count_norm
```

All four components are min-max normalised to [0, 1] before weighting.

---

## 5. Execution Pipeline

Run the scripts in the following order:

```
Step 0:  0.Data_pipeline/run_all_generateExpInputs.py
           → Generate six input CSVs (ExpressionData + network) for all datasets
           ↓
Step 1:  preprocess.m             →  Data preprocessing (wavelet transform)
           ↓
Step 2:  kmeans_plusplus1.m       →  K-means++ clustering
           ↓
Step 3:  GCNtest.py               →  Gene network reconstruction via GAE
           ↓
Step 4:  getpre.m                 →  Generate prewavelet-kx-(dataset).mat per cluster
           ↓
Step 5:  c_index0.m               →  Initial network entropy calculation
           ↓
Step 6:  raodong_point.m          →  Gene perturbation analysis
           ↓
Step 7:  final_test.m             →  Subnetwork exploration & sensitive gene identification
           ↓
Step 8:  GeneFEAST-main/ pipeline →  GO enrichment analysis & supplementary figures
           (1.convert → 2.build → GeneFEAST → 3.compare → 4.draw → 5.generate_supp)
```

> **Note:** The `.mat` files in different folders need to be updated/transferred between steps during operation. Ensure the output `.mat` files from each step are copied to the appropriate input folder for the next step.

> **Automated version:** `run_pipeline.py` runs Steps 0–9 above in order,
> copying the `.mat`/output files between folders automatically, invoking
> MATLAB via `matlab -batch` for the `.m` steps (or skipping them with
> instructions if MATLAB isn't on `PATH`). See §1a for setup and usage.

---

## 6. Notes

- The `(dataset)` placeholder refers to the specific dataset being analyzed (e.g., `hESC`, `mESC`, or `GM`).
- The `kx` notation refers to the cluster class index (e.g., `k1`, `k2`, ..., `k8`).
- Figures and tables generated during the study are compiled in accompanying supplementary documents.