# 0. Data Pipeline — From GEO Raw Data to Project CSV Files

This folder contains the complete data preparation pipeline that reproduces
the six input CSV files used in the DGRN-SE analysis.

---

## Pipeline Overview

```
NCBI GEO (3 accessions)
        ↓  01_download_GEO.py
raw_data/
  hESC/ GSE75748_sc_time_course_ec.csv          (Chu et al. 2016)
  mESC/ GSE98664_tpm_..._time_course.txt        (Hayashi et al. 2018)
  mHSC/ GSE81682_HTSeq_counts.txt               (Nestorowa et al. 2016)
        ↓  02_beeline_preprocess.R
zenodo_style/
  hESC/     ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
  mESC/     ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
  mHSC-GM/  ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
        +
BEELINE-Networks/BEELINE-Networks/
  human-tfs.csv  mouse-tfs.csv
  Networks/human/hESC-ChIP-seq-network.csv   (436,563 edges)
  Networks/mouse/mESC-ChIP-seq-network.csv
  Networks/mouse/mHSC-ChIP-seq-network.csv
        ↓  run_all_generateExpInputs.py  (calls generateExpInputs.py)
Project input files (6 CSVs, saved in 0.Data_pipeline/ and copied to
each 500_ChIP-seq_*/1.Data preprocessing/):
  500_ChIP-seq_hESC-ExpressionData.csv       ~910 genes  × 758 cells
  500_ChIP-seq_hESC-network.csv              ~4,526 TF→target edges
  500_ChIP-seq_mESC-ExpressionData.csv       ~1,120 genes × 421 cells
  500_ChIP-seq_mESC-network.csv              ~29,613 TF→target edges
  500_ChIP-seq_mHSC-GM-ExpressionData.csv    ~632 genes  × 889 cells
  500_ChIP-seq_mHSC-GM-network.csv           ~7,364 TF→target edges
```

> **Recommended shortcut (skip Steps 1–2):** download the pre-built
> `BEELINE-data.zip` directly from Zenodo (see [BEELINE-data](#beeline-data)
> below) and run only Step 3. This guarantees byte-identical output and avoids
> the computationally intensive R preprocessing.

---

## Scripts

| Script | Language | Role |
|--------|----------|------|
| `01_download_GEO.py` | Python 3 | Step 1 — download raw GEO expression files |
| `02_beeline_preprocess.R` | R | Step 2 — log-transform, filter, pseudotime, GAM gene ordering |
| `run_all_generateExpInputs.py` | Python 3 | **Step 3 (main)** — generate the 6 output CSVs for all 3 datasets |
| `03_run_generateExpInputs.ps1` | PowerShell | Step 3 (Windows launcher) — calls `run_all_generateExpInputs.py` with `--zenodo-dir zenodo_style` and `--copy-to-project` |
| `generateExpInputs.py` | Python 3 | Core gene-selection logic called by `run_all_generateExpInputs.py` |

---

## Input Directories — Where Each One Comes From

### `raw_data/`

**Created by:** `01_download_GEO.py`

Running `python 01_download_GEO.py` fetches three supplementary expression files
from NCBI GEO FTP and saves them here:

```
raw_data/
├── hESC/  GSE75748_sc_time_course_ec.csv
├── mESC/  GSE98664_tpm_sailfish_mergedGTF_RamDA_mESC_differentiation_time_course.txt
└── mHSC/  GSE81682_HTSeq_counts.txt
```

> **Before running:** verify the exact supplementary filenames for GSE98664 and
> GSE81682 at their GEO pages and update the `url` fields in `01_download_GEO.py`
> if needed.

---

### `BEELINE-data/`

**Created by:** manually downloading and extracting the official Zenodo archive.

This directory contains the **pre-built BEELINE intermediate files** published
alongside Pratapa et al. 2020. It is the recommended starting point for Step 3
because it guarantees exact reproducibility without running the R preprocessing.

**How to obtain:**

1. Go to: <https://doi.org/10.5281/zenodo.3378975>
2. Download **`BEELINE-data.zip`**
3. Extract it into `0.Data_pipeline/` so the layout becomes:

```
BEELINE-data/
└── BEELINE-data/
    └── inputs/
        └── scRNA-Seq/
            ├── hESC/    ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
            ├── mESC/    ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
            ├── mHSC-GM/ ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
            ├── mHSC-E/  ...
            ├── mHSC-L/  ...
            ├── hHep/    ...
            └── mDC/     ...
```

`run_all_generateExpInputs.py` reads from this directory by **default**
(no extra flags required).

---

### `BEELINE-Networks/`

**Created by:** manually downloading and extracting the official Zenodo archive
(same Zenodo record as `BEELINE-data`).

This directory contains TF lists and ChIP-seq ground-truth regulatory networks
from Pratapa et al. 2020.

**How to obtain:**

1. Go to: <https://doi.org/10.5281/zenodo.3378975>
2. Download **`BEELINE-Networks.zip`**
3. Extract it into `0.Data_pipeline/` so the layout becomes:

```
BEELINE-Networks/
└── BEELINE-Networks/
    ├── human-tfs.csv
    ├── mouse-tfs.csv
    └── Networks/
        ├── human/
        │   ├── hESC-ChIP-seq-network.csv   (436,563 edges)
        │   ├── HepG2-ChIP-seq-network.csv
        │   ├── Non-specific-ChIP-seq-network.csv
        │   └── STRING-network.csv
        └── mouse/
            ├── mESC-ChIP-seq-network.csv
            ├── mHSC-ChIP-seq-network.csv
            ├── mDC-ChIP-seq-network.csv
            ├── mESC-lofgof-network.csv
            ├── Non-Specific-ChIP-seq-network.csv
            └── STRING-network.csv
```

Both `run_all_generateExpInputs.py` and `03_run_generateExpInputs.ps1` require
this directory and will report an error listing any missing files at startup.

---

### `zenodo_style/`

**Created by:** `02_beeline_preprocess.R` (Step 2 of the full GEO pipeline).

This directory mirrors the layout of `BEELINE-data/inputs/scRNA-Seq/` but is
generated locally from the GEO raw data downloaded in Step 1.

```
zenodo_style/
├── hESC/     ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
├── mESC/     ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
└── mHSC-GM/  ExpressionData.csv  GeneOrdering.csv  PseudoTime.csv
```

`03_run_generateExpInputs.ps1` reads from `zenodo_style/` (passed via
`--zenodo-dir zenodo_style`). If you only ran Step 2 partially, the missing
files will be listed as errors when Step 3 starts.

> **Note:** `02_beeline_preprocess.R` reconstructs the BEELINE preprocessing
> from the published Methods. Minor numerical differences from Slingshot's
> random seed may make `zenodo_style/` differ slightly from the official
> `BEELINE-data/` files.

---

## Data Sources

### Expression Data (GEO)

| Dataset | GEO | Paper | Cells | Time Points |
|---------|-----|-------|-------|-------------|
| hESC | [GSE75748](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75748) | Chu et al. 2016, *Genome Biology* | 758 H9 hESC | 0/12/24/36/72/96 h |
| mESC | [GSE98664](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98664) | Hayashi et al. 2018, *Nat Commun* | 421 mESC | 0/12/24/48/72 h |
| mHSC | [GSE81682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81682) | Nestorowa et al. 2016, *Blood* | 1,656 HSPCs | continuous |

### Regulatory Networks + TF Lists (Zenodo)

> Pratapa A et al. (2020) *Nature Methods* 17:147–154.
> doi: [10.1038/s41592-019-0690-6](https://doi.org/10.1038/s41592-019-0690-6)
> Data: [10.5281/zenodo.3378975](https://doi.org/10.5281/zenodo.3378975)

Network edges derived from ENCODE, ChIP-Atlas, and ESCAPE ChIP-seq data.
TF lists compiled from RegNetwork, TRRUST, and DoRothEA.

---

## Step-by-Step Instructions

### Prerequisites

**Python packages:**
```
pip install pandas numpy
```

**R packages** (installed automatically by `02_beeline_preprocess.R`):
```
slingshot, SingleCellExperiment, destiny, scran   (Bioconductor)
gam, data.table, Rtsne, cluster                   (CRAN)
```

---

### Step 1 — Download raw GEO data

```bash
python 01_download_GEO.py
```

Outputs to `raw_data/hESC/`, `raw_data/mESC/`, `raw_data/mHSC/`.

---

### Step 2 — BEELINE preprocessing

```r
# In R:
source("02_beeline_preprocess.R")
```

This script:
1. Applies `log(1+x)` to raw counts
2. Removes genes expressed in fewer than 10% of cells
3. Runs **Slingshot** to infer pseudotime (hESC: 0h→96h; mESC: 0h→72h; mHSC: DiffusionMap→Slingshot)
4. Fits a **GAM** per gene along pseudotime to compute p-values and variance
5. Writes `ExpressionData.csv`, `GeneOrdering.csv`, `PseudoTime.csv` into `zenodo_style/`

> **Shortcut:** skip Steps 1–2 entirely by downloading `BEELINE-data.zip` from
> Zenodo (see [BEELINE-data](#beeline-data) above).

---

### Step 3 — Generate 500-gene input files

**Option A — Python (recommended, works on all platforms):**

```bash
# Uses BEELINE-data/ as default input (Zenodo official files):
python run_all_generateExpInputs.py

# Also copy outputs to each 500_ChIP-seq_*/1.Data preprocessing/ folder:
python run_all_generateExpInputs.py --copy-to-project

# Use zenodo_style/ instead (output of Step 2):
python run_all_generateExpInputs.py --zenodo-dir zenodo_style --networks-dir BEELINE-Networks\BEELINE-Networks --copy-to-project

# Reproduce the legacy ~1,027-gene mESC benchmark:
python run_all_generateExpInputs.py --legacy-benchmark
```

**Option B — PowerShell (Windows, uses zenodo_style/ from Step 2):**

```powershell
.\03_run_generateExpInputs.ps1
# With legacy benchmark:
.\03_run_generateExpInputs.ps1 --legacy-benchmark
```

> If PowerShell blocks execution, run once in an admin shell:
> `Set-ExecutionPolicy -ExecutionPolicy RemoteSigned -Scope CurrentUser`

**What `run_all_generateExpInputs.py` does internally:**

For each of the three datasets (hESC, mESC, mHSC-GM):
1. Reads `ExpressionData.csv` and `GeneOrdering.csv`
2. Applies Bonferroni-corrected p-value cutoff (`pVal = 0.01`) to filter significantly varying genes
3. Force-includes **all significant TFs**; selects top **500** non-TF genes by variance
4. Subsets the expression matrix to the final gene set → `*-ExpressionData.csv`
5. Filters the ChIP-seq network to genes in the final set → `*-network.csv`
6. For hESC: fixes `C{n}orf{m}` → `C{n}ORF{m}` gene name casing
7. For mouse datasets: harmonizes gene symbol capitalisation to match the expression matrix

**Output dimensions (using Zenodo BEELINE-data, default mode):**

| Dataset | ExpressionData | network |
|---------|---------------|---------|
| hESC    | ~910 genes × 758 cells  | ~4,526 edges  |
| mESC    | ~1,120 genes × 421 cells | ~29,613 edges |
| mHSC-GM | ~632 genes × 889 cells  | ~7,364 edges  |

> **Legacy mode** (`--legacy-benchmark`): mESC uses `numGenes=490` and excludes
> 83 newer TF annotations, yielding ~1,027 genes and ~24,346 edges to match the
> original BEELINE 2020 benchmark.

---

## Notes on Reproducibility

- **Step 1→2 (GEO→zenodo_style)**: BEELINE authors did not publish the original
  preprocessing scripts. `02_beeline_preprocess.R` reconstructs the procedure from
  the Online Methods of Pratapa et al. 2020. Minor differences (e.g. from Slingshot's
  random seed) may occur compared to the Zenodo official files.

- **Step 2→3 (Zenodo→6 CSVs)**: `run_all_generateExpInputs.py` uses the original
  `generateExpInputs.py` logic without modification. Starting from the official
  `BEELINE-data.zip` guarantees byte-identical output.

- **Repeated runs of Step 3 are deterministic**: given the same input files,
  `run_all_generateExpInputs.py` always produces identical output (verified).

- **ps1 vs Python**: `03_run_generateExpInputs.ps1` calls
  `run_all_generateExpInputs.py` with `--zenodo-dir zenodo_style`. If you point
  both at the same input directory the outputs are byte-for-byte identical.
