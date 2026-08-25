# Spatial Transcriptomics Analysis Pipeline

End-to-end Visium spatial transcriptomics pipeline from raw Space Ranger
outputs to cell type deconvolution. Implements spatially-aware QC,
SCTransform normalisation, dimensionality reduction, Moran's I spatially
variable gene detection, cluster marker identification, and RCTD-based
cell type proportion estimation using a matched published scRNA-seq reference.

Designed to characterise spatial tissue architecture, resolve transcriptionally
distinct microenvironments, and quantify cell type co-localisation within
intact tissue sections.

Demonstrated on: 10x Genomics V1 Breast Cancer Block A Section 1
(3,797 spots · 21,129 genes · 10 spatial clusters · 9 cell types deconvolved via RCTD)

## Repository Structure

```
├── spatial_transcriptomics_pipeline.R   # Complete end-to-end pipeline
├── 03_save_all_outputs.R                # Export all plots, tables, and zip archive
└── README.md
```

## Pipeline Overview

### Data Input
- **Visium dataset:** Any 10x Genomics Visium dataset with Space Ranger outputs
  (filtered feature-barcode matrix + spatial folder)
- **Deconvolution reference:** Any matched scRNA-seq dataset with cell type labels
  (MTX format + metadata CSV with `celltype_major` column)

Supply dataset-specific parameters in `SECTION 0` of the pipeline script.

### Steps

| Step | Method | Tool |
|------|--------|------|
| Data loading | Read10X + spatial image integration | Seurat v5 |
| QC | Per-spot nFeature / nCount / MT filtering | Seurat |
| Normalisation | SCTransform (poisson, v2) | Seurat / glmGamPoi |
| Dimensionality reduction | PCA (50 PCs) + UMAP | Seurat |
| Clustering | KNN graph + Louvain community detection | Seurat |
| Spatially variable genes | Moran's I spatial autocorrelation | ape / Rfast2 |
| Cluster markers | Wilcoxon Rank Sum (PrepSCTFindMarkers) | Seurat |
| Deconvolution | RCTD full mode | spacexr |
| Composition analysis | Cluster × cell type proportion heatmap | pheatmap |

### Key Design Choices

**SCTransform over LogNormalize**
Visium spots capture 2–10 cells, producing highly variable UMI counts across
spots. SCTransform's regularised negative binomial regression handles this
depth variation more robustly than library-size normalisation.

**Moran's I for spatially variable genes**
Moran's I is a spatial autocorrelation statistic measuring whether gene
expression is more similar between adjacent spots than expected by chance.
This is more spatially principled than variance-based HVG selection and
directly captures tissue-level expression patterning.

**RCTD for deconvolution**
RCTD (Robust Cell Type Decomposition) was benchmarked as top-performing for
Visium in Cable et al. 2022 (Nature Biotechnology). Full mode estimates
proportions across all reference cell types per spot - appropriate for the
multicellular nature of Visium capture areas.

**Reference subsampling strategy**
Large scRNA-seq references (>50,000 cells) are subsampled to a configurable
number of cells per type (`REF_CELLS_PER_TYPE`, default 200). This preserves
cell type transcriptional signatures while ensuring reproducibility on
standard compute environments without specialised HPC infrastructure.

**Sequential parallelisation**
`plan("sequential")` is set throughout to prevent parallel worker memory
overflow when running on memory-limited environments. For high-RAM systems,
this can be changed to `plan("multisession")` for faster execution.

## Requirements

```r
# CRAN
install.packages(c("Seurat", "ggplot2", "patchwork", "dplyr",
                   "Matrix", "pheatmap", "future", "ape"))

# Bioconductor
BiocManager::install("glmGamPoi")

# GitHub
devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
```

> **Note on Moran's I performance:** The `ape` package is sufficient but slow
> (~45 min for ~4,000 spots). Install `Rfast2` for a significantly faster
> implementation:
> ```r
> install.packages("Rfast2")
> ```
> Seurat will use it automatically once installed - no code changes required.

## Usage

### Step 1 - Configure parameters

Edit `SECTION 0` in `spatial_transcriptomics_pipeline.R`:

```r
# Key parameters - adjust per dataset
N_PCS              <- 30    # PCs for UMAP/clustering - guided by ElbowPlot
CLUSTER_RES        <- 0.5   # Louvain resolution - higher = more clusters
MIN_FEATURES       <- 500   # minimum genes per spot
MIN_COUNTS         <- 500   # minimum UMIs per spot
MAX_MT             <- 20    # maximum mitochondrial % (permissive for Visium)
N_SVG              <- 12    # top spatially variable genes to extract
REF_CELLS_PER_TYPE <- 200   # cells per type subsampled from scRNA-seq reference
```

### Step 2 - Run pipeline

```r
source("spatial_transcriptomics_pipeline.R")
```

The pipeline downloads all required public data automatically. Intermediate
checkpoints are saved as `.rds` files to allow recovery from session crashes.

### Step 3 - Export all outputs

```r
source("03_save_all_outputs.R")
```

Produces `spatial_pipeline_outputs.zip` containing all plots and tables.

## Input Requirements

```
# Visium dataset - Space Ranger filtered outputs
filtered_feature_bc_matrix/
├── barcodes.tsv.gz
├── features.tsv.gz
└── matrix.mtx.gz

spatial/
├── tissue_positions_list.csv
├── scalefactors_json.json
├── tissue_hires_image.png
└── tissue_lowres_image.png

# scRNA-seq deconvolution reference
count_matrix_sparse.mtx
count_matrix_barcodes.tsv
count_matrix_genes.tsv
metadata.csv               # must contain a cell type label column
```

## Output Structure

```
outputs/
├── plots/
│   ├── qc/                    # Spatial QC metric maps + violin plots
│   ├── clustering/            # UMAP + spatial cluster maps
│   ├── svg/                   # Spatially variable gene expression maps
│   ├── markers/               # Top marker gene spatial plots per cluster
│   └── deconvolution/         # Cell type proportion maps + heatmap
└── tables/
    ├── qc_summary.csv
    ├── cluster_sizes.csv
    ├── cluster_biological_interpretation.csv
    ├── top5_markers_per_cluster.csv
    ├── spatially_variable_genes_full.csv
    ├── top12_spatially_variable_genes.csv
    ├── rctd_cell_type_proportions.csv
    ├── dominant_celltype_distribution.csv
    └── cluster_celltype_composition.csv
```

## Checkpoints

The pipeline saves intermediate `.rds` objects after computationally
intensive steps. If a session crashes, restore from the latest checkpoint:

```r
# Example: restore after SCTransform
visium_data <- readRDS("visium_post_SCT.rds")

# Example: restore after clustering
visium_data <- readRDS("visium_post_clustering.rds")

# Example: restore final object
visium_data <- readRDS("visium_final.rds")
```

## References

- Hao et al. 2023 - Seurat v5 (Nature Biotechnology)
- Cable et al. 2022 - RCTD (Nature Biotechnology)
- Wu et al. 2021 - scRNA-seq breast cancer reference (Nature Genetics, GSE176078)
- Hafemeister & Satija 2019 - SCTransform (Genome Biology)
- Ahlmann-Eltze & Huber 2021 - glmGamPoi (Bioinformatics)
- Moran 1950 - Moran's I spatial autocorrelation (Biometrika)

## Disclaimer

This repository contains reusable analysis code only. It is designed as a
reproducible, dataset-agnostic template applicable to any compatible 10x
Visium dataset and matched scRNA-seq reference via user-supplied parameters.

Dataset-specific findings, result files, intermediate outputs, and analyses
conducted as part of ongoing or confidential research are not included and
remain separate from this codebase. Dataset-specific parameters require
adjustment based on the target tissue, platform, and reference.

Shared for portfolio and demonstration purposes only. No license is granted
for reuse, modification, or redistribution - please reach out if any discussion
or collaboration.
