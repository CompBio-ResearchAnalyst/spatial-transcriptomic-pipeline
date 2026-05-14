# ==============================================================================
# Spatial Transcriptomics Pipeline - Complete Script
# Author: CompBio-ResearchAnalyst
#
# Description:
#   End-to-end Visium spatial transcriptomics analysis pipeline.
#   Covers data loading, QC, SCTransform normalisation, PCA/UMAP/clustering,
#   spatially variable gene detection (Moran's I), cluster marker identification,
#   and RCTD-based cell type deconvolution using a matched scRNA-seq reference.
#
#   Designed as a reproducible, dataset-agnostic template for any 10x Visium
#   dataset and matched scRNA-seq reference. Supply parameters in SECTION 0.
#
# Platform:  Visium (10x Genomics)
# Environment: R 4.x | Seurat 5.x
# ==============================================================================

# ------------------------------------------------------------------------------
# SECTION 0: CONFIGURATION - Edit these before running
# ------------------------------------------------------------------------------

# Memory - required for SCTransform and FindAllMarkers
options(future.globals.maxSize = 8000 * 1024^2)

# Reproducibility
set.seed(42)

# --- Project parameters ---
WORKING_DIR  <- "~/spatial_project"         # working directory for all outputs
SAMPLE_NAME  <- "YOUR_SAMPLE_NAME"          # used for image slot label - e.g. "sample_A1"

# --- Visium dataset download URLs (Space Ranger filtered outputs) ---
# Supply direct download links to your filtered_feature_bc_matrix.tar.gz
# and spatial.tar.gz (from 10x Genomics, GEO supplement, or local path)
VISIUM_URL1  <- "YOUR_VISIUM_MATRIX_URL"    # filtered_feature_bc_matrix.tar.gz
VISIUM_URL2  <- "YOUR_VISIUM_SPATIAL_URL"   # spatial.tar.gz

# --- scRNA-seq deconvolution reference ---
# Must be in MTX format with metadata.csv containing a cell type label column
REF_URL      <- "YOUR_REFERENCE_URL"        # reference tar.gz (GEO supplement or local)
REF_DIR      <- "YOUR_REF_DIR_NAME"         # directory name after extraction
REF_CELLTYPE_COL <- "celltype_major"        # column name in metadata.csv for cell type labels

# --- Key analysis parameters - adjust per dataset ---
N_PCS           <- 30     # PCs for UMAP and clustering - guided by ElbowPlot
CLUSTER_RES     <- 0.5    # Louvain resolution - higher = more clusters
MIN_FEATURES    <- 500    # minimum genes per spot
MIN_COUNTS      <- 500    # minimum UMIs per spot
MAX_MT          <- 20     # maximum mitochondrial % - permissive for Visium
                          # (each spot contains multiple cells)
N_SVG           <- 12     # number of top spatially variable genes to extract
REF_CELLS_PER_TYPE <- 200 # cells per type subsampled from scRNA-seq reference

# ------------------------------------------------------------------------------
# SECTION 1: PACKAGE SETUP
# ------------------------------------------------------------------------------
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")

cran_pkgs <- c("Seurat", "ggplot2", "patchwork", "dplyr",
               "Matrix", "pheatmap", "future", "ape")
for (pkg in cran_pkgs) {
  if (!require(pkg, character.only = TRUE)) install.packages(pkg)
}

bioc_pkgs <- c("glmGamPoi")
for (pkg in bioc_pkgs) {
  if (!require(pkg, character.only = TRUE))
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
}

# spacexr - RCTD package (GitHub)
if (!requireNamespace("spacexr", quietly = TRUE)) {
  if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
  devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
}

library(Seurat);   library(ggplot2); library(patchwork)
library(dplyr);    library(Matrix);  library(pheatmap)
library(future);   library(ape);     library(glmGamPoi)
library(spacexr)

# Sequential plan - prevents parallel memory crashes on memory-limited environments
plan("sequential")

# ------------------------------------------------------------------------------
# SECTION 2: DATA DOWNLOAD AND LOADING
# ------------------------------------------------------------------------------
dir.create(WORKING_DIR, recursive = TRUE, showWarnings = FALSE)
setwd(WORKING_DIR)

# Download pre-processed Space Ranger outputs
# (no upstream alignment needed - filtered matrix + spatial coords provided)
if (!file.exists("filtered_feature_bc_matrix.tar.gz"))
  download.file(VISIUM_URL1, destfile = "filtered_feature_bc_matrix.tar.gz", mode = "wb")
if (!file.exists("spatial.tar.gz"))
  download.file(VISIUM_URL2, destfile = "spatial.tar.gz", mode = "wb")

if (!dir.exists("filtered_feature_bc_matrix")) untar("filtered_feature_bc_matrix.tar.gz")
if (!dir.exists("spatial"))                    untar("spatial.tar.gz")

# Load count matrix
counts <- Read10X(data.dir = file.path(WORKING_DIR, "filtered_feature_bc_matrix"))

# Create Seurat object with Spatial assay
visium_data <- CreateSeuratObject(counts = counts, assay = "Spatial")

# Add spatial image - bracket assignment (Seurat v5 compatible)
spatial_image <- Read10X_Image(
  image.dir  = file.path(WORKING_DIR, "spatial"),
  image.name = "tissue_lowres_image.png"
)
visium_data[[SAMPLE_NAME]] <- spatial_image

cat("Spots loaded:", ncol(visium_data), "\n")
cat("Genes loaded:", nrow(visium_data), "\n")

# ------------------------------------------------------------------------------
# SECTION 3: QUALITY CONTROL
# ------------------------------------------------------------------------------

# Mitochondrial content - proxy for cell damage/low quality
visium_data[["percent.mt"]] <- PercentageFeatureSet(
  visium_data, pattern = "^MT-", assay = "Spatial"
)

# Inspect distributions before filtering
# Key difference from scRNA-seq: spots contain multiple cells so:
# - MT cutoff is more permissive (< 20% vs < 5%)
# - nFeature range is broader (multicellular mixture)
p_qc1 <- SpatialFeaturePlot(visium_data, features = "nCount_Spatial")
p_qc2 <- SpatialFeaturePlot(visium_data, features = "nFeature_Spatial")
p_qc3 <- SpatialFeaturePlot(visium_data, features = "percent.mt")
p_qc1 | p_qc2 | p_qc3

VlnPlot(visium_data,
        features = c("nCount_Spatial", "nFeature_Spatial", "percent.mt"),
        pt.size = 0.1, ncol = 3)

n_before <- ncol(visium_data)

visium_data <- subset(
  visium_data,
  subset = nFeature_Spatial > MIN_FEATURES &
           nCount_Spatial   > MIN_COUNTS   &
           percent.mt       < MAX_MT
)

cat("Spots before filtering:", n_before, "\n")
cat("Spots after filtering: ", ncol(visium_data), "\n")
cat("Spots removed:         ", n_before - ncol(visium_data), "\n")

# ------------------------------------------------------------------------------
# SECTION 4: NORMALISATION - SCTransform
# ------------------------------------------------------------------------------
# SCTransform preferred over LogNormalize for Visium:
# - Accounts for variable sequencing depth across spots
# - Handles high UMI counts from multicellular spots
# - Outputs Pearson residuals suitable for PCA/clustering
# Note: glmGamPoi method preferred but falls back to poisson on memory-limited
#       environments. Set future.globals.maxSize before running.

visium_data <- SCTransform(
  visium_data,
  assay                 = "Spatial",
  method                = "poisson",       # lighter than glmGamPoi - memory-safe
  variable.features.n   = 3000,
  vars.to.regress       = "percent.mt",
  return.only.var.genes = FALSE,
  verbose               = TRUE
)

cat("Active assay:", DefaultAssay(visium_data), "\n")
cat("Variable features:", length(VariableFeatures(visium_data)), "\n")

# Checkpoint
saveRDS(visium_data, file.path(WORKING_DIR, "visium_post_SCT.rds"))
cat("SCT checkpoint saved.\n")

# ------------------------------------------------------------------------------
# SECTION 5: PCA + UMAP + CLUSTERING
# ------------------------------------------------------------------------------
visium_data <- RunPCA(visium_data, assay = "SCT", npcs = 50, verbose = FALSE)

# Elbow plot - inspect to validate N_PCS choice
ElbowPlot(visium_data, ndims = 50)

visium_data <- RunUMAP(visium_data, dims = 1:N_PCS, verbose = FALSE)
visium_data <- FindNeighbors(visium_data, dims = 1:N_PCS, verbose = FALSE)
visium_data <- FindClusters(visium_data, resolution = CLUSTER_RES,
                            random.seed = 42, verbose = FALSE)

cat("Clusters identified:", nlevels(visium_data$seurat_clusters), "\n")

# Visualise - UMAP and spatial together
p_umap    <- DimPlot(visium_data, reduction = "umap", label = TRUE) +
             ggtitle("UMAP - Clusters")
p_spatial <- SpatialDimPlot(visium_data, label = TRUE, label.size = 3) +
             ggtitle("Spatial - Clusters")
p_umap | p_spatial

# Checkpoint
saveRDS(visium_data, file.path(WORKING_DIR, "visium_post_clustering.rds"))
cat("Clustering checkpoint saved.\n")

# ------------------------------------------------------------------------------
# SECTION 6: SPATIALLY VARIABLE GENES (SVGs)
# ------------------------------------------------------------------------------
# SVGs: genes whose expression is spatially structured across tissue
# Method: Moran's I - spatial autocorrelation statistic
#   High Moran's I = spatially patterned (not random)
#   Requires 'ape' package for Moran's I implementation
# Note: computationally intensive (~45 mins for ~4,000 spots with ape)
#   For faster computation, install Rfast2:
#   install.packages("Rfast2")
#   Seurat uses it automatically once installed - no code changes required.

visium_data <- FindSpatiallyVariableFeatures(
  visium_data,
  assay            = "SCT",
  features         = VariableFeatures(visium_data),
  selection.method = "moransi"
)

top_svgs <- head(
  SpatiallyVariableFeatures(visium_data, method = "moransi"),
  N_SVG
)

cat("Top spatially variable genes:\n")
print(top_svgs)

SpatialFeaturePlot(visium_data, features = top_svgs[1:6], ncol = 3)

# Checkpoint
saveRDS(visium_data, file.path(WORKING_DIR, "visium_post_SVGs.rds"))
cat("SVG checkpoint saved.\n")

# ------------------------------------------------------------------------------
# SECTION 7: CLUSTER MARKER GENES
# ------------------------------------------------------------------------------
# PrepSCTFindMarkers required before FindAllMarkers on SCT assay in Seurat v5
# Wilcoxon Rank Sum test - non-parametric, robust for sparse count data
# plan("sequential") prevents parallel memory overflow on memory-limited environments

visium_data <- PrepSCTFindMarkers(visium_data, verbose = FALSE)

cluster_markers <- FindAllMarkers(
  visium_data,
  assay           = "SCT",
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.25,
  verbose         = TRUE
)

cat("Total marker genes:", nrow(cluster_markers), "\n")

top3_markers <- cluster_markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = avg_log2FC, n = 3)
print(top3_markers[, c("cluster", "gene", "avg_log2FC", "p_val_adj")], n = 30)

write.csv(cluster_markers,
          file.path(WORKING_DIR, "cluster_markers.csv"),
          row.names = FALSE)

# Checkpoint
saveRDS(visium_data, file.path(WORKING_DIR, "visium_post_markers.rds"))
cat("Markers checkpoint saved.\n")

# ------------------------------------------------------------------------------
# SECTION 8: CELL TYPE DECONVOLUTION - RCTD
# ------------------------------------------------------------------------------
# RCTD full mode: estimates proportion of all cell types per spot
# Validated approach for Visium deconvolution (Cable et al. 2022 Nat Biotechnol)
# Reference must be a matched scRNA-seq dataset with cell type labels
# Subsampled to REF_CELLS_PER_TYPE cells per type for memory efficiency

# --- Download reference ---
dir.create(file.path(WORKING_DIR, "ref_data"),
           recursive = TRUE, showWarnings = FALSE)

ref_tar <- file.path(WORKING_DIR, "ref_data", "reference.tar.gz")
if (!file.exists(ref_tar)) {
  download.file(REF_URL, destfile = ref_tar, mode = "wb")
  untar(ref_tar, exdir = file.path(WORKING_DIR, "ref_data"))
}

ref_dir <- file.path(WORKING_DIR, "ref_data", REF_DIR)

# --- Load reference ---
counts_ref <- readMM(file.path(ref_dir, "count_matrix_sparse.mtx"))
barcodes   <- read.table(file.path(ref_dir, "count_matrix_barcodes.tsv"),
                         header = FALSE)$V1
genes_ref  <- read.table(file.path(ref_dir, "count_matrix_genes.tsv"),
                         header = FALSE)$V1

rownames(counts_ref) <- genes_ref
colnames(counts_ref) <- barcodes

metadata_ref <- read.csv(file.path(ref_dir, "metadata.csv"), row.names = 1)

# --- Subsample reference ---
# REF_CELLS_PER_TYPE cells per type sufficient for RCTD;
# reduces memory while preserving cell type transcriptional signatures
cell_types <- metadata_ref[[REF_CELLTYPE_COL]]
names(cell_types) <- rownames(metadata_ref)

sampled_cells <- unlist(lapply(unique(cell_types), function(ct) {
  ct_cells <- names(cell_types)[cell_types == ct]
  sample(ct_cells, min(REF_CELLS_PER_TYPE, length(ct_cells)))
}))

counts_ref_small <- counts_ref[, sampled_cells]
cell_types_small <- as.factor(cell_types[sampled_cells])

cat("Reference subsampled:", ncol(counts_ref_small), "cells |",
    length(unique(cell_types_small)), "types\n")
print(table(cell_types_small))

# --- Build RCTD reference ---
reference <- Reference(
  counts     = counts_ref_small,
  cell_types = cell_types_small,
  min_UMI    = 100
)
saveRDS(reference, file.path(WORKING_DIR, "rctd_reference.rds"))

# --- Prepare Visium query ---
DefaultAssay(visium_data) <- "Spatial"
counts_visium <- GetAssayData(visium_data, layer = "counts")
coords_raw    <- GetTissueCoordinates(visium_data)
coords        <- coords_raw[, c("x", "y")]

common_spots  <- intersect(colnames(counts_visium), rownames(coords))
counts_visium <- counts_visium[, common_spots]
coords        <- coords[common_spots, ]

puck <- SpatialRNA(
  coords = coords,
  counts = counts_visium,
  nUMI   = colSums(counts_visium)
)

# --- Run RCTD ---
rctd_obj <- create.RCTD(
  spatialRNA        = puck,
  reference         = reference,
  max_cores         = 1,        # single core - memory safety
  CELL_MIN_INSTANCE = 5
)

rctd_obj <- run.RCTD(rctd_obj, doublet_mode = "full")
# full mode: each spot assigned proportions across all cell types
# appropriate for Visium (multicellular spots, ~2-10 cells per spot)

saveRDS(rctd_obj, file.path(WORKING_DIR, "rctd_result.rds"))
cat("RCTD complete and saved.\n")

# ------------------------------------------------------------------------------
# SECTION 9: EXTRACT RCTD RESULTS + VISUALISATION
# ------------------------------------------------------------------------------

# Normalise proportions to sum to 1 per spot
weights      <- rctd_obj@results$weights
weights_norm <- sweep(weights, 1, rowSums(weights), "/")

cat("Cell types deconvolved:", colnames(weights_norm), "\n")

# Add proportions to Seurat metadata
for (ct in colnames(weights_norm)) {
  safe_name <- gsub(" ", "_", gsub("-", "_", ct))
  visium_data[[safe_name]] <- weights_norm[
    match(colnames(visium_data), rownames(weights_norm)), ct
  ]
}

cell_type_cols <- gsub(" ", "_", gsub("-", "_", colnames(weights_norm)))

# Spatial proportion plots - adjust index ranges to match your cell type count
SpatialFeaturePlot(visium_data, features = cell_type_cols[1:min(5, length(cell_type_cols))],
                   ncol = 3, alpha = c(0.1, 1))

# Dominant cell type per spot
visium_data$dominant_cell_type <- colnames(weights_norm)[
  apply(weights_norm, 1, which.max)[
    match(colnames(visium_data), rownames(weights_norm))
  ]
]

cat("Dominant cell type distribution:\n")
print(table(visium_data$dominant_cell_type))

SpatialDimPlot(visium_data, group.by = "dominant_cell_type") +
  ggtitle("Dominant Cell Type per Spot")

# ------------------------------------------------------------------------------
# SECTION 10: CLUSTER x CELL TYPE COMPOSITION HEATMAP
# ------------------------------------------------------------------------------
# Connects RCTD deconvolution back to Seurat cluster identities
# Reveals which clusters are enriched for which cell types

composition <- sapply(cell_type_cols, function(ct) {
  tapply(visium_data@meta.data[[ct]],
         visium_data$seurat_clusters, mean, na.rm = TRUE)
})
colnames(composition) <- gsub("_", " ", colnames(composition))

cat("Cluster x cell type composition:\n")
print(round(composition, 3))

pheatmap(
  composition,
  color           = colorRampPalette(c("white", "steelblue", "firebrick"))(50),
  cluster_rows    = TRUE,
  cluster_cols    = TRUE,
  display_numbers = TRUE,
  number_format   = "%.2f",
  fontsize_number = 7,
  main            = "Average Cell Type Proportion per Cluster",
  filename        = file.path(WORKING_DIR, "cluster_celltype_heatmap.png"),
  width           = 10,
  height          = 7
)

# Final save
saveRDS(visium_data, file.path(WORKING_DIR, "visium_final.rds"))
cat("\n=== PIPELINE COMPLETE ===\n")
cat("Final object saved: visium_final.rds\n")
cat("Proceed to: 03_save_all_outputs.R\n")
