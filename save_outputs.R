# ==============================================================================
# Spatial Transcriptomics Pipeline - Save All Outputs
# Description:
#   Regenerates and saves all plots, tables, and summary files from the
#   completed analysis. Run after visium_final.rds is available.
#   Produces a zip archive for download. No .rds files included.
# ==============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)
library(pheatmap)
library(dplyr)
library(Matrix)
library(spacexr)
library(future)
plan("sequential")
options(future.globals.maxSize = 8000 * 1024^2)

# ------------------------------------------------------------------------------
# SETUP - Configure working directory and load final objects
# ------------------------------------------------------------------------------

# Must match WORKING_DIR set in spatial_transcriptomics_pipeline.R SECTION 0
WORKING_DIR <- "~/spatial_project"

setwd(WORKING_DIR)

visium_data     <- readRDS(file.path(WORKING_DIR, "visium_final.rds"))
cluster_markers <- read.csv(file.path(WORKING_DIR, "cluster_markers.csv"))
rctd_obj        <- readRDS(file.path(WORKING_DIR, "rctd_result.rds"))

dir.create("outputs/plots/qc",            recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/plots/clustering",    recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/plots/svg",           recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/plots/markers",       recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/plots/deconvolution", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables",              recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/summary",             recursive = TRUE, showWarnings = FALSE)

cat("Directories created.\n")

# ------------------------------------------------------------------------------
# BLOCK 1: QC PLOTS + TABLE
# ------------------------------------------------------------------------------
cat("Saving QC outputs...\n")

p_qc1 <- SpatialFeaturePlot(visium_data, features = "nCount_Spatial")
p_qc2 <- SpatialFeaturePlot(visium_data, features = "nFeature_Spatial")
p_qc3 <- SpatialFeaturePlot(visium_data, features = "percent.mt")
ggsave("outputs/plots/qc/spatial_qc_metrics.png",
       p_qc1 | p_qc2 | p_qc3, width = 18, height = 6, dpi = 300)

png("outputs/plots/qc/violin_qc_metrics.png",
    width = 1400, height = 600, res = 150)
VlnPlot(visium_data,
        features = c("nCount_Spatial", "nFeature_Spatial", "percent.mt"),
        pt.size = 0.1, ncol = 3)
dev.off()

qc_summary <- data.frame(
  Metric = c("Total spots (post-QC)", "Total genes",
             "Median nCount", "Median nFeature", "Median percent.mt",
             "nFeature filter", "nCount filter", "MT filter"),
  Value  = c(ncol(visium_data), nrow(visium_data),
             round(median(visium_data$nCount_Spatial), 1),
             round(median(visium_data$nFeature_Spatial), 1),
             round(median(visium_data$percent.mt), 2),
             "> MIN_FEATURES", "> MIN_COUNTS", "< MAX_MT%")
)
write.csv(qc_summary, "outputs/tables/qc_summary.csv", row.names = FALSE)
cat("  QC outputs saved.\n")

# ------------------------------------------------------------------------------
# BLOCK 2: CLUSTERING PLOTS + TABLE
# ------------------------------------------------------------------------------
cat("Saving clustering outputs...\n")

p_umap <- DimPlot(visium_data, reduction = "umap", label = TRUE) +
          ggtitle("UMAP - Seurat Clusters")
ggsave("outputs/plots/clustering/umap_clusters.png",
       p_umap, width = 8, height = 7, dpi = 300)

p_spatial_clust <- SpatialDimPlot(visium_data, label = TRUE, label.size = 3) +
                   ggtitle("Spatial - Seurat Clusters")
ggsave("outputs/plots/clustering/spatial_clusters.png",
       p_spatial_clust, width = 8, height = 7, dpi = 300)

ggsave("outputs/plots/clustering/umap_and_spatial_clusters.png",
       p_umap | p_spatial_clust, width = 16, height = 7, dpi = 300)

cluster_sizes     <- as.data.frame(table(visium_data$seurat_clusters))
colnames(cluster_sizes) <- c("Cluster", "N_Spots")
cluster_sizes$Pct <- round(100 * cluster_sizes$N_Spots /
                           sum(cluster_sizes$N_Spots), 1)
write.csv(cluster_sizes, "outputs/tables/cluster_sizes.csv", row.names = FALSE)
cat("  Clustering outputs saved.\n")

# ------------------------------------------------------------------------------
# BLOCK 3: SPATIALLY VARIABLE GENES
# ------------------------------------------------------------------------------
cat("Saving SVG outputs...\n")

# Extract from SCT meta.features - Seurat v5 correct approach
svg_meta <- visium_data[["SCT"]]@meta.features
svg_meta <- svg_meta[!is.na(svg_meta$MoransI_observed), ]
svg_meta <- svg_meta[order(-svg_meta$MoransI_observed), ]
top_svgs <- rownames(svg_meta)[1:min(12, nrow(svg_meta))]

cat("Top SVGs:\n"); print(top_svgs)

# Full SVG table
svg_df <- data.frame(
  Rank               = 1:nrow(svg_meta),
  Gene               = rownames(svg_meta),
  MoransI            = round(svg_meta$MoransI_observed, 4),
  P_value            = svg_meta$MoransI_p.value,
  Spatially_Variable = svg_meta$moransi.spatially.variable
)
write.csv(svg_df,
          "outputs/tables/spatially_variable_genes_full.csv",
          row.names = FALSE)
write.csv(svg_df[1:min(12, nrow(svg_df)), ],
          "outputs/tables/top12_spatially_variable_genes.csv",
          row.names = FALSE)

# Plots
p_svg1 <- SpatialFeaturePlot(visium_data, features = top_svgs[1:min(6, length(top_svgs))], ncol = 3)
ggsave("outputs/plots/svg/top6_SVGs_spatial.png",
       p_svg1, width = 15, height = 10, dpi = 300)

if (length(top_svgs) > 6) {
  p_svg2 <- SpatialFeaturePlot(visium_data, features = top_svgs[7:min(12, length(top_svgs))], ncol = 3)
  ggsave("outputs/plots/svg/top7_12_SVGs_spatial.png",
         p_svg2, width = 15, height = 10, dpi = 300)
}

cat("  SVG outputs saved.\n")

# ------------------------------------------------------------------------------
# BLOCK 4: CLUSTER MARKERS
# ------------------------------------------------------------------------------
cat("Saving marker outputs...\n")

top5_markers <- cluster_markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = avg_log2FC, n = 5) %>%
  dplyr::select(cluster, gene, avg_log2FC, pct.1, pct.2, p_val_adj)
write.csv(top5_markers,
          "outputs/tables/top5_markers_per_cluster.csv",
          row.names = FALSE)

# ------------------------------------------------------------------------------
# CLUSTER BIOLOGICAL INTERPRETATION - fill in after reviewing marker output
# ------------------------------------------------------------------------------
# After running the pipeline, open top5_markers_per_cluster.csv and review
# marker genes per cluster. Use published cell type marker databases
# (e.g. PanglaoDB, CellMarker) to assign putative identities.
#
# Template - replace with your dataset's actual cluster annotations:
#
# n_clusters <- nlevels(visium_data$seurat_clusters)
# interpretation <- data.frame(
#   Cluster           = 0:(n_clusters - 1),
#   Top_Markers       = c("GENE1, GENE2, GENE3",  # cluster 0 top markers
#                         "GENE4, GENE5, GENE6",  # cluster 1 top markers
#                         ...),
#   Putative_Identity = c("Cell type A",           # cluster 0 identity
#                         "Cell type B",           # cluster 1 identity
#                         ...)
# )
# write.csv(interpretation,
#           "outputs/tables/cluster_biological_interpretation.csv",
#           row.names = FALSE)
#
# Uncomment and complete the block above once clusters are reviewed.
# -----------------------------------------------------------------------

top1 <- cluster_markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = avg_log2FC, n = 1) %>%
  dplyr::pull(gene)

if (length(top1) >= 5) {
  p_m1 <- SpatialFeaturePlot(visium_data, features = top1[1:5], ncol = 3)
  ggsave("outputs/plots/markers/top_marker_clusters_first5.png",
         p_m1, width = 15, height = 5, dpi = 300)
}
if (length(top1) > 5) {
  p_m2 <- SpatialFeaturePlot(visium_data, features = top1[6:min(10, length(top1))], ncol = 3)
  ggsave("outputs/plots/markers/top_marker_clusters_next5.png",
         p_m2, width = 15, height = 5, dpi = 300)
}

cat(" Marker outputs saved.\n")

# ------------------------------------------------------------------------------
# BLOCK 5: RCTD DECONVOLUTION OUTPUTS
# ------------------------------------------------------------------------------
cat("Saving deconvolution outputs...\n")

weights        <- rctd_obj@results$weights
weights_norm   <- sweep(weights, 1, rowSums(weights), "/")
cell_type_cols <- gsub(" ", "_", gsub("-", "_", colnames(weights_norm)))

weights_df         <- as.data.frame(weights_norm)
weights_df$barcode <- rownames(weights_df)
write.csv(weights_df,
          "outputs/tables/rctd_cell_type_proportions.csv",
          row.names = FALSE)

n_types <- length(cell_type_cols)
if (n_types >= 1) {
  p_dec1 <- SpatialFeaturePlot(visium_data,
                                features = cell_type_cols[1:min(5, n_types)],
                                ncol = 3, alpha = c(0.1, 1))
  ggsave("outputs/plots/deconvolution/celltype_proportions_1_5.png",
         p_dec1, width = 15, height = 10, dpi = 300)
}
if (n_types > 5) {
  p_dec2 <- SpatialFeaturePlot(visium_data,
                                features = cell_type_cols[6:min(n_types, 9)],
                                ncol = 3, alpha = c(0.1, 1))
  ggsave("outputs/plots/deconvolution/celltype_proportions_6_9.png",
         p_dec2, width = 15, height = 7, dpi = 300)
}

p_dom <- SpatialDimPlot(visium_data, group.by = "dominant_cell_type") +
         ggtitle("Dominant Cell Type per Spot")
ggsave("outputs/plots/deconvolution/dominant_celltype_spatial.png",
       p_dom, width = 8, height = 7, dpi = 300)

dom_table           <- as.data.frame(table(visium_data$dominant_cell_type))
colnames(dom_table) <- c("Cell_Type", "N_Spots")
dom_table$Pct       <- round(100 * dom_table$N_Spots / sum(dom_table$N_Spots), 1)
write.csv(dom_table,
          "outputs/tables/dominant_celltype_distribution.csv",
          row.names = FALSE)

composition <- sapply(cell_type_cols, function(ct) {
  tapply(visium_data@meta.data[[ct]],
         visium_data$seurat_clusters, mean, na.rm = TRUE)
})
colnames(composition) <- gsub("_", " ", colnames(composition))

write.csv(as.data.frame(composition),
          "outputs/tables/cluster_celltype_composition.csv",
          row.names = FALSE)

pheatmap(
  composition,
  color           = colorRampPalette(c("white","steelblue","firebrick"))(50),
  cluster_rows    = TRUE,
  cluster_cols    = TRUE,
  display_numbers = TRUE,
  number_format   = "%.2f",
  fontsize_number = 7,
  main            = "Average Cell Type Proportion per Cluster",
  filename        = "outputs/plots/deconvolution/cluster_celltype_heatmap.png",
  width           = 10,
  height          = 7
)

cat("  Deconvolution outputs saved.\n")

# ------------------------------------------------------------------------------
# BLOCK 6: PIPELINE SUMMARY
# ------------------------------------------------------------------------------
cat("Writing pipeline summary...\n")

summary_lines <- c(
  "=== Spatial Transcriptomics Pipeline - Run Summary ===",
  "",
  paste("Analysis date:               ", Sys.Date()),
  "",
  "--- QC ---",
  paste("Spots post-QC:               ", ncol(visium_data)),
  paste("Genes:                       ", nrow(visium_data)),
  paste("Filters applied:              nFeature > MIN_FEATURES | nCount > MIN_COUNTS | MT < MAX_MT%"),
  "",
  "--- Normalisation ---",
  paste("Method:                       SCTransform (poisson, v2)"),
  paste("Variable features:            3000"),
  paste("Covariate regressed:          percent.mt"),
  "",
  "--- Dimensionality Reduction + Clustering ---",
  paste("PCA dims:                     50"),
  paste("UMAP dims:                    1:N_PCS  (see SECTION 0)"),
  paste("Clustering resolution:        CLUSTER_RES  (see SECTION 0)"),
  paste("Clusters identified:         ", nlevels(visium_data$seurat_clusters)),
  "",
  "--- Spatially Variable Genes ---",
  paste("Method:                       Moran's I (ape package)"),
  paste("Top SVGs:                    ", paste(top_svgs[1:min(6, length(top_svgs))], collapse = ", ")),
  "",
  "--- Deconvolution (RCTD) ---",
  paste("Reference:                    User-supplied scRNA-seq reference (see SECTION 0)"),
  paste("Reference cells per type:     REF_CELLS_PER_TYPE  (see SECTION 0)"),
  paste("Cell types deconvolved:      ", ncol(weights_norm)),
  paste("Mode:                         full"),
  "",
  "--- Output Structure ---",
  "outputs/plots/qc/                - QC metric plots",
  "outputs/plots/clustering/        - UMAP and spatial cluster maps",
  "outputs/plots/svg/               - Spatially variable gene expression maps",
  "outputs/plots/markers/           - Cluster marker gene spatial plots",
  "outputs/plots/deconvolution/     - Cell type proportion maps and heatmap",
  "outputs/tables/                  - All CSV summary tables"
)
writeLines(summary_lines, "outputs/summary/pipeline_run_summary.txt")
cat("  Summary written.\n")

# ------------------------------------------------------------------------------
# BLOCK 7: ZIP ALL OUTPUTS (no .rds files)
# ------------------------------------------------------------------------------
cat("Creating zip archive...\n")

zip(
  zipfile = file.path(WORKING_DIR, "spatial_pipeline_outputs.zip"),
  files   = "outputs"
)

cat("\n=== ALL DONE ===\n")
cat("Download: spatial_pipeline_outputs.zip\n")
cat("Blocks complete: QC | Clustering | SVGs | Markers | Deconvolution | Summary\n")
