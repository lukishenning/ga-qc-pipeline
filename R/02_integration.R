#!/usr/bin/env Rscript

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)

cat("==============================================\n")
cat("Integration Pipeline for 29 GA/Healthy Samples\n")
cat("==============================================\n\n")

QC_DIR <- "/Users/Henning/OpenMind Folders/Project_1/data/QC_Results_v4"
OUTPUT_DIR <- "/Users/Henning/OpenMind Folders/Project_1/data"

# =============================================================================
# Step 1: Load QC Samples
# =============================================================================

cat("=== Step 1: Loading QC Samples ===\n")
qc_files <- list.files(QC_DIR, pattern = "_qc\\.rds$", full.names = TRUE)
cat("Found", length(qc_files), "QC samples\n")

objects <- lapply(qc_files, function(f) {
  obj <- readRDS(f)
  obj@reductions$pca <- NULL
  obj@reductions$umap <- NULL
  obj@reductions$tsne <- NULL
  obj@graphs <- list()
  obj
})
names(objects) <- sapply(objects, function(x) x$gsm[1])

combined <- merge(objects[[1]], y = objects[-1], project = "GA_Analysis")
rm(objects); gc()

cat("Combined:", ncol(combined), "cells\n")

# =============================================================================
# Step 2: SCTransform Normalization
# =============================================================================

cat("\n=== Step 2: SCTransform Normalization ===\n")
combined <- SCTransform(combined, vars.to.regress = c("percent_mt"), 
                       variable.features.n = 3000, verbose = FALSE)
cat("SCTransform complete\n")

# =============================================================================
# Step 3: Scale Data
# =============================================================================

cat("\n=== Step 3: Scale Data ===\n")
combined <- ScaleData(combined, verbose = FALSE)
cat("Scaling complete\n")

# =============================================================================
# Step 4: PCA
# =============================================================================

cat("\n=== Step 4: PCA ===\n")
features <- VariableFeatures(combined)
combined <- RunPCA(combined, features = features, npcs = 50, verbose = FALSE)
cat("PCA complete\n")

# =============================================================================
# Step 5: Harmony Batch Correction
# =============================================================================

cat("\n=== Step 5: Harmony Batch Correction ===\n")
combined <- RunHarmony(combined, group.by.vars = "gse", dims.use = 1:30, verbose = FALSE)
cat("Harmony complete\n")

# =============================================================================
# Step 6: UMAP
# =============================================================================

cat("\n=== Step 6: UMAP ===\n")
combined <- RunUMAP(combined, reduction = "harmony", dims = 1:30, verbose = FALSE)
cat("UMAP complete\n")

# =============================================================================
# Step 7: Find Neighbors
# =============================================================================

cat("\n=== Step 7: Find Neighbors (k.param=20) ===\n")
combined <- FindNeighbors(combined, reduction = "harmony", dims = 1:30, k.param = 20, verbose = FALSE)
cat("Neighbors computed\n")

# =============================================================================
# Step 8: Leiden Clustering
# =============================================================================

cat("\n=== Step 8: Leiden Clustering (algorithm=4) ===\n")
for(res in c(0.5, 0.7, 1.0)) {
  combined <- FindClusters(combined, resolution = res, algorithm = 4, verbose = FALSE)
  nclust <- length(unique(combined[[paste0("SCT_snn_res.", res)]][[1]]))
  cat("Resolution", res, ":", nclust, "clusters\n")
}

# =============================================================================
# Step 9: Save Results
# =============================================================================

cat("\n=== Step 9: Saving Results ===\n")
saveRDS(combined, file.path(OUTPUT_DIR, "integrated_ga_healthy.rds"), compress = FALSE)
cat("Saved: integrated_ga_healthy.rds\n")

# =============================================================================
# Summary
# =============================================================================

cat("\n=== Summary ===\n")
cat("Total cells:", ncol(combined), "\n")
cat("GA_skin cells:", sum(combined$condition == "GA_skin"), "\n")
cat("Healthy_skin cells:", sum(combined$condition == "Healthy_skin"), "\n")
cat("Clusters (res=0.5):", length(unique(combined$SCT_snn_res.0.5)), "\n")
cat("\n=== DONE ===\n")
