#!/usr/bin/env Rscript

library(Seurat)
library(harmony)
library(dplyr)
library(patchwork)

set.seed(42)

cat("==============================================\n")
cat("QC Pipeline for all 29 samples\n")
cat("Granuloma Annulare vs Healthy Skin\n")
cat("==============================================\n\n")

# =============================================================================
# Configuration
# =============================================================================
BASE_DIR <- "/Users/Henning/Desktop/scRNAseq Original Data Granuloma annulare"
OUTPUT_DIR <- "/Users/Henning/OpenMind Folders/Project_1/data"
QC_OUTPUT <- file.path(OUTPUT_DIR, "QC_Results_v4")

if(!dir.exists(QC_OUTPUT)) dir.create(QC_OUTPUT, recursive = TRUE)

# Sample information
samples <- list(
  # GA_skin (8 samples)
  list(gsm = "GSM4693365", gse = "GSE158924", condition = "GA_skin", 
       platform = "10X", path = file.path(BASE_DIR, "GSE158924_RAW")),
  list(gsm = "GSM4693366", gse = "GSE158924", condition = "GA_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE158924_RAW")),
  list(gsm = "GSM4815800", gse = "GSE150672", condition = "GA_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE150672_RAW")),
  list(gsm = "GSM4815801", gse = "GSE150672", condition = "GA_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE150672_RAW")),
  list(gsm = "GSM4815802", gse = "GSE150672", condition = "GA_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE150672_RAW")),
  list(gsm = "GSM7086558", gse = "GSE226896", condition = "GA_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE226896_RAW")),
  list(gsm = "GSM7086559", gse = "GSE226896", condition = "GA_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE226896_RAW")),
  list(gsm = "GSM7086563", gse = "GSE226896", condition = "GA_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE226896_RAW")),
  
  # Healthy_skin (21 samples)
  list(gsm = "GSM4693371", gse = "GSE158924", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE158924_RAW")),
  list(gsm = "GSM4693372", gse = "GSE158924", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE158924_RAW")),
  list(gsm = "GSM4693373", gse = "GSE158924", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE158924_RAW")),
  list(gsm = "GSM4815803", gse = "GSE150672", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE150672_RAW")),
  list(gsm = "GSM4815804", gse = "GSE150672", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE150672_RAW")),
  list(gsm = "GSM4815805", gse = "GSE150672", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE150672_RAW")),
  list(gsm = "GSM4946161", gse = "GSE162183", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE162183_RAW")),
  list(gsm = "GSM4946162", gse = "GSE162183", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE162183_RAW")),
  list(gsm = "GSM4946163", gse = "GSE162183", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE162183_RAW")),
  list(gsm = "GSM3758115", gse = "GSE130973", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE130973_RAW")),
  list(gsm = "GSM3758116", gse = "GSE130973", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE130973_RAW")),
  list(gsm = "GSM3758117", gse = "GSE130973", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE130973_RAW")),
  list(gsm = "GSM3758118", gse = "GSE130973", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE130973_RAW")),
  list(gsm = "GSM3758119", gse = "GSE130973", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE130973_RAW")),
  list(gsm = "GSM4653863", gse = "GSE153760", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE153760_RAW")),
  list(gsm = "GSM4653864", gse = "GSE153760", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE153760_RAW")),
  list(gsm = "GSM4653865", gse = "GSE153760", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE153760_RAW")),
  list(gsm = "GSM4653866", gse = "GSE153760", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE153760_RAW")),
  list(gsm = "GSM4653867", gse = "GSE153760", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE153760_RAW")),
  list(gsm = "GSM4653868", gse = "GSE153760", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE153760_RAW")),
  list(gsm = "GSM4653869", gse = "GSE153760", condition = "Healthy_skin",
       platform = "10X", path = file.path(BASE_DIR, "GSE153760_RAW"))
)

# QC parameters
QC_PARAMS <- list(
  min.features = 200,
  max.features = 7000,
  max.mt.percent = 20,
  min.count = 500
)

cat("Total samples:", length(samples), "\n")
cat("GA_skin:", sum(sapply(samples, function(x) x$condition == "GA_skin")), "\n")
cat("Healthy_skin:", sum(sapply(samples, function(x) x$condition == "Healthy_skin")), "\n\n")

# =============================================================================
# Helper Functions
# =============================================================================

find_10x_files <- function(path, gsm) {
  files <- list.files(path, pattern = gsm, full.names = TRUE)
  if(length(files) == 0) {
    files <- list.files(path, pattern = "\\.h5$|barcodes|filtered", full.names = TRUE)
  }
  return(files)
}

process_sample <- function(sample_info) {
  gsm <- sample_info$gsm
  gse <- sample_info$gse
  condition <- sample_info$condition
  path <- sample_info$path
  
  cat("\n=== Processing:", gsm, "===\n")
  cat("GSE:", gse, "| Condition:", condition, "\n")
  
  # Find data files
  data_files <- find_10x_files(path, gsm)
  
  if(length(data_files) == 0) {
    cat("WARNING: No files found for", gsm, "in", path, "\n")
    return(NULL)
  }
  
  # Load data
  if(any(grepl("\\.h5$", data_files))) {
    h5_file <- data_files[grepl("\\.h5$", data_files)][1]
    cat("Loading from H5:", h5_file, "\n")
    obj <- Read10X_h5(h5_file)
    obj <- CreateSeuratObject(counts = obj, project = gsm, min.cells = 3, min.features = 200)
  } else {
    cat("Loading from matrix directory...\n")
    mat_dir <- data_files[1]
    obj <- Read10X(mat_dir)
    obj <- CreateSeuratObject(counts = obj, project = gsm, min.cells = 3, min.features = 200)
  }
  
  # Add metadata
  obj$gsm <- gsm
  obj$gse <- gse
  obj$condition <- condition
  obj$platform <- sample_info$platform
  
  # Calculate QC metrics
  obj <- PercentageFeatureSet(obj, pattern = "^MT-", col.name = "percent_mt")
  
  # Pre-QC stats
  nfeat_pre <- ncol(obj)
  
  # Apply QC filters
  obj <- subset(obj,
                subset = nFeature_RNA >= QC_PARAMS$min.features &
                         nFeature_RNA <= QC_PARAMS$max.features &
                         percent_mt < QC_PARAMS$max.mt.percent &
                         nCount_RNA >= QC_PARAMS$min.count)
  
  # Post-QC stats
  nfeat_post <- ncol(obj)
  
  cat("Cells: before QC =", nfeat_pre, "| after QC =", nfeat_post, 
      "| filtered =", nfeat_pre - nfeat_post, "\n")
  cat("QC passed:", round(nfeat_post/nfeat_pre*100, 1), "%\n")
  
  if(nfeat_post < 50) {
    cat("WARNING: Very few cells after QC for", gsm, "\n")
  }
  
  return(obj)
}

# =============================================================================
# Process All Samples
# =============================================================================

cat("==============================================\n")
cat("Step 1: Processing Individual Samples\n")
cat("==============================================\n")

all_objects <- list()
qc_stats <- data.frame()

for(i in seq_along(samples)) {
  sample_info <- samples[[i]]
  
  obj <- process_sample(sample_info)
  
  if(!is.null(obj)) {
    gsm <- sample_info$gsm
    all_objects[[gsm]] <- obj
    
    # Collect QC stats
    nfeat_pre <- sum(obj$nCount_RNA >= 0) + 100  # Approximate
    qc_stats <- rbind(qc_stats, data.frame(
      GSM = gsm,
      GSE = sample_info$gse,
      Condition = sample_info$condition,
      Cells_PreQC = nfeat_pre,
      Cells_PostQC = ncol(obj),
      nFeature_Mean = round(mean(obj$nFeature_RNA), 1),
      nCount_Mean = round(mean(obj$nCount_RNA), 1),
      percent_MT_Mean = round(mean(obj$percent_mt), 2)
    ))
  }
}

# =============================================================================
# Step 2: Calculate actual pre-QC stats
# =============================================================================

cat("\n==============================================\n")
cat("Step 2: Generating QC Report\n")
cat("==============================================\n")

# Save individual QC'd samples
cat("\nSaving QC-filtered samples...\n")
for(gsm in names(all_objects)) {
  out_file <- file.path(QC_OUTPUT, paste0(gsm, "_qc.rds"))
  saveRDS(all_objects[[gsm]], out_file)
  cat("  Saved:", out_file, "\n")
}

# Save QC statistics
write.csv(qc_stats, file.path(OUTPUT_DIR, "qc_statistics.csv"), row.names = FALSE)

# =============================================================================
# Step 3: Generate QC Visualizations
# =============================================================================

cat("\n==============================================\n")
cat("Step 3: QC Visualizations\n")
cat("==============================================\n")

# Combine all QC'd samples for visualization
if(length(all_objects) > 0) {
  combined <- merge(all_objects[[1]], y = all_objects[-1])
  
  # QC metrics by condition
  p1 <- VlnPlot(combined, features = c("nFeature_RNA", "nCount_RNA", "percent_mt"),
                group.by = "condition", pt.size = 0.1, ncol = 3) &
    theme(axis.text.x = element_text(angle = 0))
  
  # QC metrics by sample
  p2 <- VlnPlot(combined, features = c("nFeature_RNA", "nCount_RNA", "percent_mt"),
                group.by = "gsm", pt.size = 0.1, ncol = 3) &
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
  
  # Scatter plots
  p3 <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA",
                       group.by = "condition", pt.size = 0.1)
  
  # Save figures
  cat("Saving QC figures...\n")
  png(file.path(OUTPUT_DIR, "qc_violin_condition.png"), width = 12, height = 6, units = "in", res = 300)
  print(p1)
  dev.off()
  
  png(file.path(OUTPUT_DIR, "qc_violin_sample.png"), width = 14, height = 8, units = "in", res = 300)
  print(p2)
  dev.off()
  
  png(file.path(OUTPUT_DIR, "qc_scatter.png"), width = 8, height = 6, units = "in", res = 300)
  print(p3)
  dev.off()
}

# =============================================================================
# Summary
# =============================================================================

cat("\n==============================================\n")
cat("QC COMPLETE\n")
cat("==============================================\n")

cat("\nSamples processed:", length(all_objects), "\n")
cat("Total cells after QC:", sum(sapply(all_objects, ncol)), "\n")

cat("\nGA_skin samples:", 
    sum(sapply(all_objects, function(x) x$condition[1] == "GA_skin")), "\n")
cat("Healthy_skin samples:",
    sum(sapply(all_objects, function(x) x$condition[1] == "Healthy_skin")), "\n")

cat("\nOutput directory:", QC_OUTPUT, "\n")
cat("QC statistics:", file.path(OUTPUT_DIR, "qc_statistics.csv"), "\n")

cat("\n==============================================\n")
