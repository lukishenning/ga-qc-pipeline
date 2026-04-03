# QC Protocols for scRNA-seq Data

## Overview

This document describes the quality control (QC) protocols used for processing scRNA-seq data from Granuloma Annulare (GA) and Healthy skin samples.

## Sample Collection

### Source Datasets

| GSE ID | Study | Samples | Condition |
|--------|-------|---------|-----------|
| GSE158924 | GA vs Healthy | 3+3 | GA_skin, Healthy_skin |
| GSE150672 | LP study | 3+3 | GA_skin, Healthy_skin |
| GSE226896 | LP study | 3 | GA_skin |
| GSE162183 | Skin atlas | 3 | Healthy_skin |
| GSE130973 | Tumor study | 5 | Healthy_skin |
| GSE153760 | Healthy skin | 7 | Healthy_skin |

### Sample Preparation

All samples were processed using 10X Genomics Chromium platform:
- Single-cell suspension prepared from skin biopsies
- 3' v3 or v2 chemistry
- Target capture: 5,000-10,000 cells per sample

## QC Protocol

### Step 1: Initial Loading QC

**Parameters:**
- Minimum cells: 3
- Minimum features (genes): 200

**Rationale:** Remove empty droplets and debris

### Step 2: Mitochondrial Content Calculation

```r
obj <- PercentageFeatureSet(obj, pattern = "^MT-", col.name = "percent_mt")
```

**Acceptable range:** < 20% mitochondrial reads

**Rationale:** High mitochondrial content indicates damaged/lysed cells

### Step 3: Feature Filtering

**Thresholds:**
| Metric | Minimum | Maximum |
|--------|---------|---------|
| nFeature_RNA (genes/cell) | 200 | 7000 |
| nCount_RNA (UMIs/cell) | 500 | NA |
| percent_mt | NA | 20 |

**Rationale:**
- Low gene count: empty droplets or dying cells
- High gene count: potential multiplets
- High mt%: damaged cells

### Step 4: Doublet Detection (Optional)

Recommended: Use `DoubletFinder` package
- Estimated doublet rate: ~8% for 10X 3' v3

## QC Thresholds Summary

| Parameter | Threshold | Reference |
|-----------|-----------|-----------|
| nFeature_RNA | 200-7000 | Standard skin scRNA-seq |
| percent_mt | < 20% | Standard |
| nCount_RNA | >= 500 | Minimum library size |
| nFeature_RNA | > median ± 3 MAD | Outlier detection |

## Post-QC Checks

### Expected Cell Numbers

| Condition | Expected Cells/Sample |
|-----------|---------------------|
| GA_skin | 5,000 - 15,000 |
| Healthy_skin | 2,000 - 10,000 |

### Warning Signs

1. **Low cell recovery (< 1000 cells)**
   - Check sample quality
   - Verify sequencing depth
   - Consider re-processing

2. **High % cells filtered (> 50%)**
   - Check for degradation
   - Verify sample handling
   - Review library preparation

3. **Batch effects visible in PCA**
   - Sample-specific clustering
   - Requires batch correction (Harmony/Seurat)

## Integration Protocol

### Normalization
- Method: SCTransform
- Features: 3000 variable features
- Regress: percent_mt

### Batch Correction
- Method: Harmony
- Batch variable: GSE (study of origin)
- Dimensions: 1:30

### Clustering
- Algorithm: Leiden
- k.param: 20
- Resolution: 0.5, 0.7, 1.0

## Output Files

After QC, the following files are generated:

1. `GSM*_qc.rds` - Filtered Seurat object for each sample
2. `qc_statistics.csv` - Summary statistics
3. `qc_violin_*.png` - QC metric visualizations
4. `qc_scatter.png` - nCount vs nFeature plot

## References

1. Luecken et al. (2019). Current best practices in single-cell RNA-seq analysis. Genome Biology.
2. Heaton et al. (2020). A guideline for analyzing single-cell RNA sequencing data. Nature Methods.
3. Korsunsky et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. Nature Methods.
