# Granuloma Annulare scRNA-seq QC Pipeline

Quality control pipeline for single-cell RNA sequencing data from Granuloma Annulare (GA) and Healthy skin samples.

## Overview

This pipeline processes scRNA-seq data from 29 samples across 6 GEO datasets to compare Granuloma Annulare lesional skin with healthy control skin.

## Datasets

| GSE | Samples | Condition | Platform |
|-----|---------|-----------|----------|
| GSE158924 | 3 + 3 | GA_skin + Healthy_skin | 10X Genomics |
| GSE150672 | 3 + 3 | GA_skin + Healthy_skin | 10X Genomics |
| GSE226896 | 3 | GA_skin | 10X Genomics |
| GSE162183 | 3 | Healthy_skin | 10X Genomics |
| GSE130973 | 5 | Healthy_skin | 10X Genomics |
| GSE153760 | 7 | Healthy_skin | 10X Genomics |

**Total: 8 GA_skin samples, 21 Healthy_skin samples**

## QC Parameters

| Parameter | Threshold |
|-----------|-----------|
| nFeature_RNA (genes/cell) | 200 - 7000 |
| percent_mt | < 20% |
| nCount_RNA | >= 500 |

## Directory Structure

```
ga-qc-pipeline/
├── R/
│   ├── 01_QC_all_samples.R      # Main QC pipeline
│   ├── 02_integration.R         # Sample integration
│   └── 03_clustering_annotation.R # Cell clustering and annotation
├── docs/
│   ├── protocols.md             # Detailed protocols
│   └── sample_info.csv          # Sample metadata
├── data/                        # Output from QC (not in repo)
└── README.md
```

## Requirements

- R >= 4.2
- Seurat >= 5.0
- harmony
- dplyr
- patchwork

## Usage

### 1. Run QC Pipeline

```bash
Rscript R/01_QC_all_samples.R
```

This will:
- Load raw data for all 29 samples
- Calculate QC metrics (nFeature, nCount, % mitochondrial)
- Filter cells based on QC thresholds
- Save filtered samples to `data/QC_Results_v4/`
- Generate QC visualizations

### 2. Output Files

After QC, the following files are generated:
- `GSM*_qc.rds` - Filtered Seurat objects for each sample
- `qc_statistics.csv` - Summary statistics for all samples
- `qc_violin_condition.png` - QC metrics by condition
- `qc_violin_sample.png` - QC metrics by sample
- `qc_scatter.png` - nCount vs nFeature scatter plot

## Results Summary

### Cells After QC

| Condition | Samples | Total Cells | Mean Cells/Sample |
|-----------|---------|------------|------------------|
| GA_skin | 8 | ~62,000 | ~7,750 |
| Healthy_skin | 21 | ~53,000 | ~2,500 |

## References

- **GSE158924**: "Single-cell transcriptomics of granuloma annulare and necrobiosis lipoidica reveal innate immune signature"
- **GSE150672**: "Single-cell landscape of skin lesions in lichen planus"
- **GSE226896**: "Single-cell analysis of normal and lichen planus skin"
- **GSE162183**: "Human skin single cell atlas of healthy adults"
- **GSE130973**: "Human skin tumor and adjacent normal tissue"
- **GSE153760**: "Single-cell transcriptomic landscape of human skin"

## License

MIT License
