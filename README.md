# Integrating Causal Inference and Deep Learning for Alzheimer's Disease Single-Cell Target Discovery and Drug Screening

## Overview

This repository contains all analysis code for a multi-stage translational pipeline that integrates Mendelian randomization (MR), Bayesian colocalization, mediation analysis, single-cell multi-omics validation, and deep learning-based drug screening for Alzheimer's disease (AD).

## Directory Structure

```
├── R/
│   ├── 01_data_processing/          # eQTL and reference data processing
│   ├── 02_MR_colocalization/        # MR analysis and Bayesian colocalization
│   ├── 03_mediation/                # Mediation MR and endophenotype processing
│   ├── 04_pheWAS_enrichment/        # PheWAS and pathway enrichment
│   ├── 05_single_cell/              # Seurat pipeline, cell annotation, DE analysis
│   └── 06_visualization/            # Publication-quality figures
├── notebooks/
│   ├── 01_preprocessing/            # Feature and embedding preprocessing
│   ├── 02_training/                 # DTI model training and ablation
│   ├── 03_zinc_screening/           # ZINC compound library screening
│   └── 04_analysis/                 # Supplementary analysis and plots
├── README.md
└── environment.yml
```

## Pipeline

### Stage 1: Single-Cell MR Screening
- **Input**: Bryois et al. 2022 single-cell eQTL data (8 brain cell types), 3 AD GWAS cohorts
- **Scripts**: `R/01_data_processing/process_sceQTL.R`, `R/02_MR_colocalization/celltype_MR_analysis.R`
- **Output**: Cell-type-specific causal genes for AD (FDR < 0.05)

### Stage 2: Bayesian Colocalization
- **Input**: MR-significant gene-cell type pairs
- **Scripts**: `R/02_MR_colocalization/coloc_analysis.R`, `R/02_MR_colocalization/merge_MR_coloc.R`
- **Output**: Colocalized gene-cell type pairs (PP.H4 > 0.8)

### Stage 3: Mediation MR
- **Input**: 12 significant genes, 33 endophenotype GWAS, 3 AD GWAS
- **Scripts**: `R/03_mediation/process_endophenotypes_step1.R` → `step2.R` → `filter_causal_endophenotypes.R` → `gene_endophenotype_MR.R` → `calculate_mediation.R`
- **Output**: Mediated proportions via endophenotypes (CSF Aβ42, pTau, etc.)

### Stage 4: Single-Cell Multi-Omics Validation
- **Input**: GSE243292 snRNA-seq dataset, golden coloc hits
- **Scripts**: `R/01_data_processing/process_10x_data.R`, `R/05_single_cell/seurat_pipeline.R`, `cell_annotation.R`, `differential_expression.R`, `R/01_data_processing/extract_significant_eQTL.R`
- **Output**: Cell-type-specific differential expression validation

### Stage 5: PheWAS and Enrichment
- **Input**: 12 candidate gene eQTLs, UK Biobank and FinnGen phenotypes
- **Scripts**: `R/04_pheWAS_enrichment/pheWAS_analysis.R`, `enrichment_analysis.R`
- **Output**: Off-target safety assessment, GO/KEGG/Reactome pathway enrichment

### Stage 6: Deep Learning Drug Screening
- **Input**: DrugBank + KiBA + Davis datasets, ZINC compound library
- **Notebooks**: `notebooks/01_preprocessing/` → `notebooks/02_training/` → `notebooks/03_zinc_screening/`
- **Output**: Top drug candidates targeting BIN1 SH3 domain

## Dependencies

### R Packages
```
TwoSampleMR (>= 0.6.29)
coloc (>= 5.2.3)
susieR
ieugwasr (>= 1.1.0)
Seurat (>= 4.3.0)
harmony
clusterProfiler
org.Hs.eg.db
locuscomparer
ggplot2
dplyr
data.table
```

### Python Environment
See `environment.yml` for full specification. Key packages:
```
python >= 3.10
pytorch >= 2.6.0 (CUDA 12.4)
rdkit >= 2024.3.2
transformers (ESM-2)
admet-ai
pandas
numpy
scikit-learn
matplotlib
seaborn
```

## Environment Variables

Before running PheWAS analysis, set your OpenGWAS JWT token:
```r
Sys.setenv("OPENGWAS_JWT" = "your_token_here")
```

## Data Requirements

- **Bryois et al. 2022 sc-eQTL**: 8种脑细胞类型的单细胞eQTL数据，用于细胞类型特异性MR分析
- **AD GWAS (3 cohorts)**: 三个阿尔茨海默病GWAS队列（IEU、GWAS Catalog），作为MR分析的结局变量
- **GSE243292 snRNA-seq**: 单核RNA测序数据，用于单细胞多组学验证
- **33 Endophenotype GWAS**: 内表型GWAS数据（CSF Aβ42、pTau等），用于中介MR分析
- **DrugBank XML**: 药物-靶点相互作用数据，用于深度学习模型训练
- **KiBA / Davis**: 药物-靶点结合亲和力基准数据集，用于模型训练和评估
- **ZINC Compound Library**: 化合物库，用于虚拟筛选
- **PLINK 1.9 + EUR reference panel**: LD clumping工具和参考面板，用于MR分析中的SNP去冗余
- **hg38ToHg19 liftover chain**: 基因组坐标转换文件，用于统一不同数据源的基因组版本
- **refTSS v4.1**: 转录起始位点参考注释，用于eQTL功能注释

## Usage

### R Analysis
Execute scripts in numbered order within each `R/` subdirectory. Scripts use relative paths with `./data/` as the base data directory.

### Python Notebooks
Execute notebooks in numbered order within each `notebooks/` subdirectory. Set `data_dir` variable at the top of each notebook to point to your data directory.

## License

This code is provided for research purposes. Please cite the associated publication when using this code.
