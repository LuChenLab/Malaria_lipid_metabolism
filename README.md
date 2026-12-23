# Malaria Lipid Metabolism Analysis & MRS R Package

> **Note**: All analyses and the development of the MRS package were conducted using **R version 4.0.2**, ensuring compatibility and reproducibility within this environment. The full list of R packages and their versions used during the analysis is provided in Session_info.txt.

This repository includes:

1. 📊 **Malaria Lipid Metabolism Analysis** — A computational pipeline based on single-cell RNA-seq and bulk RNA-seq to identify conserved lipid metabolism-related genes in *Plasmodium* species and prioritize functional candidates for downstream validation.

2. 🤖 **MRS (Metabolism-Related Score) R Package** — A machine learning framework built on Spy-PU learning (Spy-based positive-unlabeled learning), designed for gene classification in datasets containing only positive samples. Includes reliable-negative identification, ablation-first feature selection, and final XGBoost tuning.

---

## 📊 1. Malaria Lipid Metabolism Analysis

We jointly analyzed scRNA-seq data from *Plasmodium falciparum* and *Plasmodium berghei* IDC stages. A lipid metabolism gene, **CAP**, was identified and shown to regulate phosphatidylcholine and phosphatidylethanolamine biosynthesis via interaction with host CTL1.

<div align="center">
  <img src="image/01_scRNA-seq_Data.png" alt="Malaria scRNA-seq data overview" width="650"/>
  <p>
  <strong>Figure 1.</strong>
  UMAP visualization of IDC-stage scRNA-seq for
  <i>P. falciparum</i> and <i>P. berghei</i>, downloaded from the
  <a href="https://www.malariacellatlas.org" target="_blank">Malaria Cell Atlas</a>.
</p>
</div>

### 📁 Dataset Overview

This folder contains core datasets used throughout the analysis, including single-cell and bulk RNA-seq data, gene annotation, and machine learning input features.

| File / Folder              | Description |
|----------------------------|-------------|
| `01_01_Pb_10X/`            | Single-cell RNA-seq dataset of *Plasmodium berghei*, including raw gene expression matrix and cell-level phenotype annotations. Data sourced from the [Malaria Cell Atlas](https://www.malariacellatlas.org). |
| `01_01_Pf_10X/`            | Single-cell RNA-seq dataset of *Plasmodium falciparum*, including raw gene expression matrix and cell-level phenotype annotations. Data sourced from the [Malaria Cell Atlas](https://www.malariacellatlas.org). |
| `01_03_Gene_Orth_Data.Rds` | One-to-one ortholog mapping between *P. berghei* and *P. falciparum*, enabling cross-species gene name translation. |
| `03_GeneInfo_forML.Rds`    | Feature matrix with gene-level annotations and binary labels used as input for the MRS model. |
| `04_raw_counts.txt`        | Bulk RNA-seq raw count matrix from the CAP knockout experiment (phenotype data not available). |


## 📜 Key Scripts

The analysis scripts are organized by module prefix:

- `01_` scripts: Single-cell preprocessing, Seurat object construction, scmap-based annotation, and transcriptomic feature analysis.
- `02_` scripts: Gene temporal expression analysis using [Mfuzz](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2139991/), aimed at identifying conserved trophozoite-stage upregulated genes.
- `03_` scripts: Expression analysis of lipid metabolism-related genes. Machine learning-based gene prioritization is provided by the MRS package (see Section 2).
- `04_` scripts: Differential expression (DE) analysis of CAP knockout bulk RNA-seq data using [DESeq2](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-014-0550-8).

| Script | Description |
|--------|-------------|
| `01_01_Making_SeuratObject_Pb_10X.Rmd` | Constructs Seurat object from *P. berghei* 10X data. |
| `01_02_Making_SeuratObject_Pf_10X.Rmd` | Constructs Seurat object from *P. falciparum* 10X data. |
| `01_03_Scmap.Rmd` | Performs cell type and stage assignment using [Scmap](https://www.nature.com/articles/nmeth.4644). |
| `01_04_scRNAseq_conclusion.Rmd` | Summary of single-cell RNA-seq results and temporal feature characteristics. |
| `02_01_Mfuzz_Pb.Rmd` | Temporal expression clustering for *P. berghei* using Mfuzz. |
| `02_02_Mfuzz_Pf.Rmd` | Temporal expression clustering for *P. falciparum* using Mfuzz. |
| `02_03_Mfuzz_Conclusion.Rmd` | Summary and comparison of dynamic gene expression patterns. |
| `03_01_LipidGene_expression.Rmd` | Expression analysis of lipid metabolism-related genes. |
| `04_DESeq2.Rmd` | Differential expression analysis for CAP knockout using DESeq2. |


## 📊 Analysis Outputs

This folder contains `.Rds` files with processed results from each major analysis step. Files with `pb` and `pf` denote *P. berghei* and *P. falciparum*, respectively.

| File(s) | Description |
|---------|-------------|
| `01_04_DE_pb.Rds`, `01_04_DE_pf.Rds` | Stage-specific marker genes identified from single-cell data for each species. |
| `01_04_dds_res.Rds` | DESeq2 pseudobulk result object combining both species. |
| `02_01_pb_mfuzz_cl.Rds`, `02_02_pf_mfuzz_cl.Rds` | Mfuzz clustering results (cluster labels). |
| `02_01_pb_mfuzz_df.Rds`, `02_02_pf_mfuzz_df.Rds` | Preprocessed expression matrices used in Mfuzz analysis. |
| `02_01_pb_mfuzz_gene.Rds`, `02_01_pf_mfuzz_gene.Rds` | Final selected conserved stage-enriched genes. |
| `02_01_pb_mfuzz_plotdata.Rds`, `02_01_pf_mfuzz_plotdata.Rds` | Processed data for Mfuzz cluster visualization. |

---

## 🤖 2. MRS: Metabolism-Related Score Model

MRS (version 2.0.0) is an R package built on [`caret`](https://github.com/topepo/caret) and XGBoost for gene prioritization when **only positive (labeled) genes are available**. The package tarball, tutorial source, and rendered tutorial are in the [`MRS_Package/`](MRS_Package/) folder.

Given a feature matrix and a list of positive genes, a single call to `MRS_pipeline()` runs the locked pipeline:
1. Stratified 70/30 train/test split locked first (internal default seed, user-adjustable via `seed`); the test partition is never used during model development.
2. Global-median imputation of missing feature values.
3. Spy-based positive-unlabeled (PU) learning to identify reliable negatives from the unlabeled genes.
4. Ablation-first feature selection with base XGBoost (feature importance -> top-K subsets scored by 10-fold CV -> best K).
5. Full XGBoost hyperparameter tuning on the selected features, followed by candidate scoring and ranking.

In the reference example (K4C3_GO: 24 positive genes, 177 conserved candidates, package default seed), the pipeline selects K = 15 features and recovers the target gene **CAP (PF3D7_1368000)** at **rank 6** in the reference environment (R 4.0.2, caret 6.0-90). Exact XGBoost cross-validation rankings may vary slightly with other caret/xgboost versions.

### ⚙️ Key Features

- Positive-only input: just supply a feature matrix and positive gene IDs
- Spy-PU learning with inner grid search for reliable-negative identification
- Ablation-first feature selection (K chosen automatically by CV)
- Final XGBoost tuning, candidate ranking, and built-in visualization helpers
- Reference vectors bundled in the package: `positive_genes_K4C3GO` and `candidates_177`

## 💻 Environment & Dependencies
The reference analysis was run under R version 4.0.2 (caret 6.0-90). The package depends on R (>= 4.0.2), caret, xgboost, pROC, PRROC, e1071, data.table, foreach, and doParallel; see the package DESCRIPTION file for details.

## 🚀 Getting Started

```r
# Install from the repository root
install.packages("MRS_Package/MRS_2.0.0.tar.gz", repos = NULL, type = "source")
library(MRS)

# Bundled reference example (or use your own feature matrix and positive IDs)
feature_data <- Standardize_features(readRDS("Data/03_GeneInfo_forML.Rds"))
data(positive_genes_K4C3GO)
data(candidates_177)

result <- MRS_pipeline(
  feature_data,
  positive_ids  = positive_genes_K4C3GO,
  candidate_ids = candidates_177,
  target_id     = "PF3D7_1368000"  # CAP
)

head(result$scores, 10)
Plot_feature_importance(result)
Plot_rank(result$scores, top_n = 20, target_id = "PF3D7_1368000")
```

## 🔹 Examples
A full step-by-step walkthrough with the reference example is available in [`MRS_Package/Tutorial.md`](MRS_Package/Tutorial.md). Additional background is also available in the [Wiki](https://github.com/LuChenLab/Malarialipidmetabolism/wiki).

---

## 📚 References

1. **Howick VM**, Russell AJC, Andrews T, Heaton H, Reid AJ, Natarajan K, Butungi H, Metcalf T, Verzier LH, Rayner JC, Berriman M, Herren JK, Billker O, Hemberg M, Talman AM, Lawniczak MKN. (2019). *The Malaria Cell Atlas: Single parasite transcriptomes across the complete Plasmodium life cycle*. **Science**, 365(6455):eaaw2619. https://doi.org/10.1126/science.aaw2619

2. **Kuhn M.** (2008). *Building Predictive Models in R Using the caret Package*. **Journal of Statistical Software**, 28(5), 1–26. https://doi.org/10.18637/jss.v028.i05

3. **Liu B.**, **Dai Y.**, **Li X.**, **Lee W.S.**, and **Yu P.S.** (2003). *Building text classifiers using positive and unlabeled examples*. In *Proceedings of the Third IEEE International Conference on Data Mining (ICDM)*, pp. 179–186. https://doi.org/10.1109/ICDM.2003.1250918


## 🔗 Cite This Repository

If you use the **Malaria Lipid Metabolism Analysis** pipeline or the **MRS** R package in your work, please cite this repository:

> This repository accompanies a manuscript currently under peer review. Citation details will be updated upon publication.

