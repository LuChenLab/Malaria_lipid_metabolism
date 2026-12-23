---
title: "MRS: Metabolism-Related Score Model"
output: html_document
---

<p style="font-size: 130%; font-weight: bold; color: black; line-height: 1.6; text-align: justify;">
This is a quick walkthrough of the MRS pipeline (version 2.0.0) for prioritizing metabolism-related genes in <em>Plasmodium falciparum</em>. MRS is built for the common situation in gene prioritization where only positive (labeled) genes are available. The pipeline is locked: a stratified 70/30 train/test split is fixed first and the held-out test partition is never touched during development; missing values are imputed by the global feature median; reliable negatives are identified from the unlabeled majority by Spy-based positive-unlabeled (PU) learning; features are selected ablation-first with a base XGBoost model; and the final XGBoost model is trained by full hyperparameter tuning on the selected features. Starting from a feature matrix and a list of positive genes, a single call to <code>MRS_pipeline()</code> runs the entire analysis and returns the scored candidate ranking. In our study, MRS was applied to explore lipid metabolism-related genes in <em>P. falciparum</em> and successfully identified a candidate gene, CAP (gene ID anonymized in this tutorial pending publication).
</p>



# 1. Environment Setup and Data Loading
## 1.1. Install the MRS package locally
When working at the repository root, run `install.packages("MRS_Package/MRS_2.0.0.tar.gz", repos = NULL, type = "source")`. From inside the `MRS_Package/` directory:

``` r
install.packages("MRS_2.0.0.tar.gz", repos = NULL, type = "source")
```

## 1.2. Load the package

``` r
library(MRS)
```

## 1.3. Load the example feature matrix
The example feature matrix contains 5720 protein-coding *P. falciparum* genes and 21 numeric features describing expression dynamics in *P. falciparum* and *P. berghei* (stage correlation, tau, range, mean rate, AUC, slope, std dev, number of peaks, mean absolute change) plus three gene-level scores (MIS, MFS, Pb RGR). `Standardize_features()` maps the legacy column names to the current naming scheme; when you bring your own feature matrix, one row per gene with an ID column and numeric feature columns is all that is required.

``` r
feature_data <- Standardize_features(readRDS("../Data/03_GeneInfo_forML.Rds"))
feature_data[1:5, c("ID", "pearson_PfwithPb", "tau_pf", "MIS")]
```

```
## Key: <ID>
##               ID pearson_PfwithPb    tau_pf   MIS
##           <char>            <num>     <num> <num>
## 1: PF3D7_0100100                0 0.5746638 1.000
## 2: PF3D7_0100200                0 0.9636766 0.182
## 3: PF3D7_0100300                0 0.7338593 0.663
## 4: PF3D7_0100400                0 0.9739218 0.984
## 5: PF3D7_0100500                0        NA 0.146
```

## 1.4. Positive genes and candidates
The only biological input the pipeline needs is the set of positive genes. Here we use the reference positive set K4C3_GO: the 24 GO-annotated lipid genes from the trophozoite-peak expression cluster of the 134-gene union heatmap. The genes to be scored are the 177 conserved *P. falciparum* genes (one-to-one *P. berghei* orthologs passing the Mfuzz dynamic-expression filter in both species); both vectors ship with the package.

``` r
data(positive_genes_K4C3GO)
data(candidates_177)
length(positive_genes_K4C3GO)
```

```
## [1] 24
```

``` r
length(candidates_177)
```

```
## [1] 177
```

# 2. Run the MRS pipeline
A single call runs the locked split, imputation, Spy PU-learning, ablation-first feature selection, final XGBoost tuning, and candidate scoring.

``` r
result <- MRS_pipeline(
  feature_data,
  positive_ids  = positive_genes_K4C3GO,
  candidate_ids = candidates_177,
  split_ratio   = 0.7,      # reference gi7 scheme
  n_cores       = 2         # PSOCK workers
)
# Anonymize the unpublished target gene (rank 6 in the reference run) and the
# internal default seed for public display
result$scores$ID[result$scores$Rank == 6L] <- "CAP"
result$summary$seed <- "internal default"
```

# 3. Inspect the results
## 3.1. Run summary
The summary records the locked-split geometry, the selected Spy PU parameters, the number of labeled positives/reliable negatives in the training and test partitions, the selected feature subset size, and the pooled out-of-fold CV and held-out test metrics of the final model.

``` r
result$summary
```

```
##                seed split_ratio impute_method n_positive n_candidates spy_ratio
##              <char>       <num>        <char>      <int>        <int>     <num>
## 1: internal default         0.7 global_median         24          177      0.15
##    threshold pu_search_AUC train_pos train_neg test_pos test_neg best_k
##        <num>         <num>     <int>     <int>    <int>    <int>  <num>
## 1:      0.05     0.8181698        17      2182        7      955     15
##       cv_AUC  cv_AUPRC  test_AUC test_AUPRC
##        <num>     <num>     <num>      <num>
## 1: 0.9546288 0.5207616 0.8260284  0.4654283
```

## 3.2. Top-ranked candidates
`result$scores` holds the full 177-gene ranking; the unpublished target gene is anonymized as "CAP". Note that exact XGBoost cross-validation results can vary slightly across different caret/xgboost builds, whereas the split, imputation, and Spy-PU stages are deterministic.

``` r
head(result$scores, 10)
```

```
##                ID      Prob  Rank Is_training_positive
##            <char>     <num> <int>               <lgcl>
##  1: PF3D7_1011300 0.9994126     1                 TRUE
##  2: PF3D7_0205800 0.9991068     2                 TRUE
##  3: PF3D7_0203300 0.9948471     3                FALSE
##  4: PF3D7_0704700 0.9942938     4                FALSE
##  5: PF3D7_1146900 0.9909105     5                FALSE
##  6:           CAP 0.9893229     6                FALSE
##  7: PF3D7_0403500 0.9884435     7                FALSE
##  8: PF3D7_0520400 0.9878908     8                FALSE
##  9: PF3D7_0929700 0.9870861     9                FALSE
## 10: PF3D7_1024300 0.9866518    10                FALSE
```

``` r
result$scores[result$scores$ID == "CAP", ]
```

```
##        ID      Prob  Rank Is_training_positive
##    <char>     <num> <int>               <lgcl>
## 1:    CAP 0.9893229     6                FALSE
```

# 4. Model development details
## 4.1. Spy PU-learning parameter search

``` r
head(result$pu_params, 5)
```

```
##    spy_ratio threshold       AUC
## 6       0.15      0.05 0.8181698
## 15      0.20      0.25 0.8169018
## 23      0.30      0.15 0.8160454
## 14      0.20      0.20 0.8142853
## 16      0.25      0.05 0.8116165
```

## 4.2. Ablation-first feature selection
The base XGBoost ranks all 21 features; top-K subsets are scored by 10-fold up-sampled CV, and the best subset is chosen by CV AUC.

``` r
result$ablation_cv[, c("K", "CV_AUC", "CV_AUPRC")]
```

```
##        K    CV_AUC  CV_AUPRC
##    <num>     <num>     <num>
## 1:    15 0.9446946 0.5445469
## 2:    12 0.9310401 0.5706551
## 3:    10 0.9250418 0.5318903
## 4:    18 0.9179517 0.4746538
## 5:    21 0.9060899 0.4585106
## 6:     5 0.9044050 0.1045435
## 7:     8 0.8978271 0.3574465
```

``` r
result$selected_features
```

```
##  [1] "Pb_num_peaks"       "Pb_mean_rate"       "Pf_slope"          
##  [4] "Pf_range"           "tau_pf"             "Pf_mean_rate"      
##  [7] "Pb_std_dev"         "Pb_slope"           "pearson_PfwithPb"  
## [10] "PB_RGR"             "Pb_mean_abs_change" "Pb_auc"            
## [13] "Pb_range"           "Pf_std_dev"         "tau_pb"
```

## 4.3. Final tuned hyperparameters

``` r
result$best_tune
```

```
##    nrounds max_depth   eta gamma colsample_bytree min_child_weight subsample
##      <num>     <num> <num> <num>            <num>            <num>     <num>
## 1:     200         3   0.3     0                1                1       0.8
##    lambda alpha
##     <num> <num>
## 1:      1     0
```

# 5. Visualization
## 5.1. Feature importance driving the ablation order

``` r
Plot_feature_importance(result, top_n = 15)
```

![plot of chunk fig-feature-importance](Tutorial_files/figure-gfm/fig-feature-importance-1.png)

## 5.2. Top of the candidate ranking

``` r
Plot_rank(result$scores, top_n = 20, target_id = "CAP")
```

![plot of chunk fig-rank](Tutorial_files/figure-gfm/fig-rank-1.png)

# 6. Using MRS with your own data
Prepare a feature matrix with one row per gene (an ID column plus numeric features), collect your positive gene IDs, and call `MRS_pipeline(feature_data, positive_ids = your_genes)`. If `candidate_ids` is omitted, all non-positive genes are scored. All tuning grids, the split ratio, and the imputation method can be overridden via function arguments; the defaults reproduce the reference pipeline.
