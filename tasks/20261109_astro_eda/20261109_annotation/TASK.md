# Annotation of the 18 astrocyte WNN clusters

Subtask of `tasks/20261109_astro_eda` (read its TASK.md and results/tables first).

## Goal
Collect the evidence needed to label each WNN cluster (`seurat_clusters`, res 0.5) and keep a cluster-to-label table
that Mike edits and confirms. Labels are decided by Mike; scripts only produce evidence.

## Decisions
- 2026-11-09 (Mike): keep all clusters, including 1, 3, 12, 14, 16, 17 (possible disease-specific states) and
  13, 15 (neuron / oligodendrocyte signal) for now.

## Inputs
- The astrocyte object (path in config.yaml), read-only
- Parent results: `../results/tables/` (markers, composition, per-sample cluster proportions, dot expression)

## Evidence produced
1. `01_evidence.R` (bg, loads the object)
   - Cluster similarity: Pearson correlation of pseudobulk mean log-expression over the RNA variable features, and a dendrogram
   - Pairwise DE (presto) of each cluster against its 2 most similar clusters, to separate neighbouring clusters
   - AddModuleScore for the gene sets in config.yaml: mean per cluster, and fraction of cells per cluster above the
     99th percentile of the neuron / oligo / OPC / microglia / vascular scores (contamination estimate)
2. `02_disease_within_dataset.R` (light, parent tables only)
   - Per dataset with Healthy and disease samples (>= 3 samples with >= 50 cells each per group): per-sample cluster
     proportions, disease vs Healthy, Wilcoxon rank-sum test. Exploratory; p-values are not corrected and serve only
     to rank clusters, since sample numbers are small.
3. `03_plots.R`: plots of the above
4. `results/annotation.csv`: draft label per cluster with evidence and confidence, to be edited by Mike

## How to run
```
./remote.sh bg -T tasks/20261109_astro_eda/20261109_annotation evidence 'Rscript tasks/20261109_astro_eda/20261109_annotation/scripts/01_evidence.R'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261109_annotation/scripts/02_disease_within_dataset.R'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261109_annotation/scripts/03_plots.R'
```

## Evidence summary (2026-11-09)
- Cluster tree (01_cluster_dendrogram.png) has two main branches: A = {0, 8, 1, 10, 5, 13, 12, 17} with high
  homeostatic genes (SLC1A2, GRM3); B = {3, 9, 7, 4, 2, 6, 16, 11} with high GFAP / CD44 and all midbrain clusters.
  14 and 15 are outliers.
- Within-dataset disease vs Healthy: 12 occurs in both HD and Healthy samples of HD_RNA_NC; 14 and 17 are higher in
  Healthy samples there; 16 occurs in 1-2 samples per group of PD_RNA_MN. None of 12/14/16/17 is disease-specific
  by this test. Clusters that are higher in disease in several datasets: 10 (FTLD, MS, AD), 7 (AD, MS, TDP), 11 (Drug), 3 (MDD, HD).
- Contamination: 26% of cluster 13 cells exceed the 99th percentile of the neuron score, 55% of cluster 15 cells exceed that of the oligo score.
- Draft labels in `results/annotation.csv`; column `final_label` is for Mike.

## Status
- 2026-11-09: superseded by `../20261109_annot_by_region` (annotation per region branch). Kept as first-pass evidence.
