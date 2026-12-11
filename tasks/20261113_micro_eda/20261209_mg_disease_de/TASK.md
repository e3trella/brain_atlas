# All microglia: disease vs Healthy DE genes within each dataset

## Goal
Differentially expressed genes of all microglia (all microglia subtypes pooled per sample) between each disease group and
Healthy, computed separately within each `DATASET`, so that no comparison mixes datasets. Same method as the sibling
subtask `20261209_c3_disease_de` (C3 only), applied to all microglia.

Two runs with the same cells, samples and method, differing only in the RNA counts:
- **Measured RNA (main result)**: measured snRNA counts from `merged_rna.h5ad`, in `results/measured_rna/`
- Seurat counts: `counts` layer of the Seurat object, in `results/`. In the C3 subtask this layer was not the measured
  counts, so this run is kept for comparison.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): RNA `counts` layer
  (Seurat run)
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (read-only):
  corrected metadata that replaces `obj@meta.data` (the object's own metadata has errors); source of the cells and of
  the sample annotation in both runs
- `data/processed/Atlas_20260721/merged_rna.h5ad` (read-only): measured snRNA counts (incl. RNA of Multiome samples);
  structure described in `20261209_c3_disease_de/TASK.md`

## Method
- Cells: `DISEASE` Huntington / Alcohol, `mg_level3` C11_IRF4_striatum, C5_T_NK_CD8, C8_BAM_LYVE1 and snATAC-only cells
  removed. The remaining 10 subtypes (C0-C4, C6, C7, C9, C10, C12) are pooled.
- `01_pseudobulk.R` (Seurat run): loads the object, checks that it has the same cells in the same order as the
  metadata, replaces `obj@meta.data`, and sums the counts per sample (`batch`) = pseudobulk; also the cells with
  count > 0 per sample and gene, and the cells of each subtype per sample.
- `02_pseudobulk_measured.R` (measured run): the same from the h5ad (`rhdf5`, 5,000 cells per chunk). Gene masks are
  ignored.
- `03_edger.R [subfolder]`: per dataset, samples with >= `min_cells_per_sample` (10) microglia; a disease group is
  tested only if it and Healthy of the same dataset each have >= `min_samples_per_group` (3) such samples. One edgeR
  model per dataset (`~ group`, Healthy as reference; `filterByExpr`, TMM, `glmQLFit(robust = TRUE)`),
  quasi-likelihood F-test of each disease vs Healthy. The sample is the unit of replication. FDR = Benjamini-Hochberg
  within each comparison. Also writes the subtype composition per dataset x group.
- `04_plots.R [subfolder]`: plots from the tables of 03.
- `05_compare_runs.R`: per-sample and per-gene total counts and DE results of the two runs.
- `06_check_de_masks.R` (check only): kept samples with h5ad mask 0 for each DE gene of the measured run.

## Outputs
`results/measured_rna/` (measured run) and `results/` (Seurat run) have the same files:
- `pseudobulk.rds`: list of `counts` and `detected` (genes x samples), `samples` (one row per sample) and `subtypes`
  (samples x subtypes, cells)
- `tables/samples.csv`: per sample: dataset, group, sex, age, region, microglia, median nCount_RNA, `kept` (>= 10
  cells); the measured run also has `median_measured_counts`
- `tables/design.csv`: per dataset x group: samples, samples kept, cells, sex, age, regions, `status` (tested or why not)
- `tables/subtype_composition.csv`: per dataset x group x subtype (kept samples): cells, % pooled, mean % per sample
- `tables/de/<DATASET>__<disease>_vs_Healthy.csv`: all tested genes, sorted by p: `logFC` (log2, disease / Healthy),
  `logCPM`, `F`, `PValue`, `FDR`, `pct_disease` / `pct_healthy` (% of cells with count > 0 in the kept samples)
- `tables/de_all.csv.gz`: all comparisons in one table
- `tables/de_summary.csv`: per comparison: samples, cells, genes tested, genes with FDR < 0.05, up / down genes with
  FDR < 0.05 and |log2FC| >= 0.5, top 10 up and down genes
- `plots/01_volcano.png`, `plots/02_de_counts.png`, `plots/03_logfc_heatmap.png` (genes DE in >= 2 comparisons; only
  if there are >= 2 such genes), `plots/04_pvalue_hist.png`, `plots/05_subtype_composition.png`

Only in `results/measured_rna/`:
- `tables/compare_with_seurat_counts.csv`, `tables/compare_gene_totals.csv`, `plots/06_logfc_seurat_vs_measured.png`
- `tables/de_genes_mask0.csv`: per DE gene: kept samples with mask 0 in the disease group and in Healthy

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda/20261209_mg_disease_de pseudobulk_measured 'OMP_NUM_THREADS=4 Rscript tasks/20261113_micro_eda/20261209_mg_disease_de/scripts/02_pseudobulk_measured.R'
./remote.sh bg -T tasks/20261113_micro_eda/20261209_mg_disease_de pseudobulk 'OMP_NUM_THREADS=4 Rscript tasks/20261113_micro_eda/20261209_mg_disease_de/scripts/01_pseudobulk.R'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_mg_disease_de/scripts/03_edger.R measured_rna > tasks/20261113_micro_eda/20261209_mg_disease_de/logs/edger_measured.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_mg_disease_de/scripts/04_plots.R measured_rna > tasks/20261113_micro_eda/20261209_mg_disease_de/logs/plots_measured.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_mg_disease_de/scripts/03_edger.R > tasks/20261113_micro_eda/20261209_mg_disease_de/logs/edger.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_mg_disease_de/scripts/04_plots.R > tasks/20261113_micro_eda/20261209_mg_disease_de/logs/plots.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_mg_disease_de/scripts/05_compare_runs.R > tasks/20261113_micro_eda/20261209_mg_disease_de/logs/compare_runs.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_mg_disease_de/scripts/06_check_de_masks.R > tasks/20261113_micro_eda/20261209_mg_disease_de/logs/check_de_masks.log 2>&1'
```
02 reads about 100,000 rows of the h5ad (about 11 minutes); 01 loads the full object (minutes); the others take seconds.

## Decisions
- 2026-12-09 (Mike): corrected metadata replaces `obj@meta.data`; exclude Huntington, Alcohol and C11_IRF4_striatum.
- 2026-12-09 (Mike): "all microglia" excludes C5_T_NK_CD8 and C8_BAM_LYVE1 (not microglia).
- 2026-12-09 (Mike): both runs (measured counts and Seurat counts), as in the C3 subtask; measured counts are the main
  result.
- 2026-12-09: method, thresholds, `exclude_genes`, model `~ group` without sex or age covariates, and handling of the
  gene masks are those of `20261209_c3_disease_de` (reasons there).
- 2026-12-09: all microglia subtypes are pooled per sample. A DE gene can therefore come from a change in subtype
  proportions (e.g. more C2_Lipid_GPNMB cells in disease) as well as from a change of expression within subtypes; the
  two are not separated. `tables/subtype_composition.csv` and plot 05 show the composition of each tested group.

## Findings, measured RNA (2026-12-09, main result)
- 100,688 microglia in 435 samples; all are in the h5ad. 17 comparisons in 14 datasets are tested. Not tested
  (`tables/design.csv`): all MS datasets and PTSD_RNA_CNS (Healthy < 3 kept samples or none), MDD_RNA_NN, and AD in
  ALS_Multi_PNAS_1 (1 sample).
- DE genes (FDR < 0.05, |log2FC| >= 0.5, up / down): ALSFTLD_RNA_CNS FTLD 177 / 175, ALSFTLD_RNA_CNS ALS 139 / 44,
  AD_Multi_SA 87 / 143, Drug_RNA_NC_1 160 / 22, PD_Multi_NA_1 30 / 13, AD_Multi_CG_1 8 / 7, MDD_RNA_NC 5 / 2,
  PD_RNA_MN 2 / 3. No gene with FDR < 0.05 in the other 9 comparisons (AD_RNA_NC_1, ALS_Multi_PNAS_1 ALS and FTLD,
  ASD_RNA_CNS, COVID_RNA_CNS, PDAD_RNA_NA AD and PD, PD_RNA_Brain, PD_RNA_STM).
- p-value histograms: peak at 0 in the 8 comparisons with DE genes; rising towards 1 (conservative test) in
  ALS_Multi_PNAS_1 ALS and PDAD_RNA_NA PD.
- 868 genes are DE in at least one comparison; 123 in 2 and 13 in 3, none in more. Most shared genes are between
  AD_Multi_SA, ALSFTLD FTLD and Drug (e.g. PTPRG, IQGAP2, ATG16L2, CHI3L1 up in 3 comparisons; TNFRSF21 down in 3).
- Subtype composition (mean % per sample) differs strongly between groups in several tested datasets, so part of the
  DE genes can come from composition: C2_Lipid_GPNMB is 27.6% in FTLD vs 10.9% in Healthy (ALSFTLD_RNA_CNS), 39.8% vs
  9.8% in PD_Multi_NA_1 (GPNMB is among its up genes), 39.7% vs 21.6% in AD_Multi_SA; C7_Inflam_IL1B 15.8% vs 2.0% and
  C3 11.1% vs 3.3% in Drug_RNA_NC_1.
- Confounders in the tested groups (`tables/design.csv`): PD_Multi_NA_1 Healthy median age 27 vs PD 81, sex 9F/6M vs
  1F/13M; AD_Multi_SA sex 6F/3M vs 2F/8M, and several regions of one donor are separate samples (C3 subtask);
  AD_Multi_CG_1 median age 78 vs 59. The model has no sex or age covariate.
- Up genes of ALSFTLD ALS (SCN2A, GABRB3, STXBP1, CALM1, MAP1B, SCG3) and of MDD (CADM2, IL1RAPL1, KCNIP4, CNTNAP2)
  are neuronal genes; whether this is ambient RNA has not been checked.
- AD_Multi_SA up genes include FKBP5, TSC22D3, ZBTB16 and TXNIP, which are known glucocorticoid-responsive genes.
- Gene masks (`tables/de_genes_mask0.csv`): IL1B (down in FTLD, log2FC -2.92) has mask 0 in 7 of the 25 FTLD samples,
  so its decrease is not reliable. 13 DE genes of Drug_RNA_NC_1, 6 of FTLD, 2 of AD_Multi_SA and 1 of PD_Multi_NA_1
  have mask 0 in some kept samples.

## Findings, measured RNA vs Seurat counts (2026-12-09)
- Same 435 samples and 17 comparisons. Measured per-sample totals are 0.68-1.09 (median 0.90) of the Seurat totals;
  per-gene totals Spearman 0.987.
- logFC Pearson correlation between the runs: 0.21-0.79 (Drug 0.79, FTLD 0.61, PD_Multi_NA_1 0.64).
- DE genes in both runs: Drug 112 (226 Seurat, 182 measured), FTLD 16 (23, 352), PD_Multi_NA_1 5 (35, 43); all
  shared genes have the same sign. ALSFTLD ALS (183) and AD_Multi_SA (230) have DE genes only in the measured run.
