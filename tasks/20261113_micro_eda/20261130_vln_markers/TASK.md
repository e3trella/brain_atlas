# Violin plots of selected genes in pairs of immune subtypes

## Goal
Violin plots of RNA expression (`data` layer, log-normalised):
- C2_Lipid_GPNMB vs C6_Stress_HSP: GPNMB, MITF
- C3_Inflam_TMEM163 vs C7_Inflam_IL1B: IL1B, TMEM163, IL4R

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only)
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (read-only):
  corrected metadata that replaces `obj@meta.data` (the object's own metadata has errors).

## Method
- `01_extract.R`: checks that the object and the metadata have the same cells in the same order, replaces
  `obj@meta.data`, removes `DISEASE` Huntington / Alcohol and `mg_level3 == C11_IRF4_striatum`, and saves the expression of
  the 5 genes in the 4 subtypes.
- `02_plot.R`: one violin per subtype, one panel per gene; label = % of cells with expression > 0.
- `03_paired_samples.R`: per sample (`batch`) with >= `min_cells_per_subtype` (20) cells of both subtypes of a pair,
  mean log-normalised expression in each subtype; one line per sample. Paired Wilcoxon signed-rank test per gene
  (unit = sample) and number of samples with higher mean in the second subtype.

## Outputs (`results/`)
- `expr.rds`: per cell: subtype, DATA_MODALITY, DATASET, DISEASE and expression of the 5 genes
- `plots/vln_C2_C6.png`, `plots/vln_C3_C7.png`
- `tables/paired_sample_means.csv`: per pair, sample, subtype, gene: cells, mean expression, % cells > 0
- `tables/paired_tests.csv`: per pair and gene: samples, samples going up, median difference, paired Wilcoxon p
- `plots/paired_C2_C6.png`, `plots/paired_C3_C7.png`

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda/20261130_vln_markers extract 'OMP_NUM_THREADS=4 Rscript tasks/20261113_micro_eda/20261130_vln_markers/scripts/01_extract.R'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261130_vln_markers/scripts/02_plot.R'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261130_vln_markers/scripts/03_paired_samples.R'
```
`01_extract.R` loads the full object (minutes); `02_plot.R` and `03_paired_samples.R` read only `expr.rds` and the
metadata (seconds).

## Decisions
- 2026-11-30 (Mike): corrected metadata replaces `obj@meta.data`; exclude Huntington, Alcohol and C11_IRF4_striatum.
- 2026-11-30: "MIFT" in the request read as MITF.
- 2026-11-30 (Mike): All modalities kept, as in the parent task, so snATAC-only cells (MIDAS-predicted RNA) are included:
  C2 766, C3 148, C6 3, C7 0 cells. They can be left out with `exclude_modalities: [snATAC]` in `config.yaml`
  (only `02_plot.R` needs to be rerun).
- 2026-11-30 (Mike): gene sets swapped after the first version (which had IL1B / TMEM163 / IL4R for C2 vs C6 and
  GPNMB / MITF for C3 vs C7). `expr.rds` already had all 5 genes in all 4 subtypes, so only `02_plot.R` was rerun.

## Findings (2026-11-30, all modalities: C2 17,756, C6 3,926, C3 16,886, C7 3,372 cells)
- % of cells with expression > 0, C2 vs C6: GPNMB 44.6% vs 33.2%; MITF 74.7% vs 61.9%. Among expressing cells the
  levels are similar (GPNMB mode about 1.3-1.4, MITF about 1.7 vs 1.5).
- C3 vs C7: IL1B 23.2% vs 84.0%; TMEM163 86.6% vs 98.8%; IL4R 64.2% vs 94.4%. C7 is higher in both fraction and level
  for all three genes (TMEM163 mode about 3.1 vs 2.5, IL4R about 2.2 vs 1.6).

## Findings (2026-11-30, per-sample paired plot, >= 20 cells of each subtype)
- 2026-11-30 (Mike): paired per-sample plot chosen to show the C2 > C6 and C3 > C7 direction, with the sample as unit
  because cell-level comparisons of tens of thousands of cells give small p-values regardless of consistency across samples.
- C3 vs C7: 90 samples have cells of both, 12 have >= 20 of each (8 of them Drug_RNA_NC_1). Higher in C7: IL1B 12/12
  (median difference +0.86, p = 0.00049), TMEM163 11/12 (+0.47, p = 0.021; the exception is the AD_Multi_SA sample),
  IL4R 12/12 (+0.46, p = 0.00049). The 4 samples from other datasets go up as well.
- C2 vs C6: 211 samples have cells of both, 10 have >= 20 of each (MS_RNA_NCS_1 3, PD_RNA_Brain 2, PD_RNA_STM 2,
  Drug_RNA_NC_1 2, PD_RNA_MN 1). Both genes are lower in C6: GPNMB higher in C6 in 2/10 (median -0.43, p = 0.064),
  MITF 1/10 (-0.51, p = 0.0098). C2 > C6 is a decrease for GPNMB and MITF, not an increase.
- The smallest possible paired Wilcoxon p (all samples in one direction) is $2 / 2^{n}$: 0.00049 for 12 samples,
  0.002 for 10.
