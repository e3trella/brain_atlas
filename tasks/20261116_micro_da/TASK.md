# Microglia / immune object: differential accessibility (DA), disease vs Healthy

## Goal
For each disease, compare ATAC peak accessibility between disease cells and Healthy cells of the same `DATASET`.
First for all cells of the object, then separately for each `mg_level1` subset (Microglia, BAM, T_NK).

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): ATAC assay,
  93,724 binary peaks x 122,388 cells.
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (read-only):
  cell metadata, used instead of `obj@meta.data`.

## Method
- Comparisons: every `DATASET` x disease that has Healthy cells in the same `DATASET`, for the cell sets `All`,
  `Microglia`, `BAM`, `T_NK`. A comparison is tested if both groups have >= `min_cells` cells.
- Test: per peak, chi-square test of the 2 x 2 table (peak open / closed x disease / Healthy), cells as observations.
  Peaks open in >= `min_pct` of the cells of either group are tested. BH adjustment within each comparison.
- `log2fc` = log2((pct_disease + pseudo) / (pct_healthy + pseudo)). Significant: `padj < 0.05` and `|log2fc| >= 0.5`.

## Outputs (`results/`)
- `group_open_counts.rds`: peaks x groups matrix of the number of cells with the peak open, and the group table
- `peak_annot.csv`: closest gene of every peak
- `tables/da_<set>.csv.gz`: all tested peaks of all comparisons of a set
- `tables/da_significant.csv`: significant peaks; `tables/da_summary.csv`: one row per comparison
- `plots/`: number of significant peaks, ATAC depth against median log2fc, pct scatter per comparison

## How to run
```
./remote.sh bg -T tasks/20261116_micro_da counts 'Rscript tasks/20261116_micro_da/scripts/01_group_counts.R'
./remote.sh run 'Rscript tasks/20261116_micro_da/scripts/02_da.R'
./remote.sh run 'Rscript tasks/20261116_micro_da/scripts/03_plots.R'
```

## Decisions
- 2026-11-16 (Mike): MIDAS-predicted ATAC of snRNA-only cells is treated as measured data, so all 122,388 cells are used.
- 2026-11-16 (Mike): Cell-level comparison, not pseudobulk. Cells of one sample are not independent, so p-values are
  much smaller than a sample-level test would give; rank by effect size rather than by p-value.
- 2026-11-16 (Mike): Subsets are `mg_level1`.
- 2026-11-16 (Mike): No covariates in this pass (no ATAC depth, age, sex or region adjustment).
- 2026-11-16: "All" means all cells of the object, i.e. Microglia + BAM + T_NK.
- 2026-11-16: The matrix is binary, so the test is a chi-square test on open / closed counts instead of Seurat
  `FindMarkers`; it is computed from one peaks x groups count matrix and needs the object only once.
- 2026-11-16: Alcohol_RNA_HMG_1 (Alcohol, 107 cells) is computed like the other comparisons; whether to keep it is open.
- 2026-11-16 (Mike): Added the set `Homeostatic` (`mg_level2 == "Homeostatic"`, includes C0_Homeo_LowFeature),
  configured in `extra_sets`.
- 2026-11-16 (Mike): Subtype DA (`04_subtype_da.R`, `05_subtype_plots.R`): each `mg_level3` subtype against all other
  subtypes, all datasets and diseases pooled, after removing C5_T_NK_CD8 (4,565 cells). C8_BAM_LYVE1 is kept.
  Same test and thresholds. Outputs: `subtype_open_counts.rds`, `tables/subtype_da*.csv`, plots 04-06.
- 2026-11-16: Fixed an integer overflow in the chi-square statistic (product of cell numbers). It affected only
  C0 in the subtype DA; the disease comparisons of `02_da.R` were not affected (group sizes too small to overflow).

## Findings (2026-11-16, subtype DA)
- The result follows ATAC depth almost completely: r = 0.99 between log median `nCount_ATAC` of a subtype and the
  median log2fc of its tested peaks.
- High-depth subtypes (median nCount_ATAC 2,900-3,600) have 11,500-17,000 peaks up and none down: C10, C12, C9, C7, C6.
  Low-depth subtypes have only down peaks: C0 (1,371; 8,697 down), C4 (1,563; 3,610 down).
- Mid-depth subtypes (1,900-2,060) have almost nothing: C1 0, C3 0, C2 4 up, C11 2 up / 623 down.
  C8_BAM_LYVE1 is the exception with 667 up / 78 down at average depth.
- Of the 21,033 peaks up in any subtype, 84% are up in >= 2 subtypes and 63% in >= 4, i.e. the same peaks in all
  high-depth subtypes. Subtype-specific peaks cannot be read from this pass without a depth adjustment.

## Findings (2026-11-16, Homeostatic)
- 22 of 23 comparisons tested (MS_RNA_CNS has 7 MS cells). 15 have no significant peak.
- Significant peaks: AD_Multi_CG_1 AD 6 up / 860 down, PD_RNA_MN PD 143 up / 8 down, PD_Multi_NA_1 PD 46 up / 0 down;
  the rest have <= 7.
- The large comparisons of all Microglia disappear within Homeostatic: PDAD_RNA_NA AD 1,103 -> 0, PD_RNA_Brain PD
  1,007 -> 0, MS_RNA_NCS_1 MS 640 -> 7, COVID_RNA_CNS 82 -> 0. Those differences therefore come from the other
  subtypes or from subtype composition (and PDAD_RNA_NA has only 69 Healthy Homeostatic cells).
- Depth still drives the direction: r = 0.92 between the log2 ratio of median `nCount_ATAC` and the median log2fc.
  AD_Multi_CG_1 has the largest depth difference (2,893 vs 3,204) and 860 down peaks.
- PD_RNA_MN (143 up) has nearly equal depth in both groups (1,445 vs 1,467), so it is the comparison least explained
  by depth. No peak is significant in both PD_RNA_MN and PD_Multi_NA_1.

## Findings (2026-11-16, first pass)
- Tested comparisons: All 23, Microglia 23, BAM 6, T_NK 5 (the others have < 50 cells in one group). 11,000-19,000 of
  the 93,724 peaks pass `min_pct` per comparison.
- BAM and T_NK: no significant peak in any comparison.
- Microglia: most comparisons have 0-60 significant peaks. Large numbers only in PDAD_RNA_NA AD (1,103 down),
  PD_RNA_Brain PD (1,007 up), MS_RNA_NCS_1 MS (634 up), AD_Multi_CG_1 AD (158 down), COVID_RNA_CNS (82 up).
- Direction follows ATAC depth: across the 57 tested comparisons the median log2fc of all tested peaks correlates with
  the log2 ratio of median `nCount_ATAC` (disease / Healthy), r = 0.93. The comparisons with many significant peaks are
  the ones with the largest depth difference, and their peaks are almost all in one direction.
- The same disease does not replicate across datasets: PD has 1,007 up in PD_RNA_Brain and 0-2 up in the other four PD
  datasets; AD has peaks only in PDAD_RNA_NA and AD_Multi_CG_1 (5+ shared down peaks), none in AD_RNA_NC_1.
- Peaks significant in >= 3 comparisons (19 in Microglia) are shared across different diseases (MS, PD, COVID-19,
  Huntington, FTLD), e.g. near HSPA1A, HSPA1B, GDF15, ALOX5.
