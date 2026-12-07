# Vascular pseudobulk DE / DA: disease vs Healthy within each dataset

Subtask of `tasks/20261127_atlas_grope`. Method follows `tasks/20261109_astro_eda/20261202_pb_de_disease` (astrocytes).

## Goal
Within each `DATASET`, compare Vascular gene expression (RNA) and chromatin accessibility (ATAC) between each disease and the Healthy
samples of the same dataset by pseudobulk. A dataset with several diseases gives one comparison per disease.

## Inputs
- `data/metadata/cell_annotations_consensus95.csv.gz`: `supercluster_consensus == "Vascular"`, 29,987 cells in 483 samples. Same cell
  order as the MIDAS h5ad files. `labels_scanvi` is `Unknown` for all Vascular cells, so there is no finer label (endothelial, pericyte,
  SMC). 148,989 cell names (MDD) contain `"`; `fread` keeps them CSV-escaped as `""`, so `01_pseudobulk.R` un-escapes them before
  checking the order against the h5ad.
- `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad`: MIDAS batch-corrected RNA (`x_bc`), integer, 13,821 genes.
- `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad`: MIDAS batch-corrected ATAC, binary, 93,724 peaks.
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y` (499 rows), joined by `batch`; all annotation batches match.
- `tasks/20261116_micro_da/results/peak_annot.csv`: closest gene of each peak.
- Checked but not used: `data/processed/Atlas_20260721/merged_rna.h5ad` (measured RNA counts, same 13,821 genes) contains 29,638 of the
  29,987 Vascular cells; the 349 missing are all from Health_ATAC_CNS (snATAC only).

## Decisions (Mike, 2026-12-04)
- Data: MIDAS `x_bc` for both RNA and ATAC (not the measured counts).
- ATAC is analysed as well. All testable contrasts come from snRNA-only datasets, so their ATAC is predicted by MIDAS from RNA, not
  measured. The multiome datasets (AD_Multi_CG_1, AD_Multi_SA, ALS_Multi_PNAS_1, PD_Multi_NA_1) are not testable at 20 cells.
- Population: all Vascular cells of a sample, one pseudobulk per sample. RNA = sum of `x_bc` counts; ATAC = number of Vascular cells of
  the sample in which the peak is open.
- Inclusion, design and DE call as in the astrocyte task: a sample enters with >= 20 Vascular cells; a contrast is tested when both
  groups have >= 3 such samples. `~ disease`, or `~ REGION_L3 + disease` when a dataset has > 1 region, keeping only regions with both
  groups. edgeR QL: `filterByExpr` (with the design) per contrast, TMM, `glmQLFit(robust = TRUE)`, `glmQLFTest` on the disease
  coefficient, BH within each contrast. DE = FDR < 0.05 and |log2FC| >= 0.5. Same for peaks. No AGE / Gender adjustment; repeated
  samples of one person are treated as independent.
- HD and Alcohol are kept in the contrast list but are not testable under these thresholds.
- 2026-12-05 (Mike): RNA DE repeated on the measured counts (`merged_rna.h5ad`) of the same cells, with the same samples, contrasts,
  design and thresholds (modality `rna_measured`), to see how much `x_bc` changes the result.

## Steps and how to run
```
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261204_vascular_pb_de/scripts/00_inspect_meta.R'
./remote.sh bg -T tasks/20261127_atlas_grope/20261204_vascular_pb_de pseudobulk 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261204_vascular_pb_de/scripts/01_pseudobulk.R'
./remote.sh bg -T tasks/20261127_atlas_grope/20261204_vascular_pb_de pseudobulk_measured 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261204_vascular_pb_de/scripts/01b_pseudobulk_measured.R'
./remote.sh bg -T tasks/20261127_atlas_grope/20261204_vascular_pb_de de 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261204_vascular_pb_de/scripts/02_de.R'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261204_vascular_pb_de/scripts/03_summary_plots.R'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261204_vascular_pb_de/scripts/04_compare_measured.R'
```
- `01b_pseudobulk_measured.R` (~2 min): `results/pb_counts_measured.rds` = list(`counts` genes x samples, `groups`), measured counts
  of the same Vascular cells, matched by cell name (29,638 cells, 463 samples).
- `02_de.R` runs three modalities: `rna` (x_bc), `atac` (x_bc), `rna_measured`; `de_results_rna_measured.{rds,csv.gz}`.
- `04_compare_measured.R`: `results/tables/compare_measured_vs_xbc.csv`, `results/plots/05_lfc_xbc_vs_measured.png`,
  `06_pvalue_hist_xbc_vs_measured.png`.
- `00_inspect_meta.R`: cells / samples per DATASET x DISEASE, regions (printed only).
- `01_pseudobulk.R` (~10 min; reads the h5ad rows with `rhdf5`): `results/pb_counts.rds` = list(`rna` genes x samples, `atac` peaks x
  samples, `groups` with n_cells, library sizes and the sample variables).
- `02_de.R`: `results/tables/de_results_{rna,atac}.{rds,csv.gz}` (one row per contrast x gene / peak; peaks with closest gene),
  `results/tables/contrasts.csv` (per modality: samples per group, regions, design, DE counts, or why not tested).
- `03_summary_plots.R`: `results/plots/01_de_counts.png`, `02_volcano_{rna,atac}.png`, `03_lfc_correlation_between_datasets.png`;
  `results/tables/consistent_features.csv`, `lfc_correlation_between_datasets.csv`. `04_consistent_genes_rna.png` is drawn only when
  a gene is DE in >= 2 datasets of one disease.
- `diag/de_diag.R`: p value distribution, common BCV and top features per contrast (printed only).
- `diag/verify.R`: independent checks of the DE counts, cell matching and pseudobulk sums (printed only; `logs/verify.log`).
- `diag_measured_rna.py`: structure of `merged_rna.h5ad` (printed only).

## Results (2026-12-04, first pass)
- Pseudobulk: 29,987 cells, 483 samples. `x_bc` RNA is integer (1-5,417), median 1,790 genes per cell; ATAC is binary, median 1,634
  open peaks per cell.
- 24 dataset x disease pairs have Healthy samples in the dataset; 12 are tested. Not tested (< 3 samples with >= 20 cells in a group):
  AD_Multi_CG_1 AD (2 v 5), AD_Multi_SA AD (3 v 2 after region filter), ALS_Multi_PNAS_1 AD / ALS / FTLD (Healthy 2),
  Alcohol_RNA_HMG_1 (1 v 4), COVID_RNA_CNS, HD_RNA_NC, MDD_RNA_NN, PD_Multi_NA_1 (0 samples), MS_RNA_CNS (4 v 2), MS_RNA_NCS_1 (5 v 1).
  No Healthy in the dataset: MS_RNA_FCN, PTSD_RNA_CNS.
- RNA: only Drug_RNA_NC_1 (21 v 24) has DE genes, 308 up / 96 down (1,448 at FDR < 0.05 without the log2FC cut). Up genes are an
  activated / inflammatory endothelial program: ICAM1, TNFAIP3, CEBPD, MAFF, PLAUR, CDKN1A, STAT3, OSMR, CD93, SBNO2, XBP1, ANXA2.
  The other 11 contrasts have 0 DE genes; their p values are close to uniform (fraction with p < 0.05: 0.009-0.12), so there is no
  signal below the thresholds either. Common BCV 0.13-0.28.
- ATAC: 1 peak in ASD_RNA_CNS (DTWD2) and 4 in Drug_RNA_NC_1; 0 elsewhere. `filterByExpr` keeps few peaks in contrasts with few cells
  (MS_RNA_CNS_2 25, ALSFTLD FTLD 244, PD_RNA_STM 740), because a peak is open in only a small fraction of the cells.
- Consistency: no gene or peak is DE in >= 2 datasets of one disease. Pearson r of RNA log2FC between datasets: AD -0.25, PD -0.31 to
  0.25; ATAC -0.09 to 0.24.

## Results (2026-12-05): x_bc vs measured counts (RNA)
- Measured counts of the 29,638 Vascular cells: integer, median 2,477 counts and 1,445 genes per cell (x_bc: 1,790 genes per cell).
  All samples of the tested contrasts are present.
- DE genes (all DE genes of each count type), x_bc vs measured: Drug_RNA_NC_1 404 (308 up / 96 down) vs 537 (409 / 128), 209 shared,
  all in the same direction; ALSFTLD FTLD 0 vs 12 (9 / 3); MDD_RNA_NC 0 vs 6 (0 / 6); ASD_RNA_CNS 0 vs 3 (1 / 2); MS_RNA_CNS_2 0 vs 1
  (1 / 0); PDAD_RNA_NA AD 0 vs 1 (0 / 1); the other 6 contrasts 0 vs 0. `filterByExpr` runs separately per count type: in Drug 32 of
  the x_bc DE genes are not tested with measured counts and 12 of the measured DE genes are not tested with x_bc; in FTLD 2 measured DE
  genes (MRPS6, RANBP3L) are not tested with x_bc. Counts restricted to genes tested with both are the `de_x` / `de_m` columns of
  `compare_measured_vs_xbc.csv` (Drug 372 vs 525, FTLD 0 vs 10).
- x_bc log2FC are smaller and the between-sample variation is lower: log2FC sd x_bc / measured = 0.52-0.80; common BCV 0.13-0.27 (x_bc)
  vs 0.27-0.45 (measured); Pearson r of log2FC 0.25-0.80 (Drug 0.80, MDD 0.69, others 0.25-0.59). For genes DE with measured counts,
  the x_bc log2FC is a median 0.26-0.62 of the measured one per contrast (Drug 0.60); this ratio is biased low, because genes selected
  as DE in measured counts tend to have overestimated measured log2FC. The regression slope of x_bc on measured log2FC (0.15-0.64) is
  not a shrinkage factor: noise in the measured log2FC lowers it (the reverse regression gives 1.0-2.5).
- p values: measured counts give more genes with small p in ALSFTLD FTLD, PD_RNA_Brain, PD_RNA_MN, PDAD AD and AD_RNA_NC_1
  (`06_pvalue_hist_xbc_vs_measured.png`); x_bc has more only in Drug (0.35 vs 0.28 with p < 0.05); PD_RNA_STM is equal (0.049 vs
  0.047). Fraction p < 0.05, x_bc vs measured: 0.008-0.35 vs 0.02-0.28. Outside Drug the signal is weak with both count types.
- Checks (`diag/verify.R`, 2026-12-06): DE counts recounted from the DE tables match `contrasts.csv`; no duplicated cell names in the
  annotation or `merged_rna.h5ad`; all samples of the tested contrasts have the same cells with both count types; the pseudobulk of two
  samples (Drug, MDD) re-read row by row is identical for x_bc RNA, x_bc ATAC and measured RNA. Same-sample log CPM r between x_bc and
  measured is median 0.88 (minimum 0.49; higher with more cells, Spearman 0.74 with log n_cells); deep measured samples correlate best with most x_bc
  samples. Within a dataset, after centring each gene, the same-sample r is 0.15-0.40 and the r with other samples about 0; 164 of 241
  samples match themselves best. So x_bc keeps only part of each sample's own deviation from the dataset mean.
- Genes DE with measured counts only:
  - ALSFTLD FTLD: heat shock genes up (HSPA1A, HSPB1, HSPH1; x_bc log2FC 0.7-1.0 vs 2.3-2.8 measured), LTBP1, RCAN2 up; CA2, LAMC3 down.
  - MDD_RNA_NC: immediate early genes down (NR4A1, KLF4, HES1, JUND).
  - PDAD_RNA_NA AD: VCAM1 down (log2FC -5.1 measured, -1.3 x_bc). MS_RNA_CNS_2: TAGLN up (smooth muscle). ASD: AKAP12 down.
- Drug_RNA_NC_1 with measured counts adds hypoxia / glycolysis genes to the top up genes (HIF1A, HIF1A-AS1, LDHA, PGK1, ADM, EDN1,
  MT1X), next to the inflammatory genes found with x_bc.
- PDAD_RNA_NA PD (3 v 4): p values pile up near 1 with both count types, so the test is conservative there.

## Limitations
- MIDAS treats each sample as a batch. Compared with measured counts, `x_bc` gives smaller log2FC and lower between-sample variation,
  and loses all of the few DE genes outside Drug_RNA_NC_1; the exact shrinkage factor is not determined. Measured counts are not batch-corrected, but each contrast is within one
  dataset.
- ATAC of the tested contrasts is predicted from RNA by MIDAS; DA peaks are not independent evidence of accessibility changes.
- All Vascular subtypes are pooled; changes in composition (e.g. endothelial vs pericyte proportions) and in expression are mixed.
- Drug_RNA_NC_1: paired sample names (one GSM per pair) are not modelled; repeated samples of one person (ASD_RNA_CNS, MS_RNA_CNS_2)
  are treated as independent. FDR is corrected within each contrast only.

## Environment note
- 2026-12-04: `uv run --no-sync` fails because `pyproject.toml` lists the workspace member `external_tools/pyscenic`, which has no
  `pyproject.toml`. `diag_measured_rna.py` was run with `uv run --no-project` (same `.venv`); the main scripts are in R.
  2026-12-05: Mike fixed `pyproject.toml`; `uv run --no-sync` works again.
