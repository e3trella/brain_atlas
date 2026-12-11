# Microglia pseudobulk DE: disease vs Healthy within each dataset

Subtask of `tasks/20261127_atlas_grope`. Method and scripts follow `../20261206_oligo_pb_de` (Oligodendrocyte), which follows
`../20261204_vascular_pb_de` (Vascular).

## Goal
Within each `DATASET`, compare Microglia gene expression between each disease and the Healthy samples of the same dataset by
pseudobulk. A dataset with several diseases gives one comparison per disease.

## Inputs
- `data/metadata/cell_annotations_consensus95.csv.gz`: `supercluster_consensus == "Microglia"`, 127,367 cells in 491 samples. Same
  cell order as the MIDAS h5ad files. `labels_scanvi` is `Unknown` for all of them. Of these cells, 117,821 are in the pure_imm WNN
  object of `tasks/20261113_micro_eda` (including 3,333 C8_BAM_LYVE1 and 82 C5_T_NK_CD8) and 9,546 are not.
- `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad`: MIDAS batch-corrected RNA (`x_bc`), 13,821 genes. Main result.
- `data/processed/Atlas_20260721/merged_rna.h5ad`: measured RNA counts, same 13,821 genes, own cell order (matched by cell name).
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y` (499 rows), joined by `batch`.

## Decisions (Mike, 2026-12-09)
- Population: all `Microglia` cells of a sample, no finer subtypes; one pseudobulk per sample (sum of counts).
- RNA only; no ATAC.
- Counts: MIDAS `x_bc` is the main result; the same cells, samples, contrasts, design and thresholds are repeated with the measured
  counts (`merged_rna.h5ad`) for comparison.
- Huntington (HD_RNA_NC) is not compared (`exclude_diseases`).
- Inclusion, design and DE call as in the Vascular and Oligodendrocyte tasks: a sample enters with >= 20 Microglia cells; a contrast is
  tested when both groups have >= 3 such samples. `~ disease`, or `~ REGION_L3 + disease` when a dataset has > 1 region, keeping only
  regions with both groups. edgeR QL: `filterByExpr` (with the design) per contrast, TMM, `glmQLFit(robust = TRUE)`, `glmQLFTest` on the
  disease coefficient, BH within each contrast. DE = FDR < 0.05 and |log2FC| >= 0.5. No AGE / Gender adjustment; repeated samples of
  one person are treated as independent. MS lesion and NAWM samples are pooled as one MS group.
- Alcohol_RNA_HMG_1 stays in the contrast list; it is not testable (1 sample with >= 20 cells).
- The 19 genes with Poisson-like counts in the pure_imm Seurat counts (`tasks/20261113_micro_eda`, 2026-11-16) are not excluded.

## Steps and how to run
```
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261209_micro_pb_de/scripts/00_inspect_meta.R'
./remote.sh bg -T tasks/20261127_atlas_grope/20261209_micro_pb_de pseudobulk 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261209_micro_pb_de/scripts/01_pseudobulk.R'
./remote.sh bg -T tasks/20261127_atlas_grope/20261209_micro_pb_de de 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261209_micro_pb_de/scripts/02_de.R'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261209_micro_pb_de/scripts/03_summary_plots.R'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261209_micro_pb_de/scripts/04_compare_measured.R'
```
- `00_inspect_meta.R`: cells / samples per DATASET x DISEASE, regions (printed only).
- `01_pseudobulk.R`: `results/pb_counts.rds` = list(`rna` x_bc genes x samples, `rna_measured` genes x samples, `groups` with n_cells,
  measured n_cells, median genes / counts per cell, library sizes and the sample variables).
- `02_de.R`: `results/tables/de_results_{rna,rna_measured}.{rds,csv.gz}` (one row per contrast x gene), `results/tables/contrasts.csv`
  (per count type: samples per group, regions, design, DE counts, or why not tested).
- `03_summary_plots.R`: `results/plots/01_de_counts.png`, `02_volcano_{rna,rna_measured}.png`, `03_lfc_correlation_between_datasets.png`,
  `04_consistent_genes_{rna,rna_measured}.png` (only when a gene is DE in >= 2 datasets of one disease);
  `results/tables/consistent_genes.csv`, `lfc_correlation_between_datasets.csv`.
- `04_compare_measured.R`: `results/tables/compare_measured_vs_xbc.csv`, `results/plots/05_lfc_xbc_vs_measured.png`,
  `06_pvalue_hist_xbc_vs_measured.png`.
- `diag/top_genes.R [rna|rna_measured] [n]`: top DE genes per contrast (printed only).
- `diag/shared_genes.R`: genes DE in the same direction in >= 3 contrasts of any disease, and log2FC r between contrasts with >= 20
  DE genes (printed only).
- Run times: `01_pseudobulk.R` 9.5 min (x_bc 6 min, measured 3.5 min); the other scripts < 2 min each. Logs in `logs/`.

## Results (2026-12-10, first pass)
- Pseudobulk: 127,367 cells, 491 samples. x_bc: integer, median 1,615 genes and 2,614 counts per cell. Measured: 114,322 cells in 471
  samples, integer, median 1,420 genes and 2,501 counts per cell; the 13,045 missing cells are all Health_ATAC_CNS (20 samples, snATAC
  only, in no contrast). All 330 samples of the tested contrasts have the same cells with both count types.
- 24 dataset x disease pairs have Healthy samples in the dataset; HD_RNA_NC Huntington is excluded, 16 of the other 23 are tested. Not
  tested (< 3 samples with >= 20 cells in a group, after keeping regions with both groups): ALS_Multi_PNAS_1 AD (1 v 6),
  Alcohol_RNA_HMG_1 (1 v 4), COVID_RNA_CNS (1 v 7: 5 of the 6 COVID samples are choroid plexus, all Healthy are prefrontal cortex),
  MDD_RNA_NN (0 v 0), MS_RNA_CNS (2 v 1), MS_RNA_CNS_2 (6 v 2), MS_RNA_NCS_1 (5 v 2). No Healthy in the dataset: MS_RNA_FCN,
  PTSD_RNA_CNS. No MS contrast is tested.
- `filterByExpr` keeps 1,930 genes in MDD_RNA_NC and 3,186 in ASD_RNA_CNS (median 18-38 Microglia per sample); other contrasts
  4,685-10,547 (x_bc).
- DE genes, x_bc up / down (measured in brackets): Drug_RNA_NC_1 214 / 4 (163 / 16); PD_Multi_NA_1 58 / 13 (100 / 54); ALSFTLD FTLD
  4 / 21 (163 / 149); AD_Multi_CG_1 3 / 0 (14 / 7); AD_Multi_SA 0 / 1 (119 / 226); PD_RNA_Brain 1 / 0 (0 / 0); ALSFTLD ALS 0 / 0
  (167 / 37); PDAD_RNA_NA AD 0 / 0 (0 / 4); PD_RNA_MN 0 / 0 (1 / 2). 0 / 0 with both: AD_RNA_NC_1, ALS_Multi_PNAS_1 ALS and FTLD, ASD,
  MDD_RNA_NC, PDAD_RNA_NA PD, PD_RNA_STM.
- Genes (top by p value):
  - Drug: up hypoxia / inflammatory genes (x_bc THBS1, FOSL2, VEGFA, HBEGF, HIF1A-AS1, THBD, IL2RA, GBP2, IFITM2; measured adds LDHA,
    ACSL1, MT2A, HAMP); measured down CD36, PDK4, HS3ST2.
  - PD_Multi_NA_1: x_bc up lipid / DAM-like genes (GPNMB, APOE, APOC1, TREM2, CD81, NUPR1, MT3, GPX4) and ribosomal genes; down CH25H.
    Measured top up genes are chaperones (CHORDC1, DNAJA1, HSP90AB1, CCT7, CACYBP), CDKL1, SLC5A3, MRPS6, as in the Oligodendrocyte
    task. GPNMB is also the only DE gene in PD_RNA_Brain (x_bc, log2FC 1.8).
  - ALSFTLD FTLD: down IL1B, TMEM163, IL1RAP, IL15RA, CEBPB; up SERPINE1, NHSL1 (x_bc); measured adds CHI3L1, ARG2, PTPRG up. IL1B,
    TMEM163 and NHSL1 were also DE in C3_Inflam_TMEM163 cells (`tasks/20261113_micro_eda/20261209_c3_disease_de`).
  - AD_Multi_SA (measured): down immediate early / stress genes (NR4A1, PPP1R15A, GADD45B, CCL3, IL1A, CDKN1A, VEGFA, CH25H); up
    glucocorticoid-response genes (ZBTB16, TSC22D3, FKBP5, TXNIP). x_bc: only TPI1 down.
  - ALSFTLD ALS (measured only): up genes are neuronal (STMN2, SCG3, UCHL1, SCN2A, STXBP1, MAP1B, CALM1), as in the astrocyte and
    Oligodendrocyte tasks: probably more ambient neuronal RNA in ALS samples. x_bc: 0 DE (fraction p < 0.05 0.063 vs 0.139).
  - AD_Multi_CG_1: x_bc MIR3667HG, ZNF804A, PLXNC1 up; measured PTPRG, ESR1, PLAC8 up, IL3RA, MEIS1, TSPAN7 down.
- Within one disease, across datasets: x_bc GPNMB up in PD_Multi_NA_1 and PD_RNA_Brain; measured SAP30 up and HTRA1 down in
  AD_Multi_CG_1 and AD_Multi_SA, RELB down in AD_Multi_SA and PDAD_RNA_NA AD. log2FC r (x_bc): AD -0.20 to 0.55, PD -0.60 to 0.32,
  ALS -0.34, FTLD -0.06.
- Across diseases: no gene is DE in >= 3 contrasts with x_bc; 12 with measured counts (SAP30 in 4), mostly in FTLD, PD_Multi_NA_1 and
  AD_Multi_SA. log2FC r between contrasts with >= 20 DE genes: FTLD vs PD_Multi_NA_1 0.32 (x_bc) / 0.56 (measured); Drug is unrelated
  or negative to the others.

## Results (2026-12-10): x_bc vs measured counts
- As in the Vascular and Oligodendrocyte tasks: x_bc gives smaller log2FC (sd ratio x_bc / measured 0.52-0.82) and lower between-sample
  variation (common BCV 0.16-0.30 vs 0.27-0.53). Pearson r of log2FC 0.29-0.79 (Drug 0.79, ALS_Multi_PNAS_1 FTLD 0.72, PD_RNA_MN 0.71).
  Every gene DE with both count types has the same direction (Drug 113, PD_Multi_NA_1 20, FTLD 17, AD_Multi_SA 1).
- Measured counts give more DE genes in every contrast with DE genes except Drug (x_bc 218 vs 179) and PD_RNA_Brain (1 vs 0).
- p values pile up away from 0 (conservative test) in ALS_Multi_PNAS_1 ALS and PDAD_RNA_NA PD with both count types, and in ASD,
  PD_RNA_Brain and PD_RNA_STM with x_bc (`06_pvalue_hist_xbc_vs_measured.png`).

## Limitations
- MIDAS treats each sample as a batch; x_bc shrinks log2FC relative to measured counts. Measured counts are not batch-corrected, but each
  contrast is within one dataset.
- Each contrast compares donors of one dataset; disease cannot be separated from other donor or tissue differences between the groups
  (e.g. agonal state, post-mortem interval, tissue handling, ambient RNA). No AGE / Gender adjustment. AD_Multi_SA: the C3 task found
  that the kept AD samples there are all female and the Healthy all male, and each donor contributes 3 regions as separate samples;
  not re-checked for all Microglia.
- All Microglia of a sample are pooled, including BAM and a few T/NK-like cells; changes in state composition (e.g. more GPNMB+ lipid
  microglia) and changes in expression are mixed.
- Repeated samples of one person are treated as independent; Drug_RNA_NC_1 sample pairs are not modelled. FDR is corrected within each
  contrast only.
