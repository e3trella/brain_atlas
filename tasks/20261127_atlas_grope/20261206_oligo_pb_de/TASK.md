# Oligodendrocyte pseudobulk DE: disease vs Healthy within each dataset

Subtask of `tasks/20261127_atlas_grope`. Method follows `../20261204_vascular_pb_de` (Vascular), which follows
`tasks/20261109_astro_eda/20261202_pb_de_disease` (astrocytes).

## Goal
Within each `DATASET`, compare Oligodendrocyte gene expression between each disease and the Healthy samples of the same dataset by
pseudobulk. A dataset with several diseases gives one comparison per disease.

## Inputs
- `data/metadata/cell_annotations_consensus95.csv.gz`: `supercluster_consensus == "Oligodendrocyte"`, 756,037 cells in 495 samples. Same
  cell order as the MIDAS h5ad files. `labels_scanvi` is `Unknown` for all of them (no finer label).
- `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad`: MIDAS batch-corrected RNA (`x_bc`), 13,821 genes. Main result.
- `data/processed/Atlas_20260721/merged_rna.h5ad`: measured RNA counts, same 13,821 genes, own cell order (matched by cell name).
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y` (499 rows), joined by `batch`; all annotation batches match.
- Both h5ad files store X as uncompressed CSR, and the cells of each sample are contiguous (`scripts/diag/h5_layout.py`).

## Decisions (Mike, 2026-12-06)
- RNA only; no ATAC.
- Counts: MIDAS `x_bc` is the main result; the same cells, samples, contrasts, design and thresholds are repeated with the measured counts
  (`merged_rna.h5ad`) for comparison, because the Vascular and astrocyte tasks found that `x_bc` shrinks log2FC.
- Population: `Oligodendrocyte` only, one pseudobulk per sample (sum of counts). COP (61,633 cells) and OPC (124,401) are not included.
- Inclusion, design and DE call as in the Vascular task: a sample enters with >= 20 Oligodendrocyte cells; a contrast is tested when both
  groups have >= 3 such samples. `~ disease`, or `~ REGION_L3 + disease` when a dataset has > 1 region, keeping only regions with both
  groups. edgeR QL: `filterByExpr` (with the design) per contrast, TMM, `glmQLFit(robust = TRUE)`, `glmQLFTest` on the disease
  coefficient, BH within each contrast. DE = FDR < 0.05 and |log2FC| >= 0.5. No AGE / Gender adjustment; repeated samples of one person
  are treated as independent.
- Huntington (HD_RNA_NC) is tested; Alcohol_RNA_HMG_1 stays in the contrast list and is not testable (2 v 4).
- MS: lesion and NAWM samples are pooled as one MS group, as in the Vascular and astrocyte tasks.

## Steps and how to run
```
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261206_oligo_pb_de/scripts/00_inspect_meta.R'
./remote.sh bg -T tasks/20261127_atlas_grope/20261206_oligo_pb_de pseudobulk 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261206_oligo_pb_de/scripts/01_pseudobulk.R'
./remote.sh bg -T tasks/20261127_atlas_grope/20261206_oligo_pb_de de 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261206_oligo_pb_de/scripts/02_de.R'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261206_oligo_pb_de/scripts/03_summary_plots.R'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261206_oligo_pb_de/scripts/04_compare_measured.R'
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
- `diag/h5_layout.py`: HDF5 layout of the two RNA h5ad files (printed only).
- `diag/top_genes.R [rna|rna_measured] [n]`: top DE genes per contrast (printed only).
- `diag/shared_genes.R`: genes DE in the same direction in >= 3 contrasts of any disease, and log2FC r between contrasts with >= 20
  DE genes (printed only).
- Run times: `01_pseudobulk.R` 13 min (x_bc 7 min, measured 6 min); `02_de.R` 30 s; `04_compare_measured.R` ~1 min.

## Results (2026-12-07, first pass)
- Pseudobulk: 756,037 cells, 495 samples. x_bc: integer, median 1,994 genes and 3,922 counts per cell. Measured: 692,073 cells in
  475 samples, integer, median 1,698 genes and 3,599 counts per cell; the 63,964 missing cells are all Health_ATAC_CNS (snATAC only,
  Healthy only, in no contrast). All 415 samples of the tested contrasts have the same cells with both count types.
- 24 dataset x disease pairs have Healthy samples in the dataset; 20 are tested. Not tested (< 3 samples with >= 20 cells in a group):
  ALS_Multi_PNAS_1 AD (1 v 6), Alcohol_RNA_HMG_1 (2 v 4), COVID_RNA_CNS (1 v 7), MDD_RNA_NN (1 v 3). No Healthy in the dataset:
  MS_RNA_FCN, PTSD_RNA_CNS.
- `filterByExpr` keeps only 5,744 genes in ASD_RNA_CNS and 3,625 in MDD_RNA_NC (x_bc): these datasets have few Oligodendrocytes per
  sample (median over all samples 74 in ASD, 84 in MDD, 106 in MDD Healthy), so the pseudobulk libraries are small. Other contrasts
  9,000-12,700 genes.
- DE genes, x_bc up / down (measured in brackets): PD_Multi_NA_1 PD 647 / 271 (927 / 541); ALSFTLD_RNA_CNS FTLD 395 / 180
  (1,096 / 719); HD_RNA_NC Huntington 245 / 160 (540 / 437); AD_Multi_SA AD 109 / 307 (602 / 889); Drug_RNA_NC_1 69 / 0 (102 / 0);
  AD_Multi_CG_1 AD 19 / 21 (35 / 16); MS_RNA_CNS_2 MS 31 / 2 (96 / 10); ALSFTLD_RNA_CNS ALS 0 / 0 (382 / 56); PD_RNA_Brain 0 / 0
  (14 / 8); MDD_RNA_NC 0 / 0 (4 / 1); MS_RNA_CNS 0 / 0 (1 / 1); ASD 0 / 0 (1 / 0). 0 / 0 with both: AD_RNA_NC_1, ALS_Multi_PNAS_1 ALS
  and FTLD, MS_RNA_NCS_1, PDAD_RNA_NA AD and PD, PD_RNA_MN, PD_RNA_STM. In FTLD and PD_Multi_NA_1 most genes with FDR < 0.05 fail the
  log2FC cut with x_bc (5,346 and 4,695 at FDR < 0.05).
- Genes (top by p value, x_bc unless noted):
  - PD_Multi_NA_1: up chaperones / heat shock (HSPH1, HSP90AA1, HSP90AB1, HSPB1, DNAJA1, STIP1, AHSA1, CACYBP, CCT3, CCT5, PTGES3,
    CHORDC1), SLC38A2, AZGP1, CAV1, NFKBIA, PHGDH; measured adds MRPS6, SLC5A3, BAG3, HSPA1L.
  - ALSFTLD FTLD: up AZGP1, HMGA1, KCNIP3, TRIM47, NFKBIA, CAV1, DDIT4, ASNS, SLC3A2, SLC38A2, NUPR1, NPTX2 (amino-acid starvation /
    integrated stress response genes among them); down mostly lncRNAs, MOBP, RIMS1.
  - HD: up SLC27A6, NPFFR1, CHDH, TNFRSF19, CLDN15, FAP, ABCA6, VSIR, PCDH20, CD1A (log2FC 2.4); down OPALIN, KCNK10, BCHE, ITM2A.
    Measured adds metallothioneins up (MT1H, MT1G) and L1CAM, CMTM5, GPR88 down; GPR88 is a striatal neuron gene, so loss of ambient
    neuronal RNA in HD striatum may contribute.
  - AD_Multi_SA: up AZGP1, CHORDC1, FKBP5, PDK4, NPTX2, SLC5A3, CDKL1, ANAPC16; down PPP2R2B, SVEP1, PLCL2, SOX6, KCNK10, NOS1.
  - Drug: up immediate early / stress genes (FOS, EGR1, GADD45B, KLF6, SOCS3, HSPA6, BAG3), HGF, IL6R, MIR568 (log2FC 5.1); no down.
  - MS_RNA_CNS_2: up myelin genes (PLP1, CNP, ERMN, APOD) with ferritin (FTL, FTH1) and ribosomal genes; measured adds ribosomal /
    OXPHOS genes up and neuronal genes down (RORB, NRXN3, CDH2): probably a difference in ambient RNA or sample quality between groups.
  - ALSFTLD ALS (measured only): up genes are neuronal (NEFL, MYT1L, CPE, YWHAH, GPM6A, HPCAL4, MEF2C), as in the astrocyte task:
    probably more ambient neuronal RNA in ALS samples. x_bc removes this (0 DE, fraction p < 0.05 0.09 vs 0.20 measured).
- Within one disease, across datasets: few shared DE genes (`consistent_genes.csv`). x_bc: AD 2 (MMD2, LINC02649 down in AD_Multi_CG_1
  and AD_Multi_SA). Measured: AD 13 (AD_Multi_CG_1 and AD_Multi_SA, e.g. LPL, LRP4, NCAM2 up), PD 12 (PD_Multi_NA_1 and PD_RNA_Brain,
  e.g. MRPS6, FBXO2, MRAS, BMPER up, SOX6 down). log2FC r (x_bc): AD -0.17 to 0.40, PD -0.06 to 0.55, FTLD 0.04, ALS -0.08, MS 0.08-0.35.
- Across diseases (`diag/shared_genes.R`): the contrasts with many DE genes share one direction of change. x_bc log2FC r: FTLD vs
  PD_Multi_NA_1 0.84, FTLD vs HD 0.60, HD vs PD_Multi_NA_1 0.60, AD_Multi_SA / AD_Multi_CG_1 vs these 0.35-0.48; Drug and MS_RNA_CNS_2
  lower (-0.14 to 0.46). Measured: 0.53-0.76 among FTLD, HD, PD_Multi_NA_1, PD_RNA_Brain. 214 genes (x_bc) and 602 (measured) are DE in
  the same direction in >= 3 contrasts, mostly in FTLD, HD, PD_Multi_NA_1 and AD_Multi_SA. Up in >= 4 contrasts: AZGP1, SLC38A2, SLC5A3,
  CDKL1, MRPS6, NPTX2, KCNIP3, CHDH, TPD52L1, FKBP5, PDK4, KLF15, STIP1, BAG3, NUPR1, SELENOP, VSIR; measured also ANAPC16, DNAJA1,
  HSPA1L, NFKBIA, MID1IP1, CLU. Down in >= 4 (measured): mature oligodendrocyte / myelin genes OPALIN, MOG, CERCAM, GLDN, COL9A2,
  COL9A3, with SOX6, CIRBP. SLC38A2, SLC5A3, CDKL1, MRPS6, ANAPC16 also rose in astrocytes of FTLD, AD_Multi_SA, PD_Multi_NA_1 and
  PD_RNA_Brain with measured counts (`tasks/20261109_astro_eda/20261202_pb_de_disease`). The shared pattern is stronger between these datasets of different
  diseases than between datasets of the same disease, so it may be a common response of the tissue (or of donor / tissue handling
  differences between disease and control donors) rather than a disease-specific Oligodendrocyte program; the data cannot separate
  the two.

## Results (2026-12-07): x_bc vs measured counts
- Same pattern as in the Vascular and astrocyte tasks: x_bc gives smaller log2FC (sd ratio x_bc / measured 0.41-0.73) and lower
  between-sample variation (common BCV 0.09-0.35 vs 0.25-0.61). Pearson r of log2FC 0.23-0.88 (PD_Multi_NA_1 0.88, FTLD 0.85,
  Drug 0.76, HD 0.74, AD_Multi_SA 0.73). Every gene DE with both count types has the same direction.
- Measured counts give more DE genes in every contrast with DE genes (`compare_measured_vs_xbc.csv`). Fraction p < 0.05 is higher with
  x_bc in FTLD (0.53 vs 0.46), PD_Multi_NA_1 (0.50 vs 0.41), PD_RNA_Brain (0.20 vs 0.16), Drug (0.18 vs 0.16), AD_Multi_CG_1 (0.15 vs
  0.14) and AD_RNA_NC_1 (0.074 vs 0.071); higher with measured counts in the other 14.
- ALS_Multi_PNAS_1 ALS, PD_RNA_STM and PDAD_RNA_NA PD: p values pile up near 1 with both count types (fraction p < 0.05 0.002-0.039),
  so the test is conservative there (`06_pvalue_hist_xbc_vs_measured.png`).

## Limitations
- MIDAS treats each sample as a batch; x_bc shrinks log2FC relative to measured counts. Measured counts are not batch-corrected, but each
  contrast is within one dataset.
- Each contrast compares donors of one dataset; disease cannot be separated from other donor or tissue differences between the groups
  (e.g. agonal state, post-mortem interval, ambient RNA from neurons lost in disease). No AGE / Gender adjustment.
- All Oligodendrocytes of a sample are pooled; shifts between Oligodendrocyte states and changes in expression are mixed.
- MS: lesion and NAWM samples pooled; in MS_RNA_CNS 3 of 4 MS samples come from one person (MS122, by sample name). The sample sheet
  has no individual ID; repeated samples of one person (MS122; ASD_RNA_CNS per the astrocyte task) are treated as independent.
  Drug_RNA_NC_1 sample pairs are not modelled. FDR is corrected within each contrast only.
