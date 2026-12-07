# Astrocyte pseudobulk DE: disease vs Healthy within each dataset

Subtask of `tasks/20261109_astro_eda`. Labels (`level1`, `level2`) come from `../20261130_annot_excl_HD_Alc`.

## Goal
Within each `DATASET`, compare astrocyte gene expression between each disease and the Healthy samples of the same dataset by
pseudobulk. A dataset with several diseases gives one comparison per disease.

## Inputs
- `data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.qs2` (read with `qs2::qs_read`): only the RNA `counts` layer is used.
- `data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.cell_meta_20261201.qs2`: 196,658 cells, 464 samples, 31 columns;
  cell-level columns and labels only (`batch`, QC, `level1` Homeostatic / GFAP-high / Reactive, `level2`, `level3`, `astro_region`). No sample-level columns.
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y` (499 rows): sample variables joined by `batch` (the sheet's ID column is
  `batch`, unique among enrolled rows). All 464 batches match. The 35 enrolled samples without cells here are HD_RNA_NC (27), Alcohol_RNA_HMG_1 (6),
  COVID_RNA_CNS (1), MDD_RNA_NC (1); HD and Alcohol were excluded in `../20261130_annot_excl_HD_Alc`.

## Decisions (Mike, 2026-12-02)
- Populations: one pseudobulk per sample from all astrocytes (`all`), and one per sample x `level1` label.
- Inclusion: a sample x population enters with >= 20 cells; a contrast is tested when both groups have >= 3 such samples.
- Design: `~ disease`; when a dataset has more than one `REGION_L3`, `~ REGION_L3 + disease`, keeping only regions that have samples of both
  groups. No AGE / Gender adjustment.
- Method: edgeR quasi-likelihood. `filterByExpr` (with the design) per contrast, TMM, `glmQLFit(robust = TRUE)`, `glmQLFTest` on the disease
  coefficient; BH FDR within each contrast. DE gene = FDR < 0.05 and |log2FC| >= 0.5. Full tables keep all tested genes.
- Repeated samples of one person (ASD_RNA_CNS: 9 donors with two regions; MS_RNA_CNS_2: MS122 with 3 samples) are treated as independent;
  see Limitations.
- Drug_RNA_NC_1: sample names come in pairs sharing a GSM number (e.g. `GSM7698206_M1_Opioid` / `GSM7698206_M1_control`). Not modelled; plain
  group comparison as in the other datasets.
- Summaries: DE gene counts per contrast, and consistency across datasets of the same disease (genes DE in >= 2 datasets in the same direction,
  Pearson r of log2FC between datasets).

## Steps and how to run
```
./remote.sh bg -T tasks/20261109_astro_eda/20261202_pb_de_disease pseudobulk 'Rscript tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/01_pseudobulk.R'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/02_de.R'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/03_summary_plots.R'
```
- `00_inspect_meta.R`, `diag/samples_by_region.R`: summaries of the metadata (printed only).
- `01_pseudobulk.R` (loads the object): `results/pb_counts.rds` = list(`counts` genes x (sample|population), `groups` with n_cells, lib_size
  and the sample variables).
- `02_de.R`: `results/tables/de_results.{rds,csv.gz}` (one row per contrast x gene), `results/tables/contrasts.csv` (samples per group,
  regions, design, DE counts, or the reason a contrast was not tested).
- `03_summary_plots.R`: `results/plots/01_de_counts.png`, `02_volcano_<population>.png`, `03_lfc_correlation_between_datasets.png`,
  `04_consistent_genes_all.png`; `results/tables/consistent_genes.csv`, `lfc_correlation_between_datasets.csv`.

## Measured RNA counts (Mike, 2026-12-04)
Mike asked to repeat the DE on the measured RNA matrix `data/processed/Atlas_20260721/merged_rna.h5ad` (`measured_h5ad` in config).
Same cells, labels, thresholds, design and method as above; only the counts differ. Outputs in `results/measured/`; the results of the
object's counts layer in `results/tables/`, `results/plots/` are kept for comparison.
- h5ad: 1,970,270 cells x 13,821 genes (same genes and cell names as the object), X = integer raw counts (CSR). 181,280 of the 196,658 astrocytes
  are in it; the missing 15,378 are all Health_ATAC_CNS (snATAC only, Healthy only, not in any contrast). 444 samples.
- `uns/mask_<batch>` (0/1, one per sample) equals the set of genes with >= 1 count in any cell of that sample (checked in 5 samples), so masked
  genes are true zeros; no special handling.
- The object's RNA `counts` layer is not the measured matrix but the MIDAS-reconstructed RNA (integer-valued). Per-sample astrocyte sums in 4 samples
  (`diag/compare_seurat_measured.R`): totals 5-14% higher than measured, 878-3,574 of 13,821 genes identical, r(log1p) 0.86-0.95, 565-1,458 genes
  with 0 measured counts have counts in the object. The DE above (2026-12-02) is therefore on reconstructed counts.
- Run (one bg job, ~4 min):
  ```
  ./remote.sh run 'Rscript tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/04_export_cells.R'
  ./remote.sh bg -T tasks/20261109_astro_eda/20261202_pb_de_disease pseudobulk_measured 'OMP_NUM_THREADS=4 uv run --no-sync python tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/05_pseudobulk_measured.py && Rscript tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/06_measured_rds.R && Rscript tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/02_de.R measured && Rscript tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/03_summary_plots.R measured && Rscript tasks/20261109_astro_eda/20261202_pb_de_disease/scripts/07_compare_sources.R'
  ```
  `04_export_cells.R` -> `results/astro_cells.csv.gz`; `05_pseudobulk_measured.py` -> `results/measured/pb_counts.mtx`, `pb_genes.csv`, `pb_groups.csv`;
  `06_measured_rds.R` -> `results/measured/pb_counts.rds`; `02_de.R measured` / `03_summary_plots.R measured` write to `results/measured/tables|plots`;
  `07_compare_sources.R` -> `results/measured/tables/compare_measured_vs_midas.csv`, `plots/05_lfc_measured_vs_midas_all.png`.
  `diag/top_genes.R [measured]` prints the top genes per contrast.

### Results on measured counts (2026-12-04)
- Same 61 contrasts testable (sample numbers per group unchanged: Health_ATAC_CNS is not in any contrast).
- Measured vs reconstructed, per contrast: Pearson r of log2FC 0.18-0.80; measured log2FC are larger (slope > 1 in `05_lfc_measured_vs_midas_all.png`),
  i.e. MIDAS reconstruction shrinks disease effects. Many more DE genes on measured counts; few DE genes are found only with the reconstructed counts
  except in MS_RNA_CNS.
- DE genes, all astrocytes (up / down; reconstructed in brackets): ALSFTLD_RNA_CNS FTLD 574 / 386 (91 / 29), ALS 181 / 9 (7 / 1); AD_Multi_SA 194 / 141 (1 / 1);
  MDD_RNA_NC 17 / 102 (0 / 0); Drug_RNA_NC_1 94 / 12 (3 / 0); PD_RNA_Brain 65 / 16 (0 / 0); PD_Multi_NA_1 27 / 26 (1 / 0); PD_RNA_MN 0 / 14; MS_RNA_CNS 40 / 68 (102 / 124);
  AD_Multi_CG_1 5 / 2; MS_RNA_CNS_2 3 / 0; ALS_Multi_PNAS_1 FTLD 1 / 0. Still 0 in AD_RNA_NC_1, ASD_RNA_CNS, ALS_Multi_PNAS_1 ALS, MS_RNA_NCS_1, PDAD_RNA_NA, PD_RNA_STM.
  level1: Homeostatic FTLD 566 / 341, ALS 264 / 11, AD_Multi_SA 124 / 96, PD_RNA_Brain 69 / 41, MDD 5 / 97, PD_RNA_MN 0 / 50, AD_Multi_CG_1 43 / 6;
  GFAP-high FTLD 129 / 97, AD_Multi_SA 43 / 73, PD_RNA_Brain 29 / 14; Reactive at most 4.
- Genes (top by p value):
  - FTLD (ALSFTLD_RNA_CNS): up SLC6A9, SLC38A2, AJAP1, CDKL1, FBXO2, ANAPC16, IFRD1, S1PR3, MRAS; down SLCO1C1, AASS, GPCPD1, COL5A2. Also in Homeostatic
    and GFAP-high. log2FC r with ALS_Multi_PNAS_1 FTLD 0.48.
  - ALS (ALSFTLD_RNA_CNS): up genes are neuronal (GABRA1, GRIN2B, GAP43, NEFL, STMN2, HPCA, NSG2, GABRB2, CRYM), as before: probably ambient neuronal RNA.
  - AD_Multi_SA: up AR, SLC5A3, CDKL1, MRPS6, ARHGAP6, ITGB8; down ENOSF1, PAMR1, SHANK2, HES4, RBM3; GFAP-high down LDLR, SREBF2, FOS, LUZP2.
  - Drug: up GBP1, NEAT1, PGF, FBLN5, UPP1, VCL; down ID2, ID4, HES1, SOX2, PDK4, RGS2, TOB1, ADGRV1 (CD1A no longer DE).
  - MDD_RNA_NC: down astrocyte / housekeeping genes (TFRC, GLUL, ATP1B2, GPR37L1, CTSD, BSG, RPL31, HSPB1), up long neuronal-type genes (RYR2, RALYL, NFASC,
    KCNQ5, RIMS2); MDD samples have few astrocytes (median 71), so depth / ambient RNA may contribute.
  - PD_RNA_Brain: up TBX6, SLC38A2, COL8A1, COL24A1, P2RX7, C1QL1; down ADGRV1, EPHA6, SLC4A4, GRM3. PD_RNA_MN Homeostatic: down HES5, NRARP, ISG15, SYT4, GABRG2.
  - MS_RNA_CNS: still the composition pattern (up WIF1, RERG, SLC1A2; down JUN, FOS, HSPA1A, HSPB1, ID3, ANGPTL4). Not reliable.
- A set of genes rises in several diseases: IFRD1, SLC5A3, CDKL1, MRPS6, ANAPC16, SLC38A2 (FTLD, AD_Multi_SA, PD_Multi_NA_1, PD_RNA_Brain). Whether this is a shared
  astrocyte response or a tissue-handling effect (SLC5A3 and SLC38A2 respond to osmotic / amino-acid stress) cannot be decided from these data.
- Across datasets of one disease (`consistent_genes.csv`): all astrocytes, PD: SLC38A2, IFRD1, MRPS6, COL24A1, LINC00862 up and SDS, CD47 down in 2 of 5 datasets;
  AD: C6orf118 up; Homeostatic AD: NPNT, MOB3B, VCAN, MRAS, IRS2 up (2 of 4). log2FC r between datasets as before (FTLD 0.48, PD -0.15-0.59, AD 0.04-0.31, ALS 0.01).
- MS_RNA_NCS_1 has a group of genes with measured log2FC ~ 8 that are not DE; probably genes detected in only some of its samples (gene masks differ between
  samples of a dataset, e.g. AD_RNA_NC_1 7,615-12,801 detected genes). Not checked further.

## Not testable by design
- No Healthy samples in the dataset: MS_RNA_FCN (MS), PTSD_RNA_CNS (PTSD). Health_ATAC_CNS has only Healthy samples.

## Results (2026-12-02, first pass)
- Pseudobulk: 196,658 cells, all in the object; 13,821 genes, integer counts. 1,732 columns (all 464, GFAP-high 461, Homeostatic 456, Reactive 351).
- 22 dataset x disease pairs have Healthy samples in the dataset; x 4 populations = 88 contrasts, 61 tested. Never testable: ALS_Multi_PNAS_1 AD
  (1 sample), COVID_RNA_CNS (1 COVID-19 sample with >= 20 cells in prefrontal cortex), MDD_RNA_NN (2 MDD). Reactive is testable only in
  ALSFTLD_RNA_CNS, Drug_RNA_NC_1, PDAD_RNA_NA, PD_RNA_MN, PD_RNA_STM. Counts: `results/plots/01_de_counts.png`, `results/tables/contrasts.csv`.
- Most contrasts have 0-3 DE genes. Contrasts with more (up / down):
  - ALSFTLD_RNA_CNS FTLD (25 vs 15): all 91 / 29, Homeostatic 169 / 32. Up: metallothioneins (MT1F, MT1G, MT1H), KCNE4, TCAP, TBX6, SLC38A2, FBXO2, CSF1.
    Consistent with the higher Stress (MT) proportion in this dataset's FTLD samples (`../20261112_abundance`); in Homeostatic cells as well.
  - ALSFTLD_RNA_CNS ALS: all 7 / 1, Homeostatic 141 / 1. The up genes are mostly neuronal (KCNH7, VSNL1, SYP, STMN2, NRXN3, GABRB2, SCN2A, SYT1, SCG5):
    probably more ambient neuronal RNA in ALS samples, not an astrocyte program. OMP down (log2FC -3.5).
  - PD_RNA_Brain PD (5 vs 6): GFAP-high 61 / 58 (up MT1F, MT1H, SLC38A2, TBX6, FBXO2, STEAP3: overlaps the FTLD up genes; down SLC1A2, ETNPPL,
    ALDH1A1), Homeostatic 24 / 17; all astrocytes 0.
  - MS_RNA_CNS MS (3 vs 3, white matter, median 59-86 cells per sample; only 1,902 genes pass filterByExpr): all 102 / 124. Up: grey-matter homeostatic
    genes (WIF1, RERG, GRM3, SLC1A2); down: GFAP-high / reactive and stress genes (MT2A, S100B, HSPB1, ANGPTL4, IFITM3, FOS). This is a composition
    difference; level1 contrasts are not testable here. Not reliable.
  - AD_Multi_SA AD: Homeostatic 16 / 17 (up HSPH1, HSP90AA1, BAG3, NEAT1, OSMR), GFAP-high 2 / 11.
  - Drug_RNA_NC_1 Drug: all 3 up (RBM47, AK7, CD1A log2FC 3.0). CD1A was noted before as a dataset-wide feature of Drug_RNA_NC_1 and PD_RNA_MN; here it
    is also higher in Drug than in Healthy within the dataset.
- Consistency across datasets of one disease: only 1 gene is DE in >= 2 datasets in the same direction (Homeostatic, AD; `consistent_genes.csv`),
  so `04_consistent_genes_all.png` is not drawn. Pearson r of log2FC between datasets (all astrocytes): FTLD 0.56 (ALS_Multi_PNAS_1 vs ALSFTLD_RNA_CNS),
  ALS 0.13, AD -0.07 to 0.37, PD -0.25 to 0.56, MS -0.54 to 0.12 (`lfc_correlation_between_datasets.csv`, `03_lfc_correlation_between_datasets.png`).
- `diag/top_genes.R` prints the top DE genes per contrast.

## Limitations
- The xlsx has no individual ID; repeated samples of one person are treated as independent, so p values in ASD_RNA_CNS and MS_RNA_CNS_2 are too small.
- The `all` pseudobulk mixes changes in expression with changes in composition (e.g. more Reactive cells in Drug_RNA_NC_1,
  `../20261112_abundance`); the `level1` results separate the two in part.
- FDR is corrected within each contrast only, not across contrasts.
