# Homeostatic microglia: differential expression between Pallium and Mesencephalon

## Goal
Genes differentially expressed between `REGION_L1` Pallium and Mesencephalon in Homeostatic microglia
(`mg_level2 == "Homeostatic"`), after excluding white matter and Huntington.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): RNA counts of the
  object. These are MIDAS batch-corrected counts, not raw counts (see Decisions).
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (read-only):
  cell metadata, used instead of `obj@meta.data`. Column `PATH` gives the raw per-sample Seurat object (`rna.rds`).

## Method
- Cells: `mg_level2 == Homeostatic`, `DISEASE == Healthy`, `WG_TYPE != White Matter`, `DATA_MODALITY != snATAC`,
  `REGION_L1` in Pallium / Mesencephalon: 22,987 cells, 167 samples.
- Pseudobulk: counts summed per sample (`batch`); samples with >= `min_cells` (20) cells are used.
- Test: edgeR quasi-likelihood, design `~ region`, samples as replicates. `logFC` = Pallium - Mesencephalon (log2).
  Significant: `FDR < 0.05` and `|logFC| >= 1`.
- Dataset-level check: region and `DATASET` are completely confounded (no dataset has both regions), so the dataset
  cannot be a covariate. For every gene, `ds_logFC` = mean of the Pallium dataset means - mean of the Mesencephalon
  dataset means of sample logCPM (datasets with >= 3 used samples, each dataset with the same weight), and
  `ds_separated` = TRUE if all datasets of the higher region are above all datasets of the other region.
- Two count sources: `raw` (main result, raw counts from `PATH`) and `midas` (counts of the object, for comparison).

## Outputs (`results/`)
- `pseudobulk_raw.rds`: `counts` (genes present in every sample), `counts_all` (all genes, NA where a gene is absent
  from a sample's raw object), `samples`. `pseudobulk.rds`, `samples.csv`: the same from the counts of the object.
- `raw/` and `midas/`, each with
  - `tables/de_all.csv` (all tested genes), `de_significant.csv`, `dataset_logcpm.csv`, `datasets_used.csv`
  - `logcpm.rds`: sample logCPM, sample table, dataset means
  - `plots/`: 01 MDS of samples, 02 volcano, 03 sample-level logFC against `ds_logFC`, 04 top genes by dataset
- `results/tables/` and `results/logcpm.rds` are leftovers of the first run (midas counts, before the `raw/` and
  `midas/` folders); superseded by `results/midas/`.

## How to run
```
./remote.sh bg -T tasks/20261117_micro_homeo_region_de pseudobulk 'Rscript tasks/20261117_micro_homeo_region_de/scripts/01_pseudobulk.R'
./remote.sh bg -T tasks/20261117_micro_homeo_region_de pseudobulk_raw 'Rscript tasks/20261117_micro_homeo_region_de/scripts/01b_pseudobulk_raw.R'
./remote.sh run 'Rscript tasks/20261117_micro_homeo_region_de/scripts/02_de.R raw'      # or midas
./remote.sh run 'Rscript tasks/20261117_micro_homeo_region_de/scripts/03_plots.R raw'   # or midas
```

## Decisions
- 2026-11-17 (Mike): Healthy cells only. Disease is confounded with region (Drug only in Mesencephalon; AD, FTLD, ALS,
  MS, MDD, ASD, PTSD only in Pallium). Huntington and Alcohol cells are therefore not used.
- 2026-11-17 (Mike): `WG_TYPE == "MIX"` (PD_RNA_Brain, Mesencephalon) is kept; only `White Matter` is excluded.
- 2026-11-17 (Mike): Pseudobulk + edgeR, not a cell-level test.
- 2026-11-17 (Mike): snATAC-only cells (Health_ATAC_CNS, MIDAS-predicted RNA) are excluded.
- 2026-11-17: No covariates. Sex (F: 27% Mesencephalon, 28% Pallium) and age (median 51 / 55) are similar in both regions.
- 2026-11-17: The RNA counts of the object are not raw counts. For two samples (GSM7698223_B11_control,
  191114_PN_317_snRNA-F2) the gene sums of the same cells differ from the raw `rna.rds` (cor of log1p sums 0.98 / 0.94,
  e.g. DOCK4 80,270 vs 60,347). The legacy step `09_midas_pred_modality_to_h5ad.py` writes the batch-corrected `X`.
  MIDAS corrects for `batch` (= sample), and region is constant within a sample, so region differences are largely
  removed from these counts. The main result therefore uses raw counts (`01b_pseudobulk_raw.R`); not yet confirmed by Mike.
- 2026-11-17: AD_RNA_NC_1 (4 Healthy Pallium samples) is excluded (`dataset_exclude`): its raw objects have as few as
  10,540 genes, and with it only 8,328 genes are present in every used sample (P2RY12, CX3CR1, HLA-DRA missing),
  without it 12,826. Not yet confirmed by Mike.
- 2026-11-17: The 19 Poisson-noise genes found in `tasks/20261113_micro_eda` are not tested (`exclude_genes`).

## Findings (2026-11-17)
- Samples used: 70 Pallium (9 datasets, 7,608 cells) and 56 Mesencephalon (4 datasets, 14,788 cells). Median library
  size 103,294 vs 287,365, so only 3,413 of 12,826 genes pass the expression filter (`filterByExpr`).
- raw: 453 genes with FDR < 0.05; 46 significant with |logFC| >= 1 (38 higher in Pallium, 8 higher in Mesencephalon).
  Only 8 of them are separated at dataset level: SPARCL1, KCNIP4, MRC1, GPM6A, LRRTM4, CHN1, RGL1 (Pallium), DUSP1 (Mesencephalon).
- Most significant genes are not microglia genes. Higher in Pallium: neuronal / astrocyte genes (SNAP25, SYT1, RBFOX1,
  CSMD1, NRXN1, DLGAP1, KCNIP4, SPARCL1, GPM6A, CLU). Higher in Mesencephalon: oligodendrocyte genes (PLP1, ST18) and
  DUSP1, OPRM1. This is the pattern expected from ambient RNA of the surrounding tissue (neuron-rich cortex,
  oligodendrocyte-rich midbrain); whether it is ambient RNA has not been tested.
- Microglia core genes do not differ: P2RY12 logFC 0.14, CX3CR1 -0.32, CSF1R -0.02, C3 0.21 (FDR 0.2-0.9).
- MRC1 is higher in Pallium (logFC 2.06, separated at dataset level); it is a BAM marker, so BAM contamination of the
  Pallium Homeostatic cells is possible.
- midas counts: common BCV 0.14 (raw 0.34), 10 significant genes, none separated at dataset level; logFC correlates
  with the raw result at r = 0.61 (3,195 genes tested in both).
- MDS (raw): samples do not separate by region; several datasets form their own groups (ASD_RNA_CNS, PD_Multi_NA_1).
