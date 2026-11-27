# Astrocyte abundance: disease vs Healthy and differences between regions

Subtask of `tasks/20261109_astro_eda`. Labels come from `../20261109_annot_by_region` (read its TASK.md for their meaning and flags).

## Goal
Compare the composition of astrocyte labels (`level2`, and `level1`) per sample (a) between each disease and Healthy
and (b) between brain regions in Healthy samples.

## Inputs
- `../results/cell_meta.rds`: cell -> `batch` (all 211,802 cells of the candidate object; the object itself is not loaded)
- `../20261109_annot_by_region/results/final/cell_labels.rds`: `astro_region`, `level1`, `level2`
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, rows with `Enrollment == Y` (499 samples; `DONOR_ID` is unique among them)

## Decisions (Mike, 2026-11-12)
- AGE, Gender, DISEASE in the object have errors; all sample-level variables are taken from the xlsx, joined by `batch` = `DONOR_ID`.
- `RL_4`, `RL3_2`, `RL3_1`, `RL_3`, `RL_2` are not used. Regions are `REGION_L1` / `REGION_L2` / `REGION_L3`; `REGION_L4` is not used.

## Corrected metadata next to the object (Mike, 2026-11-13)
- The corrected metadata is not written into the object. `00_cell_meta_sidecar.R` saves the complete corrected meta.data as
  `data/processed/Atlas_20260721/output/wnn/pure_astro/candidate_pure_astro_wnn_seurat.cell_meta_20261113.rds`
  (Mike allowed writing this one file into `data/` for this task, and overwriting the first, 9-column version of the same day).
  211,802 cells in the order of `../results/cell_meta.rds`, 40 columns.
- Cell-level columns are copied from the object's meta.data (via `../results/cell_meta.rds`): `orig.ident`, `batch`, `_index`, QC counts,
  modality weights, `midas_leiden`, `wsnn_res.0.5`, `seurat_clusters`, 13 module scores. All sample-level columns come from the xlsx:
  `DATASET`, `PUBLICATION`, `DATA_MODALITY`, `CELL_SORTING`, `CELL_COUNT`, `Enrollment`, `DISEASE`, `AGE`, `Gender`, `WG_TYPE`, `REGION_L1` ... `REGION_L4`.
- Dropped (Mike): `RL_4`, `RL3_2`, `RL3_1`, `RL_3`, `RL_2`, `SUB_REGION_PRECISE`, `PATH`, `TITLE`. Embeddings are not included.
- Cell labels are not in this table; they stay in `cell_labels.rds` until Mike has finished reviewing them.
- The script replaces an existing file only when run with the argument `overwrite`.
- Use after loading the object (replaces the whole meta.data):
  ```r
  cm <- readRDS("data/processed/Atlas_20260721/output/wnn/pure_astro/candidate_pure_astro_wnn_seurat.cell_meta_20261113.rds")
  obj@meta.data <- as.data.frame(cm[, -1], row.names = cm$cell)[colnames(obj), ]
  ```
- Microglia + T object (Mike, 2026-11-13): the same table for `candidate_pure_imm_wnn_seurat.rds`, written to
  `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (122,388 cells, 474 samples, 38 columns).
  `00a_imm_meta_extract.R` (bg, loads the object) saves its meta.data to `results/imm_meta_raw.rds`; `00b_cell_meta_sidecar_imm.R` builds the table.
  Same rules as for astrocytes; all other meta.data columns are kept (`wsnn_res.0.6`, `tiny`, `cl51`, `nHVG`, `AGE_GROUP`, `mg_level1-3`,
  `mg_confidence`, `TITLE_short`). `DISEASE` stays a factor in the object's level order without `TDP`. `GROUP` (= `AGE_GROUP` for Healthy,
  `DISEASE` otherwise; the rule holds for every cell of the object) is recomputed from the corrected `DISEASE`: 13 samples change, level `TDP` is gone.
  The same 23 samples as in the astrocyte object differ from the xlsx (10 Gender, 13 DISEASE; no AGE). The other objects in `pure_imm/` have no such table.
  Run: `./remote.sh bg -T tasks/20261109_astro_eda/20261112_abundance imm_meta_extract 'Rscript tasks/20261109_astro_eda/20261112_abundance/scripts/00a_imm_meta_extract.R'`,
  then `./remote.sh run 'Rscript tasks/20261109_astro_eda/20261112_abundance/scripts/00b_cell_meta_sidecar_imm.R'`.
- The abundance scripts 01-03 do not use this file; they join the xlsx by `batch` directly.

## Method (Claude, 2026-11-12; to be confirmed by Mike)
- Unit = sample. Proportion of each label among the sample's astrocytes. Samples with < 50 astrocytes are not tested (44 of 497).
- Test = the propeller approach, written with limma because `speckle` is not installed: logit of the proportion
  (0.5 added to each count), linear model, empirical Bayes moderated t test, BH FDR across the labels of one contrast.
  A label is tested in a contrast if it has >= 10 cells in >= 3 samples. Effect size = log2 odds ratio.
- Disease vs Healthy, separately in Tel and Mid: samples are compared within stratum = `DATASET` x `REGION_L3`; strata without both
  groups are dropped; >= 3 samples per group over all strata. `main`: `~ disease + stratum`; `adj`: `+ AGE + Gender`.
- Regions, Healthy samples only, each region against all other regions of the same level (L1, L2, L3) within Tel:
  `unadjusted` (`~ region`, region and dataset are confounded) and `within_dataset` (`~ region + DATASET`, only datasets that
  contain the region and at least one other region). Across Tel / Mid only `level1` is comparable; REGION_L1, unadjusted only.
- Proportions sum to 1 within a sample, so an increase of one label lowers the proportions of the others.

## How to run
```
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261112_abundance/scripts/01_sample_table.R'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261112_abundance/scripts/02_tests.R'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261112_abundance/scripts/03_plots.R'
```
None loads the full object; each takes under a minute.

## Outputs (`results/`)
- `tables/metadata_changes.csv`: samples whose AGE / Gender / DISEASE differ between object and xlsx
- `tables/sample_meta.{rds,csv}`, `sample_label_counts.{rds,csv}`, `samples_per_stratum_disease.csv`, `samples_per_region_disease.csv`
- `tables/disease_vs_healthy.csv`, `prop_by_stratum_disease.csv`
- `tables/region_one_vs_rest_healthy.csv`, `prop_by_region_healthy.csv`, `prop_by_dataset_region_healthy.csv`
- `plots/01_*` composition by disease within stratum; `02_*` composition by region (Healthy); `03_*` disease heatmaps;
  `04_disease_hits_samples.png` per-sample proportions behind the hits; `05_*` region heatmaps

## Checks (2026-11-12)
- All 497 batches with astrocytes match one xlsx row. Two enrolled samples have no astrocytes (MDD_M23, GSM4848453_c75).
- 23 samples differ from the object: Gender NA -> `unknown` (10, Drug_RNA_NC_1); DISEASE in 13 (ALS_Multi_PNAS_1: TDP -> ALS / FTLD in 9
  and Healthy -> ALS / FTLD in 2; H5493Cin Healthy -> Huntington; SD48.16__10X_17 MS -> Healthy). No AGE value differs for these 497 samples.
- The Tel / Mid branch (from RL_2) agrees with REGION_L1: Pallium and Subpallium -> Tel, Mesencephalon -> Mid. The 4 Choroid plexus
  samples (COVID_RNA_CNS) are in Tel with 2-22 astrocytes each and drop out at the 50-cell filter.

## Results (2026-11-12, first pass)
Contrasts tested: Tel MS, ALS, FTLD, AD, ASD, PD, Huntington, MDD; Mid Drug, PD. Not testable: Alcohol (2 samples),
COVID-19 (1 sample >= 50 cells), PTSD and MS_RNA_FCN (no Healthy samples in the dataset).

Disease, level2, FDR < 0.05:
- FTLD: Tel_Stress_MT_HGF higher (13.8% vs 0.7%, both models). Only in ALSFTLD_RNA_CNS motor cortex; absent in both groups of ALS_Multi_PNAS_1.
- Drug (Mid): Mid_Reactive_SERPINA3 higher (20.9% vs 4.2%, both models); one dataset.
- ASD: Tel_Homeo_GRM3 higher (81.8% vs 65.1%, both models); level1 GFAP-high lower in `adj`.
- Huntington: Tel_Reactive_Striatal_CHI3L1 lower (`main` only). Driven by three Healthy samples with 40-90% of this label, one per
  stratum; this label was flagged as mostly one sample (C5227Cd). Not robust.
- level1 only: AD Stress higher (`main`; from PDAD_RNA_NA dorsal striatum, 4 vs 4 samples, and AD_RNA_NC_1); PD (Mid) NeuronSignal lower (`adj`).

Regions (Healthy):
- Striatum vs pallium: Tel_Homeo_Striatal, Tel_Reactive_Striatal_CHI3L1, Tel_Stress_Striatal_MT higher and Tel_Homeo_GRM3 lower.
  Within HD_RNA_NC (dorsal striatum vs cingulate cortex, 5 vs 5) Tel_Homeo_GRM3 is lower in striatum (FDR 0.015).
- Cerebral white matter (5 samples, MS datasets only, not testable within dataset): GFAP-high labels (CD44, CLU, lowUMI) higher, Tel_Homeo_GRM3 lower.
- Temporal and occipital cortex: Tel_GFAPhigh_TRPM3 higher; these samples are all Health_ATAC_CNS (snATAC), and the label was 82% snATAC cells.
  Within Health_ATAC_CNS temporal cortex is still higher (FDR 0.036), so it is not only a modality effect.
- Most other unadjusted region differences disappear within dataset; they cannot be separated from dataset effects.

## Disease vs Healthy within each dataset, level1 (Mike, 2026-11-13)
- `02_tests.R` section 3, `03_plots.R` section 6. One contrast per dataset and disease, same test as above: `~ disease`, plus `REGION_L3`
  when the dataset has several regions (regions without both groups dropped). No AGE / Gender adjustment (too few samples per dataset).
  FDR across the level1 labels of one contrast only; it is not corrected for the 19 contrasts.
- Outputs: `tables/disease_vs_healthy_by_dataset_level1.csv`, `plots/06_disease_vs_healthy_by_dataset_level1.png` (heatmap),
  `plots/06_disease_vs_healthy_by_dataset_level1_samples.png` (per-sample proportions with p values).
- 19 contrasts tested. Not testable (fewer than 3 samples with >= 50 astrocytes in one group, or no Healthy):
  Alcohol_RNA_HMG_1, ALS_Multi_PNAS_1 AD, COVID_RNA_CNS, MDD_RNA_NN, MS_RNA_FCN, MS_RNA_NCS_1, PTSD_RNA_CNS.
- FDR < 0.05:
  - FTLD, ALSFTLD_RNA_CNS (25 vs 14): Stress higher (26.1% vs 3.0%). Not seen in ALS_Multi_PNAS_1 (Stress not present there).
  - Drug, Drug_RNA_NC_1 (21 vs 24): Reactive higher (22.2% vs 4.8%).
  - ASD, ASD_RNA_CNS (21 vs 18): Homeostatic higher (81.8% vs 65.1%).
  - PD, PD_Multi_NA_1 (6 vs 11): GFAP-high higher (59.3% vs 31.8%); same direction, not significant, in PD_RNA_Brain and PD_RNA_STM; absent in PD_RNA_MN.
  - AD, PDAD_RNA_NA (4 vs 4, dorsal striatum): Stress higher (68.1% vs 26.1%), Reactive lower (1.8% vs 36.2%). Small groups.
  - Huntington, HD_RNA_NC (17 vs 10): Reactive lower (0.7% vs 22.1%); driven by three Healthy samples (see above).
  - MS, MS_RNA_CNS (3 vs 3, white matter): Homeostatic higher, GFAP-high lower. Three samples per group.
- Consistency across datasets of one disease: AD (4 datasets) has no label that changes in the same direction with p < 0.05 in more than one
  dataset; Stress is higher in AD_RNA_NC_1 (p = 0.033) and PDAD_RNA_NA. MS: GFAP-high goes down in MS_RNA_CNS and up in MS_RNA_CNS_2 (p = 0.021).
  ALS: nothing in either dataset. MDD_RNA_NC: nothing.

### Revision (Mike, 2026-11-13, later the same day): exclusions for the by-dataset comparison
Replaces the by-dataset results listed above; the outputs `06_*` and `disease_vs_healthy_by_dataset_level1.csv` were overwritten.
Applies to `02_tests.R` section 3 and `03_plots.R` section 6 only; sections 1-2 (level2 / pooled disease tests, regions) are unchanged.
- Excluded datasets: Alcohol_RNA_HMG_1, HD_RNA_NC (`by_dataset_exclude_datasets`).
- Excluded cells: level1 OligoSignal, NeuronSignal, Ependymal (`by_dataset_exclude_level1`; 5,109 of 211,802 cells). Proportions and the
  50-cell filter refer to the remaining astrocytes (Homeostatic, GFAP-high, Reactive, Stress). Two samples fall below 50 cells
  (Control-B5, MS122_A__10X_17), so MS_RNA_CNS (now 2 MS vs 3 Healthy) is no longer testable. Counts used: `tables/sample_label_counts_by_dataset_level1.rds`.
- 17 contrasts tested. FDR < 0.05:
  - FTLD, ALSFTLD_RNA_CNS (25 vs 14): Stress higher (26.1% vs 3.0%).
  - Drug, Drug_RNA_NC_1 (21 vs 24): Reactive higher (22.3% vs 4.8%).
  - ASD, ASD_RNA_CNS (21 vs 18): Homeostatic higher (84.3% vs 68.4%), FDR 0.0495.
  - PD, PD_Multi_NA_1 (6 vs 11): GFAP-high higher (59.6% vs 32.2%).
  - MS, MS_RNA_CNS_2 (11 vs 5): GFAP-high higher (30.9% vs 10.9%) and Stress higher (5.0% vs 0.1%); both FDR 0.045 (0.052 before the exclusion).
  - AD, PDAD_RNA_NA (4 vs 4): Stress higher (68.2% vs 26.2%), Reactive lower (1.8% vs 36.4%). Small groups.
- p < 0.05 only: AD_RNA_NC_1 Stress higher; ALS_Multi_PNAS_1 FTLD GFAP-high higher; MDD_RNA_NC Homeostatic lower; Drug Homeostatic lower.
- With 4 labels per contrast the FDR correction is light, and it is not corrected across the 17 contrasts.

## Limitations
- The xlsx has no individual ID. Several datasets have more than one sample per person (e.g. ASD BA24 and BA46, HD regions,
  Health_ATAC_CNS, MS lesions). They are treated as independent, so p values in these contrasts are too small.
- `level2` labels include depth-related ones (`*_lowUMI`) and single-sample / single-dataset clusters (flags in the annotation tables).
- With few labels (level1: <= 7) the empirical Bayes step has little information; level1 results are close to ordinary t tests.

## Open questions for Mike
- Alcohol: kept in tables and composition plots, not tested (2 samples). Include or exclude?
- Is there an individual ID so that repeated samples of one person can be modelled?
