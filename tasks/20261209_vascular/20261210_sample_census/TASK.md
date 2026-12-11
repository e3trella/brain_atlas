# Vascular and Fibroblast cells per sample

Subtask of `tasks/20261209_vascular`.

## Goal
Count Vascular and Fibroblast cells (`supercluster_consensus`) in every sample, with dataset, disease, region and
modality, to decide which cells and samples the vascular analysis uses.

## Inputs
- `data/metadata/cell_annotations_consensus95.csv.gz`: `batch`, `supercluster_consensus` (2,070,353 cells).
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y` (499 samples), joined by `batch`. All
  annotation batches are in the sheet and every enrolled sample has cells.
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`: microglia
  per sample (`mg_level3` without C5_T_NK_CD8 and C8_BAM_LYVE1), for later vascular-microglia work.

## Outputs (`results/`)
- `tables/sample_census.csv`: one row per sample: total, Vascular, Fibroblast, Vascular + Fibroblast and microglia
  cells, Vascular / Fibroblast % of all cells, sample covariates.
- `tables/by_{DATASET,DISEASE,DATA_MODALITY,CELL_SORTING,REGION_L2}.csv`, `by_DATASET_DISEASE.csv`: samples, cells,
  medians, and samples with >= 20 / >= 50 cells.
- `tables/samples_by_threshold.csv`: samples and datasets with >= 1, 10, 20, 30, 50, 100 cells.
- `plots/01_cells_per_sample_by_dataset.png`, `02_vascular_vs_fibroblast.png`, `03_vascular_vs_microglia.png`.

## How to run
```
./remote.sh run 'Rscript tasks/20261209_vascular/20261210_sample_census/scripts/00_inspect.R'   # structure of inputs, printed only
./remote.sh run 'OMP_NUM_THREADS=4 Rscript tasks/20261209_vascular/20261210_sample_census/scripts/01_census.R'
```

## Findings (2026-12-10)
- Vascular: 29,987 cells in 483 of 499 samples; median 29 per sample (IQR 9.5-80), median 0.75% of a sample's cells.
  Fibroblast: 7,955 cells in 413 samples; median 5 per sample (IQR 1-14).
- Samples with >= 20 / >= 50 cells: Vascular 309 (22 datasets) / 193 (19); Fibroblast 86 (17) / 13 (6);
  Vascular + Fibroblast 338 (22) / 218 (20).
- 3,102 Fibroblast cells (39%) come from the 5 choroid plexus samples of COVID_RNA_CNS (one sample has 1,984, 47% of
  its cells). Without them there are 4,853 Fibroblast cells, and no sample outside the choroid plexus has more than
  225.
- Few Vascular cells: PD_Multi_NA_1 (57 cells in 29 samples, median 1), MDD_RNA_NN (88 in 12), HD_RNA_NC (190 in 27,
  median 5). By modality the median per sample is snRNA 42.5, multiome 8, snATAC 13.5.
- Vascular fraction differs by region: cerebral white matter 2.43%, ventral midbrain 1.93%, neocortex 0.59%,
  striatum 0.33% (median per sample).
- `CELL_SORTING` is `Neuron+Glia` for all 499 samples, so sorting does not explain the differences.
- Microglia: median 137 per sample.
