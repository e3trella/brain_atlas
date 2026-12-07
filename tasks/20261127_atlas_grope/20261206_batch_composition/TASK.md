# Cell type composition per batch (supercluster_consensus)

Subtask of `tasks/20261127_atlas_grope`.

## Goal
For each batch (sample), count the cells of each `supercluster_consensus` label and compute each label's proportion within
that batch. Summarize the proportions per DATASET x DISEASE and plot each batch's composition.

## Inputs
- `data/metadata/cell_annotations_consensus95.csv.gz`: 2,070,353 cells, 499 batches, 34 `supercluster_consensus` labels, no NA.
  All counts come from this table.
- `data/processed/Atlas_20260721/output/{rna,atac}/{rna,atac}_midas_epoch2000.h5ad`: only `obs` is read, as a check. Cell names
  and `batch` are identical to the annotation, cell for cell and in the same order, in both files. Counts are therefore the same
  whichever file the cells are taken from.
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y` (499 rows; the sheet has no `DONOR_ID` column, the key
  is `batch`): every annotation batch is enrolled and every enrolled batch has cells. `CELL_SORTING` is `Neuron+Glia` for all 499.

## Decisions (Mike, 2026-12-06)
- All 499 batches, including the 2 Alcohol batches (Alcohol_RNA_HMG_1, 2,518 cells).
- Proportion = cells of the label / all cells of the batch (all 34 labels, Splatter and Miscellaneous included). Labels with no
  cell in a batch are kept as 0. Bergmann glia (14 cells) and Hippocampal CA4 (6) are kept as their own labels.
- Tables carry `DATASET, DISEASE, DATA_MODALITY, REGION_L1, REGION_L3` from the sample sheet and a `broad_class` column.
- Summary only per DATASET x DISEASE (no DISEASE-only table): number of batches and the median, Q1 and Q3 (R `quantile`,
  default type 7) of the per-batch proportions. No pooled proportion.
- Plot: stacked bars of the 9 broad classes in `config.yaml` (`broad_class`; mapping proposed by Claude, accepted by Mike). The
  34-label stacked plot was not made. Colors: 8 categorical hues in fixed order; Other neuron (Splatter, Miscellaneous) in gray.
- Plot layout (revised 2026-12-06): panels nested REGION_L3 > DATASET > Healthy / disease (`ggh4x::facet_nested`; ggh4x 0.3.1
  installed by Mike). Each DATASET is kept whole under the REGION_L3 that most of its batches come from; the 7 multi-region
  DATASETs are marked `*` (AD_Multi_SA, ASD_RNA_CNS, COVID_RNA_CNS, MS_RNA_CNS_2 -> Prefrontal cortex; AD_RNA_NC_1 -> Entorhinal
  cortex; HD_RNA_NC -> Dorsal striatum; Health_ATAC_CNS -> Temporal cortex), so their REGION_L3 strip is only partly correct.
  REGION_L3 ordered by REGION_L1 (Pallium, Subpallium, Mesencephalon), then alphabetically; DATASETs alphabetically; Healthy
  first, then diseases alphabetically; within each DATASET x DISEASE panel, batches by Immune proportion, increasing.

## Steps and how to run
```
./remote.sh run 'uv run --no-sync python -u tasks/20261127_atlas_grope/20261206_batch_composition/scripts/00_inspect.py'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261206_batch_composition/scripts/01_composition.R'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261206_batch_composition/scripts/diag/dataset_overview.R'
```
- `00_inspect.py`: annotation vs h5ad `obs` (cell names, order, batch), cells per batch, sample sheet join (printed only).
- `01_composition.R` (~10 s): tables and plot below; prints the REGION_L3 each DATASET is placed under.
- `diag/dataset_overview.R`: per DATASET x DISEASE, batches, `CELL_SORTING`, `REGION_L3` values and the median per-batch
  proportion of each broad class (printed only).

## Outputs (`results/`)
- `tables/counts_long.csv`: one row per batch x label (499 x 34 = 16,966): `batch`, sample columns, `n_batch` (cells in the batch),
  `supercluster_consensus`, `broad_class`, `n_cells`, `frac`.
- `tables/counts_wide.csv`, `tables/frac_wide.csv`: one row per batch, one column per label (counts / proportions).
- `tables/summary_dataset_disease.csv`: one row per DATASET x DISEASE x label (47 groups x 34): `n_batches`, `frac_median`,
  `frac_q1`, `frac_q3`.
- `plots/01_composition_broad.png`: one bar per batch, panels REGION_L3 > DATASET > Healthy / disease, bars ordered by Immune
  proportion within each panel (layout in Decisions).

## Results (2026-12-06)
- Cells per batch 1,030-19,723 (median 3,339). Labels present per batch 7-28 (median 17).
- Composition follows the sampled region more than anything else. Median per-batch proportion of excitatory neurons is <= 0.036 in
  the substantia nigra / ventral midbrain datasets (Drug_RNA_NC_1, PD_Multi_NA_1, PD_RNA_MN, PD_RNA_Brain), the dorsal striatum
  dataset (PDAD_RNA_NA) and the white matter datasets (MS_RNA_NCS_1, MS_RNA_CNS Healthy); MS_RNA_CNS MS is 0.257, although the
  sample sheet lists white matter for all its batches. In these datasets Oligodendrocyte is 0.24-0.78. Striatal datasets have
  the most inhibitory neurons (HD_RNA_NC 0.29-0.32, PDAD_RNA_NA 0.28-0.31); midbrain datasets have the most Splatter /
  Miscellaneous (PD_RNA_MN 0.033-0.109, PD_RNA_Brain 0.055-0.090).
- COVID_RNA_CNS: 5 of 6 COVID-19 batches are choroid plexus samples (Choroid plexus label 0.49-0.76 of the batch); the 7 Healthy
  batches and the remaining COVID-19 batch are prefrontal cortex. Disease and region are confounded in this dataset.
- MDD_RNA_NN: almost no Oligodendrocyte (median 0.000-0.003) or Immune cells (0.000); excitatory 0.67-0.72, inhibitory 0.25.
  The sample sheet says `Neuron+Glia`, so the cause (sorting, dissection or annotation) is not known.
- Some multi-region datasets differ strongly between disease and Healthy, e.g. AD_Multi_SA (excitatory 0.056 vs 0.242,
  Oligodendrocyte 0.511 vs 0.152) and MS_RNA_CNS_2 (excitatory 0.226 vs 0.523). Not checked whether the groups differ in their
  mix of regions.

## Limitations
- Proportions are descriptive; no statistical test of composition differences.
- A DATASET x DISEASE group can contain several regions (`REGION_L3` is in the tables). MS lesion and NAWM samples are in one MS
  group. Repeated samples of one person count as separate batches.
- All cells are counted by their `supercluster_consensus` label, including the 20 snATAC-only batches (Health_ATAC_CNS); how
  labels were assigned to cells without measured RNA was not checked here.
