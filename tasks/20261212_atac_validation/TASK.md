# Validation of the MIDAS-predicted ATAC against measured ATAC (Fig2)

## Goal
About 76% of the atlas cells have no measured ATAC; their ATAC is predicted by MIDAS from RNA. Test whether this
predicted chromatin is credible at the level of major cell classes (`supercluster_consensus`):
1. Do the classes' predicted ATAC profiles match the measured ATAC profiles of the same class, better than those of other
   classes?
2. Does the predicted ATAC carry information beyond the RNA itself (baseline: peak score = expression of the peak's closest
   gene)?
3. For cells that do have measured ATAC, how close is the MIDAS output (`x_bc`) to the measured matrix?

## Inputs
- `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad`: MIDAS `x_bc` ATAC, binary, 2,070,353 cells x
  93,724 peaks, same cell order as the annotation.
- `data/processed/Atlas_20260721/merged_atac.h5ad`: measured ATAC, counts (1-17), 547,386 cells x the same 93,724 peaks in
  the same order; 490,423 of the cells are in the annotation (5 datasets, 109 samples: AD_Multi_CG_1, AD_Multi_SA,
  ALS_Multi_PNAS_1, PD_Multi_NA_1 multiome; Health_ATAC_CNS snATAC only).
- `data/processed/Atlas_20260721/merged_rna.h5ad`: measured RNA counts, 13,821 genes (RNA baseline).
- `data/metadata/cell_annotations_consensus95.csv.gz`: `supercluster_consensus`, `batch`.
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y`: `DATASET`, `DATA_MODALITY`.
- `tasks/20261116_micro_da/results/peak_annot.csv`: closest gene of each peak (EnsDb v86).

## Method
- `01_pseudobulk.py`: per class x `DATASET`: number of cells with each peak open in the MIDAS ATAC and in the measured ATAC
  (count > 0), and the sum of measured RNA counts per gene. Classes Miscellaneous, Splatter, Bergmann glia, Hippocampal
  CA4 dropped.
- `02_compare.py`: three sources of a class profile:
  - `pred`: MIDAS ATAC of snRNA-only cells (ATAC entirely predicted from RNA)
  - `meas`: measured ATAC, all cells that have it (multiome and snATAC)
  - `recon`: MIDAS ATAC of the same cells as `meas` (reconstruction from the joint latent, which saw the measured ATAC)
  Profile = open fraction per peak, divided by the class mean over peaks (removes depth differences between classes),
  then `log2(x + pseudo)` and centred per peak across classes, so that the profile describes how a class differs from the
  other classes rather than how open a peak is overall. Classes enter with >= `min_cells` cells in every source.
  - Class x class Pearson r between `pred` and `meas` (and `recon` and `meas`); a class is matched when its own measured
    class has the highest r.
  - Marker recovery: class-specific peaks of `meas` (top `marker_frac` by specificity $s_{c,j} = q_{c,j} / \sum_{c'} q_{c',j}$,
    as in `tasks/20261210_gwas_ldsc`); AUROC of the `pred` specificity for these peaks, against the same AUROC of the RNA
    baseline (specificity of the closest gene's CPM, peaks without a gene in the RNA set excluded).
  - Per snRNA dataset: the same class x class r with `pred` computed in each dataset separately (classes with >=
    `min_cells_dataset` cells in the dataset).
- `03_plots.R`: heatmaps and summary plots.

## Outputs (`results/`)
- `pseudobulk/`: `groups.csv` (class x DATASET, cell numbers per source), `midas_atac.npz`, `measured_atac.npz`,
  `rna_measured.npz`
- `tables/`, `plots/`: listed with the scripts

## How to run
```
./remote.sh run 'uv run --no-sync python tasks/20261212_atac_validation/scripts/00_inspect.py'
./remote.sh bg -T tasks/20261212_atac_validation pseudobulk 'OMP_NUM_THREADS=4 uv run --no-sync python -u tasks/20261212_atac_validation/scripts/01_pseudobulk.py'
./remote.sh bg -T tasks/20261212_atac_validation compare 'OMP_NUM_THREADS=8 uv run --no-sync python -u tasks/20261212_atac_validation/scripts/02_compare.py'
./remote.sh run 'Rscript tasks/20261212_atac_validation/scripts/03_plots.R'
```
`00_inspect.py` prints the structure of the measured ATAC and the cells with measured ATAC per dataset and class.

## Decisions
- 2026-12-12 (Mike): validate the MIDAS ATAC first among the Fig2 items.
- 2026-12-12 (Claude): class level only (`supercluster_consensus`); subtypes are not tested here.
- 2026-12-12 (Claude): `pred` uses only snRNA-only cells, so no cell contributes its own measured ATAC to the prediction.
  The MIDAS model was trained on all datasets, so the measured ATAC of other cells of the same class shaped the decoder;
  this is the intended use of MIDAS and the comparison is across datasets.
- 2026-12-12 (Claude): the RNA baseline answers "is the predicted ATAC only RNA in another form": if `pred` recovers
  measured marker peaks no better than the closest gene's expression, it adds nothing beyond RNA.
- Not done yet: hold-out prediction (run the saved MIDAS model on the multiome cells with their ATAC removed and compare
  cell by cell with their measured ATAC). Possible on the cluster GPUs with `scmidas` `predict`; to be decided after this
  pass.

## Findings (2026-12-13, first pass)
Run: `01_pseudobulk.py` 10 min (`logs/pseudobulk.log`); `02_compare.py` < 1 min (`logs/compare.log`).
- Pseudobulk: 542 class x DATASET groups. Cells: pred 1,550k (snRNA-only), meas = recon 490k. 20 classes have >= 200 cells
  in every source and are compared; 92,323 of 93,724 peaks pass `min_frac`; 67,142 of them have their closest gene in the
  RNA gene set.
- Pooled class profiles (`tables/class_summary.csv`, `plots/01_r_heatmap.png`): `pred` matches its own measured class
  in 15 of 20 classes, `recon` in 16 of 20. r with the own class: glia and major neurons 0.94-0.99 (Oligodendrocyte 0.993,
  Microglia 0.972, Astrocyte 0.980, OPC 0.976, UL-IT 0.974, MGE 0.967), `pred` within 0.01 of `recon` for these classes.
  Unmatched: Amygdala excitatory, Extratelencephalic, T cell (best = Microglia), Thalamic excitatory (r 0.16), and for
  `pred` only Fibroblast (best = Vascular). Amygdala, ET, T cell and Thalamic are unmatched with `recon` as well, so the
  measured profiles of these small classes (216-651 cells) are themselves noisy or close to a neighbour.
- Marker peaks (top 5% by measured specificity, `plots/02_marker_auroc.png`): AUROC of `pred` 0.95-0.999 in 17 of 20
  classes (Amygdala 0.90, ET 0.89, Thalamic 0.58). RNA of the closest gene: 0.52-0.80. Over gene-linked peaks the r of
  `pred` with `meas` (0.64-0.99) drops by at most 0.07 after removing the closest-gene RNA profile
  (`partial_r_pred_meas_given_rna`, `plots/04_partial_r.png`); RNA alone gives r 0.13-0.57. So the predicted ATAC
  carries peak-level class structure that the nearest gene's expression does not.
- Per dataset (`tables/per_dataset.csv`, `plots/03_per_dataset.png`; profiles centred within each dataset's own
  classes): `pred` of the 18 snRNA-only datasets matches its own measured class in 87% of 241 dataset x class profiles,
  median r 0.84; measured ATAC of one ATAC dataset against the other ATAC datasets: 95%, median r 0.91 (ceiling).
  Misses: COP vs Oligodendrocyte ties (r differences <= 0.005; also in the measured ceiling), T cell -> Microglia,
  small neuron classes (ET, Amygdala, LAMP5), and PD_RNA_MN, whose UL-IT (534 cells), DL-IT (108) and Thalamic
  excitatory (1,544) cells have r -0.07 to 0.04 with their own class. PD_RNA_MN is midbrain, and it holds 1,544 of the
  1,969 `pred` Thalamic excitatory cells: these labels in PD_RNA_MN are probably wrong (not checked).
- Lowest per-dataset agreement: PD_RNA_MN (median 0.55), MS_RNA_CNS (0.69), MDD_RNA_NN (0.75), HD_RNA_NC (0.77).

## Interpretation and limits
- At the class level the MIDAS ATAC of RNA-only cells reproduces measured chromatin about as well as the reconstruction
  of cells that have measured ATAC, and close to the agreement between two measured datasets.
- The prediction is learned from the measured ATAC of other cells, so it transfers class-typical chromatin; it is not an
  independent measurement. Differences within a class (states, disease) in predicted ATAC can only come from the RNA and
  must not be presented as independent chromatin evidence (consistent with the absence of subtype-specific peaks in
  microglia, `tasks/20261116_micro_da`).
- The RNA baseline (closest gene) is deliberately simple; it shows that the prediction is not a gene-level copy of RNA,
  not that it contains information absent from the transcriptome as a whole.
