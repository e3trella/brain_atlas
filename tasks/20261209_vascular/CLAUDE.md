# Vascular cells and their link to microglia

Analysis of the vascular cells of the brain atlas: cluster and annotate the vascular cells simply,
and then relate vascular cell types and states to microglia states (`mg_level3`). Exploratory stage; figures are for
viewing, not for the manuscript.

This folder holds many subtasks. Each follows the conventions in the root `AGENTS.md` (`TASK.md`, `config.yaml`,
`scripts/`, `results/`, `logs/`). The rules below apply to all of them.

## Decisions (Mike, 2026-12-10)
- Cells: `supercluster_consensus == "Vascular"` only. Fibroblast is not included.
- Datasets HD_RNA_NC and Alcohol_RNA_HMG_1 are excluded as whole datasets, Healthy samples included (as in
  `tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc`).
- First step: build a vascular WNN object (RNA + ATAC) and cluster on it.
- Count type:
  - Comparisons between cells (clustering, cluster markers, cell-level scores): MIDAS `x_bc`.
  - Comparisons between samples (pseudobulk DE / DA, disease vs Healthy, any per-sample expression value): measured
    counts. Cells without the measured modality are left out of that comparison (e.g. snATAC-only cells have no
    measured RNA).

## Data
- Vascular cells: `data/metadata/cell_annotations_consensus95.csv.gz` (29,987 cells in 483 samples before exclusion;
  same cell order as the MIDAS h5ad files). `labels_scanvi` is `Unknown` for all of them, so there is no finer label.
- MIDAS `x_bc`: `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad` (integer, 13,821 genes) and
  `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad` (binary, 93,724 peaks, no fragments).
- Measured counts: RNA `data/processed/Atlas_20260721/merged_rna.h5ad` (29,638 of the Vascular cells; the 349 missing
  are snATAC-only, Health_ATAC_CNS); ATAC `data/processed/Atlas_20260721/merged_atac.h5ad`.
- Earlier WNN objects (`pure_astro`, `pure_imm`) were built with the legacy `code/notebooks/01_subset_h5ad.py` (subset
  of the two MIDAS h5ad files) and `code/notebooks/02_wnn_seurat.r` (Seurat + Signac WNN). The astrocyte re-clustering
  `tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/01_wnn_branch.R` shows the current parameters
  (3,000 HVGs, RNA PCs 1:30, LSI 3:30 after `DepthCor`). Read these before writing the vascular WNN script; do not
  edit the legacy files.
- Microglia: `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`,
  label `mg_level3`. C5_T_NK_CD8 and C8_BAM_LYVE1 are not microglia. C11_IRF4_striatum is almost all HD_RNA_NC.
  98% of the cell names in this table are found in the annotation file; the rest are not yet checked.
- Samples: `batch` = `DONOR_ID` of the sample sheet. A sample is not an individual.
- Earlier vascular work: `tasks/20261127_atlas_grope/20261204_vascular_pb_de` (pseudobulk DE, disease vs Healthy within
  dataset, `x_bc` and measured counts). Read its `TASK.md` before repeating any part of it.

## Known features of the data (`20261210_sample_census`)
- Vascular cells per sample: median 29 (IQR 9.5-80); 309 samples have >= 20 and 193 have >= 50. Microglia: median 137.
  Sample-level analyses are limited by the vascular side.
- Few vascular cells in multiome and snATAC datasets (median 8 and 13.5 per sample; snRNA 42.5), PD_Multi_NA_1
  (57 cells in 29 samples) and MDD_RNA_NN (88 in 12). Most vascular ATAC is therefore MIDAS-predicted from RNA.
- Vascular fraction differs by region (median per sample: cerebral white matter 2.43%, ventral midbrain 1.93%,
  neocortex 0.59%, striatum 0.33%).

## Analysis rules
- The unit of replication for disease comparisons and for vascular-microglia association is the sample (`batch`), not
  the cell. Each subtask states its minimum number of cells per sample.
- Disease comparisons are made within a dataset, against the Healthy samples of the same dataset.
- 不要关注测序深度方面的影响

## Annotation
- Label columns: `vasc_level1` (major type, e.g. Endothelial, Pericyte, SMC) and `vasc_level2` (subtype / state).
  Cluster names follow `mg_level3`: `C<n>_<Type>_<marker gene>`.
- The canonical marker panel lives in the annotation subtask's `config.yaml`. Later subtasks read the labels from that
  subtask's `results/`, not from a copy.
