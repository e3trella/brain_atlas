# Vascular WNN object

Subtask of `tasks/20261209_vascular` (read its `CLAUDE.md` for the decisions on cells, datasets and count types).

## Goal
Build a Seurat WNN object (RNA + ATAC) of the Vascular cells from MIDAS `x_bc`, and cluster it at several resolutions, as the
input of the vascular annotation.

## Inputs
- `data/metadata/cell_annotations_consensus95.csv.gz`: `supercluster_consensus == "Vascular"` (29,987 cells, 483 samples); same
  row order as the MIDAS h5ad files. Columns carried: `batch`, `midas_leiden` (global MIDAS cluster), `supercluster_scanvi`,
  `scanvi_score`, `supercluster_consensus`.
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y`, joined by `batch` (`sample_cols` in config).
- MIDAS `x_bc`: `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad` (13,821 genes, integer),
  `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad` (93,724 peaks, binary). `obsm/X_midas` (32 dims) and
  `obsm/X_umap` (global UMAP) are carried as reductions `midas` and `global.umap`.
- `parameters/annotation_hg38_EnsDb.v86.rds`: gene annotation of the ChromatinAssay (no fragments).

## Decisions
- (parent, Mike 2026-12-10) Vascular only, no Fibroblast; datasets HD_RNA_NC and Alcohol_RNA_HMG_1 excluded as whole datasets;
  clustering on `x_bc`.
- (Claude, 2026-12-10) Rows are read directly from the full h5ad files with `rhdf5` (as in
  `tasks/20261127_atlas_grope/20261204_vascular_pb_de`), instead of writing subset h5ad files with the legacy
  `code/notebooks/01_subset_h5ad.py`. The object holds only `x_bc`; measured counts are used later at the pseudobulk step.
- WNN parameters as in `tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc`: RNA LogNormalize, 3,000 HVGs, PCs 1:30; ATAC TF-IDF,
  top features `q5`, LSI 3:30 (re-checked with this object's DepthCor); `k.nn` 20, `prune.SNN` 0.05; SLM (algorithm 3), 10
  starts. Resolution 0.1 added to the candidate list because the object is small and the major types are few.
- All cells are kept, whatever the number of Vascular cells of their sample; minimum cells per sample applies only to
  sample-level analyses.

## Steps and how to run
```
./remote.sh run 'Rscript tasks/20261209_vascular/20261210_wnn/scripts/00_inspect.R'   # structure of inputs, printed only
./remote.sh bg -T tasks/20261209_vascular/20261210_wnn wnn 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261210_wnn/scripts/01_wnn.R'
./remote.sh run 'OMP_NUM_THREADS=4 Rscript tasks/20261209_vascular/20261210_wnn/scripts/02_plots.R'
```
- `01_wnn.R` (~20 min, most of it reading the h5ad rows) -> `results/vascular_wnn.rds` (1.3 GB; Seurat object: assays RNA, ATAC;
  reductions pca, lsi, midas, umap.rna, umap.atac, umap.midas, wnn.umap, global.umap; clusters `wsnn_res.<r>`),
  `results/cell_meta.rds` (meta.data + all 2D embeddings, for plotting without the object), `results/clusters_by_resolution.csv`,
  `results/rna_elbow.pdf`, `results/lsi_depthcor.pdf`. Log: `logs/wnn.log`.
- `02_plots.R` -> `results/plots/01_wnn_umap_clusters.png` (all resolutions), `02_wnn_umap_covariates.png` (DATASET, DATA_MODALITY,
  REGION_L2, DISEASE, global `midas_leiden`, RNA.weight, log10 nCount), `03_embeddings.png` (res 0.3 on WNN / RNA / ATAC / MIDAS /
  global UMAP), `04_check_genes_umap.png`, `05_dotplot_wsnn_res.<r>.png`; `results/cluster_composition.csv` (per resolution x
  cluster: cells, samples, datasets, largest dataset and sample fraction, modality fractions, median nCount, RNA.weight).

## Results (2026-12-10, first run)
- Cells: 29,987 Vascular, minus HD_RNA_NC 190 and Alcohol_RNA_HMG_1 341 -> 29,456 cells, 450 samples, 21 datasets (snRNA 27,709,
  multiome 1,398, snATAC 349). RNA `x_bc` integer (1-5,417); ATAC binary; all 93,724 peaks are on chr1-22, X, Y.
- LSI depth correlation, components 1-6: -0.95, 0.78, 0.30, 0.25, 0.03, 0.16. Components 1 and 2 are depth; `lsi_dims` 3:30 kept.
- WNN: median RNA.weight 0.74. Clusters: res 0.1 -> 6, 0.2 -> 9, 0.3 -> 10, 0.5 -> 13, 0.8 -> 17, 1.0 -> 19.
- Datasets, diseases and regions are mixed across the main UMAP body; no cluster at res 0.5 has more than 50% of its cells from one
  dataset or more than 22% from one sample.
- Orientation genes at res 0.5 (`05_dotplot_wsnn_res.0.5.png`; first reading, not an annotation):
  - Endothelial-like (CLDN5, FLT1, VWF, PECAM1 high; PDGFRB low): 0, 1, 2, 8, 11. Cluster 1 has low depth (median nCount_RNA 1,157).
  - Pericyte-like (PDGFRB, RGS5, DCN, COL1A2; CLDN5 low): 3, 4 (KCNJ8 highest in 4).
  - Endothelial and pericyte genes together: 5, 9 (possible endothelial-pericyte doublets or a mixed state; to be checked).
  - SMC-like (ACTA2, MYH11, TAGLN): 7.
  - Other-cell-type signal: 10 (MBP, oligodendrocyte), 6 (SNAP25, neuron; lowest depth, median nCount_RNA 964; 13% snATAC-only cells),
    12 (P2RY12, microglia; 261 cells).
- DCN and COL1A2 are high in the pericyte-like clusters although Fibroblast cells were not included.