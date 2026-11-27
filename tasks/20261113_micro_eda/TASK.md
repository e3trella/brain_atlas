# Microglia / immune WNN object: exploratory analysis

## Goal
Routine exploratory analysis of the microglia (pure_imm) object after WNN, UMAP and FindClusters (done by Mike), with the
same tables and plots as `tasks/20261109_astro_eda`: quality, composition by dataset/disease/region/modality, RNA markers,
contamination by other cell types, and cluster-specific ATAC peaks for the 13 WNN clusters.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only)
  - 122,388 cells, RNA (Assay5, 13,821 genes, counts/data/scale.data) and ATAC (ChromatinAssay, 93,724 binary peaks)
  - Reductions include `wnn.umap`, `umap.rna`, `umap.atac`, MIDAS UMAPs
  - Every cell has both RNA and ATAC values. For snATAC-only cells RNA, and for snRNA-only cells ATAC, are MIDAS predictions.
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (read-only)
  - data.table, 122,388 rows x 38 columns, cell names in column `cell`. Used instead of `obj@meta.data` for everything.
  - Clusters: `seurat_clusters` = `wsnn_res.0.5`, 13 clusters (0-12), 1:1 with the annotation `mg_level3`
    (0 C0_Homeo_LowFeature, 1 C1_Homeo_CX3CR1, 2 C2_Lipid_GPNMB, 3 C3_Inflam_TMEM163, 4 C4_Ribo_MHC, 5 C5_T_NK_CD8,
    6 C6_Stress_HSP, 7 C7_Inflam_IL1B, 8 C8_BAM_LYVE1, 9 C9_Homeo_PCDH9, 10 C10_Homeo_GPR183, 11 C11_IRF4_striatum,
    12 C12_Prolif_MKI67).
  - Region columns `REGION_L1` ... `REGION_L4` (no `RL_3`); `AGE_GROUP` already present (5 levels); no module score columns.

## Outputs (`results/`)
- `00_object_summary.txt`: structure of the object and of the external metadata, and whether their cells match
- `cell_meta.rds`: external metadata plus all 2-D embeddings from the object, used by the plotting script
- `tables/`: QC per cluster, composition tables, per-sample cluster proportions, RNA markers, marker consistency
  across datasets, canonical gene expression per cluster, cluster-specific peaks
- `plots/`: produced by `02_plots.R` from the files above. Numbering follows the astrocyte task; there is no plot 14.

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda inspect 'Rscript tasks/20261113_micro_eda/scripts/00_inspect_object.R'
./remote.sh bg -T tasks/20261113_micro_eda compute 'Rscript tasks/20261113_micro_eda/scripts/01_compute.R'
./remote.sh run 'Rscript tasks/20261113_micro_eda/scripts/02_plots.R'
```

## Decisions
- 2026-11-13: Methods are those of `tasks/20261109_astro_eda` (scripts copied and adapted). All cells are treated as complete
  bimodal data, so RNA markers include MIDAS-predicted RNA of snATAC-only cells; composition by `DATA_MODALITY` is reported.
- 2026-11-13 (Mike): Region column is `REGION_L2` (Neocortex, Allocortex, Mesocortex, Cerebral white matter, Striatum,
  Ventral midbrain, Choroid plexus) in place of `RL_3`.
- 2026-11-13 (Mike): Non-microglia clusters are kept: 5 (C5_T_NK_CD8, 4,565 cells) and 8 (C8_BAM_LYVE1, 3,341 cells).
  The "rest" of every cluster-vs-rest comparison therefore includes T/NK cells and BAM.
- 2026-11-13 (Mike): Module scores are not analysed (no module score columns in the metadata); plot 14 is not produced.
- 2026-11-13 (Mike): Alcohol cells (107) are kept in the descriptive outputs; no disease comparison is made in this task.
- 2026-11-13 (Mike): `DISEASE` is used as given in the new metadata (13 levels). TDP is no longer a level; those samples
  were merged into FTLD and other groups.
- 2026-11-13: `AGE_GROUP` is taken from the new metadata (Child, Adolescent, YoungAdult, MiddleAdult, OlderAdult), not
  recomputed from `AGE` as in the astrocyte task.
- 2026-11-13: Plots label clusters by number (0-12) as in the astrocyte task; `mg_level2` and `mg_level3` are shown as
  additional split UMAPs (`03_umap_wnn_by_mg_level2/3.png`).
- 2026-11-13: Canonical genes are a microglia / immune panel (`config.yaml`), drafted by Claude, to be adjusted by Mike.
- 2026-11-13: ATAC peaks are ranked by pct_in - pct_out as in the astrocyte task. There this ranking followed ATAC depth,
  so the same caveat applies here; no depth adjustment in this pass.

## Findings (2026-11-13, first pass)
- Input check: the object and the new metadata have the same 122,388 cells in the same order, and `seurat_clusters` is identical in both.
- Low-depth cluster: 0 (median nCount_RNA 898, 21 markers, none of them informative). All other clusters have 119-1,070 markers.
- 2026-11-16: 20 of the 21 markers of cluster 0 (CCL11, MIR325, CLDN25, MT1B, HES3, ...) are an artefact (`scripts/03_check_cluster0_markers.R`,
  `logs/check_c0.log`). 19 genes (CD1C, OLIG3, RMP24P1, RLN3, MT1B, MT1IP, CLDN25, FGFBP1, GLYCAM1, SNORD4A, KCNA6, SNORA74A, MIR325,
  HES3, KRT25, HOXC9, HOXB9, CCL11, PTPRCAP) have counts with mean 1.00 and 63% non-zero cells in every cluster, dataset and
  modality, as expected for Poisson noise with mean 1 (1 - exp(-1) = 0.632), independent between genes. After normalisation by
  cell depth they are highest in the lowest-depth cluster (0). None is a variable feature. The only other marker of cluster 0 is
  FRMD4A (logFC 0.29). The origin of these counts in the legacy pipeline has not been checked. These genes are still in the tables and in plot 12.
- Modality: cluster 4 is 47% snATAC-only cells (Health_ATAC_CNS), cluster 0 is 19%; in the other clusters snATAC-only cells are <5%.
  RNA of these cells is MIDAS-predicted, so the RNA markers of cluster 4 (FTL, APOE, CD74, C1QB, HLA-DRA) need to be checked in measured RNA.
- Dataset / region concentration: 7, 9, 10 are mostly Drug_RNA_NC_1 (85%, 75%, 89%) and ventral midbrain (86-92%);
  11 is HD_RNA_NC (97%) and striatum (80%), with NPIPB/NBPF/SRGAP2 gene-family markers as in astrocyte clusters 12/17 (dataset annotation effect).
- Contamination: cluster 9 expresses oligodendrocyte genes (PLP1, ST18, MBP among top markers), which looks like doublets / ambient RNA.
- Non-microglia: 5 expresses T/NK genes (SKAP1, THEMIS, CD247, CD3E, CD2) and no microglia core genes; 8 expresses BAM genes (F13A1, CD163, MRC1, LYVE1).
- Top 50 markers are consistent within datasets for every cluster (49-50 of 50 higher in the cluster in >= 80% of the datasets checked).
- Per-sample proportions: 311 of 474 samples have >= 100 cells. Cluster 4 is high almost only in the snATAC samples.
- ATAC: top-peak lists overlap strongly between the high-ATAC-depth clusters 1/6/7/10 (100-118 of 200 shared between pairs)
  and between the low-depth clusters 0/4 (70 shared), so the ranking follows depth here as well.
