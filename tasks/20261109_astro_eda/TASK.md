# Astrocyte WNN object: exploratory analysis

## Goal
Routine exploratory analysis of the astrocyte object after WNN, UMAP and FindClusters (done by Mike), to describe
the 18 WNN clusters before annotation: quality, composition by dataset/disease/region/modality, RNA markers,
contamination by other cell types, astrocyte functional module scores, and cluster-specific ATAC peaks.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_astro/candidate_pure_astro_wnn_seurat.rds` (read-only)
  - 211,802 cells, RNA (Assay5, 13,821 genes, counts/data/scale.data) and ATAC (ChromatinAssay, 93,724 binary peaks, no fragments)
  - Clusters: `seurat_clusters` = `wsnn_res.0.5`, 18 clusters (0-17); reductions include `wnn.umap`, `umap.rna`, `umap.atac`, MIDAS UMAPs
  - Every cell has both RNA and ATAC values. For snATAC-only cells RNA, and for snRNA-only cells ATAC, are MIDAS predictions.
  - Module score columns `homeo1` ... `Lipid_Cholesterol13` already in metadata.

## Outputs (`results/`)
- `00_object_summary.txt`: structure of the object
- `cell_meta.rds`: metadata plus all 2-D embeddings, used by the plotting script
- `tables/`: QC per cluster, composition tables, per-sample cluster proportions, RNA markers, marker consistency
  across datasets, canonical gene expression per cluster, module score means, cluster-specific peaks
- `plots/`: produced by `02_plots.R` from the files above

## How to run
```
./remote.sh run 'Rscript tasks/20261109_astro_eda/scripts/00_inspect_object.R'      # bg, loads the full object
./remote.sh bg -T tasks/20261109_astro_eda compute 'Rscript tasks/20261109_astro_eda/scripts/01_compute.R'
./remote.sh run 'Rscript tasks/20261109_astro_eda/scripts/02_plots.R'
```

## Decisions
- 2026-11-09: All cells are treated as complete bimodal data, as in `20261031_micro_primed_cells`; RNA markers
  therefore include MIDAS-predicted RNA of snATAC-only cells. Composition by `DATA_MODALITY` is reported so this can be judged.
- 2026-11-09: Clusters are confounded with dataset and region (e.g. Midbrain datasets). RNA markers are checked
  for consistency within each dataset (sign of the within-dataset cluster-vs-rest difference).
- 2026-11-09: ATAC is binary and has no fragments, so GeneActivity and coverage plots are not possible. Cluster-specific
  peaks are ranked by the difference in the fraction of cells with the peak open (cluster vs rest); for binary data
  the Wilcoxon AUC equals 0.5 + (pct_in - pct_out) / 2, so no separate test is run.
- 2026-11-09: chromVAR motif analysis skipped because JASPAR2020/JASPAR2024 are not installed.
- 2026-11-09: Alcohol cells are kept in the descriptive outputs; no disease comparison is made in this task. Inclusion to be confirmed by Mike.
- 2026-11-11: Age groups (`AGE_GROUP`, computed in `02_plots.R` from `AGE`, breaks in `config.yaml`) follow the human DLPFC
  lifespan scheme given by Mike: Infancy 0-1, Childhood 2-11, Adolescence 12-19, Young adulthood 20-39, Middle adulthood 40-59,
  Late adulthood >=60 yr. Intervals are left-closed, so non-integer ages fall in the lower group (19.3 -> Adolescence).
  No cell has a missing age and no donor is younger than 4, so Infancy is empty. Cells / samples / datasets per group:
  Childhood 1,825 / 7 / 1 (ASD_RNA_CNS only), Adolescence 10,311 / 26 / 2, Young adulthood 28,399 / 75 / 10,
  Middle adulthood 67,824 / 153 / 17, Late adulthood 103,443 / 236 / 18. Plot: `plots/03_umap_wnn_by_AGE_GROUP.png`.

## Findings (2026-11-09, first pass)
- Contamination: cluster 13 expresses neuron genes (SYT1 70%, SNAP25 60% of cells); cluster 15 expresses oligodendrocyte
  genes (ST18 67%, MBP 70%, mostly ALS_Multi_PNAS_1). Both look like doublets / ambient contamination.
- Low-depth clusters with few markers: 1 (median nCount_RNA 1208, 53 markers) and 3 (1079, 41 markers).
- Single-dataset clusters: 12 and 17 (HD_RNA_NC, >98%), 14 (AD_RNA_NC_1 + HD_RNA_NC), 16 (PD_RNA_MN), 6 (Drug_RNA_NC_1, 85%).
  Top markers of 12/17 include NPIPB/NBPF gene-family genes, which suggests a dataset annotation effect.
- Region: 2/4/6/16 are midbrain (>85%), 12/17 basal nuclei, the rest mainly cortex; telencephalic FOXG1 peaks open in cortical clusters.
- Candidate states: 0/1 GRM3/WIF1 high (homeostatic grey-matter-like); 7 CD44/VCAN/DCLK1, white-matter enriched;
  5 and 11 CHI3L1/OSMR/SERPINA3/CD44 high (reactive-like); 10 metallothionein/HSPA1A/SLC7A11 (stress); 9 GFAP/ID3/CRYAB.
- ATAC top-peak ranking by pct_in - pct_out follows ATAC depth: clusters 3/6/7/8/11/15 share the same top peaks
  (promoters of TSEN34, WDR81, HNRNPL, CPEB2). A depth-adjusted test is needed before interpreting cluster-specific peaks.
