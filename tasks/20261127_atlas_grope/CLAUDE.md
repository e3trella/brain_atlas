# 20261127_atlas_grope

本文件夹要解决的问题是，从整体上对 brain atlas 进行探索性分析。

## 关于数据

- RNA: `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad`
- ATAC: `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad`

We integrated the data with MIDAS and got the batch-corrected RNA and ATAC data above. The cell annotation is in
`data/metadata/cell_annotations_consensus95.csv.gz`; its `supercluster_consensus` column is the cell type label.

`data/processed/Atlas_20260721/merged_rna.h5ad` is the measured RNA counts.
