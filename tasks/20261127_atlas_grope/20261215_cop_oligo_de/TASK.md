# COP vs Oligodendrocyte: differential genes and peaks (paired pseudobulk)

Subtask of `tasks/20261127_atlas_grope`. Pseudobulk and edgeR settings follow `../20261206_oligo_pb_de`.

## Goal
Compare `Committed oligodendrocyte precursor` (COP) with `Oligodendrocyte` (Oligo) for gene expression and chromatin accessibility,
and check whether the differential peaks agree with the differential genes.

## Inputs
- `data/metadata/cell_annotations_consensus95.csv.gz`, `supercluster_consensus`: COP 61,633 cells, Oligo 756,037. Same cell order as
  the MIDAS h5ad files.
- RNA: `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad` (MIDAS `x_bc`, counts) and `merged_rna.h5ad` (measured
  counts), 13,821 genes.
- ATAC: `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad` (MIDAS `x_bc`, binary) and `merged_atac.h5ad`
  (measured, integer counts up to ~13, 547,386 cells), the same 93,724 peaks.
- `tasks/20261116_micro_da/results/peak_annot.csv`: closest gene (EnsDb v86) of each peak (read-only).
- Sample sheet `data/metadata/2026-11-11_brain_atlas.xlsx` (sheet 1, `Enrollment == Y`), joined by `batch`.

## Decisions (2026-12-15)
- Paired design: one pseudobulk per sample x cell type (sum of counts); a sample enters with >= 20 COP and >= 20 Oligo cells. edgeR QL
  with `~ batch + cell_type`, so the cell-type effect is estimated within each sample and dataset / disease / region / donor effects
  are absorbed by the sample term. All diseases are included for that reason. `filterByExpr` (with the design), TMM,
  `glmQLFit(robust = TRUE)`, `glmQLFTest` on `cell_typeOligo`. log2FC = Oligo vs COP. DE / DA = FDR < 0.05 and |log2FC| >= 1.
- Each assay uses only cells where that assay was measured: RNA from cells in `merged_rna.h5ad` (snATAC-only samples excluded),
  ATAC from cells in `merged_atac.h5ad` (snRNA-only samples excluded), so `x_bc` ATAC is never the RNA-predicted ATAC. For each assay
  `x_bc` and measured counts are summed over the same cells, as in the sibling tasks.
- The `x_bc` ATAC is binary, so its pseudobulk is the number of cells with the peak open.
- Peak-to-gene link: closest gene within 50 kb.

## Steps and how to run
```
./remote.sh run 'uv run --no-sync python tasks/20261127_atlas_grope/20261215_cop_oligo_de/scripts/00_inspect.py'
./remote.sh bg -T tasks/20261127_atlas_grope/20261215_cop_oligo_de pseudobulk 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261215_cop_oligo_de/scripts/01_pseudobulk.R'
./remote.sh bg -T tasks/20261127_atlas_grope/20261215_cop_oligo_de de 'OMP_NUM_THREADS=16 Rscript tasks/20261127_atlas_grope/20261215_cop_oligo_de/scripts/02_de.R'
./remote.sh run 'Rscript tasks/20261127_atlas_grope/20261215_cop_oligo_de/scripts/03_summary_plots.R'
```
- `00_inspect.py`: h5ad structure, COP / Oligo cells per sample, with measured ATAC (printed only).
- `01_pseudobulk.R`: `results/pb_counts.rds` = list(`rna`, `rna_measured`, `atac`, `atac_measured` features x `batch|ct`, `groups`
  = list(rna, atac) with cells, median features and sums per cell, library sizes and sample variables).
- `02_de.R`: `results/tables/de_{rna,rna_measured,atac,atac_measured}.{rds,csv.gz}`, `de_summary.csv`, `samples_used.csv`.
- `03_summary_plots.R`: `results/plots/01_volcano.png`, `02_lfc_xbc_vs_measured.png`, `03_peak_vs_gene_lfc.png`,
  `04_lineage_markers.png`; `results/tables/compare_xbc_vs_measured.csv`, `peak_gene_link_summary.csv`,
  `de_genes_with_linked_peaks.csv`, `de_genes_both_count_types.csv`.
