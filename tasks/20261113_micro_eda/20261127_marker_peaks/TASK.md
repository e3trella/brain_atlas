# Chromatin accessibility at the marker genes of the immune subtypes

## Goal
For the marker genes of the 12 immune subtypes (`mg_level3`) used in the manuscript DotPlot
(`tasks/20261124_micro_manuscript/20261125_dotplot`), show the fraction of cells with each of their ATAC peaks open in
every subtype, as a heatmap like `tasks/20261127_atlas_grope/results/plots/05_oligo_lineage_peaks.png`.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): ATAC assay
  (binary, 93,724 peaks) and its gene annotation. For snRNA-only cells the ATAC is MIDAS-predicted.
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`
  (read-only): corrected metadata; replaces `obj@meta.data` (`01_compute.R` checks that its `cell` column equals
  `colnames(obj)`).
- `tasks/20261124_micro_manuscript/20261125_dotplot/config.yaml`: `gene_blocks` (48 genes in 11 blocks, one block per
  subtype except C0), subtype order and display names.

## Method
- Removed (on the metadata, the object is not subset): `DISEASE` Huntington and Alcohol; `mg_level3 == C11_IRF4_striatum`.
- `01_compute.R`: per subtype, number of cells with each peak open, for all kept cells and for cells with measured ATAC
  (`DATA_MODALITY` snATAC or snRNA_snATAC); mean and median open peaks per cell per subtype. Peak -> gene: the peak
  overlaps the gene body (range of all transcripts of the gene in the object's annotation) extended `upstream_bp`
  upstream of the TSS (Signac `GeneActivity` convention). A peak can belong to several genes.
- `02_plot.R`
  - Fraction of cells with the peak open in each subtype (unit: cells).
  - Peaks shown: open in >= `min_pct` of the cells of at least one subtype; per gene at most `max_peaks_per_gene`,
    those with the highest maximum over subtypes. The ranking does not use the subtype the gene marks.
  - Row label: gene and position of the peak centre relative to the outermost TSS (`TSS` within `tss_window_bp`,
    otherwise +/- kb, + = downstream). Rows grouped by gene block (strip = subtype the genes mark), in the order of
    `gene_blocks` (block, then gene as listed, then peak position along the gene). Columns: plot 01 ordered by
    hierarchical clustering of the shown fractions (`col_dist` euclidean, `col_linkage` complete, as `pheatmap`
    defaults; dendrogram on top); plots 02 and 03 in DotPlot order.
  - Depth-normalised fraction: fraction / (mean open peaks per cell of the subtype / mean over all kept cells), a first
    correction for ATAC depth, which drives the subtype differences in this object (`tasks/20261116_micro_da`).

## Outputs (`results/`)
- `subtype_open_counts.rds`: peaks x subtypes open-cell counts (`open$all`, `open$measured`) and the subtype table (01)
- `tables/subtype_depth.csv`: cells and open peaks per cell per subtype and cell set (01)
- `tables/marker_gene_peaks.csv`: every peak of a marker gene, with gene, block and distance to the TSS (01)
- `tables/marker_peaks_pct.csv`: the same peaks with raw (all cells), depth-normalised and measured-ATAC fractions
  per subtype, and whether the peak is shown (02)
- `plots/01_marker_peaks_pct.png`: fraction of cells with the peak open, all kept cells (the requested figure)
- `plots/02_marker_peaks_pct_depth_norm.png`: depth-normalised fraction
- `plots/03_marker_peaks_pct_measured.png`: fraction in cells with measured ATAC only (cell numbers in the column labels)

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda/20261127_marker_peaks compute 'OMP_NUM_THREADS=16 Rscript tasks/20261113_micro_eda/20261127_marker_peaks/scripts/01_compute.R'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261127_marker_peaks/scripts/02_plot.R'
```
`00_inspect.R` (peaks per gene by closest gene, metadata levels) reads only small files. `01` loads the object
(about 3 min); `02` reads only its outputs, so peak selection can be changed in `config.yaml` without rerunning `01`.

## Decisions
- 2026-11-27 (Mike): Marker genes from the DotPlot subtask; exclude Huntington, Alcohol and C11_IRF4_striatum;
  corrected metadata replaces `obj@meta.data`.
- 2026-11-27: Peak -> gene by overlap with gene body + 2 kb upstream instead of closest gene
  (`tasks/20261116_micro_da/results/peak_annot.csv`), because closest gene assigns each peak to one gene only and gives
  no peak for P2RY12 and LYVE1. Distal enhancers outside the gene body are not included.
- 2026-11-27: At most 5 peaks per gene, chosen by maximum fraction over subtypes, not by specificity for the marked
  subtype, to avoid selecting peaks for the expected pattern. In practice the `min_pct` filter decides: 69 of the 273
  peaks pass it and only PCDH9 (6 of them) is capped.

## Findings (2026-11-27, first pass, 120,260 cells, 27,441 with measured ATAC)
- Peaks: 273 peaks overlap 40 of the 48 genes (PCDH9 76, GRID1 55, ST18 28, MITF 24, others 1-9). No peak for GPR183,
  NAIP, PGK1, HLA-DRA, CD163, MRC1, NKG7, SKAP1. The peak set has no chrX / chrY peaks (PGK1). Nearest peak: SKAP1
  1.9 kb, NKG7 3.1 kb, GPR183 4.9 kb, CD163 9.9 kb, MRC1 12 kb, HLA-DRA 92 kb, NAIP 367 kb. F13A1 has 5 peaks, none
  open in >= 5% of any subtype. 68 peaks are shown.
- Raw fraction (plot 01) follows ATAC depth, not the marked subtype: the high-depth subtypes C10, C12, C7, C9, C6
  (mean 3,200-4,000 open peaks per cell; others 1,600-2,400) are darker for almost every peak (column medians
  0.11-0.14 vs 0.04-0.08). Strongest peaks are promoters of broadly expressed / stress genes (FOS, HSPH1, DNAJB1,
  CPEB4, LAPTM5), open in every subtype.
- No diagonal: of the 69 peaks, the subtype the gene marks has the highest fraction for 0 peaks of C1, C6, C3, C2, C4,
  C12, C8 (raw, depth-normalised and measured ATAC alike). Exceptions:
  - C9: 7 / 10 peaks highest in C9 (6 after depth normalisation, 7 in measured ATAC). GRID1 TSS, GRID1 +104 kb, ST18
    +51 kb and PCDH9 TSS are open in C9 and closed elsewhere, clearest in measured ATAC; consistent with the
    oligodendrocyte / neuronal contamination of C9 (`tasks/20261113_micro_eda`).
  - C5 T/NK: CD3E +12 kb and CD8A TSS highest in C5 (raw and depth-normalised, not in measured ATAC). C5 lacks the
    microglia peaks (CX3CR1, P2RY12, HAMP, LYVE1 +30 kb, C1QB).
  - C10: 4 / 6 highest raw, 0 after depth normalisation, so depth. C7: 1 / 8 raw, 0 normalised, 3 in measured ATAC,
    where C7 has the third-highest depth (4,795 open peaks per cell, after C9 6,596 and C12 4,973).
- Depth-normalised fraction (plot 02) is flat across the microglia subtypes; C0 / C1 / C4 become slightly higher,
  i.e. dividing by mean depth may over-correct the low-depth subtypes.
- Measured ATAC (plot 03) gives the same picture; C10 has 58 measured cells, C12 137, C7 170.
- Column clustering (plot 01) splits the subtypes by ATAC depth: {C9, C6, C10, C7, C12} (mean 3,200-4,000 open peaks
  per cell) vs the rest; within the rest C5 T/NK branches off first, then {C0, C4} (1,600-1,700) vs
  {C8, C1, C3, C2} (2,200-2,400).
- 2026-11-27: All kept cells used, MIDAS-predicted ATAC of snRNA cells included (as decided in `tasks/20261116_micro_da`);
  the measured-ATAC figure is a check.
- 2026-11-27 (Mike): Plot 01 columns clustered by similarity of the fractions; row order unchanged. Euclidean distance
  on the raw fractions, so columns group by overall level of accessibility.
