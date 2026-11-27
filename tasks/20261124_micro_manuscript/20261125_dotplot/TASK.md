# DotPlot of immune subtype markers

## Goal
Manuscript figure: DotPlot of marker genes for the 12 immune subtypes (`mg_level3`) shown in the UMAP
(`../20261125_umap`). It must contain every gene of Mike's draft DotPlot (`required_genes` in `config.yaml`); further
genes are chosen from subtype-vs-rest markers of this dataset and from published human microglia state markers.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): RNA `data` layer
  (log-normalised). For snATAC-only cells the RNA is MIDAS-predicted.
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`
  (read-only): corrected metadata. `01_compute.R` checks that its `cell` column equals `colnames(obj)` and replaces
  `obj@meta.data` with it.

## Method
- Removed (on the metadata, the object is not subset): `DISEASE` Huntington and Alcohol; `mg_level3 == C11_IRF4_striatum`.
- `01_compute.R`
  - Per subtype and gene: mean of `expm1(data)` and % cells with `data > 0` (Seurat `DotPlot` convention), all genes.
  - Markers: presto Wilcoxon rank-sum (same test as Seurat `FindAllMarkers`, faster), each subtype vs all other kept
    cells, unit of n = cells. The 19 Poisson-noise genes of `tasks/20261113_micro_eda` are left out.
  - Consistency: for each dataset with >= 20 cells in and outside a subtype, whether the mean log-expression is higher
    in the subtype; `frac_datasets_up` = share of such datasets.

- `02_candidate_genes.R`: data-driven markers per subtype (padj < 0.05, logFC > 0.25, pct_in >= 20%, highest mean in
  the subtype, higher than the rest in >= 80% of datasets; ranked by pct_in - pct_out) and the values of the required
  and literature genes (`literature_genes` in `config.yaml`) in every subtype.
- Gene selection (`gene_blocks` in `config.yaml`): the required genes except the 3 C11 genes (41) plus 7 genes that are canonical in the
  literature and peak in the expected subtype here: *HSPH1*, *DNAJB1* (C6, heat-shock); *NAIP* (C3, top C3-specific
  marker); *LIMK2* (C7; MG2 marker in Sun 2023, peaks in C7 here); *CYP27A1* (C2; MG8 marker in Sun 2023); *APOE* (C4,
  top C4 marker; MG3/MG4 in Sun 2023); *CD163* (C8, BAM). 48 genes in 11 blocks (C0 has no block); block order =
  row order, so the dots form a diagonal.
- Literature: Sun et al. 2023 Cell (doi:10.1016/j.cell.2023.08.037). Our states correspond to theirs: C3 ~ MG2
  inflammatory I (*CPEB4/TMEM163/IL4R*), C7 ~ MG10 inflammatory III (*IL1B/CCL3/RELB*), C2 ~ MG4/MG8 lipid
  (*GPNMB*, *CYP27A1*, *LRRK2*), C4 ~ MG3 ribosome biogenesis (*HLA-DRA*, *C1QB*, *APOE*, *CD74*), C6 ~ MG6 stress,
  C12 ~ MG12 cycling; BAM *MRC1/CD163/LYVE1*; T cells *CD3E*.
- Figure (`plot_dotplot.R`): dot area proportional to % cells with expression > 0; colour = average expression
  (mean of `expm1(data)`) log1p-transformed and z-scored per gene across the 12 subtypes, clipped at +-2 (Seurat
  `DotPlot` convention). Subtype colours: shared palette of `../CLAUDE.md`, copied into `config.yaml`; names from
  `../20261125_umap/config.yaml`. Descriptive only: no test is
  shown in the figure; unit of the statistics is cells.

## Outputs (`results/`)
- `tables/subtype_gene_stats.csv.gz`, `tables/markers.csv.gz`, `tables/cell_counts.csv` (01)
- `tables/candidate_markers.csv`, `tables/genes_checked.csv` (02)
- `tables/dotplot_values.csv`: the plotted values (03)
- `plots/dotplot_horizontal.pdf/png`: genes on x, 183 x 58 mm (03)
- `plots/dotplot_vertical.pdf/png`: genes on y, 89 x 165 mm (03)

## How to run
```
./remote.sh bg -T tasks/20261124_micro_manuscript/20261125_dotplot compute 'OMP_NUM_THREADS=4 Rscript tasks/20261124_micro_manuscript/20261125_dotplot/scripts/01_compute.R'
./remote.sh run 'Rscript tasks/20261124_micro_manuscript/20261125_dotplot/scripts/02_candidate_genes.R'
./remote.sh run 'Rscript tasks/20261124_micro_manuscript/20261125_dotplot/scripts/03_plot_dotplot.R'
```
`01` loads the object (about 3 min); `02` and `03` read only its tables.

Interactive plotting in RStudio, working directory at the repository root (sourcing writes nothing):
```r
source("tasks/20261124_micro_manuscript/20261125_dotplot/scripts/plot_dotplot.R")
p <- plot_dotplot()                               # genes on x
p <- plot_dotplot("vertical")                     # genes on y
p <- plot_dotplot(dot_max = 2.2, gap = 0.6)       # other options: see the comment above plot_dotplot()
p <- plot_dotplot(aspect = 1.3)                   # grid shape: y step / x step (1 = square, default)
p <- plot_dotplot(aspect = NULL)                  # no fixed shape: the panel fills the figure size
preview_dotplot(p, width = 183, height = 70)      # view at the final size in mm (RStudio Viewer, temp file)
save_dotplot(p, "path/to/stem", width = 183, height = 70)
```
Text and dot sizes are absolute (pt / mm), so the Plots pane does not show the final proportions; use
`preview_dotplot()` with the intended size. With a fixed `aspect`, extra width or height becomes white margin; with
`aspect = NULL`, the grid stretches and dots stay round.
Genes and blocks are changed in `gene_blocks` of `config.yaml` (any gene of the RNA assay; no rerun of 01 needed).

## Notes on the data (2026-11-25)
- C3 has no strongly specific markers: its best marker *NAIP* is 80% vs 51% of other cells. *TMEM163*, *IL4R* and
  *CPEB4* are expressed in C3 but highest in C7 (99%, 94%, 98% of cells). In Sun 2023 these MG2 markers also overlap
  with the MG10 (*IL1B*) state.
- C9 markers are oligodendrocyte / neuronal genes (*ST18*, *IL1RAPL1*, *CTNNA3*, *PTPRD*, *MAGI2*, *CADM2*), consistent
  with the contamination noted in `tasks/20261113_micro_eda`.
- C10 markers are immediate-early genes (*FOS*, *CD69*, *JUN*, *BTG2*) and C10 is 89% Drug_RNA_NC_1; C6 shares part
  of them (*CD83*, *EGR3*).
- *NPIPB3*, *ZNG1C*, *IRF4* (C11 markers) are low in all 12 remaining subtypes (<= 35% of cells, no clear peak);
  their values are still in `tables/genes_checked.csv`.

## Decisions
- 2026-11-25 (Mike): Exclude Huntington, Alcohol and C11_IRF4_striatum; corrected metadata replaces `obj@meta.data`.
- 2026-11-25 (Mike): All genes of the draft DotPlot must be shown, except the C11 block (*NPIPB3*, *ZNG1C*, *IRF4*),
  which was removed because C11 is excluded and these genes mark no remaining subtype.
- 2026-11-25: Subtype display names read from `../20261125_umap/config.yaml` (still provisional there).
- 2026-11-25 (Mike): Subtype colours = shared palette of `../CLAUDE.md` (copied into `config.yaml`).
- 2026-11-25: Markers with presto `wilcoxauc` instead of Seurat `FindAllMarkers` (same Wilcoxon test).
- 2026-11-25: All cells are used, including snATAC-only cells with MIDAS-predicted RNA (47% of C4), as in the UMAP
  and proportion figures.
- 2026-11-25: Two layouts: horizontal (double column, default) and vertical (single column, as in Mike's draft).
