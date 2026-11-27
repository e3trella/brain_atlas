# UMAP of immune subtypes

## Goal
Manuscript figure: WNN UMAP of the immune cells coloured by subtype (`mg_level3`), drawn after the reference style of
the pan-cancer CD8 T-cell UMAP (cluster numbers on the UMAP, short axis arrows, cell count, legend on the right with
numbered colour boxes grouped under headings).

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): only the
  `wnn.umap` embedding is used.
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`
  (read-only): corrected metadata. `01_extract_umap.R` checks that its `cell` column equals `colnames(obj)` and
  replaces `obj@meta.data` with it.

## Method
- Removed (on the metadata, the object is not subset): `DISEASE` Huntington and Alcohol; `mg_level3 == C11_IRF4_striatum`.
  122,388 -> 120,260 cells, 12 subtypes, 11 diseases.
- Cells are drawn in a random order (seed 1), so no subtype always covers another. Each cluster number is placed at the
  cell closest to the median coordinates of its subtype; ggrepel moves numbers only where they overlap.
- The point layer is rasterised in the PDF (600 dpi); text, arrows and legend stay vector.

## Outputs (`results/`)
- `tables/umap_cells.csv.gz`: kept cells with `batch`, `DISEASE`, `mg_level2`, `mg_level3`, `UMAP_1`, `UMAP_2`
- `plots/umap_subtypes.pdf/png`: UMAP + legend, 120 x 50 mm
- `plots/palette_preview.png`: subtype palette next to the shared disease palette (for choosing colours only)

## How to run
```
./remote.sh bg -T tasks/20261124_micro_manuscript/20261125_umap extract 'OMP_NUM_THREADS=4 Rscript tasks/20261124_micro_manuscript/20261125_umap/scripts/01_extract_umap.R'
./remote.sh run 'Rscript tasks/20261124_micro_manuscript/20261125_umap/scripts/02_plot_umap.R'
```
`01` loads the object (about 1 min) and writes the coordinate table; `02` draws the figures with the functions of
`scripts/plot_umap.R`.

Interactive plotting in RStudio, working directory at the repository root (needs the table of 01; sourcing writes
nothing):
```r
source("tasks/20261124_micro_manuscript/20261125_umap/scripts/plot_umap.R")
p <- plot_umap()                                      # UMAP + legend
p <- plot_umap(point_size = 0.15, label_size = 8)     # other options: see the comments above umap_panel() and umap_legend()
p <- plot_umap(show_legend = FALSE)                   # UMAP only
save_umap(p, "path/to/stem", width = 120, height = 50)
```

## Decisions
- 2026-11-25 (Mike): Exclude Huntington, Alcohol and C11_IRF4_striatum (as in `../20261124_prop_boxplot`).
- 2026-11-25 (Mike): Use the corrected metadata in place of `obj@meta.data`.
- 2026-11-25: Embedding `wnn.umap` (the UMAP used in `tasks/20261113_micro_eda`).
- 2026-11-25: Subtype display names copied from `../20261124_prop_boxplot/config.yaml` (still provisional there).
- 2026-11-25: Font Nimbus Sans, PDF via `cairo_pdf` (as in `../20261124_prop_boxplot`).
- 2026-11-25 (Mike): Subtype palette (`subtype_colors`) confirmed as the shared manuscript subtype palette, recorded
  in `../CLAUDE.md`. Paul Tol colours, the same family as the disease palette, none identical to a disease colour;
  homeostatic states blue–cyan–mint, inflammatory states red–orange, BAM green, T/NK brown.
- 2026-11-25 (Mike): Legend groups (`legend_groups`): Homeostatic (C1, C0, C9, C10), Inflammatory (C3, C7), Other
  states (C6, C2, C4, C12), Non-microglia (C8, C5). The `mg_level2` levels would give six single-subtype groups.
- 2026-11-25 (Mike): Cell count label "Immune cells", because the plot includes BAM and T/NK cells.
