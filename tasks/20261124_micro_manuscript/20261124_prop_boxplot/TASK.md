# Subtype proportions by disease (box plots)

## Goal
Manuscript figure: per-sample proportion of each immune subtype (`mg_level3`) across diseases, with Healthy samples
split by age, drawn after the reference style of the pan-cancer CD8 T-cell frequency plots (one panel per subtype,
box + points per group, dashed reference line, one p-value per panel).

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`
  (read-only): corrected cell metadata, used instead of `obj@meta.data` of
  `candidate_pure_imm_wnn_seurat.rds`. Same 122,388 cells in the same order as the object (checked in
  `tasks/20261113_micro_eda`). Only metadata is needed, so the object is not loaded.

## Method
- Removed: `DISEASE` Huntington and Alcohol; `mg_level3 == C11_IRF4_striatum`.
- Denominators (as in `tasks/20261124_micro_sccomp`): `C5_T_NK_CD8` among all immune cells; the other 11 subtypes
  among microglia + BAM (T cells removed). A sample is kept if its denominator has >= 50 cells
  (352 samples for microglia + BAM, 359 for immune cells).
- x-axis groups: Healthy samples by `AGE_GROUP` (Child + Adolescent -> 0–19, YoungAdult 20–39, MiddleAdult 40–59,
  OlderAdult ≥60) on the left in age order, then the 10 diseases by increasing median within each panel (ties in
  alphabetical order). `plot_prop(x_order = "fixed")` uses `group_order` of `config.yaml` in every panel instead.
- Dashed line: median proportion of Healthy ≥60 samples.
- y axis: square-root scale in all panels (`coord_transform`, so box statistics are computed on the raw
  proportions). All samples are shown; none is removed as an outlier.
- Test: Kruskal-Wallis across all 14 groups per subtype (unit of n: sample), BH over the 12 subtypes. The test
  ignores DATASET; dataset-adjusted disease vs Healthy effects are in `tasks/20261124_micro_sccomp`.

## Outputs (`results/`)
- `tables/sample_proportions.csv`: subtype x sample counts, denominator and proportion
- `tables/kruskal_wallis.csv`: statistic, df, p, BH-adjusted p, Healthy ≥60 median per subtype
- `plots/prop_<mg_level3>.pdf/png`: one subtype, 89 x 62 mm
- `plots/prop_all.pdf/png`: all 12 subtypes, 3 columns, 183 x 232 mm

## How to run
```
./remote.sh run 'Rscript tasks/20261124_micro_manuscript/20261124_prop_boxplot/scripts/01_prop_boxplot.R'
```
`01_prop_boxplot.R` computes the tables and draws the standard figures with the functions of `scripts/plot_prop.R`.

Interactive plotting in RStudio, working directory at the repository root (needs the tables of 01; sourcing writes
nothing):
```r
source("tasks/20261124_micro_manuscript/20261124_prop_boxplot/scripts/plot_prop.R")
p <- plot_prop("C2")                                   # subtype by name or cluster number; returns a ggplot
p <- plot_prop(c("C9", "C10", "C6"), ncol = 3)         # several subtypes, patchwork
p <- plot_prop("C2", text_size = 7, point_size = 0.8)  # other options: see the comment above plot_prop()
save_prop(p, "path/to/stem", width = 89, height = 62)  # optional: PDF (font embedded) + PNG at a size in mm
```

## Decisions
- 2026-11-24 (Mike): Exclude Huntington, Alcohol and C11_IRF4_striatum.
- 2026-11-24 (Mike): Denominators as in micro_sccomp (T cells among all immune cells; others among microglia + BAM).
- 2026-11-24 (Mike): Healthy split by age, Child and Adolescent merged (Child has 1 sample).
- 2026-11-24 (Mike): Dashed line = median of Healthy ≥60 (age range of most neurodegenerative samples).
- 2026-11-24 (Mike): Kruskal-Wallis + BH.
- 2026-11-24 (Mike): x-axis in a fixed order (Healthy by age, then ASD, PTSD, MDD, COVID-19, Drug, ALS, MS, FTLD, AD,
  PD), replacing the earlier per-panel ordering by median.
- 2026-11-25 (Mike): Back to Healthy left + diseases by median in each panel (default). The fixed order is kept as
  the option `x_order = "fixed"` of `plot_prop()`.
- 2026-11-24 (Mike): Shared manuscript palette: Paul Tol muted extended for diseases, Healthy #8C8C8C; Healthy age
  groups grey, darker with age (lightest #D4D4D4 kept). Recorded in `../CLAUDE.md`, copied into `config.yaml`.
- 2026-11-25 (Mike): Same 13 disease colors reassigned so related diseases share a hue family: FTLD/AD/PD red–purple,
  ALS/MS blue, ASD/PTSD/MDD green; COVID-19 sand, Huntington indigo (see `../CLAUDE.md`).
- 2026-11-25 (Mike): Outliers are not removed; the y axis is square-root scaled instead. Reason: in C9, C10, C7 and
  C12, 50–76% of samples are 0, so the within-group IQR is often 0 and a 1.5 × IQR rule would flag every non-zero
  sample (11–15% of samples). The high samples are not small samples (median denominator > 300 cells) and are
  concentrated in a few datasets (mostly Drug_RNA_NC_1, then ALSFTLD_RNA_CNS), including their Healthy samples.
- 2026-11-24: Font Nimbus Sans (Helvetica-metric clone); Arial and Helvetica are not installed on the cluster.
  `ggsave(device = cairo_pdf, family = ...)` is needed, otherwise plotmath labels embed DejaVu Sans.
- Provisional, not yet confirmed: subtype display names in `config.yaml` (`subtypes`).
