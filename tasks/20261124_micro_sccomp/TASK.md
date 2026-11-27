# Immune cell composition, disease vs Healthy (sccomp)

## Goal
For each disease, test whether the proportions of brain immune cell subtypes (`mg_level3`) differ from Healthy
samples of the same `DATASET`. Scripts are intended for the final paper.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`
  (read-only): cell metadata of the immune object, 122,388 cells.

## Method
- Removed before counting: `mg_level3 == C11_IRF4_striatum` (999 cells, almost all from HD_RNA_NC) and
  `DISEASE == Huntington`.
- Two models per disease, fitted separately:
  - `T_cells`: `C5_T_NK_CD8` vs all other immune cells pooled (`Other_immune`), i.e. the share of T cells among
    immune cells. `Other_immune` mirrors the T-cell effect and is not reported.
  - `Microglia_BAM`: the 11 remaining `mg_level3` subtypes (microglia and C8_BAM_LYVE1), T cells removed.
- Samples (`batch`) need >= `min_cells_per_sample` cells in the model's cell population, so the two models can keep
  slightly different samples.
- Each disease is compared with Healthy samples of the `DATASET`s that contain both. Fitted if both arms have
  >= `min_samples_per_arm` samples. Not tested: Alcohol, PTSD.
- sccomp: `~ DISEASE + (1 | DATASET)` (or `~ DISEASE` with one DATASET), `sccomp_estimate` ->
  `sccomp_remove_outliers` -> `sccomp_test(test_composition_above_logit_fold_change = 0.1)`. Significant:
  `c_FDR < 0.05`. FDR is computed by sccomp within each fit.

## Outputs (`results/`)
- `tables/comparisons.csv`: one row per model x disease with sample numbers and whether it was fitted
- `tables/counts_used.csv`: sample x cell group counts entering each fit
- `tables/sccomp_results.csv`: DISEASE effect per model, disease and cell group (`c_effect` on the logit scale,
  95% credible interval, `c_FDR`, convergence diagnostics)
- `plots/prop_boxplot_<model>.pdf`, `plots/forest_<model>.pdf` (one page per disease), `plots/heatmap.pdf`

## How to run
```
./remote.sh bg -T tasks/20261124_micro_sccomp fit 'OMP_NUM_THREADS=16 Rscript tasks/20261124_micro_sccomp/scripts/01_fit.R'
./remote.sh run 'Rscript tasks/20261124_micro_sccomp/scripts/02_plots.R'
```
The plot functions are in `scripts/plot_functions.R` (`load_sccomp`, `plot_proportions`, `plot_forest`,
`plot_heatmap`); `02_plots.R` only calls them. For single plots in an R session at the repository root:
```r
source("tasks/20261124_micro_sccomp/scripts/plot_functions.R")
sc <- load_sccomp()
plot_forest(sc, "Microglia_BAM", "AD")
plot_proportions(sc, "Microglia_BAM", "AD", cell_groups = c("C2_Lipid_GPNMB", "C7_Inflam_IL1B"), ncol = 2)
plot_heatmap(sc, models = "Microglia_BAM", diseases = c("AD", "PD", "FTLD", "ALS"))
```

## Decisions
- 2026-11-24 (Mike): Remove C11_IRF4_striatum and Huntington.
- 2026-11-24 (Mike): T cells (C5_T_NK_CD8) are fitted in their own 2-group model (T vs other immune cells) and
  excluded from the microglia/BAM model.
- 2026-11-24 (Mike): Each model applies the 50-cell sample filter to its own cell population.
- 2026-11-24 (Mike): Alcohol stays excluded (very few samples); PTSD has no paired Healthy.
- 2026-11-24 (Mike): pathfinder with the `(1 | DATASET)` random effect. HMC was tried first but fails in
  sccomp 2.2.0 with the random effect (all chains fail at initialisation, `cholesky_corr_free: x[1] is 0`), for both
  2 and 11 cell groups; HMC with DATASET as a fixed effect works but was not chosen.
- 2026-11-24: Rewritten from the earlier interactive `scripts/micro_sccomp.R` (kept unchanged). Changes besides the
  above: the >= 3 samples check counts samples instead of table rows; `sccomp_remove_outliers` also writes its draws
  to a temporary directory instead of `sccomp_draws_files/` in the repository root.

## Findings (2026-11-25, first run)
- All 9 diseases x 2 models were fitted. MS has only 3 paired Healthy samples (2 datasets); COVID-19 has 5 Healthy
  and 4 COVID-19 samples from one dataset. `c_rhat` <= 1.07 for all DISEASE effects.
- T cells among immune cells: significant only in COVID-19 (`c_effect` 0.89, 95% CrI 0.38-1.42, FDR 0.001).
  MS (0.37, FDR 0.08) and AD (-0.22, FDR 0.09) do not reach FDR < 0.05.
- Microglia/BAM: C2_Lipid_GPNMB is higher in AD, FTLD, MS and PD; C10_Homeo_GPR183 is lower in AD, ALS, FTLD, PD,
  Drug and COVID-19; C7_Inflam_IL1B is lower in most diseases but higher in Drug.
