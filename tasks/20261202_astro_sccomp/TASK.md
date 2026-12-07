# Astrocyte composition, disease vs Healthy, Tel and Mid separately (sccomp)

## Goal
For each disease, test whether the proportions of astrocyte states (`level1`, annotated by Mike) differ from Healthy
samples of the same `DATASET`, separately for telencephalic (`Tel`) and midbrain (`Mid`) astrocytes. Same method as
`tasks/20261124_micro_sccomp`. Scripts are intended for the final paper.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.cell_meta_20261201.qs2` (read-only,
  `qs2::qs_read`): cell metadata, 196,658 cells (Tel 140,031, Mid 56,627), 464 samples. HD_RNA_NC, Alcohol_RNA_HMG_1,
  Doublet and Ependymal cells are already removed. `level1`: Homeostatic, GFAP-high, Reactive (the Stress `level2`
  labels are in Reactive); `astro_region`: Tel / Mid. The object itself (`00_pure_astro_wnn_seurat.qs2`) is not loaded.
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y`: `DATASET` and `DISEASE`, joined by `batch`
  (the meta.data has no sample-level columns). All 464 batches match.

## Method
- Cell groups: `level1` (3 groups). One model per region and disease.
- Samples (`batch`) need >= `min_cells_per_sample` astrocytes. Each sample belongs to one region.
- Each disease is compared with Healthy samples of the `DATASET`s that contain both. Fitted if both arms have
  >= `min_samples_per_arm` samples; all diseases of a region are listed in `comparisons.csv` with `fitted`.
- sccomp: `~ DISEASE + (1 | DATASET)` (or `~ DISEASE` with one DATASET), `sccomp_estimate` ->
  `sccomp_remove_outliers` -> `sccomp_test(test_composition_above_logit_fold_change = 0.1)`, pathfinder.
  Significant: `c_FDR < 0.05`. FDR is computed by sccomp within each fit (3 cell groups).

## Outputs (`results/`)
- `tables/comparisons.csv`: one row per region x disease with datasets, sample numbers and whether it was fitted
- `tables/counts_used.csv`: sample x cell group counts entering each fit
- `tables/sccomp_results.csv`: DISEASE effect per region, disease and cell group (`c_effect` on the logit scale,
  95% credible interval, `c_FDR`, convergence diagnostics)
- `plots/prop_boxplot_<region>.pdf`, `plots/forest_<region>.pdf` (one page per disease), `plots/heatmap.pdf`

## How to run
```
./remote.sh run 'Rscript tasks/20261202_astro_sccomp/scripts/00_inspect_meta.R'
./remote.sh bg -T tasks/20261202_astro_sccomp fit 'OMP_NUM_THREADS=16 Rscript tasks/20261202_astro_sccomp/scripts/01_fit.R'
./remote.sh run 'Rscript tasks/20261202_astro_sccomp/scripts/02_plots.R'
```
`00_inspect_meta.R` only prints a summary of the metadata and the samples per dataset and disease.
The plot functions are in `scripts/plot_functions.R`; for single plots in an R session at the repository root:
```r
source("tasks/20261202_astro_sccomp/scripts/plot_functions.R")
sc <- load_sccomp()
plot_forest(sc, "Tel", "AD")
plot_proportions(sc, "Mid", "PD")
plot_heatmap(sc, regions = "Tel", diseases = c("AD", "ALS", "FTLD"))
```

## Decisions
- 2026-12-02 (Mike): cell groups = `level1` only (not `level2`).
- 2026-12-02 (Mike): formula as in the microglia task, `~ DISEASE + (1 | DATASET)`; no REGION_L3, AGE or Gender. In Tel,
  AD_Multi_SA, AD_RNA_NC_1, ASD_RNA_CNS and MS_RNA_CNS_2 contain 2-3 regions each, with disease and Healthy samples in
  every region.
- 2026-12-02 (Mike): PDAD_RNA_NA (striatum, Subpallium) stays in the Tel AD and PD comparisons.
- 2026-12-02 (Mike): all other settings as in `20261124_micro_sccomp` (50 cells, 3 samples per arm, same-DATASET Healthy,
  pathfinder, logit fold change 0.1, FDR 0.05, same plots). By these rules Tel COVID-19 (1 sample with >= 50 astrocytes)
  and PTSD (no Healthy in PTSD_RNA_CNS) are not fitted, and MS_RNA_FCN (no Healthy) does not enter the MS comparison.

## Limitations
- The sample sheet has no individual ID; several datasets have more than one sample per person (e.g. ASD_RNA_CNS BA24 and
  BA46, AD_Multi_SA three regions). They are treated as independent samples.
- With 3 cell groups the proportions are strongly coupled: an increase of one group lowers the others.

## Findings (2026-12-02, first run)
- Fitted: Tel AD, ALS, ASD, FTLD, MDD, MS, PD; Mid Drug, PD. Not fitted: Tel COVID-19 (7 Healthy vs 1), PTSD (no paired
  Healthy). `c_rhat` <= 1.002 for all DISEASE effects. The log reports 45 R warnings once, as in the microglia run; not inspected.
- FDR < 0.05 (`c_effect` on the logit scale, 95% CrI):
  - Tel AD (31 Healthy vs 32 AD, 5 datasets): Reactive higher (0.41, 0.12-0.72, FDR 0.021), Homeostatic lower (-0.33,
    -0.58 to -0.10, FDR 0.025).
  - Mid Drug (24 vs 21, Drug_RNA_NC_1 only): Reactive higher (0.48, 0.14-0.84, FDR 0.017), Homeostatic lower (-0.28,
    -0.50 to -0.06, FDR 0.035). Consistent with the earlier limma result of `tasks/20261109_astro_eda/20261112_abundance`.
  - Mid PD (31 vs 26, 3 datasets): GFAP-high higher (0.36, 0.12-0.58, FDR 0.016). The earlier by-dataset analysis found this
    only in PD_Multi_NA_1; in the boxplot the PD samples with the highest GFAP-high share are mostly from PD_Multi_NA_1 and
    PD_RNA_Brain (visual reading, not tested per dataset).
- Not significant: Tel MDD Homeostatic lower (FDR 0.094), Tel FTLD GFAP-high higher (FDR 0.12), Tel PD GFAP-high higher
  (FDR 0.23). Tel ALS, ASD and MS show no difference.
