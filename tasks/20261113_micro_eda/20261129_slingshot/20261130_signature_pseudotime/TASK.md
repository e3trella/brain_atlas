# UCell gene-set scores along the slingshot lineages

## Goal
How the scores of the functional gene sets of `tasks/20261125_micro_UCell` change along pseudotime on each lineage of
the parent's slingshot (rewnn_umap: L1 C1 > C2 > C3 > C6, L2 C1 > C2 > C3 > C7). Figure type as in Mike's reference
(one panel per gene set, smoothed score vs pseudotime, one colour per lineage; UMAP coloured by pseudotime with the
lineage curves). Descriptive.

## Input
- Parent `results/embeddings.rds` (cells, clusters, rewnn_umap) and `results/slingshot.rds` (pseudotime, curve weights).
  63,931 cells of C1, C2, C3, C6, C7, Huntington and Alcohol excluded.
- `tasks/20261125_micro_UCell/results/ucell_cell_scores.rds`: UCell scores of 25 gene sets (ribosome set dropped there),
  120,367 cells, which include all 63,931 cells here. UCell scores each cell on its own ranks, so the subset needs no
  rescoring.

## Method (`scripts/01_signature_trends.R`)
1. z-score of each gene set across the 63,931 cells (mean and SD of these cells).
2. Per gene set and lineage, on the cells with curve weight > 0:
   `mgcv::gam(z ~ s(pseudotime, k = 10, bs = "cr"), weights = curve weight, method = "REML")`; fitted value and 95% CI
   ($\hat{y} \pm 1.96\,\mathrm{SE}$) at the centres of 100 equal-width pseudotime bins.
3. Per bin: number of cells and dominant cluster (by summed curve weight).

## Outputs (`results/`)
- `tables/gam_fits.csv`: set, lineage, bin, pseudotime, fit, lower, upper
- `tables/gam_summary.csv`: per set and lineage: cells, edf, deviance explained, p-value of the smooth, fit at start and
  end, maximum / minimum and their pseudotime
- `tables/pseudotime_bins.csv`: bin centres, cells and dominant cluster per bin
- `plots/01_rewnn_umap_pseudotime_umap.png`: UMAP coloured by average pseudotime (`slingAvgPseudotime`), curves
- `plots/02_rewnn_umap_signature_trends.png/pdf`: GAM fits with 95% CI, one panel per gene set, common y axis
- `plots/03_rewnn_umap_signature_heatmap.png`: the same fits as a heatmap, with lineage and dominant cluster per bin

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda/20261129_slingshot/20261130_signature_pseudotime trends 'OMP_NUM_THREADS=4 /opt/R/4.4.3/bin/Rscript tasks/20261113_micro_eda/20261129_slingshot/20261130_signature_pseudotime/scripts/01_signature_trends.R'
```
R 4.4.3 (rig) because slingshot is not installed in the default R.

## Decisions
- 2026-11-30 (Mike): rewnn_umap lineages only; weighted GAM with 95% CI; y axis is the z-score of each gene set across
  cells; subtask of the slingshot task.
- 2026-11-30: `k = 10` with REML smoothing, not tuned. The 95% CI treats cells as independent, so it ignores the
  correlation of cells from the same sample and is too narrow; the p-value of the smooth is not used for inference.
- 2026-11-30: no dataset or sample covariate, as in the parent's tradeSeq: C7, the end of L2, is 85% Drug_RNA_NC_1.

## Findings (2026-11-30, first run)
- Cells per lineage (curve weight > 0): L1 52,961, L2 59,288; no empty pseudotime bin. 25 gene sets, 50 fits, < 1 min.
- 95% CIs are barely visible (tens of thousands of cells; see Decisions on why they are too narrow).
- Homeostatic falls along both lineages (z 1.3 at the start); L1 ends at -1.48, L2 at -0.41.
- C2 / C3 segment, both lineages: transient peak of Lipid associated, DAM stage 1, Cholesterol efflux, Lysosome, BAM
  reference, MHCII. The peak lies at pseudotime ~10 on L2 and ~13.5 on L1 because the two lineages run through
  different C2 / C3 cells and have different pseudotime scales there (parent, tradeSeq rewnn_umap); compare the lineages
  by the cluster annotation of plot 03, not by pseudotime value.
- End of L1 (C6): Heat shock z 5.1, Immediate early ex vivo 2.6, NFkB 1.9, Cholesterol biosynthesis 1.4, Senescence
  1.1; Complement (-1.25), Phagocytosis (-0.96), MHCII (-0.81) and Interferon (-0.69) fall below average.
- End of L2 (C7): Glycolysis 2.9, Iron handling 1.9, Cytokine chemokine 1.6, Immediate early ex vivo 1.2, DAM stage 2
  0.8, ER stress 0.7.
- Nearly flat (deviance explained < 0.05 on both lineages): Proliferation, Oxidative phosphorylation, Fatty acid
  oxidation, Pro apoptosis; Interferon response and Anti apoptosis change only at the L1 end.
- Immediate early ex vivo genes (Marsh 2022) rise at both ends, most at the C6 end together with heat shock, so part of
  the C6 end may be dissociation stress; not tested here.
