# Immune subtype proportions vs TDP level in ALS_Multi_PNAS_1

## Goal
Per-sample proportion of `C2_Lipid_GPNMB` (01) and of every other `mg_level3` subtype (02) in dataset `ALS_Multi_PNAS_1`
(GSE212630, C9orf72 ALS/FTD, DLPFC, 10x Multiome), grouped by the TDP level in the sample name (`batch` prefix:
Control, TDPneg, TDPmed, TDPhigh), to see whether the proportions are related to the amount of TDP.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (read-only):
  corrected metadata that replaces `obj@meta.data`. Proportions need only the metadata, so the Seurat object is not
  loaded; the parent task checked that the object and this metadata have the same cells in the same order.

## Method
- Removed: `DISEASE` Huntington and Alcohol; `mg_level3 == C11_IRF4_striatum` (1 cell in this dataset); sample
  `Control-1`. Leaves 4,504 cells in 25 samples (Control 6, TDPneg 6, TDPmed 5, TDPhigh 8).
- Proportion = cells of the subtype / all kept cells of the sample. For C2 also `prop_mg` = C2 cells / cells without
  C5_T_NK_CD8 and C8_BAM_LYVE1.
- Tests, unit = sample: Kruskal-Wallis (any difference among groups); Spearman correlation with the ordinal score
  Control 0, TDPneg 1, TDPmed 2, TDPhigh 3 (monotonic trend); quasibinomial GLM on the subtype / other cell counts with
  the same score (trend, samples with more cells weigh more); the same GLM adjusted for log10(median nCount_RNA).
  Each on all 4 groups and on the 3 TDP groups only.
- 02: the same tests for every subtype with >= `min_subtype_cells` (20) cells in the dataset (C7 and C10 have 2 each and
  are only plotted); BH correction across the 10 tested subtypes, separately for each test and group set.
- Technical check (01): Spearman of the C2 proportion with median nCount_RNA and with the fraction of
  C0_Homeo_LowFeature (low-depth subtype).

## Outputs (`results/`)
- 01, C2 only
  - `tables/c2_prop_per_sample.csv`: per sample: group, DISEASE, AGE, Gender, cells, C2 cells, `prop`, `prop_mg`,
    `frac_C0`, median nCount_RNA / nFeature_RNA
  - `tables/c2_prop_per_group.csv`: samples, cells, pooled and median proportion, samples with 0 C2 cells per group
  - `tables/c2_prop_tests.csv`: all tests (estimate: Spearman rho, or odds ratio per TDP step / per 10-fold depth)
  - `plots/01_c2_prop_by_tdp.png`: proportion per sample by group (point size = cells, colour = DISEASE)
  - `plots/02_composition_per_sample.png`: `mg_level3` composition of every sample
  - `plots/03_c2_prop_vs_technical.png`: proportion vs median nCount_RNA and vs fraction of C0
- 02, all subtypes
  - `tables/subtype_prop_per_sample.csv`: per sample x subtype: cells, subtype cells (zeros included), proportion
  - `tables/subtype_prop_per_group.csv`: per group x subtype: pooled and median proportion
  - `tables/subtype_prop_tests.csv`: all tests per subtype with `p` and BH-adjusted `padj`
  - `plots/04_subtype_prop_by_tdp.png`: proportion per sample by group, one panel per subtype, with BH-adjusted p of
    the trend in the TDP groups
  - `plots/05_subtype_pooled_prop_heatmap.png`: pooled proportion per group x subtype

## How to run
```
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261130_c2_tdp/scripts/01_c2_prop.R > tasks/20261113_micro_eda/20261130_c2_tdp/logs/c2_prop.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261130_c2_tdp/scripts/02_all_subtypes.R > tasks/20261113_micro_eda/20261130_c2_tdp/logs/all_subtypes.log 2>&1'
```
Both read only the metadata (a few seconds) and are independent of each other.

## Decisions
- 2026-11-30 (Mike): Exclude Huntington, Alcohol and C11_IRF4_striatum; corrected metadata replaces `obj@meta.data`;
  groups from the `batch` prefix.
- 2026-11-30: Denominator = all kept immune cells of the sample (T/NK and BAM included, as in the parent task);
  `prop_mg` without them is reported for C2 as a check and gives the same results.
- 2026-11-30: No minimum cell number per sample (25-559 cells); the quasibinomial GLM weighs samples by cell number.
- 2026-11-30 (Mike): `Control-1` excluded (`exclude_samples` in `config.yaml`), because its `DISEASE` is AD in the
  metadata (80 y, M; 139 cells, 14% C2). Whether every sample is a different donor has not been checked.
- 2026-11-30 (Mike): All subtypes analysed in the same way (02). Proportions within a sample sum to 1, so a change in
  one subtype (e.g. C0, 50-71% of cells) shifts the others; the per-subtype tests do not account for this.
- 2026-11-30: Points in the box plots are jittered horizontally only (`height = 0`); the first versions of plot 01
  also jittered vertically, which moved zero proportions slightly away from 0.

## Findings (2026-11-30, Control-1 excluded: 25 samples, 4,504 cells)
### C2_Lipid_GPNMB (01)
- Pooled C2 proportion: Control 8.3% (median per sample 12.2%), TDPneg 0.7% (0.2%), TDPmed 2.9% (0.2%), TDPhigh 22.5%
  (15.6%). Samples with 0 C2 cells: Control 2/6, TDPneg 3/6, TDPmed 2/5, TDPhigh 0/8.
- Among the 3 TDP groups the proportion rises with TDP: Spearman $\rho = 0.77$, $p = 1.1 \times 10^{-4}$; quasibinomial
  odds ratio 8.0 per step, $p = 0.0013$. Adjusted for depth: odds ratio 5.8 per step, $p = 4.4 \times 10^{-4}$.
  (Not affected by the Control-1 exclusion.)
- Including Control there is no monotonic trend (Spearman $\rho = 0.32$, $p = 0.12$): Control is higher than TDPneg and
  TDPmed, so the relation holds within patients, not on a scale that starts at Control. Kruskal-Wallis $p = 0.011$
  (4 groups). With Control-1 included (first run) these were $p = 0.20$ and $p = 0.0087$.
- Depth: C2 proportion follows sample depth (Spearman with median nCount_RNA $\rho = 0.58$, with fraction of C0
  $\rho = -0.63$): low-depth samples are mostly C0 and have no C2. Median depth does not differ between the groups
  (Kruskal-Wallis $p = 0.87$), so depth adds noise but does not explain the TDP trend.
- DISEASE is not balanced across groups (TDPneg 4 ALS / 2 FTLD, TDPhigh 2 ALS / 6 FTLD). The higher C2 in TDPhigh is
  seen in both: ALS 0-3.5% in TDPneg vs 12-15% in TDPhigh; FTLD 0-0.4% in TDPneg vs 3.6-47% in TDPhigh.
- Variation within TDPhigh is large (3.6-47%), and 4 TDPhigh samples have < 100 cells.

### All subtypes (02)
- C2 is the only subtype with a trend over the TDP groups after BH correction across 10 subtypes (Spearman
  $q = 0.0011$, depth-adjusted quasibinomial $q = 0.0044$). All other subtypes: Spearman $q = 0.79$, depth-adjusted
  quasibinomial $q \ge 0.35$; 4-group Kruskal-Wallis $q \ge 0.78$ (C2 $q = 0.11$).
- Nominal only: C9_Homeo_PCDH9, quasibinomial trend in TDP groups OR 2.2 per step, $p = 0.044$ ($q = 0.22$), not
  significant after depth adjustment. Pooled 0.5-0.9% in Control / TDPneg / TDPmed vs 3.1% in TDPhigh, mostly from two TDPhigh
  samples (6.7% and 8.5%); C9 also has oligodendrocyte contamination (parent task).
- Pooled proportions show patterns without support at the sample level: C0 decreases from 70.6% (Control) to 49.7%
  (TDPhigh), mirroring the C2 increase (proportions sum to 1); C3_Inflam_TMEM163 is highest in TDPmed (22.1%, driven by
  one sample at 57%); C12_Prolif_MKI67 4.3% in TDPneg (two ALS samples at 9% and 14%); C8_BAM_LYVE1 4.2% in TDPmed
  (one sample at 7%).
- C6_Stress_HSP is 0.9% in Control and 0.1-0.6% in patients (all 4 groups $q = 0.89$); most samples have 0 C6 cells.
