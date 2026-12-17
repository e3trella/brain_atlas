# Vascular disease features and their link to microglia states

Subtask of `tasks/20261209_vascular` (read its `CLAUDE.md` for the rules on cells, datasets, count types and the sample as the unit).
Builds on `../20261213_level2` (`vasc_level2`).

## Goal
Find vascular features that differ between disease and Healthy samples across datasets (candidates for the disease-associated cells
of Fig5), and test whether they co-vary with microglia states across samples (preparation for Fig6).
Mike asked Claude (2026-12-13) to run this part on its own; every design choice below is Claude's and is to be confirmed by Mike.

## Inputs
- `../20261213_level2/results/level2/cell_labels.rds` (`vasc_level2`); `../20261213_level2/results/Mural/` (Mural WNN object, res 0.8).
- Measured RNA counts `data/processed/Atlas_20260721/merged_rna.h5ad` (sample comparisons); MIDAS `x_bc` in the Mural object
  (within-sample cluster comparison).
- Microglia `mg_level3` table (see the parent `CLAUDE.md`); sample sheet (`DATASET`, `DISEASE`, `REGION_L3`).
- All parameters in `config.yaml`.

## Decisions (Claude, 2026-12-13; to be confirmed by Mike)
- Comparison unit: sample. Disease vs Healthy is compared within a stratum = `DATASET` x `REGION_L3`; strata without both groups are
  dropped. One contrast per disease (pooling the datasets that have it) and one contrast "Any" (all diseases vs Healthy, pooled within
  strata), which asks for changes shared across diseases. A contrast needs >= 3 samples per arm.
- Robustness: every pooled model is refitted leaving out one dataset at a time (LODO). "Robust" = FDR < 0.05, and every LODO refit has
  P < 0.05 with the same sign. A finding carried by one dataset is reported as that dataset's finding.
- Composition: sccomp on the 7 `vasc_level2` groups (EC_Arterial / Capillary / Venous / Mixed / Unassigned, Pericyte, SMC), samples
  with >= 20 of these cells, `~ status + (1 | DATASET)`, logit fold change threshold 0.1. Two ratios tested with a binomial GLMM
  `cbind(k, n - k) ~ stratum + status + (1 | batch)` (denominator >= 20 cells): EC_Unassigned among EC, and pericyte coverage
  (Pericyte / (Pericyte + EC)).
- Expression: measured-count pseudobulk per sample x population (EC = the 5 unflagged EC labels; Pericyte), >= 20 cells. Program
  score = mean over the set genes of the per-gene z-score of logCPM within the population. Sets: the canonical `state_sets`, the
  pericyte zonation sets, and 4 sets fixed before looking at results (`extra_sets`: BBB_junction, BBB_transport, Angiogenic_leaky,
  Contractile). Model `score ~ stratum + status` (lm). Gene-level: edgeR QL with the same design, FDR < 0.05 and |log2FC| >= 0.5.
- What EC_Unassigned is: within-sample edgeR `~ batch + group` (Unassigned vs Capillary, >= 10 cells each) and paired program scores.
- Pericyte merge check (open decision 3 of `../20261213_level2`): MIDAS `x_bc`, pseudobulk per sample x Mural res 0.8 cluster,
  edgeR `~ batch + cluster`, >= 10 cells per cluster (20 left 1-3 samples per pair); reference pairs 0 vs 1 and 5 vs 6.
- Microglia link: per-sample logit fraction of 6 `mg_level3` states among microglia (C5, C8, C11 removed; >= 50 microglia) vs the
  vascular features above, `feature ~ stratum + status + mg_state` (association within stratum and beyond the disease effect),
  BH over all pairs, LODO. Positive technical control: microglia C6_Stress_HSP vs vascular HSP, which should co-vary if the model
  can detect a shared sample-level effect.

## Steps and how to run
```
./remote.sh bg -T tasks/20261209_vascular/20261213_disease composition 'OMP_NUM_THREADS=16 Rscript tasks/20261209_vascular/20261213_disease/scripts/01_composition.R'
./remote.sh bg -T tasks/20261209_vascular/20261213_disease programs 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261213_disease/scripts/02_programs.R'
./remote.sh bg -T tasks/20261209_vascular/20261213_disease merge_check 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261213_disease/scripts/03_merge_check.R'
./remote.sh bg -T tasks/20261209_vascular/20261213_disease mg_link 'OMP_NUM_THREADS=4 Rscript tasks/20261209_vascular/20261213_disease/scripts/04_microglia_link.R'
```
`04` reads the outputs of `01` and `02`. `scripts/common.R` holds the shared helpers (sample table, contrasts, LODO, h5ad row reader).
`scripts/diag/cluster_cooccurrence.R` (print only) counts samples that contain two Mural clusters.
- `01_composition.R` (~15 min) -> `results/composition/`: `contrasts.csv`, `sccomp_results.csv`, `ratio_results.csv`,
  `ratio_by_sample.csv`, `plots/ratio_by_dataset.png`, `plots/sccomp_heatmap.png`.
- `02_programs.R` (~5 min) -> `results/programs/`: `pb_population.rds`, `program_scores.csv`, `program_results.csv`,
  `program_by_dataset.csv`, `contrasts_<pop>.csv`, `de_results.{rds,csv.gz}`, `de_summary.csv`, `de_top_genes.csv`,
  `de_lfc_by_dataset.csv.gz`, `unassigned_vs_capillary_de.csv.gz`, `unassigned_vs_capillary_programs.csv`, `plots/program_heatmap.png`.
- `03_merge_check.R` (~1 min) -> `results/merge_check/merge_check_summary.csv`, `de_<a>_vs_<b>.csv.gz`.
- `04_microglia_link.R` (~1 min) -> `results/microglia_link/microglia_vascular_assoc.csv`, `assoc_heatmap.png`, `assoc_top_scatter.png`.

## Results (2026-12-13, first pass)

### Sample numbers
- Composition: 228 samples with >= 20 typed vascular cells. Tested contrasts: AD (11 Healthy / 12 disease, 3 datasets), ALS (8/18),
  ASD (9/6), Drug (23/21), FTLD (8/18), MDD (8/12), PD (28/27, 4 datasets), Any (85/118, 11 datasets). MS (2/4) and PTSD (no Healthy in
  the same stratum) not tested. Pericyte pseudobulks exist for only 65 samples (Drug, PD and Any tested).

### Composition
- EC_Unassigned among EC (GLMM): Any odds ratio 1.79 (P 2e-5, FDR 8e-5; 9 datasets; LODO max P 0.07, no sign change, so just
  short of the "robust" rule). Per disease:
  Drug 3.79 (P 1e-7), MDD 2.26 (P 0.06), ASD 1.91 (P 0.03), PD 1.28 (P 0.16, 4 datasets), AD 1.46 (n.s.), ALS 0.64 and FTLD 0.56 (n.s.,
  3 Healthy). sccomp agrees: EC_Unassigned up in Drug (FDR < 1e-3) and MDD (FDR 0.005).
- Pericyte coverage: PD odds ratio 1.50 (P 1e-4, FDR 8e-4, 4 datasets, LODO max P 0.037, no sign change); higher in PD_RNA_Brain,
  PD_RNA_MN and PDAD_RNA_NA, lower in PD_RNA_STM (5 samples). sccomp: Pericyte up in PD (FDR 0.004). Not changed in Any.
- Other sccomp hits are single-dataset and small (AD SMC down, ALS Pericyte down, MDD arterial EC down); arterial and venous shares depend
  on dissection, so these are not followed up.

### Expression (measured counts)
- Only one change is robust across datasets: EC IFN program lower in disease (Any delta -0.39 z, FDR 0.02, LODO max P 0.007); direction
  negative in 8 of 9 datasets (`program_by_dataset.csv`). EC BBB_junction lower in Any (-0.19, FDR 0.02) but carried mostly by Drug and
  PD_RNA_Brain (LODO max P 0.09).
- Drug_RNA_NC_1 dominates the rest, as in `../../20261127_atlas_grope/20261204_vascular_pb_de`: EC BBB_junction and BBB_transport down,
  Hypoxia up; Pericyte transport program down (-0.80 z, P 7e-6), ECM, Activated, Hypoxia and IEG up; 624 DE genes in EC and 689 in
  pericytes. The pericyte "Any" results are not robust (LODO P up to 0.5), because 30 of the 45 pericyte samples are Drug.
- Gene level outside Drug: EC ASD 7 up (CD74, ACKR1, ...), EC AD 1 down (VCAM1), EC FTLD 1; EC Any 63 DE genes, of which only 4 agree in
  sign in every dataset; the top genes by P are hypoxia / collagen-modifying genes (HIF1A, P4HA2, PLOD2, FKBP5), the pattern of Drug.

### What EC_Unassigned is (within samples, 84 samples, 13 datasets)
- Compared with EC_Capillary of the same sample: capillary score -0.56 z (lower in 98% of samples), BBB_transport -0.53, IFN -0.30,
  BBB_junction -0.27; arterial +0.32, venous +0.28, Pericyte_ECM +0.30, Contractile +0.31, Activated +0.19 (all paired P < 1e-3).
- DE (FDR < 0.05, |log2FC| >= 1): 24 up, 3 down. Up: FBLN5, MGP, DKK2, PCSK5, SLC45A4, COL8A1, SETBP1 (arteriolar / large-vessel EC),
  NR4A3, TNFAIP3, THBD, CCL2 (activation), PTPRC, NKG7 (some immune ambient or doublets); down: CA4.
- Reading: EC_Unassigned is EC with weaker capillary / BBB identity, part arteriolar-transitional and part activated, plus some
  contamination. Its increase in disease is therefore partly a loss of capillary BBB identity; it is not a clean new cell state.

### Pericyte merge check
- 0 vs 4: 0 DE genes (5 samples, 4 datasets) vs 521 for 0 vs 1 and 386 for 5 vs 6. 0 and 4 behave as one type; both are already
  `Pericyte` in `vasc_level2`. Recorded in `../20261213_level2/TASK.md` (open decision 3).

### Microglia link (360 samples with >= 50 microglia; 152 with EC features, 58 with pericyte programs, 13 strata)
- The positive control works: EC HSP vs C6_Stress_HSP, slope 0.21 (P 4e-5, robust). So shared sample-level effects do show up in this
  test, and every association below can be a shared tissue / handling effect as well as an interaction.
- Robust associations (FDR < 0.05, LODO P < 0.05, no sign change), within stratum and adjusted for disease status:
  - EC_Unassigned share vs C3_Inflam_TMEM163 (slope 0.22 per logit unit, P 8e-9, LODO max P 5e-7); also vs C7_Inflam_IL1B (P 8e-5)
    and C6_Stress_HSP (P 0.003).
  - EC BBB_transport lower with more C3 (P 2e-5) and C6; EC Activated higher with more C3 (P 8e-5).
  - EC BBB_junction higher and EC Hypoxia lower with more C2_Lipid_GPNMB (P 5e-6, 2e-4).
  - Pericyte coverage lower with more C6_Stress_HSP (P 7e-4); EC Angiogenic_leaky higher with C6.
- Removing status from the model changes the slopes little (`est_no_status`), so the links are not carried by the disease labels.

## Claude's conclusions for Mike (2026-12-13)
1. No vascular subpopulation is disease-specific across datasets in this data. The strongest cross-disease feature is a shift of EC
   away from capillary / BBB identity (more EC_Unassigned, lower BBB programs), clear in Drug, weaker in MDD, ASD and PD.
2. PD has a reproducible increase of pericyte coverage (3 of 4 PD datasets).
3. EC IFN program is lower in disease across datasets; small effect, but the only expression change that passes LODO.
4. The best Fig6 lead: samples with more inflammatory microglia (C3_Inflam_TMEM163, C7_Inflam_IL1B) have more EC that lost capillary /
   BBB identity and more activated EC, independent of disease label. The positive HSP control shows that a shared sample-level
   factor can produce such correlations, so this needs a test that separates interaction from shared tissue state (ligand-receptor
   or spatial / IF co-localisation).

## Open decisions for Mike
1. Accept the contrast design (strata DATASET x REGION_L3, per-disease + Any, LODO)?
2. Fig5 candidate: "EC with lost capillary / BBB identity" (EC_Unassigned share + BBB programs) and PD pericyte coverage. Follow up,
   e.g. with a cleaner per-cell BBB-identity score instead of the Unassigned label?
3. Fig6: test C3 / C7 microglia vs EC communication (CellChat / NicheNet on the samples where both are present)?
