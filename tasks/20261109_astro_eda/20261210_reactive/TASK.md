# Identification of inflammatory reactive astrocytes by iterative scoring

Subtask of `tasks/20261109_astro_eda`. Labels (`level1` / `level2`) come from `../20261130_annot_excl_HD_Alc`.

## Goal
Identify reactive astrocytes, focusing on inflammation and other disease-related features, with an iterative scoring and
classification scheme adapted from Zhang et al. 2020 Gut (gastric cancer scRNA-seq; PDF in this folder). While the
iteration converges, track how the Reactive cells are distributed across `DATASET`s and stop it if they come mainly from one dataset (Mike).

## Reference method (Zhang 2020, Results "Classification of malignant and non-malignant epithelium")
Initial malignant and non-malignant scores per cell from genes DE between paired TCGA tumour and normal tissue -> k-means
splits cells into putative malignant / non-malignant -> DE between these two groups in the scRNA data -> scores recomputed from
the new DE genes -> cells reclassified; repeated until the classification is stable. Details (number of genes, scoring function,
convergence criterion) are in the paper's online supplementary methods, which are not in this folder.

## Inputs
- `data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.cell_meta_20261201.qs2` (196,658 cells, 464 samples)
- `data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.qs2` (RNA counts layer = MIDAS-reconstructed)
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y`

## Check of the current labels (2026-12-10)
Scripts: `scripts/00_inspect_labels.R`, `scripts/diag/label_inflammation.R` (printed only; gene % from
`../20261130_annot_excl_HD_Alc/results/final/label_avg_pct_<branch>.rds`, MIDAS-reconstructed RNA, cells pooled across datasets).
- level1: Homeostatic 120,133 (61.1%), GFAP-high 50,303 (25.6%), Reactive 26,222 (13.3%). Labels match the final labels of
  `../20261130_annot_excl_HD_Alc` (19 level2; the Doublet labels are no longer in the meta.data).
- Reactive by DATASET: no dataset holds more than 16.5% of the Reactive cells (Drug_RNA_NC_1 16.5, ALSFTLD_RNA_CNS 15.7, PD_RNA_MN 11.9).
  Within datasets the Reactive fraction ranges from 0.8% (MS_RNA_CNS) to 60.5% (PDAD_RNA_NA). snATAC-only cells: 1.3% Reactive.
- Reactive is concentrated in a few samples per dataset, and Healthy samples are not lower than disease samples in many datasets
  (median % per sample, Healthy vs disease: PDAD_RNA_NA 59.9 vs 46.5-70.8, ALSFTLD_RNA_CNS 7.8 vs 2.4-6.5, COVID_RNA_CNS 13.0 vs 3.4,
  PD_RNA_MN 3.7 vs 1.9).
- Reactive level1 contains three groups by gene profile:
  - inflammatory: Mid_Reactive_SERPINA3, Tel_Reactive_ANXA1, Tel_Reactive_NonTelLike_SERPINA3 (SERPINA3 76-93%, SOCS3 24-51%,
    CCL2 41-54%, GBP2 49-73% of cells; homeostatic GRM3 7-21%).
  - partial: Tel_Reactive_HGF (13,687 cells, the largest; CHI3L1 85, OSMR 65, SOCS3 27, CCL2 19, but GRM3 79, WIF1 45; median
    `homeo1` 0.58, like Homeostatic) and Mid_Reactive_CRYAB.
  - stress: Tel_Stress_HSP, Tel_Stress_Striatal_MT, Mid_Stress_HSP_IEG (4,129 cells; HSP / IEG / MT high, SOCS3 4-9%, CCL2 1-11%).
- GFAP-high labels carry part of the inflammatory program (Mid_GFAPhigh_CPAMD8 SERPINA3 41, C3 40; Tel_GFAPhigh_CD44 SERPINA3 27, C3 22).
- Single-sample / single-dataset Reactive labels: Tel_Reactive_ANXA1 75.5% one sample (MS lesion edge 12_078), Tel_Reactive_NonTelLike_SERPINA3
  93.8% NIH03; Mid has 4 datasets, so Mid_Reactive_SERPINA3 is 86% Drug_RNA_NC_1 and Mid_Reactive_CRYAB 82% PD_RNA_MN.
- The `Immune_Inflammatory9` module score separates the labels little (median -0.07 to 0.18).

## Feasibility checks (2026-12-10)
- `scripts/diag/initial_groups.R` (Health_ATAC_CNS excluded). Cells: Tel Homeostatic 72,747 / GFAP-high 33,732 / Reactive (non-stress)
  15,318 / Stress 2,856; Mid 35,381 / 13,393 / 6,635 / 1,218. Initial Reactive: Tel 88.5% Tel_Reactive_HGF (ANXA1 6.5, NonTelLike_SERPINA3 5.1);
  Mid 64.6% Mid_Reactive_SERPINA3, 35.4% Mid_Reactive_CRYAB. Largest single sample: Tel 7.4% (PTSD_MS0029JJ), Mid 13.8% (GSM7698223_B11_Opioid).
- Samples with >= 20 Reactive and >= 20 reference cells: reference Homeostatic only: Tel 63 samples / 12 datasets, Mid 32 / 3;
  reference Homeostatic + GFAP-high: Tel 77 / 14, Mid 32 / 3.
- Measured RNA gene masks (`scripts/diag/gene_mask.py` -> `results/diag/gene_mask.csv.gz`, `gene_mask_summary.R`): all 444 non-ATAC
  astrocyte samples have a mask. Genes detected per sample 11,834-13,685 except AD_RNA_NC_1 (7,615-12,801) and MS_RNA_CNS (11,867-12,539).
  SERPINA3 is detected in 65% of the samples of each region, SOCS3 in 78% (Tel), CCL2 in 82% (Tel); the other inflammation and
  homeostatic genes checked in >= 93%. A mask is the set of genes with >= 1 count in the sample (`../20261202_pb_de_disease`), so these are zeros, not missing values.

## Plan (revised 2026-12-10, items marked * pending Mike)
Run separately for Tel and Mid (`astro_region`); Health_ATAC_CNS excluded.
1. Iteration 0 groups from the current labels: Reactive = level1 Reactive without the three Stress labels; reference = *Homeostatic, or all
   non-Reactive cells (Homeostatic + GFAP-high + Stress).
2. DE: sample x group pseudobulk of *measured counts, samples with >= 20 cells in both groups, edgeR QL `~ batch + group`. Gene pool excludes
   HSP / IEG / MT / ribosomal / mitochondrial genes, ambient neuron / oligodendrocyte genes and the noise genes of `../20261130_annot_excl_HD_Alc`.
   Signature: *top 50 up genes (reactive) and top 50 down genes (non-reactive) by p value among FDR < 0.05 and |log2FC| >= 1.
3. Scores: UCell for both signatures on all cells of the region (incl. GFAP-high and Stress).
4. Classification: *two-component Gaussian mixture (mclust) on reactive minus non-reactive score, over the whole region (not per dataset).
5. Repeat 2-4 with the new groups. Converged when < 1% of cells change group; at most 10 iterations.
6. Stop rule (Mike): after each iteration, if one `batch` holds > 60% of the region's Reactive cells, stop and keep the previous iteration.
7. Reported per iteration (not stop rules): Reactive % by DATASET and by batch, signature genes and their overlap with the previous
   iteration and with Hallmark inflammation sets, within-sample depth ratio Reactive / reference.

## First run (2026-12-11, stopped by Mike during Tel iteration 5)
`scripts/01_measured_counts.R` -> `results/counts_<region>.rds`; `scripts/02_iterate.R <region>` -> `results/iter/<region>/`, log `logs/iterate.log`.
- Mid: converged at iteration 7 (changed 0.3%). Reactive 6,635 (11.7%) at iteration 0 -> 24,683 (43.6%). Largest batch <= 9.4% at every
  iteration, so the stop rule never fired; Drug_RNA_NC_1 holds 44-50%. Iteration 1 up signature is inflammatory (CCL2, IRF1, ICAM1, NFKB2,
  CEBPD, IL1R1, SOD2, GBP2); by iteration 7 it is CD44 / VIM / ANXA1 / S100A10 / AEBP1 / FLNC / MYOF, without CCL2, C3, SERPINA3. Final calls
  include 86% of Mid_GFAPhigh_CPAMD8 and 72% of Mid_Homeo_lowUMI, and only 71% of Mid_Reactive_SERPINA3.
- Tel: iteration 1 had only 17 up genes. Reactive 64.5% (iteration 1) -> 75.2% (2) -> 73.1% (4). By iteration 4 the up genes are homeostatic
  (GRM3, SLC1A2, SLC1A3, GJB6, WIF1, GPC5) and CD44, C3, ANXA1, GFAP, SERPINA3 are down: the Reactive group has become the homeostatic side.
  Only `de_iter01-04.csv.gz` and `excluded_genes.csv` were written. Each Tel DE step took 3.5-6 h once 230-280 samples entered `~ batch + group`.

## Decisions
- (Mike, 2026-12-10) Goal; stop the iteration when the Reactive cells come mainly from one source.
- (Mike, 2026-12-10) The initial groups are the current Reactive / Homeostatic labels (no separate seed gene sets).
- (Mike, 2026-12-10) Tel and Mid are iterated separately. Stop rule: one `batch` (sample) holds > 60% of the Reactive cells of the region.
- (Mike, 2026-12-10) Gene pool: stress and ambient genes excluded.
- (Mike, 2026-12-10) Health_ATAC_CNS excluded.
- (Mike, 2026-12-10) The Stress labels (Tel_Stress_HSP, Tel_Stress_Striatal_MT, Mid_Stress_HSP_IEG) are not inflammatory reactive and are not in
  the initial Reactive group.
- (Mike, 2026-12-10, accepted the recommendations) Measured counts for DE and scores; reference group = all non-Reactive cells
  (Homeostatic + GFAP-high + Stress); signature = top 50 up / 50 down genes (FDR < 0.05, |log2FC| >= 1); classification = two-component
  Gaussian mixture on the score difference over the whole region. The output is a binary inflammatory-reactive call; how cells that leave
  Reactive are relabelled is decided after the results.
- (Claude, 2026-12-10) Hallmark overlap (plan item 7) is not computed: msigdbr 26.1.1 needs the data package `msigdbdf`, which is not installed.
- (Claude, 2026-12-10) SOCS3, NFKBIA and CRYAB stay in the gene pool although they also appear in dissociation / stress lists, because they are
  core STAT3 / NF-kB targets or canonical reactive markers.
