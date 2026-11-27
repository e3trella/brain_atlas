# Two-level annotation of astrocytes, separately for telencephalon and midbrain

Subtask of `tasks/20261109_astro_eda`. Supersedes the first-pass, global-cluster annotation in
`../20261109_annotation` (kept as evidence; its contents are not changed).

## Goal
Telencephalic and non-telencephalic astrocytes have different developmental origins and differ strongly by region,
so they are annotated separately (Mike, 2026-11-09). For each region branch: redo WNN and clustering, collect
evidence, and assign two-level labels confirmed by Mike.

## Decisions (Mike, 2026-11-09)
- Branches from sample-level `RL_2`: `Cerebrum` -> `Tel` (154,130 cells), `Brainstem` -> `Mid` (57,672 cells,
  all Midbrain; datasets Drug_RNA_NC_1, PD_RNA_MN, PD_RNA_Brain, PD_Multi_NA_1). No sample has more than one RL_2.
  Basal nuclei (striatum) stay in Tel and are separated at level 2.
- WNN redone within each branch with the parameters of `code/notebooks/02_wnn_seurat.r`, including
  FindClusters `algorithm = 3`, `n.start = 10` (the candidate object was produced by this script).
  Note: `obj@commands` of the candidate object records `algorithm = 1`, `n.start = 1`; Mike confirmed the script values.
  RNA `data` is reused (per-cell LogNormalize does not depend on other cells); HVGs, scaling, PCA, TF-IDF, LSI are recomputed.
- Candidate resolutions 0.2, 0.3, 0.5, 0.8, 1.0; Mike picks one per branch.
- Global clusters 0 and 8 merged (`0_8`) as reference labels; branch clusters with the same pattern
  (r > 0.98, difference driven by multiome cells) are reported to Mike before merging.
- Two-level labels: column `astro_region` (Tel / Mid); `level1` shared vocabulary: Homeostatic, GFAP-high, Reactive,
  Stress, NeuronSignal, OligoSignal; `level2` = region prefix + class + marker gene, e.g. `Tel_Homeo_GRM3`.
- The original object is not modified. Branch subset objects are saved in `results/<branch>/`.

## Steps
1. `01_split_check.R` (bg): telencephalic (FOXG1, LHX2, EMX2) and midbrain (EN1, EN2, OTX2, IRX2, IRX3) scores per cell;
   summary by global cluster and branch. Cells whose score disagrees with the sample region are reported, not reassigned.
2. `02_wnn_branch.R <Tel|Mid>` (bg, one job per branch): subset, WNN, UMAP, clustering at all candidate resolutions;
   saves `results/<branch>/astro_<branch>_wnn.rds`, `cell_meta.rds`, DepthCor plot.
3. `03_plots_clustering.R`: UMAPs per resolution, cross-tables between resolutions and with global clusters,
   dataset composition per cluster, to choose the resolution.
4. (after the resolution is chosen) evidence per branch, as in `../20261109_annotation`, then `annotation_<branch>.csv` and a cell-level label table.

## How to run
```
./remote.sh bg -T tasks/20261109_astro_eda/20261109_annot_by_region split_check 'Rscript tasks/20261109_astro_eda/20261109_annot_by_region/scripts/01_split_check.R'
./remote.sh bg -T tasks/20261109_astro_eda/20261109_annot_by_region wnn_Tel 'Rscript tasks/20261109_astro_eda/20261109_annot_by_region/scripts/02_wnn_branch.R Tel'
./remote.sh bg -T tasks/20261109_astro_eda/20261109_annot_by_region wnn_Mid 'Rscript tasks/20261109_astro_eda/20261109_annot_by_region/scripts/02_wnn_branch.R Mid'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261109_annot_by_region/scripts/03_plots_clustering.R'
```

## Split check results (2026-11-09)
- Per dataset, the sample-level split agrees with identity genes: Mid datasets have FOXG1 detected in 7-11% of cells and
  IRX2/IRX3 in 7-13%; Tel datasets have FOXG1 in 16-55% and IRX2/IRX3 in <= 3%.
- The per-cell `discordant` flag (one module score above the other) is not usable: identity genes are detected in a
  minority of cells, so both scores are near zero for most cells. Per-cell reassignment is therefore not attempted.
- Small groups that look like the other region: 453 Mid cells in global cluster 0_8 (FOXG1 58%, LHX2 66%), and
  about 3,100 Tel cells in the midbrain-type global clusters 2, 4, 6 (IRX2/IRX3/OTX2 5-13%, FOXG1 <= 18%). Kept in their
  sample's branch; to be revisited after branch clustering.

## Mid branch WNN (2026-11-09)
- LSI components 1 and 2 correlate with depth (r = 0.99, 0.89), components 3-6 |r| <= 0.23: `lsi_dims` 3:30 kept.
- Clusters per resolution: 0.2 -> 8, 0.3 -> 8, 0.5 -> 13, 0.8 -> 19, 1.0 -> 22.
- The UMAP is organised mainly by dataset: Drug_RNA_NC_1 (outer ring) vs PD_RNA_MN (centre), both SNpc. Healthy and
  Drug samples of Drug_RNA_NC_1 fall in the same clusters, so the split follows dataset, not disease.
  At res 0.5, 7 of 13 clusters have > 80% cells from one dataset. Decision on within-branch batch correction pending (Mike).
- Global cluster 16 (IEG: NR4A1/NR4A3/FOS) splits into Mid 9 (PD_RNA_MN) and Mid 11 (Drug_RNA_NC_1): the IEG state
  occurs in two datasets.
- Mid 10 (536 cells) corresponds to global 0_8 (telencephalic-like) and comes almost only from Healthy samples of Drug_RNA_NC_1.
- Decision (Mike, 2026-11-09): option A, no within-branch batch correction. Annotate the current clustering; clusters
  with > 80% cells from one dataset are flagged, and their meaning is judged from within-dataset comparisons.
- Correction: at Mid res 0.5, 9 (not 7) of 13 clusters have > 80% cells from one dataset.

## Tel branch WNN (2026-11-09)
- LSI components 1 and 2 correlate with depth (r = 0.98, 0.84): `lsi_dims` 3:30 kept.
- Clusters per resolution: 0.2 -> 11, 0.3 -> 14, 0.5 -> 20, 0.8 -> 25, 1.0 -> 27. Datasets mix much better than in Mid
  (res 0.5: 7 of 20 clusters > 80% one dataset, mostly small clusters).

## Provisional evidence at res 0.5 for both branches (pending Mike's choice of resolution)
- `04_evidence_branch.R` / `05_plots_evidence.R` -> `results/<branch>/evidence_res0.5/`; draft tables
  `annotation_<branch>_res0.5.csv` (columns final_level1 / final_level2 for Mike).
- Mid 12 (95 cells) expresses cilia genes (CFAP54, DNAH6/7/9): ependymal cells; no level1 term yet.
- Tel 4 (56% multiome, r = 0.981 with Tel 0) repeats the global 0 vs 8 pattern: merge candidate. Tel 6 (r = 0.989 with 0) is not multiome-driven.
- Midbrain-like genes (TRPM3, GRID2, SLC6A11) in Tel 13 (82% snATAC, cortex, Health_ATAC_CNS) and Tel 16
  (93% multiome, hippocampus, AD_Multi_SA).

## Final labels (Mike, 2026-11-09)
- Resolution 0.5 for both branches (`final_resolution` in config.yaml).
- Tel 0, 4, 6 merged (`0_4_6`) -> Homeostatic / Tel_Homeo_GRM3 (`branch_merge`).
- Mid 12 -> level1 `Ependymal` (added to the level1 vocabulary) / Mid_Ependymal.
- Tel 13 -> GFAP-high / Tel_GFAPhigh_TRPM3; Tel 16 -> Homeostatic / Tel_Homeo_Hippo;
  Tel 17 -> Reactive / Tel_Reactive_Hippo_SERPINA3.
- All other clusters keep the draft labels (final_level1 / final_level2 = level1 / level2), including Mid 10 (Mid_Homeo_TelLike).
- Evidence tables were not recomputed for the merged Tel 0_4_6; they remain per original cluster.
- `06_final_labels.R` -> `results/final/cell_labels.rds` (columns as of 2026-11-10: see "Cell label table" below),
  `cell_labels.csv.gz` (viewing only), `label_counts.csv`, UMAPs in `results/final/plots/`.
  Run: `./remote.sh bg -T tasks/20261109_astro_eda/20261109_annot_by_region final_labels 'Rscript tasks/20261109_astro_eda/20261109_annot_by_region/scripts/06_final_labels.R'`

## Per-cluster review (2026-11-09, Mike asked; proposals pending his decision)
Diagnostics: `scripts/diag/cluster_review.R`, `diag/cluster_review_obj.R`, `diag/noise_floor_genes.R` -> `results/diag/`.
- 20 genes (KRT25, HOXC9, HOXB9, HES3, OLIG3, RLN3, CD1C, CCL11, GLYCAM1, CLDN25, SNORD4A, SNORA74A, MIR325, PTPRCAP, FGFBP1,
  KCNA6, MT1B, MT1IP, RMP24P1, CCNQP1) have counts like Poisson(1) in every cell: detected in 63% of cells (= 1 - e^-1) in every
  cluster, dataset, modality and depth decile. None is an HVG, so clustering is not affected, but after normalisation they appear
  as markers of low-depth clusters (Tel 1, Tel 5, Mid 4). Origin unknown (asked Mike).
- Dataset-wide features: NPIPB3/NBPF14/OMP/PHOX2B high in HD_RNA_NC; PHOX2B/CD1A high in PD_RNA_MN (40%) and Drug_RNA_NC_1 (26%).
  They mark datasets, not astrocyte states.
- Clusters mostly from one sample (top sample share; share of that sample's astrocytes in the cluster):
  Tel 14 (57%; 71%), Tel 16 NIH06 (92%; 79%), Tel 17 NIH03 (93%; 78%), Tel 18 (45%; 80%), Tel 19 C5227Cd (57%; 89%),
  Mid 9 s_0159 (97%; 73%), Mid 11 M17_Opioid (89%; 58%), Mid 7 two samples (31% + 30%). Disease tests for these are not informative.
- Hippocampus: 6 samples (AD_Multi_SA). Only NIH06 -> Tel 16 and NIH03 -> Tel 17; NIH12/NIH18 -> Tel 3, NIH15 -> Tel 4, NIH30 -> Tel 4/0.
  Tel 16/17 have FOXG1 5-9% and LHX2 2% (other Tel clusters 10-60%), and high TRPM3/GRID2/SLC6A11: non-telencephalic profile.
- Mid 10: FOXG1 59%, LHX2 64%, EMX2 55% (other Mid clusters 3-15%); 45% and 31% of the astrocytes of two control samples
  (M15_control, M11_control). Telencephalic cells in the midbrain dissection.
- Tel 10: highest ribosomal fraction (0.51% vs ~0.2%), mito 1.05%, median nCount 1431, neuron/oligo outliers 8%/6%, separate island.
- Mid 0/1/2 and Mid 3/5: the same state split by dataset and depth (pairwise DE: mito genes and NEAT1 vs lncRNAs).

## Merge check (2026-11-10, proposals pending Mike)
`scripts/diag/merge_check.R` -> `results/diag/merge_check.csv`: median nCount_RNA of two clusters compared within the same sample
(samples with >= 20 cells in both).
- Tel homeostatic clusters form a depth series within samples: 1 (0.52x of 0, lower in 141/141 samples) < 0 < 8 (1.58x) < 4, 6 (1.9x).
  Tel 1 vs 0: r = 0.977, DE is long genes vs mito / noise genes -> merge candidate with 0_4_6.
  Tel 8 (r = 0.980 with 0) is kept: DE is metallothionein / HSP / HGF genes and it is higher in disease within 4 datasets.
- Tel 5 has lower depth than 3 (0.35x) and 7 (0.47x) in every shared sample, r = 0.955 / 0.958: low-depth cells of both 3 and 7, no single target.
- Tel 3 vs 7 (r = 0.941) differ in region (white matter 23% vs 1%) and homeostatic score: not merged.
- Mid 0 has lower depth than 1 (33/33 samples) and 2 (39/39); 1 and 2 share only 7 samples (dataset split) -> merge 0_1_2.
  Mid 5 deeper than 3 in 91% of 35 samples, r = 0.975 -> merge 3_5.
- Mid 4 has lower depth than 0 and 3 in every sample and mixes both (r = 0.932 / 0.894): no single target.
- Mid 9 / 11 (r = 0.940) share no sample and 9 has heat shock in addition: not merged.

## Final labels, revision (Mike, 2026-11-10); replaces the 2026-11-09 list where they differ
- Merges (`branch_merge`): Tel 0/1/4/6 -> `0_1_4_6` Tel_Homeo_GRM3; Mid 0/1/2 -> `0_1_2` Mid_Homeo_TRPM3; Mid 3/5 -> `3_5` Mid_GFAPhigh_DCLK1.
- Renamed: Tel 7 -> Tel_GFAPhigh_ID3; Tel 8 -> Tel_Stress_MT_HGF; Tel 12 -> Tel_Stress_Striatal_MT;
  Tel 16 -> Tel_Homeo_NonTelLike; Tel 17 -> Tel_Reactive_NonTelLike_SERPINA3; Mid 7 -> Mid_Reactive_ANGPTL4.
- Rejected: new level1 terms LowQuality and RegionMismatch. Tel 10 stays GFAP-high / Tel_GFAPhigh_CLU and Mid 10 stays
  Homeostatic / Mid_Homeo_TelLike; the concerns are in the `flags` column.
- Noise genes: probably added in a MIDAS step (Mike); not followed up. Marker tables are unchanged; do not use these 20 genes for naming.
- `05b_update_annotation.R` writes these decisions and the single-sample / single-dataset flags into the annotation tables;
  then `06_final_labels.R` (rerun 2026-11-10).

## Evidence on merged clusters (2026-11-10)
- `04_evidence_branch.R <branch> 0.5 merged` and `05_plots_evidence.R <branch> 0.5 merged` (new optional third argument: applies
  `branch_merge`) -> `results/<branch>/evidence_res0.5_merged/` (17 clusters in Tel, 10 in Mid). The unmerged `evidence_res0.5/` is kept.
  Run: `./remote.sh bg -T tasks/20261109_astro_eda/20261109_annot_by_region evidence_Tel_res05_merged 'Rscript tasks/20261109_astro_eda/20261109_annot_by_region/scripts/04_evidence_branch.R Tel 0.5 merged && Rscript tasks/20261109_astro_eda/20261109_annot_by_region/scripts/05_plots_evidence.R Tel 0.5 merged'`
- Disease vs Healthy within dataset, p < 0.05 (Wilcoxon, uncorrected). Tel: 0_1_4_6 higher in ASD (0.82 vs 0.65); 3 higher in AD
  (AD_Multi_SA) and MS; 5 higher in MDD and HD; 8 higher in FTLD (0.20 vs 0.01, p = 0.001), MS, HD; 12 higher in AD (PDAD_RNA_NA).
  Mid: 3_5 higher in PD (PD_Multi_NA_1, 0.59 vs 0.32); 6 higher in Drug (0.21 vs 0.04); 9 and 10 are single-sample / few-sample clusters.
  The earlier results for Tel 1 (MDD), Tel 4 and 6 (ALS, FTLD) and Mid 2 and 5 (PD_RNA_Brain) do not appear after merging:
  they reflected shifts between depth-split clusters.
- The 20 noise genes still rank among markers of the low-depth clusters (Tel 5, Mid 4); ignore them.

## Cell label table (Mike, 2026-11-10)
- Labels are not written into the object in `data/`, and no labelled copy is saved (option C). Mike will review the labels by hand.
  Add them after loading the object:
  ```r
  lab <- readRDS("tasks/20261109_astro_eda/20261109_annot_by_region/results/final/cell_labels.rds")
  obj <- AddMetaData(obj, as.data.frame(lab[, -1], row.names = lab$cell))
  ```
- `cell_labels.rds` is the reference copy: cell IDs of MDD_RNA_NC contain literal double quotes and do not survive the CSV round
  trip with fread (10,951 cells lost their match). All 211,802 cells of the candidate object match the RDS.
- Columns: `cell`, `astro_region` (factor Tel, Mid), `global_cluster`, `global_cluster_merged`,
  `region_cluster` (merged res 0.5 cluster with region prefix, e.g. Tel_0_1_4_6, Mid_3_5; 27 levels),
  `region_cluster_unmerged` (res 0.5 cluster with prefix, e.g. Tel_1; 33 levels), `level1` (no prefix, factor in `level1_order`),
  `level2` (region prefix; ordered by region, level1, cluster). Removed: branch_resolution, branch_cluster, branch_cluster_merged.
- Prefixed ids are unique across regions. The evidence tables keep unprefixed ids: strip the text before the first `_`.
- Currently one level2 per region_cluster (27 each); region_cluster is kept in case two clusters later share a level2.
