# Two-level astrocyte annotation without the Huntington and Alcohol datasets

Subtask of `tasks/20261109_astro_eda`. Repeats the workflow of `../20261109_annot_by_region` (read its TASK.md for the
methods, label vocabulary and Mike's earlier decisions) on the candidate object after the exclusion below.

## Goal
Recluster and annotate the astrocytes after removing the datasets HD_RNA_NC and Alcohol_RNA_HMG_1, with the corrected
cell metadata, and give two-level labels (`level1` / `level2`) confirmed by Mike.

## Inputs
- `data/processed/Atlas_20260721/output/wnn/pure_astro/candidate_pure_astro_wnn_seurat.rds` (read-only, 211,802 cells)
- `data/processed/Atlas_20260721/output/wnn/pure_astro/candidate_pure_astro_wnn_seurat.cell_meta_20261113.rds`: corrected
  meta.data (built in `../20261112_abundance`; now 48 columns, same cells and order as `../results/cell_meta.rds`)
- `../20261109_annot_by_region/results/final/cell_labels.rds`: previous labels, carried as reference columns
  `prev_level1`, `prev_level2`, `prev_region_cluster`

## Decisions
- (Mike, 2026-11-30) The object's meta.data has errors and is replaced as a whole by the corrected table
  (`obj@meta.data <- as.data.frame(cm[, -1], row.names = cm$cell)[colnames(obj), ]`) before any subsetting.
- (Mike, 2026-12-01; replaces the DISEASE-based exclusion of 2026-11-30) The whole datasets of the Huntington and Alcohol
  samples are excluded, Healthy samples included (`exclude_dataset`): HD_RNA_NC (8,526 cells / 27 samples: Huntington 5,935 / 17,
  Healthy 2,591 / 10) and Alcohol_RNA_HMG_1 (2,148 / 6: Alcohol 343 / 2, Healthy 1,805 / 4). 10,674 cells excluded, 201,128 remain.
  Tel is reclustered once more; resolution 0.5 (Mike).
- (2026-11-30, superseded) The first run excluded only cells with `DISEASE %in% c("Huntington", "Alcohol")` (6,278 cells, Tel
  147,852 cells). Its outputs in `results/Tel/` were overwritten by the rerun; its log is `logs/wnn_Tel.log`. In that run the
  Healthy HD_RNA_NC striatum formed res 0.5 cluster 12, which mixed previous Tel_Homeo_Striatal and Tel_Reactive_Striatal_CHI3L1.
- (Claude, 2026-11-30) Branches from the corrected `REGION_L1`: Pallium, Subpallium, Choroid plexus -> `Tel`;
  Mesencephalon -> `Mid`. This is the same split as `RL_2` Cerebrum / Brainstem in `../20261109_annot_by_region`
  (checked in `../20261112_abundance`). Group columns use `REGION_L1-3` instead of `RL_3` / `SUB_REGION_PRECISE`.
- (Claude, 2026-11-30) All excluded cells are in Tel (Pallium, Subpallium). The Mid branch keeps the same 57,672 cells
  as before, so only Tel is reclustered; Mid labels are taken over from `../20261109_annot_by_region`.
  `01_wnn_branch.R Mid` can be run if Mike wants Mid redone with the corrected metadata as well.
- WNN, clustering and evidence parameters are the same as in `../20261109_annot_by_region` (`config.yaml`).
- Markers in the 20 Poisson(1)-like noise genes (`noise_genes` in config) are flagged in `rna_markers.csv` and left out
  of the top-marker and consistency tables.

## Steps
1. `00_inspect_meta.R`: summary of the corrected metadata (does not load the object).
2. `01_wnn_branch.R <Tel|Mid>` (bg): load object, replace meta.data, exclude, subset branch, WNN, UMAP, clustering at all
   candidate resolutions -> `results/<branch>/astro_<branch>_wnn.rds`, `cell_meta.rds`, DepthCor plot.
3. `02_plots_clustering.R`: UMAPs per resolution, transitions between resolutions, branch clusters vs previous `level2`
   and datasets, `clusters_by_resolution.csv` -> choice of resolution.
4. `03_evidence_branch.R <branch> <res> [merged]` (bg) and `04_plots_evidence.R <branch> <res> [merged]`
   -> `results/<branch>/evidence_res<res>[_merged]/`.
5. After Mike's decisions: annotation table and cell-level labels.

## How to run
```
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/00_inspect_meta.R'
./remote.sh bg -T tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc wnn_Tel_excl_dataset 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/01_wnn_branch.R Tel'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/02_plots_clustering.R'
./remote.sh bg -T tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc evidence_Tel_res05 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/03_evidence_branch.R Tel 0.5 && Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/04_plots_evidence.R Tel 0.5'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/05_draft_annotation.R Tel 0.5'
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/06_umap.R Tel 0.5'
```
`06_umap.R` -> `results/Tel/plots/06_umap_res0.5.png`, `06_umap_prev_level2.png`, `06_umap_res0.5_vs_prev_level2.png`,
`06_umap_res0.5_split.png` (one panel per cluster). Labels sit in the densest bin of each group, not at the median.
```
./remote.sh run 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/07_umap_joint.R 0.5'
```
`07_umap_joint.R` (Mike, 2026-12-01: Tel and Mid in one UMAP) -> `results/joint/plots/07_umap_joint_res0.5.png` (region, previous level1,
Tel clusters, Mid clusters) and `07_umap_joint_res0.5_split.png` (one panel per branch cluster). 201,128 cells (Tel 143,456, Mid 57,672)
on the global `wnn.umap` of the candidate object (from `../results/cell_meta.rds`). That embedding was computed with all 211,802 cells;
the excluded datasets are only left out of the plot. Mid clusters are res 0.5 (unmerged) of `../20261109_annot_by_region`.
`05_draft_annotation.R` builds the draft table from the evidence: draft `level1` / `level2` = previous label with most cells,
`nearest` cluster by correlation, top 8 markers (noise genes excluded), flags (single dataset > 80%, single sample > 50%, mixed
previous labels); `final_level1` / `final_level2` start as the draft. It refuses to overwrite the table unless its last argument is `overwrite`.

## Tel branch WNN, dataset exclusion (2026-12-01)
- Excluded cells: Pallium 4,951, Subpallium 5,723; none in Mid. Tel: 143,456 cells, 350 samples.
- LSI components 1 and 2 correlate with depth (|r| = 0.98, 0.85), components 3-6 |r| <= 0.30: `lsi_dims` 3:30 kept.
- Clusters per resolution: 0.2 -> 11, 0.3 -> 14, 0.5 -> 18, 0.8 -> 24, 1.0 -> 27. Resolution 0.5 (Mike).
- Log: `logs/wnn_Tel_excl_dataset.log`; plots, evidence and draft table: `logs/evidence_Tel_res05_excl_dataset.log`.

## Res 0.5 compared with the previous labels (2026-12-01)
`results/Tel/plots/04_prev_label_and_dataset_wsnn_res.0.5.png`, `results/Tel/evidence_res0.5/annotation_Tel_res0.5.csv`.
- 14 of 18 clusters have >= 80% of their cells from one previous `level2`. Previous Tel_Homeo_GRM3 = new 0, 1, 6 and part of 2.
- The previous striatal labels came from HD_RNA_NC and are gone (Tel_Homeo_Striatal 107 cells, Tel_Reactive_Striatal_CHI3L1 4 cells left).
  Tel_Stress_Striatal_MT (PDAD_RNA_NA) remains as cluster 9.
- Changed relative to the previous annotation:
  - Cluster 2 (14,526 cells, 204 samples) = 58% previous Tel_Homeo_GRM3 + 37% Tel_Stress_MT_HGF; it holds 92% of the remaining
    Tel_Stress_MT_HGF cells, so that label has no cluster of its own at res 0.5. Against cluster 0 it is higher in GFAP, CHI3L1, AQP4,
    MT1G/MT1E, HSPA1A, HSPB1, CRYAB, NEAT1, TPD52L1 (r = 0.989); homeostatic score is a little lower than 0 / 6, metallothionein score
    a little higher. At res 0.8 the Tel_Stress_MT_HGF part separates as cluster 8 (7,511 cells, 69% Tel_Stress_MT_HGF).
  - Cluster 7 (9,147) = 67% Tel_GFAPhigh_ID3 + 22% Tel_Homeo_GRM3.
  - Cluster 13 (926) = 70% Tel_Stress_HSP + 26% Tel_GFAPhigh_ID3.
  - Tel_GFAPhigh_CLU is split: 54% in cluster 5 (with Tel_GFAPhigh_lowUMI) and 40% in cluster 14 (98% AD_RNA_NC_1).
- Contamination: cluster 8 Neuron 25% (previous NeuronSignal), cluster 11 Oligo 69% (previous OligoSignal).
- Single-sample clusters: 12 (12_078_chronic_active_MS_lesion_edge 76%), 16 (NIH06 91%), 17 (NIH03 94%).

## Label review with literature markers (2026-12-01; proposals pending Mike)
Scripts: `08_pseudobulk.R 0.5` (bg; per sample x branch cluster sums of counts, expm1(data), expressing cells ->
`results/joint/pb_sample_cluster_res0.5.rds`), `09_marker_check.R 0.5` -> `results/joint/marker_check/`, `diag/label_review.R`,
`diag/label_review_2.R`. Labels checked: Tel draft (`annotation_Tel_res0.5.csv`), Mid final labels of `../20261109_annot_by_region` (res 0.5, unmerged).

Literature (`lit_sets` in config.yaml). PMC pages are behind a bot check and Europe PMC / NCBI BioC failed for several papers, so only
these were read (text and figure legends): Hodge 2019 Nature, Schirmer 2019 Nature, Serrano-Pozo 2024 Nat Neurosci, Smajic 2022 Brain,
Kamath 2022 Nat Neurosci, Habib 2020 Nat Neurosci (partly from a model summary). Not read, PDFs requested from Mike (`refs/`):
Siletti 2023 Science, Sadick 2022 Neuron, Escartin 2021 Nat Neurosci, Absinta 2021 Nature, Leng 2022 Nat Neurosci,
Velmeshev 2019 Science, Green 2024 Nature.

Tel vs Mid genes (`tel_vs_mid_genes.csv`). No dataset contains both regions, so region and dataset are confounded. A region marker must
separate the regions across datasets (mean in every dataset of one region above the mean in every dataset of the other),
|log2FC| >= 1 and >= 30% of cells in the higher region; snATAC-only cells left out. 45 Tel and 160 Mid markers.
- Tel: WIF1, RERG, LHX2, ADGRV1, TMEM132C, EPHA6, EMX2, EMX2OS, FOXG1, GABRA2, GRM3, PDE3B, TMEM132B, ARHGAP24, LRRTM4.
- Mid: ITPRID1, CRNDE, CPXM2, LGR6, LUZP2, GRIK3, STK32A, LINC01088, KIAA1217, TSHZ2, SEMA3E, RGS6, TNC, KCND2, GRID2, SLC6A11, KCNJ16.
  CD1A and PHOX2B top the list but are dataset-wide features of PD_RNA_MN / Drug_RNA_NC_1 (2026-11-09 review); not usable.
  Several Mid genes (TNC, LINC01088, GRID2) are also high in Tel GFAP-high clusters, so part of the Tel / Mid difference resembles
  the protoplasmic / fibrous difference.
- Region identity per cluster (`region_identity_by_cluster.csv`, mean % of cells expressing the region markers): Tel 16 / 17 have
  Mid-marker levels of Mid clusters (0.59 / 0.53; Mid 0.53-0.81; other Tel <= 0.48), ADGRV1 54% / 49% (other Tel 71-100%), LHX2 3%.
  Mid 10 has Tel-marker level 0.80 (other Mid <= 0.44).

Merge check (`merge_check_pairs.csv`): pairs with r >= 0.93 or the same level2; paired limma-voom within the samples with >= 20 cells in
both clusters (~ sample + cluster), genes with FDR < 0.05 and |log2FC| >= 1; depth = median per-sample ratio of mean nCount_RNA.
- Merge proposals:
  - Tel 0, 1, 2, 6: 2-7 DE genes between 0, 2, 6 (30-67 shared samples); 1 vs 0: 3 genes; 1 vs 2: 38 genes, all higher in 1 and ambient /
    depth related (NRGN, SYT1, NRXN3). Depth series within samples: 1 (0.5x of 0) < 0 < 2 (1.7x) < 6 (2.0x). Same pattern as the earlier merge 0_1_4_6.
    The previous Tel_Stress_MT_HGF cells are now mostly in cluster 2; 0 vs 2 differ in only SLC26A3 and RASGEF1B within samples, and the higher
    MT / HGF detection in 2 is also seen in the deeper cluster 6. The MT_HGF difference is between samples (and depth), not between cells of one sample.
    The earlier FTLD result for Tel_Stress_MT_HGF (`../20261112_abundance`) should be re-read with this in mind.
  - Tel 4 + 5: 27 DE genes, all higher in 5 and ambient neuronal or mitochondrial (SYT1, SNAP25, MT-ND1); 5 has 0.33x the depth of 4
    (79 shared samples, 13 datasets). 5 vs 7: 53 genes, 5 higher in the Tel 4 genes CD44, TNC, AQP1, LINC01088. 5 = low-depth cells of 4.
  - Mid 0, 1, 2 and Mid 3, 5: confirmed (12-65 genes; dataset-wide PHOX2B / CD1A / OMP and mitochondrial genes).
  - Mid 9 and 11 (HSP + IEG, single-sample clusters of two datasets, no shared sample): cannot be tested; a shared level2 is possible.
- Keep separate: Tel 3 vs 0 / 2 / 6 (58-66 genes, all higher in 3: CD44, SERPINA3, CHI3L1, SOCS3); Tel 7 vs 2 / 6 (230-278 genes:
  ID3, SLC38A1, DCLK1, TNC vs WIF1, GRM3); Tel 4 vs 7 (137: SERPINA3, C3, CP, CD44 vs GRM3, SLC1A2); Tel 13 vs 0 (162: HSP / IEG);
  Mid 0 vs 4 (113); Mid 0 vs 8 (667: TH, SLC6A3, SLC18A2 in 8).
- Not testable (<= 4 shared samples): Tel 4 vs 10, Tel 13 vs 2 / 6, Tel 2 vs 9.

Labels that do not fit (proposals):
- Tel 15 `Tel_GFAPhigh_lowUMI`: profile is homeostatic, not GFAP-high (GRM3 31%, ID3 1%, CD44 22%, TNC 10%; vs Tel 5 higher in GRM3, PDE3B,
  ARHGAP24, MERTK); 90% ALS_Multi_PNAS_1 (multiome); top markers are long nuclear transcripts (MALAT1, PNISR, LUC7L3, ARGLU1). Not lowest depth.
- Tel 10 `Tel_GFAPhigh_TRPM3`: GFAP-high profile fits (GFAP 99%, CD44 76%, TNC 89%), but TRPM3 is expressed in 78-100% of almost all clusters
  and Habib 2020 lists it as a GFAP-low gene. 85% snATAC-only cells (predicted RNA). Name gene wrong; cluster may be modality-driven.
- Tel 14 `Tel_GFAPhigh_CLU`: CLU is in 85-100% of most clusters. Its only specific genes are HOXC5 (91% vs <= 8%), HOXB6, GPR50.
  HOX genes are not expected in forebrain astrocytes; 98% AD_RNA_NC_1 (10% of that dataset's astrocytes; HOXC5 in 12% of the dataset).
  Probably a dataset / sample artefact.
- Mid 7 `Mid_Reactive_ANGPTL4`: ANGPTL4 is higher in Mid 6 (96%) than in Mid 7 (83%) and is high in Tel 3 / 9; no gene is specific to Mid 7.
  Profile: CHI3L1 72%, CD44 76%, MT2A 87%, HILPDA 52%.
- Tel 9 `Tel_Stress_Striatal_MT`: the only striatal dataset left is PDAD_RNA_NA (88% of the cluster); region and state cannot be separated.
  Specific genes MT1H, APOC1, S100A1 and OXPHOS / ribosomal-complex genes (ATP5F1E, NDUFB3, ATP5PF).
- NeuronSignal / OligoSignal (Tel 8, Tel 11, Mid 8): Mid 8 expresses TH 43% and SLC6A3 47% (dopaminergic neuron genes), Tel 11 MBP 80%.
  These look like doublets / ambient RNA rather than astrocyte states.
- Tel 4 `Tel_GFAPhigh_CD44`: GFAP 99%, CD44 94%, TNC 89%, SERPINA3 46%, C3 34%; 24% cerebral white matter. Schirmer 2019 uses CD44 / GFAP for
  white-matter (fibrous) astrocytes, Serrano-Pozo 2024 uses the same genes for reactive astrocytes; the markers cannot separate fibrous from reactive.
- Consistent with the literature: Tel 0 / 1 / 2 / 6 (Serrano-Pozo astH0, Schirmer GM: SLC1A2, GPC5, GRM3, GJA1), Tel 3 (astTinf / Habib DAA:
  CHI3L1, OSMR, SOCS3, SERPINA3), Tel 7 (Hodge interlaminar / Habib GFAP-high: ID3, GFAP, AQP4, SLC38A1), Tel 12 / 17 and Mid 6 (CD44, SERPINA3,
  CHI3L1; Smajic CD44-high), Tel 13 / Mid 9 / Mid 11 (HSP, IEG), Mid 12 (cilia genes CFAP54).

## Final labels, first version (Mike, 2026-12-02: apply the review proposals; for Mike's check)
Decisions in `config.yaml` (`branch_merge`, `final_labels`, `level1_order`, `dotplot_genes`). Resolution 0.5 in both branches.
- Merges: Tel 0/1/2/6 -> `0_1_2_6`, Tel 4/5 -> `4_5`; Mid `0_1_2`, `3_5` as before. Mid 9 and 11 keep separate clusters with one level2.
- level1 `NeuronSignal` / `OligoSignal` replaced by `Doublet` (Tel 8, Tel 11, Mid 8).
- Name gene rule: >= 30% of the label's cells and more than in the other labels of the same level1 and the branch's main homeostatic
  label (`diag/name_genes.R`). Renamed: Tel 3 CHI3L1 -> HGF; Tel 12 Reactive_CD44 -> Reactive_ANXA1; Tel 10 TRPM3 -> STK32A;
  Tel 14 CLU -> HOXC5; Tel 15 GFAPhigh_lowUMI -> Homeo_AHNAK; Mid 0_1_2 TRPM3 -> ITPRID1; Mid 3_5 DCLK1 -> CPAMD8;
  Mid 7 ANGPTL4 -> CRYAB; Mid 8 -> Mid_Doublet_DANeuron.
- Kept although the rule is only partly met: Tel_GFAPhigh_CD44 (CD44 68%: above Tel_GFAPhigh_ID3 41% and homeostatic, below the
  reactive labels and Tel_GFAPhigh_STK32A 76%); Tel_GFAPhigh_ID3 (ID3 38%: above homeostatic 2-17%, not above other GFAP-high labels;
  no gene separates it positively from the other GFAP-high labels, it is GFAP-high with homeostatic genes retained, GRM3 49%);
  Mid_Reactive_CRYAB (CRYAB 61%, higher in Mid_Stress_HSP_IEG 74%).
- 24 region clusters, 23 level2 labels, 6 level1 labels; 201,128 cells.
- Scripts: `10_label_markers.R` (label-level markers -> `results/final/label_markers.csv`, `label_avg_pct_<branch>.rds`),
  `11_final_labels.R` (-> `results/final/cell_labels.rds`, `cell_labels.csv.gz` for viewing, `label_counts.csv`, UMAPs `plots/umap_<branch>_<level>.png`),
  `12_dotplot.R` (-> `plots/dotplot_<branch>.{png,pdf}`, `dotplot_gene_support.csv`). DotPlot values come from the pseudobulk
  sums and use Seurat DotPlot definitions; the object is not loaded.
- Observations from the DotPlots: AHNAK / ARGLU1 / KNOP1 are also high in Tel_Doublet_Oligo (both mostly ALS_Multi_PNAS_1 multiome), which supports
  a dataset / technical origin of Tel_Homeo_AHNAK; Tel_Reactive_ANXA1 (MS lesion edge) also has high HSP genes; PLP1 is detected in 54% of
  Tel_Reactive_NonTelLike_SERPINA3 (hippocampal sample NIH03); Mid_Homeo_lowUMI has no positive marker (defined by low depth).
- Run: `./remote.sh run 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/10_label_markers.R'`, then `11_final_labels.R`, `12_dotplot.R`.

## Tel-Mid label similarity (2026-12-02; Mike asked which Tel and Mid labels resemble each other)
- Method (`13_tel_mid_similarity.R`, parameters `sim_*` in config): sample x label pseudobulk (>= 20 cells), logCPM; each label's
  within-sample log2FC against its region's main homeostatic label (Tel_Homeo_GRM3 / Mid_Homeo_ITPRID1), averaged within dataset and then
  across datasets. No sample has both regions, so this removes region identity and dataset effects from the comparison. Pairs are compared by
  Pearson r over genes with |log2FC| >= 1 in either label, plus overlap of the top 50 up genes. Unrelated pairs give r around 0 to 0.2.
  Tel_Reactive_NonTelLike_SERPINA3 has no sample with >= 20 cells of both it and Tel_Homeo_GRM3 and is not assessed.
- Matching pairs: Tel_Reactive_HGF ~ Mid_Reactive_SERPINA3 (r 0.85, 28/50 shared top genes: CCL2, SERPINA3, GBP2, SOCS3, CHI3L1, ...);
  Tel_GFAPhigh_ID3 / Tel_GFAPhigh_CD44 ~ Mid_GFAPhigh_CPAMD8 (r 0.78 / 0.76; CPAMD8, SLC38A1, ADAMTSL3, CCDC85A, APLNR, CP);
  Mid_Reactive_CRYAB is closest to Mid_Reactive_SERPINA3 (0.78), then Tel_Reactive_HGF (0.62); Tel_Doublet_Neuron ~ Mid_Doublet_DANeuron (0.46,
  positive control). Tel_GFAPhigh_CD44 vs Tel_GFAPhigh_ID3 within Tel: r 0.91.
- Weak or none: Tel_Reactive_ANXA1 (best 0.44, Mid_Reactive_SERPINA3; GBP1/2, ANXA1 shared), Tel_Stress_HSP vs Mid_Stress_HSP_IEG (0.23;
  HSP vs IEG programs), Tel_Stress_Striatal_MT, Tel_GFAPhigh_STK32A (0.35), Tel_GFAPhigh_HOXC5, Tel_Homeo_AHNAK, Tel_Doublet_Oligo, Mid_Ependymal.
- Mid_Homeo_lowUMI correlates with the neuron doublet labels (0.49 with Tel_Doublet_Neuron, 0.66 with Mid_Doublet_DANeuron; KCNIP4, MEG3, NRXN3
  up), consistent with a larger ambient neuronal fraction in low-UMI cells.
- Region shift (`region_shift.csv`; Tel minus Mid identity genes of `09_marker_check.R`, 1 = full switch): Mid_Homeo_TelLike +1.22 (WIF1,
  RERG, LHX2, EMX2, GRM3 up), Tel_Homeo_NonTelLike -1.14 (TSHZ2, LUZP2, LGR6, ITPRID1 up; 1 sample): each is a full switch to the other
  region's homeostatic profile. Tel GFAP-high labels move partly toward Mid (CD44 -0.58, STK32A -0.79), through TNC, TSHZ2, LINC01088,
  RASL12, SRPX, STK32A; FOXG1/LHX2/EMX2 do not change. Part of the Tel-vs-Mid list is therefore a GFAP-high / fibrous-like program that is
  the default state of Mid astrocytes, not positional identity.
- Outputs: `results/final/tel_mid_similarity/` (`label_pair_similarity.csv`, `region_shift.csv`, `label_log2fc_vs_ref.rds`, heatmap png/pdf).
- Run: `./remote.sh run 'Rscript tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/13_tel_mid_similarity.R'`.
- Tel_Reactive_NonTelLike_SERPINA3 (`scripts/diag/serpina3_alt_ref.R`, printed only): 731 of its 779 cells are NIH03 (AD_Multi_SA), which has 1
  Tel_Homeo_GRM3 cell. With the GFAP-high labels as reference (NIH03 has 163 Tel_GFAPhigh_CD44 cells), its closest label is Mid_Reactive_SERPINA3,
  but weakly (r 0.33, 4 shared top genes; one sample). This reference also lowers the control pair Tel_Reactive_HGF ~ Mid_Reactive_SERPINA3
  from 0.85 to 0.47, because Tel_GFAPhigh_CD44 already carries part of the reactive program. Percent of cells matches Mid_Reactive_SERPINA3
  closely (SERPINA3 93 vs 86, CHI3L1 91/95, CCL2 54/49, GBP2 59/49, OSMR 74/82, CD44 100/96, TNC 99/96, VIM 17/11), unlike Tel_Reactive_HGF
  (CD44 63, TNC 25, GBP2 16); these cross-dataset percentages include dataset effects. Positional genes in NIH03: the SERPINA3 cells are at Mid
  levels for FOXG1, LHX2, WIF1 and above Tel for LUZP2, TSHZ2, SLC6A11; NIH03's Tel_GFAPhigh_CD44 cells are between Tel and Mid.
  Working reading: a SERPINA3 reactive state of non-Tel-identity astrocytes, closest to Mid_Reactive_SERPINA3; the region annotation of
  NIH03 / AD_Multi_SA should be checked.

## Note on the reference task
- `../20261109_annot_by_region/scripts/04_evidence_branch.R` section 6 takes the top markers with
  `top[, head(gene, 5), by = cluster]$gene`, which is NULL (data.table names that column `V1`). Its `dot_expression.csv`
  therefore holds only the 88 gene set genes, and `08_dotplot_top_markers.png` shows only top markers that happen to be gene
  set genes. Fixed here; the reference task is not changed.
