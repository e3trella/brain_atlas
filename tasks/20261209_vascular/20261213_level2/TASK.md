# Vascular level2: zonation and subtypes of endothelial and mural cells

Subtask of `tasks/20261209_vascular` (read its `CLAUDE.md` for the decisions on cells, datasets and count types). Builds on
`../20261210_annotation` (`vasc_level1`).

## Goal
Recluster the endothelial cells (EC) and the mural cells (Pericyte + SMC) separately and give `vasc_level2` labels along the
arteriovenous axis (arterial, capillary, venous EC; pericyte subtypes; arteriolar SMC), so that later state and disease
comparisons can be made within one vessel segment.

## Inputs
- `../20261210_wnn/results/vascular_wnn.rds`: Vascular WNN object (MIDAS `x_bc` RNA and ATAC), 29,456 cells.
- `../20261210_annotation/results/level1/cell_labels.rds`: `vasc_level1`, same cell order as the object.
- `../20261210_annotation/config.yaml`: `level1_sets`, `contam_sets`, `state_sets` (canonical panel of the vascular task).
- Zonation panel: `zonation_sets` in this subtask's `config.yaml`.

## Decisions
- (Mike, 2026-12-13) Start level2. Level1 is taken as it is in `../20261210_annotation`.
- (Claude, 2026-12-13; to be confirmed by Mike) Two branches: `EC` = Endothelial (14,452 cells); `Mural` = Pericyte + SMC
  (8,190 cells), together because SMC and pericytes form a continuum along arterioles. Doublet_EC_Mural and Contam_* cells are
  left out.
- (Claude, 2026-12-13; to be confirmed by Mike) Each branch is reclustered with the WNN parameters of `../20261210_wnn`
  (HVGs, PCA and LSI recomputed on the branch; cell comparisons on MIDAS `x_bc`, as in the parent rule).
- (Claude, 2026-12-13) Zonation panel from Yang 2022, Garcia 2022 and Vanlandewijck 2018, recalled from memory; SELP and VCAM1
  are not in the venous set because they are also activation genes.
- (Mike, 2026-12-13) `vasc_level2` = vessel position only, assigned per cell from the zonation scores (option b below); dataset-skewed
  and technical clusters are not level2 labels.
- (Claude, 2026-12-13; proposed to Mike, no objection) EC 8 and Mural 7 / 9 -> `Doublet`; EC 1 and Mural 2 (noise-gene clusters)
  -> `LowInfo`; both left out of later analyses. Pericyte 0 / 4 merge check not done yet.
- (Claude, 2026-12-13) Zonation rule (`03_level2_labels.R`, `config.yaml`): scores = AddModuleScore of `EC_arterial`,
  `EC_capillary`, `EC_venous` on the EC branch (`x_bc`). Reference clusters (res 0.8): Arterial 7, Capillary 3, Venous 6. Threshold of
  a segment = 95% quantile of its score in the reference clusters of the other two segments. One segment passed -> `EC_<segment>`;
  none -> `EC_Unassigned`; more than one -> `EC_Mixed`. Mural cells keep `vasc_level1` (Pericyte / SMC). Cells outside the two
  branches (Doublet_EC_Mural, Contam_*) keep their level1 label in the label table. Label names do not follow the
  `C<n>_<Type>_<gene>` cluster naming, because they are not clusters.
- (Mike, 2026-12-13) `EC_Unassigned` stays its own label. Analyses restricted to one vessel segment use the assigned EC
  (EC_Arterial / EC_Capillary / EC_Venous); the per-sample Unassigned share is to be tested later as a candidate disease feature.

## Steps and how to run
```
./remote.sh bg -T tasks/20261209_vascular/20261213_level2 wnn_EC 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261213_level2/scripts/01_wnn_branch.R EC'
./remote.sh bg -T tasks/20261209_vascular/20261213_level2 wnn_Mural 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261213_level2/scripts/01_wnn_branch.R Mural'
./remote.sh bg -T tasks/20261209_vascular/20261213_level2 evidence_EC 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261213_level2/scripts/02_evidence.R EC'
./remote.sh bg -T tasks/20261209_vascular/20261213_level2 evidence_Mural 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261213_level2/scripts/02_evidence.R Mural'
```
- `01_wnn_branch.R <branch>` -> `results/<branch>/<branch>_wnn.rds`, `cell_meta.rds` (meta.data + 2-D embeddings),
  `clusters_by_resolution.csv`, `lsi_depthcor.pdf`, `rna_elbow.pdf`.
- `02_evidence.R <branch>` -> `results/<branch>/evidence/`: `cell_scores.rds`; per resolution `set_scores_res.<r>.csv` (mean
  module score per cluster x set), `composition_res.<r>.csv`, `dataset_pct_res.<r>.csv` (% of each dataset's branch cells per
  cluster), `level1_pct_res.<r>.csv` (vasc_level1 and parent res 1.0 cluster of each cluster), `dotplot_res.<r>.{png,csv}`;
  `markers_res<r>.csv`, `top_markers_res<r>.csv` at `marker_res`; `plots/umap_clusters.png`, `umap_scores.png`, `umap_meta.png`.
- Run times: `01_wnn_branch.R` 3-5 min, `02_evidence.R` about 1 min per branch.
```
./remote.sh bg -T tasks/20261209_vascular/20261213_level2 level2_labels 'OMP_NUM_THREADS=4 Rscript tasks/20261209_vascular/20261213_level2/scripts/03_level2_labels.R'
```
- `03_level2_labels.R` (~2 min) -> `results/level2/`: `cell_labels.rds` (all 29,456 Vascular cells: `cell`, `batch`, `vasc_level1`,
  `branch`, `branch_cluster` (res 0.8), `vasc_level2`, `zonation_pass`, the three zonation scores; the label table for later
  subtasks), `thresholds.csv`, `label_counts.csv`, `zonation_pass_counts.csv`, `label_by_branch_cluster.csv`,
  `zonation_pct_by_dataset.csv`, `cells_per_sample.csv`, `score_scatter.png`, `umap_EC_level2.png`, `dotplot_EC_level2.{png,csv}`.

## Results (2026-12-13, first pass)
- EC: 14,452 cells, 403 samples, 21 datasets; LSI depth r components 1-6: -0.98, 0.82, 0.31, 0.02, -0.09, 0.19. Clusters: res 0.2 -> 5,
  0.3 -> 6, 0.5 -> 8, 0.8 -> 9, 1.0 -> 11. RNA.weight median 0.70.
- Mural: 8,190 cells (Pericyte 6,514, SMC 1,676), 414 samples, 21 datasets; LSI depth r 0.98, -0.79, -0.30, -0.19, 0.11, -0.03.
  Clusters: 5, 6, 6, 10, 12. RNA.weight median 0.66. `lsi_dims` 3:30 kept for both.
- Every cluster has cells from >= 15 datasets, but several are concentrated in a few datasets (`dataset_pct_res.0.8.csv`).

EC, res 0.8 (cells; evidence):
| cluster | cells | reading | evidence |
|---|---|---|---|
| 7 | 759 | Arterial | GJA5, VEGFC, FBLN5, ELN, BMX, EFNB2, DKK2; also PTGS2, CXCL2, ATF3 and HSP high |
| 6 | 1,222 | Venous | TSHZ2, ADGRG6, PLA2G4A, IL1R1, ACKR1, SELE |
| 3 | 1,821 | Capillary | CA4, SLCO1A2, MFSD2A, SLC7A5, TFRC; SEMA3G, CXCL12 (arterial side of the capillary bed) |
| 5 | 1,616 | Capillary + IFN | SLCO1A2, TFRC, MFSD2A, ABCG2, PROM1; IFI44L, MX1; Drug_RNA_NC_1 41% of the cluster |
| 0 | 2,407 | Activated, dataset-skewed | CXCL10, CEBPD, IL32, SOCS3, TIMP1, MT1, ACKR1 (part), ANGPT2; MHC-II and HSP high; 52% of PDAD_RNA_NA, 56% of MS_RNA_FCN, 40% of PD_RNA_Brain EC |
| 4 | 1,772 | Unclear | FLT1, ANGPT2 high; CD1A, ADAMTS9, HIF1A-AS1, AKAP12, MIR222HG; 44% of AD_Multi_CG_1, 35% of PD_RNA_STM EC |
| 2 | 2,138 | Dataset / technical | APOE, APOD, LGALS1, OXPHOS and ribosomal genes; 77% of MS_RNA_CNS, 74% of MDD_RNA_NN, 46% of PTSD_RNA_CNS EC |
| 1 | 2,386 | Noise genes | top markers are the 20 Poisson-like noise genes of `tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc` (HOXB9, CLDN25, CCL11, KRT25, RLN3, ...); median nCount_RNA 880 (others 1,390-5,840) |
| 8 | 331 | EC-pericyte doublet | ABCC9, COL4A3, COL4A4, SLC6A13, SLC19A1, GJC1; Pericyte score 0.19 |

Mural, res 0.8:
| cluster | cells | reading | evidence |
|---|---|---|---|
| 0, 4 | 1,364 + 833 | Pericyte, transport | SLC6A1, SLC6A12, SLC38A11, SLC20A2, SLC19A1, GRM3; 0 is 52% of Drug_RNA_NC_1 and 40% of AD_Multi_CG_1 mural cells, 4 mostly cortical datasets: possibly one type split by dataset (not tested) |
| 1 | 1,086 | Pericyte, ECM | COL4A1, COL4A2, COL4A3, KCNJ8, ABCC9; STC1, ADAMTS4, ADAMTS9, LIF, THBS1 |
| 3 | 1,048 | Pericyte, activated-like | TIMP1, CEBPD, IFITM2/3, LGALS1, CLIC1, DDIT4; 49% of PD_RNA_Brain, 42% of PDAD_RNA_NA, 47% of MS_RNA_FCN mural cells (the same datasets as EC cluster 0) |
| 5 | 763 | SMC (DES) | ACTA2, MYH11, TAGLN, DES, MGP, S100A4, ID4; HSP and IEG high |
| 6 | 661 | SMC (MYOCD) | MYOCD, LMOD1, CASQ2, KCNMA1, SLIT3, PRDM16, ITGA8 |
| 7, 9 | 524 + 377 | EC-mural doublet | Endothelial score 1.28 / 0.87; MFSD2A, ABCB1, CLDN5 (7), FLT1, VWF (9); from parent clusters 12 and 8 (level1 Pericyte) |
| 8 | 475 | Dataset / technical | MT1E, MT2A, IFI27, APOD, ribosomal genes; 55% of MS_RNA_CNS mural cells |
| 2 | 1,059 | Noise genes | same noise genes as EC cluster 1; median nCount_RNA 864 |

Observations:
- Zonation forms clear clusters only at the two ends (arterial EC 7, venous EC 6, SMC 5 / 6). The capillary bed is a continuum: about
  60% of EC (clusters 0, 1, 2, 4) are grouped by a dataset-skewed or technical program, not by position. The EC UMAP has no
  arteriovenous axis outside clusters 6 and 7 (`plots/umap_scores.png`).
- EC 0 and Pericyte 3 come from the same datasets (PDAD_RNA_NA, PD_RNA_Brain, MS_RNA_FCN), so a dataset-level (tissue / protocol) effect
  is likely part of both.
- Two new doublet groups are left after level1: EC 8 and Mural 7 / 9 (1,232 cells).

## vasc_level2 by zonation scores (2026-12-13, first version)
- Thresholds (`thresholds.csv`): Arterial 0.291, Capillary 0.258, Venous 0.378. Own reference cluster passing: Arterial 84.7%,
  Capillary 81.2%, Venous 87.9%. All EC passing: 8.9%, 43.8%, 13.9%.
- Labels: EC_Arterial 792, EC_Capillary 4,968, EC_Venous 1,468, EC_Mixed 505, EC_Unassigned 4,002; Pericyte 4,833, SMC 1,397;
  Doublet 1,232, LowInfo 3,445. Every EC label has cells from 19-21 datasets, no dataset > 23%. Mixed: Capillary+Venous 293,
  Arterial+Capillary 253, Arterial+Venous 95, all three 7.
- The DotPlot by label (`dotplot_EC_level2.png`) shows the expected genes: Arterial GJA5, VEGFC, FBLN5, ELN, BMX; Capillary MFSD2A,
  SLC7A5, TFRC, CA4, SLCO1A2; Venous ACKR1, TSHZ2, ADGRG6, PLA2G4A, IL1R1. Arterial EC also have high HSPA1A and FOS.
- EC_Unassigned (36% of the unflagged EC) comes mostly from EC clusters 4 (70% of the cluster), 0 (46%) and 2 (39%). Its profile is
  weak capillary (SLC7A5, SLC16A1, TFRC at lower levels) with high ANGPT2, FLT1, HSPA1A, ADM, LDHA, HLA-DRB1: most look like capillary
  EC whose capillary genes are lowered by the activated / dataset programs of those clusters. Share per dataset 4-57%, highest in
  AD_Multi_CG_1 (57%), MS_RNA_CNS (47%), MS_RNA_NCS_1 (46%), ALS_Multi_PNAS_1 (46%); lowest in MDD_RNA_NC (18%), ASD_RNA_CNS (16%).
- Within datasets, the median per-sample Unassigned share (samples with >= 20 assigned or unassigned EC) is higher in disease than in
  Healthy in several datasets: Drug 0.33 vs 0.15, ASD 0.24 vs 0.10, PD_RNA_Brain 0.49 vs 0.33, PDAD_RNA_NA PD 0.40 vs 0.25; similar in
  PD_RNA_MN (0.39 vs 0.37) and PDAD AD (0.27 vs 0.25); lower in ALSFTLD (0.29 vs 0.48, 3 Healthy). Descriptive only, not tested.
- Arterial and venous shares differ strongly between datasets (arterial median 0 in PD_RNA_Brain and MDD_RNA_NC, 0.14 in AD_RNA_NC_1 /
  ASD Healthy; venous 0 in MDD_RNA_NC), so segment proportions mainly reflect dissection / dataset and must be compared within dataset.
- The arterial-vs-venous scatter has diagonal stripes made of LowInfo cells (few detected genes give discrete score values).

## Open decisions for Mike
1. Label structure (decided 2026-12-13: b). (a) Cluster-based `vasc_level2` as in the tables above; or (b, Claude's recommendation) `vasc_level2` = position
   only, assigned per cell from the zonation scores (Arterial / Capillary / Venous EC; Pericyte / SMC from level1), with the
   dataset-skewed and technical clusters kept as a separate `vasc_state` / flag column. (b) keeps later disease comparisons within one
   vessel segment and does not mix position with dataset effects; its cost is a score threshold to choose and check.
2. Doublets (EC 8, Mural 7 / 9) and noise-gene clusters (EC 1, Mural 2): label as Doublet / LowInfo and leave out of later analyses?
   (done 2026-12-13, see Decisions)
3. Pericyte transport 0 + 4: merge after a within-sample check (as in the astrocyte merge checks)? (checked 2026-12-13 in
   `../20261213_disease/scripts/03_merge_check.R`: 0 vs 4 gives 0 DE genes (5 samples with >= 10 cells in both, 4 datasets; edgeR
   `~ batch + cluster`, FDR < 0.05, |log2FC| >= 1), while the reference pairs give 521 (0 vs 1, transport vs ECM pericytes) and 386
   (5 vs 6, the two SMC clusters). Claude's reading: 0 and 4 are one transport-pericyte type split by dataset. No label change is
   needed, because both are `Pericyte` in `vasc_level2`. Power is low (5 samples).)
4. EC_Unassigned (4,002 cells): (a) keep it as its own label, or (b) assign each Unassigned cell to the segment whose score is
   closest to its threshold. (decided 2026-12-13: a)
