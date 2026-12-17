# Disease-associated cells of the oligodendrocyte lineage (Fig5 candidate)

## Goal
Find subpopulations of the oligodendrocyte lineage (OPC, COP, Oligodendrocyte) that are associated with disease, with
enough evidence to serve as a Fig5 result and as partners for the microglia states in Fig6. A subpopulation is called
disease-associated when it meets these criteria (framework agreed with Mike, 2026-12-11):
1. Abundance: sccomp `~ DISEASE + (1 | DATASET)` against Healthy samples of the same datasets, and the direction holds when
   each dataset is left out in turn.
2. Within-sample identity: its marker program is found with measured counts between cells of the same samples (not a
   dataset or sample effect of the MIDAS reconstruction).
3. Correspondence with published disease-associated oligodendrocyte states, giving markers that can be used for
   immunofluorescence.
4. Not a technical group: not one dataset or one sample, not a doublet / ambient-RNA cluster, not only HSP / IEG genes.

## Inputs
- `data/metadata/cell_annotations_consensus95.csv.gz`: `supercluster_consensus` in `Oligodendrocyte precursor` (124,401
  cells), `Committed oligodendrocyte precursor` (61,633), `Oligodendrocyte` (756,037); same cell order as the MIDAS h5ad files.
- MIDAS `x_bc`: `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad` (integer, 13,821 genes),
  `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad` (binary, 93,724 peaks).
- Measured RNA: `data/processed/Atlas_20260721/merged_rna.h5ad` (sample-level comparisons only).
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet 1, `Enrollment == Y`, joined by `batch`.
- Earlier results used for comparison: `tasks/20261127_atlas_grope/20261206_oligo_pb_de` (pseudobulk DE of all
  Oligodendrocytes per dataset), `tasks/20261127_atlas_grope` (oligodendrocyte-lineage ATAC).

## Decisions
- (Claude, 2026-12-13) Datasets HD_RNA_NC and Alcohol_RNA_HMG_1 are excluded as whole datasets, as in the astrocyte and
  vascular tasks. Confirmed by Mike (2026-12-13): HD is not kept. Mike also asked Claude to run this task on its own.
- (Claude, 2026-12-13) Count types as in `tasks/20261209_vascular`: comparisons between cells (clustering, markers,
  cell scores) use MIDAS `x_bc`; comparisons between samples, and the within-sample marker check, use measured counts.
- (Claude, 2026-12-13) Subsample: at most 600 lineage cells per sample, drawn uniformly within the sample (244,858 cells
  expected). The within-sample proportions of lineage classes and states are kept in expectation, so state proportions
  per sample can be read from the subsample.
- (Claude, 2026-12-13) WNN parameters as in `tasks/20261209_vascular/20261210_wnn`; `n.start` 5 instead of 10 for time.

- (Claude, 2026-12-13) Annotation at WNN resolution 1.0 (27 clusters), mapping in `config.yaml` `labels`: 18 OPC / COP /
  Oligo states named after their top x_bc markers, 4 doublet clusters (neuron, astrocyte, 2 microglia) and 2 LowInfo clusters
  (low depth, MALAT1 / mitochondrial / scattered off-lineage genes). Doublet and LowInfo cells are not counted in the
  composition tests. Resolution 0.5 merges Oligo_LRP2 into the RBFOX1 / SLC5A11 group; 1.0 separates it.
- (Claude, 2026-12-13) sccomp tests: states within OPC and within Oligo, and OPC / COP / Oligo within the lineage. COP is one
  cluster of 835 cells: most cells called COP by `supercluster_consensus` fall into LowInfo or Oligo clusters, so COP results
  carry little information.
- (Claude, 2026-12-14) Age sensitivity (`04b`): in PD_Multi_NA_1 the Healthy median age is 27 vs 81 in PD.
- (Claude, 2026-12-14) `06_state_de.R` part A: one model per focus state x DATASET (a single ~400-column model did not finish
  in 20 h; rewritten in a side session approved by Mike). Fixed a sign error of the state labels (logFC of the 2026-12-14 07:57
  outputs were flipped); part B moved to `06b_disease_by_set.R`.

### Final annotation (2026-12-16)
Mike (2026-12-16): many ol_level2 labels differ too little in their markers and should be merged (example: Oligo_PLP1hi,
Oligo_SLC5A11, Oligo_ST18); check all clusters across resolutions and take the sccomp results into account. LowInfo_1 and
LowInfo_2 become one label, Oligo_lowfeature, which is counted in sccomp; doublets are not. Markers must differ in the
fraction of expressing cells (pct_diff), not only in AUC / logFC.
- (Claude) Evidence (`results/merge_eval/`): cluster tree across resolutions 0.2-1.0 (`cluster_tree.csv`); pairwise
  presto markers between clusters of the same class (`10_merge_eval.R`), marker = AUC >= 0.7, logFC >= 0.5, pct_in >= 20,
  pct_diff >= 20 points. Without depth control the counts follow RNA depth (PLP1hi vs ST18 0 / 829, depth ratio 2^-2.7):
  the deeper cluster detects more genes in more cells. `10b_merge_depth.R` therefore thins the counts of the deeper cluster
  of each pair to the depth distribution of the shallower one; all merge decisions use these depth-matched counts, read
  together with the identity of the marker genes (mitochondrial, MIDAS artifact genes such as HOXB9 / KCNA6 / CCL11, and
  abundant short transcripts count as technical), the cluster tree and the first-round sccomp directions.
- Merges (`final_labels` in config.yaml; `cell_labels.csv.gz` keeps the cluster label in `cluster_label`):
  - Oligo_lowfeature = LowInfo_1 + LowInfo_2 + Oligo_DST + Oligo_PLP1hi. DST vs lowfeature 1 / 0 markers. PLP1hi: ~1,000
    genes per cell like the LowInfo clusters (other Oligo >= 1,750); its markers against every cluster are abundant short
    transcripts (PLP1 CRYAB FTL TUBA1A ACTB S100B), i.e. a low-complexity profile. Not merged with SLC5A11 / ST18 as first
    suggested: depth-matched it differs from them (32 / 14 and 74 / 41) more than from lowfeature (12 / 16).
  - Oligo_OPALIN = OPALIN + PCDH9 (0 / 1; PCDH9's extra genes are XIST and MIDAS artifact genes; both down in disease).
  - Oligo_CRYAB = CRYAB + HSP (13 / 5; HSP lies inside the CRYAB cluster at res 0.5 and 0.8, 64 % one snATAC dataset;
    both up).
  - Oligo_RBFOX1 = RBFOX1 + ST18 + SLC5A11 (ST18-RBFOX1 11 / 21, one cluster at res 0.8, both -0.56 in sccomp;
    SLC5A11-ST18 11 / 5 with mitochondrial / abundant genes on the SLC5A11 side).
  - OPC = LHFPL3 + SOX5 + PDZD2 (LHFPL3 vs SOX5 23 / 0, LHFPL3 side = MIDAS artifact genes; PDZD2 = nuclear speckle
    transcripts, 89 % one dataset).
  - OPC_RALYL -> Doublet_OPC_Oligo (PDGFRA in 85 %, VCAN 98 %, MOG 88 %, PLP1 100 % of cells; highest depth of the lineage).
- Kept: Oligo_LRP2, Oligo_GLUL, Oligo_IFN, Oligo_ERBB4, COP, OPC_ATRNL1, OPC_HSP, OPC_APOD. Check of the final labels
  (`pairwise_de_depthmatched_final.csv`): every pair keeps markers on at least one side. Oligo_LRP2 vs Oligo_RBFOX1 8 / 1
  (CHORDC1 LUCAT1 SLC38A2 PTGES3 FKBP5 BCL2 ZBTB16), as large as Oligo_CRYAB vs Oligo_OPALIN (10 / 0), and opposite
  sccomp directions, so it is kept. Caveat: FKBP5 / SLC38A2 / ZBTB16 belong to the global disease program and were not
  higher within samples in measured counts (Results 3); its within-sample identity rests on LRP2 / LUCAT1 / ABCA6 / SORL1.
  Comparisons with Oligo_lowfeature are matched down to ~1,000 UMI and have little power.
- Structure after depth matching: mature Oligo form an OPALIN branch (OPALIN LAMA2 FCHSD2 PLXDC2) and an RBFOX1 branch
  (RBFOX1 RASGRF1 DPYSL5 ACTN2); within each, a stress-high state (CRYAB; LRP2) rises in disease and the rest falls.
- (Claude, 2026-12-16; approved by Mike) sccomp speed: the first run took 20.6 h for 27 main + 79 LODO fits, run one
  after another; each fit used 1-2 of the 16 cores (pathfinder with 2 threads, generated quantities single-threaded).
  `04_sccomp.R` now runs the independent fits in parallel (`workers` 8 x `cores_per_fit` 2, own draws directory per fit;
  same seed and settings, so the results do not depend on it) and runs LODO only in comparisons with >= 3 datasets
  (`lodo_min_datasets`; with 2 datasets a LODO refit rests on one dataset). The first run on the merged labels
  (sequential) was stopped after ~35 fits.
- Results sections below that name the cluster labels (Oligo_ST18, Oligo_PLP1hi, ...) refer to the first annotation.

## Steps and how to run
```
./remote.sh run 'Rscript tasks/20261213_oligo_disease/scripts/00_inspect.R'     # cells per sample / dataset, printed only
./remote.sh bg -T tasks/20261213_oligo_disease wnn 'OMP_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/01_wnn.R'
./remote.sh bg -T tasks/20261213_oligo_disease evidence 'OMP_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/02_evidence.R'
./remote.sh run 'Rscript tasks/20261213_oligo_disease/scripts/02b_screen.R'
./remote.sh run 'Rscript tasks/20261213_oligo_disease/scripts/03_labels.R'
./remote.sh bg -T tasks/20261213_oligo_disease sccomp 'OMP_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/04_sccomp.R'   # ~20 h with LODO
./remote.sh bg -T tasks/20261213_oligo_disease sccomp_age 'OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/04b_sccomp_age.R'
./remote.sh bg -T tasks/20261213_oligo_disease pb_state 'Rscript tasks/20261213_oligo_disease/scripts/05_pb_state.R'
./remote.sh bg -T tasks/20261213_oligo_disease state_de 'OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/06_state_de.R'
./remote.sh bg -T tasks/20261213_oligo_disease disease_by_set 'OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 Rscript tasks/20261213_oligo_disease/scripts/06b_disease_by_set.R'
./remote.sh bg -T tasks/20261213_oligo_disease chromvar 'OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/07_chromvar.R'
./remote.sh run 'Rscript tasks/20261213_oligo_disease/scripts/07b_chromvar_strat.R'
./remote.sh run 'Rscript tasks/20261213_oligo_disease/scripts/08_fig5.R'
./remote.sh bg -T tasks/20261213_oligo_disease marker_dotplot 'OMP_NUM_THREADS=8 Rscript tasks/20261213_oligo_disease/scripts/09_marker_dotplot.R'   # first annotation
./remote.sh bg -T tasks/20261213_oligo_disease merge_eval 'OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/10_merge_eval.R'
./remote.sh bg -T tasks/20261213_oligo_disease merge_depth 'OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/10b_merge_depth.R'
./remote.sh bg -T tasks/20261213_oligo_disease merge_final 'OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 Rscript tasks/20261213_oligo_disease/scripts/10b_merge_depth.R final'   # after 03_labels.R
./remote.sh bg -T tasks/20261213_oligo_disease final_dotplot 'OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 Rscript tasks/20261213_oligo_disease/scripts/11_final_dotplot.R'
./remote.sh bg -T tasks/20261213_oligo_disease sccomp_merged 'OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 Rscript tasks/20261213_oligo_disease/scripts/04_sccomp.R'   # final labels -> results/sccomp_merged, 1.6 h
./remote.sh run 'Rscript tasks/20261213_oligo_disease/scripts/diag_sccomp_merged.R'   # printed summary of sccomp_merged with LODO
```
- Since 2026-12-16 `03_labels.R` writes the final labels; `05`-`08` were run on the first annotation and are not rerun yet.
- `01_wnn.R` -> `results/oligo_wnn.qs2` (Seurat object), `results/cell_meta.rds` (meta.data + 2D embeddings),
  `results/subsample_cells.csv.gz`, `results/clusters_by_resolution.csv`, `results/rna_elbow.pdf`, `results/lsi_depthcor.pdf`.
- `02_evidence.R` -> `results/evidence/` (composition, markers, set-gene expression per cluster; UMAPs), `results/cell_scores.rds`.
  `02b_screen.R` -> `results/evidence/screen_*` (per-dataset disease / Healthy ratios of cluster proportions; descriptive).
- `03_labels.R` -> `results/labels/cell_labels.csv.gz`, `label_summary.csv`.
- `04_sccomp.R` -> `results/sccomp/{comparisons,sccomp_results,sccomp_lodo,counts_used}.csv`; `04b` -> `sccomp_age_adjusted.csv`.
- `05_pb_state.R` -> `results/measured/pb_state.rds` (x_bc and measured pseudobulk per sample x state).
- `06_state_de.R` -> `results/measured/stateDE_*` (focus state vs other Oligo within samples); `06b` -> `diseaseDE_*`.
- `07_chromvar.R` -> `results/chromvar/` (motif deviations in cells with measured ATAC; focus state vs other Oligo within samples).

## Results on the final labels (Claude, 2026-12-16)
sccomp on the final labels (`results/sccomp_merged/`): 27 main + 70 LODO fits in 1.6 h (07:58-09:34), max rhat 1.08
(OPC_APOD AnyDisease, not significant), all others <= 1.06. LODO runs for effects with FDR < 0.05 in comparisons with
>= 3 datasets. Note: sccomp's c_FDR is a cumulative Bayesian FDR, so it can be < 0.05 while the 95% interval includes 0
(e.g. Oligo_GLUL AD, LODO 0 / 5); call an effect robust only if the interval excludes 0 and LODO keeps it.

| label | AnyDisease (95% CI) | LODO sig. | FDR < 0.05 up | FDR < 0.05 down | first round |
|---|---|---|---|---|---|
| Oligo_LRP2 | +0.63 (0.41, 0.82) | 18/18 | PD +1.16, AD +1.02, FTLD +0.73 | ASD -0.54 | +0.70 |
| Oligo_CRYAB | +0.39 (0.24, 0.54) | 18/18 | FTLD, AD, PD, MS, ALS | - | +0.48 (+ HSP +0.36) |
| Oligo_ERBB4 | +0.19 (0.03, 0.35) | 14/18 | ASD, MS, AD, FTLD | - | +0.35 |
| Oligo_OPALIN | -0.42 (-0.56, -0.29) | 18/18 | - | FTLD, MS, PD, ALS | -0.50 (+ PCDH9 -0.17) |
| Oligo_RBFOX1 | -0.24 (-0.37, -0.11) | 17/18 | - | FTLD, AD, ALS, PD | -0.56 / ST18 -0.56 / SLC5A11 -0.04 |
| Oligo_IFN | -0.50 (-0.73, -0.18) | 17/18 | - | AD, PD | -0.45 |
| Oligo_lowfeature | -0.16 (-0.30, -0.03) | 15/18 | ASD +0.65 | AD -1.07, PD -0.32 | (not in model) |
| OPC_ATRNL1 | +0.67 (0.38, 0.95) | 18/18 | Drug, AD | - | +0.51 |
| OPC_HSP | -1.05 (-1.52, -0.59) | 17/18 | - | PD | -0.54 |
| OPC (merged) | +0.37 (0.08, 0.67) | 17/18 | AD | MS | - |

- The conclusions of the first round hold after the merge: in AD / PD / FTLD the RBFOX1 branch shifts to LRP2 and the
  OPALIN branch to CRYAB. CRYAB is the broadest (5 diseases, including MS and ALS); LRP2 is the largest (PD, AD, FTLD).
  RBFOX1 is weaker than before because the merged SLC5A11 cells did not change.
- Oligo_lowfeature falls strongly in AD (-1.07, LODO 5 / 5). Its share depends on library quality per dataset, and in a
  compositional model its fall raises every other state, so the AD effects of the other Oligo states should be checked
  with lowfeature left out.
- ASD (one dataset) goes against the other diseases (lowfeature up, LRP2 down).
- Lineage: Oligo share is up in AD (+0.31) and MS (+0.34) and down in ASD (-0.49); no AnyDisease change.

## Results (Claude, 2026-12-14)
Effects are sccomp logit fold changes, disease vs Healthy of the same datasets, `~ DISEASE + (1 | DATASET)`.
"LODO" = the refit without each dataset in turn keeps the sign (and FDR < 0.05 where stated).

1. Composition (`results/sccomp/`). In the neurodegenerative diseases the Oligo state landscape shifts from OPALIN+ /
   RBFOX1+ / ST18+ states towards Oligo_LRP2 and Oligo_CRYAB; no change in MDD, ASD or Drug.
   - Oligo_LRP2 up: AnyDisease 0.70 (17 / 17 LODO FDR < 0.05), AD 1.11 (5 datasets, 5 / 5 LODO), PD 1.71 (5, 5 / 5; still
     significant without PD_Multi_NA_1), FTLD 1.02 (2), ALS 0.35 (weak), MS -0.34.
   - Oligo_CRYAB up: AnyDisease 0.48 (17 / 17), AD 0.60, PD 0.61, FTLD 1.02, ALS 0.43, MS 0.73.
   - Oligo_OPALIN down: AnyDisease -0.50 (17 / 17), FTLD -1.25, MS -1.02, PD -0.44, ALS -0.41; AD -0.24 (FDR 0.06).
   - Oligo_RBFOX1 and Oligo_ST18 down in all neurodegenerative diseases (AnyDisease -0.56 each, 17 / 17). Caution: these are
     the two Oligo clusters with the highest RNA depth (median 9,300-11,100 UMI), so lower sample quality in disease could
     contribute; Oligo_LRP2 (6,300) and Oligo_CRYAB (3,200) are not at the depth extremes.
   - OPC: only small or dataset-specific changes (OPC_ATRNL1 up AnyDisease 0.51, mostly Drug; OPC_APOD and OPC_PDZD2 are
     single-dataset states). No robust disease-associated OPC state.
2. Age (`sccomp_age_adjusted.csv`). With `age10` in the model the disease effects are unchanged (AnyDisease: LRP2 0.73,
   CRYAB 0.48, OPALIN -0.53; PD LRP2 1.46, FTLD 0.96, AD 1.10); the MS decrease of LRP2 disappears. Oligo_LRP2 also rises
   with age (0.47 per 10 years), i.e. an age-associated state that is further expanded in neurodegeneration.
   PD caveat: Oligo_LRP2 reaches a median 46 % of Oligo in PD_Multi_NA_1 PD (Healthy median age 27 vs 81), rises in
   PD_RNA_Brain (age matched), but barely changes in PD_RNA_MN (substantia nigra, age matched).
3. Within-sample identity in measured counts (`results/measured/stateDE_*`, one model per dataset). Of the top 50 x_bc
   markers, the fraction up with FDR < 0.05 in measured counts: Oligo_CRYAB 62 % (19 datasets), Oligo_OPALIN 44 % (16),
   Oligo_LRP2 30 % (10). x_bc vs measured logFC correlation per dataset: median 0.74 / 0.52 / 0.37.
   - Oligo_CRYAB: QDPR, LAMP2, CD9, GPRC5B, CRYAB, plus a stress / inflammatory program within samples: NFKBIA (13 / 17
     datasets), SLC38A2 (17 / 19), B2M (13 / 19), AZGP1 (11 / 16), DDIT4, TSC22D3, SGK1, CLU. SERPINA3 / C4B (DOL markers)
     are too sparse to test (<= 3 datasets).
   - Oligo_LRP2: LRP2, LUCAT1, CPXM2, TOX3, ABCA6, SORL1 up; OPALIN, LAMA2, FRY down. Not a stress state: FKBP5, SLC38A2,
     NFKBIA are not higher than in the other Oligo cells of the same samples. (Its high cluster mean of FKBP5 in x_bc came
     from its cells being mostly from disease samples.)
4. The shared disease program of all Oligodendrocytes (`20261206_oligo_pb_de`: FKBP5, KLF15, PDK4, SLC38A2, NFKBIA,
   AZGP1 up, OPALIN down) is NOT explained by the state composition (`diseaseDE_set_summary.csv`): removing Oligo_LRP2 and
   Oligo_CRYAB, or testing within one state (Oligo_PCDH9, Oligo_SLC5A11, Oligo_CRYAB), keeps the disease logFC
   (slope on all-Oligo logFC 0.74-1.03, r 0.94-0.99; AD_Multi_SA, ALSFTLD_RNA_CNS FTLD, PD_Multi_NA_1). It is a shift of all
   Oligo states; its genes are glucocorticoid / integrated-stress-response targets, compatible with agonal state or
   terminal illness, so it is reported as a second, global layer and not as a disease-associated subpopulation.
5. Motif accessibility in measured ATAC (`07_chromvar.R`, `07b_chromvar_strat.R`; 40,238 Oligo cells of 109 samples with
   measured ATAC; JASPAR2022 CORE vertebrates, 841 motifs; JASPAR2022 cache re-installed by Mike, 2026-12-15).
   Within samples, Oligo_LRP2 cells have more ATAC fragments than the other Oligo cells (median log2 ratio 0.38) and
   Oligo_CRYAB fewer (-0.42), and Oligo_LRP2 has higher deviations for almost all motifs (605 / 841 up, also within depth
   quintiles). Motifs are therefore compared within depth quintiles and centred on each sample's median over motifs.
   - Oligo_LRP2 (44 samples, 4 datasets): NRF2 / small-MAF (MAF::NFE2 FDR 7e-4, MAFG::NFE2L1, Nfe2l2), SOX10, ZEB1 up,
     positive in each of the 4 datasets; bHLH E-box motifs (BHLHE22, NHLH1, ASCL1, OLIG2) relatively down. NR3C1 not
     different after centring (FDR 0.85), in line with RNA: not a glucocorticoid state. The NRF2 motif fits LUCAT1, an
     NRF2-induced lncRNA and a top marker of the state (antioxidant / oxidative-stress response).
   - Oligo_CRYAB (87 samples, 5 datasets): IRF4, IRF2, STAT1::STAT2 and AP-1 (FOS::JUN, JUNB) up; SOX10, ZEB1, NRF2 / MAF
     down; IRF4 / IRF2 up and SOX10 down in each of the 5 datasets. Fits the NFKBIA / B2M program in RNA (inflammatory,
     interferon-primed). GC-rich promoter motifs (EGR, KLF, SP, ZBTB14) are also up; with the lower depth of these cells a
     promoter-bias component cannot be excluded for those.
   - Oligo_OPALIN (70 samples): AP-1, NFI (NFIB, NFIX) and bHLH up.
   - Limits: 4-5 datasets with measured ATAC (AD_Multi_CG_1, AD_Multi_SA, ALS_Multi_PNAS_1, PD_Multi_NA_1, Health_ATAC_CNS);
     chromVAR deviations are relative to the other Oligo cells, not a test of disease vs Healthy.

Assessment for Fig5 (criteria in Goal):
- Main: Oligo_LRP2 and Oligo_CRYAB expansion with OPALIN+ / RBFOX1+ loss in AD, PD, FTLD (criterion 1 met with LODO and
  age adjustment; 2 met; 4 met: > 270 samples, 21 datasets, not doublet / LowInfo, not HSP / IEG only). Criterion 3 is
  partial: Oligo_CRYAB carries NFKBIA / B2M / CD9 / stress genes (reactive), but the mouse DOL markers SERPINA3 / C4B are not
  measurable here.
- Supplementary: the global shift of all Oligo (point 4); OPC states; RBFOX1 / ST18 losses with the depth caveat.
- Not supported: an IFN oligodendrocyte state (Oligo_IFN is 74 % one MS sample); a disease-associated OPC state.
- Figure draft: `results/figures/fig5_oligo_a_umap.png`, `fig5_oligo_bcd.{png,pdf}`, `fig5_oligo_e_chromvar.png` (`08_fig5.R`).
- Working labels for the text: Oligo_LRP2 = NRF2-associated (LRP2+ LUCAT1+) oligodendrocytes; Oligo_CRYAB = reactive
  (CRYAB+ QDPR+, IRF / AP-1 accessible, NFKBIA / B2M) oligodendrocytes.

## Data (2026-12-13, `00_inspect.R`)
- 942,071 lineage cells in 499 samples (OPC 124,401, COP 61,633, Oligo 756,037). Lineage cells per sample: median 1,410
  (IQR 605-2,688); 377 samples have >= 600.
- Few lineage cells: COVID_RNA_CNS COVID-19 (median 26; choroid plexus), MDD_RNA_NN (median 37-112), MDD_RNA_NC (median
  260-274, few Oligodendrocytes), ASD_RNA_CNS (419-568).
