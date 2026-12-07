# Slingshot trajectories of microglia subtypes C1, C2, C3, C6, C7

## Goal
Infer lineages and pseudotime with slingshot for 5 microglia subtypes (`mg_level3`): C1_Homeo_CX3CR1,
C2_Lipid_GPNMB, C3_Inflam_TMEM163, C6_Stress_HSP, C7_Inflam_IL1B, starting from C1, on two embeddings: the wnn.umap
of the full object and a wnn.umap recomputed on these cells only. Then genes along pseudotime with tradeSeq.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only)
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`
  (read-only): corrected metadata; replaces `obj@meta.data` (`01_rewnn.R` checks that its `cell` column equals
  `colnames(obj)`).

## Method
- Cells: `mg_level3` in the 5 clusters; removed `DISEASE` Huntington and Alcohol (and `C11_IRF4_striatum`, not among
  the 5 anyway). All modalities kept, including snATAC-only cells (RNA MIDAS-predicted).
- `01_rewnn.R`: takes the full-object `wnn.umap` of the kept cells, and recomputes WNN on them with the parameters of
  `code/notebooks/02_wnn_seurat.r`: RNA NormalizeData / 3,000 HVG / ScaleData / PCA 50, dims 1:30; ATAC TF-IDF /
  FindTopFeatures q5 / SVD 50, LSI components 1:30 minus those with |r| > 0.5 with nCount_ATAC; FindMultiModalNeighbors
  (k.nn 20, prune.SNN 0.05); RunUMAP on the weighted kNN. Clusters are not recomputed.
- `02_slingshot.R`: on each 2-D UMAP, `slingshot(clusterLabels = mg_level3, start.clus = C1_Homeo_CX3CR1)`, no end
  clusters, `approx_points` 150. Pseudotime is the arc length along the principal curve in UMAP units, so values are
  not comparable between embeddings. Lineages of the two embeddings are compared by Spearman correlation of
  pseudotime on shared cells.
- `03_plots.R`: plots from the outputs of 01 and 02.
- `04_tradeseq.R`: tradeSeq on the lineages of each embedding in `tradeseq_embeddings` (wnn_umap, rewnn_umap),
  separately; outputs suffixed with the embedding. Cells with a positive weight on a lineage, at most 5,000 per
  cluster (C6, C7 complete). `fitGAM` (negative binomial GAM, `nknots` 6, no covariates) on the RNA counts of the 3,000
  HVGs of `01`; offsets are log library sizes over all genes. Pseudotime of every cell on every lineage with the
  slingshot curve weights as cell weights. Tests (Wald, `l2fc` 0, BH per p-value column):
  - `associationTest(lineages = TRUE, inverse = "generalized")`: expression changes along pseudotime, overall and
    per lineage
  - `startVsEndTest(lineages = TRUE)`: start vs end of each lineage
  - `diffEndTest`: different expression at the ends of the two lineages
  - `patternTest`: different expression pattern along the two lineages
- `05_tradeseq_plots.R`: plots from the outputs of 04 per embedding, and agreement of `associationTest` between the
  embeddings for every pair of lineages (Spearman correlation of the Wald statistic, overlap of the top 50 genes).
- `06_check_tradeseq_na.R`: diagnosis of the NA p-values of the first tradeSeq run (rank of the coefficient
  covariance, comparison of matrix inverses for `associationTest`), on `tradeseq_sce_wnn_umap.rds`.

## Outputs (`results/`)
- `embeddings.rds`: cell table (cluster, metadata, WNN weights of the recomputed WNN), both UMAPs, recomputed PCA and
  LSI, LSI dims used, LSI depth correlation, HVGs (01)
- `slingshot.rds`: slingshot objects per embedding; `pseudotime.csv.gz`: pseudotime and curve weight per cell,
  embedding and lineage (NA pseudotime: cell not on the lineage) (02)
- `tables/lineages.csv`, `tables/cluster_median_pseudotime.csv`, `tables/lineage_agreement.csv` (02)
- `plots/` (03), per embedding: `00` covariates, `01` clusters + MST + curves, `02` pseudotime per lineage, `03`
  pseudotime by cluster, `04` / `05` per-sample median pseudotime by DISEASE / DATASET
- Per embedding `<emb>`: `tradeseq_sce_<emb>.rds` fitted models; `tables/tradeseq_cells_<emb>.csv` cells used;
  `tables/tradeseq_<emb>_{association,start_vs_end,diff_end,pattern}.csv` test results (04)
- `plots/06_<emb>_tradeseq_association_heatmap.png`: smoothed expression of the top association genes per lineage;
  `plots/07_<emb>_*`, `08_<emb>_*`: smoothers of the top diffEndTest / patternTest genes;
  `tables/tradeseq_association_agreement.csv` (05)
- `tables/tradeseq_inverse_check.csv`: `associationTest` with each matrix inverse on the wnn_umap fit (06)

## How to run
slingshot is installed only in R 4.4.3 (rig), not in the default R 4.5.3, so all scripts use `/opt/R/4.4.3/bin/Rscript`.
```
./remote.sh bg -T tasks/20261113_micro_eda/20261129_slingshot rewnn 'OMP_NUM_THREADS=16 /opt/R/4.4.3/bin/Rscript tasks/20261113_micro_eda/20261129_slingshot/scripts/01_rewnn.R'
./remote.sh bg -T tasks/20261113_micro_eda/20261129_slingshot slingshot '/opt/R/4.4.3/bin/Rscript tasks/20261113_micro_eda/20261129_slingshot/scripts/02_slingshot.R'
./remote.sh run '/opt/R/4.4.3/bin/Rscript tasks/20261113_micro_eda/20261129_slingshot/scripts/03_plots.R'
./remote.sh bg -T tasks/20261113_micro_eda/20261129_slingshot tradeseq 'OMP_NUM_THREADS=1 /opt/R/4.4.3/bin/Rscript tasks/20261113_micro_eda/20261129_slingshot/scripts/04_tradeseq.R'
./remote.sh run '/opt/R/4.4.3/bin/Rscript tasks/20261113_micro_eda/20261129_slingshot/scripts/05_tradeseq_plots.R'
```
`01` and `04` load the object; the others read only `results/`. `04` runs `fitGAM` in 16 forked workers, so
`OMP_NUM_THREADS=1` avoids oversubscription.

## Decisions
- 2026-11-29 (Mike): 5 clusters C1, C2, C3, C6, C7; exclude Huntington, Alcohol, C11_IRF4_striatum; corrected metadata
  replaces `obj@meta.data`.
- 2026-11-29 (Mike): Two embeddings: full-object wnn.umap (as in the legacy `code/scripts/11_slingshot_pure_imm_wnn.R`)
  and WNN recomputed on the 5-cluster subset. Start C1_Homeo_CX3CR1, no end clusters. All kept cells, including
  snATAC-only.
- 2026-11-29 (Mike): Genes along pseudotime to be added with tradeSeq (1.20.0, installed in R 4.4.3 by Mike).
- 2026-11-29: The recomputed ATAC assay is a plain Assay (no peak ranges), which TF-IDF and SVD do not need.
- 2026-11-30 (Mike): Recomputed WNN uses LSI 3, 5:30. Correlation with nCount_ATAC of LSI 1-5: 0.98, 0.68, -0.01,
  -0.55, 0.07, so 1, 2 and 4 are dropped (the full-object notebook used 3:30).
- 2026-11-30 (Mike): tradeSeq on the wnn_umap lineages (L1 C1 > C2 > C3 > C6, L2 C1 > C2 > C7); 3,000 HVGs of the
  subset; at most 5,000 cells per cluster; no DATASET covariate, so the results include dataset effects
  (Drug_RNA_NC_1 is 57% of C1 and 85% of C7).
- 2026-11-30: `nknots` 6 (tradeSeq default) without `evaluateK`; `l2fc` 0 (tradeSeq default), so with about 20,000
  cells small changes are significant and genes are ranked by Wald statistic.
- 2026-11-30 (Mike): `associationTest` with `inverse = "generalized"` for all genes, because the default Cholesky
  inverse gives NA for half of them (see Findings). The degrees of freedom are not corrected for the rank deficiency;
  genes are ranked by Wald statistic. The other three tests have no `inverse` argument and keep their defaults.
- 2026-11-30 (Mike): the wnn_umap lineages are not plausible; C1 > C2 > C3 > C7 and C1 > C2 > C3 > C6 (the
  rewnn_umap lineages) are. tradeSeq repeated on rewnn_umap with the same settings; wnn_umap kept for comparison.
  Caveat: rewnn_umap L2 has the pseudotime jump at the bend of the curve (see Findings, slingshot).
- 2026-11-30 (Mike): the unsuffixed outputs of the first wnn_umap run (`tradeseq_sce.rds`, `tables/tradeseq_*.csv`,
  `plots/06`-`08_tradeseq_*.png`) deleted after `cmp` confirmed the fit and tables equal the `_wnn_umap` ones.

## Findings (2026-11-30, slingshot, 63,931 cells)
- Recomputed WNN: median RNA weight 0.71-0.92 (C6, C7 about 0.9), so the new UMAP follows RNA.
- Lineages differ in where C7 branches off:
  - wnn_umap: L1 C1 > C2 > C3 > C6; L2 C1 > C2 > C7. C2 and C3 overlap on this UMAP and their centres are close.
  - rewnn_umap: L1 C1 > C2 > C3 > C6; L2 C1 > C2 > C3 > C7.
  - Spearman correlation of pseudotime between the embeddings 0.83-0.94; the shared C1 > C2 part dominates.
- rewnn_umap L2: pseudotime jumps from about 10 to 15 at UMAP_1 of about -1.3 (plot 02), where the curve bends
  sharply and cells on either side project to distant parts of it. A projection artefact, not a biological change.
- Dataset confounding: Drug_RNA_NC_1 (ventral midbrain) is 57% of C1 and 85% of C7, but 4-13% of C2, C3, C6. On
  rewnn_umap, C1 splits into a Drug_RNA_NC_1 / ventral midbrain lobe (pseudotime start) and the other datasets. Drug
  samples therefore have the lowest median pseudotime on L1 (plot 04), and C7, the end of L2, is mostly one dataset.

## Findings (2026-11-30, tradeSeq first run, default `inverse = "Chol"`)
- `fitGAM`: 22,298 cells, 3,000 genes, 4.7 min, all converged; 1,700-2,700 cells per lineage per knot interval.
- The coefficient covariance (13 x 13) has rank 12 for every gene: one combination of the lineage-2 spline
  coefficients has zero variance (`scripts/06_check_tradeseq_na.R`). The Cholesky inverse therefore fails for many
  genes, and `associationTest` gives NA for 1,499 genes overall (L1 1,453, L2 87), among them GPNMB, APOE, HSPA1A.
  `startVsEndTest` and `diffEndTest` have no NA, `patternTest` 2.
- `associationTest(inverse = "generalized")` (Moore-Penrose pseudo-inverse) gives values for all genes; on the genes
  where Chol works, Spearman correlation of the Wald statistic with Chol is 0.96 (overall, L1, L2). `inverse =
  "eigen"` still gives 200 NA per lineage and correlates less (0.88-0.93). In tradeSeq 1.20 only `associationTest`
  takes `inverse` (`tables/tradeseq_inverse_check.csv`).

## Findings (2026-11-30, tradeSeq wnn_umap, `associationTest` with generalized inverse)
- Genes with padj < 0.05 (of 3,000): association 2,504 (L1 2,411, L2 2,301), start vs end 1,908, diff end 2,026,
  pattern 2,276. With `l2fc` 0 and about 20,000 cells most HVGs are significant; the ranking by Wald statistic is
  what matters. `startVsEndTest`, `diffEndTest`, `patternTest` are identical to the first run (same fit), and the
  per-embedding rerun reproduces the first-run tables exactly.
- Plot `06_wnn_umap` (top 50 association genes per lineage):
  - Decreasing along both lineages (high in C1): P2RY12, CX3CR1, SORL1, FRMD4A, SYNDIG1, NAV3, CACNB4, GRID2.
  - End of L1 (C6) only: heat-shock / chaperone genes HSP90AA1, HSPH1, HSPB1, HSPA1A, DNAJB1, DNAJA4, DNAJB6, BAG3,
    and HIF1A, NAMPT, P4HA1, CD83, UBC.
  - Middle of L1 (C2 / C3 region): APOE, FTL, FTH1, FKBP5, ACSL1, MYO1E.
  - End of L2 (C7) only: BACH1, TGFBR1, RUNX1, IL1RAP, IL4R, TLR2, HAMP, SLC2A5, CHST11, ID2, FLT1, PPARD, SLC2A3.
  - Rising towards the end of both lineages: SPP1, NEAT1, SLC11A1, SAT1, CTSB.
- C7 is 85% Drug_RNA_NC_1 and the fit has no dataset covariate, so the L2-end genes cannot be separated from
  dataset effects here.

## Findings (2026-11-30, tradeSeq rewnn_umap, same settings)
- 22,298 cells (same numbers per cluster), all 3,000 genes converged, knots 0.09, 5.64, 9.52, 13.28, 15.59, 18.5.
  padj < 0.05: association 2,540 (L1 2,382, L2 2,484), start vs end 2,107, diff end 1,978, pattern 2,377.
- Pseudotime ranges per cluster (cells with weight > 0.5): L1 C1 0-6, C2 6-9, C3 9-13, C6 13-16; L2 C1 0-6, C2 6-10,
  C3 11-15, C7 15-18. No empty pseudotime range: the jump in plot 02 separates C3 cells on either side of the bend
  in UMAP, but the cluster order along L2 is preserved.
- The "shared" C1 > C2 > C3 part is not the same cells in the two lineages: on rewnn_umap the L1 curve runs through
  the lower and the L2 curve through the upper part of C2 / C3, so lineages already differ in C2 (e.g. FTL peaks at
  pseudotime 10 on L2 and 14 on L1). `patternTest` therefore also reflects differences within C2 / C3.
- Agreement with wnn_umap (`tables/tradeseq_association_agreement.csv`): Wald statistics of L1 vs L1 Spearman 0.98,
  top-50 overlap 43; L2 vs L2 0.96, overlap 38 (cross pairs 0.83-0.87, overlap 12-19). The genes changing along each
  lineage hardly depend on the embedding, even though L2 now passes through C3.
- Plot `06_rewnn_umap`: the same modules as on wnn_umap (C1 homeostatic genes decreasing; L1 end heat-shock genes,
  now also HSPA1B, HSPA6, SERPINH1, CHORDC1; L2 end BACH1, CHST11, RUNX1, IL1RAP, IL4R, TGFBR1, TLR2, HAMP, SLC2A5,
  ID2, FLT1, PPARD, SLC2A3). New among the top genes: L2 end ALOX5, MARCHF1, DENND3, PAG1, EML4, SIPA1L2, PRKCA,
  KCNQ3, ST6GALNAC3, IPCEF1; L1 late (C3 / C6 transition) GNA13, REL, PADI2, MYO1E, CD83. APOE and NHSL1 peak
  transiently in the middle of L2 (C2).
- TMEM163 (C3 marker): on L1 peaks at the C3 part (pseudotime about 12) and falls in C6; on L2 rises through C3 and
  stays high in C7.
- Top `diffEndTest` genes (C6 end vs C7 end): HSP90AA1, HSPH1, HSPA1A, KCNQ3, P4HA1, PTGES3, CHST11, SLC1A3, SPP1.
