# C3_Inflam_TMEM163: disease vs Healthy DE genes within each dataset

## Goal
Differentially expressed genes of `C3_Inflam_TMEM163` cells between each disease group and Healthy, computed separately
within each `DATASET`, so that no comparison mixes datasets.

Two runs with the same cells, samples and method, differing only in the RNA counts:
- **Measured RNA (main result)**: measured snRNA counts from `merged_rna.h5ad`, in `results/measured_rna/`
- Seurat counts (first run): `counts` layer of the Seurat object, in `results/`. This layer is not the measured counts
  (see Findings), so this run is kept only for comparison.

## Input
- `data/processed/Atlas_20260721/merged_rna.h5ad` (read-only): measured snRNA counts (incl. RNA of Multiome samples),
  1,970,270 cells x 13,821 genes, integer counts in `X` (CSR), `obs` = `barcode`, `batch`; cell names as in the
  metadata column `cell`. `uns/mask_<batch>` (0/1 per gene) = gene present in that sample's original object; absent
  genes were filled with 0 (`code/src/r/utils.r`, `align_rna_features`).
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): RNA `counts` layer
  (first run only)
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (read-only):
  corrected metadata that replaces `obj@meta.data` (the object's own metadata has errors); source of the C3 cells and
  sample annotation in both runs

## Method
- Cells: `DISEASE` Huntington / Alcohol, `mg_level3 == C11_IRF4_striatum` and snATAC-only cells removed; C3 cells kept
  (16,738: 14,424 snRNA, 2,314 Multiome).
- `07_pseudobulk_measured.R` (measured run): reads the C3 cells from the metadata, their rows of the h5ad (`rhdf5`), and
  sums the counts per sample (`batch`) = pseudobulk; also the cells with count > 0 per sample and gene. Gene masks are
  ignored. Same output format as `01_pseudobulk.R`.
- `01_pseudobulk.R` (first run): the same from the Seurat object, after checking that it has the same cells in the same
  order as the metadata and replacing `obj@meta.data`.
- `02_edger.R [subfolder]`: per dataset, samples with >= `min_cells_per_sample` (10) C3 cells; a disease group is tested
  only if it and Healthy of the same dataset each have >= `min_samples_per_group` (3) such samples. One edgeR model per
  dataset (`~ group`, Healthy as reference; `filterByExpr`, TMM, `glmQLFit(robust = TRUE)`), quasi-likelihood F-test of
  each disease vs Healthy. The sample is the unit of replication. FDR = Benjamini-Hochberg within each comparison.
- `03_plots.R [subfolder]`: plots from the tables of 02.
- `08_compare_runs.R`: per-sample and per-gene total counts and DE results of the two runs.
- Checks only: `04_inspect_h5ad.py` (h5ad structure), `05_match_h5ad.py` (C3 cells found in the h5ad, masks per
  dataset, per-cell totals), `06_check_masks.py` (mask vs detected genes in one batch per dataset),
  `09_check_de_masks.R` (kept samples with mask 0 for each DE gene of the measured run). 05 and 06 read
  `results/c3_cells.csv` (C3 cells after the Huntington / Alcohol exclusion, all modalities), which was written by a
  one-off `Rscript -e` command on 2026-12-09.

## Outputs
`results/measured_rna/` (measured run) and `results/` (first run) have the same files:
- `pseudobulk.rds`: list of `counts` and `detected` (genes x samples) and `samples` (one row per sample)
- `tables/samples.csv`: per sample: dataset, group, sex, age, region, C3 cells, median nCount_RNA, `kept` (>= 10 cells);
  the measured run also has `median_measured_counts`
- `tables/design.csv`: per dataset x group: samples, samples kept, cells, sex, age, regions, `status` (tested or why not)
- `tables/de/<DATASET>__<disease>_vs_Healthy.csv`: all tested genes, sorted by p: `logFC` (log2, disease / Healthy),
  `logCPM`, `F`, `PValue`, `FDR`, `pct_disease` / `pct_healthy` (% of C3 cells with count > 0 in the kept samples)
- `tables/de_all.csv.gz`: all comparisons in one table
- `tables/de_summary.csv`: per comparison: samples, cells, genes tested, genes with FDR < 0.05, up / down genes with
  FDR < 0.05 and |log2FC| >= 0.5, top 10 up and down genes
- `plots/01_volcano.png`, `plots/02_de_counts.png`, `plots/03_logfc_heatmap.png` (genes DE in >= 2 comparisons; only
  made if there are >= 2 such genes, so in neither run), `plots/04_pvalue_hist.png`

Only in `results/measured_rna/`:
- `tables/compare_with_seurat_counts.csv`: per comparison: genes tested in each run, Pearson correlation of logFC,
  DE genes in each run and in both
- `tables/compare_gene_totals.csv`: per gene: total counts of the kept C3 cells in each source, log2 ratio
- `tables/de_genes_mask0.csv`: per DE gene: kept samples with mask 0 in the disease group and in Healthy
- `plots/05_logfc_seurat_vs_measured.png`: logFC of the two runs per comparison

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda/20261209_c3_disease_de pseudobulk_measured 'OMP_NUM_THREADS=4 Rscript tasks/20261113_micro_eda/20261209_c3_disease_de/scripts/07_pseudobulk_measured.R'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_c3_disease_de/scripts/02_edger.R measured_rna > tasks/20261113_micro_eda/20261209_c3_disease_de/logs/edger_measured.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_c3_disease_de/scripts/03_plots.R measured_rna > tasks/20261113_micro_eda/20261209_c3_disease_de/logs/plots_measured.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_c3_disease_de/scripts/08_compare_runs.R > tasks/20261113_micro_eda/20261209_c3_disease_de/logs/compare_runs.log 2>&1'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261209_c3_disease_de/scripts/09_check_de_masks.R > tasks/20261113_micro_eda/20261209_c3_disease_de/logs/check_de_masks.log 2>&1'
```
First run (Seurat counts): `01_pseudobulk.R` (loads the full object, minutes), then `02_edger.R` and `03_plots.R`
without argument. `07_pseudobulk_measured.R` reads 16,738 rows of the h5ad (about 2 minutes); the others take seconds.

## Decisions
- 2026-12-09 (Mike): corrected metadata replaces `obj@meta.data`; exclude Huntington, Alcohol and C11_IRF4_striatum.
- 2026-12-09: pseudobulk per sample with edgeR, not a cell-level Wilcoxon test: cells of one sample are not independent,
  and cell-level tests give small p-values for differences that are not consistent across samples. DESeq2 is not
  installed; edgeR quasi-likelihood is suited to small numbers of samples.
- 2026-12-09: snATAC-only cells excluded (no measured RNA). They are only in Health_ATAC_CNS, which has no disease
  samples, so no comparison changes.
- 2026-12-09: model `~ group` without sex or age covariates; `tables/design.csv` gives sex and age per group.
- 2026-12-09 (Mike): DE repeated with the measured snRNA counts of `merged_rna.h5ad`; this is the main result. The
  first run (Seurat counts) is kept in `results/` for comparison.
- 2026-12-09 (Mike): gene masks of the h5ad are ignored; a count of 0 is taken as 0, also where the gene was absent
  from the sample's original object. In the 8 tested datasets 37-1,283 genes have mask 0 in some samples and 1 in
  others. A gene with mask 0 in more samples of one group can come out as DE because of this; `09_check_de_masks.R`
  lists such cases among the DE genes.
- 2026-12-09: `exclude_genes` (19 genes with Poisson-like counts of mean 1 in every cell in the Seurat counts, parent
  task 2026-11-16) applies to both runs. In the measured counts these genes are 0 in all C3 cells, so `filterByExpr`
  would remove them anyway.

## Findings, measured RNA (2026-12-09, main result)
- All 16,738 C3 cells are in the h5ad; the same 318 samples and the same 8 comparisons in 7 datasets as in the first run
  (cell numbers per sample are unchanged). 15 dataset x disease combinations cannot be tested (`tables/design.csv`),
  mostly because Healthy has < 3 kept samples (AD_Multi_CG_1, AD_RNA_NC_1, ALS_Multi_PNAS_1, MS_RNA_CNS_2,
  PDAD_RNA_NA) or none (MS_RNA_CNS, MS_RNA_FCN, MS_RNA_NCS_1, PTSD_RNA_CNS), or the disease group has < 3 (ASD,
  COVID-19, MDD, ALS and AD in ALS_Multi_PNAS_1).
- Genes tested per comparison: 2,225-5,756.
- ALSFTLD_RNA_CNS, FTLD (13 samples) vs Healthy (11): 83 genes with FDR < 0.05, of which 80 have |log2FC| >= 0.5
  (29 up, 51 down).
  - Down in FTLD: IL1B (log2FC -2.94; 3.8% vs 18.4% of cells), PIM1, MARCHF1, MTHFD2, ADGRG1, SH3BP2, TMEM163 (-1.50;
    46% vs 68%), BIN1, CD93, HAMP, ITGAM, HCK, PTPN2.
  - Up in FTLD: PILRA, MYO1E, BTG1, IQGAP2, SERPINE1, KAT2B, ATG16L2, NHSL1 (+1.16), MITF, LRRK2, NR3C2 (+1.04), PTPRG.
  - IL1B has mask 0 in 2 of the 13 FTLD samples (absent from their original objects) and mask 1 in all Healthy samples,
    so part of its decrease may come from these 2 samples. All other FTLD DE genes have mask 1 in every kept sample.
  - TMEM163 is the C3 marker gene, so FTLD C3 cells are less C3-like than Healthy C3 cells. Whether this is a change of
    state or a different boundary between C3 and neighbouring subtypes in FTLD has not been checked.
  - The groups are similar in median depth (3,138 vs 2,766 nCount_RNA), age (74 vs 80) and sex (7F/6M vs 7F/4M).
- AD_Multi_SA, AD (3) vs Healthy (3): 15 DE genes, but this comparison cannot separate AD from sex or donor. The kept AD
  samples are all female and the Healthy all male, and the 3 regions of a donor are separate samples. 5 of the 15 are
  sex-chromosome genes: XIST up; TTTY14, NLGN4Y, PRKY, LINC00278 down (0% of cells in AD). The others: PTPRG, GLDN,
  CD163L1, ZBTB16, DPYD, KHDRBS3, AMN1, FMN1 up; PLTP, FTH1 down.
- The other 6 comparisons have no gene with FDR < 0.05 (ALSFTLD ALS vs Healthy smallest FDR 0.067; >= 0.69 elsewhere).
  p-value histograms: small peak at 0 for ALS; about flat for PD_Multi_NA_1, PD_RNA_Brain, PD_RNA_MN; rising towards 1
  (conservative test) for Drug_RNA_NC_1 and PD_RNA_STM.
- PTPRG is the only gene DE in 2 comparisons (up in FTLD and in AD_Multi_SA), so there is no heatmap (plot 03).

## Findings, measured RNA vs Seurat counts (2026-12-09)
- The Seurat `counts` layer is not the measured counts. For the same C3 cells, the measured per-sample totals are
  0.73-1.08 (median 0.90) of the Seurat totals. Per-gene totals agree in rank (Spearman 0.985). 20 genes have about 1
  count per cell in the Seurat counts and 0 measured counts (the 19 of `exclude_genes` and CCNQP1, which was tested in
  the first run, FDR >= 0.42). Neuronal genes (FGF14, NRG3, RBFOX1, KCNIP4, DLGAP1) are about 2.4 times higher in the
  measured counts; whether this is ambient RNA has not been checked.
- logFC of disease vs Healthy agrees only weakly between the runs: Pearson 0.68 for FTLD, 0.15-0.41 for the other
  comparisons (`plots/05_logfc_seurat_vs_measured.png`).
- FTLD vs Healthy: 24 DE genes in both runs, all in the same direction (incl. IL1B, TMEM163, NHSL1, NR3C2); 56 only in
  the measured run, 60 only in the Seurat run. XBP1, IL1RAP and ASAH1 (DE in the Seurat run) have FDR 0.07-0.15 in the
  measured run. CXCR4 (+1.91 in the Seurat run) is not tested in the measured run: 276 counts in the 24 samples, removed
  by `filterByExpr`.
- AD_Multi_SA: 15 DE genes with measured counts, none with Seurat counts.

## Findings, Seurat counts (2026-12-09, first run; superseded by the measured run)
- FTLD vs Healthy: 147 genes with FDR < 0.05, 84 with |log2FC| >= 0.5 (34 up, 50 down); top: IL1B, TMEM163, XBP1 down,
  CXCR4, NHSL1, NR3C2 up. All other comparisons: no gene with FDR < 0.05.
- p-value histograms rose towards 1 in Drug_RNA_NC_1, PD_RNA_MN and PD_RNA_STM.
