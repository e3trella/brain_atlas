# Microglia subtypes: UCell scores of functional gene sets

## Goal
Score the functional gene sets in `microglia_signatures.gmt` with UCell in every cell, average them per `mg_level3`
subtype, and draw a heatmap of the type of Chu et al. 2023 Nat Med Fig. 2e: rows are gene sets in blocks
Identity_State, Function, Metabolism, Apoptosis; columns are subtypes; colour is the z-score of each
gene set across subtypes. Descriptive only: no pseudobulk, no sample-level summary, no statistical test.

Based on `microglia_signature_heatmap_handoff.md` (Mike's original plan, kept unchanged). This file supersedes it where
they differ; the changes and their reasons are under Decisions.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): RNA counts layer,
  13,821 genes x 122,388 cells. Integer, but MIDAS batch-corrected, not raw counts (see `tasks/20261117_micro_homeo_region_de`);
  for snATAC-only cells the RNA is MIDAS-predicted.
- `..._seurat.cell_meta_20261113.rds` (read-only): used instead of `obj@meta.data` (same cells, same order; checked).
  Columns used: `mg_level3`, `DISEASE`, `DATA_MODALITY`, `nFeature_RNA` (= number of non-zero genes in the counts layer).
- `microglia_signatures.gmt`: 25 gene sets, `Category__Name`, column 2 = source. There is no `microglia_signatures.tsv`;
  row order within a block follows the GMT.

## Method
1. Cells: remove `mg_level3 == C11_IRF4_striatum` and `DISEASE == Huntington` (`exclude_*` in config); all
   `DATA_MODALITY` are kept. Report cell numbers before/after each step. 12 subtypes remain (`subtypes`).
2. Genes: remove the 19 Poisson-noise genes (`noise_genes`) from the matrix before ranking.
3. Gene sets
   - GMT read with base R (`strsplit`); GSEABase is not installed and not needed.
   - Genes absent from the object: try `old_names`; otherwise record and drop (no substitution).
   - Detection filter: keep a gene if it is non-zero in >= 1% of the cells of at least one subtype.
   - `gene_set_coverage.tsv`: set, n_gmt, n_present, n_kept, removed genes with reason, `low_coverage` (< 5 kept genes).
   - Stop if any set has 0 kept genes.
4. UCell: `ScoreSignatures_UCell()` on the counts matrix (cells after step 1, genes after step 2), `maxRank = 1000`,
   `chunk.size = 1000`, `BPPARAM = MulticoreParam(16)`. The Seurat object is only used to extract counts.
   Log median `nFeature_RNA` overall and per subtype.
5. Summary per subtype: mean of the cell scores (not median). Z-score per gene set using the mean and SD of the subtypes
   not in `zscore_exclude`; excluded subtypes are shown with the same transformation.
6. Heatmap (ComplexHeatmap): blue-white-red, centre 0, range +-`z_limit`, clipped; legend `Signature score`. Row blocks
   in `category_order`; no row clustering; category colour bar left, block
   label right; row names without prefix, `_` -> space, `*` for low coverage. Top annotation: median `nFeature_RNA`
   per subtype. Square cells, white borders, column names rotated 90 deg at the bottom.
   - A: columns in `subtypes` order. B: columns clustered (1 - Pearson, complete).
   - PDF and PNG (600 dpi) of each.
7. QC: Spearman correlation of each cell score with `nFeature_RNA` (all kept cells; `|rho| > 0.3` listed in the log);
   gene sets with subtype means all < 0.01 reported. Mean score per subtype x `DATA_MODALITY`, to check whether C0 and
   C4 (many snATAC-only cells) differ between predicted and measured RNA; this table does not change the heatmap.

## Outputs (`results/`)
- `gene_set_coverage.tsv`
- `ucell_cell_scores.rds`: cell, `mg_level3`, `DISEASE`, `DATASET`, `DATA_MODALITY`, `nFeature_RNA`, one column per set
- `cluster_mean_scores.tsv`, `cluster_zscore.tsv` (rows sets, columns subtypes), `cluster_cell_counts.tsv`
- `qc_score_vs_nfeature.tsv`, `qc_mean_by_modality.tsv`
- `heatmap_signature_A_fixed.pdf/png`, `heatmap_signature_B_clustered.pdf/png`
- `run_log.txt`: cell numbers per filter step, maxRank, missing genes and old-name matches, QC flags,
  R and package versions

## How to run
```
./remote.sh bg -T tasks/20261125_micro_UCell score 'Rscript tasks/20261125_micro_UCell/scripts/01_score.R'
./remote.sh run 'Rscript tasks/20261125_micro_UCell/scripts/02_heatmap.R'
```
`00_inspect.R` (summary checks, log `logs/inspect.log`) was run once before planning.

Heatmap of selected gene sets (`scripts/plot_heatmap.R`, reads the tables of `02_heatmap.R`; also used by it for the
full heatmaps). A set is given as full name, name without category, or a whole category; rows keep the standard order.
Writes `results/custom_heatmaps/<name>_A_fixed.pdf/png` and `<name>_B_clustered.pdf/png` (B only with >= 3 sets).
```
./remote.sh run 'Rscript tasks/20261125_micro_UCell/scripts/plot_heatmap.R --list'
./remote.sh run 'Rscript tasks/20261125_micro_UCell/scripts/plot_heatmap.R inflam Cytokine_chemokine NFkB_signaling Interferon_response Apoptosis'
```
In R: `source("tasks/20261125_micro_UCell/scripts/plot_heatmap.R"); plot_signature_heatmap(c("Homeostatic", "Metabolism"), "my_sets")`.

## Decisions
- 2026-11-24 (Mike): Remove C11_IRF4_striatum and Huntington (`DISEASE` value is exactly `Huntington`).
- 2026-11-24 (Mike): Cell-level means per subtype; no pseudobulk or sample weighting. Note: C7, C9, C10 are 75-89%
  Drug_RNA_NC_1 (`tasks/20261113_micro_eda`), so their means mostly reflect one dataset.
- 2026-11-24: Changes to the original plan, from `logs/inspect.log`:
  - Environment: runs on the cluster through `remote.sh`; paths relative to the repository root; outputs in this task's
    `results/`; parameters in `config.yaml`; two scripts (scoring as a background job, heatmap as a short job).
  - Detection filter per subtype instead of across all cells. C12_Prolif_MKI67 is < 1% of the cells, so the global filter
    removes 7 of 8 proliferation genes (MKI67 0.010, TOP2A 0.009, ...), and also CXCL8, CXCL2, FOSB.
  - Old-name matching has almost no effect: ATP5F1A/B, ATP5MC3 are present under the new names. Absent from the object:
    LILRB4, HLA-DQA1, HLA-DQB1, HLA-DMB, CCL3L3, NUSAP1, BIRC5, PF4, HSPD1, GDF15, MMP3, NDUFA4, PMAIP1, BCL2A1.
    Senescence_core keeps 5 genes.
  - maxRank 1000: median `nFeature_RNA` of C0 is 761 (snRNA) / 589 (multiome) / 635 (snATAC).
  - 19 Poisson-noise genes removed before ranking. They are non-zero in ~63% of cells and would occupy ranks inside the
    top 1000 in low-depth cells (C0), pushing real genes down.
  - Colour range +-2 instead of +-1. With 10 subtypes in the z-score, z ranges up to +-2.85; +-1 would saturate most cells.
  - GSEABase not used (not installed); GMT read with base R.
- 2026-11-24 (Mike): The ribosome gene set (`Metabolism__Ribosome_translation`) is dropped entirely. The object has only
  18 core RPL/RPS genes (13,821 genes in total), not ~100 as assumed in the original plan.
- 2026-11-24 (Mike): snATAC-only cells are kept. Their RNA is MIDAS-predicted; they are 6,937 of 35,891 C0 cells and
  3,722 of 7,942 C4 cells, so C0 and C4 scores are partly based on predicted RNA (`qc_mean_by_modality.tsv` shows the size
  of this effect).
- 2026-11-24 (Mike): C8_BAM_LYVE1 and C5_T_NK_CD8 are shown in the heatmap but not used for the z-score mean and SD
  (`zscore_exclude`). T/NK cells lack most microglia genes, so including them would make every microglia subtype look
  high on microglia identity sets and compress the differences between microglia subtypes.

## Findings (2026-11-25, first run)
- Cells: 122,388 -> 121,389 (C11, 999 removed) -> 120,367 (Huntington, 1,022 removed); 12 subtypes as expected.
- Genes: all 19 noise genes removed (13,802 genes ranked). No old name was found. Besides the 14 absent genes, only CXCL2
  failed the detection filter (max 0.64% per subtype). No set has < 5 kept genes; no set has all subtype means < 0.01.
- QC: no set has |Spearman rho| with `nFeature_RNA` > 0.3 (range -0.28 OXPHOS .. 0.29 Phagocytosis).
- z-scores of the 10 microglia subtypes are within +-2.85 by construction. The excluded columns go beyond the
  colour range: BAM_reference in C8 z = 29.3, several sets in C5 down to -6.5.
- Pattern (heatmap A): C1/C9/C10 high Homeostatic; C6 high on cytokine, NFkB, heat shock, DAM stage 2, senescence,
  anti-apoptosis; C7 high glycolysis, cytokine, iron, ER stress; C2 lipid-associated and phagocytosis; C4 MHCII,
  complement, OXPHOS, DAM stage 1; C12 proliferation and interferon; C10 immediate early genes.
- C0 (lowest depth) is high on fatty acid oxidation, OXPHOS and pro-apoptosis, and is not higher on homeostatic genes than
  the average. Depth effect not excluded.
- Modality (`qc_mean_by_modality.tsv`): in C4, snATAC-only (predicted RNA) and snRNA cells have similar MHCII (0.34 / 0.32)
  and complement (0.26 / 0.30) means, but OXPHOS is lower in snATAC-only cells (0.020 / 0.041). In C0, snATAC-only
  cells are higher on MHCII (0.20 / 0.14) and complement (0.20 / 0.15) than snRNA cells.
