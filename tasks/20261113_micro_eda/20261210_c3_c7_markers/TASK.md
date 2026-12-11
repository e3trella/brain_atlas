# C3_Inflam_TMEM163 and C7_Inflam_IL1B vs other microglia: marker genes and enrichment

## Goal
Genes that distinguish `C3_Inflam_TMEM163` and `C7_Inflam_IL1B` from all other microglia (Seurat `FindMarkers`), and the
pathways enriched among them, with emphasis on inflammation-related pathways.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): RNA `data` layer
  (log-normalised)
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` (read-only):
  corrected metadata that replaces `obj@meta.data` (the object's own metadata has errors)
- MSigDB 2026.2 human gene sets (gene symbols), downloaded on 2026-12-10 from
  `https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/` to `results/genesets/`: Hallmark (`h.all`),
  GO BP (`c5.go.bp`), Reactome (`c2.cp.reactome`), KEGG legacy (`c2.cp.kegg_legacy`)

## Method
- Cells: `DISEASE` Huntington / Alcohol, `mg_level3 == C11_IRF4_striatum`, non-microglia (`C5_T_NK_CD8`,
  `C8_BAM_LYVE1`) and snATAC-only cells removed.
- `01_findmarkers.R`: checks that object and metadata have the same cells in the same order, replaces `obj@meta.data`,
  then `FindMarkers` (Wilcoxon, run by presto; `logfc.threshold = 0`, `min.pct = 0.01`, both directions) for
  - `C3_Inflam_TMEM163`: C3 vs other microglia (16,738 vs 80,578 cells)
  - `C7_Inflam_IL1B`: C7 vs other microglia (3,372 vs 80,578)
  - `C7_Inflam_IL1B__in_Drug_RNA_NC_1`: the same within Drug_RNA_NC_1 only (2,871 vs 19,288)
  The reference of every comparison excludes both C3 and C7.
  The 19 artefact genes of the parent task (`exclude_genes`) are not tested. Marker (up) = `p_val_adj < 0.05`,
  `avg_log2FC >= 0.5`, `pct.1 >= 0.1`. Per-dataset consistency: the top 50 markers of C3 and C7 are tested again
  within each dataset with >= 50 target and >= 50 reference cells. Also writes mean expression / % expressing of the
  top 20 markers of each comparison in every microglia subtype.
- `02_enrichment.R`: per comparison and gene set collection (gene set size 10-500):
  - ORA of the up markers (`clusterProfiler::enricher`, universe = all tested genes, BH)
  - GSEA of all tested genes ranked by `avg_log2FC` (`fgsea`)
  - Inflammation-related gene sets = names matching `inflam_regex` in `config.yaml`
- `03_plots.R`: plots from the tables of 01 and 02.
- `04_compare_runs.R`: run 1 (C3 and C7 in each other's reference, `results/run1_mutual_reference/`) vs the current run.
- `00_check_inputs.R`: checks only (packages, cells per subtype and modality).

## Outputs (`results/`)
- `markers.rds`, `tables/markers_<comparison>.csv`: all tested genes; columns of `FindMarkers` plus `marker`
- `tables/comparison_cells.csv`: cells per subtype in target and reference of each comparison
- `tables/marker_consistency_by_dataset.csv`: per-dataset log2FC of the top 50 markers
- `tables/top_markers_by_subtype.csv`: mean expression and % expressing of the top 20 markers in every subtype
- `enrichment.rds`, `tables/enrich/enrich_<comparison>.csv`: ORA and GSEA results for every gene set
- `tables/enrich_summary.csv`, `tables/enrich_inflammation.csv`
- `plots/01_volcano.png`, `02_top_markers_dotplot.png`, `03_marker_consistency_by_dataset.png`, `04_hallmark_gsea.png`,
  `05_inflammation_gsea.png`, `06_ora_<comparison>.png`, `07_inflammation_genes_logfc.png`
- `tables/compare_runs_markers.csv`, `compare_runs_inflam_genes.csv`, `compare_runs_hallmark_inflam.csv`: run 1 vs current
- `run1_mutual_reference/`: markers, enrichment tables and logs of run 1 (copied from `results/` before the rerun)

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda/20261210_c3_c7_markers findmarkers 'OMP_NUM_THREADS=16 Rscript tasks/20261113_micro_eda/20261210_c3_c7_markers/scripts/01_findmarkers.R'
./remote.sh bg -T tasks/20261113_micro_eda/20261210_c3_c7_markers enrichment 'Rscript tasks/20261113_micro_eda/20261210_c3_c7_markers/scripts/02_enrichment.R'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261210_c3_c7_markers/scripts/03_plots.R'
./remote.sh run 'Rscript tasks/20261113_micro_eda/20261210_c3_c7_markers/scripts/04_compare_runs.R > tasks/20261113_micro_eda/20261210_c3_c7_markers/logs/compare_runs.log 2>&1'
```
01 loads the full object (about 5 minutes); 02 takes about 2 minutes; 03 and 04 take seconds.

## Decisions
- 2026-12-10 (Mike): corrected metadata replaces `obj@meta.data`; exclude Huntington, Alcohol and C11_IRF4_striatum;
  `FindMarkers` of C3 and of C7 vs other microglia, then enrichment with emphasis on inflammation.
- 2026-12-10: "other microglia" excludes C5_T_NK_CD8 and C8_BAM_LYVE1 (not microglia, parent task) and keeps
  C12_Prolif_MKI67.
- 2026-12-10 (Mike): C3 and C7 are both left out of the reference of every comparison, so that inflammation genes shared
  by the two are not diluted. Run 1, with each in the other's reference, is kept in `results/run1_mutual_reference/`.
- 2026-12-10: "验证相关的通路" in the request was read as "炎症相关的通路" (inflammation-related pathways).
- 2026-12-10: snATAC-only cells removed, because their RNA is MIDAS-predicted (as in `20261209_c3_disease_de`).
- 2026-12-10: cell-level Wilcoxon test, as asked. Cells are not independent within a sample, so the p-values are far
  too small and are used only to filter; genes are ranked by log2FC.
- 2026-12-10: the Seurat `data` layer is used, although `20261209_c3_disease_de` found that the object's `counts`
  layer differs from the measured counts of `merged_rna.h5ad`; not repeated with measured counts.
- 2026-12-10: C7 is 85% Drug_RNA_NC_1 and 90% ventral midbrain, while the reference comes mostly from other datasets
  and regions. C7 vs other microglia within Drug_RNA_NC_1 is therefore run as well, and the top markers are checked
  per dataset.
- 2026-12-10: gene sets are read from MSigDB gmt files in `results/genesets/`, because `msigdbr` 26.1.1 downloads the
  data to `~/.cache/R/msigdbr` (outside the repository) on first use; a first attempt hung and was stopped.
  KEGG through `clusterProfiler::enrichKEGG` also needs the network, and ReactomePA is not installed.

## Findings (2026-12-10; reference without C3 and C7)
- Up markers: C3 326, C7 856, C7 within Drug_RNA_NC_1 1,002 (of 10,765-11,562 genes tested).
- C3 top markers: TMEM163, SOCS3, HAMP, SLC11A1, ACSL1, PIM1, IL1B (log2FC 1.6), MAP3K8, JAK3, NAMPT, IL15, XBP1,
  CXCL10. The highest log2FC also includes BAM / monocyte genes F13A1, CD163, CD163L1, PLTP, CD93, TNFRSF11B, expressed
  in 12-47% of C3 cells; C8_BAM is not in the reference, so these stand out. Whether C3 contains BAM-like cells or
  doublets has not been checked. Down in C3: homeostatic genes (CX3CR1, P2RY12, P2RY13), GPNMB, CCL3 / CCL4 / CCL4L2,
  CD83, FOSB, TLR4, and neuronal genes (NRG3, NRXN1/3, RBFOX1; whether this is ambient RNA has not been checked).
- C7 top markers: SOCS3 (log2FC 4.8), IL1B (4.0), THBD, HAMP, TMEM163, ADM, ITGB3, PTGS2, CD274, TIFA, IL1A, TNF, CCL3,
  CCL2, NFKBIZ, RELB, EGR1-3, plus hypoxia / stress genes (HIF1A-AS1, SLC2A3, DDIT4, VEGFA, ADM). Down: GPNMB, CX3CR1,
  P2RY12, TLR4, IL18.
- C7 vs other microglia within Drug_RNA_NC_1 gives the same markers with larger log2FC, and 48 of the top 50 C7
  markers are higher in C7 in >= 80% of the 4 datasets with >= 50 C7 cells. The C7 markers are therefore not mainly a
  dataset effect. C3 top 50 markers: 50 of 50 consistent across 19 datasets.
- Shared by C3 and C7: SOCS3, HAMP, TMEM163, PIM1, XBP1, IL1B, TLR2, IRF1, STAT3, CASP1. C7-specific (not up in C3):
  IL1A, PTGS2, TNF, CCL2, CCL3, EGR1-3, ATF3, RELB, THBD, ADM (CCL4 is up in C7 only within Drug_RNA_NC_1).
- Hallmark GSEA, all 7 inflammation-related sets have padj < 0.05 and NES > 0 in all three comparisons.
  - C3: led by INTERFERON_GAMMA_RESPONSE (NES 2.94), INTERFERON_ALPHA_RESPONSE (2.58), IL6_JAK_STAT3 (2.56),
    INFLAMMATORY_RESPONSE (2.51); TNFA_SIGNALING_VIA_NFKB lower (2.03). GO BP / Reactome: type I and II interferon
    responses, response to bacterial molecules, defense response to virus, IL-4/IL-13 signalling, JAK-STAT.
  - C7: led by TNFA_SIGNALING_VIA_NFKB (3.16), INFLAMMATORY_RESPONSE (2.72), INTERFERON_GAMMA_RESPONSE (2.68),
    IL6_JAK_STAT3 (2.63); INTERFERON_ALPHA_RESPONSE lower (1.82). GO BP / Reactome: response to IL-1, IL-1 family
    signalling, signalling by interleukins, cytokine production, canonical NF-kB signalling.
  - Non-inflammation Hallmark sets also up in both: MTORC1, HYPOXIA, UNFOLDED_PROTEIN_RESPONSE; in C7 also
    ANGIOGENESIS and blood vessel morphogenesis (FLT1, VEGFA, THBD, ITGB3).
  - So C3 is an interferon / JAK-STAT-type activation, and C7 an IL-1 / TNF / NF-kB-type activation with hypoxia genes.
- ORA of the up markers agrees with GSEA (`tables/enrich_summary.csv`).
- Run 1 vs current: log2FC Pearson 0.996-0.999; 274 of 276 C3 markers and 790 of 813 C7 markers of run 1 are kept;
  52 and 66 new markers. Shared genes rise most: SOCS3 1.32 -> 2.40 and IL1B 0.92 -> 1.59 in C3; SOCS3 4.05 -> 4.84,
  TMEM163 2.40 -> 3.12, HAMP 2.96 -> 3.60 in C7. Hallmark inflammation NES change by <= 0.19.
- Caveats: cell-level p-values are inflated (cells within a sample are not independent); GSEA ranks by log2FC, which
  is noisy for genes expressed in few cells; fgsea could not compute p-values for 5-65 gene sets per comparison
  (NA in the tables).
