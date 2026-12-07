# SCENIC+ on the microglia / immune object

## Goal
Infer eRegulons (TF -> regions -> genes) of the immune subtypes (`mg_level3`) with SCENIC+, using RNA and ATAC of the
same cells of the WNN object.

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): RNA counts
  (13,821 genes) and ATAC counts (binary, 93,724 peaks). For snRNA-only cells the ATAC, and for snATAC-only cells
  the RNA, are MIDAS predictions.
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`
  (read-only): corrected metadata; replaces `obj@meta.data` (`01_export.R` checks that its `cell` column equals
  `colnames(obj)`).
- `external_tools/scenicplus_db/`: hg38 SCREEN v10_clust region-based cisTarget rankings and scores (checked against
  the official sha1 in `tasks/20261127_atlas_grope/20261127_scenicplus`)
- `external_tools/pyscenic/ref/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl`: motif-to-TF annotation
- `Snakemake/genome_annotation.tsv`, `Snakemake/chromsizes.tsv`: copied from
  `tasks/20261127_atlas_grope/20261127_scenicplus/Snakemake/` (Ensembl biomart genes and UCSC hg38 sizes, UCSC names)

## Method
- `01_export.R`: metadata replaced; `DISEASE` Huntington and Alcohol and `mg_level3 == C11_IRF4_striatum` removed;
  up to `n_per_subtype` cells sampled per subtype (all diseases, datasets and modalities pooled). RNA counts and ATAC
  counts of the sampled cells written as sparse HDF5.
- `02_cistopic.py` (SCENIC+ environment): GEX AnnData (counts in `.X` and `.raw`); pycisTopic object from the binary
  ATAC (`tag_cells=False`, cell names equal the GEX names). LDA by collapsed Gibbs sampling (`run_cgs_models`; Mallet
  needs Java, which the container does not have), models for `n_topics`, automatic model selection
  (`evaluate_models`). Region sets: Topics_otsu and Topics_top_3k only (no DAR sets, see Decisions).
- `03_dars.py` (check only): one-vs-rest chi-square on open / closed cell counts within the sampled cells, as in
  `tasks/20261127_atlas_grope`; DAR counts per subtype at several log2fc thresholds.
- SCENIC+ snakemake pipeline in `Snakemake/` (`scenicplus init_snakemake`), multiome mode (RNA and ATAC of the same
  cell, no metacells), 16 cores, cisTarget motif enrichment only (DEM removed, see Decisions), default parameters
  otherwise. Paths in `Snakemake/config/config.yaml` are relative
  to `Snakemake/`.
- `04_eregulons.py`: per direct eRegulon, subtype-mean gene- and region-based AUC, z-scores across subtypes, and
  correlations across subtypes with TF expression and with mean open peaks per cell (ATAC depth).

## Outputs
- `results/export/`: `cells.csv` (sampled cells, metadata, open peaks per cell), `rna_counts.h5`, `atac_counts.h5`,
  `export_summary.txt`
- `results/`: `gex.h5ad`, `cistopic_obj.pkl`, `region_sets/`, `models/` (all LDA models, model selection plot),
  `tables/dar_all_tested.csv.gz` (03)
- `Snakemake/`: SCENIC+ outputs (`scplusmdata.h5mu`, `eRegulon_direct.tsv`, `eRegulons_extended.tsv`, AUCell, ...)
- `results/tables/`: `eregulons_direct.csv`, `auc_{gene,region}_subtype_mean.csv`, `top_eregulons_per_subtype.csv`;
  `results/plots/01_eregulon_auc_z.png`

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda/20261129_scenicplus export 'OMP_NUM_THREADS=16 Rscript tasks/20261113_micro_eda/20261129_scenicplus/scripts/01_export.R'
./remote.sh run 'OMP_NUM_THREADS=16 /root/venvs/scenicplus/bin/python tasks/20261113_micro_eda/20261129_scenicplus/scripts/02_cistopic.py --test'
./remote.sh bg -T tasks/20261113_micro_eda/20261129_scenicplus cistopic 'OMP_NUM_THREADS=16 /root/venvs/scenicplus/bin/python -u tasks/20261113_micro_eda/20261129_scenicplus/scripts/02_cistopic.py'
./remote.sh run 'OMP_NUM_THREADS=16 /root/venvs/scenicplus/bin/python -W ignore tasks/20261113_micro_eda/20261129_scenicplus/scripts/03_dars.py'
./remote.sh bg -T tasks/20261113_micro_eda/20261129_scenicplus snakemake 'cd tasks/20261113_micro_eda/20261129_scenicplus/Snakemake && OMP_NUM_THREADS=16 PATH=/root/venvs/scenicplus/bin:$PATH snakemake --cores 16 --latency-wait 300'
./remote.sh bg -T tasks/20261113_micro_eda/20261129_scenicplus eregulons 'OMP_NUM_THREADS=16 /root/venvs/scenicplus/bin/python -W ignore -u tasks/20261113_micro_eda/20261129_scenicplus/scripts/04_eregulons.py'
```
`--test` (20 cells per subtype, 5 and 10 topics, 10 iterations) writes to `results_test/`. `01` takes ~2 min,
`02` ~2 h (4 LDA models in parallel, one CPU each).

## Decisions
- 2026-11-29 (Mike): Corrected metadata replaces `obj@meta.data`; exclude Huntington, Alcohol and C11_IRF4_striatum.
- 2026-11-29 (Mike): All modalities, MIDAS-predicted RNA / ATAC treated as measured (as in `tasks/20261116_micro_da`
  and `tasks/20261127_atlas_grope`). In 89% of the sampled cells (snRNA 18,798, snATAC 1,526 of 22,839) one modality
  is decoded from the same MIDAS latent as the other, so TF-region-gene correlations partly reflect the MIDAS model.
- 2026-11-29 (Mike): 2,000 cells per subtype; all diseases in one run; all 12 subtypes including C5 T/NK and C8 BAM.
- 2026-11-29: Precomputed SCREEN cisTarget databases (our peaks are mapped to SCREEN regions by >= 40% overlap,
  SCENIC+ default) instead of a custom database built from the 93,724 peaks.
- 2026-11-29: Topic numbers 20-50 (12 subtypes; atlas_grope used 30-60 for 30 clusters).
- 2026-11-29: The GRN is limited to the 13,821 genes of the MIDAS gene set; TFs outside it cannot have eRegulons.
- 2026-11-30: pycisTopic needs integer counts for LDA; the binary ATAC is passed as int32.
- 2026-11-30: snakemake `--latency-wait 300`: with the default 5 s the first run stopped after `motif_enrichment_dem`
  because `dem_results.hdf5` was not yet visible; the finished cisTarget step was kept.
- 2026-11-30 (Mike): cisTarget only, no DEM. `dem_results.hdf5` was never written because DEM found no motif in any
  of the 60 topic region sets at the default thresholds (padj < 0.05, log2FC >= 1). In a check of Topics 1, 4, 12,
  24 (each topic against 500 regions from the other topics) the median log2FC was ~0.03, the maximum among
  significant motifs 0.5-0.8; 0-4 motifs per topic at log2FC >= 0.5, 7-64 at >= 0.25 (SPI1, IRF, STAT, KLF/SP and
  many ZNF). The topics share the motifs of the same lineage TFs. `Snakemake/workflow/Snakefile` (our copy) passes
  only `ctx_results.hdf5` to `prepare_menr`; the `motif_enrichment_dem` rule is left in but no longer required.
- 2026-11-30 (Mike): No DAR region sets, topics only. DAR numbers follow ATAC depth (`03_dars.py`): at padj < 0.05
  and log2fc >= log2(1.5), the high-depth subtypes C9, C10, C12, C7, C6 (median 2,900-3,600 open peaks per cell)
  have 600-6,400 DARs, the low-depth C0, C1, C2, C3, C4, C8 (1,400-2,100) have 0-10; only C5 T/NK (2,034 open
  peaks, 558 DARs) is not explained by depth. At log2fc >= 1 only C9 (2,269), C5 (217) and C12 (106) have >= 50.
  Motif enrichment on such sets would mostly find generic TFs in the high-depth subtypes, as in atlas_grope.

## Findings
- 2026-11-30 sampling: 22,839 cells (2,000 per subtype; C12 856, C10 1,983); Healthy 9,871, Drug 3,942, PD 2,946,
  MS 2,006, AD 1,389, others 109-1,013. RNA counts are integers in all modalities; ATAC is binary. The peak set has
  no chrX / chrY peaks.
- 2026-11-30 pycisTopic (22,839 cells x 93,722 regions, 150 iterations, 2.0 h): automatic selection picked 30 topics
  (20, 30, 40, 50 tested). Region sets: Topics_otsu 30 (min 502 regions), Topics_top_3k 30.
- 2026-11-30 SCENIC+ (cisTarget only, 1.0 h after motif enrichment): 310 TFs with a cistrome and in the gene set;
  116 direct eRegulons from 77 TFs (+/+ 66, +/- 42, -/+ 5, -/- 3). `04_eregulons.py`: z of subtype-mean AUC.
- Clear, gene- and region-based AUC agree:
  - C9: SOX10, SOX2, SOX5, ZNF704 (z ~3, TF expression vs region AUC r 0.78-0.94): oligodendrocyte programme,
    consistent with the oligodendrocyte contamination of C9 (`tasks/20261113_micro_eda`).
  - C5 T/NK: ETS1 (349 genes), KLF12, KLF13, SP4, FOXO1 (+/+); SPI1, MEF2C, ETS2 -/+ (TF low in C5).
- Gene-based AUC only (region-based z <= 1.6): C12 TFDP1, E2F8, BRCA1, ZBTB7A (z 2-3); C6 ATF3, CREM, FOSB, JUNB,
  PRDM1, MEF2D (z 2.3-2.8); C7 IKZF1, IKZF2, BCL6, ETS2, ETV6, XBP1, ARID3A (z 2.0-2.8); C10 EGR1 (2.4).
- Weak or missing: no eRegulon with z > 1 for C0, C1, C2, C3, C4; C8 BAM only PML (gene z 2.4) and ELF1. IRF8 +/+
  (215 genes) is broad (max z ~1.1, C10). SPI1 has only a -/+ eRegulon (19 genes). RUNX1, MITF, PPARG, MAF, MAFB,
  CEBPA, CEBPB, NFKB1, RELA, RELB, IRF1, SALL1, NR1H3, TFEC, BHLHE41 are in the gene set but have no cistrome
  (not enriched in any topic by cisTarget).
- Depth artifact in region-based AUC: 41 of 116 eRegulons have their highest region AUC in C4 (mean 1,715 open peaks
  per cell, second lowest); these are mostly the +/- eRegulons, with region AUC vs depth r -0.5 to -0.9. Most +/+
  eRegulons are lowest in C4 and C0 (the two lowest-depth subtypes) on the region-based side; 20 / 116 have
  r(region AUC, depth) > 0.7. Gene- and region-based top subtype agree for 19 / 116; TF expression vs region AUC
  r > 0.5 for 33 / 66 +/+ eRegulons.
