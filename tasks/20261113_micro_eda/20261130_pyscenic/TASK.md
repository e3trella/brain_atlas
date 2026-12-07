# pySCENIC regulons of C1, C2, C3, C6, C7 and AUCell scores of all immune cells

## Goal
Infer TF regulons with SCENIC (pySCENIC, RNA only; not SCENIC+) from the microglia subtypes C1_Homeo_CX3CR1,
C2_Lipid_GPNMB, C3_Inflam_TMEM163, C6_Stress_HSP and C7_Inflam_IL1B, then score the regulons with AUCell in all cells
of the object (12 subtypes, after the exclusions below).

## Input
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` (read-only): RNA counts,
  13,821 genes. For snATAC-only cells the RNA is a MIDAS prediction.
- `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds`
  (read-only): corrected metadata; replaces `obj@meta.data` (`01_export.R` checks that its `cell` column equals
  `colnames(obj)`).
- `external_tools/pyscenic/ref/`: `allTFs_hg38.txt` (1,892 TFs), hg38 v10_clust gene-based cisTarget rankings
  (500 bp up / 100 bp down and 10 kb up / 10 kb down of the TSS), motif annotation `motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl`
  (the files of the astrocyte run in `external_tools/pyscenic/run.sh`)

## Method
- `01_export.R`: metadata replaced; `DISEASE` Huntington and Alcohol and `mg_level3 == C11_IRF4_striatum` removed.
  GRN cells: `n_per_subtype` (3,000) sampled from each of the five subtypes, all diseases, datasets and modalities
  pooled. RNA counts of all kept cells written as sparse HDF5.
- `02_pyscenic.py` (pySCENIC 0.12.1, `/opt/conda/envs/pyscenic`): genes = the 19 Poisson-noise genes removed, then
  detected in >= 1% of the GRN cells; same gene set for GRN and AUCell. GRNBoost2 (`arboreto_with_multiprocessing.py`)
  on the GRN cells; `pyscenic ctx` with both rankings and `--mask_dropouts`; `pyscenic aucell` on all kept cells
  (default AUC threshold 0.05). Raw counts as input. Default parameters otherwise, one GRNBoost2 run.
- `03_summary.py` (SCENIC+ environment, which has pySCENIC and plotting packages): regulon sizes and targets; per
  subtype mean AUC, its z-score across subtypes, regulon specificity score (RSS, `pyscenic.rss`), Spearman r of AUC
  with `nFeature_RNA` (detected genes) per regulon, mean AUC per subtype and modality.

## Outputs (`results/`)
- `export/`: `cells.csv` (kept cells, metadata, `grn` flag), `rna_counts.h5`, `export_summary.txt`
- `grn.loom`, `all.loom`, `adj.tsv` (GRNBoost2 TF-target importance), `regulons.csv` (ctx motif table),
  `auc_mtx.csv` (cells x regulons)
- `tables/`: `regulons.csv`, `regulon_targets.csv.gz`, `auc_subtype_mean.csv`, `auc_subtype_z.csv`, `rss_subtype.csv`,
  `top_regulons_per_subtype.csv`, `auc_subtype_modality_mean.csv`, `regulon_depth_cor.csv`
- `plots/`: `01_regulon_auc_z.png`, `02_regulon_rss.png`

## How to run
```
./remote.sh bg -T tasks/20261113_micro_eda/20261130_pyscenic export 'OMP_NUM_THREADS=16 Rscript tasks/20261113_micro_eda/20261130_pyscenic/scripts/01_export.R'
./remote.sh bg -T tasks/20261113_micro_eda/20261130_pyscenic pyscenic_test 'OMP_NUM_THREADS=1 /opt/conda/envs/pyscenic/bin/python -u tasks/20261113_micro_eda/20261130_pyscenic/scripts/02_pyscenic.py --test'
./remote.sh bg -T tasks/20261113_micro_eda/20261130_pyscenic pyscenic 'OMP_NUM_THREADS=1 /opt/conda/envs/pyscenic/bin/python -u tasks/20261113_micro_eda/20261130_pyscenic/scripts/02_pyscenic.py'
./remote.sh run 'OMP_NUM_THREADS=16 /root/venvs/scenicplus/bin/python -W ignore tasks/20261113_micro_eda/20261130_pyscenic/scripts/03_summary.py'
./remote.sh run '/root/venvs/scenicplus/bin/python -W ignore tasks/20261113_micro_eda/20261130_pyscenic/scripts/04_check.py'
```
`02` uses 16 worker processes (`threads`), one thread each. `--test` (100 GRN cells per subtype, 2,000 AUCell cells)
writes to `results_test/`; `03_summary.py --test` reads it.

## Decisions
- 2026-11-30 (Mike): SCENIC (pySCENIC), not SCENIC+. Corrected metadata replaces `obj@meta.data`; exclude
  Huntington, Alcohol and C11_IRF4_striatum.
- 2026-11-30 (Mike): GRN on 3,000 cells per subtype of C1, C2, C3, C6, C7 (equal weight; C6 3,926 and C7 3,372 cells
  in total).
- 2026-11-30 (Mike): AUCell on all 12 subtypes (120,260 cells), including C5 T/NK and C8 BAM.
- 2026-11-30 (Mike): MIDAS-predicted RNA of snATAC-only cells treated as measured, in GRN and AUCell (as in
  `../20261129_scenicplus`). C0 and C4 contain most snATAC-only cells (6,937 and 3,722).
- 2026-11-30: The 19 Poisson-noise genes of `tasks/20261113_micro_eda` (mean count 1 in every cell) are removed before
  GRN and AUCell.
- 2026-11-30: pySCENIC from `/opt/conda/envs/pyscenic` (0.12.1, numpy 1.23.5), the environment of the astrocyte run;
  the SCENIC+ venv also has pySCENIC but numpy 1.26.

## Findings
- 2026-11-30 export: 120,260 cells kept; 15,000 GRN cells (3,000 per subtype; snATAC-only 177, snRNA 12,982,
  snRNA_snATAC 1,841); Healthy 4,901, Drug 3,440, PD 2,441, MS 1,848, AD 1,035, others 11-738. RNA counts are integers.
- 2026-11-30 `--test` (500 GRN cells): runs end to end in 21 min (GRNBoost2 17 min); 207 regulons. Pipeline check
  only, the test regulons are not used.
- 2026-12-01 full run (5.1 h; GRNBoost2 4.9 h, ctx 3 min, AUCell on 120,260 cells 2 min): genes 13,821 -> 10,930
  after the noise-gene and 1% detection filters; 1,105 of the 1,892 TFs among them. 259 regulons (activating only,
  one per TF), targets median 23 (2-2,507). RUNX1, TFEC and SALL1 have no regulon.
- Specific regulons (z of subtype-mean AUC across the 12 subtypes, `04_check.py`, `plots/01_regulon_auc_z.png`):
  - C6: AP-1 and NF-kB (MXD1, FOSB, JUN, FOS, ATF3, NFKB1, REL, RELB; z 2.4-2.9); the AP-1 regulons are also raised
    in C10 (z 0.6-1.7). PPARG is highest in C6 (z 2.2).
  - C7: ARID3A, BCL6, BACH1, STAT3, CEBPB, DBP, ATF5, FOSL2, ETS2 (z 2.2-2.8).
  - C3: the same regulons as C7 (STAT3, BACH1, BCL6, FOSL2, IKZF2, ETS2) but weaker (z 0.3-0.9); no regulon is
    specific to C3. Only 1 of 259 regulons has its highest mean AUC in C3.
  - C2: ZBTB16, NR2C2, FOXP1, FOXO3, CEBPA, MITF (1,232 targets) (z 1.0-1.9). MITF and CEBPA are higher in C8 BAM
    (MITF z 2.2) and C4 (CEBPA 1.8) than in C2.
  - C1: MAF, ETV5, FOXP2, NFIA, IRF8, POU2F1 (z 1.1-1.6), shared with C9 and C10 (homeostatic); AUC of these
    correlates with detected genes (r 0.40-0.59).
  - Outside the GRN subtypes: C9 SOX10, SOX8, MYRF, MEIS1 (oligodendrocyte programme, as in `../20261129_scenicplus`);
    C4 SPI1, IRF7, IRF4, YBX1, KLF2; C12 STAT5A and ZNF regulons; C8 RBPJ, TGIF1, NFIL3, THRB; C5 SMAD1, IRF1, FOXO1.
- Depth effect: C0 (lowest depth) has the highest mean AUC for 91 of 259 regulons; its top regulons (ERF, BCLAF1,
  IRF5, ELF4, TCF3, MAX) have r(AUC, nFeature_RNA) -0.5 to -0.7. In cells with few detected genes the AUCell ranking
  among the top 5% of genes is dominated by the few detected genes, so small regulons of broadly expressed genes score
  high. 55 of 259 regulons have r < -0.3 and 23 have r > 0.3. C4 regulons (r -0.2 to -0.5) may be affected in the same
  way; C4 is also 48% snATAC-only cells (MIDAS-predicted RNA).
