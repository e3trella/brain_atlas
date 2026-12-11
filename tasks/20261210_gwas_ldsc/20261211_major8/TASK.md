# S-LDSC on 8 major cell types, BH within each GWAS

Subtask of `tasks/20261210_gwas_ldsc` (read its TASK.md for data, reference files, GWAS handling and ldsc fixes).

## Goal
For each GWAS that passed the parent's h2 screen, find which of 8 cell types have open chromatin enriched for disease
heritability: Excitatory neurons, Inhibitory neurons, Astrocyte, Microglia, Oligodendrocyte, Oligodendrocyte
precursor, Committed oligodendrocyte precursor, Vascular. Question per GWAS: which cell types are credible for this
disease; results do not depend on the other GWAS.

## Inputs (parent `results/`)
- `pseudobulk/open_counts.csv.gz`, `pseudobulk/class_cells.csv`: open cells per peak for the 30 parent classes
  (MIDAS-predicted ATAC, all cells)
- `gwas/munged/<id>.sumstats.gz`, `tables/h2_screen.csv`: GWAS with h2 z >= 6 (8: AD x2, ALS, MDD, ASD x2, BD, PD)
- `scripts/ldsc_py3.py`: ldsc.py with the Python 3 fix for `--overlap-annot`

## Method
1. `01_specificity.py`: neuron classes merged into Excitatory and Inhibitory neurons by summing open-cell counts and
   cells (weighted by cells); the other 6 types are single parent classes. Open fraction, scaled to the type mean,
   specificity among the 8 types only ($s = 1/8$ under uniform opening); top `top_frac` peaks per type -> BED;
   all 93,724 peaks -> `all_peaks` control.
2. `02_ldscore.py`: thin annotations on the hg38 1000G bim, one joint `ldsc.py --l2` per chromosome, split per
   annotation (as parent `03_ldscore.py`).
3. `03_enrich.py`: per GWAS x type, main model `type + all_peaks + baseline v1.2` (one-sided P of tau) and
   `type + baselineLD v2.2` (enrichment), as parent `06_enrich.py`.
4. `04_summary.R`: BH within each GWAS over the 8 types; tables and plots.

## Outputs (`results/`)
- `annot/bed/<name>.bed`, `annot/ld/<name>.<chr>.*`, `tables/type_summary.csv`, `tables/topset_jaccard.csv`
- `enrich/{main,ld}/<id>/<name>.results`, `tables/enrichment.csv`, `tables/enrichment_summary.csv`
- `plots/01_tau_heatmap.png`, `plots/02_enrichment.png`
- `plots/03_dotplot.{png,pdf}`: style of Corces et al. 2020 Fig. 1c (requested by Mike 2026-12-11); one row per GWAS,
  $-\log_{10} P(\tau)$ per type, large points = BH FDR < 0.05 within the GWAS, dashed line at $-\log_{10}(0.05/8)$
  (the BH cut-off for the smallest P of a GWAS; with several rejections BH can also pass points left of it, so the
  point size, not the line, marks significance). GWAS labels and colours in `config.yaml`.

## How to run
```
uv run --no-sync python tasks/20261210_gwas_ldsc/20261211_major8/scripts/01_specificity.py
./remote.sh bg -T tasks/20261210_gwas_ldsc/20261211_major8 ldscore 'OMP_NUM_THREADS=1 uv run --no-sync python -u tasks/20261210_gwas_ldsc/20261211_major8/scripts/02_ldscore.py'
./remote.sh bg -T tasks/20261210_gwas_ldsc/20261211_major8 enrich 'OMP_NUM_THREADS=1 uv run --no-sync python -u tasks/20261210_gwas_ldsc/20261211_major8/scripts/03_enrich.py'
Rscript tasks/20261210_gwas_ldsc/20261211_major8/scripts/04_summary.R
```

## Decisions
- 2026-12-11 (Mike): neurons merged into Excitatory neurons (UL-IT, DL-IT, DL-CT and 6b, DL-NP, ET, Amygdala
  excitatory, Hippocampal CA1-3, Hippocampal dentate gyrus, Thalamic excitatory, Mammillary body, Upper rhombic lip,
  Lower rhombic lip; 462,225 cells) and Inhibitory neurons (MGE, CGE, LAMP5-LHX6 and Chandelier, MSN, eccentric MSN,
  Striatal inhibitory interneurons, Midbrain-derived inhibitory, Cerebellar inhibitory; 229,086 cells).
- 2026-12-11 (Mike): merged by summing cells, so cortical classes dominate (UL-IT + DL-IT 88% of excitatory; MGE +
  CGE + LAMP5 86% of inhibitory).
- 2026-12-11 (Mike): only the 8 types are analysed; specificity is computed among these 8 only. T cell, Fibroblast,
  Choroid plexus, Ependymal not used.
- 2026-12-11 (Mike): BH within each GWAS over its 8 tests. This controls the FDR per disease, not over the study:
  with no true signal anywhere, the chance of at least one false positive over the 8 GWAS is up to about 34%. The two
  AD and the two ASD GWAS are not independent replications.
- 2026-12-11: GWAS, LD reference, model and `ldsc_py3.py` fix are the parent's; the 8 GWAS that passed the parent's
  h2 screen are used.
- Expected side effects: peaks open in both neuron types share their specificity and may miss both top sets; the three
  oligodendrocyte-lineage types overlap strongly (COP had almost no own peaks in the parent), so similar results for
  them are not independent evidence.

## Findings (2026-12-11)
- Specific peaks (9,373 per type, 11-13 Mb): Excitatory neurons are the most specific (median $s$ of the top set
  0.59 vs 0.125 under uniform opening; others 0.22-0.33) and share almost no top peaks with any other type (Jaccard
  <= 0.024). Oligodendrocyte and COP top sets are nearly the same (Jaccard 0.79); Microglia-Vascular 0.13,
  Astrocyte-OPC 0.11. Each type set covers 39,000-46,000 1000G SNPs; all_peaks 438,504.
- BH within each GWAS (8 tests): two tests at FDR < 0.05, both Microglia in AD:
  AD_GCST013196 tau z 3.98, P = 3.4e-5, FDR 0.0003, enrichment 36.8 +/- 10.9;
  AD_Bellenguez2022 tau z 3.16, P = 0.0008, FDR 0.006, enrichment 30.0 +/- 9.7. No other type in AD has P < 0.2.
- No type at FDR < 0.1 in the other 6 GWAS. Best per GWAS: ASD_SPARK Inhibitory neurons (P 0.016, FDR 0.13), then
  Excitatory (P 0.099); ASD_GCST90275138 OPC (P 0.017, FDR 0.13), then Inhibitory (P 0.10); BD Excitatory (P 0.067)
  and Inhibitory (P 0.093), FDR 0.37; MDD Inhibitory (P 0.074, FDR 0.59); ALS Inhibitory (P 0.035, FDR 0.28);
  PD none below P 0.3. Microglia tau is negative for BD and both ASD.
- Neuron signals of the psychiatric GWAS are weaker than for single neuron classes in the parent (P 0.0015-0.0028
  there, before correction). Possible reasons: the merged types are dominated by cortical IT and interneuron classes,
  and peaks shared by excitatory and inhibitory neurons are split between them.
