# GWAS heritability enrichment in cell-class-specific ATAC peaks (S-LDSC)

## Goal
For each disease GWAS, find which major brain cell classes (`supercluster_consensus`) have open chromatin that is
enriched for disease heritability, using stratified LD score regression (S-LDSC) on cell-class-specific peaks from the
MIDAS-predicted ATAC.

## Inputs
- `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad`: MIDAS `x_bc` ATAC, binary (all values 1),
  2,070,353 cells x 93,724 peaks (hg38, names `chr:start-end`), median 2,037 open peaks per cell
- `data/metadata/cell_annotations_consensus95.csv.gz`: `supercluster_consensus`, same cell order as the h5ad
- `data/raw/GWAS/`: summary statistics, existing files plus `PD/GCST009325.tsv.gz` (downloaded by Mike 2026-12-10);
  list and column mapping in `config.yaml`
- `data/reference/ldsc/`: S-LDSC reference files from Zenodo record 10515792 (downloaded by Mike 2026-12-10)
  - `GRCh38/plink_files` (1000G EUR, hg38, with `.frq`), `GRCh38/baseline_v1.2`, `GRCh38/baselineLD_v2.2`,
    `GRCh38/weights` (`weights.hm3_noMHC`), `hm3_no_MHC.list.txt` (1,217,311 rsIDs)
  - `1000G_EUR_Phase3_plink` (hg19 bim): rsID lookup for GWAS with hg19 positions and no rsID
- Software: `/root/tools/ldsc` (CBIIT/ldsc, branch `ldsc39`, commit 6c67395), `/root/venvs/ldsc` (Python 3.9.25,
  numpy 1.23.3, pandas 1.5.0, scipy 1.9.2, bitarray 2.6.0)

## Method
1. `01_pseudobulk.py`: number of cells with each peak open, per class (30 classes), streamed over all cells.
2. `02_specificity.py`: open fraction $p_{c,j}$ per class $c$ and peak $j$; divided by the class mean over peaks
   ($q_{c,j}$, removes depth differences between classes); specificity $s_{c,j} = q_{c,j} / \sum_{c'} q_{c',j}$.
   Top `top_frac` peaks per class by $s_{c,j}$ -> one BED per class; all 93,724 peaks -> `all_peaks` control BED.
   Peaks are not extended.
3. `03_ldscore.py`: binary annotations on the hg38 1000G bim (SNP inside a peak), all 31 annotations in one thin annot
   file per chromosome; `ldsc.py --l2 --ld-wind-cm 1 --print-snps hm3`; output split into one set of files per
   annotation.
4. `04_munge.py`: each GWAS -> SNP, A1, A2, P, BETA or Z, N, FRQ; HapMap3 rsIDs only; INFO filter where available;
   APOE +/- 1 Mb removed for AD; `munge_sumstats.py`.
5. `05_h2.py`: total SNP heritability per GWAS (baseline v1.2); GWAS with h2 z < `h2_z_min` are not used further.
6. `06_enrich.py`, per GWAS x class:
   - main: `--h2 --overlap-annot --print-coefficients` with `class + all_peaks + baseline v1.2`; one-sided P of the
     class coefficient $\tau_c$ (`readme_baseline_versions.txt`: baseline v1.2 for tau P-values)
   - secondary: `class + baselineLD v2.2`; enrichment = Prop. h2 / Prop. SNPs (baselineLD v2.2 recommended for this)
7. `07_summary.R`: BH over all GWAS x class tests of the main model; heatmap of $-\log_{10} P$, enrichment plot.

Positive and negative controls: AD should be enriched in Microglia (Nott 2019, Corces 2020); MS in Microglia and T
cell; COVID-19 should show no brain class.

## Outputs (`results/`)
- `pseudobulk/open_counts.csv.gz` (peaks x classes), `pseudobulk/class_cells.csv`
- `annot/bed/<class>.bed`, `annot/ld/<class>.<chr>.{annot.gz,l2.ldscore.gz,l2.M,l2.M_5_50}`
- `gwas/clean/<id>.tsv`, `gwas/munged/<id>.sumstats.gz`, `tables/munge_summary.csv`
- `h2/<id>.log`, `tables/h2_screen.csv`
- `enrich/{main,ld}/<id>/<class>.results`, `tables/enrichment.csv`
- `tables/class_summary.csv`, `tables/topset_jaccard.csv`, `plots/`

## How to run
```
./remote.sh bg -T tasks/20261210_gwas_ldsc pseudobulk 'OMP_NUM_THREADS=4 uv run --no-sync python -u tasks/20261210_gwas_ldsc/scripts/01_pseudobulk.py'
./remote.sh bg -T tasks/20261210_gwas_ldsc munge 'OMP_NUM_THREADS=1 uv run --no-sync python -u tasks/20261210_gwas_ldsc/scripts/04_munge.py'
./remote.sh bg -T tasks/20261210_gwas_ldsc h2 'OMP_NUM_THREADS=1 uv run --no-sync python -u tasks/20261210_gwas_ldsc/scripts/05_h2.py'
./remote.sh bg -T tasks/20261210_gwas_ldsc specificity 'OMP_NUM_THREADS=4 uv run --no-sync python -u tasks/20261210_gwas_ldsc/scripts/02_specificity.py'
./remote.sh bg -T tasks/20261210_gwas_ldsc ldscore 'OMP_NUM_THREADS=1 uv run --no-sync python -u tasks/20261210_gwas_ldsc/scripts/03_ldscore.py'
./remote.sh bg -T tasks/20261210_gwas_ldsc enrich 'OMP_NUM_THREADS=1 uv run --no-sync python -u tasks/20261210_gwas_ldsc/scripts/06_enrich.py'
Rscript tasks/20261210_gwas_ldsc/scripts/07_summary.R
```
01 -> 02 -> 03 and 04 -> 05 are independent; 06 needs 03 and 05. Steps that call ldsc run up to `threads` processes.

## Decisions
- 2026-12-10 (Mike): MIDAS-predicted ATAC of all cells; no fragment files, no peak re-calling.
- 2026-12-10 (Mike): major classes only (`supercluster_consensus`); Miscellaneous, Splatter, Bergmann glia (14 cells)
  and Hippocampal CA4 (6 cells) dropped, 30 classes kept. Classes whose marker peaks did not match their RNA markers in
  `20261127_atlas_grope` (Ependymal, Choroid plexus, MSN, Striatal inhibitory, Thalamic excitatory, ...) are kept but
  read with caution.
- 2026-12-10 (Mike): existing GWAS files only, no new downloads; Alcohol and drug not included.
- 2026-12-10: the 93,724 peaks are the union of highly variable peaks of each batch (Mike). Constitutively open peaks
  are mostly missing, so `all_peaks` is a control for "variable open chromatin", not for all open chromatin.
- 2026-12-10: not used: UKB 450k exome files (coding variants only), MDD top-10,000 file, duplicated files, HD files
  (modifiers of HD phenotypes in patients, not disease risk), MS GCST90477519 (African ancestry, EUR LD reference
  does not fit), PD GCST90018894 (cross-ancestry meta-analysis), GCST013197 (same study as GCST013196).
- 2026-12-10: `ldsc.py --h2-cts` of CBIIT/ldsc fails under pandas 1.5 (`ldscore/sumstats.py:285`,
  `.loc[:, 1:]` on string column labels). The same model is fitted with `--h2 --overlap-annot --print-coefficients`,
  one run per class; P = one-sided normal P of the class coefficient z-score.
- 2026-12-10: two more Python 3 porting bugs in CBIIT/ldsc, handled without changing `/root/tools/ldsc`:
  - `munge_sumstats.py` cannot read the header of a gzipped input (bytes vs str) -> `results/gwas/clean/*.tsv` are
    written uncompressed.
  - `ldscore/parse.py` `annot()` uses `fh` before assignment (in Python 2 it leaked from a list comprehension as
    `fh_list[-1]`), so every `--overlap-annot` run fails -> `scripts/ldsc_py3.py` replaces that line with
    `fh_list[-1]` in memory and then runs `ldsc.py`. Used by 05 and 06.
- 2026-12-10: GWAS without N (ASD_GCST90275138, MS_GCST003566) use `n_placeholder`; their h2 values are not
  interpretable, but h2 z-scores and tau P-values do not depend on a constant N.
- 2026-12-10: the sign of the effect is irrelevant for h2; for Dementia_GCST90435836 (SAIGE) ALT is taken as A1.

## Findings (2026-12-10, first run)
- Specific peaks: 9,373 per class (10-14 Mb). Specificity is weak: under uniform opening each class has $s = 1/30 =
  0.033$; the lowest $s$ in a top set is 0.045-0.10. For Thalamic excitatory, Eccentric MSN and Lower rhombic lip the
  top peaks are less open in the class than its average peak (rare peaks that are even rarer elsewhere).
- LD scores: all_peaks covers 438,504 1000G hg38 SNPs; each class set 36,000-49,000.
- h2 screen (z >= 6), 7 of 21 pass: MDD_ctg 17.1, ASD_SPARK_iPSYCH_PGC 13.4, BD_Hou2016 13.2, ASD_GCST90275138 12.2,
  AD_Bellenguez2022 10.3, ALS_vanRheenen2021 8.5, AD_GCST013196 7.4 (matched on hg19). Intercepts 0.99-1.05.
  MS_GCST003566 4.95 (MS heritability is concentrated in the MHC, which the hm3_noMHC weights exclude); COVID_HGI_B2
  2.4, so the planned negative control is not available; all UKB, MVP and FTLD files < 3.5.
- Enrichment (main model, BH over 210 tests): one test at FDR < 0.05, AD_GCST013196 x Microglia (tau z 3.77,
  P = 8.2e-5, FDR 0.017; enrichment 35.8 +/- 10.8).
  - AD: Microglia is the top class in both AD GWAS (Bellenguez tau z 2.79, P = 0.0026, FDR 0.12; enrichment
    27.9 +/- 10.1), T cell second (P 0.016-0.025). The positive control is reproduced.
  - Psychiatric GWAS rank neuronal classes first, none at FDR < 0.1: BD -> Deep-layer corticothalamic and 6b
    (P 0.0028), Deep-layer near-projecting, Extratelencephalic excitatory; ASD_GCST90275138 -> Amygdala excitatory
    (P 0.0017), Medium spiny neuron; ASD_SPARK -> Midbrain-derived inhibitory (P 0.0015), Mammillary body; MDD -> no
    class below P 0.035. Microglia tau is negative for BD and both ASD.
  - ALS: no class below P 0.076. Astrocyte, oligodendrocyte lineage and vascular classes are not enriched for any GWAS.
  - Several top psychiatric hits are small classes with high open-peak depth (Mammillary body 403 cells and Midbrain-
    derived inhibitory 2,091 cells, ~5,600 open peaks per cell); a depth effect cannot be excluded.
  - The baselineLD v2.2 enrichments are 5-20x for many classes because that model has no all_peaks term (all_peaks
    alone: 7.2x for MDD); read class specificity from tau, not from the enrichment.

## Findings (2026-12-11, PD_GCST009325 added)
- `PD_GCST009325` (downloaded by Mike 2026-12-10; no rsID, matched on hg19: 1,189,254 HapMap3 SNPs vs 15,929 on
  hg38): median N 468,692, mean chi2 1.138, 274 genome-wide significant SNPs; h2 z 8.5, intercept 0.99 -> passes.
  The study behind the accession was not checked.
- BH is now over 8 x 30 = 240 tests; AD_GCST013196 x Microglia stays the only test at FDR < 0.05 (FDR 0.020).
- PD: no class enriched. Top: Thalamic excitatory (tau z 1.77, P = 0.039, FDR 0.58), a class whose marker peaks did
  not match its RNA markers; Microglia P = 0.43, Oligodendrocyte P = 0.72, Midbrain-derived inhibitory P = 0.42,
  Astrocyte tau negative. None of the 30 classes is a dopaminergic neuron class.

## Known limitations
1. About 76% of cells have no measured ATAC; their profiles are predicted from RNA by MIDAS, which smooths differences
   between related classes (UL-IT vs DL-IT, Oligodendrocyte vs COP).
2. The peak set covers about 4% of the genome (125.6 Mb, autosomes only); each class set is about 0.4%.
3. Most existing GWAS are small UKB or MVP studies; few are expected to pass the h2 screen.
