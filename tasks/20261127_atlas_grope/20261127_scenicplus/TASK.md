# Exploratory SCENIC+ on downsampled MIDAS batch-corrected data

## Goal
Try SCENIC+ (eRegulons: TF -> regions -> genes) on a downsample of the atlas, using the MIDAS batch-corrected ATAC and
RNA of the same cells as multiome input. Exploratory: decide whether a full SCENIC+ analysis is worth doing.

## Input
- Parent `results/sub_atac.h5ad`, `results/sub_rna.h5ad` (52,092 cells, up to 2,000 per `supercluster_consensus`)
- Parent `results/tables/da_marker_peaks.csv.gz` (one-vs-rest marker peaks, used as DAR region sets)
- `external_tools/scenicplus_db/`: hg38 SCREEN v10_clust region-based cisTarget rankings and scores
- `external_tools/pyscenic/ref/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl`: motif-to-TF annotation

## Method
- `01_cistopic.py`: `n_per_cluster` cells per cluster, Miscellaneous and Splatter excluded. pycisTopic object from the
  binary MIDAS ATAC (`tag_cells=False`, so cell names equal the GEX names). LDA by collapsed Gibbs sampling
  (`run_cgs_models`; Mallet needs Java, which the container does not have), models for `n_topics`, automatic model
  selection (`evaluate_models`). Region sets: Topics_otsu, Topics_top_3k, DARs_cluster (top `max_dar_per_cluster`
  parent marker peaks by log2fc). GEX: MIDAS RNA counts in `.X` and `.raw`.
- `02_genome_files.py`: gene annotation (Ensembl biomart, assembled chromosomes) and UCSC hg38 chromosome sizes in
  UCSC chromosome style, written into `Snakemake/`.
- SCENIC+ snakemake pipeline in `Snakemake/` (`scenicplus init_snakemake`), multiome mode, 16 cores, default
  parameters otherwise. Paths in `Snakemake/config/config.yaml` are relative to `Snakemake/`, where snakemake runs.

## Outputs
- `results/`: `cistopic_obj.pkl`, `gex.h5ad`, `region_sets/`, `models/` (all LDA models, model selection plot)
- `Snakemake/`: SCENIC+ outputs (`scplusmdata.h5mu`, `eRegulon_direct.tsv`, `eRegulons_extended.tsv`, ...)
- `results/tables/`: `eregulons_direct.csv` (size, top cluster, z, correlations), `auc_{gene,region}_cluster_mean.csv`,
  `top_eregulons_per_cluster.csv`; `results/plots/01_eregulon_auc_z.png`

## How to run
```
./remote.sh run '/root/venvs/scenicplus/bin/python tasks/20261127_atlas_grope/20261127_scenicplus/scripts/01_cistopic.py --test'
./remote.sh bg -T tasks/20261127_atlas_grope/20261127_scenicplus cistopic 'OMP_NUM_THREADS=16 /root/venvs/scenicplus/bin/python -u tasks/20261127_atlas_grope/20261127_scenicplus/scripts/01_cistopic.py'
./remote.sh run 'cd tasks/20261127_atlas_grope/20261127_scenicplus/Snakemake && /root/venvs/scenicplus/bin/scenicplus prepare_data download_genome_annotations --species hsapiens --biomart_host http://www.ensembl.org --genome_annotation_out_fname genome_annotation_ensembl.tsv --chromsizes_out_fname chromsizes_unused.tsv'
./remote.sh run '/root/venvs/scenicplus/bin/python tasks/20261127_atlas_grope/20261127_scenicplus/scripts/02_genome_files.py'
./remote.sh bg -T tasks/20261127_atlas_grope/20261127_scenicplus snakemake 'cd tasks/20261127_atlas_grope/20261127_scenicplus/Snakemake && PATH=/root/venvs/scenicplus/bin:$PATH snakemake --cores 16'
./remote.sh bg -T tasks/20261127_atlas_grope/20261127_scenicplus eregulons 'OMP_NUM_THREADS=16 /root/venvs/scenicplus/bin/python -W ignore -u tasks/20261127_atlas_grope/20261127_scenicplus/scripts/03_eregulons.py'
```
`--test` (20 cells per cluster, 5 and 10 topics, 10 iterations) writes to `results_test/`.
`00_lda_timing.py` timed the LDA: 2,963 cells (8.8 M tokens), 30 topics: ~3.1 s per iteration + ~60 s fixed.

## Decisions
- 2026-11-27 (Mike): Exploratory SCENIC+ on a downsample; measured vs MIDAS-predicted ATAC is ignored for now.
- 2026-11-27: 500 cells per cluster (30 clusters) from the parent's sample. MIDAS RNA and ATAC of the same cell are
  treated as multiome, so no metacells are needed.
- 2026-11-27: DAR region sets capped at 3,000 peaks per cluster, because high-depth clusters (Mammillary body,
  Midbrain-derived inhibitory) have 17,000-20,000 marker peaks driven by depth.
- 2026-11-27: Ray (used by `run_cgs_models`) keeps its session files in the default `/tmp`; a session folder inside
  the repository would likely exceed Ray's 107-character socket path limit (not tested).
- 2026-11-27: `download_genome_annotations` cannot find GRCh38.p14 through NCBI eutils (`db=genome`), so it returns
  Ensembl chromosome names and no chromosome sizes; `02_genome_files.py` converts the names and takes the sizes from
  UCSC `hg38.chrom.sizes` (chr1-22, X, Y, M).

## Findings
- 2026-11-27 pycisTopic (13,885 cells, 150 iterations, 1.8 h with 4 models in parallel): automatic selection picked
  60 topics, the largest number tested. Log-likelihood and Cao_Juan_2009 keep improving up to 60; Arun_2010 and
  Mimno_2011 are best at 30. Region sets: DARs_cluster 30 files (1-3,000 regions, median 1,664), Topics_otsu 60
  (450-6,855, median 2,809), Topics_top_3k 60.
- 2026-11-28: cisTarget databases (rankings 35.2 GB, scores 13.9 GB) match the official `*.sha1sum.txt`.
- 2026-11-28 SCENIC+ snakemake (default parameters, 1.7 h): 262 direct eRegulons from 227 TFs (+/+ 186, +/- 74,
  -/+ 2). `03_eregulons.py`: z-scores of cluster-mean AUC across the 30 clusters.
- Glia, immune and vascular eRegulons are canonical and agree between region- and gene-based AUC: SOX10, SOX8,
  NKX6-2 (Oligo/COP), SOX4/5/6/21 (OPC), NFIA/NFIB/SOX9/EMX2/PAX6 (Astrocyte, Ependymal), IRF8/RUNX1/IKZF1/STAT
  (Microglia), ETS1/IRF1 (T cell), ERG/FLI1/KLF2 (Vascular), PRRX2/EBF1 (Fibroblast).
- Inhibitory neurons: DLX1/5/6, LHX6, ARX, SP9 high in MGE, CGE, LAMP5-LHX6 and Striatal interneurons (region-based;
  gene-based only clearly in CGE); OTX2 in Midbrain-derived inhibitory (both). Excitatory cortex: NEUROD2, TBR1, EGR3,
  z ~2 only; POU3F1 in Extratelencephalic.
- Likely artifacts: ~40 generic TF eRegulons (RAD21, E2F4, MAX, JUND, SP3, ATF2, ...) have their highest region AUC
  in Mammillary body, the cluster with the most open peaks per cell; ~25 (TBXT, NFE2L1, BACH1/2, MAFG, SMAD3) peak
  in Hippocampal CA1-3. Gene-based AUC puts 46 eRegulons highest in Thalamic excitatory, without region support (cause
  not checked). Top cluster agrees between gene- and region-based AUC for 41 / 262 eRegulons; TF expression vs
  region AUC across clusters r > 0.5 for 83 / 186 activator eRegulons.
- Weak or missing: DG, Lower/Upper rhombic lip, Cerebellar inhibitory, Amygdala, eMSN (top z < 2, mostly ZNFs). MSN:
  RARB, BACH2, SMAD3 only. No eRegulon for FOXP1, FOXP2, ISL1, TCF7L2, LHX9, NEUROD1, SATB2, SPI1, OLIG2, FOXJ1
  (cistrome found, dropped in eGRN); no cistrome for PROX1, ZIC1, ZIC2, FEZF2, BCL11B (in GEX); PAX2, GATA3 not in
  the MIDAS gene set.
