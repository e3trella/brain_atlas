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

## How to run
```
./remote.sh run '/root/venvs/scenicplus/bin/python tasks/20261127_atlas_grope/20261127_scenicplus/scripts/01_cistopic.py --test'
./remote.sh bg -T tasks/20261127_atlas_grope/20261127_scenicplus cistopic 'OMP_NUM_THREADS=16 /root/venvs/scenicplus/bin/python -u tasks/20261127_atlas_grope/20261127_scenicplus/scripts/01_cistopic.py'
./remote.sh run 'cd tasks/20261127_atlas_grope/20261127_scenicplus/Snakemake && /root/venvs/scenicplus/bin/scenicplus prepare_data download_genome_annotations --species hsapiens --biomart_host http://www.ensembl.org --genome_annotation_out_fname genome_annotation_ensembl.tsv --chromsizes_out_fname chromsizes_unused.tsv'
./remote.sh run '/root/venvs/scenicplus/bin/python tasks/20261127_atlas_grope/20261127_scenicplus/scripts/02_genome_files.py'
./remote.sh bg -T tasks/20261127_atlas_grope/20261127_scenicplus snakemake 'cd tasks/20261127_atlas_grope/20261127_scenicplus/Snakemake && PATH=/root/venvs/scenicplus/bin:$PATH snakemake --cores 16'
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
