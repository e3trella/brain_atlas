# Atlas exploration: cell-type DA on MIDAS batch-corrected ATAC

## Goal
Find marker peaks of each `supercluster_consensus` cluster in the MIDAS batch-corrected ATAC and check whether they
match the cell type. The result is used to decide whether to run SCENIC+.

## Input
- `data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad`: MIDAS `x_bc` ATAC, binary, 2,070,353 cells x
  93,724 peaks (median ~1,600 open peaks per cell)
- `data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad`: MIDAS `x_bc` RNA, counts, 13,821 genes
- `data/metadata/cell_annotations_consensus95.csv.gz`: labels; same cell order as the h5ad files
- `data/processed/Atlas_20260721/merged_atac.h5ad`: measured ATAC, only used to flag cells that have it
  (490,423 annotated cells, 109 batches)
- `tasks/20261116_micro_da/results/peak_annot.csv`: closest gene (EnsDb v86) of the same 93,724 peaks

## Method
- `01_subsample.py`: up to `n_per_cluster` cells per cluster (seed `seed`); clusters with < `min_cells` dropped.
- `02_da.py`:
  - ATAC: each cluster against all other sampled cells, per-peak chi-square on open / closed counts, BH within cluster.
    Peaks open in >= `min_pct` of either group are tested. Marker peak: `padj < 0.05` and `log2fc >= 1`.
  - RNA: `normalize_total` + `log1p`, Wilcoxon one-vs-rest (`scanpy`); markers `padj < 0.05`, logFC >= 1, top
    `n_top_genes` by score.
  - Match: closest genes (<= `max_distance`) of the top `n_top_peaks` marker peaks of each cluster, compared with the
    RNA markers of every cluster (overlap fraction and hypergeometric test). A match means the cluster's own RNA
    markers rank first.

## Outputs (`results/`)
- `sub_atac.h5ad`, `sub_rna.h5ad`, `sub_cells.csv`: sampled cells
- `tables/da_all_tested.csv.gz`, `tables/da_marker_peaks.csv.gz`, `tables/rna_markers_all.csv.gz`
- `tables/summary.csv`: one row per cluster; `tables/match_*.csv`: cluster x cluster matrices
- `plots/01_match_hypergeom.png`, `02_match_overlap_fraction.png`, `03_top_peaks_pct.png`, `04_depth.png`

## How to run
```
./remote.sh bg -T tasks/20261127_atlas_grope subsample 'OMP_NUM_THREADS=16 uv run --no-sync python -u tasks/20261127_atlas_grope/scripts/01_subsample.py'
./remote.sh bg -T tasks/20261127_atlas_grope da 'OMP_NUM_THREADS=16 uv run --no-sync python -u tasks/20261127_atlas_grope/scripts/02_da.py'
```

## Decisions
- 2026-11-27 (Mike): Exploratory pass on the MIDAS batch-corrected ATAC of all cells, downsampled.
- 2026-11-27: 2,000 cells per cluster so that the large clusters (Oligodendrocyte 756k) do not dominate the "rest"
  group. Bergmann glia (14) and Hippocampal CA4 (6) dropped. Miscellaneous and Splatter kept.
- 2026-11-27: Cell-level chi-square as in `20261116_micro_da`; p-values are not sample-level, rank by effect size.
- 2026-11-27: `has_atac` (cell has measured ATAC) is stored per sampled cell but not used in this pass.
- 2026-11-27 (Mike): Try SCENIC+ on a downsample, ignoring measured vs predicted ATAC for now. Environment
  `/root/venvs/scenicplus` (uv, Python 3.11.8), scenicplus tag v1.0a2. `scenicplus_overrides.txt` pins pycistarget to
  tag v1.1 (main needs Python >= 3.12 since 2026-11-26) and setuptools < 82 (scenicplus, pycisTopic and pycistarget
  import `pkg_resources`, removed in setuptools 82); `scenicplus_build_constraints.txt` does the same for building
  pybedtools 0.9.1. `uv pip install --dry-run` with both files resolves 229 packages.

## Findings (2026-11-27, first pass, 52,092 cells, 32 clusters)
- Marker peaks match cell type for the major classes: 16 clusters rank their own RNA markers first (OPC, COP,
  Astrocyte, Microglia, T cell, Vascular, Fibroblast, UL-IT, DL-NP, DL-CT, Mammillary body, MGE, CGE, LAMP5-LHX6,
  Midbrain-derived inhibitory, Upper rhombic lip with 1 gene only). Oligodendrocyte and DL-IT rank second behind a
  sibling (COP, UL-IT). Genes near top peaks are canonical: MAG/PRR18/OPALIN/S1PR5, GPR17/MYT1, GJB6/CSPG5,
  HCK/CSF1R/ITGAX, RUNX3, FEZF2/NEUROD6, LHX6/DLX5, SP9/DLX1.
- No match for regional or rare types: Ependymal (best Astrocyte), Choroid plexus (best Fibroblast/Vascular, top peak
  COL1A2), Amygdala, CA1-3, DG, Lower rhombic lip, Medium spiny neuron (1,664 up, best CA1-3), eccentric MSN,
  Striatal interneurons (best CGE), Cerebellar inhibitory. Thalamic excitatory and Upper rhombic lip: 1-5 up peaks.
  Miscellaneous and Splatter: no marker peak.
- Most non-matching clusters have few cells with measured ATAC among those sampled (Striatal inh 0/1068, Ependymal
  8/2000, eMSN 10/1377, Choroid 13/2000, MSN 73/2000); matching clusters have >= 113 (mostly 200-800). Exceptions:
  Amygdala 305/1022, CA1-3 284/410, Thalamic 201/2000 do not match. Not tested further.
- Depth still shapes the result: r = 0.86 between log median open peaks per cell and median log2fc. Mammillary body
  and Midbrain-derived inhibitory (5,300-5,500 open peaks per cell vs ~2,000) have 17,000-20,000 up peaks; CA1-3
  (1,272) has 9,452 down. Low-depth neuron clusters share generic peaks (ZFR, U2SURP, RBM26).
- Marker peaks are open in at most ~30-40% of the cells of their cluster (binary output, ~2,000 open peaks per cell).

## Findings (2026-11-27, oligodendrocyte lineage, `03_oligo_lineage.py`)
- Marker peaks: OPC 4,586, COP 3,303, Oligo 5,088. Only 26 are COP-only; 3,255 of the COP peaks are also Oligo peaks.
- Peaks gained in the lineage increase OPC < COP < Oligo: COP+Oligo peaks 2,219 / 2,329 (median pct 0.022 / 0.077 /
  0.095), Oligo-only peaks 1,439 / 1,559 (0.021 / 0.047 / 0.062). OPC-only peaks are lost already in COP
  (median 0.084 / 0.019 / 0.017).
- COP is not a distinct ATAC state here: no COP-specific peaks, and the GPR17 peak (COP / newly formed OL marker in
  mouse) is highest in OPC (0.254) and low in COP (0.060) and Oligo (0.071). Top COP peaks are near myelinating-OL
  genes (MAG, OPALIN, S1PR5, PRR18).
- COP has the fewest open peaks per cell (1,595; OPC 2,261, Oligo 1,962), so COP < Oligo may be partly depth.
- Not yet checked on cells with measured ATAC only.
