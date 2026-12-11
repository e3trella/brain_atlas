# Vascular annotation

Subtask of `tasks/20261209_vascular` (read its `CLAUDE.md` for the decisions on cells, datasets and count types).

## Goal
Annotate the Vascular cells of `../20261210_wnn` with `vasc_level1` (major type, doublets and contamination) from canonical
markers, then look at disease-related vascular states (activated, IFN, stress, ...). `vasc_level2` is not done in this step.

## Inputs
- `../20261210_wnn/results/vascular_wnn.rds` (29,456 cells; RNA = MIDAS `x_bc`, log-normalised) and `cell_meta.rds`.
- Marker panel: `level1_sets`, `contam_sets`, `state_sets` in `config.yaml` (canonical panel of the vascular task).
- Measured RNA (`data/processed/Atlas_20260721/merged_rna.h5ad`) only for the sample-level state comparison.

## Decisions
- (Mike, 2026-12-10) Only `vasc_level1` for now. Marker-based annotation only: no external reference data, no DotPlot of measured
  counts. Doublets and contamination are labelled (cells kept); sequencing depth is not used as evidence. After level1, look at the
  disease-related vascular states (activated, IFN, stress, ...).
- (Claude, 2026-12-10) Evidence per cluster: AddModuleScore of each set (`x_bc`), % of cells with score > 0, % of cells positive for
  both the Endothelial set and another set, cluster markers (Wilcoxon), dataset / sample concentration, scANVI supercluster.
- (Claude, 2026-12-10) level1 is assigned per res 1.0 cluster (`level1_map` in config), not res 0.5: res 0.5 cluster 6 is two
  different contaminations (res 1.0 clusters 11 and 17). Otherwise res 1.0 clusters nest in res 0.5 clusters.
- (Claude, 2026-12-10) % of cells with score > 0 is not specific (Neuron set > 0 in ~25% of the EC cells); cluster mean scores, panel
  detection and markers were used for the calls. Co-positive Endothelial + Pericyte was used for the doublet call.
- (Claude, 2026-12-10) States, sample level (parent rule: measured counts): pseudobulk per sample x level1 with >= 20 cells, snATAC-only
  cells left out; state score = mean over the set genes of logCPM z-scored across the pseudobulks of the same level1; each disease vs
  Healthy within a dataset with >= 3 samples per group, `lm(score ~ disease)` (+ `REGION_L3` when the dataset has > 1 region with both
  groups, as in `20261204_vascular_pb_de`); BH within level1 x state. Exploratory; parameters in config.
- (Mike, 2026-12-10) Cluster-defined states at res 1.0: Activated = EC clusters 14 + 16, Hypoxia = EC clusters 0 + 6 (Mike named 0 and
  2; 2 is Doublet_EC_Mural, and 0 and 6 are the two EC clusters with the highest Hypoxia scores, so 6 was used, agreed by Mike).
  Compare their fraction among the sample's Endothelial cells between disease and Healthy.
- (Claude, agreed by Mike, 2026-12-10) State fractions: denominator = Endothelial cells of the sample; samples with >= 20 EC; all cells
  counted (labels only, no expression, so snATAC-only cells are included); quasibinomial GLM
  `cbind(n_state, n_EC - n_state) ~ disease` (+ region as above) within dataset, >= 3 samples per group; BH within state. Each cluster is
  also tested alone (C0, C6, C14, C16).

## Steps and how to run
```
./remote.sh bg -T tasks/20261209_vascular/20261210_annotation evidence 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261210_annotation/scripts/01_evidence.R'
./remote.sh run 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261210_annotation/scripts/diag/res1_markers.R'   # printed only; optional cluster ids
./remote.sh run 'OMP_NUM_THREADS=4 Rscript tasks/20261209_vascular/20261210_annotation/scripts/02_level1_labels.R'
./remote.sh bg -T tasks/20261209_vascular/20261210_annotation states 'OMP_NUM_THREADS=8 Rscript tasks/20261209_vascular/20261210_annotation/scripts/03_states.R'
./remote.sh run 'OMP_NUM_THREADS=1 Rscript tasks/20261209_vascular/20261210_annotation/scripts/04_state_proportions.R'
```
- `01_evidence.R` (~2 min) -> `results/cell_scores.rds` (cell x set module scores, all sets), `results/evidence/`
  (`set_scores_res.<r>.csv`, `copositive_EC_res.<r>.csv`, `composition_res.<r>.csv`, `dotplot_panel_res.<r>.csv`, `markers_res0.5.csv`,
  `top_markers_res0.5.csv`, `plots/`).
- `02_level1_labels.R` -> `results/level1/cell_labels.rds` (cell, batch, `wsnn_res.1`, `vasc_level1`; the label table for later subtasks),
  `label_counts.csv`, `label_scores.csv`, `cells_per_sample.csv`, `label_pct_by_dataset.csv`, `umap_level1.png`, `dotplot_level1.{png,pdf}`.
- `03_states.R` -> `results/states/`: cell level `cluster_state_scores.csv`, `state_high_cells_origin.csv`, `cluster_state_pct_high.png`,
  `umap_states.png`, `dotplot_state_genes.png`; sample level `pb_measured_level1.rds`, `pb_state_scores.csv`, `state_disease_contrasts.csv`,
  `state_gene_lfc.csv`, `state_disease_heatmap.png`.
- `04_state_proportions.R` (seconds) -> `results/state_props/`: `sample_counts.csv` (EC and cluster counts per sample),
  `state_prop_contrasts.csv`, `state_prop_by_sample.png`.

## vasc_level1 (2026-12-10, first version, for Mike's check)
| vasc_level1 | res 1.0 clusters | cells | % | samples | evidence |
|---|---|---|---|---|---|
| Endothelial | 0, 1, 4, 5, 6, 9, 14, 16 | 14,452 | 49.1 | 403 | CLDN5, FLT1, VWF, PECAM1; Endothelial score 1.29 |
| Pericyte | 3, 8, 12, 13 | 6,514 | 22.1 | 408 | PDGFRB, RGS5, KCNJ8, ABCC9; 12 has lower scores but NOTCH3, PDGFRB, SLC6A12, SLC38A11 |
| SMC | 7 | 1,676 | 5.7 | 250 | ACTA2, MYH11, TAGLN, DES, MYOCD, LMOD1 |
| Doublet_EC_Mural | 2, 10 | 3,772 | 12.8 | 265 | Endothelial and Pericyte sets positive in the same cells (82%, 89%) |
| Contam_Neural | 11 | 1,456 | 4.9 | 252 | KCNIP4, NRXN1, GRIA2, CAMK2A (neuron), PTPRZ1, TNR (OPC), ADGRV1 (astrocyte) |
| Contam_Oligo | 15 | 844 | 2.9 | 225 | MBP 92%, PLP1 96%, ST18; scANVI calls 27% COP and 10% Oligodendrocyte |
| Contam_Myeloid | 18 | 264 | 0.9 | 141 | CD163, MRC1, CSF1R, TLR2, CD86 (PVM / microglia); scANVI 13% Microglia |
| Contam_FibroChP | 17 | 478 | 1.6 | 118 | fibroblast (CEMIP, C7, FBLN1, SLC4A4, ABCA9) + choroid plexus (TTR, CLIC6, HTR2C, PRLR) |

- 21,906 cells are kept as vascular types (Endothelial + Pericyte + SMC, 74.4%).
- Doublet_EC_Mural: cluster 2 (= res 0.5 cluster 5) markers are not doublet-specific (IFITM1/2/3, LGALS1, CEBPD, TIMP1, MT1A, ribosomal);
  cluster 10 (= res 0.5 cluster 9; 50% MDD_RNA_NC) has capillary EC (CA4, SLCO1A2) with pericyte genes (SLC6A1, NOTCH3, TRPC3). On the UMAP
  both lie between the EC and pericyte bodies. Physical EC-pericyte doublets are common in brain vascular data, but a mixed EC-pericyte
  state cannot be excluded from the markers.
- Contam_FibroChP: 210 of its 478 cells are snATAC-only (Health_ATAC_CNS, 60% of that dataset's Vascular cells), so their RNA is
  MIDAS-predicted; the snRNA cells give the same markers. No other cluster is fibroblast: LUM <= 10% and PDGFRA <= 6% everywhere.
  DCN and COL1A2 in Pericyte are pericyte expression.
## Vascular states (2026-12-10, exploratory)
Cell level (`x_bc`, 22,642 Endothelial / Pericyte / SMC cells; state-high = top 5% within level1; `cluster_state_pct_high.png`,
`dotplot_state_genes.png`):
- No cluster is a disease state: in Endothelial and Pericyte the state-high cells of each set come from 120-198 samples, no dataset
  > 25%, no sample > 17% (Proliferation and SMC have fewer cells: 11-67 samples, top dataset up to 35% / 58%). Proliferation genes are almost absent (MKI67 / TOP2A / CENPF; 56 EC and 81 pericyte cells above 0).
- States follow the EC subgroups: arterial EC 16 has the highest Activated (VCAM1, CXCL2), HSP (29% state-high) and IEG (24%) cells;
  EC 14 (venous-like, res 0.5 cluster 2) has SELE, VCAM1, ICAM1 (Activated 11%); EC 5 and 9 have IFN genes (IFI44L, MX1, ISG15);
  EC 0 and 6 have Hypoxia (ADM, LDHA, PGK1) and MHC-II (HLA-DRB1, CD74). Pericyte 12 has the most Activated pericytes (13%),
  pericyte 8 / 13 and SMC the IEG / HSP genes (JUNB, EGR1, HSPB1). So the Activated score partly measures arteriovenous position
  (VCAM1, SELE are venous / arterial EC genes), and should be compared within an EC subtype once level2 exists.

Sample level (measured counts; 336 pseudobulks with >= 20 cells: Endothelial 204, Pericyte 119, SMC 13). 13 dataset x disease contrasts
are testable (Endothelial 9, Pericyte 4, SMC 0); `state_disease_contrasts.csv`, `state_disease_heatmap.png`, genes in `state_gene_lfc.csv`.
FDR < 0.05 (delta in z units of the state score):
- Drug_RNA_NC_1 Endothelial Hypoxia +0.48 (FDR 6e-4; ADM log2 +1.64, LDHA +0.92, PGK1 +0.73), matching the hypoxia genes found with
  measured counts in `20261204_vascular_pb_de`.
- Drug_RNA_NC_1 Pericyte IEG +0.84 (FDR 0.004; EGR1 +2.1, JUNB +2.0, FOS +1.2) and Activated +0.34 (FDR 0.05; SOCS3 +1.5, TNFAIP3 +0.46).
- MDD_RNA_NC Pericyte IEG -1.14 (FDR 0.005; FOS -3.2, JUNB -2.6, EGR1 -2.4); Endothelial IEG -1.06 (p 0.01, FDR 0.09). Same direction
  as the IEG genes down with measured counts in `20261204_vascular_pb_de`.
- PDAD_RNA_NA AD Endothelial MHC-II -1.49 (FDR 0.04; 4 vs 4 samples; HLA-DRB1 -2.6, CD74 -2.0).
- Drug_RNA_NC_1 Endothelial Activated is not changed (delta +0.08): ICAM1 -0.45 and VCAM1 -0.55, only SOCS3 (+1.0) and TNFAIP3 (+0.46)
  up. The ICAM1-led inflammatory program of the pooled Vascular x_bc DE in `20261204_vascular_pb_de` is therefore not seen in clean
  EC with measured counts; the pooled analysis also contained doublets and contamination. Not resolved here.
- IEG and HSP levels in post-mortem tissue depend on agonal state and post-mortem interval, which are not modelled.

## Cluster-defined state fractions (2026-12-10, exploratory)
Activated = EC C14 + C16, Hypoxia = EC C0 + C6, as a fraction of the sample's EC (14,452 EC; 204 samples with >= 20 EC; 9 contrasts:
ALSFTLD ALS / FTLD, ASD, Drug, MDD, PD_RNA_Brain, PD_RNA_MN, PDAD AD / PD). `state_prop_contrasts.csv`, `state_prop_by_sample.png`.
- No contrast has FDR < 0.05, for the two states or for any single cluster.
- Nominal p < 0.05: Drug_RNA_NC_1 Hypoxia up (median 0 -> 0.058, log OR +1.52, p 0.023, FDR 0.18), driven by C0 (median 0 -> 0.04,
  p 0.03); this matches the Drug EC Hypoxia score up with measured counts above. ALSFTLD C0 down in ALS and FTLD (p 0.02-0.03), but
  the dataset has only 3 Healthy samples with >= 20 EC.
- The fractions depend strongly on the dataset: C0 + C6 is ~0 in Drug / ASD / MDD Healthy samples but 0.4-0.7 in PD_RNA_MN,
  PD_RNA_Brain and PDAD; C14 + C16 is ~0 in MDD_RNA_NC. These clusters therefore also carry dataset / protocol / region differences,
  and the quasibinomial dispersion is high (2-30), i.e. sample-to-sample variation is far above binomial. Within-dataset contrasts
  avoid the dataset effect but leave little power with 3-19 samples per group.
- C14 + C16 is arterial + venous-like EC, so the Activated fraction also reads as the large-vessel EC fraction of the sample.

## Notes for level2
- EC subgroups seen in the markers (for level2, not used yet): res 0.5 cluster 11 / res 1.0 16 arterial (GJA5, VEGFC, FBLN5, ELN, ARL15;
  also VCAM1, CXCL2, PTGS2); res 0.5 cluster 2 venous-like (TSHZ2, ADGRG6, PLA2G4A); res 0.5 cluster 0 metallothionein / IFI27 / IL32.
