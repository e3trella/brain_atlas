# Region hierarchy for the enrolled samples

## Goal
Replace the five inferred location columns of the sample sheet (`RL_2`, `RL_3`, `RL3_1`, `RL3_2`, `RL_4`) with a
hierarchy that serves downstream analysis of the integrated atlas: three analysis levels without NA, plus a cleaned
copy of the location given in the original paper.

- `REGION_L1`: developmental division (Pallium, Subpallium, Mesencephalon, Choroid plexus)
- `REGION_L2`: structure type (within the pallium: cortex type)
- `REGION_L3`: region, the main working level for analysis
- `REGION_L4`: cleaned English name of `SUB_REGION_PRECISE`, record only

## Input
- `data/metadata/2026-11-11_brain_atlas.xlsx`, sheet `Sheet1`, rows with `Enrollment == Y` (499 samples, 23 datasets,
  24 values of `SUB_REGION_PRECISE`). Read-only.

## Outputs (`results/`)
- `region_map.tsv`: one row per `SUB_REGION_PRECISE` with `REGION_L1`-`REGION_L4`, number of samples, healthy samples,
  datasets, and the diseases present. Join to sample or cell metadata by `SUB_REGION_PRECISE`.
- `region_level_counts.tsv`: the same counts per value of `REGION_L1`, `REGION_L2` and `REGION_L3`.
- `2026-11-11_brain_atlas_region.tsv`: `Sheet1` of the sample sheet (all 889 rows) with `REGION_L1`-`REGION_L4`
  inserted after `SUB_REGION_PRECISE`. Only `Enrollment == Y` rows are filled; the other 390 rows are empty there.
  An `.xlsx` copy with the same name, keeping the second sheet, is written as well if `writexl` is installed.

## Validation
The script stops unless every enrolled sample has a `SUB_REGION_PRECISE` that is in the mapping, every mapping entry is
used, and no level is NA. Checked on 2026-11-12: 499 samples, 24 locations, 16 / 7 / 4 values at L3 / L2 / L1.

## How to run
```
./remote.sh run 'Rscript tasks/20261112_region_hierarchy/scripts/01_region_map.R'
./remote.sh run 'Rscript tasks/20261112_region_hierarchy/scripts/02_annotate_metadata.R'
```
The mapping itself is in `config.yaml` (`regions`, `l3_to_l2`, `l2_to_l1`); edit it there and rerun.

## Decisions
- 2026-11-12: Developmental origin is used only at L1. Cortical areas all derive from the pallium, so L2 uses cortex
  type (Neocortex, Mesocortex, Allocortex) and L3 uses areas.
- 2026-11-12: Labels contain no "/" so they are safe in file names and formulas. "Allocortex" is used in the broad
  sense: Hippocampus is allocortex proper, Entorhinal cortex is periallocortex. "Posterior parietal cortex" at L3
  includes the temporoparietal junction samples; L4 keeps the distinction.
- 2026-11-12: No lobe level. Frontal cortex would merge Prefrontal and Motor cortex, which differ in neuron composition.
- 2026-11-12: No NA. Samples whose paper gives a coarse location keep the coarse name (L4 "..., unspecified").
- 2026-11-12: Cerebral white matter is placed under Pallium and is its own L2 / L3 value (no neuronal somata, lobe
  unknown). Tissue type stays in `WG_TYPE`.
- 2026-11-12: Choroid plexus is its own L1 value because it is not brain parenchyma. All 5 samples are COVID-19 with
  no healthy control; they are kept in the mapping.
- 2026-11-12: Cingulate and insular cortex form Mesocortex (confirmed by Mike). Evidence from the papers:
  ASD_RNA_CNS samples are BA24 (sample folder names); Health_ATAC_CNS names ACC and FI (frontal agranular insular
  cortex) after the Allen Brain Reference Atlas, its Table S1 was not read; HD_RNA_NC (Lim 2022, GSE180928) says only
  "cingulate cortex" with no anterior / posterior or Brodmann area. Its 10 samples are L4 "Cingulate cortex,
  unspecified". An earlier paper of the same group and brain bank (Al-Dalahmah 2020) used anterior cingulate cortex,
  which is indirect evidence only. If they are posterior cingulate (BA23), they belong in Neocortex.
- 2026-11-12: Entorhinal cortex and Hippocampus are merged at L2 for sample size and kept apart at L3.
- 2026-11-12: Posterosuperior parietal cortex (1 sample) and the temporoparietal junction (5) are merged at L3 as
  "Posterior parietal cortex" (association cortex); Somatosensory cortex stays separate as primary sensory cortex.

## Notes for use
- Location is confounded with dataset and disease: 17 of 24 locations come from one dataset, and several diseases
  occur in one location only (MDD in DLPFC, Drug in substantia nigra, Huntington in striatum and cingulate cortex).
  Compare locations within Healthy samples and compare diseases within a location.
- In the sample sheet, `PUBLICATION` is the journal name; count papers with `DATASET` or `TITLE`.
- Problems in the old columns, not fixed here because `data/` is read-only: the 103 SNpc samples are coded in two
  different ways across `RL3_1` / `RL3_2` / `RL_4`; "Parietal cortex" appears in both `RL3_1` and `RL3_2`;
  choroid plexus has `WG_TYPE` = Grey Matter.
