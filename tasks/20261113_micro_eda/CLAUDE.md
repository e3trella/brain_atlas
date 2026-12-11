# Microglia EDA

This folder holds the exploratory analysis of microglia in the brain atlas. `TASK.md` here is the first-pass EDA of the
WNN object (2026-11-13); every dated subfolder is a subtask that builds on it. The rules below apply to all new work in
this folder, on top of the project-wide `AGENTS.md` and `CLAUDE.md`.

## Data

| | Path | Content |
|---|---|---|
| Seurat object | `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds` | 122,388 cells; RNA and ATAC assays, WNN and MIDAS reductions |
| Metadata | `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds` | data.table, one row per cell, cell names in column `cell` |

Put both paths in the subtask's `config.yaml` as `obj` and `meta`.

### Replace `obj@meta.data` with the metadata file

`obj@meta.data` contains errors. Never use it. Use the metadata file for every cell label (`DISEASE`, `mg_level1/2/3`,
`DATASET`, `REGION_L*`, ...):

```r
obj  <- readRDS(cfg$obj)
meta <- readRDS(cfg$meta)
stopifnot(identical(meta$cell, colnames(obj)))
obj@meta.data <- data.frame(meta, row.names = meta$cell, check.names = FALSE)
```

When a step needs only cell labels (counts, proportions, sample lists), read the metadata file alone and do not load the
4.6 GB object.

### Cells excluded

Exclude these cells from every new analysis:

- `DISEASE %in% c("Huntington", "Alcohol")`
- `mg_level3 == "C11_IRF4_striatum"`

Record them in `config.yaml` with the key names the existing subtasks use, and filter on the metadata before subsetting the
object:

```yaml
exclude_diseases: [Huntington, Alcohol]    # DISEASE
exclude_subtypes: [C11_IRF4_striatum]      # mg_level3
```

```r
meta <- meta |> filter(!DISEASE %in% cfg$exclude_diseases, !mg_level3 %in% cfg$exclude_subtypes)
obj  <- subset(obj, cells = meta$cell)
```

After this filter 120,260 of 122,388 cells and 455 of 474 samples remain. If `DISEASE` or `mg_level3` is a factor, drop
the unused levels after filtering so they do not appear as empty groups in tables and plots.

The first-pass EDA in `TASK.md` (2026-11-13) was run before this rule and still includes Alcohol and C11; its outputs are
not rerun.

## Known properties of the data

Found in earlier tasks of this folder; take them into account when planning a new analysis.

- `mg_level1` separates Microglia from two non-microglia clusters: `C5_T_NK_CD8` (T/NK cells) and `C8_BAM_LYVE1`
  (border-associated macrophages). Decide per analysis whether they are kept, and state it in `TASK.md`.
- snATAC-only cells (`DATA_MODALITY == "snATAC"`, all from the healthy dataset Health_ATAC_CNS) have RNA predicted by
  MIDAS, not measured. Analyses of RNA expression, especially disease comparisons, usually exclude them.
