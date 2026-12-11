# C3 and C7 vs all other microglia: FindMarkers (Wilcoxon, presto) on the log-normalised RNA data layer.
# Also: C7 vs other microglia within Drug_RNA_NC_1, per-dataset consistency of the top markers, and mean expression /
# percent expressing of the top markers in every subtype (for a dot plot).
suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
})
source("src/io.R")
cfg <- read_config()
set.seed(cfg$seed)
out <- file.path(task_dir(), "results")
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(cfg$obj)
meta <- readRDS(cfg$meta) |> as.data.frame()
stopifnot(identical(meta$cell, colnames(obj)))
rownames(meta) <- meta$cell
obj@meta.data <- meta
cat("object:", ncol(obj), "cells,", nrow(obj), "genes; RNA layers:", paste(Layers(obj[["RNA"]]), collapse = ", "), "\n")

st <- cfg$subtype_col
keep <- meta |>
  filter(!DISEASE %in% cfg$exclude_diseases, !.data[[st]] %in% c(cfg$exclude_subtypes, cfg$non_microglia),
         !DATA_MODALITY %in% cfg$exclude_modalities)
cat("microglia cells after exclusions:", nrow(keep), "\n")
features <- setdiff(rownames(obj), cfg$exclude_genes)

# Cells per subtype in each comparison
comparisons <- c(
  set_names(cfg$targets, cfg$targets),
  set_names(names(cfg$within_dataset), paste0(names(cfg$within_dataset), "__in_", unlist(cfg$within_dataset)))
)
cells_of <- function(name) {
  target <- comparisons[[name]]
  d <- keep
  if (str_detect(name, "__in_")) d <- d |> filter(.data[[cfg$dataset_col]] == cfg$within_dataset[[target]])
  # Reference = other microglia without any of the targets, so genes shared by C3 and C7 are not diluted
  list(target = d$cell[d[[st]] == target], ref = d$cell[!d[[st]] %in% cfg$targets], d = d)
}

composition <- imap(comparisons, \(target, name) {
  x <- cells_of(name)
  x$d |> count(subtype = as.character(.data[[st]])) |>
    mutate(comparison = name,
           role = case_when(subtype == target ~ "target", subtype %in% cfg$targets ~ "excluded", TRUE ~ "reference"))
}) |> bind_rows() |> relocate(comparison, role)
write_csv(composition, file.path(out, "tables", "comparison_cells.csv"))
print(composition |> group_by(comparison, role) |> summarise(cells = sum(n), .groups = "drop"))

run_fm <- function(cells1, cells2, feats = features, min_pct = cfg$min_pct) {
  # For a Seurat object, ident.1 / ident.2 take cell names
  FindMarkers(obj, assay = "RNA", ident.1 = cells1, ident.2 = cells2, features = feats, test.use = "wilcox",
              logfc.threshold = 0, min.pct = min_pct, only.pos = FALSE, verbose = FALSE) |>
    rownames_to_column("gene") |> as_tibble()
}

markers <- imap(comparisons, \(target, name) {
  x <- cells_of(name)
  cat(name, ": target", length(x$target), "cells, reference", length(x$ref), "cells\n")
  res <- run_fm(x$target, x$ref) |>
    mutate(comparison = name, marker = p_val_adj < cfg$padj & avg_log2FC >= cfg$logfc & pct.1 >= cfg$min_pct_target) |>
    arrange(desc(marker), desc(avg_log2FC))
  write_csv(res, file.path(out, "tables", paste0("markers_", name, ".csv")))
  cat("  genes tested:", nrow(res), "; markers (up):", sum(res$marker), "; down (padj, log2FC <= -", cfg$logfc, "):",
      sum(res$p_val_adj < cfg$padj & res$avg_log2FC <= -cfg$logfc & res$pct.2 >= cfg$min_pct_target), "\n")
  res
})
saveRDS(markers, file.path(out, "markers.rds"))

# Per-dataset consistency of the top up markers of the all-dataset comparisons
consistency <- map(cfg$targets, \(target) {
  top <- markers[[target]] |> filter(marker) |> slice_head(n = cfg$n_top_consistency) |> pull(gene)
  ds <- keep |> group_by(dataset = .data[[cfg$dataset_col]]) |>
    summarise(n_target = sum(.data[[st]] == target), n_ref = sum(!.data[[st]] %in% cfg$targets)) |>
    filter(n_target >= cfg$min_cells_dataset, n_ref >= cfg$min_cells_dataset)
  pmap(ds, \(dataset, n_target, n_ref) {
    d <- keep |> filter(.data[[cfg$dataset_col]] == dataset)
    run_fm(d$cell[d[[st]] == target], d$cell[!d[[st]] %in% cfg$targets], feats = top, min_pct = 0) |>
      transmute(target, dataset, n_target, n_ref, gene, avg_log2FC, pct.1, pct.2, p_val_adj)
  }) |> bind_rows()
}) |> bind_rows()
write_csv(consistency, file.path(out, "tables", "marker_consistency_by_dataset.csv"))
consistency |> group_by(target, gene) |>
  summarise(n_datasets = n(), n_up = sum(avg_log2FC > 0), .groups = "drop") |>
  group_by(target) |>
  summarise(datasets = max(n_datasets), genes = n(), genes_up_in_80pct = sum(n_up >= 0.8 * n_datasets)) |>
  print()

# Mean log-normalised expression and percent expressing of the top 20 up markers of each comparison, per subtype
top_genes <- map(markers, \(m) m |> filter(marker) |> slice_head(n = 20) |> pull(gene)) |> unlist() |> unique()
dat <- LayerData(obj, assay = "RNA", layer = "data")[top_genes, keep$cell, drop = FALSE]
grp <- as.character(keep[[st]])
dot <- map(sort(unique(grp)), \(g) {
  m <- dat[, grp == g, drop = FALSE]
  tibble(subtype = g, gene = top_genes, mean_expr = Matrix::rowMeans(m), pct = 100 * Matrix::rowMeans(m > 0))
}) |> bind_rows()
write_csv(dot, file.path(out, "tables", "top_markers_by_subtype.csv"))
cat("done\n")
