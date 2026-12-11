# 01_evidence.R (bg): evidence for vasc_level1 on the vascular WNN object (MIDAS x_bc).
# Module scores of the level1, contamination and state sets per cell; per-cluster summaries, co-positive fractions,
# cluster markers, DotPlot data and dataset / disease composition at the resolutions in config.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results/evidence"); dir.create(file.path(out, "plots"), recursive = TRUE, showWarnings = FALSE)
set.seed(cfg$seed)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

obj <- readRDS(cfg$wnn_object)
DefaultAssay(obj) <- "RNA"
res_cols <- paste0("wsnn_res.", cfg$resolutions)
log_msg("object: ", ncol(obj), " cells")

# Module scores (x_bc, log-normalised) ----
sets <- c(cfg$level1_sets, cfg$contam_sets, cfg$state_sets)
stopifnot(all(unlist(sets) %in% rownames(obj)))
obj <- AddModuleScore(obj, features = sets, name = "score_", seed = cfg$seed)
sc_cols <- paste0("score_", seq_along(sets))
scores <- obj@meta.data |>
  tibble::as_tibble(rownames = "cell") |>
  select(cell, all_of(sc_cols)) |>
  rename_with(\(x) names(sets)[match(x, sc_cols)], all_of(sc_cols))
saveRDS(scores, file.path(td, "results/cell_scores.rds"))
log_msg("scores: ", paste(names(sets), collapse = ", "))

cm <- readRDS(cfg$cell_meta) |> left_join(scores, by = "cell")
stopifnot(identical(cm$cell, colnames(obj)))
l1 <- names(cfg$level1_sets); ct <- names(cfg$contam_sets)

for (r in res_cols) {
  rr <- sub("wsnn_", "", r)
  # Mean score and fraction of positive cells per cluster
  long <- cm |>
    select(cluster = all_of(r), all_of(c(l1, ct))) |>
    pivot_longer(-cluster, names_to = "set", values_to = "score")
  summ <- long |>
    summarise(mean_score = round(mean(score), 3), pct_pos = round(100 * mean(score > cfg$score_positive), 1),
              .by = c(cluster, set)) |>
    arrange(cluster)
  write_csv(summ, file.path(out, paste0("set_scores_", rr, ".csv")))

  # Co-positive fractions: Endothelial with each other set (doublet check), per cluster
  pos <- cm |> mutate(across(all_of(c(l1, ct)), \(x) x > cfg$score_positive))
  co <- purrr::map(setdiff(c(l1, ct), "Endothelial"), \(s)
    pos |> summarise(pct_EC = round(100 * mean(Endothelial), 1),
                     pct_set = round(100 * mean(.data[[s]]), 1),
                     pct_both = round(100 * mean(Endothelial & .data[[s]]), 1),
                     .by = all_of(r)) |>
      mutate(set = s)) |>
    bind_rows() |> rename(cluster = all_of(r)) |> arrange(cluster, set)
  write_csv(co, file.path(out, paste0("copositive_EC_", rr, ".csv")))

  # Dataset / disease / modality composition
  comp <- cm |>
    summarise(n_cells = n(), n_samples = n_distinct(batch), n_datasets = n_distinct(DATASET),
              top_dataset = names(which.max(table(DATASET))), top_dataset_frac = round(max(table(DATASET)) / n(), 2),
              top_sample = names(which.max(table(batch))), top_sample_frac = round(max(table(batch)) / n(), 2),
              frac_Healthy = round(mean(DISEASE == "Healthy"), 2),
              frac_snATAC = round(mean(DATA_MODALITY == "snATAC"), 2),
              .by = all_of(r)) |>
    rename(cluster = all_of(r)) |> arrange(cluster)
  write_csv(comp, file.path(out, paste0("composition_", rr, ".csv")))

  # DotPlot of the level1 panel (data kept as csv)
  dp <- DotPlot(obj, features = cfg$dotplot_genes, group.by = r) + RotatedAxis() + labs(title = r)
  ggsave(file.path(out, "plots", paste0("dotplot_panel_", rr, ".png")), dp,
         width = 11, height = 2 + 0.25 * n_distinct(cm[[r]]), dpi = 150)
  write_csv(mutate(dp$data, across(where(is.numeric), \(x) round(x, 3))), file.path(out, paste0("dotplot_panel_", rr, ".csv")))

  # Score violins per cluster
  p <- ggplot(long, aes(cluster, score, fill = cluster)) +
    geom_violin(scale = "width", linewidth = 0.2) +
    geom_hline(yintercept = cfg$score_positive, linewidth = 0.2, linetype = 2) +
    facet_wrap(~ factor(set, c(l1, ct)), ncol = 2, scales = "free_y") +
    theme_classic(base_size = 8) + theme(legend.position = "none")
  ggsave(file.path(out, "plots", paste0("score_violin_", rr, ".png")), p, width = 10, height = 10, dpi = 150)
  log_msg(r, ": summaries written")
}

# Cluster markers at the level1 resolution ----
r <- paste0("wsnn_res.", cfg$level1_res)
Idents(obj) <- r
mk <- FindAllMarkers(obj, only.pos = TRUE, logfc.threshold = cfg$markers$logfc_threshold, min.pct = cfg$markers$min_pct,
                     max.cells.per.ident = cfg$markers$max_cells_per_ident, random.seed = cfg$seed, verbose = FALSE)
write_csv(mk, file.path(out, paste0("markers_res", cfg$level1_res, ".csv")))
top <- mk |> filter(p_val_adj < 0.05) |> slice_max(avg_log2FC, n = cfg$markers$n_top, by = cluster) |>
  summarise(top_markers = paste(gene, collapse = ", "), .by = cluster)
write_csv(top, file.path(out, paste0("top_markers_res", cfg$level1_res, ".csv")))
log_msg("markers: ", nrow(mk), " rows")

# Score UMAPs ----
umap_score <- function(s) {
  d <- arrange(cm, .data[[s]])
  ggplot(d, aes(wnn.umap_1, wnn.umap_2, colour = .data[[s]])) +
    geom_point(size = 0.2, stroke = 0) + scale_colour_viridis_c() +
    labs(title = s, x = NULL, y = NULL, colour = NULL) +
    theme_classic(base_size = 8) + theme(axis.text = element_blank(), axis.ticks = element_blank())
}
ggsave(file.path(out, "plots", "umap_scores_level1_contam.png"), wrap_plots(lapply(c(l1, ct), umap_score), ncol = 4),
       width = 14, height = 8, dpi = 150)
ggsave(file.path(out, "plots", "umap_scores_states.png"), wrap_plots(lapply(names(cfg$state_sets), umap_score), ncol = 4),
       width = 14, height = 8, dpi = 150)
log_msg("done")
