# 02_evidence.R <EC|Mural> (bg): evidence for vasc_level2 on one branch object (MIDAS x_bc).
# Module scores of the zonation, level1, contamination and state sets; per-cluster summaries, dataset composition,
# level1 / parent-cluster origin, DotPlots and markers at the resolutions in config; UMAPs.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork) })
cfg <- read_config(); td <- task_dir()
br <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(br %in% names(cfg$branches))
bd <- file.path(td, "results", br); out <- file.path(bd, "evidence")
dir.create(file.path(out, "plots"), recursive = TRUE, showWarnings = FALSE)
acfg <- yaml::read_yaml(cfg$annotation_config)
set.seed(cfg$seed)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

obj <- readRDS(file.path(bd, paste0(br, "_wnn.rds")))
DefaultAssay(obj) <- "RNA"
cm <- readRDS(file.path(bd, "cell_meta.rds"))
stopifnot(identical(cm$cell, colnames(obj)))
res_cols <- paste0("wsnn_res.", cfg$wnn$resolutions)
stopifnot(all(res_cols %in% names(cm)))
log_msg(br, ": ", ncol(obj), " cells")

# Module scores ----
sets <- c(cfg$zonation_sets, acfg$level1_sets, acfg$contam_sets, acfg$state_sets)
stopifnot(all(unlist(sets) %in% rownames(obj)), all(cfg$dotplot_genes[[br]] %in% rownames(obj)))
obj <- AddModuleScore(obj, features = sets, name = "score_", seed = cfg$seed)
sc_cols <- paste0("score_", seq_along(sets))
scores <- obj@meta.data |>
  tibble::as_tibble(rownames = "cell") |>
  select(cell, all_of(sc_cols)) |>
  rename_with(\(x) names(sets)[match(x, sc_cols)], all_of(sc_cols))
saveRDS(scores, file.path(out, "cell_scores.rds"))
cm <- left_join(cm, scores, by = "cell")
log_msg("scores: ", paste(names(sets), collapse = ", "))

# Per-resolution summaries ----
for (r in res_cols) {
  rr <- sub("wsnn_", "", r)
  cm |>
    summarise(n_cells = n(), across(all_of(names(sets)), \(x) round(mean(x), 3)), .by = all_of(r)) |>
    rename(cluster = all_of(r)) |> arrange(cluster) |>
    write_csv(file.path(out, paste0("set_scores_", rr, ".csv")))

  cm |>
    summarise(n_cells = n(), n_samples = n_distinct(batch), n_datasets = n_distinct(DATASET),
              top_dataset = names(which.max(table(DATASET))), top_dataset_frac = round(max(table(DATASET)) / n(), 2),
              top_sample = names(which.max(table(batch))), top_sample_frac = round(max(table(batch)) / n(), 2),
              frac_Healthy = round(mean(DISEASE == "Healthy"), 2),
              frac_snATAC = round(mean(DATA_MODALITY == "snATAC"), 2),
              .by = all_of(r)) |>
    rename(cluster = all_of(r)) |> arrange(cluster) |>
    write_csv(file.path(out, paste0("composition_", rr, ".csv")))

  # % of each dataset's branch cells in each cluster (rows sum to 100)
  cm |>
    count(DATASET, cluster = .data[[r]]) |>
    mutate(pct = round(100 * n / sum(n), 1), n_dataset = sum(n), .by = DATASET) |>
    select(-n) |>
    pivot_wider(names_from = cluster, values_from = pct, values_fill = 0, names_sort = TRUE) |>
    write_csv(file.path(out, paste0("dataset_pct_", rr, ".csv")))

  # Origin: vasc_level1 and parent res 1.0 cluster
  cm |>
    count(cluster = .data[[r]], vasc_level1, parent_res1) |>
    mutate(pct_of_cluster = round(100 * n / sum(n), 1), .by = cluster) |>
    arrange(cluster, desc(n)) |>
    write_csv(file.path(out, paste0("level1_pct_", rr, ".csv")))

  dp <- DotPlot(obj, features = cfg$dotplot_genes[[br]], group.by = r) + RotatedAxis() + labs(x = NULL, y = NULL, title = r)
  ggsave(file.path(out, paste0("dotplot_", rr, ".png")), dp,
         width = 3 + 0.27 * length(cfg$dotplot_genes[[br]]), height = 2 + 0.25 * n_distinct(cm[[r]]), dpi = 150)
  write_csv(mutate(dp$data, across(where(is.numeric), \(x) round(x, 3))), file.path(out, paste0("dotplot_", rr, ".csv")))
  log_msg(r, ": summaries written")
}

# Markers ----
for (mr in cfg$marker_res) {
  r <- paste0("wsnn_res.", mr)
  Idents(obj) <- r
  mk <- FindAllMarkers(obj, only.pos = TRUE, logfc.threshold = cfg$markers$logfc_threshold, min.pct = cfg$markers$min_pct,
                       max.cells.per.ident = cfg$markers$max_cells_per_ident, random.seed = cfg$seed, verbose = FALSE)
  write_csv(mk, file.path(out, paste0("markers_res", mr, ".csv")))
  mk |> filter(p_val_adj < 0.05) |> slice_max(avg_log2FC, n = cfg$markers$n_top, by = cluster) |>
    summarise(top_markers = paste(gene, collapse = ", "), .by = cluster) |>
    arrange(cluster) |>
    write_csv(file.path(out, paste0("top_markers_res", mr, ".csv")))
  log_msg("markers res ", mr, ": ", nrow(mk), " rows")
}

# UMAPs ----
theme_umap <- theme_classic(base_size = 8) + theme(axis.text = element_blank(), axis.ticks = element_blank())
umap_cl <- function(r) {
  pos <- summarise(cm, across(c(wnn.umap_1, wnn.umap_2), median), .by = all_of(r))
  ggplot(cm, aes(wnn.umap_1, wnn.umap_2, colour = .data[[r]])) +
    geom_point(size = 0.2, stroke = 0) +
    geom_text(data = pos, aes(label = .data[[r]]), colour = "black", size = 2.5) +
    labs(title = r, x = NULL, y = NULL) + theme_umap + theme(legend.position = "none")
}
ggsave(file.path(out, "plots", "umap_clusters.png"), wrap_plots(lapply(res_cols, umap_cl), ncol = 3),
       width = 13, height = 8.5, dpi = 150)

umap_score <- function(s) {
  ggplot(arrange(cm, .data[[s]]), aes(wnn.umap_1, wnn.umap_2, colour = .data[[s]])) +
    geom_point(size = 0.2, stroke = 0) + scale_colour_viridis_c() +
    labs(title = s, x = NULL, y = NULL, colour = NULL) + theme_umap
}
score_sets <- c(names(cfg$zonation_sets), setdiff(names(acfg$level1_sets), "Fibroblast"), names(acfg$state_sets))
ggsave(file.path(out, "plots", "umap_scores.png"), wrap_plots(lapply(score_sets, umap_score), ncol = 5),
       width = 17, height = 3.3 * ceiling(length(score_sets) / 5), dpi = 150)

umap_meta <- function(v) {
  ggplot(cm, aes(wnn.umap_1, wnn.umap_2, colour = .data[[v]])) +
    geom_point(size = 0.2, stroke = 0) +
    guides(colour = guide_legend(override.aes = list(size = 2), ncol = 1)) +
    labs(title = v, x = NULL, y = NULL, colour = NULL) + theme_umap + theme(legend.text = element_text(size = 5))
}
ggsave(file.path(out, "plots", "umap_meta.png"),
       wrap_plots(lapply(c("DATASET", "DISEASE", "REGION_L2", "vasc_level1", "DATA_MODALITY", "parent_res1"), umap_meta), ncol = 3),
       width = 16, height = 9, dpi = 150)
log_msg("done")
