# 03_level2_labels.R (bg): vasc_level2 for all Vascular cells.
# EC: zonation per cell from the arterial / capillary / venous module scores (thresholds from reference clusters, see config).
# Mural: vasc_level1 (Pericyte / SMC). Flagged branch clusters -> Doublet / LowInfo. Cells outside the two branches keep vasc_level1.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results/level2"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
r <- paste0("wsnn_res.", cfg$label_res)
sc <- unlist(cfg$zonation_score_cols); segs <- names(sc)

read_branch <- function(br) {
  f <- cfg$cluster_flags[[br]]
  flags <- tibble(flag = rep(names(f), lengths(f)), cluster = as.character(unlist(f)))
  readRDS(file.path(td, "results", br, "cell_meta.rds")) |>
    mutate(branch = br, cluster = as.character(.data[[r]])) |>
    left_join(readRDS(file.path(td, "results", br, "evidence/cell_scores.rds")), by = "cell") |>
    left_join(flags, by = "cluster")
}
ec <- read_branch("EC"); mu <- read_branch("Mural")

# EC zonation ----
ref <- tibble(segment = rep(names(cfg$zonation_ref), lengths(cfg$zonation_ref)),
              cluster = as.character(unlist(cfg$zonation_ref)))
stopifnot(setequal(ref$segment, segs))
thr <- purrr::map_dfr(segs, \(s) {
  x <- ec[[sc[[s]]]]
  bg <- ec$cluster %in% ref$cluster[ref$segment != s]
  own <- ec$cluster %in% ref$cluster[ref$segment == s]
  t <- unname(quantile(x[bg], cfg$bg_quantile))
  tibble(segment = s, score = sc[[s]], threshold = round(t, 3), n_background = sum(bg),
         pct_own_ref_pass = round(100 * mean(x[own] > t), 1), pct_all_EC_pass = round(100 * mean(x > t), 1))
})
write_csv(thr, file.path(out, "thresholds.csv")); print(as.data.frame(thr))

pass <- sapply(segs, \(s) ec[[sc[[s]]]] > thr$threshold[thr$segment == s])
npass <- rowSums(pass)
ec <- ec |>
  mutate(zonation_pass = apply(pass, 1, \(p) if (any(p)) paste(segs[p], collapse = "+") else "none"),
         zonation = case_when(npass == 0 ~ "Unassigned", npass > 1 ~ "Mixed", TRUE ~ segs[max.col(pass)]),
         vasc_level2 = coalesce(flag, paste0("EC_", zonation)))
mu <- mu |> mutate(zonation_pass = NA_character_, vasc_level2 = coalesce(flag, vasc_level1))

# All Vascular cells ----
lvl <- c(paste0("EC_", c("Arterial", "Capillary", "Venous", "Mixed", "Unassigned")), "Pericyte", "SMC", "Doublet", "LowInfo")
l1 <- readRDS(cfg$level1_labels) |> select(cell, vasc_level1)
br <- bind_rows(ec, mu) |>
  select(cell, branch, branch_cluster = cluster, zonation_pass, vasc_level2, all_of(unname(sc)))
lab <- l1 |>
  left_join(br, by = "cell") |>
  mutate(vasc_level2 = factor(coalesce(vasc_level2, as.character(vasc_level1)),
                              c(lvl, setdiff(levels(l1$vasc_level1), c("Endothelial", "Pericyte", "SMC")))))
cm1 <- readRDS(sub("vascular_wnn.rds", "cell_meta.rds", cfg$parent_object, fixed = TRUE)) |>
  select(cell, batch, DATASET, DISEASE, DATA_MODALITY)
lab <- left_join(lab, cm1, by = "cell")
stopifnot(nrow(lab) == nrow(l1), !anyNA(lab$vasc_level2), !anyNA(lab$batch))
saveRDS(select(lab, cell, batch, vasc_level1, branch, branch_cluster, vasc_level2, zonation_pass, all_of(unname(sc))),
        file.path(out, "cell_labels.rds"))

# Tables ----
cnt <- lab |>
  summarise(n_cells = n(), n_samples = n_distinct(batch), n_datasets = n_distinct(DATASET),
            top_dataset = names(which.max(table(DATASET))), top_dataset_frac = round(max(table(DATASET)) / n(), 2),
            .by = vasc_level2) |>
  arrange(vasc_level2)
write_csv(cnt, file.path(out, "label_counts.csv")); print(as.data.frame(cnt))
ec |> count(zonation_pass, name = "n_cells") |> arrange(desc(n_cells)) |> write_csv(file.path(out, "zonation_pass_counts.csv"))
bind_rows(ec, mu) |>
  count(branch, branch_cluster = cluster, vasc_level2) |>
  mutate(pct_of_cluster = round(100 * n / sum(n), 1), .by = c(branch, branch_cluster)) |>
  arrange(branch, as.integer(branch_cluster), desc(n)) |>
  write_csv(file.path(out, "label_by_branch_cluster.csv"))
# Zonation shares among assigned EC (Arterial / Capillary / Venous / Mixed / Unassigned) per dataset
ec |> filter(is.na(flag)) |>
  count(DATASET, zonation) |>
  mutate(pct = round(100 * n / sum(n), 1), n_EC = sum(n), .by = DATASET) |>
  select(-n) |>
  pivot_wider(names_from = zonation, values_from = pct, values_fill = 0) |>
  write_csv(file.path(out, "zonation_pct_by_dataset.csv"))
lab |> count(batch, DATASET, DISEASE, vasc_level2) |>
  pivot_wider(names_from = vasc_level2, values_from = n, values_fill = 0) |>
  write_csv(file.path(out, "cells_per_sample.csv"))

# Plots ----
pal <- c(EC_Arterial = "#C0392B", EC_Capillary = "#3B6FB6", EC_Venous = "#5FA052", EC_Mixed = "#C9B037",
         EC_Unassigned = "#9E9E9E", Doublet = "#7A4EA3", LowInfo = "#6B4C2A")
ecp <- mutate(ec, vasc_level2 = factor(vasc_level2, intersect(lvl, unique(vasc_level2))))
th <- setNames(thr$threshold, thr$segment)
scatter <- function(x, y) {
  ggplot(ecp, aes(.data[[sc[[x]]]], .data[[sc[[y]]]], colour = vasc_level2)) +
    geom_point(size = 0.2, stroke = 0, alpha = 0.6) +
    geom_vline(xintercept = th[[x]], linetype = 2, linewidth = 0.3) +
    geom_hline(yintercept = th[[y]], linetype = 2, linewidth = 0.3) +
    scale_colour_manual(values = pal) + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(x = sc[[x]], y = sc[[y]], colour = NULL) + theme_classic(base_size = 8)
}
ggsave(file.path(out, "score_scatter.png"),
       scatter("Arterial", "Venous") + scatter("Capillary", "Arterial") + scatter("Capillary", "Venous") +
         plot_layout(guides = "collect"), width = 13, height = 4, dpi = 150)
theme_umap <- theme_classic(base_size = 8) + theme(axis.text = element_blank(), axis.ticks = element_blank())
p_umap <- ggplot(ecp, aes(wnn.umap_1, wnn.umap_2, colour = vasc_level2)) +
  geom_point(size = 0.2, stroke = 0) + scale_colour_manual(values = pal) +
  guides(colour = guide_legend(override.aes = list(size = 2))) + labs(x = NULL, y = NULL, colour = NULL, title = "EC vasc_level2") +
  theme_umap
ggsave(file.path(out, "umap_EC_level2.png"), p_umap, width = 6.5, height = 5, dpi = 150)

obj <- readRDS(file.path(td, "results/EC/EC_wnn.rds"))
DefaultAssay(obj) <- "RNA"
stopifnot(identical(colnames(obj), ec$cell))
obj$vasc_level2 <- factor(ec$vasc_level2, rev(levels(ecp$vasc_level2)))
dp <- DotPlot(obj, features = cfg$dotplot_genes$EC, group.by = "vasc_level2") + RotatedAxis() + labs(x = NULL, y = NULL)
ggsave(file.path(out, "dotplot_EC_level2.png"), dp, width = 13, height = 3.6, dpi = 150)
write_csv(mutate(dp$data, across(where(is.numeric), \(x) round(x, 3))), file.path(out, "dotplot_EC_level2.csv"))
cat("done\n")
