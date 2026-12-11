# 02_level1_labels.R: vasc_level1 from the cluster map in config -> cell labels, counts, UMAP, DotPlot and score summary.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results/level1"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
r <- paste0("wsnn_res.", cfg$level1_map_res)

map <- tibble(vasc_level1 = rep(names(cfg$level1_map), lengths(cfg$level1_map)),
              cluster = as.character(unlist(cfg$level1_map)))
cm <- readRDS(cfg$cell_meta)
stopifnot(!anyDuplicated(map$cluster), setequal(map$cluster, levels(cm[[r]])))
lab <- cm |>
  mutate(cluster = as.character(.data[[r]])) |>
  left_join(map, by = "cluster") |>
  mutate(vasc_level1 = factor(vasc_level1, cfg$level1_order))
saveRDS(select(lab, cell, batch, all_of(r), vasc_level1), file.path(out, "cell_labels.rds"))

# Counts per label
cnt <- lab |>
  summarise(n_cells = n(), n_samples = n_distinct(batch), n_datasets = n_distinct(DATASET),
            top_dataset = names(which.max(table(DATASET))), top_dataset_frac = round(max(table(DATASET)) / n(), 2),
            frac_snATAC = round(mean(DATA_MODALITY == "snATAC"), 2), .by = vasc_level1) |>
  mutate(pct_cells = round(100 * n_cells / sum(n_cells), 1), .after = n_cells) |>
  arrange(vasc_level1)
write_csv(cnt, file.path(out, "label_counts.csv")); print(as.data.frame(cnt))
# Cells per sample and label (for later sample-level filters)
lab |> count(batch, DATASET, DISEASE, vasc_level1) |>
  pivot_wider(names_from = vasc_level1, values_from = n, values_fill = 0) |>
  write_csv(file.path(out, "cells_per_sample.csv"))
lab |> count(DATASET, vasc_level1) |>
  mutate(pct = round(100 * n / sum(n), 1), .by = DATASET) |>
  select(-n) |> pivot_wider(names_from = vasc_level1, values_from = pct, values_fill = 0) |>
  write_csv(file.path(out, "label_pct_by_dataset.csv"))

# Mean module score per label
sc <- readRDS(file.path(td, "results/cell_scores.rds"))
sets <- c(names(cfg$level1_sets), names(cfg$contam_sets))
lab |> select(cell, vasc_level1) |> left_join(sc, by = "cell") |>
  summarise(across(all_of(sets), \(x) round(mean(x), 2)), .by = vasc_level1) |> arrange(vasc_level1) |>
  write_csv(file.path(out, "label_scores.csv"))

# UMAP
pal <- setNames(c("#3B6FB6", "#D9822B", "#7A4EA3", "#9E9E9E", "#5FA052", "#C9B037", "#C0392B", "#6B4C2A"), cfg$level1_order)
lpos <- summarise(lab, across(c(wnn.umap_1, wnn.umap_2), median), .by = vasc_level1)
p1 <- ggplot(lab, aes(wnn.umap_1, wnn.umap_2, colour = vasc_level1)) +
  geom_point(size = 0.2, stroke = 0) + scale_colour_manual(values = pal) +
  geom_text(data = lpos, aes(label = vasc_level1), colour = "black", size = 2.5) +
  guides(colour = guide_legend(override.aes = list(size = 2))) +
  labs(x = NULL, y = NULL, colour = NULL, title = "vasc_level1") +
  theme_classic(base_size = 8) + theme(axis.text = element_blank(), axis.ticks = element_blank())
cpos <- summarise(lab, across(c(wnn.umap_1, wnn.umap_2), median), .by = cluster)
p2 <- ggplot(lab, aes(wnn.umap_1, wnn.umap_2, colour = vasc_level1)) +
  geom_point(size = 0.2, stroke = 0) + scale_colour_manual(values = pal) +
  geom_text(data = cpos, aes(label = cluster), colour = "black", size = 2.5) +
  labs(x = NULL, y = NULL, title = paste(r, "clusters")) +
  theme_classic(base_size = 8) + theme(axis.text = element_blank(), axis.ticks = element_blank(), legend.position = "none")
ggsave(file.path(out, "umap_level1.png"), p1 + p2, width = 13, height = 5.5, dpi = 150)

# DotPlot of the panel by label (x_bc)
obj <- readRDS(cfg$wnn_object)
DefaultAssay(obj) <- "RNA"
stopifnot(identical(colnames(obj), lab$cell))
obj$vasc_level1 <- factor(lab$vasc_level1, rev(cfg$level1_order))
dp <- DotPlot(obj, features = cfg$dotplot_genes, group.by = "vasc_level1") + RotatedAxis() + labs(x = NULL, y = NULL)
ggsave(file.path(out, "dotplot_level1.png"), dp, width = 11, height = 3.8, dpi = 150)
ggsave(file.path(out, "dotplot_level1.pdf"), dp, width = 11, height = 3.8)
