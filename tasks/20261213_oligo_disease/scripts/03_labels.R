# 03_labels.R: cell labels from the WNN clusters -> results/labels/cell_labels.csv.gz.
# `labels` in config.yaml: cluster -> [level1, cluster label] (one label per res-1.0 cluster, the first annotation).
# `final_labels`: cluster label -> [ol_level1, ol_level2] for merged / renamed labels; cluster labels not listed keep
# their `labels` entry. Columns: cell, batch, lineage (global label), cluster, cluster_label, ol_level1, ol_level2.
# Also writes a summary per final label (cells, samples, datasets, top dataset fraction, member clusters).
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(readr) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "labels"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
md <- readRDS(file.path(td, "results", "cell_meta.rds"))
col <- paste0("wsnn_res.", cfg$label_resolution)
if (!col %in% names(md)) col <- sub("\\.0$", "", col)
map <- tibble(cluster = names(cfg$labels), level1_cluster = sapply(cfg$labels, `[`, 1),
              cluster_label = sapply(cfg$labels, `[`, 2))
stopifnot(setequal(map$cluster, levels(md[[col]])))
fin <- tibble(cluster_label = names(cfg$final_labels), ol_level1 = sapply(cfg$final_labels, `[`, 1),
              ol_level2 = sapply(cfg$final_labels, `[`, 2))
stopifnot(all(fin$cluster_label %in% map$cluster_label))
map <- map |> left_join(fin, by = "cluster_label") |>
  mutate(ol_level1 = coalesce(ol_level1, level1_cluster), ol_level2 = coalesce(ol_level2, cluster_label)) |>
  select(-level1_cluster)
lab <- md |> transmute(cell, batch, lineage, cluster = as.character(.data[[col]])) |> left_join(map, by = "cluster")
write_csv(lab, file.path(out, "cell_labels.csv.gz"))
smry <- lab |> left_join(distinct(md, batch, DATASET), by = "batch") |>
  group_by(ol_level1, ol_level2) |>
  summarise(cells = n(), samples = n_distinct(batch), datasets = n_distinct(DATASET),
            top_dataset = names(which.max(table(DATASET))), top_dataset_frac = round(max(table(DATASET)) / n(), 3),
            clusters = paste(sort(unique(cluster_label)), collapse = "+"), .groups = "drop")
write_csv(smry, file.path(out, "label_summary.csv"))
print(smry, n = Inf, width = Inf)
