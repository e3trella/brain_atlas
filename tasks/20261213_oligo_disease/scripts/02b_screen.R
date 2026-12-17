# 02b_screen.R: quick per-cluster disease screen before annotation and sccomp (descriptive, not the final test).
# Each cluster is assigned the lineage class of the majority of its cells; per sample, the proportion of a cluster
# among the sample's cells in clusters of that class. Within each dataset with >= 2 disease and >= 2 Healthy samples,
# log2 ratio of mean proportions (disease / Healthy) and a Wilcoxon p; then per cluster x disease the number of datasets
# with the same direction. "AnyDisease" pools all diseases of a dataset.
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "evidence"); dir.create(out, showWarnings = FALSE)
md <- readRDS(file.path(td, "results", "cell_meta.rds"))
min_cells <- 30

for (r in cfg$evidence_resolutions) {
  col <- paste0("wsnn_res.", r)
  cls <- md |> count(cluster = .data[[col]], lineage) |> group_by(cluster) |> slice_max(n, n = 1, with_ties = FALSE) |>
    ungroup() |> select(cluster, class = lineage)
  d <- md |> select(batch, DATASET, DISEASE, cluster = all_of(col)) |> left_join(cls, by = "cluster")
  prop <- d |> count(batch, DATASET, DISEASE, class, cluster) |>
    complete(nesting(batch, DATASET, DISEASE, class), cluster, fill = list(n = 0)) |>
    semi_join(cls, by = c("cluster", "class")) |>
    group_by(batch, class) |> mutate(tot = sum(n), p = n / tot) |> ungroup() |> filter(tot >= min_cells)
  prop <- bind_rows(prop, prop |> filter(DISEASE != "Healthy") |> mutate(DISEASE = "AnyDisease"))
  per_ds <- prop |> group_by(cluster, class, DATASET) |> group_modify(\(x, k) {
    h <- x$p[x$DISEASE == "Healthy"]
    dz <- setdiff(unique(x$DISEASE), "Healthy")
    if (length(h) < 2) return(tibble())
    bind_rows(lapply(dz, \(z) {
      y <- x$p[x$DISEASE == z]
      if (length(y) < 2) return(NULL)
      tibble(DISEASE = z, n_dz = length(y), n_h = length(h), mean_dz = mean(y), mean_h = mean(h),
             l2r = log2((mean(y) + 1e-3) / (mean(h) + 1e-3)),
             p = suppressWarnings(wilcox.test(y, h)$p.value))
    }))
  }) |> ungroup()
  write_csv(per_ds, file.path(out, sprintf("screen_per_dataset_res%s.csv", r)))
  smry <- per_ds |> group_by(cluster, class, DISEASE) |>
    summarise(n_ds = n(), n_up = sum(l2r > 0), n_down = sum(l2r < 0), n_p05 = sum(p < 0.05),
              med_l2r = median(l2r), min_p = min(p), .groups = "drop") |> arrange(cluster, DISEASE)
  write_csv(smry, file.path(out, sprintf("screen_summary_res%s.csv", r)))
}
