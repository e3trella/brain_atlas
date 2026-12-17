# diag/cluster_cooccurrence.R (printed only): how often Mural res 0.8 clusters 0, 4 and 1 occur in the same sample, and
# their cells per dataset.
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
cfg <- yaml::read_yaml("tasks/20261209_vascular/20261213_disease/config.yaml")   # diag/ is one level below scripts/
x <- readRDS(cfg$mural_meta) |>
  mutate(cl = as.character(wsnn_res.0.8)) |>
  filter(cl %in% c("0", "4", "1")) |>
  count(batch, DATASET, cl) |>
  pivot_wider(names_from = cl, values_from = n, values_fill = 0, names_prefix = "c")
for (t in c(5, 10, 20)) {
  cat("samples with >=", t, "cells in both: 0&4", sum(x$c0 >= t & x$c4 >= t), " 0&1", sum(x$c0 >= t & x$c1 >= t),
      " 4&1", sum(x$c4 >= t & x$c1 >= t), "\n")
}
print(as.data.frame(summarise(x, samples = n(), c0 = sum(c0), c4 = sum(c4), c1 = sum(c1),
                              both_0_4 = sum(c0 > 0 & c4 > 0), .by = DATASET)))
