# 07b_chromvar_strat.R: depth-stratified, centred motif differences from results/chromvar/chromvar_z.rds.
# Why: within samples, Oligo_LRP2 cells have ~30 % more ATAC fragments than the other Oligo cells and Oligo_CRYAB ~25 %
# fewer, and Oligo_LRP2 shows higher deviations for almost all motifs. So (1) within each sample, cells are split into
# quintiles of nCount_ATAC and focus vs other Oligo cells are compared within a quintile (>= 3 cells each), then averaged
# over quintiles (>= 2 quintiles per sample); (2) per sample, the median difference over all motifs is subtracted
# ("centred"), so that motifs are ranked against the global shift. Across samples: Wilcoxon signed-rank, BH per focus.
# Also per DATASET: median centred difference, to check that the top motifs hold in each dataset.
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
cfg <- read_config(); td <- task_dir(); cv <- cfg$chromvar
out <- file.path(td, "results", "chromvar")
x <- readRDS(file.path(out, "chromvar_z.rds"))
z <- as.matrix(x$z)
cl <- x$cells |> left_join(readRDS(file.path(td, "results", "cell_meta.rds")) |> select(cell, nCount_ATAC), by = "cell") |>
  group_by(batch) |> mutate(bin = ntile(nCount_ATAC, 5)) |> ungroup()
mname <- sub("^MA[0-9.]+_", "", rownames(z))

res <- list(); by_ds <- list()
for (f in cv$focus) {
  d <- list(); dep <- c()
  for (s in unique(cl$batch)) {
    k <- cl$batch == s
    dd <- sapply(1:5, \(b) {
      a <- k & cl$bin == b & cl$ol_level2 == f; r <- k & cl$bin == b & cl$ol_level2 != f
      if (sum(a) >= 3 && sum(r) >= 3) rowMeans(z[, a, drop = FALSE], na.rm = TRUE) - rowMeans(z[, r, drop = FALSE], na.rm = TRUE)
      else rep(NA_real_, nrow(z))
    })
    if (sum(colSums(!is.na(dd)) > 0) >= 2) {
      d[[s]] <- rowMeans(dd, na.rm = TRUE)
      dep[s] <- log2(median(cl$nCount_ATAC[k & cl$ol_level2 == f]) / median(cl$nCount_ATAC[k & cl$ol_level2 != f]))
    }
  }
  d <- do.call(cbind, d); dc <- sweep(d, 2, apply(d, 2, median, na.rm = TRUE))
  ds <- cl$DATASET[match(colnames(d), cl$batch)]
  pw <- \(m) apply(m, 1, \(v) suppressWarnings(wilcox.test(v)$p.value))
  res[[f]] <- tibble(focus = f, motif = rownames(d), tf = mname, n_samples = ncol(d), n_datasets = n_distinct(ds),
                     median_log2_depth_ratio = median(dep),
                     raw = apply(d, 1, median, na.rm = TRUE), fdr_raw = p.adjust(pw(d), "BH"),
                     centred = apply(dc, 1, median, na.rm = TRUE), n_up_centred = rowSums(dc > 0, na.rm = TRUE),
                     fdr_centred = p.adjust(pw(dc), "BH"))
  by_ds[[f]] <- lapply(unique(ds), \(q) tibble(focus = f, motif = rownames(d), DATASET = q, n_samples = sum(ds == q),
                                               centred = apply(dc[, ds == q, drop = FALSE], 1, median, na.rm = TRUE))) |>
    bind_rows()
}
res <- bind_rows(res); by_ds <- bind_rows(by_ds)
write_csv(res, file.path(out, "motif_state_diff_depth_strat.csv"))
write_csv(by_ds, file.path(out, "motif_state_diff_depth_strat_by_dataset.csv"))
res |> distinct(focus, n_samples, n_datasets, median_log2_depth_ratio) |> print()
res |> filter(fdr_centred < 0.05) |> group_by(focus) |> slice_max(centred, n = 15) |>
  select(focus, tf, raw, centred, n_up_centred, n_samples, fdr_centred) |> print(n = Inf, width = Inf)
res |> filter(fdr_centred < 0.05) |> group_by(focus) |> slice_min(centred, n = 10) |>
  select(focus, tf, raw, centred, n_up_centred, n_samples, fdr_centred) |> print(n = Inf, width = Inf)
