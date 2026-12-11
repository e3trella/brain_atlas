# 02_iterate.R <Tel|Mid> (bg): iterative identification of inflammatory reactive astrocytes, adapted from Zhang 2020 Gut.
# Iteration 0 = current labels (Reactive without Stress labels vs all other cells). Each iteration: within-sample pseudobulk DE
# (edgeR QL ~ batch + group) -> top up / down genes from the gene pool -> UCell scores -> 2-component Gaussian mixture on
# (up - down) -> new groups. Converged when < converge_frac of cells change group; stopped (previous iteration kept) when one
# batch holds > stop_batch_frac of the Reactive cells.
# Outputs: results/iter/<region>/
# mclust attached first (Mclust() needs it attached) so that purrr::map masks mclust::map
suppressPackageStartupMessages({ library(mclust); library(tidyverse); library(Matrix); library(edgeR); library(UCell) })
source("src/io.R")
cfg <- read_config()
region <- commandArgs(TRUE)[1]
stopifnot(region %in% c("Tel", "Mid"))
out <- file.path(task_dir(), "results", "iter", region)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(1)

d <- readRDS(file.path(task_dir(), "results", paste0("counts_", region, ".rds")))
counts <- d$counts
cells <- d$cells |> mutate(nCount = colSums(counts))
cat(region, ": cells", ncol(counts), " samples", n_distinct(cells$batch), "\n")

# ---- gene pool ----
genes <- rownames(counts)
excl <- c(map(cfg$exclude_regex, \(p) grep(p, genes, value = TRUE)), map(cfg$exclude_genes, \(g) intersect(g, genes)))
lp <- readRDS(file.path(cfg$label_pct_dir, paste0("label_avg_pct_", region, ".rds")))$pct
dbl <- grep("Doublet", colnames(lp), value = TRUE)
amb_diff <- apply(lp[, dbl, drop = FALSE], 1, max) - lp[, cfg$homeo_label[[region]]]
excl$ambient <- intersect(names(amb_diff)[amb_diff >= cfg$ambient_min_diff], genes)
excl_tab <- imap(excl, \(g, s) tibble(gene = g, reason = s)) |> bind_rows()
write_csv(excl_tab, file.path(out, "excluded_genes.csv"))
pool <- setdiff(genes, excl_tab$gene)
cat("gene pool:", length(pool), "of", length(genes), "; excluded:", paste(names(excl), lengths(excl), collapse = ", "), "\n")

# ---- functions ----
pseudobulk <- function(grp) {
  f <- factor(paste(cells$batch, grp, sep = "|"))
  M <- sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)))
  pb <- as.matrix(counts %*% M)
  colnames(pb) <- levels(f)
  info <- tibble(col = levels(f), n_cells = tabulate(f, nlevels(f))) |>
    separate(col, c("batch", "group"), sep = "\\|", remove = FALSE)
  list(pb = pb, info = info)
}

de_step <- function(react) {
  grp <- if_else(react, "Reactive", "Ref")
  p <- pseudobulk(grp)
  ok <- p$info |> filter(n_cells >= cfg$min_cells) |> group_by(batch) |> filter(n() == 2) |> ungroup() |>
    mutate(group = factor(group, c("Ref", "Reactive")))
  y <- DGEList(p$pb[, ok$col], samples = as.data.frame(ok))
  design <- model.matrix(~ batch + group, data = ok)
  y <- y[filterByExpr(y, design), , keep.lib.sizes = FALSE] |> normLibSizes()
  fit <- glmQLFit(y, design, robust = TRUE)
  tt <- topTags(glmQLFTest(fit, coef = "groupReactive"), n = Inf)$table |> as_tibble(rownames = "gene") |>
    mutate(in_pool = gene %in% pool)
  list(tt = tt, n_samples = nrow(ok) / 2, n_datasets = n_distinct(cells$DATASET[cells$batch %in% ok$batch]), samples = ok)
}

pick_sig <- function(tt) {
  s <- tt |> filter(in_pool, FDR < cfg$fdr, abs(logFC) >= cfg$lfc) |> mutate(direction = if_else(logFC > 0, "up", "down"))
  s |> group_by(direction) |> arrange(PValue, .by_group = TRUE) |> slice_head(n = cfg$n_sig) |>
    mutate(rank = row_number()) |> ungroup()
}

classify <- function(dscore) {
  fit <- mclust::Mclust(dscore, G = 2, modelNames = "V", verbose = FALSE)
  mu <- fit$parameters$mean
  hi <- which.max(mu); o <- c(3 - hi, hi)  # (lower, upper) component
  # threshold: smallest score above the lower mean where the upper component has posterior > 0.5
  x <- seq(min(mu), max(dscore), length.out = 5000)
  thr <- x[which(predict(fit, x)$z[, hi] > 0.5)[1]]
  list(react = dscore >= thr, thr = thr, mean = mu[o], sd = sqrt(fit$parameters$variance$sigmasq[o]), prop = fit$parameters$pro[o])
}

monitor <- function(k, react) {
  r <- cells[react, ]
  bs <- count(r, batch, DATASET, DISEASE, sort = TRUE) |> mutate(share = n / sum(n))
  ds <- cells |> mutate(react = react) |> group_by(DATASET) |>
    summarise(n_cells = n(), n_react = sum(react), pct_within = 100 * mean(react), .groups = "drop") |>
    mutate(share = n_react / sum(n_react), iter = k)
  lv <- cells |> mutate(react = react) |> group_by(level1, level2) |>
    summarise(n = n(), n_react = sum(react), pct = 100 * mean(react), .groups = "drop") |> mutate(iter = k)
  # within-sample depth ratio Reactive / reference
  dr <- cells |> mutate(react = react) |> group_by(batch, react) |> filter(n() >= cfg$min_cells) |>
    summarise(m = median(nCount), .groups = "drop") |> group_by(batch) |> filter(n() == 2) |>
    summarise(ratio = m[react] / m[!react]) |> pull(ratio)
  list(summary = tibble(iter = k, n_react = nrow(r), pct_react = 100 * nrow(r) / nrow(cells),
                        top_batch = bs$batch[1], top_batch_share = bs$share[1],
                        top_dataset = ds$DATASET[which.max(ds$share)], top_dataset_share = max(ds$share),
                        depth_ratio_median = median(dr)),
       batch = mutate(head(bs, 20), iter = k), dataset = ds, level2 = lv)
}

# ---- iteration ----
react <- cells$level1 == "Reactive" & !cells$level2 %in% cfg$stress_labels
calls <- tibble(cell = cells$cell, iter0 = react)
mons <- list(monitor(0, react))
iters <- list(); sigs <- list(); checks <- list()
status <- "max_iter"; final_iter <- cfg$max_iter
prev_sig <- character(0)

for (k in seq_len(cfg$max_iter)) {
  t0 <- Sys.time()
  de <- de_step(react)
  write_csv(de$tt, file.path(out, sprintf("de_iter%02d.csv.gz", k)))
  sig <- pick_sig(de$tt) |> mutate(iter = k)
  up <- sig$gene[sig$direction == "up"]; dn <- sig$gene[sig$direction == "down"]
  if (length(up) < 10 || length(dn) < 10) { status <- "too_few_genes"; final_iter <- k - 1; cat("too few signature genes\n"); break }
  sc <- ScoreSignatures_UCell(counts, features = list(up = up, down = dn), maxRank = cfg$ucell_max_rank,
                              ncores = cfg$threads, name = "")
  dscore <- sc[, "up"] - sc[, "down"]
  cl <- classify(dscore)
  calls[[sprintf("iter%d", k)]] <- cl$react
  calls[[sprintf("score_up%d", k)]] <- sc[, "up"]; calls[[sprintf("score_down%d", k)]] <- sc[, "down"]
  m <- monitor(k, cl$react)
  mons[[k + 1]] <- m
  changed <- mean(cl$react != react)
  iters[[k]] <- m$summary |>
    mutate(de_samples = de$n_samples, de_datasets = de$n_datasets, n_up = length(up), n_down = length(dn),
           jaccard_prev = if (k > 1) length(intersect(prev_sig, sig$gene)) / length(union(prev_sig, sig$gene)) else NA,
           changed_frac = changed, thr = cl$thr, mean_lo = cl$mean[1], mean_hi = cl$mean[2], sd_lo = cl$sd[1], sd_hi = cl$sd[2],
           prop_hi = cl$prop[2], minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  sigs[[k]] <- sig
  checks[[k]] <- de$tt |> filter(gene %in% cfg$check_genes) |> select(gene, logFC, FDR) |> mutate(iter = k)
  print(as.data.frame(iters[[k]]))
  prev_sig <- sig$gene
  if (m$summary$top_batch_share > cfg$stop_batch_frac) {
    status <- "stopped_batch"; final_iter <- k - 1
    cat("stop: batch", m$summary$top_batch, "holds", round(m$summary$top_batch_share, 3), "of Reactive; keep iteration", k - 1, "\n")
    break
  }
  react <- cl$react
  if (changed < cfg$converge_frac) { status <- "converged"; final_iter <- k; cat("converged at iteration", k, "\n"); break }
}

# ---- outputs ----
calls$final <- calls[[sprintf("iter%d", final_iter)]]
saveRDS(calls, file.path(out, "cell_calls.rds"))
it0 <- mons[[1]]$summary
bind_rows(it0, bind_rows(iters)) |> mutate(status = status, final_iter = final_iter) |> write_csv(file.path(out, "iter_summary.csv"))
write_csv(bind_rows(sigs), file.path(out, "signatures.csv"))
write_csv(bind_rows(checks), file.path(out, "check_genes.csv"))
write_csv(map(mons, "dataset") |> bind_rows(), file.path(out, "composition_dataset.csv"))
write_csv(map(mons, "batch") |> bind_rows(), file.path(out, "composition_batch_top20.csv"))
write_csv(map(mons, "level2") |> bind_rows(), file.path(out, "level2_by_iter.csv"))
cat("status:", status, " final iteration:", final_iter, "\n")
