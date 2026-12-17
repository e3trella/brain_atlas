# 10b_merge_depth.R (bg): depth-matched pairwise differences between clusters of the same class.
# 10_merge_eval.R showed that marker counts follow RNA depth: the deeper cluster of a pair "gains" hundreds of genes
# because more of its cells detect them. Here, for each pair, the MIDAS x_bc counts of every cell of the deeper cluster
# are binomially thinned to a depth drawn from the shallower cluster's depths (only ever downwards), then both clusters
# are log-normalised (1e4) and compared with presto Wilcoxon. Marker rule as in 10_merge_eval.R (`merge_eval` in config:
# AUC, logFC, pct_in, pct_diff). Median depth after thinning is reported to check the matching.
# With the argument `final`, the units are the final ol_level2 labels (results/labels/cell_labels.csv.gz) instead of the
# res-1.0 clusters: a check that every pair of final labels still differs.
# Output: results/merge_eval/pairwise_de_depthmatched[_final].csv, pairwise_genes_depthmatched[_final].csv.gz
# Run: Rscript tasks/20261213_oligo_disease/scripts/10b_merge_depth.R [final]
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr) })
cfg <- read_config(); td <- task_dir(); set.seed(cfg$seed); me <- cfg$merge_eval
out <- file.path(td, "results", "merge_eval")
final <- identical(commandArgs(TRUE), "final"); sfx <- if (final) "_final" else ""

md <- readRDS(file.path(td, "results", "cell_meta.rds"))
map <- tibble(cluster = names(cfg$labels), ol_level1 = sapply(cfg$labels, `[`, 1), label = sapply(cfg$labels, `[`, 2))
obj <- qs2::qs_read(file.path(td, "results", "oligo_wnn.qs2"), nthreads = cfg$threads)
cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(cnt), md$cell))
rm(obj); invisible(gc())
unit <- md |> transmute(cell, cluster = as.character(wsnn_res.1)) |> left_join(map, by = "cluster") |>
  mutate(depth = Matrix::colSums(cnt), ol_level1 = ifelse(ol_level1 == "LowInfo", "Oligo", ol_level1),
         unit = ifelse(label %in% c("LowInfo_1", "LowInfo_2"), "Oligo_lowfeature", label))
if (final) {
  lab <- read_csv(file.path(td, "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE)
  lab <- lab[match(unit$cell, lab$cell), ]
  stopifnot(identical(lab$cell, unit$cell))
  unit <- mutate(unit, ol_level1 = lab$ol_level1, unit = lab$ol_level2)
}

thin <- function(m, prop) {                  # binomial thinning of each column of a dgCMatrix by prop[col]
  m <- as(m, "CsparseMatrix"); j <- rep(seq_len(ncol(m)), diff(m@p))
  m@x <- as.numeric(rbinom(length(m@x), as.integer(m@x), prop[j])); Matrix::drop0(m)
}
lognorm <- \(m) { s <- Matrix::colSums(m); m@x <- log1p(m@x / rep(s, diff(m@p)) * 1e4); m }

pairs <- list(); genes <- list()
for (cls in c("OPC", "Oligo")) {
  u <- sort(unique(unit$unit[unit$ol_level1 == cls]))
  for (p in combn(u, 2, simplify = FALSE)) {
    k <- lapply(p, \(x) { i <- which(unit$unit == x); if (length(i) > me$cap) sample(i, me$cap) else i })
    dep <- lapply(k, \(i) unit$depth[i])
    deep <- which.max(sapply(dep, median)); shal <- 3 - deep
    target <- sample(dep[[shal]], length(k[[deep]]), replace = TRUE)
    prop <- pmin(1, target / dep[[deep]])
    m <- list(); m[[shal]] <- cnt[, k[[shal]]]; m[[deep]] <- thin(cnt[, k[[deep]]], prop)
    after <- sapply(m, \(x) median(Matrix::colSums(x)))
    x <- lognorm(cbind(m[[1]], m[[2]]))
    g <- rep(c("A", "B"), lengths(k))
    w <- presto::wilcoxauc(x, g) |> as_tibble() |>
      mutate(pct_diff = pct_in - pct_out, cluster = ifelse(group == "A", p[1], p[2]))
    up <- \(grp) w |> filter(group == grp, auc >= me$auc_min, logFC >= me$lfc_min, pct_in >= me$pct_in_min,
                             pct_diff >= me$pct_diff_min)
    ua <- up("A"); ub <- up("B")
    top <- \(x) paste(head(arrange(x, desc(pct_diff))$feature, 8), collapse = " ")
    mv <- sapply(1:2, \(i) Matrix::rowMeans(x[, which(g == c("A", "B")[i])]))
    hv <- order(-pmax(mv[, 1], mv[, 2]))[1:2000]
    pairs[[paste(p, collapse = "|")]] <- tibble(
      class = cls, a = p[1], b = p[2], n_up_a = nrow(ua), n_up_b = nrow(ub), top_a = top(ua), top_b = top(ub),
      r_mean_top2000 = cor(mv[hv, 1], mv[hv, 2]),
      log2_depth_ratio_raw = log2(median(dep[[1]]) / median(dep[[2]])),
      log2_depth_ratio_matched = log2(after[1] / after[2]))
    genes[[paste(p, collapse = "|")]] <- w |> filter(pct_diff >= me$pct_diff_min / 2 | auc >= 0.6) |>
      transmute(class = cls, a = p[1], b = p[2], up_in = cluster, gene = feature, auc, logFC, pct_in, pct_out, pct_diff)
  }
  message(cls, " done")
}
pairs <- bind_rows(pairs) |> mutate(n_min = pmin(n_up_a, n_up_b), n_sum = n_up_a + n_up_b)
write_csv(pairs, file.path(out, paste0("pairwise_de_depthmatched", sfx, ".csv")))
write_csv(bind_rows(genes), file.path(out, paste0("pairwise_genes_depthmatched", sfx, ".csv.gz")))
