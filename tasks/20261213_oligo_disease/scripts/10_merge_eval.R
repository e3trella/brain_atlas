# 10_merge_eval.R (bg): evidence for merging the res-1.0 clusters into final ol_level2 labels.
# 1. Cluster tree: for each res-1.0 cluster, the cluster at each lower resolution that holds most of its cells (and the
#    fraction). Clusters that stay together down to high resolutions are candidates for merging.
# 2. Pairwise differences within a class (OPC clusters with each other, Oligo clusters with each other; the two LowInfo
#    clusters count as one unit, Oligo_lowfeature): presto Wilcoxon on MIDAS x_bc log-normalised RNA, at most `cap` cells
#    per cluster (`merge_eval` in config.yaml). Genes up in each cluster of the pair:
#    - n_up: AUC >= auc_min, logFC >= lfc_min, pct_in >= pct_in_min and pct_in - pct_out >= pct_diff_min (percentage
#      points; a marker must be expressed in clearly more cells of one cluster, not only at a higher level)
#    - n_up_pct: pct_in >= pct_in_min and pct_in - pct_out >= pct_diff_min only
#    Also Pearson r of mean expression over the variable genes, and the median RNA depth ratio.
# Output: results/merge_eval/cluster_tree.csv, pairwise_de.csv (one row per pair),
#         pairwise_genes.csv.gz (all genes with pct_diff >= pct_diff_min / 2 or AUC >= 0.6 in either cluster of a pair)
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr) })
cfg <- read_config(); td <- task_dir(); set.seed(cfg$seed); me <- cfg$merge_eval
out <- file.path(td, "results", "merge_eval"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
cap <- me$cap; auc_min <- me$auc_min; lfc_min <- me$lfc_min; pct_in_min <- me$pct_in_min; pct_diff_min <- me$pct_diff_min

md <- readRDS(file.path(td, "results", "cell_meta.rds"))
lab <- read_csv(file.path(td, "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE)
map <- tibble(cluster = names(cfg$labels), ol_level1 = sapply(cfg$labels, `[`, 1), label = sapply(cfg$labels, `[`, 2))

# 1 ----
res_cols <- grep("^wsnn_res", names(md), value = TRUE)
tree <- lapply(setdiff(res_cols, "wsnn_res.1"), \(rc) md |> count(cluster = wsnn_res.1, parent = .data[[rc]]) |>
  group_by(cluster) |> slice_max(n, n = 1, with_ties = FALSE) |>
  transmute(cluster = as.character(cluster), res = sub("wsnn_res.", "", rc), parent = as.character(parent),
            frac = round(n / sum(md$wsnn_res.1 == first(cluster)), 2))) |> bind_rows() |>
  left_join(map, by = "cluster")
write_csv(tree, file.path(out, "cluster_tree.csv"))

# 2 ----
obj <- qs2::qs_read(file.path(td, "results", "oligo_wnn.qs2"), nthreads = cfg$threads)
vf <- VariableFeatures(obj, assay = "RNA")
dat <- GetAssayData(obj, assay = "RNA", layer = "data")
stopifnot(identical(colnames(dat), md$cell))
rm(obj); invisible(gc())
unit <- md |> transmute(cell, cluster = as.character(wsnn_res.1), depth = nCount_RNA) |> left_join(map, by = "cluster") |>
  mutate(ol_level1 = ifelse(ol_level1 == "LowInfo", "Oligo", ol_level1),
         unit = ifelse(label %in% c("LowInfo_1", "LowInfo_2"), "Oligo_lowfeature", label))
mean_vf <- sapply(split(seq_len(ncol(dat)), unit$unit), \(k) Matrix::rowMeans(dat[vf, k, drop = FALSE]))

pairs <- list(); genes <- list()
for (cls in c("OPC", "Oligo")) {
  u <- sort(unique(unit$unit[unit$ol_level1 == cls]))
  for (p in combn(u, 2, simplify = FALSE)) {
    k <- lapply(p, \(x) { i <- which(unit$unit == x); if (length(i) > cap) sample(i, cap) else i })
    g <- rep(c("A", "B"), lengths(k))
    w <- presto::wilcoxauc(dat[, unlist(k)], g) |> as_tibble() |>
      mutate(pct_diff = pct_in - pct_out, cluster = ifelse(group == "A", p[1], p[2]))
    pct_ok <- \(x) filter(x, pct_in >= pct_in_min, pct_diff >= pct_diff_min)
    full <- \(x) pct_ok(x) |> filter(auc >= auc_min, logFC >= lfc_min)
    ua <- full(filter(w, group == "A")); ub <- full(filter(w, group == "B"))
    top <- \(x) paste(head(arrange(x, desc(pct_diff))$feature, 8), collapse = " ")
    pairs[[paste(p, collapse = "|")]] <- tibble(
      class = cls, a = p[1], b = p[2], n_up_a = nrow(ua), n_up_b = nrow(ub),
      n_up_pct_a = nrow(pct_ok(filter(w, group == "A"))), n_up_pct_b = nrow(pct_ok(filter(w, group == "B"))),
      top_a = top(ua), top_b = top(ub),
      r_mean_vf = cor(mean_vf[, p[1]], mean_vf[, p[2]]),
      log2_depth_ratio = log2(median(unit$depth[unit$unit == p[1]]) / median(unit$depth[unit$unit == p[2]])))
    genes[[paste(p, collapse = "|")]] <- w |> filter(pct_diff >= pct_diff_min / 2 | auc >= 0.6) |>
      transmute(class = cls, a = p[1], b = p[2], up_in = cluster, gene = feature, auc, logFC, pct_in, pct_out, pct_diff)
  }
  message(cls, " done")
}
pairs <- bind_rows(pairs) |> mutate(n_min = pmin(n_up_a, n_up_b), n_sum = n_up_a + n_up_b)
write_csv(pairs, file.path(out, "pairwise_de.csv"))
write_csv(bind_rows(genes), file.path(out, "pairwise_genes.csv.gz"))
print(pairs |> arrange(class, n_sum) |>
        select(class, a, b, n_up_a, n_up_b, n_up_pct_a, n_up_pct_b, r_mean_vf, log2_depth_ratio), n = Inf, width = Inf)
