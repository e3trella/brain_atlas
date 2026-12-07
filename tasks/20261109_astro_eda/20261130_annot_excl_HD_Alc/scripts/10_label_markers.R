# 10_label_markers.R: markers of the final level2 labels, each label against the other labels of its branch, from the
# pseudobulk of 08_pseudobulk.R (same mean / percent definitions as Seurat DotPlot: mean of expm1(data), percent > 0).
# Within-dataset consistency: fraction of datasets (>= min_cells_dataset_cluster cells in the label and in the rest of the
# branch) in which the label's mean is higher than the rest. Also checks whether the gene in each level2 name is specific.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "final"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
pb <- readRDS(file.path(td, "results", "joint", sprintf("pb_sample_cluster_res%s.rds", cfg$final_resolution)))

# cluster -> merged cluster -> labels
gm <- copy(pb$groups)
gm[, merged := cluster]
for (b in names(cfg$branch_merge)) { m <- unlist(cfg$branch_merge[[b]]); gm[astro_region == b & cluster %in% names(m), merged := m[cluster]] }
fl <- rbindlist(lapply(names(cfg$final_labels), function(b) { x <- cfg$final_labels[[b]]
  data.table(astro_region = b, merged = names(x), level1 = sapply(x, `[`, 1), level2 = sapply(x, `[`, 2)) }))
stopifnot(all(fl$level1 %in% cfg$level1_order))
gm <- merge(gm, fl, by = c("astro_region", "merged"), all.x = TRUE, sort = FALSE)
gm <- gm[match(pb$groups$group, group)]
if (anyNA(gm$level2)) stop("clusters without a final label: ", paste(unique(gm[is.na(level2), paste(astro_region, cluster)]), collapse = ", "))

drop <- c(cfg$noise_genes, cfg$dataset_feature_genes, grep("^MT-|^RP[SL][0-9]", rownames(pb$counts), value = TRUE))
genes <- setdiff(rownames(pb$counts), drop)
agg <- function(m, key) { f <- factor(key); m %*% sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dimnames = list(NULL, levels(f))) }
E <- pb$expm1_sum[genes, ]; X <- pb$n_expr[genes, ]

res <- rbindlist(lapply(names(cfg$branches), function(b) {
  i <- which(gm$astro_region == b); g <- gm[i]
  e <- as.matrix(agg(E[, i], g$level2)); x <- as.matrix(agg(X[, i], g$level2)); n <- g[, .(n = sum(n_cells)), by = level2][match(colnames(e), level2), n]
  mean_l <- sweep(e, 2, n, "/"); pct_l <- sweep(x, 2, n, "/")
  saveRDS(list(avg_log1p = log1p(mean_l), pct = pct_l, n_cells = setNames(n, colnames(e))), file.path(out, sprintf("label_avg_pct_%s.rds", b)))
  # per dataset x label sums for the consistency check
  key <- paste(g$DATASET, g$level2, sep = "|"); ed <- as.matrix(agg(E[, i], key)); nd <- g[, .(n = sum(n_cells)), by = .(k = paste(DATASET, level2, sep = "|"))][match(colnames(ed), k), n]
  kd <- tstrsplit(colnames(ed), "|", fixed = TRUE); ds <- kd[[1]]; lb <- kd[[2]]
  rbindlist(lapply(colnames(e), function(l) {
    o <- setdiff(colnames(e), l)
    mean_out <- rowSums(e[, o, drop = FALSE]) / sum(n[colnames(e) %in% o]); pct_out <- rowSums(x[, o, drop = FALSE]) / sum(n[colnames(e) %in% o])
    # within-dataset consistency
    okd <- unique(ds[lb == l & nd >= cfg$min_cells_dataset_cluster])
    cons <- sapply(okd, function(d) { ji <- which(ds == d & lb == l); jo <- which(ds == d & lb != l)
      if (sum(nd[jo]) < cfg$min_cells_dataset_cluster) return(rep(NA, nrow(ed)))
      ed[, ji] / nd[ji] > rowSums(ed[, jo, drop = FALSE]) / sum(nd[jo]) })
    cons <- if (length(okd)) matrix(cons, nrow = nrow(ed)) else matrix(NA, nrow(ed), 1)
    data.table(astro_region = b, level2 = l, n_cells = n[colnames(e) == l], gene = genes,
               log2FC = log2((mean_l[, l] + 1) / (mean_out + 1)), pct_in = pct_l[, l], pct_out = pct_out,
               max_pct_other_label = apply(pct_l[, o, drop = FALSE], 1, max),
               other_label_max = o[apply(pct_l[, o, drop = FALSE], 1, which.max)],
               n_datasets = rowSums(!is.na(cons)), frac_datasets_higher = rowMeans(cons, na.rm = TRUE))
  }))
}))
res <- merge(res, unique(fl[, .(astro_region, level2, level1)]), by = c("astro_region", "level2"))
fwrite(res[pct_in >= 0.2 & log2FC > 0.25][order(astro_region, level2, -log2FC)], file.path(out, "label_markers.csv"))
saveRDS(gm[, .(group, sample, astro_region, cluster, merged, level1, level2, DATASET, n_cells)], file.path(out, "group_labels.rds"))

# Top markers per label: >= 30% of the label, consistent in >= 70% of the datasets checked (or only one dataset available)
top <- res[pct_in >= 0.3 & log2FC >= 0.5 & (is.na(frac_datasets_higher) | frac_datasets_higher >= 0.7)][
  order(astro_region, level2, -(pct_in - max_pct_other_label) * log2FC)][, head(.SD, 15), by = .(astro_region, level2)]
options(width = 250)
for (l in unique(top$level2)) { t <- top[level2 == l]
  cat(sprintf("\n%s (%s, n=%d): ", l, t$level1[1], t$n_cells[1]))
  cat(t[, sprintf("%s %.0f/%.0f lfc%.1f ds%s", gene, 100 * pct_in, 100 * max_pct_other_label, log2FC,
                  fifelse(n_datasets > 0, sprintf("%.0f%%(%d)", 100 * frac_datasets_higher, n_datasets), "-"))], sep = " | ") }
cat("\n\nName genes (pct in label / highest pct in another label of the branch, that label):\n")
ng <- unique(res[, .(astro_region, level2)])[, gene := sapply(strsplit(level2, "_"), function(p) { g <- p[p %in% genes]; if (length(g)) g[length(g)] else NA_character_ })]
print(merge(ng[!is.na(gene)], res, by = c("astro_region", "level2", "gene"))[, .(level2, gene, pct_in = round(100 * pct_in),
      max_other = round(100 * max_pct_other_label), other_label_max, log2FC = round(log2FC, 2))])
