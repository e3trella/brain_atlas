# diag/merge_check.R: for candidate cluster pairs, compare sequencing depth within the same sample
# (a pair that differs by depth inside the same samples is a technical split)
suppressPackageStartupMessages(library(data.table))
options(width = 200)
td <- "tasks/20261109_astro_eda/20261109_annot_by_region"
pairs <- list(Tel = list(c("0", "1"), c("0", "4"), c("0", "6"), c("0", "8"), c("3", "5"), c("7", "5"), c("3", "7"), c("3", "13"), c("2", "6")),
              Mid = list(c("0", "1"), c("0", "2"), c("1", "2"), c("3", "5"), c("0", "4"), c("3", "4"), c("9", "11")))
out <- rbindlist(lapply(names(pairs), function(b) {
  cm <- readRDS(file.path(td, "results", b, "cell_meta.rds"))[, cluster := as.character(wsnn_res.0.5)]
  rbindlist(lapply(pairs[[b]], function(p) {
    x <- cm[cluster %in% p, .(n = .N, med = median(nCount_RNA)), by = .(batch, DATASET, cluster)][n >= 20]
    w <- dcast(x, batch + DATASET ~ cluster, value.var = c("n", "med"))
    w <- w[complete.cases(w)]
    a <- w[[paste0("med_", p[1])]]; bb <- w[[paste0("med_", p[2])]]
    nd <- cm[cluster %in% p, .N, by = .(DATASET, cluster)][, .(both = sum(N >= 50) == 2), by = DATASET][, sum(both)]
    data.table(branch = b, pair = paste(p, collapse = "_vs_"), n_a = cm[cluster == p[1], .N], n_b = cm[cluster == p[2], .N],
               datasets_with_both = nd, samples_with_both = nrow(w),
               median_depth_ratio_b_over_a = round(median(bb / a), 2), frac_samples_b_lower = round(mean(bb < a), 2))
  }))
}))
print(out)
fwrite(out, file.path(td, "results", "diag", "merge_check.csv"))
