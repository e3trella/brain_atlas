# 02_da.R: differential accessibility, disease vs Healthy within each DATASET, for each cell set.
# Cell-level test on the binary peak matrix: chi-square test of the 2 x 2 table (open / closed x disease / Healthy)
# per peak, computed from the group counts of 01_group_counts.R. No covariates.
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
setDTthreads(cfg$threads)

x <- readRDS(file.path(td, "results", "group_open_counts.rds")); open <- x$open; g <- x$groups
annot <- fread(file.path(td, "results", "peak_annot.csv"))

# Comparisons: every disease group with a Healthy group of the same DATASET and set, both with >= min_cells
ctrl <- g[DISEASE == cfg$control, .(DATASET, set, ctrl_group = group, n_ctrl = n_cells, samples_ctrl = n_samples,
                                    med_nCount_ATAC_ctrl = med_nCount_ATAC)]
cmp <- merge(g[DISEASE != cfg$control], ctrl, by = c("DATASET", "set"))
setnames(cmp, c("n_cells", "n_samples", "med_nCount_ATAC"), c("n_dis", "samples_dis", "med_nCount_ATAC_dis"))
cmp[, tested := n_dis >= cfg$min_cells & n_ctrl >= cfg$min_cells]
cmp[, comparison := paste(DATASET, DISEASE, sep = ": ")]

da <- rbindlist(lapply(which(cmp$tested), function(k) {
  n1 <- as.numeric(cmp$n_dis[k]); n2 <- as.numeric(cmp$n_ctrl[k]); N <- n1 + n2   # numeric: n1 * n2 can overflow integers
  a <- open[, cmp$group[k]]; b <- open[, cmp$ctrl_group[k]]
  keep <- pmax(a / n1, b / n2) >= cfg$min_pct
  a <- a[keep]; b <- b[keep]
  chi2 <- N * (a * (n2 - b) - b * (n1 - a))^2 / (n1 * n2 * (a + b) * (N - a - b))
  chi2[!is.finite(chi2)] <- 0   # peak open in all cells of both groups
  pval <- pchisq(chi2, df = 1, lower.tail = FALSE)
  data.table(set = cmp$set[k], comparison = cmp$comparison[k], DATASET = cmp$DATASET[k], DISEASE = cmp$DISEASE[k],
             peak = rownames(open)[keep], pct_disease = a / n1, pct_healthy = b / n2, diff = a / n1 - b / n2,
             log2fc = log2((a / n1 + cfg$pseudo) / (b / n2 + cfg$pseudo)), chi2 = chi2, pval = pval,
             padj = p.adjust(pval, "BH"))
}))
da[, sig := padj < cfg$padj & abs(log2fc) >= cfg$log2fc]
da <- merge(da, annot, by = "peak", all.x = TRUE, sort = FALSE)

for (s in unique(da$set)) fwrite(da[set == s], file.path(out, paste0("da_", s, ".csv.gz")))
fwrite(da[sig == TRUE][order(set, comparison, -abs(log2fc))], file.path(out, "da_significant.csv"))

sm <- da[, .(n_tested = .N, n_up = sum(sig & log2fc > 0), n_down = sum(sig & log2fc < 0),
             median_log2fc = median(log2fc)), by = .(set, comparison)]
sm <- merge(cmp[, .(set, comparison, DATASET, DISEASE, tested, n_dis, n_ctrl, samples_dis, samples_ctrl,
                    med_nCount_ATAC_dis, med_nCount_ATAC_ctrl)], sm, by = c("set", "comparison"), all.x = TRUE)
fwrite(sm[order(set, DISEASE, DATASET)], file.path(out, "da_summary.csv"))
options(width = 250); print(sm[order(set, DISEASE, DATASET)], nrows = 300)
