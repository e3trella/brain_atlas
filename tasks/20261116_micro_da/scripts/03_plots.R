# 03_plots.R: plots from the tables of 02_da.R.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
tab <- file.path(td, "results", "tables")
out <- file.path(td, "results", "plots"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_bw(base_size = 11))

sm <- fread(file.path(tab, "da_summary.csv"))[tested == TRUE]
sets <- c("All", setdiff(unique(sm$set), "All"))

# 1. Number of significant peaks per comparison and set
long <- melt(sm, id.vars = c("set", "comparison"), measure.vars = c("n_up", "n_down"), variable.name = "direction", value.name = "n")
long[, `:=`(n = ifelse(direction == "n_down", -n, n), set = factor(set, sets))]
p <- ggplot(long, aes(n, comparison, fill = direction)) + geom_col() + facet_wrap(~set, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = c(n_up = "#B2182B", n_down = "#2166AC"), labels = c("more open in disease", "more open in Healthy")) +
  labs(x = "significant peaks", y = NULL, fill = NULL) + theme(legend.position = "bottom")
ggsave(file.path(out, "01_n_da_peaks.png"), p, width = 13, height = 6, dpi = 150)

# 2. ATAC depth of the two groups against the median log2fc of all tested peaks
p <- ggplot(sm, aes(log2(med_nCount_ATAC_dis / med_nCount_ATAC_ctrl), median_log2fc, colour = set)) + geom_point(size = 2) +
  geom_hline(yintercept = 0, linetype = 2) + geom_vline(xintercept = 0, linetype = 2) +
  labs(x = "log2 ratio of median nCount_ATAC (disease / Healthy)", y = "median log2fc of tested peaks")
ggsave(file.path(out, "02_depth_vs_median_log2fc.png"), p, width = 6.5, height = 5, dpi = 150)

# 3. Fraction of cells with the peak open, disease against Healthy, per comparison
for (s in sets) {
  d <- fread(file.path(tab, paste0("da_", s, ".csv.gz")), select = c("comparison", "pct_disease", "pct_healthy", "sig"))
  n <- uniqueN(d$comparison); nc <- min(5, n)
  p <- ggplot(d, aes(pct_healthy, pct_disease)) + geom_bin2d(bins = 80) + geom_abline(colour = "red", linewidth = 0.3) +
    scale_fill_viridis_c(trans = "log10") + facet_wrap(~comparison, ncol = nc) + coord_equal() +
    labs(title = paste0(s, ": fraction of cells with the peak open"), x = "Healthy", y = "disease", fill = "peaks")
  ggsave(file.path(out, paste0("03_pct_scatter_", s, ".png")), p, width = 3 * nc + 1.5, height = 3 * ceiling(n / nc) + 1, dpi = 130)
}
