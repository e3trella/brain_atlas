# 05_subtype_plots.R: plots from the tables of 04_subtype_da.R.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
tab <- file.path(td, "results", "tables")
out <- file.path(td, "results", "plots"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_bw(base_size = 11))

sm <- fread(file.path(tab, "subtype_da_summary.csv"))
lev <- sm$subtype[order(as.integer(sub("^C(\\d+)_.*", "\\1", sm$subtype)))]

# 1. Number of significant peaks per subtype
long <- melt(sm, id.vars = "subtype", measure.vars = c("n_up", "n_down"), variable.name = "direction", value.name = "n")
long[, `:=`(n = ifelse(direction == "n_down", -n, n), subtype = factor(subtype, rev(lev)))]
p <- ggplot(long, aes(n, subtype, fill = direction)) + geom_col() +
  scale_fill_manual(values = c(n_up = "#B2182B", n_down = "#2166AC"), labels = c("more open in subtype", "less open in subtype")) +
  labs(x = "significant peaks (subtype vs other subtypes)", y = NULL, fill = NULL) + theme(legend.position = "bottom")
ggsave(file.path(out, "04_subtype_n_da_peaks.png"), p, width = 7, height = 4.5, dpi = 150)

# 2. ATAC depth of the subtype against the median log2fc of all tested peaks
p <- ggplot(sm, aes(med_nCount_ATAC, median_log2fc, label = subtype)) + geom_point(size = 2) +
  geom_text(size = 3, vjust = -0.8) + geom_hline(yintercept = 0, linetype = 2) + scale_x_log10() +
  labs(x = "median nCount_ATAC of the subtype", y = "median log2fc of tested peaks")
ggsave(file.path(out, "05_subtype_depth_vs_median_log2fc.png"), p, width = 7, height = 5, dpi = 150)

# 3. Top peaks more open in each subtype: fraction of cells with the peak open in every subtype
sig <- fread(file.path(tab, "subtype_da_significant.csv"))[log2fc > 0]
top <- sig[order(-log2fc), head(.SD, cfg$n_top_peaks), by = subtype]
x <- readRDS(file.path(td, "results", "subtype_open_counts.rds"))
pct <- sweep(x$open[unique(top$peak), , drop = FALSE], 2, x$n_cells, "/")
top[, row := paste0(closest_gene, " | ", peak, " | ", subtype)]
h <- rbindlist(lapply(seq_len(nrow(top)), function(i)
  data.table(row = top$row[i], top_in = top$subtype[i], subtype = colnames(pct), pct = pct[top$peak[i], ])))
h[, `:=`(row = factor(row, rev(top[order(match(subtype, lev))]$row)), subtype = factor(subtype, lev), top_in = factor(top_in, lev))]
p <- ggplot(h, aes(subtype, row, fill = pct)) + geom_tile() + scale_fill_viridis_c() +
  facet_grid(top_in ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(l) sub(" \\| [^|]*$", "", l)) +
  labs(x = NULL, y = NULL, fill = "fraction of\ncells open") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 6),
        strip.text.y = element_text(angle = 0, size = 7), panel.spacing = unit(1, "pt"))
ggsave(file.path(out, "06_subtype_top_peaks_heatmap.png"), p, width = 10, height = 0.14 * nrow(top) + 2.5, dpi = 150)
