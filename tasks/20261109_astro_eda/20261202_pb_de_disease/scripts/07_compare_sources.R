# 07_compare_sources.R: DE on measured RNA (results/measured/) vs DE on the object's MIDAS-reconstructed counts (results/),
# per contrast: DE genes in each, overlap, and Pearson r of log2FC over genes tested in both.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "measured")
a <- readRDS(file.path(td, "results", "tables", "de_results.rds"))[, src := "midas"]
b <- readRDS(file.path(out, "tables", "de_results.rds"))[, src := "measured"]
ca <- fread(file.path(td, "results", "tables", "contrasts.csv")); cb <- fread(file.path(out, "tables", "contrasts.csv"))
k <- c("population", "DATASET", "DISEASE")

m <- merge(a[, c(k, "gene", "logFC", "FDR", "sig"), with = FALSE], b[, c(k, "gene", "logFC", "FDR", "sig"), with = FALSE],
           by = c(k, "gene"), suffixes = c("_midas", "_measured"), all = TRUE)
cmp <- m[, .(de_midas = sum(sig_midas, na.rm = TRUE), de_measured = sum(sig_measured, na.rm = TRUE),
             de_both = sum(sig_midas & sig_measured & sign(logFC_midas) == sign(logFC_measured), na.rm = TRUE),
             genes_both = sum(!is.na(logFC_midas) & !is.na(logFC_measured)),
             r_lfc = cor(logFC_midas, logFC_measured, use = "complete.obs")), by = k]
cmp <- merge(merge(cb[, c(k, "n_disease", "n_healthy", "status"), with = FALSE], cmp, by = k, all.x = TRUE),
             ca[, c(k, "n_disease", "n_healthy"), with = FALSE], by = k, suffixes = c("", "_midas"), all = TRUE)
setorderv(cmp, k)
fwrite(cmp, file.path(out, "tables", "compare_measured_vs_midas.csv"))
print(cmp[, !c("status")], nrows = 200)

d <- m[population == "all" & !is.na(logFC_midas) & !is.na(logFC_measured)]
d[, contrast := paste0(DATASET, ": ", DISEASE)]
d[, call := fcase(sig_midas & sig_measured, "both", sig_midas, "MIDAS only", sig_measured, "measured only", default = "neither")]
d[, call := factor(call, levels = c("neither", "MIDAS only", "measured only", "both"))]
p <- ggplot(d[order(call)], aes(logFC_midas, logFC_measured, colour = call)) +
  geom_abline(linewidth = 0.3, colour = "#999999") + geom_point(size = 0.4) +
  scale_colour_manual(values = c(neither = "#d9d9d9", `MIDAS only` = "#f47230", `measured only` = "#257de0", both = "#191919"), name = "DE call") +
  facet_wrap(~ contrast, ncol = 5, scales = "free") +
  labs(x = "log2FC, object counts (MIDAS-reconstructed)", y = "log2FC, measured counts",
       title = "Disease vs Healthy, all astrocytes: measured vs MIDAS-reconstructed counts") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "#efefef")) +
  guides(colour = guide_legend(override.aes = list(size = 2)))
ggsave(file.path(out, "plots", "05_lfc_measured_vs_midas_all.png"), p, width = 15, height = 12, dpi = 150)
