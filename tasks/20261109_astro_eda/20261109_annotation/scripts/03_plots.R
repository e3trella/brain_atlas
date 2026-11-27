# 03_plots.R: plots of the annotation evidence
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
td <- task_dir(); tb <- file.path(td, "results", "tables")
pd <- file.path(td, "results", "plots"); dir.create(pd, showWarnings = FALSE)
rd <- function(f) fread(file.path(tb, f))
sv <- function(p, f, w, h) ggsave(file.path(pd, f), p, width = w, height = h, dpi = 150, limitsize = FALSE)
theme_set(theme_classic(base_size = 10) + theme(strip.background = element_blank()))
div <- function(name, lim = NULL) scale_fill_gradient2(low = "#2166ac", mid = "grey95", high = "#b2182b", name = name, limits = lim)

# 1. Cluster similarity: dendrogram order, correlation heatmap
hc <- readRDS(file.path(td, "results", "cluster_hclust.rds"))
ord <- hc$labels[hc$order]
cc <- melt(rd("cluster_correlation.csv")[, cluster := as.character(cluster)], id.vars = "cluster", variable.name = "cluster2")
cc[, `:=`(cluster = factor(cluster, levels = ord), cluster2 = factor(cluster2, levels = ord))]
p <- ggplot(cc, aes(cluster, cluster2, fill = value)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", value)), size = 2) +
  scale_fill_viridis_c(name = "Pearson r") + labs(x = NULL, y = NULL,
  title = "Cluster similarity (mean log-expression over RNA variable features), ordered by average-linkage tree")
png(file.path(pd, "01_cluster_dendrogram.png"), width = 900, height = 500, res = 120)
plot(hc, main = "Clusters: 1 - Pearson r, average linkage", xlab = "", sub = ""); dev.off()
sv(p, "02_cluster_correlation.png", 9, 8)

# 2. Gene set scores per cluster (z across clusters), clusters in dendrogram order
gm <- melt(rd("gene_set_mean_by_cluster.csv")[, cluster := factor(as.character(cluster), levels = ord)], id.vars = "cluster")
gm[, z := as.numeric(scale(value)), by = variable]
p <- ggplot(gm, aes(cluster, variable, fill = pmax(pmin(z, 3), -3))) + geom_tile(colour = "white") + div("z across\nclusters") +
  labs(x = "cluster (dendrogram order)", y = NULL, title = "Mean gene set score (AddModuleScore) per cluster")
sv(p, "03_gene_set_scores.png", 9, 4.5)

# 3. Contamination: fraction of cells above the global 99th percentile of each non-astrocyte score
con <- melt(rd("contamination_frac_by_cluster.csv")[, cluster := factor(as.character(cluster), levels = ord)], id.vars = "cluster")
p <- ggplot(con, aes(cluster, value)) + geom_col(fill = "grey55", width = 0.8) + geom_hline(yintercept = 0.01, linetype = 2) +
  facet_wrap(~variable, ncol = 1, scales = "free_y") +
  labs(x = "cluster (dendrogram order)", y = "fraction of cells",
       title = "Cells above the 99th percentile of each score (dashed line = 1%, the expected fraction)")
sv(p, "04_contamination.png", 8, 8)
sc <- rd("gene_set_scores_cells.csv.gz")[, cluster := factor(as.character(cluster), levels = ord)]
p <- ggplot(melt(sc[, .(cluster, Neuron, Oligo, Astro_homeostatic)], id.vars = "cluster"), aes(cluster, value)) +
  geom_violin(fill = "grey80", colour = NA, scale = "width") + geom_boxplot(width = 0.15, outlier.shape = NA) +
  facet_wrap(~variable, ncol = 1, scales = "free_y") + labs(x = "cluster (dendrogram order)", y = "score")
sv(p, "05_neuron_oligo_scores.png", 9, 7)

# 4. Disease vs Healthy within dataset
dw <- rd("disease_vs_healthy_within_dataset.csv")
dw[, `:=`(comp = paste0(DATASET, ": ", DISEASE, " (", n_disease, " vs ", n_healthy, ")"),
          cluster = factor(as.character(cluster), levels = ord),
          lab = fifelse(p_wilcox < 0.01, "**", fifelse(p_wilcox < 0.05, "*", "")))]
dw[mean_prop_disease < 0.01 & mean_prop_healthy < 0.01, log2_ratio := NA]   # cluster nearly absent from the dataset
p <- ggplot(dw, aes(cluster, comp, fill = pmax(pmin(log2_ratio, 4), -4))) + geom_tile(colour = "white") +
  geom_text(aes(label = lab), size = 3) + div("log2(disease /\nHealthy)", c(-4, 4)) +
  labs(x = "cluster (dendrogram order)", y = NULL,
       title = "Per-sample cluster proportion, disease vs Healthy within dataset",
       subtitle = "grey: < 1% of cells in both groups; * p < 0.05, ** p < 0.01 (Wilcoxon, uncorrected)")
sv(p, "06_disease_vs_healthy_within_dataset.png", 11, 6.5)
cat("plots written to", pd, "\n")
