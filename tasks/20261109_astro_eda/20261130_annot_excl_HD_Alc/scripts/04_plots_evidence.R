# 04_plots_evidence.R <Tel|Mid> <resolution> [merged]: plots of the evidence written by 03_evidence_branch.R
# (as ../20261109_annot_by_region/scripts/05_plots_evidence.R)
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scattermore) })
cfg <- read_config(); td <- task_dir()
a <- commandArgs(trailingOnly = TRUE); b <- a[1]; res <- a[2]; merged <- identical(a[3], "merged")
ev <- file.path(td, "results", b, paste0("evidence_res", res, if (merged) "_merged")); pd <- file.path(ev, "plots"); dir.create(pd, showWarnings = FALSE)
rd <- function(f) fread(file.path(ev, f))
sv <- function(p, f, w, h) ggsave(file.path(pd, f), p, width = w, height = h, dpi = 150, limitsize = FALSE)
theme_set(theme_classic(base_size = 10) + theme(strip.background = element_blank()))
div <- function(name, lim = NULL) scale_fill_gradient2(low = "#2166ac", mid = "grey95", high = "#b2182b", name = name, limits = lim)
hc <- readRDS(file.path(ev, "cluster_hclust.rds")); ord <- hc$labels[hc$order]
fo <- function(x) factor(as.character(x), levels = ord)

# 1. UMAP with clusters, tree of clusters
cm <- readRDS(file.path(td, "results", b, "cell_meta.rds"))
cm[, cl0 := as.character(get(paste0("wsnn_res.", res)))]
mg <- unlist(cfg$branch_merge[[b]])
if (merged && length(mg)) cm[cl0 %in% names(mg), cl0 := mg[cl0]]
cm[, cluster := fo(cl0)]
lab <- cm[, .(u1 = median(wnn.umap_1), u2 = median(wnn.umap_2)), by = cluster]
p <- ggplot(cm[sample(.N)], aes(wnn.umap_1, wnn.umap_2, colour = cluster)) + geom_scattermore(pointsize = 1.2, pixels = c(1000, 1000)) +
  geom_label(data = lab, aes(u1, u2, label = cluster), size = 3, linewidth = 0, alpha = 0.7, colour = "black") +
  guides(colour = "none") + coord_equal() + labs(title = paste(b, "res", res), x = NULL, y = NULL) +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
sv(p, "01_umap_clusters.png", 7, 7)
png(file.path(pd, "02_cluster_tree.png"), width = 900, height = 450, res = 120)
plot(hc, main = paste(b, "clusters: 1 - Pearson r, average linkage"), xlab = "", sub = ""); dev.off()

# 2. QC and dataset concentration, composition
qc <- rd("qc_by_cluster.csv")[, cluster := fo(cluster)]
p <- ggplot(qc, aes(cluster, top_dataset_frac, fill = single_dataset)) + geom_col(width = 0.8) +
  geom_text(aes(label = top_dataset), angle = 90, hjust = -0.05, size = 2.5) + geom_hline(yintercept = cfg$single_dataset_frac, linetype = 2) +
  scale_fill_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "grey60")) + scale_y_continuous(limits = c(0, 1.7), breaks = seq(0, 1, 0.25)) +
  labs(y = "largest dataset share", x = "cluster (tree order)", title = "Dataset concentration (red: single-dataset cluster)")
sv(p, "03_dataset_concentration.png", 9, 4.5)
comp <- rd("composition_long.csv")[, cluster := fo(cluster)]
for (g in c("DATASET", "DISEASE", "REGION_L3", "DATA_MODALITY", "global_cluster_merged", "prev_level2")) {
  p <- ggplot(comp[column == g], aes(cluster, frac_in_cluster, fill = level)) + geom_col(colour = "white", linewidth = 0.2, width = 0.85) +
    labs(y = "fraction of cells", x = "cluster (tree order)", fill = g, title = paste("Composition by", g)) +
    theme(legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7))
  sv(p, paste0("04_composition_", g, ".png"), 10, 4.5)
}

# 3. Gene set scores, contamination
gm <- melt(rd("gene_set_mean_by_cluster.csv")[, cluster := fo(cluster)], id.vars = "cluster")[, z := as.numeric(scale(value)), by = variable]
p <- ggplot(gm, aes(cluster, variable, fill = pmax(pmin(z, 3), -3))) + geom_tile(colour = "white") + div("z across\nclusters") +
  labs(x = "cluster (tree order)", y = NULL, title = "Mean gene set score per cluster")
sv(p, "05_gene_set_scores.png", 9, 5)
con <- melt(rd("contamination_frac_by_cluster.csv")[, cluster := fo(cluster)], id.vars = "cluster")
p <- ggplot(con, aes(cluster, value)) + geom_col(fill = "grey55", width = 0.8) + geom_hline(yintercept = 0.01, linetype = 2) +
  facet_wrap(~variable, ncol = 1, scales = "free_y") + labs(x = "cluster (tree order)", y = "fraction of cells",
  title = "Cells above the 99th percentile of each non-astrocyte score (dashed: 1% expected)")
sv(p, "06_contamination.png", 8, 8)

# 4. Dot plots: gene sets and top 5 markers (noise genes excluded)
dot <- rd("dot_expression.csv")[, cluster := fo(cluster)]
dotplot <- function(d, title) {
  d[, z := as.numeric(scale(log1p(avg_exp))), by = gene][is.na(z), z := 0]
  ggplot(d, aes(gene, cluster, size = pct_exp * 100, colour = pmax(pmin(z, 2.5), -2.5))) + geom_point() +
    scale_colour_gradient2(low = "#2166ac", mid = "grey90", high = "#b2182b", name = "scaled\nexpression") +
    scale_size_area(max_size = 4, name = "% expressing") + labs(x = NULL, y = "cluster (tree order)", title = title) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7), panel.grid.major = element_line(colour = "grey95"))
}
gsd <- rbindlist(lapply(names(cfg$gene_sets), function(s) data.table(set = s, gene = cfg$gene_sets[[s]])))
d <- merge(dot, gsd, by = "gene", allow.cartesian = TRUE)[, gene := factor(gene, levels = unique(gsd$gene))]
d[, set := factor(set, levels = names(cfg$gene_sets))]
sv(dotplot(d, "Gene set genes") + facet_grid(~set, scales = "free_x", space = "free_x") + theme(strip.text = element_text(size = 6, angle = 90)),
   "07_dotplot_gene_sets.png", 22, 0.25 * length(ord) + 2.5)
top <- rd("rna_top_markers_dataset_consistency.csv")[, cluster := fo(cluster)][order(cluster, -auc)]
t5 <- unique(top[, .(gene = head(gene, 5)), by = cluster]$gene)
sv(dotplot(dot[gene %in% t5][, gene := factor(gene, levels = t5)], "Top 5 RNA markers per cluster (by AUC)"),
   "08_dotplot_top_markers.png", 0.2 * length(t5) + 3, 0.25 * length(ord) + 2)
cs <- top[, .(frac_consistent = mean(frac_pos >= 0.8, na.rm = TRUE), med_n_datasets = median(as.numeric(n_datasets), na.rm = TRUE)), by = cluster]
p <- ggplot(cs, aes(cluster, frac_consistent)) + geom_col(fill = "grey60", width = 0.8) + geom_text(aes(label = med_n_datasets), vjust = -0.3, size = 2.8) +
  ylim(0, 1.05) + labs(x = "cluster (tree order)", y = "top markers higher in >= 80% of datasets",
  title = "Within-dataset consistency of top markers (label: median number of datasets checked)")
sv(p, "09_marker_consistency.png", 9, 4.5)

# 5. Disease vs Healthy within dataset
dw <- rd("disease_vs_healthy_within_dataset.csv")
if (nrow(dw)) {
  dw[, `:=`(comp = paste0(DATASET, ": ", DISEASE, " (", n_disease, " vs ", n_healthy, ")"), cluster = fo(cluster),
            lab = fifelse(p_wilcox < 0.01, "**", fifelse(p_wilcox < 0.05, "*", "")))]
  dw[mean_prop_disease < 0.01 & mean_prop_healthy < 0.01, log2_ratio := NA]
  p <- ggplot(dw, aes(cluster, comp, fill = pmax(pmin(log2_ratio, 4), -4))) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 3) +
    div("log2(disease /\nHealthy)", c(-4, 4)) + labs(x = "cluster (tree order)", y = NULL, title = "Per-sample cluster proportion, disease vs Healthy within dataset",
    subtitle = "grey: < 1% in both groups; * p < 0.05, ** p < 0.01 (Wilcoxon, uncorrected)")
  sv(p, "10_disease_vs_healthy.png", 10, 0.35 * uniqueN(dw$comp) + 2)
}
cat("plots written to", pd, "\n")
