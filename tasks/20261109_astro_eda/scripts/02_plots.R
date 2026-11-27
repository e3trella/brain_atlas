# 02_plots.R: plots for the exploratory analysis, from the small files written by 01_compute.R
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scattermore) })
td <- task_dir(); tb <- file.path(td, "results", "tables")
pd <- file.path(td, "results", "plots"); dir.create(pd, showWarnings = FALSE)
rd <- function(f) fread(file.path(tb, f))
sv <- function(p, f, w, h) ggsave(file.path(pd, f), p, width = w, height = h, dpi = 150, limitsize = FALSE)
theme_set(theme_classic(base_size = 10) + theme(strip.background = element_blank()))
cm <- readRDS(file.path(td, "results", "cell_meta.rds"))
cfg <- read_config()
cm[, AGE_GROUP := cut(as.numeric(AGE), c(cfg$age_breaks, Inf), labels = cfg$age_labels, right = FALSE)]
lv <- levels(cm$cluster)
cl_order <- function(x) factor(x, levels = lv)

# UMAP helpers: clusters labelled at their medians; covariates as one panel per level (level in colour, rest grey)
umap_cl <- function(r, title = r) {
  x <- cm[, .(u1 = get(paste0(r, "_1")), u2 = get(paste0(r, "_2")), cluster)]
  lab <- x[, .(u1 = median(u1), u2 = median(u2)), by = cluster]
  ggplot(x, aes(u1, u2, colour = cluster)) + geom_scattermore(pointsize = 1.2, pixels = c(1000, 1000)) +
    geom_label(data = lab, aes(label = cluster), size = 3, linewidth = 0, alpha = 0.7, colour = "black") +
    guides(colour = "none") + labs(title = title, x = NULL, y = NULL) + coord_equal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
}
umap_split <- function(col, r = "wnn.umap", ncol = 6) {
  x <- cm[, .(u1 = get(paste0(r, "_1")), u2 = get(paste0(r, "_2")), level = as.character(get(col)))]
  bg <- x[sample(.N, min(.N, 50000)), .(u1, u2)]
  n <- x[, .N, by = level]; x[n, on = "level", level := paste0(level, " (n=", i.N, ")")]
  if (is.factor(cm[[col]])) {  # keep the factor's level order in the panels
    l <- levels(cm[[col]]); x[, level := factor(level, levels = paste0(l, " (n=", n[l, on = "level", N], ")"))]
  }
  ggplot(x, aes(u1, u2)) + geom_scattermore(data = bg, colour = "grey85", pointsize = 1, pixels = c(500, 500)) +
    geom_scattermore(colour = "#2a6fdb", pointsize = 1.2, pixels = c(500, 500)) +
    facet_wrap(~level, ncol = ncol) + coord_equal() + labs(title = paste("wnn.umap by", col), x = NULL, y = NULL) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), strip.text = element_text(size = 7))
}
umap_num <- function(col, r = "wnn.umap", trans = "identity") {
  x <- cm[, .(u1 = get(paste0(r, "_1")), u2 = get(paste0(r, "_2")), v = get(col))][sample(.N)]
  ggplot(x, aes(u1, u2, colour = v)) + geom_scattermore(pointsize = 1.2, pixels = c(800, 800)) +
    scale_colour_viridis_c(trans = trans, name = NULL) + coord_equal() + labs(title = col, x = NULL, y = NULL) +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
}

# 1. Clusters on WNN, RNA, ATAC and MIDAS UMAPs
sv(umap_cl("wnn.umap"), "01_umap_wnn_clusters.png", 8, 8)
sv(wrap_plots(lapply(c("wnn.umap", "umap.rna", "umap.atac", "midas_Xmidasumap_"), umap_cl), ncol = 2),
   "02_umap_clusters_4_embeddings.png", 12, 12)

# 2. Covariates on WNN UMAP
for (g in c("DATASET", "DISEASE", "RL_3", "DATA_MODALITY", "WG_TYPE", "Gender", "AGE_GROUP")) {
  k <- uniqueN(cm[[g]]); nc <- min(6, k)
  sv(umap_split(g, ncol = nc), paste0("03_umap_wnn_by_", g, ".png"), 2.3 * nc, 2.5 * ceiling(k / nc) + 0.5)
}

# 3. QC and WNN modality weight on UMAP and per cluster
sv(wrap_plots(umap_num("nCount_RNA", trans = "log10"), umap_num("nFeature_RNA", trans = "log10"),
              umap_num("nCount_ATAC", trans = "log10"), umap_num("RNA.weight"), ncol = 2),
   "04_umap_wnn_qc.png", 11, 10)
qcl <- melt(cm[, .(cluster, DATA_MODALITY, nCount_RNA, nFeature_RNA, nCount_ATAC, RNA.weight)],
            id.vars = c("cluster", "DATA_MODALITY"))
p <- ggplot(qcl, aes(cluster, value)) + geom_violin(fill = "grey80", colour = NA, scale = "width") +
  geom_boxplot(width = 0.15, outlier.shape = NA) + facet_wrap(~variable, ncol = 1, scales = "free_y") +
  scale_y_log10() + labs(x = "cluster", y = NULL)
sv(p, "05_qc_violin_by_cluster.png", 10, 10)
p <- ggplot(cm, aes(cluster, RNA.weight, fill = DATA_MODALITY)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3) + labs(x = "cluster", title = "WNN RNA weight by cluster and measured modality")
sv(p, "06_rna_weight_by_cluster_modality.png", 11, 4)

# 4. Composition of each cluster
comp <- rd("composition_long.csv")[, cluster := cl_order(cluster)]
qc <- rd("qc_by_cluster.csv")[, cluster := cl_order(cluster)]
for (g in c("DATASET", "DISEASE", "RL_3", "DATA_MODALITY", "WG_TYPE", "Gender", "midas_leiden")) {
  p <- ggplot(comp[column == g], aes(cluster, frac_in_cluster, fill = level)) +
    geom_col(colour = "white", linewidth = 0.2, width = 0.85) +
    labs(y = "fraction of cells in cluster", fill = g, title = paste("Cluster composition by", g)) +
    theme(legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7))
  sv(p, paste0("07_composition_", g, ".png"), 10, 5)
}
# Enrichment of each dataset / disease / region in each cluster: log2(observed / expected share)
for (g in c("DATASET", "DISEASE", "RL_3")) {
  x <- comp[column == g]
  tot <- x[, .(overall = sum(N)), by = level][, overall := overall / sum(overall)]
  x <- merge(x, tot, by = "level")[, l2oe := pmax(pmin(log2((frac_in_cluster + 1e-4) / overall), 4), -4)]
  p <- ggplot(x, aes(cluster, level, fill = l2oe)) + geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(frac_in_cluster >= 0.1, round(frac_in_cluster * 100), "")), size = 2.3) +
    scale_fill_gradient2(low = "#2166ac", mid = "grey95", high = "#b2182b", limits = c(-4, 4),
                         name = "log2(obs/exp)") +
    labs(y = NULL, title = paste(g, "enrichment per cluster; numbers = % of cluster cells (>= 10%)"))
  sv(p, paste0("08_enrichment_", g, ".png"), 10, 1.5 + 0.22 * uniqueN(x$level))
}
p <- ggplot(qc, aes(cluster, top_dataset_frac)) + geom_col(fill = "grey60", width = 0.8) +
  geom_text(aes(label = top_dataset), angle = 90, hjust = -0.05, size = 2.6) +
  geom_point(aes(y = dataset_entropy), colour = "#b2182b", size = 2) +
  scale_y_continuous(limits = c(0, 1.6), breaks = seq(0, 1, 0.25)) +
  labs(y = "largest dataset share (bar) / normalised dataset entropy (red dot)",
       title = "Dataset concentration per cluster")
sv(p, "09_dataset_concentration.png", 9, 5)

# 5. Per-sample cluster proportions by disease (samples with >= 100 cells)
ps <- rd("sample_cluster_prop.csv")[n_sample >= 100][, cluster := cl_order(cluster)]
p <- ggplot(ps, aes(DISEASE, prop)) + geom_boxplot(outlier.shape = NA, colour = "grey40") +
  geom_jitter(aes(colour = DATA_MODALITY), width = 0.2, size = 0.4, alpha = 0.6) +
  facet_wrap(~cluster, scales = "free_y", ncol = 6) +
  labs(x = NULL, y = "fraction of the sample's astrocytes", title = "Per-sample cluster proportions (samples with >= 100 cells)") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
sv(p, "10_sample_prop_by_disease.png", 16, 10)

# 6. Dot plots: canonical genes and top 5 RNA markers per cluster
dot <- rd("dot_expression.csv")[, cluster := cl_order(cluster)]
can <- rd("canonical_genes.csv")
dotplot <- function(d, title) {
  d[, z := as.numeric(scale(log1p(avg_exp))), by = gene][is.na(z), z := 0]
  ggplot(d, aes(gene, cluster, size = pct_exp * 100, colour = pmax(pmin(z, 2.5), -2.5))) + geom_point() +
    scale_colour_gradient2(low = "#2166ac", mid = "grey90", high = "#b2182b", name = "scaled\nexpression") +
    scale_size_area(max_size = 4, name = "% expressing") + labs(x = NULL, y = "cluster", title = title) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7), panel.grid.major = element_line(colour = "grey95"))
}
d <- merge(dot, can, by = "gene")[, gene := factor(gene, levels = unique(can$gene))]
sv(dotplot(d, "Canonical astrocyte and contaminant genes") + facet_grid(~set, scales = "free_x", space = "free_x") +
     theme(strip.text = element_text(size = 7)), "11_dotplot_canonical.png", 16, 6)
top <- rd("rna_top_markers_dataset_consistency.csv")[, cluster := cl_order(cluster)][order(cluster, -auc)]
t5 <- top[, head(gene, 5), by = cluster]$V1
d <- dot[gene %in% t5][, gene := factor(gene, levels = unique(t5))]
sv(dotplot(d, "Top 5 RNA markers per cluster (by AUC)"), "12_dotplot_top_markers.png", 16, 6)

# 7. Marker consistency across datasets
cs <- top[, .(n_top = .N, n_consistent = sum(frac_pos >= 0.8, na.rm = TRUE), median_n_datasets = median(as.numeric(n_datasets), na.rm = TRUE)),
          by = cluster]
p <- ggplot(cs, aes(cluster, n_consistent / n_top)) + geom_col(fill = "grey60", width = 0.8) +
  geom_text(aes(label = median_n_datasets), vjust = -0.3, size = 2.8) + ylim(0, 1.05) +
  labs(y = "fraction of top markers higher in cluster in >= 80% of datasets",
       title = "Within-dataset consistency of top RNA markers (label = median number of datasets checked)")
sv(p, "13_marker_consistency.png", 9, 4.5)

# 8. Module scores per cluster (z-score across clusters)
mm <- melt(rd("module_mean_by_cluster.csv"), id.vars = "cluster")[, cluster := cl_order(cluster)]
mm[, z := as.numeric(scale(value)), by = variable]
p <- ggplot(mm, aes(cluster, variable, fill = z)) + geom_tile(colour = "white") +
  scale_fill_gradient2(low = "#2166ac", mid = "grey95", high = "#b2182b", name = "z across\nclusters") +
  labs(y = NULL, title = "Mean module score per cluster")
sv(p, "14_module_scores.png", 9, 4.5)

# 9. ATAC: cluster-specific peaks
da <- rd("atac_top_peaks.csv")[, cluster := cl_order(cluster)]
p <- ggplot(da, aes(pct_out, pct_in)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_point(size = 0.4, alpha = 0.5) + facet_wrap(~cluster, ncol = 6) + coord_equal() +
  labs(x = "fraction open in other cells", y = "fraction open in cluster",
       title = "Top 200 cluster-specific peaks per cluster (ranked by pct_in - pct_out)")
sv(p, "15_atac_top_peaks.png", 12, 7)
cat("plots written to", pd, "\n")
