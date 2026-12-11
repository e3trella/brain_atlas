# 02_plots.R: UMAPs of the clusters at each resolution and of the covariates, orientation genes, cluster composition
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results/plots"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS(file.path(td, "results/vascular_wnn.rds"))
cm <- readRDS(file.path(td, "results/cell_meta.rds"))
res_cols <- paste0("wsnn_res.", cfg$wnn$resolutions)

umap_plot <- function(d, red, col, label = TRUE, size = 0.3) {
  x <- paste0(red, "_1"); y <- paste0(red, "_2")
  p <- ggplot(d, aes(.data[[x]], .data[[y]], colour = .data[[col]])) +
    geom_point(size = size, stroke = 0) +
    labs(title = col, x = NULL, y = NULL) +
    theme_classic(base_size = 8) +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
  if (is.numeric(d[[col]])) return(p + scale_colour_viridis_c())
  p <- p + guides(colour = guide_legend(override.aes = list(size = 2), ncol = if (n_distinct(d[[col]]) > 15) 2 else 1))
  if (label) {
    lab <- summarise(d, across(c(all_of(x), all_of(y)), median), .by = all_of(col))
    p <- p + geom_text(data = lab, aes(label = .data[[col]]), colour = "black", size = 2.5) + theme(legend.position = "none")
  }
  p
}

# Clusters at each resolution on the WNN UMAP
p <- wrap_plots(lapply(res_cols, \(r) umap_plot(cm, "wnn.umap", r)), ncol = 3)
ggsave(file.path(out, "01_wnn_umap_clusters.png"), p, width = 12, height = 8, dpi = 150)

# Covariates
cov <- c("DATASET", "DATA_MODALITY", "REGION_L2", "DISEASE", "midas_leiden", "RNA.weight", "nCount_RNA", "nCount_ATAC")
cm2 <- mutate(cm, midas_leiden = factor(midas_leiden), across(c(nCount_RNA, nCount_ATAC), log10))
p <- wrap_plots(lapply(cov, \(v) umap_plot(cm2, "wnn.umap", v, label = v == "midas_leiden")), ncol = 3)
ggsave(file.path(out, "02_wnn_umap_covariates.png"), p, width = 16, height = 14, dpi = 150)

# The same clusters on the other embeddings
mid <- res_cols[ceiling(length(res_cols) / 2)]
p <- wrap_plots(lapply(c("wnn.umap", "umap.rna", "umap.atac", "umap.midas", "global.umap"),
                       \(r) umap_plot(cm, r, mid) + labs(title = paste(r, mid))), ncol = 3)
ggsave(file.path(out, "03_embeddings.png"), p, width = 12, height = 8, dpi = 150)

# Orientation genes (x_bc, log-normalised)
genes <- intersect(cfg$check_genes, rownames(obj[["RNA"]]))
cat("check genes not found:", setdiff(cfg$check_genes, genes), "\n")
p <- FeaturePlot(obj, features = genes, reduction = "wnn.umap", order = TRUE, pt.size = 0.1, ncol = 4) &
  theme(axis.text = element_blank(), axis.ticks = element_blank(), plot.title = element_text(size = 9))
ggsave(file.path(out, "04_check_genes_umap.png"), p, width = 14, height = 14, dpi = 150)
for (r in res_cols) {
  p <- DotPlot(obj, features = genes, group.by = r) + RotatedAxis() + labs(title = r)
  ggsave(file.path(out, paste0("05_dotplot_", r, ".png")), p, width = 8, height = 2 + 0.25 * n_distinct(cm[[r]]), dpi = 150)
}

# Cluster composition: cells, samples, main dataset, modality fractions, depth
comp <- cm |>
  pivot_longer(all_of(res_cols), names_to = "resolution", values_to = "cluster") |>
  summarise(n_cells = n(),
            n_samples = n_distinct(batch),
            n_datasets = n_distinct(DATASET),
            top_dataset = names(which.max(table(DATASET))),
            top_dataset_frac = round(max(table(DATASET)) / n(), 2),
            top_sample_frac = round(max(table(batch)) / n(), 2),
            frac_snRNA = round(mean(DATA_MODALITY == "snRNA"), 2),
            frac_multiome = round(mean(DATA_MODALITY == "snRNA_snATAC"), 2),
            frac_snATAC = round(mean(DATA_MODALITY == "snATAC"), 2),
            median_nCount_RNA = median(nCount_RNA),
            median_nCount_ATAC = median(nCount_ATAC),
            median_RNA_weight = round(median(RNA.weight), 2),
            .by = c(resolution, cluster)) |>
  arrange(resolution, as.integer(as.character(cluster)))
write_csv(comp, file.path(td, "results/cluster_composition.csv"))
print(count(cm, DATA_MODALITY))
