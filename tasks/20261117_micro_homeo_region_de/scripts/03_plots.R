# 03_plots.R: plots from the outputs of 02_de.R.
source("src/io.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel)
})
cfg <- read_config(); td <- task_dir()
# Usage: Rscript 03_plots.R [raw|midas], as for 02_de.R
src <- commandArgs(TRUE)[1]; if (is.na(src)) src <- "raw"
out <- file.path(td, "results", src); pl <- file.path(out, "plots"); dir.create(pl, recursive = TRUE, showWarnings = FALSE)
r1 <- cfg$regions[1]; r2 <- cfg$regions[2]
tt <- fread(file.path(out, "tables", "de_all.csv"))
lc <- readRDS(file.path(out, "logcpm.rds"))
theme_set(theme_bw(base_size = 11))

# 01 MDS of the pseudobulk samples (top 500 genes, leading logFC distance)
mds <- limma::plotMDS(lc$lcpm, top = 500, plot = FALSE)
d <- cbind(lc$samples, x = mds$x, y = mds$y)
p <- ggplot(d, aes(x, y, colour = dataset, shape = region, size = n_cells)) + geom_point(alpha = 0.8) +
  scale_size_continuous(range = c(1, 4), trans = "log10") +
  labs(x = sprintf("Dim 1 (%.0f%%)", 100 * mds$var.explained[1]), y = sprintf("Dim 2 (%.0f%%)", 100 * mds$var.explained[2]),
       title = paste0("Pseudobulk samples, Healthy Homeostatic microglia (", src, " counts)"))
ggsave(file.path(pl, "01_mds_samples.png"), p, width = 8.5, height = 5.5, dpi = 200)

# 02 Volcano; labelled: top genes that are also separated at dataset level
tt[, class := fifelse(!sig, "not significant", fifelse(ds_separated, "significant, datasets separated", "significant, datasets overlap"))]
top <- tt[sig & ds_separated][order(-abs(ds_logFC)), head(.SD, cfg$n_top), by = direction]
p <- ggplot(tt, aes(logFC, -log10(FDR), colour = class)) + geom_point(size = 0.5, alpha = 0.6) +
  geom_text_repel(data = top, aes(label = gene), colour = "black", size = 2.6, max.overlaps = Inf, segment.size = 0.2) +
  scale_colour_manual(values = c("not significant" = "grey75", "significant, datasets overlap" = "#E69F00",
                                 "significant, datasets separated" = "#0072B2")) +
  labs(x = sprintf("log2FC (%s / %s)", r1, r2), y = "-log10 FDR", colour = NULL) + theme(legend.position = "top")
ggsave(file.path(pl, "02_volcano.png"), p, width = 8, height = 7, dpi = 200)

# 03 logFC of the sample-level test against the dataset-level logFC
p <- ggplot(tt, aes(logFC, ds_logFC, colour = class)) + geom_point(size = 0.5, alpha = 0.6) + geom_abline(linetype = 2) +
  scale_colour_manual(values = c("not significant" = "grey75", "significant, datasets overlap" = "#E69F00",
                                 "significant, datasets separated" = "#0072B2")) +
  labs(x = "log2FC, samples as replicates (edgeR)", y = "log2FC, mean of dataset means", colour = NULL) + theme(legend.position = "top")
ggsave(file.path(pl, "03_logfc_sample_vs_dataset.png"), p, width = 6.5, height = 6.5, dpi = 200)

# 04 Dataset means of the top genes, centred per gene
if (nrow(top) == 0) quit(save = "no")
h <-as.data.table(as.table(lc$dataset_means[top$gene, ]))
setnames(h, c("gene", "dataset", "logcpm"))
h[, z := logcpm - mean(logcpm), by = gene]
h[, region := lc$datasets$region[match(dataset, lc$datasets$dataset)]]
h[, gene := factor(gene, levels = rev(top$gene))]
h[, direction := top$direction[match(gene, top$gene)]]
p <- ggplot(h, aes(dataset, gene, fill = z)) + geom_tile() +
  facet_grid(direction ~ region, scales = "free", space = "free") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "logCPM -\ngene mean") +
  labs(x = NULL, y = NULL) + theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 7))
ggsave(file.path(pl, "04_top_genes_by_dataset.png"), p, width = 8, height = 9, dpi = 200)
