# 03_plots.R: plots from the outputs of 01 and 02, one set per embedding.
source("src/io.R")
suppressPackageStartupMessages({ library(slingshot); library(data.table); library(ggplot2); library(patchwork) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); pd <- file.path(out, "plots"); dir.create(pd, showWarnings = FALSE)
e <- readRDS(file.path(out, "embeddings.rds")); sds <- readRDS(file.path(out, "slingshot.rds"))
pt <- fread(file.path(out, "pseudotime.csv.gz"))
cells <- e$cells
cl_col <- setNames(c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00"), cfg$clusters)
theme_set(theme_classic(base_size = 10))
pt_col <- scale_color_viridis_c(na.value = "grey85")

for (nm in cfg$embeddings) {
  s <- sds[[nm]]
  df <- cbind(cells, setNames(as.data.table(e[[nm]]), c("UMAP_1", "UMAP_2")))
  curves <- rbindlist(lapply(names(slingCurves(s)), function(l) {
    cv <- slingCurves(s)[[l]]; data.table(lineage = l, cv$s[cv$ord, , drop = FALSE])
  }))
  mst <- as.data.table(slingMST(s, as.df = TRUE))[order(Lineage, Order)]
  lab <- pt[embedding == nm, .(n = sum(!is.na(pseudotime))), by = lineage]
  lab <- setNames(paste0(lab$lineage, ": ", sapply(slingLineages(s)[lab$lineage], function(x)
    paste(sub("_.*", "", x), collapse = " > ")), " (", lab$n, " cells)"), lab$lineage)

  # 00: covariates on the embedding
  shuf <- df[sample(.N)]
  cov <- lapply(c("cluster", setdiff(cfg$meta_cols, "batch")), function(v)
    ggplot(shuf, aes(UMAP_1, UMAP_2, color = .data[[v]])) + geom_point(size = 0.05, alpha = 0.4) +
      guides(color = guide_legend(override.aes = list(size = 2, alpha = 1), ncol = 1)) + ggtitle(v) +
      (if (v == "cluster") scale_color_manual(values = cl_col) else NULL))
  ggsave(file.path(pd, paste0("00_", nm, "_covariates.png")), wrap_plots(cov, ncol = 2), width = 14, height = 15, dpi = 150)

  # 01: clusters, MST of cluster centres and principal curves
  p <- ggplot(shuf, aes(UMAP_1, UMAP_2)) + geom_point(aes(color = cluster), size = 0.05, alpha = 0.4) +
    geom_path(data = mst, aes(group = Lineage), linewidth = 0.4, linetype = "dashed") +
    geom_point(data = unique(mst[, .(Cluster, UMAP_1, UMAP_2)]), size = 2) +
    geom_path(data = curves, aes(group = lineage), linewidth = 0.8) +
    geom_text(data = curves[, .SD[.N], by = lineage], aes(label = lineage), hjust = -0.1, size = 3) +
    scale_color_manual(values = cl_col) + guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(title = nm, subtitle = paste(lab, collapse = "\n"))
  ggsave(file.path(pd, paste0("01_", nm, "_curves.png")), p, width = 8, height = 7, dpi = 200)

  # 02: pseudotime of each lineage on the embedding (grey: not on the lineage)
  d2 <- merge(pt[embedding == nm], df[, .(cell, UMAP_1, UMAP_2)], by = "cell")[order(lineage, !is.na(pseudotime))]
  p <- ggplot(d2, aes(UMAP_1, UMAP_2, color = pseudotime)) + geom_point(size = 0.05) +
    geom_path(data = curves, aes(UMAP_1, UMAP_2), inherit.aes = FALSE, color = "black", linewidth = 0.6) +
    facet_wrap(~lineage, labeller = as_labeller(lab)) + pt_col + ggtitle(nm)
  ggsave(file.path(pd, paste0("02_", nm, "_pseudotime.png")), p, width = 5 * min(3, length(lab)),
         height = 4.5 * ceiling(length(lab) / 3), dpi = 200)

  # 03: pseudotime by cluster
  d3 <- merge(pt[embedding == nm & !is.na(pseudotime)], cells[, .(cell, cluster)], by = "cell")
  p <- ggplot(d3, aes(cluster, pseudotime, fill = cluster)) + geom_violin(scale = "width", linewidth = 0.2) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.2) +
    facet_wrap(~lineage, labeller = as_labeller(lab), scales = "free_x") + coord_flip() +
    scale_fill_manual(values = cl_col, guide = "none") + labs(x = NULL, title = nm)
  ggsave(file.path(pd, paste0("03_", nm, "_pseudotime_by_cluster.png")), p, width = 5 * min(3, length(lab)),
         height = 3.5 * ceiling(length(lab) / 3), dpi = 200)

  # 04 / 05: per-sample median pseudotime by DISEASE and by DATASET
  d4 <- merge(pt[embedding == nm & !is.na(pseudotime)], cells[, .(cell, batch, DISEASE, DATASET)], by = "cell")
  d4 <- d4[, .(n = .N, median_pseudotime = median(pseudotime)), by = .(lineage, batch, DISEASE, DATASET)][n >= cfg$min_cells_sample]
  for (g in c("DISEASE", "DATASET")) {
    p <- ggplot(d4, aes(reorder(.data[[g]], median_pseudotime), median_pseudotime)) +
      geom_boxplot(outlier.shape = NA, linewidth = 0.3) + geom_jitter(width = 0.2, size = 0.6, alpha = 0.6) +
      facet_wrap(~lineage, labeller = as_labeller(lab), scales = "free_y") + coord_flip() +
      labs(x = NULL, y = "median pseudotime per sample",
           title = paste0(nm, ": samples with >= ", cfg$min_cells_sample, " cells on the lineage"))
    ggsave(file.path(pd, sprintf("%s_%s_sample_pseudotime_by_%s.png", if (g == "DISEASE") "04" else "05", nm, g)), p,
           width = 5 * min(3, length(lab)), height = (if (g == "DISEASE") 3.5 else 5.5) * ceiling(length(lab) / 3), dpi = 200)
  }
}
cat("done\n")
