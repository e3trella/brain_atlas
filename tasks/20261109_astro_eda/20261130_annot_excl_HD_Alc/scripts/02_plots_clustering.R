# 02_plots_clustering.R: plots and tables to choose the clustering resolution in each branch
# (as ../20261109_annot_by_region/scripts/03_plots_clustering.R, plus the previous level2 labels as reference)
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scattermore) })
cfg <- read_config(); td <- task_dir()
theme_set(theme_classic(base_size = 10) + theme(strip.background = element_blank()))
noaxis <- theme(axis.text = element_blank(), axis.ticks = element_blank())
sv <- function(p, d, f, w, h) ggsave(file.path(d, f), p, width = w, height = h, dpi = 150, limitsize = FALSE)

for (b in names(cfg$branches)) {
  f <- file.path(td, "results", b, "cell_meta.rds")
  if (!file.exists(f)) { cat("skip", b, ": no cell_meta.rds\n"); next }
  cm <- readRDS(f); pd <- file.path(td, "results", b, "plots"); dir.create(pd, showWarnings = FALSE)
  rc <- grep("^wsnn_res\\.", names(cm), value = TRUE)
  rc <- rc[order(as.numeric(sub("wsnn_res.", "", rc)))]
  for (r in rc) cm[[r]] <- factor(cm[[r]], levels = as.character(sort(as.integer(unique(as.character(cm[[r]]))))))
  set.seed(cfg$seed); cm <- cm[sample(.N)]

  umap_lab <- function(col, red = "wnn.umap") {
    x <- cm[, .(u1 = get(paste0(red, "_1")), u2 = get(paste0(red, "_2")), g = get(col))]
    lab <- x[, .(u1 = median(u1), u2 = median(u2)), by = g]
    ggplot(x, aes(u1, u2, colour = g)) + geom_scattermore(pointsize = 1.2, pixels = c(900, 900)) +
      geom_label(data = lab, aes(label = g), size = 2.6, linewidth = 0, alpha = 0.7, colour = "black") +
      guides(colour = "none") + coord_equal() + labs(title = paste0(col, " (", uniqueN(x$g), ")"), x = NULL, y = NULL) + noaxis
  }
  umap_split <- function(col, ncol = 6) {
    x <- cm[, .(u1 = wnn.umap_1, u2 = wnn.umap_2, level = as.character(get(col)))]
    n <- x[, .N, by = level]; x[n, on = "level", level := paste0(level, " (n=", i.N, ")")]
    bg <- x[seq_len(min(.N, 40000)), .(u1, u2)]
    k <- uniqueN(x$level); nc <- min(ncol, k)
    p <- ggplot(x, aes(u1, u2)) + geom_scattermore(data = bg, colour = "grey85", pointsize = 1, pixels = c(500, 500)) +
      geom_scattermore(colour = "#2a6fdb", pointsize = 1.2, pixels = c(500, 500)) + facet_wrap(~level, ncol = nc) +
      coord_equal() + labs(title = paste(b, "wnn.umap by", col), x = NULL, y = NULL) + noaxis +
      theme(strip.text = element_text(size = 7))
    sv(p, pd, paste0("02_umap_by_", col, ".png"), 2.3 * nc, 2.5 * ceiling(k / nc) + 0.5)
  }

  # 1. Clusters at each resolution, global clusters and previous level2 labels on the branch UMAP
  sv(wrap_plots(c(lapply(rc, umap_lab), list(umap_lab("global_cluster_merged"))), ncol = 3), pd, "01_umap_resolutions.png", 15, 10.5)
  sv(umap_lab("prev_level2"), pd, "01a_umap_prev_level2.png", 8, 8)
  sv(wrap_plots(umap_lab(rc[3], "umap.rna"), umap_lab(rc[3], "umap.atac"), umap_lab(rc[3], "global.wnn.umap"), ncol = 3),
     pd, "01b_umap_other_embeddings.png", 15, 5.5)
  for (g in c("DATASET", "DISEASE", "REGION_L2", "REGION_L3", "DATA_MODALITY", "prev_level2")) umap_split(g)

  # 2. How clusters split between consecutive resolutions (row: finer cluster, fill: fraction from each coarser cluster)
  tr <- rbindlist(lapply(seq_len(length(rc) - 1), function(i) {
    x <- cm[, .N, by = .(coarse = get(rc[i]), fine = get(rc[i + 1]))][, frac := N / sum(N), by = fine]
    x[, step := paste(rc[i], "->", rc[i + 1])]
  }))
  p <- ggplot(tr, aes(coarse, fine, fill = frac)) + geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(frac >= 0.1, N, "")), size = 1.8) +
    scale_fill_gradient(low = "grey95", high = "#08519c", limits = c(0, 1), name = "fraction of\nfiner cluster") +
    facet_wrap(~step, scales = "free", nrow = 1) + labs(x = "coarser resolution", y = "finer resolution")
  sv(p, pd, "03_resolution_transitions.png", 20, 7)

  # 3. Branch clusters vs previous level2 labels and dataset concentration, at each resolution
  for (r in rc) {
    x <- cm[, .N, by = .(cluster = get(r), prev = prev_level2)][, frac := N / sum(N), by = cluster]
    p1 <- ggplot(x, aes(prev, cluster, fill = frac)) + geom_tile(colour = "white") +
      geom_text(aes(label = ifelse(frac >= 0.1, round(100 * frac), "")), size = 2) +
      scale_fill_gradient(low = "grey95", high = "#08519c", limits = c(0, 1), name = "fraction of\nbranch cluster") +
      labs(x = "previous level2 (../20261109_annot_by_region)", y = paste(r, "cluster")) +
      theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
    dd <- cm[, .N, by = .(cluster = get(r), DATASET)][, p := N / sum(N), by = cluster]
    p2 <- ggplot(dd, aes(p, cluster, fill = DATASET)) + geom_col(colour = "white", linewidth = 0.1) +
      labs(x = "fraction of cluster", y = NULL) + theme(legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6))
    sv(p1 + p2 + plot_layout(widths = c(1.3, 1)) + plot_annotation(title = paste(b, r)), pd,
       paste0("04_prev_label_and_dataset_", r, ".png"), 16, 0.18 * nlevels(cm[[r]]) + 3)
  }

  # 4. Summary table per resolution and cluster
  st <- rbindlist(lapply(rc, function(r) {
    cm[, .(n_cells = .N, n_samples = uniqueN(batch), n_datasets = uniqueN(DATASET),
           top_dataset = names(which.max(table(DATASET))), top_dataset_frac = max(table(DATASET)) / .N,
           top_prev_level2 = names(which.max(table(prev_level2))), top_prev_level2_frac = max(table(prev_level2)) / .N,
           top_global = names(which.max(table(global_cluster_merged))), top_global_frac = max(table(global_cluster_merged)) / .N,
           med_nCount_RNA = median(as.numeric(nCount_RNA)), mean_RNA_weight = mean(RNA.weight)),
       by = .(cluster = get(r))][, resolution := sub("wsnn_res.", "", r)][order(cluster)]
  }))
  fwrite(st, file.path(td, "results", b, "clusters_by_resolution.csv"))
  print(st[, .(n_clusters = .N, min_size = min(n_cells), n_single_dataset_80 = sum(top_dataset_frac > 0.8),
               n_prev_label_80 = sum(top_prev_level2_frac > 0.8)), by = resolution])
}
