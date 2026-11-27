# 02_plot.R: heatmap of the fraction of cells with each marker-gene peak open, per subtype (as
# tasks/20261127_atlas_grope/results/plots/05_oligo_lineage_peaks.png). Reads only the outputs of 01_compute.R.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results"); dir.create(file.path(res, "plots"), showWarnings = FALSE)
dcfg <- yaml::read_yaml(cfg$dotplot_config)
subtypes <- names(dcfg$subtypes)
blocks <- names(dcfg$gene_blocks)
genes <- unlist(dcfg$gene_blocks, use.names = FALSE)
name <- function(st) vapply(dcfg$subtypes[st], `[`, "", 1)   # display name, e.g. "C1 Homeostatic"

oc <- readRDS(file.path(res, "subtype_open_counts.rds"))
dep <- oc$subtypes
pg <- fread(file.path(res, "tables", "marker_gene_peaks.csv"))

# Fraction of cells with the peak open (pct) and depth-normalised fraction: pct divided by the subtype's mean number of
# open peaks per cell relative to the mean over all cells of the set
frac <- function(s) {
  d <- dep[set == s][match(subtypes, subtype)]
  pct <- sweep(oc$open[[s]][unique(pg$peak), subtypes, drop = FALSE], 2, d$n_cells, "/")
  rel <- d$mean_depth / (sum(d$n_cells * d$mean_depth) / sum(d$n_cells))
  list(pct = pct, norm = sweep(pct, 2, rel, "/"))
}
fa <- frac("all"); fm <- frac("measured")

# Peaks shown: open in >= min_pct of one subtype (all cells); per gene the max_peaks_per_gene with the highest maximum
pg[, max_pct := apply(fa$pct[peak, , drop = FALSE], 1, max)]
pg[, top_subtype := subtypes[apply(fa$pct[peak, , drop = FALSE], 1, which.max)]]
pg[, top_subtype_norm := subtypes[apply(fa$norm[peak, , drop = FALSE], 1, which.max)]]
pg[, shown := max_pct >= cfg$min_pct & frank(-max_pct, ties.method = "first") <= cfg$max_peaks_per_gene, by = gene]
sel <- pg[shown == TRUE][order(match(block, blocks), match(gene, genes), dist_tss)]
sel[, label := paste(gene, ifelse(abs(dist_tss) <= cfg$tss_window_bp, "TSS",
                                  sprintf("%+.0f kb", dist_tss / 1000)))]
sel[, label := make.unique(label, sep = " #")]
cat("peaks shown:", nrow(sel), "| genes with no peak shown:", setdiff(genes, sel$gene), "\n")

# Table: all marker-gene peaks with pct (all cells, measured ATAC cells) and depth-normalised pct per subtype
wide <- function(m, pre) setnames(as.data.table(m, keep.rownames = "peak"), c("peak", paste0(pre, subtypes)))
tab <- Reduce(function(x, y) merge(x, y, by = "peak"),
              list(pg, wide(fa$pct, "pct_"), wide(fa$norm, "norm_"), wide(fm$pct, "pct_measured_")))
fwrite(tab[order(match(block, blocks), match(gene, genes), dist_tss)], file.path(res, "tables", "marker_peaks_pct.csv"))

# Does the subtype the gene marks have the highest value? Shown peaks, and all peaks open in >= min_pct of one subtype
own <- function(x) x[, .(n_peaks = .N, raw = sum(top_subtype == block), norm = sum(top_subtype_norm == block),
                         measured = sum(subtypes[apply(fm$pct[peak, , drop = FALSE], 1, which.max)] == block)),
                     by = block]
cat("\npeaks whose highest subtype is the subtype the gene marks (raw, depth-normalised, measured ATAC):\n")
cat("shown peaks:\n"); print(own(sel))
cat("all peaks open in >= min_pct of one subtype:\n"); print(own(pg[max_pct >= cfg$min_pct]))
cat("\ncolumn medians over shown peaks (raw pct, all cells):\n")
print(round(apply(fa$pct[sel$peak, ], 2, median), 3))

# Segments of a dendrogram drawn from an hclust object, leaves at x = 1..n in hc$order, height on y
dendro_segments <- function(hc) {
  leaf_x <- match(seq_along(hc$order), hc$order)
  x <- numeric(nrow(hc$merge))
  nx <- function(k) if (k < 0) leaf_x[-k] else x[k]
  nh <- function(k) if (k < 0) 0 else hc$height[k]
  rbindlist(lapply(seq_len(nrow(hc$merge)), function(i) {
    a <- hc$merge[i, 1]; b <- hc$merge[i, 2]; h <- hc$height[i]
    x[i] <<- (nx(a) + nx(b)) / 2
    data.table(x = c(nx(a), nx(b), nx(a)), xend = c(nx(a), nx(b), nx(b)), y = c(nh(a), nh(b), h), yend = h)
  }))
}

# cluster_cols: order the subtypes by hierarchical clustering of the plotted values (rows keep their order) and draw
# the dendrogram above the heatmap
heatmap <- function(m, fill_lab, file, n_lab = NULL, cluster_cols = FALSE) {
  mu <- m[unique(sel$peak), , drop = FALSE]   # a peak can belong to two marker genes
  col_order <- subtypes
  if (cluster_cols) {
    hc <- hclust(dist(t(mu), method = cfg$col_dist), method = cfg$col_linkage)
    col_order <- hc$labels[hc$order]
    cat("\n", file, "column order:", col_order, "\n")
  }
  d <- as.data.table(as.table(mu))
  setnames(d, c("peak", "subtype", "value"))
  d <- merge(d, sel[, .(peak, label, block)], by = "peak", allow.cartesian = TRUE)
  d[, `:=`(label = factor(label, levels = rev(sel$label)),
           block = factor(sub("^(C[0-9]+)_.*", "\\1", block), levels = sub("^(C[0-9]+)_.*", "\\1", blocks)),
           subtype = factor(subtype, levels = col_order))]
  xl <- setNames(name(subtypes), subtypes); if (!is.null(n_lab)) xl[] <- paste0(xl, " (", n_lab, ")")
  p <- ggplot(d, aes(subtype, label, fill = value)) +
    geom_tile() +
    facet_grid(block ~ ., scales = "free_y", space = "free_y") +
    scale_fill_distiller(palette = "Blues", direction = 1, limits = c(0, max(d$value, na.rm = TRUE)),
                         name = fill_lab, na.value = "grey80") +
    scale_x_discrete(labels = xl, expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
          axis.text.y = element_text(size = 5.5, colour = "black"), panel.grid = element_blank(),
          strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing.y = unit(0.6, "mm"),
          legend.title = element_text(angle = 90, hjust = 0.5), legend.title.position = "right",
          legend.key.height = unit(18, "mm"), legend.key.width = unit(3, "mm"))
  h <- 1.6 + 0.105 * nrow(sel)
  if (cluster_cols) {
    dg <- ggplot(dendro_segments(hc)) +
      geom_segment(aes(x, y, xend = xend, yend = yend), linewidth = 0.3) +
      scale_x_continuous(limits = c(0.5, length(col_order) + 0.5), expand = c(0, 0)) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
      theme_void()
    p <- patchwork::wrap_plots(dg, p, ncol = 1, heights = c(0.5, 0.105 * nrow(sel)), guides = "collect")
    h <- h + 0.5
  }
  ggsave(file.path(res, "plots", file), p, width = 6, height = h, dpi = 150, bg = "white", limitsize = FALSE)
}
heatmap(fa$pct, "fraction of cells with peak open", "01_marker_peaks_pct.png", cluster_cols = TRUE)
heatmap(fa$norm, "fraction open / relative ATAC depth", "02_marker_peaks_pct_depth_norm.png")
heatmap(fm$pct, "fraction of cells with peak open (measured ATAC)", "03_marker_peaks_pct_measured.png",
        n_lab = dep[set == "measured"][match(subtypes, subtype), format(n_cells, big.mark = ",", trim = TRUE)])
cat("done\n")
