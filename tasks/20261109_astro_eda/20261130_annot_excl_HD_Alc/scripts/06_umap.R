# 06_umap.R <Tel|Mid> <resolution>: wnn.umap coloured by cluster and by previous level2, plus one panel per cluster.
# Labels sit in the densest 2-D bin of each group (not the median), so scattered groups are labelled where most of their cells are.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scattermore) })
cfg <- read_config(); td <- task_dir()
a <- commandArgs(trailingOnly = TRUE); b <- a[1]; res <- a[2]
pd <- file.path(td, "results", b, "plots"); dir.create(pd, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10) + theme(axis.text = element_blank(), axis.ticks = element_blank(),
                                                strip.background = element_blank()))
# Kelly's colours of maximum contrast, without white and black
pal <- c("#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280", "#848482", "#008856", "#E68FAC", "#0067A5",
         "#F99379", "#604E97", "#F6A600", "#B3446C", "#DCD300", "#882D17", "#8DB600", "#654522", "#E25822", "#2B3D26")

cm <- readRDS(file.path(td, "results", b, "cell_meta.rds"))
cm[, cluster := as.character(get(paste0("wsnn_res.", res)))]
cm[, cluster := factor(cluster, levels = as.character(sort(as.integer(unique(cluster)))))]
set.seed(cfg$seed); cm <- cm[sample(.N)]
nb <- 60  # bins per axis for the label position
cm[, `:=`(bx = cut(wnn.umap_1, nb, labels = FALSE), b2 = cut(wnn.umap_2, nb, labels = FALSE))]
mode_pos <- function(g) cm[, .(n = .N, u1 = median(wnn.umap_1), u2 = median(wnn.umap_2)), by = c(g, "bx", "b2")][
  order(-n)][, .SD[1], by = g][, .(grp = get(g), u1, u2)]

umap_col <- function(g, min_cells = 0) {
  lv <- if (is.factor(cm[[g]])) levels(cm[[g]]) else sort(unique(cm[[g]]))
  if (length(lv) > length(pal)) stop(g, ": more groups than colours")
  n <- cm[, .N, by = g]; lab <- mode_pos(g)[grp %in% n[N >= min_cells][[g]]]
  ggplot(cm, aes(wnn.umap_1, wnn.umap_2, colour = factor(get(g), levels = lv))) +
    geom_scattermore(pointsize = 1.6, pixels = c(1400, 1400)) +
    geom_label(data = lab, aes(u1, u2, label = grp), inherit.aes = FALSE, size = 3, linewidth = 0, alpha = 0.8,
               label.padding = unit(0.12, "lines")) +
    scale_colour_manual(values = setNames(pal[seq_along(lv)], lv), name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1)) + coord_equal() + labs(x = NULL, y = NULL)
}

p1 <- umap_col("cluster") + labs(title = sprintf("%s wnn.umap, res %s (%d clusters, %s cells)", b, res, nlevels(cm$cluster),
                                                format(nrow(cm), big.mark = ",")))
ggsave(file.path(pd, sprintf("06_umap_res%s.png", res)), p1, width = 9, height = 8, dpi = 200)
p2 <- umap_col("prev_level2", min_cells = 50) +
  labs(title = "Previous level2 (../20261109_annot_by_region)", subtitle = "labels only for labels with >= 50 cells")
ggsave(file.path(pd, "06_umap_prev_level2.png"), p2, width = 11, height = 8, dpi = 200)
ggsave(file.path(pd, sprintf("06_umap_res%s_vs_prev_level2.png", res)), p1 + p2, width = 20, height = 8.5, dpi = 150)

# One panel per cluster: the cluster in colour over all cells in grey
n <- cm[, .N, by = cluster]
cm[n, on = "cluster", panel := sprintf("%s (n=%s)", cluster, format(i.N, big.mark = ",", trim = TRUE))]
cm[, panel := factor(panel, levels = unique(panel[order(cluster)]))]
bg <- cm[, .(wnn.umap_1, wnn.umap_2)]
p3 <- ggplot(cm, aes(wnn.umap_1, wnn.umap_2)) +
  geom_scattermore(data = bg, colour = "grey88", pointsize = 1, pixels = c(500, 500)) +
  geom_scattermore(aes(colour = cluster), pointsize = 1.4, pixels = c(500, 500)) +
  scale_colour_manual(values = setNames(pal[seq_len(nlevels(cm$cluster))], levels(cm$cluster)), guide = "none") +
  facet_wrap(~panel, ncol = 6) + coord_equal() + labs(title = sprintf("%s res %s: each cluster", b, res), x = NULL, y = NULL)
ggsave(file.path(pd, sprintf("06_umap_res%s_split.png", res)), p3, width = 15, height = 2.6 * ceiling(nlevels(cm$cluster) / 6) + 0.6, dpi = 150)
cat("written to", pd, "\n")
