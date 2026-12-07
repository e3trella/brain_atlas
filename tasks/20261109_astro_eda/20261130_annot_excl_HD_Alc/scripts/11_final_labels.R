# 11_final_labels.R: cell-level labels (Tel from this task, Mid clusters from ../20261109_annot_by_region) and UMAPs
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(scattermore) })
cfg <- read_config(); td <- task_dir(); res <- cfg$final_resolution; ccol <- paste0("wsnn_res.", res)
out <- file.path(td, "results", "final"); pd <- file.path(out, "plots"); dir.create(pd, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10) + theme(axis.text = element_blank(), axis.ticks = element_blank()))
pal <- c("#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280", "#848482", "#008856", "#E68FAC", "#0067A5",
         "#F99379", "#604E97", "#F6A600", "#B3446C", "#DCD300", "#882D17", "#8DB600", "#654522", "#E25822", "#2B3D26")

cm <- rbind(readRDS(file.path(td, "results", "Tel", "cell_meta.rds"))[, .(cell, astro_region = "Tel", cluster = as.character(get(ccol)), u1 = wnn.umap_1, u2 = wnn.umap_2)],
            as.data.table(readRDS(cfg$mid_cell_meta))[, .(cell, astro_region = "Mid", cluster = as.character(get(ccol)), u1 = wnn.umap_1, u2 = wnn.umap_2)])
excl <- as.data.table(readRDS(cfg$cell_meta))[DATASET %in% cfg$exclude_dataset, cell]
cm <- cm[!cell %in% excl]
cm[, cluster_merged := cluster]
for (b in names(cfg$branch_merge)) { m <- unlist(cfg$branch_merge[[b]]); cm[astro_region == b & cluster %in% names(m), cluster_merged := m[cluster]] }
fl <- rbindlist(lapply(names(cfg$final_labels), function(b) { x <- cfg$final_labels[[b]]
  data.table(astro_region = b, cluster_merged = names(x), level1 = sapply(x, `[`, 1), level2 = sapply(x, `[`, 2)) }))
cm <- merge(cm, fl, by = c("astro_region", "cluster_merged"), all.x = TRUE)
stopifnot(!anyNA(cm$level2), !anyDuplicated(cm$cell))

rg <- names(cfg$branches); k <- function(x) as.integer(sub("_.*", "", x))
cm[, `:=`(ri = match(astro_region, rg), l1 = match(level1, cfg$level1_order))]
lab <- cm[, .(cell, astro_region = factor(astro_region, levels = rg),
              region_cluster = factor(paste0(astro_region, "_", cluster_merged), levels = unique(paste0(astro_region, "_", cluster_merged)[order(ri, k(cluster_merged))])),
              region_cluster_unmerged = factor(paste0(astro_region, "_", cluster), levels = unique(paste0(astro_region, "_", cluster)[order(ri, k(cluster))])),
              level1 = factor(level1, levels = cfg$level1_order),
              level2 = factor(level2, levels = unique(level2[order(ri, l1, k(cluster_merged))])))]
# cell IDs of MDD_RNA_NC contain literal double quotes: the RDS is the reference copy, the CSV is for viewing only
saveRDS(lab, file.path(out, "cell_labels.rds")); fwrite(lab, file.path(out, "cell_labels.csv.gz"))
cnt <- lab[, .N, by = .(astro_region, level1, level2, region_cluster)][order(astro_region, level1, level2)]
fwrite(cnt, file.path(out, "label_counts.csv")); print(cnt); cat("cells:", nrow(lab), "\n")

# UMAPs: each branch on its own wnn.umap; labels in the densest 2-D bin of each label
set.seed(cfg$seed); cm <- cm[sample(.N)]
for (b in rg) {
  d <- cm[astro_region == b]; d[, `:=`(bx = cut(u1, 60, labels = FALSE), by2 = cut(u2, 60, labels = FALSE))]
  for (lv in c("level1", "level2")) {
    d[, g := factor(get(lv), levels = levels(lab[[lv]])[levels(lab[[lv]]) %in% get(lv)])]
    l <- d[, .(N = .N, u1 = median(u1), u2 = median(u2)), by = .(g, bx, by2)][order(-N)][, .SD[1], by = g]
    p <- ggplot(d, aes(u1, u2, colour = g)) + geom_scattermore(pointsize = 1.6, pixels = c(1400, 1400)) +
      geom_label(data = l, aes(label = g), colour = "black", size = 2.8, linewidth = 0, alpha = 0.8, label.padding = unit(0.12, "lines")) +
      scale_colour_manual(values = setNames(pal[seq_len(nlevels(d$g))], levels(d$g)), name = NULL) +
      guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1)) + coord_equal() +
      labs(title = sprintf("%s %s (%s cells)", b, lv, format(nrow(d), big.mark = ",")), x = "wnn.umap_1", y = "wnn.umap_2")
    ggsave(file.path(pd, sprintf("umap_%s_%s.png", b, lv)), p, width = 11, height = 8.5, dpi = 150)
  }
}
