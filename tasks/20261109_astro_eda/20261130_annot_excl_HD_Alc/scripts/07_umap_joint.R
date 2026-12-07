# 07_umap_joint.R <resolution>: Tel and Mid together on the global wnn.umap of the candidate object, cells of the excluded
# datasets removed. Tel clusters from this task, Mid clusters from ../20261109_annot_by_region (same Mid cells).
# The global embedding was computed before the exclusion; the excluded cells are only left out of the plot.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scattermore) })
cfg <- read_config(); td <- task_dir()
res <- commandArgs(trailingOnly = TRUE)[1]; ccol <- paste0("wsnn_res.", res)
pd <- file.path(td, "results", "joint", "plots"); dir.create(pd, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10) + theme(axis.text = element_blank(), axis.ticks = element_blank(),
                                                strip.background = element_blank()))
pal <- c("#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280", "#848482", "#008856", "#E68FAC", "#0067A5",
         "#F99379", "#604E97", "#F6A600", "#B3446C", "#DCD300", "#882D17", "#8DB600", "#654522", "#E25822", "#2B3D26")

# Corrected metadata, exclusion, global embedding, branch clusters
cm <- as.data.table(readRDS(cfg$cell_meta))[!DATASET %in% cfg$exclude_dataset,
        .(cell, batch, DATASET, DISEASE, REGION_L1, DATA_MODALITY)]
gm <- readRDS(cfg$global_cell_meta)
cm[, c("u1", "u2") := as.data.table(gm)[match(cm$cell, cell), .(wnn.umap_1, wnn.umap_2)]]
br <- rbind(readRDS(file.path(td, "results", "Tel", "cell_meta.rds"))[, .(cell, astro_region = "Tel", cl = as.character(get(ccol)))],
            as.data.table(readRDS(cfg$mid_cell_meta))[, .(cell, astro_region = "Mid", cl = as.character(get(ccol)))])
cm <- merge(cm, br, by = "cell", all.x = TRUE)
stopifnot(!anyNA(cm$u1), !anyNA(cm$cl), cm[, all(astro_region == fifelse(REGION_L1 == "Mesencephalon", "Mid", "Tel"))])
lab <- readRDS(cfg$prev_labels); cm[, prev_level1 := factor(as.character(lab$level1)[match(cell, lab$cell)], levels = cfg$level1_order)]
cm[, astro_region := factor(astro_region, levels = names(cfg$branches))]
cat("cells:", nrow(cm), "\n"); print(cm[, .(cells = .N, samples = uniqueN(batch), clusters = uniqueN(cl)), by = astro_region])
set.seed(cfg$seed); cm <- cm[sample(.N)]
cm[, `:=`(bx = cut(u1, 60, labels = FALSE), b2 = cut(u2, 60, labels = FALSE))]
mode_pos <- function(d, g) d[, .(n = .N, u1 = median(u1), u2 = median(u2)), by = c(g, "bx", "b2")][order(-n)][, .SD[1], by = g]
bg <- cm[, .(u1, u2)]

# One categorical column on all cells; with `only`, the other region is grey background
umap_col <- function(g, only = NULL, title = g, label = TRUE) {
  d <- if (is.null(only)) cm else cm[astro_region == only]
  if (g == "cl") d <- copy(d)[, cl := factor(cl, levels = as.character(sort(as.integer(unique(cl)))))]
  lv <- levels(factor(d[[g]])); if (length(lv) > length(pal)) stop(g, ": more groups than colours")
  p <- ggplot(d, aes(u1, u2)) + geom_scattermore(data = bg, colour = "grey88", pointsize = 1, pixels = c(1100, 1100)) +
    geom_scattermore(aes(colour = get(g)), pointsize = 1.4, pixels = c(1100, 1100)) +
    scale_colour_manual(values = setNames(pal[seq_along(lv)], lv), name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1)) + coord_equal() +
    labs(title = title, x = NULL, y = NULL)
  if (label) { l <- mode_pos(d, g); setnames(l, g, "grp")
    p <- p + geom_label(data = l, aes(u1, u2, label = grp), size = 2.8, linewidth = 0, alpha = 0.8, label.padding = unit(0.12, "lines")) }
  p
}
n <- cm[, .N, by = astro_region]; nn <- function(r) format(n[astro_region == r, N], big.mark = ",")
p <- umap_col("astro_region", title = sprintf("Region branch (Tel %s, Mid %s cells)", nn("Tel"), nn("Mid"))) +
  umap_col("prev_level1", title = "Previous level1", label = FALSE) +
  umap_col("cl", "Tel", sprintf("Tel clusters, res %s (this task)", res)) +
  umap_col("cl", "Mid", sprintf("Mid clusters, res %s (../20261109_annot_by_region)", res)) +
  plot_layout(ncol = 2) + plot_annotation(
    title = sprintf("Astrocytes without %s: %s cells on the global wnn.umap", paste(cfg$exclude_dataset, collapse = ", "),
                    format(nrow(cm), big.mark = ",")),
    subtitle = "The global embedding was computed with all 211,802 cells; the excluded datasets are left out of the plot")
ggsave(file.path(pd, sprintf("07_umap_joint_res%s.png", res)), p, width = 16, height = 15, dpi = 150)

# One panel per branch cluster
cm[, panel := paste0(astro_region, "_", cl)]
k <- cm[, .N, by = .(panel, astro_region, cl)][order(astro_region, as.integer(cl))]
cm[, panel := factor(panel, levels = k$panel, labels = sprintf("%s (n=%s)", k$panel, format(k$N, big.mark = ",", trim = TRUE)))]
p <- ggplot(cm, aes(u1, u2)) + geom_scattermore(data = bg, colour = "grey88", pointsize = 1, pixels = c(450, 450)) +
  geom_scattermore(aes(colour = astro_region), pointsize = 1.4, pixels = c(450, 450)) +
  scale_colour_manual(values = c(Tel = "#0067A5", Mid = "#BE0032"), guide = "none") +
  facet_wrap(~panel, ncol = 8) + coord_equal() + labs(title = sprintf("Each branch cluster on the global wnn.umap (res %s)", res), x = NULL, y = NULL)
ggsave(file.path(pd, sprintf("07_umap_joint_res%s_split.png", res)), p, width = 18, height = 2.4 * ceiling(nrow(k) / 8) + 0.6, dpi = 150)
cat("written to", pd, "\n")
