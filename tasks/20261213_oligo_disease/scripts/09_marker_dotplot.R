# 09_marker_dotplot.R (bg): dot plot of marker genes for every ol_level2 label (incl. Doublet and LowInfo), MIDAS x_bc RNA.
# Genes: a canonical panel (lineage classes, contaminating cell types, low-information signals), then for each label its
# top `n_top` markers (presto Wilcoxon, label vs all other subsampled lineage cells; logFC > 0, padj < 0.05, ranked by
# AUC; genes already shown are skipped). Dot colour: mean log-normalised expression scaled across labels; size: % cells > 0.
# Output: results/figures/ol_level2_marker_dotplot.{png,pdf}, results/labels/ol_level2_markers.csv (top 30 per label),
# results/labels/ol_level2_dotplot_data.csv.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
n_top <- 3
canonical <- c("PDGFRA", "VCAN", "BCAS1", "GPR17", "MOG", "PLP1", "OPALIN", "RBFOX1",
               "SNAP25", "GFAP", "DOCK8", "MALAT1", "MT-CO1")
lev1 <- c("OPC", "COP", "Oligo", "Doublet", "LowInfo")

obj <- qs2::qs_read(file.path(td, "results", "oligo_wnn.qs2"), nthreads = cfg$threads)
lab <- read_csv(file.path(td, "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE)
lab <- lab[match(colnames(obj), lab$cell), ]
stopifnot(identical(lab$cell, colnames(obj)))
dat <- GetAssayData(obj, assay = "RNA", layer = "data")
rm(obj); invisible(gc())

mk <- presto::wilcoxauc(dat, lab$ol_level2) |> as_tibble() |> filter(logFC > 0, padj < 0.05) |>
  group_by(group) |> arrange(desc(auc), .by_group = TRUE) |> slice_head(n = 30) |> ungroup() |> rename(ol_level2 = group)
write_csv(mk, file.path(td, "results", "labels", "ol_level2_markers.csv"))

ord <- lab |> distinct(ol_level1, ol_level2) |> mutate(ol_level1 = factor(ol_level1, lev1)) |> arrange(ol_level1, ol_level2)
genes <- intersect(canonical, rownames(dat))
for (l in ord$ol_level2) {
  g <- mk |> filter(ol_level2 == l, !feature %in% genes) |> slice_head(n = n_top) |> pull(feature)
  genes <- c(genes, g)
}

d <- lapply(split(seq_len(ncol(dat)), lab$ol_level2), \(k) {
  m <- dat[genes, k, drop = FALSE]
  tibble(gene = genes, avg = Matrix::rowMeans(m), pct = Matrix::rowMeans(m > 0))
}) |> bind_rows(.id = "ol_level2") |>
  group_by(gene) |> mutate(scaled = as.numeric(scale(avg))) |> ungroup() |>
  left_join(distinct(ord), by = "ol_level2") |>
  mutate(ol_level2 = factor(ol_level2, rev(ord$ol_level2)), gene = factor(gene, unique(genes)),
         block = ifelse(gene %in% canonical, "canonical", "top markers"))
write_csv(d, file.path(td, "results", "labels", "ol_level2_dotplot_data.csv"))

n_cells <- lab |> count(ol_level2)
ylab <- setNames(sprintf("%s (%s)", n_cells$ol_level2, format(n_cells$n, big.mark = ",")), n_cells$ol_level2)
p <- ggplot(d, aes(gene, ol_level2, colour = pmin(pmax(scaled, -2), 2.5), size = pct * 100)) + geom_point() +
  scale_colour_gradient2(low = "#2166ac", mid = "grey92", high = "#b2182b", midpoint = 0, name = "scaled\nmean expr.") +
  scale_size(range = c(0, 4.5), limits = c(0, 100), name = "% cells") +
  scale_y_discrete(labels = ylab) +
  facet_grid(ol_level1 ~ block, scales = "free", space = "free") +
  labs(x = NULL, y = NULL, title = "ol_level2 markers (MIDAS x_bc RNA, subsampled lineage cells)") +
  theme_bw(9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, face = "italic"),
        panel.grid.major = element_line(colour = "grey95"), strip.text.y = element_text(angle = 0))
w <- 3 + .17 * length(genes)
ggsave(file.path(td, "results", "figures", "ol_level2_marker_dotplot.png"), p, width = w, height = 8.5, dpi = 200, bg = "white")
ggsave(file.path(td, "results", "figures", "ol_level2_marker_dotplot.pdf"), p, width = w, height = 8.5)
cat("genes:", length(genes), "\n")
