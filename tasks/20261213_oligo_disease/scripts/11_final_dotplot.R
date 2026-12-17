# 11_final_dotplot.R (bg): dot plot of marker genes for the final (merged) ol_level2 labels, MIDAS x_bc RNA.
# Genes: the canonical panel, then for each label its top `n_top` markers. Markers of an OPC or Oligo label are computed
# against the other labels of the same class (what separates the subtypes); markers of COP and Doublet labels against all
# other lineage cells. presto Wilcoxon; kept if padj < 0.05, AUC >= 0.6, logFC > 0, pct_in >= 20 and pct_diff
# (pct_in - pct_out) >= 10 percentage points; ranked by pct_diff, then AUC; genes already shown are skipped.
# Third block: up to 3 depth-matched markers of each OPC / Oligo label against its closest label (see below).
# Dot colour: mean log-normalised expression scaled across labels; size: % cells > 0.
# Output: results/figures/ol_level2_final_dotplot.{png,pdf}, results/labels/ol_level2_final_markers.csv (top 30 per label),
#         results/labels/ol_level2_final_dotplot_data.csv
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
n_top <- 4
canonical <- c("PDGFRA", "VCAN", "BCAS1", "GPR17", "MOG", "PLP1", "OPALIN", "RBFOX1",
               "SNAP25", "GFAP", "DOCK8", "MALAT1", "MT-CO1")
lev1 <- c("OPC", "COP", "Oligo", "Doublet")

obj <- qs2::qs_read(file.path(td, "results", "oligo_wnn.qs2"), nthreads = cfg$threads)
lab <- read_csv(file.path(td, "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE)
lab <- lab[match(colnames(obj), lab$cell), ]
stopifnot(identical(lab$cell, colnames(obj)), all(lab$ol_level1 %in% lev1))
dat <- GetAssayData(obj, assay = "RNA", layer = "data")
rm(obj); invisible(gc())

wx <- \(k, g) presto::wilcoxauc(dat[, k], g) |> as_tibble() |> mutate(pct_diff = pct_in - pct_out)
mk <- bind_rows(
  lapply(c("OPC", "Oligo"), \(cls) { k <- which(lab$ol_level1 == cls); wx(k, lab$ol_level2[k]) }),
  wx(seq_len(ncol(dat)), lab$ol_level2) |> filter(group %in% lab$ol_level2[lab$ol_level1 %in% c("COP", "Doublet")])) |>
  filter(padj < 0.05, auc >= 0.6, logFC > 0, pct_in >= 20, pct_diff >= 10) |>
  group_by(group) |> arrange(desc(pct_diff), desc(auc), .by_group = TRUE) |> slice_head(n = 30) |> ungroup() |>
  rename(ol_level2 = group)
write_csv(mk, file.path(td, "results", "labels", "ol_level2_final_markers.csv"))

ord <- lab |> distinct(ol_level1, ol_level2) |> mutate(ol_level1 = factor(ol_level1, lev1)) |> arrange(ol_level1, ol_level2)
genes <- intersect(canonical, rownames(dat))
for (l in ord$ol_level2) {
  g <- mk |> filter(ol_level2 == l, !feature %in% genes) |> slice_head(n = n_top) |> pull(feature)
  genes <- c(genes, g)
}
# Third block: markers of each OPC / Oligo label against its closest label of the same class (fewest depth-matched
# markers in results/merge_eval/pairwise_de_depthmatched_final.csv; Oligo_lowfeature not used as the partner),
# strict rule of `merge_eval`, ranked by pct_diff.
me <- cfg$merge_eval
pr <- read_csv(file.path(td, "results", "merge_eval", "pairwise_de_depthmatched_final.csv"), show_col_types = FALSE)
pg <- read_csv(file.path(td, "results", "merge_eval", "pairwise_genes_depthmatched_final.csv.gz"), show_col_types = FALSE)
near <- bind_rows(transmute(pr, label = a, partner = b, n_sum), transmute(pr, label = b, partner = a, n_sum)) |>
  filter(partner != "Oligo_lowfeature") |> group_by(label) |> slice_min(n_sum, n = 1, with_ties = FALSE) |> ungroup()
genes_canon_top <- genes
for (l in intersect(ord$ol_level2, near$label)) {
  pt <- near$partner[near$label == l]
  g <- pg |> filter(up_in == l, (a == l & b == pt) | (a == pt & b == l), auc >= me$auc_min, logFC >= me$lfc_min,
                    pct_in >= me$pct_in_min, pct_diff >= me$pct_diff_min, !gene %in% genes) |>
    arrange(desc(pct_diff)) |> slice_head(n = 3) |> pull(gene)
  genes <- c(genes, g)
}
print(near, n = Inf)

d <- lapply(split(seq_len(ncol(dat)), lab$ol_level2), \(k) {
  m <- dat[genes, k, drop = FALSE]
  tibble(gene = genes, avg = Matrix::rowMeans(m), pct = Matrix::rowMeans(m > 0))
}) |> bind_rows(.id = "ol_level2") |>
  group_by(gene) |> mutate(scaled = as.numeric(scale(avg))) |> ungroup() |>
  left_join(distinct(ord), by = "ol_level2") |>
  mutate(ol_level2 = factor(ol_level2, rev(ord$ol_level2)), gene = factor(gene, unique(genes)),
         block = factor(case_when(gene %in% canonical ~ "canonical", gene %in% genes_canon_top ~ "top markers (within class)",
                                  TRUE ~ "vs closest label (depth-matched)"),
                        c("canonical", "top markers (within class)", "vs closest label (depth-matched)")))
write_csv(d, file.path(td, "results", "labels", "ol_level2_final_dotplot_data.csv"))

n_cells <- lab |> count(ol_level2)
ylab <- setNames(sprintf("%s (%s)", n_cells$ol_level2, format(n_cells$n, big.mark = ",")), n_cells$ol_level2)
p <- ggplot(d, aes(gene, ol_level2, colour = pmin(pmax(scaled, -2), 2.5), size = pct * 100)) + geom_point() +
  scale_colour_gradient2(low = "#2166ac", mid = "grey92", high = "#b2182b", midpoint = 0, name = "scaled\nmean expr.") +
  scale_size(range = c(0, 4.5), limits = c(0, 100), name = "% cells") +
  scale_y_discrete(labels = ylab) +
  facet_grid(ol_level1 ~ block, scales = "free", space = "free") +
  labs(x = NULL, y = NULL, title = "Final ol_level2 markers (MIDAS x_bc RNA, subsampled lineage cells)") +
  theme_bw(9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, face = "italic"),
        panel.grid.major = element_line(colour = "grey95"), strip.text.y = element_text(angle = 0))
w <- 3 + .17 * length(genes)
ggsave(file.path(td, "results", "figures", "ol_level2_final_dotplot.png"), p, width = w, height = 6.5, dpi = 200, bg = "white")
ggsave(file.path(td, "results", "figures", "ol_level2_final_dotplot.pdf"), p, width = w, height = 6.5)
cat("genes:", length(genes), "\n")
