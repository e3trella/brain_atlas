# Plots from the tables of 01 and 02.
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
})
source("src/io.R")
cfg <- read_config()
out <- file.path(task_dir(), "results")
pdir <- file.path(out, "plots")
dir.create(pdir, showWarnings = FALSE)

markers <- readRDS(file.path(out, "markers.rds"))
enr <- readRDS(file.path(out, "enrichment.rds"))
comp_levels <- names(markers)
short <- \(x) str_remove(x, "^(HALLMARK|GOBP|REACTOME|KEGG)_") |> str_replace_all("_", " ") |> str_trunc(70)

# 01 volcano: p-values of 0 (underflow) are shown at the smallest non-zero p-value
vol <- bind_rows(markers) |>
  mutate(comparison = factor(comparison, comp_levels),
         p = pmax(p_val_adj, min(p_val_adj[p_val_adj > 0])), y = -log10(p),
         class = case_when(marker ~ "up", p_val_adj < cfg$padj & avg_log2FC <= -cfg$logfc ~ "down", TRUE ~ "ns"))
lab <- vol |> filter(class != "ns") |> group_by(comparison, class) |>
  slice_max(abs(avg_log2FC), n = cfg$n_label, with_ties = FALSE)
p <- ggplot(vol, aes(avg_log2FC, y, colour = class)) +
  geom_point(size = 0.5) +
  geom_text_repel(data = lab, aes(label = gene), size = 2.6, max.overlaps = 40, colour = "black", min.segment.length = 0) +
  scale_colour_manual(values = c(up = "firebrick", down = "steelblue", ns = "grey75")) +
  facet_wrap(~comparison, scales = "free") +
  labs(x = "avg_log2FC (target / other microglia)", y = "-log10 adjusted p", colour = NULL) +
  theme_bw()
ggsave(file.path(pdir, "01_volcano.png"), p, width = 16, height = 6, dpi = 150)

# 02 top 20 markers of each comparison across subtypes
dot <- read_csv(file.path(out, "tables", "top_markers_by_subtype.csv"), show_col_types = FALSE)
gene_order <- map(markers, \(m) m |> filter(marker) |> slice_head(n = 20) |> pull(gene)) |> unlist() |> unique()
p <- dot |>
  group_by(gene) |> mutate(scaled = as.numeric(scale(mean_expr))) |> ungroup() |>
  mutate(gene = factor(gene, rev(gene_order)),
         subtype = factor(subtype, str_sort(unique(subtype), numeric = TRUE))) |>
  ggplot(aes(subtype, gene, size = pct, colour = scaled)) +
  geom_point() +
  scale_colour_gradient2(low = "steelblue", mid = "grey90", high = "firebrick") +
  scale_size_area(max_size = 5) +
  labs(x = NULL, y = NULL, colour = "scaled\nmean", size = "% cells") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 7))
ggsave(file.path(pdir, "02_top_markers_dotplot.png"), p, width = 8, height = 0.16 * length(gene_order) + 2, dpi = 150)

# 03 per-dataset logFC of the top markers
cons <- read_csv(file.path(out, "tables", "marker_consistency_by_dataset.csv"), show_col_types = FALSE)
p <- cons |>
  mutate(dataset = paste0(dataset, " (", n_target, ")"),
         gene = fct_reorder(gene, avg_log2FC, .fun = median)) |>
  ggplot(aes(dataset, gene, fill = pmax(pmin(avg_log2FC, 3), -3))) +
  geom_tile() +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", limits = c(-3, 3)) +
  facet_wrap(~target, scales = "free") +
  labs(x = "dataset (target cells)", y = NULL, fill = "log2FC\n(capped ±3)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 6))
ggsave(file.path(pdir, "03_marker_consistency_by_dataset.png"), p, width = 14, height = 9, dpi = 150)

gsea_dot <- function(d, title) {
  d |> mutate(comparison = factor(comparison, comp_levels), padj = pmax(gsea_padj, 1e-30)) |>
    ggplot(aes(comparison, term, colour = NES, size = -log10(padj))) +
    geom_point() +
    geom_point(data = \(x) filter(x, gsea_padj < cfg$enrich_padj), shape = 1, colour = "black") +
    scale_colour_gradient2(low = "steelblue", mid = "grey90", high = "firebrick") +
    scale_size_area(max_size = 6) +
    labs(x = NULL, y = NULL, title = title, size = "-log10 padj") +
    theme_bw() + theme(axis.text.x = element_text(angle = 20, hjust = 1), axis.text.y = element_text(size = 7))
}

# 04 all Hallmark sets; black ring = padj < 0.05; inflammation-related sets marked with *
h <- enr |> filter(collection == "Hallmark") |>
  mutate(term = paste0(short(term), if_else(inflam, " *", "")))
h_order <- h |> group_by(term) |> summarise(m = mean(NES, na.rm = TRUE)) |> arrange(m) |> pull(term)
p <- gsea_dot(h |> mutate(term = factor(term, h_order)), "Hallmark GSEA (* inflammation-related)")
ggsave(file.path(pdir, "04_hallmark_gsea.png"), p, width = 8, height = 11, dpi = 150)

# 05 inflammation-related GO BP / Reactome / KEGG sets with padj < 0.05 and NES > 0 in any comparison (top 40)
inf <- enr |> filter(inflam, collection != "Hallmark")
top_inf <- inf |> filter(gsea_padj < cfg$enrich_padj, NES > 0) |> group_by(collection, term) |>
  summarise(best = min(gsea_padj), .groups = "drop") |> slice_min(best, n = 40, with_ties = FALSE)
d <- inf |> semi_join(top_inf, by = c("collection", "term")) |>
  mutate(term = paste0("[", collection, "] ", short(term)))
d_order <- d |> group_by(term) |> summarise(m = mean(NES, na.rm = TRUE)) |> arrange(m) |> pull(term)
p <- gsea_dot(d |> mutate(term = factor(term, d_order)), "Inflammation-related gene sets, GSEA (top 40)")
ggsave(file.path(pdir, "05_inflammation_gsea.png"), p, width = 10, height = 11, dpi = 150)

# 06 ORA of the up markers: top 10 per collection, one file per comparison
for (nm in comp_levels) {
  d <- enr |> filter(comparison == nm, !is.na(ora_p)) |> group_by(collection) |>
    slice_min(ora_p, n = 10, with_ties = FALSE) |> ungroup() |>
    mutate(ratio = overlap / set_size, term = fct_reorder(short(term), -log10(ora_padj)))
  p <- ggplot(d, aes(-log10(ora_padj), term, size = overlap, colour = ratio)) +
    geom_point() +
    geom_vline(xintercept = -log10(cfg$enrich_padj), linetype = 2) +
    scale_colour_viridis_c() +
    facet_wrap(~collection, scales = "free_y", ncol = 1) +
    labs(x = "-log10 adjusted p (ORA)", y = NULL, colour = "overlap /\nset size", title = paste(nm, "up markers")) +
    theme_bw() + theme(axis.text.y = element_text(size = 7))
  ggsave(file.path(pdir, paste0("06_ora_", nm, ".png")), p, width = 9, height = 12, dpi = 150)
}

# 07 avg_log2FC of a fixed panel of inflammation genes
g <- bind_rows(markers) |> filter(gene %in% cfg$inflam_genes) |>
  mutate(comparison = factor(comparison, comp_levels), gene = factor(gene, rev(cfg$inflam_genes)),
         star = if_else(p_val_adj < cfg$padj & abs(avg_log2FC) >= cfg$logfc, "*", ""))
p <- ggplot(g, aes(comparison, gene, fill = pmax(pmin(avg_log2FC, 4), -4))) +
  geom_tile() +
  geom_text(aes(label = paste0(round(avg_log2FC, 1), star)), size = 2.5) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", limits = c(-4, 4)) +
  labs(x = NULL, y = NULL, fill = "avg_log2FC\n(capped ±4)", caption = "* padj < 0.05 and |log2FC| >= 0.5; missing = not tested (min.pct)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(pdir, "07_inflammation_genes_logfc.png"), p, width = 6.5, height = 10, dpi = 150)
cat("plots written to", pdir, "\n")
