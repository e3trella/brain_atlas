# 04_plots.R: volcano plots, DE gene counts, logFC heatmap of genes DE in several comparisons, p-value histograms,
# subtype composition of the tested groups. Reads the tables written by 03_edger.R (in results/, or in
# results/<subfolder>/ given as argument).
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
cfg <- read_config(); td <- task_dir()
sub <- commandArgs(trailingOnly = TRUE)
res <- if (length(sub)) file.path(td, "results", sub[1]) else file.path(td, "results")
tab <- file.path(res, "tables"); pdir <- file.path(res, "plots")
dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
fdr <- cfg$fdr; lfc <- cfg$logfc
cols <- c(up = "#c0392b", down = "#2471a3", ns = "grey75")

sm <- fread(file.path(tab, "de_summary.csv"))
sm[, comp := sprintf("%s\n%s (%d) vs %s (%d)", DATASET, disease, n_disease, cfg$control, n_healthy)]
sm[, comp_short := sprintf("%s: %s", DATASET, disease)]
de <- fread(file.path(tab, "de_all.csv.gz"))
de <- merge(de, sm[, .(DATASET, disease, comp, comp_short)], by = c("DATASET", "disease"))
de[, comp := factor(comp, levels = sm$comp)][, comp_short := factor(comp_short, levels = sm$comp_short)]
de[, dir := fifelse(FDR < fdr & logFC >= lfc, "up", fifelse(FDR < fdr & logFC <= -lfc, "down", "ns"))]
nc <- min(4, nrow(sm)); nr <- ceiling(nrow(sm) / nc)

# 01 volcano per comparison
lab <- de[dir != "ns"][order(PValue), head(.SD, cfg$n_label), by = comp]
p <- ggplot(de, aes(logFC, -log10(PValue))) +
  geom_point(aes(colour = dir), size = 0.4) +
  geom_text_repel(data = lab, aes(label = gene), size = 2.3, max.overlaps = Inf, segment.size = 0.2, min.segment.length = 0) +
  scale_colour_manual(values = cols) +
  facet_wrap(~ comp, ncol = nc, scales = "free") +
  labs(x = "log2 fold change (disease / Healthy)", y = expression(-log[10]~p),
       colour = sprintf("FDR < %s\n|log2FC| >= %s", fdr, lfc)) +
  theme_bw(base_size = 9)
ggsave(file.path(pdir, "01_volcano.png"), p, width = 4 * nc + 1, height = 3.6 * nr, dpi = 150)

# 02 number of DE genes per comparison
cnt <- melt(sm[, .(comp_short, up = n_up, down = n_down)], id.vars = "comp_short", variable.name = "dir", value.name = "genes")
cnt[, comp_short := factor(comp_short, levels = rev(sm$comp_short))]
p <- ggplot(cnt, aes(genes, comp_short, fill = dir)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = genes), position = position_dodge(width = 0.8), hjust = -0.2, size = 2.8) +
  scale_fill_manual(values = cols[c("up", "down")]) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = sprintf("DE genes (FDR < %s, |log2FC| >= %s)", fdr, lfc), y = NULL, fill = NULL) +
  theme_bw(base_size = 10)
ggsave(file.path(pdir, "02_de_counts.png"), p, width = 7, height = 1 + 0.45 * nrow(sm), dpi = 150)

# 03 logFC of genes DE in >= heatmap_min_comparisons comparisons (grey = not tested in that dataset)
sig <- de[dir != "ns", .(n = .N, minp = min(PValue)), by = gene][n >= cfg$heatmap_min_comparisons][order(-n, minp)]
g <- head(sig$gene, cfg$heatmap_max_genes)
cat("genes DE in >=", cfg$heatmap_min_comparisons, "comparisons:", nrow(sig), "; shown:", length(g), "\n")
if (length(g) >= 2) {
  h <- merge(CJ(gene = g, comp_short = levels(de$comp_short)), de[gene %in% g, .(gene, comp_short, logFC, dir)],
             by = c("gene", "comp_short"), all.x = TRUE)
  m <- as.matrix(dcast(h, gene ~ comp_short, value.var = "logFC"), rownames = "gene")
  m[is.na(m)] <- 0
  h[, gene := factor(gene, levels = rownames(m)[hclust(dist(m))$order])]
  h[, comp_short := factor(comp_short, levels = sm$comp_short)]
  p <- ggplot(h, aes(comp_short, gene, fill = logFC)) +
    geom_tile(colour = "white") +
    geom_text(data = h[dir %in% c("up", "down")], label = "*", size = 3, vjust = 0.75) +
    scale_fill_gradient2(low = cols[["down"]], high = cols[["up"]], mid = "white", limits = c(-2, 2),
                         oob = scales::squish, na.value = "grey85") +
    labs(x = NULL, y = NULL, fill = "log2FC", caption = sprintf("* FDR < %s, |log2FC| >= %s; colour limited to [-2, 2]", fdr, lfc)) +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(pdir, "03_logfc_heatmap.png"), p, width = 2 + 0.5 * nrow(sm), height = 1.5 + 0.15 * length(g), dpi = 150)
}

# 04 p-value histograms (flat with a peak at 0 is expected; a peak towards 1 or a hump points to a model problem)
p <- ggplot(de, aes(PValue)) + geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey50") +
  facet_wrap(~ comp, ncol = nc, scales = "free_y") + labs(x = "p", y = "genes") + theme_bw(base_size = 9)
ggsave(file.path(pdir, "04_pvalue_hist.png"), p, width = 3.2 * nc, height = 2.6 * nr, dpi = 150)

# 05 subtype composition (pooled % of cells of the kept samples) of the groups in tested datasets
cp <- fread(file.path(tab, "subtype_composition.csv"))[DATASET %in% sm$DATASET & status %in% c("tested", "reference")]
cp[, label := sprintf("%s (%d)", group, samples)]
nd <- uniqueN(cp$DATASET)
p <- ggplot(cp, aes(label, pct_pooled, fill = subtype)) +
  geom_col(width = 0.8) +
  facet_wrap(~ DATASET, scales = "free_x", ncol = min(4, nd)) +
  labs(x = NULL, y = "% of microglia (kept samples, pooled)", fill = cfg$subtype_col) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(pdir, "05_subtype_composition.png"), p, width = 3 * min(4, nd) + 2.5, height = 3.2 * ceiling(nd / 4), dpi = 150)
