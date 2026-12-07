# 12_dotplot.R: DotPlot of the final labels per branch with the genes in config dotplot_genes, from the label-level means of
# 10_label_markers.R (same definitions as Seurat DotPlot: colour = mean of expm1(data), log1p, z-scored across the labels of the
# branch and clipped at +-2.5; size = percent of cells with the gene detected). Also a support table for every plotted gene.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "final"); pd <- file.path(out, "plots"); dir.create(pd, recursive = TRUE, showWarnings = FALSE)
mk <- fread(file.path(out, "label_markers.csv"))
lit <- rbindlist(lapply(names(cfg$lit_sets), function(s) data.table(gene = cfg$lit_sets[[s]], source = s)))[, .(literature = paste(source, collapse = "; ")), by = gene]

sup <- rbindlist(lapply(names(cfg$dotplot_genes), function(b) {
  la <- readRDS(file.path(out, sprintf("label_avg_pct_%s.rds", b)))
  fl <- cfg$final_labels[[b]]; l1 <- unique(data.table(level1 = sapply(fl, `[`, 1), level2 = sapply(fl, `[`, 2)))
  l1 <- l1[order(match(level1, cfg$level1_order), level2)]
  blk <- rbindlist(lapply(names(cfg$dotplot_genes[[b]]), function(k) data.table(block = k, gene = cfg$dotplot_genes[[b]][[k]])))
  miss <- setdiff(blk$gene, rownames(la$pct)); if (length(miss)) stop(b, ": genes not in the data: ", paste(miss, collapse = ", "))
  blk[, col := make.unique(gene)]   # a gene may appear in two blocks
  z <- t(scale(t(la$avg_log1p[blk$gene, l1$level2, drop = FALSE])))
  d <- rbindlist(lapply(seq_len(nrow(blk)), function(i) data.table(block = blk$block[i], gene = blk$gene[i], col = blk$col[i], level2 = l1$level2,
                  z = z[i, ], pct = la$pct[blk$gene[i], l1$level2])))
  d[, `:=`(block = factor(block, levels = names(cfg$dotplot_genes[[b]])), col = factor(col, levels = blk$col),
           level2 = factor(sprintf("%s (n=%s)", level2, format(la$n_cells[as.character(level2)], big.mark = ",", trim = TRUE)),
                           levels = rev(sprintf("%s (n=%s)", l1$level2, format(la$n_cells[l1$level2], big.mark = ",", trim = TRUE)))))]
  p <- ggplot(d, aes(col, level2, size = 100 * pct, colour = pmax(pmin(z, 2.5), -2.5))) + geom_point() +
    scale_colour_gradient2(low = "#2166ac", mid = "grey90", high = "#b2182b", name = "scaled\nexpression") +
    scale_size_area(max_size = 4.5, name = "% expressing", breaks = c(25, 50, 75, 100)) +
    scale_x_discrete(labels = function(x) sub("\\.[0-9]+$", "", x)) +
    facet_grid(~block, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL, title = sprintf("%s astrocyte labels (%s cells)", b, format(sum(la$n_cells), big.mark = ",")),
         subtitle = "colour: mean expression z-scored across the labels of the branch; size: % of cells expressing") +
    theme_classic(base_size = 10) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "italic"),
      strip.text = element_text(size = 7, angle = 90, hjust = 0), strip.background = element_blank(),
      panel.grid.major = element_line(colour = "grey94"), panel.spacing.x = unit(1.5, "mm"))
  ggsave(file.path(pd, sprintf("dotplot_%s.png", b)), p, width = 0.24 * nrow(blk) + 5, height = 0.3 * nrow(l1) + 2.8, dpi = 200)
  ggsave(file.path(pd, sprintf("dotplot_%s.pdf", b)), p, width = 0.24 * nrow(blk) + 5, height = 0.3 * nrow(l1) + 2.8)

  # support: for each plotted gene, the label with the highest percent, the runner-up, and the within-dataset consistency
  unique(blk[, .(block, gene)])[, {
    pp <- sort(la$pct[gene, l1$level2], decreasing = TRUE); top <- names(pp)[1]
    m <- mk[astro_region == b & level2 == top & gene == .BY$gene]
    .(astro_region = b, top_label = top, pct_top = round(100 * pp[1]), second_label = names(pp)[2], pct_second = round(100 * pp[2]),
      log2FC_top_vs_rest = if (nrow(m)) round(m$log2FC, 2) else NA_real_,
      frac_datasets_higher = if (nrow(m)) round(m$frac_datasets_higher, 2) else NA_real_, n_datasets = if (nrow(m)) m$n_datasets else NA_integer_)
  }, by = .(block, gene)]
}))
sup <- merge(sup, lit, by = "gene", all.x = TRUE)[order(astro_region, block)]
fwrite(sup, file.path(out, "dotplot_gene_support.csv"))
options(width = 250); print(sup[, .(astro_region, block, gene, top_label, pct_top, second_label, pct_second, log2FC_top_vs_rest, frac_datasets_higher, n_datasets)])
