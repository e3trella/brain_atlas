# 05_tradeseq_plots.R: plots from the outputs of 04, one set per embedding, and agreement of the association
# results between embeddings.
source("src/io.R")
suppressPackageStartupMessages({
  library(tradeSeq); library(data.table); library(ggplot2); library(patchwork); library(pheatmap); library(slingshot)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); pd <- file.path(out, "plots"); dir.create(pd, showWarnings = FALSE)
sds <- readRDS(file.path(out, "slingshot.rds"))
n_pts <- 100
read_res <- function(nm, n) fread(file.path(out, "tables", sprintf("tradeseq_%s_%s.csv", nm, n)))
lin_lab <- function(nm) sapply(slingLineages(sds[[nm]]), function(x) paste(sub("_.*", "", x), collapse = " > "))

for (nm in cfg$tradeseq_embeddings) {
  sce <- readRDS(file.path(out, paste0("tradeseq_sce_", nm, ".rds")))
  res <- lapply(setNames(nm = c("association", "diff_end", "pattern")), function(n) read_res(nm, n))
  lin <- lin_lab(nm)

  # 06: smoothed expression along both lineages of the top associationTest genes of each lineage
  a <- res$association
  top <- unique(unlist(lapply(seq_along(lin), function(l) {
    x <- a[get(paste0("padj_", l)) < cfg$padj][order(-get(paste0("waldStat_", l)))]
    head(x$gene, cfg$n_heatmap_genes)
  })))
  m <- log1p(predictSmooth(sce, gene = top, nPoints = n_pts, tidy = FALSE))
  ann <- data.frame(lineage = rep(paste0(names(lin), ": ", lin), each = n_pts), row.names = colnames(m))
  pheatmap(m, scale = "row", cluster_cols = FALSE, gaps_col = n_pts * seq_len(length(lin) - 1), show_colnames = FALSE,
           annotation_col = ann, fontsize_row = 5, treeheight_row = 20, border_color = NA,
           breaks = seq(-3, 3, length.out = 101),   # z-scores beyond +/-3 get the end colours
           color = colorRampPalette(rev(RColorBrewer::brewer.pal(7, "RdBu")))(100),
           main = sprintf("%s: top %d associationTest genes per lineage (padj < %s)\nlog1p smoothed expression, row z-score",
                          nm, cfg$n_heatmap_genes, cfg$padj),
           filename = file.path(pd, sprintf("06_%s_tradeseq_association_heatmap.png", nm)),
           width = 9, height = 2 + 0.08 * length(top))

  # 07 / 08: fitted smoothers of the top diffEndTest and patternTest genes
  cnt <- counts(sce)
  for (n in c("diff_end", "pattern")) {
    g <- head(res[[n]][padj < cfg$padj, gene], cfg$n_smoother_genes)
    if (length(g) == 0) next
    ps <- lapply(g, function(x) plotSmoothers(sce, cnt, gene = x, alpha = 0.3, border = TRUE) + ggtitle(x))
    p <- wrap_plots(ps, ncol = 4, guides = "collect") +
      plot_annotation(title = sprintf("%s: top %s genes (by Wald statistic)", nm, n),
                      subtitle = paste(paste0(names(lin), ": ", lin), collapse = "    "))
    ggsave(file.path(pd, sprintf("%s_%s_tradeseq_%s_smoothers.png", if (n == "diff_end") "07" else "08", nm, n)), p,
           width = 16, height = 3.2 * ceiling(length(g) / 4) + 1, dpi = 150)
  }
}

# Agreement of associationTest between embeddings, per pair of lineages: Spearman correlation of the Wald
# statistic and overlap of the top n_heatmap_genes
if (length(cfg$tradeseq_embeddings) == 2) {
  x <- cfg$tradeseq_embeddings[1]; y <- cfg$tradeseq_embeddings[2]
  ax <- read_res(x, "association"); ay <- read_res(y, "association")[match(ax$gene, gene)]
  lx <- lin_lab(x); ly <- lin_lab(y)
  agr <- CJ(i = seq_along(lx), j = seq_along(ly))[, {
    sx <- ax[[paste0("waldStat_", i)]]; sy <- ay[[paste0("waldStat_", j)]]
    tx <- head(ax$gene[order(-sx)], cfg$n_heatmap_genes); ty <- head(ay$gene[order(-sy)], cfg$n_heatmap_genes)
    .(lineage_x = paste0(x, " L", i, ": ", lx[i]), lineage_y = paste0(y, " L", j, ": ", ly[j]),
      spearman = cor(sx, sy, method = "spearman", use = "complete.obs"), top_overlap = length(intersect(tx, ty)))
  }, by = .(i, j)]
  fwrite(agr[, -(1:2)], file.path(out, "tables", "tradeseq_association_agreement.csv"))
  print(agr[, -(1:2)])
}
cat("done\n")
