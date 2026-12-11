# Overlap of DE genes across contrasts of any disease (printed only), per count type:
# number of genes DE in the same direction in >= 3 contrasts, the top ones, and Pearson r of log2FC between the contrasts
# that have >= 20 DE genes (genes tested in both).
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
td <- dirname(task_dir())   # this script sits in scripts/diag/
for (m in c("rna", "rna_measured")) {
  de <- readRDS(file.path(td, "results", "tables", sprintf("de_results_%s.rds", m)))
  de[, contrast := paste(DATASET, DISEASE, sep = ":")]
  s <- de[sig == TRUE][, dir := fifelse(logFC > 0, "up", "down")]
  g <- s[, .(n = .N, contrasts = paste(contrast, collapse = "; ")), by = .(gene, dir)][n >= 3][order(-n, dir, gene)]
  cat(sprintf("\n== %s: genes DE in the same direction in >= 3 contrasts: %d (up %d, down %d)\n", m, nrow(g),
              g[dir == "up", .N], g[dir == "down", .N]))
  print(g[, .N, by = .(n, dir)][order(-n, dir)])
  for (d in c("up", "down")) cat(sprintf("  %s, >= 4 contrasts: %s\n", d, paste(g[dir == d & n >= 4, gene], collapse = " ")))
  cat("  contrasts of the genes DE in >= 3:\n")
  print(g[, .N, by = contrasts][order(-N)][1:8], width = 200)
  big <- s[, .N, by = contrast][N >= 20, contrast]
  w <- dcast(de[contrast %in% big], gene ~ contrast, value.var = "logFC")
  cat("  Pearson r of log2FC between contrasts with >= 20 DE genes:\n")
  print(round(cor(as.matrix(w[, -1]), use = "pairwise.complete.obs"), 2), width = 250)
}
