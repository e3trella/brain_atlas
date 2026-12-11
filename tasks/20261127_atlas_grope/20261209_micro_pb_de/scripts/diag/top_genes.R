# Top DE genes (by p value) per contrast and direction, for contrasts with DE genes (printed only).
# Usage: Rscript .../diag/top_genes.R [rna|rna_measured] [n]
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
td <- dirname(task_dir())   # this script sits in scripts/diag/
args <- commandArgs(TRUE)
m <- if (length(args) >= 1) args[1] else "rna"
n <- if (length(args) >= 2) as.integer(args[2]) else 20
de <- readRDS(file.path(td, "results", "tables", sprintf("de_results_%s.rds", m)))
for (k in unique(de[sig == TRUE, paste(DATASET, DISEASE, sep = ": ")])) {
  x <- de[paste(DATASET, DISEASE, sep = ": ") == k & sig == TRUE][order(PValue)]
  cat(sprintf("\n== %s  %s  up %d  down %d\n", m, k, x[logFC > 0, .N], x[logFC < 0, .N]))
  cat("  up:  ", x[logFC > 0, head(sprintf("%s(%.1f)", gene, logFC), n)], "\n")
  cat("  down:", x[logFC < 0, head(sprintf("%s(%.1f)", gene, logFC), n)], "\n")
}
