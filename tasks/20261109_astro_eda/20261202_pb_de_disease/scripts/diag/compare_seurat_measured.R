# Seurat counts layer (pb_counts.rds, population all) vs measured RNA h5ad, per sample, for the samples written by h5ad_match.py
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
td <- "tasks/20261109_astro_eda/20261202_pb_de_disease"
pb <- readRDS(file.path(td, "results", "pb_counts.rds"))
for (f in list.files(file.path(td, "results"), "^tmp_measured_", full.names = TRUE)) {
  b <- sub("^tmp_measured_(.*)\\.csv$", "\\1", basename(f))
  m <- fread(f, header = TRUE); setnames(m, c("gene", "measured"))
  cat(b, ": genes not in Seurat:", length(setdiff(m$gene, rownames(pb$counts))), " e.g.", head(setdiff(m$gene, rownames(pb$counts)), 3),
      "| Seurat genes not in h5ad:", head(setdiff(rownames(pb$counts), m$gene), 3), "\n")
  g <- intersect(m$gene, rownames(pb$counts)); m <- m[match(g, gene)]
  s <- pb$counts[g, paste0(b, "|all")]
  z <- m$measured == 0
  cat(sprintf("%-22s total seurat %.0f measured %.0f | genes equal %d/%d | r(log1p) %.3f | measured 0 but seurat > 0: %d genes (%.0f counts)\n",
              b, sum(s), sum(m$measured), sum(s == m$measured), length(g), cor(log1p(s), log1p(m$measured)), sum(z & s > 0), sum(s[z])))
}
