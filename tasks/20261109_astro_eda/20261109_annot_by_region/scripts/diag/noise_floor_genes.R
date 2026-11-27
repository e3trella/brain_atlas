# diag/noise_floor_genes.R: genes detected in a near-constant fraction of cells (~63%, i.e. 1 - exp(-1)) regardless of depth,
# and whether they are among the branch HVGs
suppressPackageStartupMessages({ library(data.table); library(Seurat) })
options(width = 200)
td <- "tasks/20261109_astro_eda/20261109_annot_by_region"
od <- file.path(td, "results", "diag")
for (b in c("Mid", "Tel")) {
  obj <- readRDS(file.path(td, "results", b, paste0("astro_", b, "_wnn.rds")))
  C <- LayerData(obj, assay = "RNA", layer = "counts")
  dep <- obj$nCount_RNA
  lo <- dep <= quantile(dep, 0.1); hi <- dep >= quantile(dep, 0.9)
  B <- C > 0
  g <- data.table(gene = rownames(C), det_all = Matrix::rowMeans(B), det_low = Matrix::rowMeans(B[, lo]), det_high = Matrix::rowMeans(B[, hi]),
                  mean_count = Matrix::rowMeans(C))
  g[, floor_like := abs(det_low - 0.632) < 0.03 & abs(det_high - 0.632) < 0.03]
  hv <- VariableFeatures(obj, assay = "RNA")
  g[, hvg := gene %in% hv]
  cat("\n==========", b, "\n genes:", nrow(g), " floor-like (det ~0.63 in lowest and highest depth deciles):", sum(g$floor_like),
      "\n of these in the 3000 HVGs:", sum(g$floor_like & g$hvg), "\n")
  cat(" detection fraction of floor-like genes, low / high depth decile (median):",
      g[floor_like == TRUE, round(median(det_low), 3)], g[floor_like == TRUE, round(median(det_high), 3)], "\n")
  cat(" counts of floor-like genes: fraction of non-zero values equal to 1:",
      round(mean(C[g[floor_like == TRUE, gene], ]@x == 1), 3), "\n")
  cat(" examples:", head(g[floor_like == TRUE][order(-hvg), gene], 40), "\n")
  fwrite(g[floor_like == TRUE], file.path(od, paste0(b, "_floor_genes.csv")))
  rm(obj, C, B); gc()
}
