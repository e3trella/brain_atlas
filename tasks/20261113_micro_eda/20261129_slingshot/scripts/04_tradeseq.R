# 04_tradeseq.R: for each embedding in tradeseq_embeddings, tradeSeq fitGAM on its slingshot lineages (sampled cells,
# HVGs of 01, no covariates), then associationTest and startVsEndTest (per lineage), diffEndTest and patternTest
# (between lineages). Outputs are suffixed with the embedding. Loads the Seurat object for the RNA counts.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(slingshot); library(tradeSeq); library(data.table); library(BiocParallel)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(file.path(out, "tables"), showWarnings = FALSE)
setDTthreads(cfg$threads)
e <- readRDS(file.path(out, "embeddings.rds"))
sds <- readRDS(file.path(out, "slingshot.rds"))
cells <- e$cells

obj <- readRDS(cfg$obj)
cnt_all <- LayerData(obj, assay = "RNA", layer = "counts")[, cells$cell]
rm(obj); invisible(gc())
genes <- match(e$hvg, rownames(cnt_all))
stopifnot(!anyNA(genes))
cat("genes fitted:", length(genes), "| offset from all", nrow(cnt_all), "genes\n")

# Tests; BH-adjusted p-value for every p-value column
add_padj <- function(x) {
  x <- data.table(gene = rownames(x), as.data.frame(x))
  for (p in grep("^pvalue", names(x), value = TRUE)) x[, (sub("^pvalue", "padj", p)) := p.adjust(get(p), "BH")]
  x[order(-waldStat)]
}

for (nm in cfg$tradeseq_embeddings) {
  cat("\n==========", nm, "==========\n")
  set.seed(cfg$seed)   # same sampling and lineage assignment as a run with this embedding alone
  s <- sds[[nm]]
  # Pseudotime on every lineage (na = FALSE: also for cells with weight 0; fitGAM uses the weights) and curve weights
  pt <- slingPseudotime(s, na = FALSE); w <- slingCurveWeights(s)
  stopifnot(identical(rownames(pt), cells$cell), identical(rownames(w), cells$cell))
  cat("lineages:", sapply(slingLineages(s), paste, collapse = " > "), sep = "\n  ")
  cat("cells with zero weight on all lineages:", sum(rowSums(w) == 0), "\n")

  # Sampled cells: at most max_cells_per_cluster per cluster
  ok <- which(rowSums(w) > 0)
  sel <- sort(unlist(lapply(split(ok, cells$cluster[ok]), function(i)
    if (length(i) > cfg$max_cells_per_cluster) sample(i, cfg$max_cells_per_cluster) else i)))
  cat("cells sampled:", length(sel), "\n"); print(table(cells$cluster[sel]))
  fwrite(data.table(cell = cells$cell[sel]), file.path(out, "tables", paste0("tradeseq_cells_", nm, ".csv")))

  # Full counts with genes = HVG rows, so that the offsets (library sizes) use all genes
  t0 <- Sys.time()
  sce <- fitGAM(counts = cnt_all[, sel], pseudotime = pt[sel, ], cellWeights = w[sel, ], genes = genes,
                nknots = cfg$nknots, parallel = TRUE, BPPARAM = MulticoreParam(cfg$threads), verbose = FALSE)
  cat("fitGAM time:", format(Sys.time() - t0), "\n")
  cat("converged:\n"); print(table(SummarizedExperiment::rowData(sce)$tradeSeq$converged, useNA = "ifany"))
  cat("knots:", round(S4Vectors::metadata(sce)$tradeSeq$knots, 2), "\n")
  saveRDS(sce, file.path(out, paste0("tradeseq_sce_", nm, ".rds")))

  res <- list(
    association = add_padj(associationTest(sce, lineages = TRUE, l2fc = cfg$l2fc, inverse = cfg$inverse)),
    start_vs_end = add_padj(startVsEndTest(sce, lineages = TRUE, l2fc = cfg$l2fc)),
    diff_end = add_padj(diffEndTest(sce, l2fc = cfg$l2fc)),
    pattern = add_padj(patternTest(sce, l2fc = cfg$l2fc)))
  for (n in names(res)) {
    fwrite(res[[n]], file.path(out, "tables", sprintf("tradeseq_%s_%s.csv", nm, n)))
    pc <- grep("^padj", names(res[[n]]), value = TRUE)
    cat(n, "| genes with padj <", cfg$padj, ":",
        paste0(pc, " ", sapply(pc, function(p) sum(res[[n]][[p]] < cfg$padj, na.rm = TRUE)), collapse = ", "),
        "| NA p-values:", sum(is.na(res[[n]]$pvalue)), "\n")
    print(head(res[[n]][, .(gene, waldStat, pvalue)], 10))
  }
}
writeLines(capture.output(sessionInfo()), file.path(out, "session_info_04.txt"))
cat("done\n")
