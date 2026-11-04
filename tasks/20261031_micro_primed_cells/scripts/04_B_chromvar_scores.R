# 04_B_chromvar_scores.R: plan section 4.1, chromVAR deviation z for P, distal P and 20 null peak sets
# Usage: Rscript 04_B_chromvar_scores.R [full|test|healthy_only]
#   test: AD_Multi_SA cells only; healthy_only: P from the Healthy-only program (sensitivity 7.2), no null sets
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(chromVAR); library(SummarizedExperiment); library(Matrix)
  library(BSgenome.Hsapiens.UCSC.hg38); library(BiocParallel); library(data.table)
})
source("tasks/micro_primed_cells/scripts/utils.R")
mode <- commandArgs(TRUE)[1]; if (is.na(mode)) mode <- "full"
out_dir <- switch(mode, full = res_path("B_scores"), test = res_path("B_scores", "test"),
                  healthy_only = res_path("sensitivity", "healthy_program"))
p_dir <- switch(mode, full = res_path("A_program"), test = res_path("A_program"),
                healthy_only = res_path("sensitivity", "healthy_program"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
register(MulticoreParam(16))
set.seed(20261102); cat("mode:", mode, "| seed: 20261102\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
cells <- if (mode == "test") colnames(obj)[obj$DATASET == "AD_Multi_SA"] else colnames(obj)
counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")[, cells]
ranges <- granges(obj[["ATAC"]])
rm(obj); invisible(gc())
cat("cells:", ncol(counts), "| peaks:", nrow(counts), "\n")

se <- SummarizedExperiment(assays = list(counts = counts), rowRanges = ranges)
se <- addGCBias(se, genome = BSgenome.Hsapiens.UCSC.hg38)
bg <- getBackgroundPeaks(se)

# Peak sets
P <- fread(file.path(p_dir, "P_peaks.csv"))
peaks <- rownames(counts)
sets <- list(P_all = P$peak, P_distal = P[class == "distal", peak])
if (mode != "healthy_only") {
  # Null sets: same size as P, matched on GC and mean accessibility (decile grid), no overlap with P
  gc_bin <- cut(rowData(se)$bias, quantile(rowData(se)$bias, 0:10 / 10), include.lowest = TRUE, labels = FALSE)
  acc <- Matrix::rowMeans(counts)
  acc_bin <- cut(rank(acc, ties.method = "first"), 10, labels = FALSE)
  bin <- setNames(paste(gc_bin, acc_bin), peaks)
  pool <- split(setdiff(peaks, P$peak), bin[setdiff(peaks, P$peak)])
  need <- table(bin[P$peak])
  short <- names(need)[need > lengths(pool[names(need)])]
  if (length(short)) cat("WARNING: bins with fewer candidates than P peaks:", short, "\n")
  for (i in 1:20) {
    sets[[sprintf("null_%02d", i)]] <- unlist(lapply(names(need), function(b) sample(pool[[b]], need[[b]])),
                                              use.names = FALSE)
  }
}
cat("peak sets:", length(sets), "| sizes:", paste(names(sets), lengths(sets), sep = "=", collapse = " "), "\n")
ann <- sparseMatrix(i = match(unlist(sets), peaks), j = rep(seq_along(sets), lengths(sets)),
                    x = TRUE, dims = c(length(peaks), length(sets)), dimnames = list(peaks, names(sets)))

dev <- computeDeviations(object = se, annotations = ann, background_peaks = bg)
z <- deviationScores(dev)
cat("z NA per set:", paste(names(sets), rowSums(is.na(z)), sep = "=", collapse = " "), "\n")
saveRDS(z, file.path(out_dir, "chromvar_deviation_z.rds"))
saveRDS(sets, file.path(out_dir, "peak_sets.rds"))
if (mode == "full") saveRDS(bg, file.path(out_dir, "background_peaks.rds"))
cat("saved to", out_dir, "\n")
