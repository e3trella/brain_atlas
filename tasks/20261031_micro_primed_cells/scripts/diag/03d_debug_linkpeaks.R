# 03d_debug_linkpeaks.R: why LinkPeaks returns 0 links; inspect inputs for GPNMB on multiome cells
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(GenomicRanges) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
future::plan("sequential")
obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
obj <- subset(obj, cells = colnames(obj)[obj$DATA_MODALITY == "snRNA_snATAC"])
a <- obj[["ATAC"]]
cat("peak names head:", head(rownames(a), 3), "\n")
cat("granges head:\n"); print(head(granges(a), 3))
cat("seqlevels peaks:", head(seqlevels(granges(a)), 5), "| annotation:", head(seqlevels(Annotation(a)), 5), "\n")
mf <- a[[]]; cat("meta.features cols:", colnames(mf), "| GC NA:", sum(is.na(mf$GC.percent)), "\n")
gc <- Signac:::CollapseToLongestTranscript(Annotation(a)); g <- gc[gc$gene_name == "GPNMB"]
cat("GPNMB coords:\n"); print(g)
near <- granges(a)[distance(granges(a), g) <= 5e5 & !is.na(distance(granges(a), g))]
cat("peaks within 500kb of GPNMB:", length(near), "\n")
cnt <- GetAssayData(obj, assay = "ATAC", layer = "counts")
cat("ATAC counts: class", class(cnt), "| nnz", length(cnt@x), "| cells with any:", sum(Matrix::colSums(cnt) > 0), "\n")
ex <- GetAssayData(obj, assay = "RNA", layer = "data")["GPNMB", ]
cat("GPNMB expr: nonzero cells", sum(ex > 0), "\n")
if (length(near)) {
  pn <- GRangesToString(near); pa <- cnt[pn, , drop = FALSE]
  cat("peak cells per peak (summary):\n"); print(summary(Matrix::rowSums(pa > 0)))
  r <- apply(as.matrix(pa[1:min(50, length(pn)), ]), 1, function(v) suppressWarnings(cor(v, ex)))
  cat("pearson r for up to 50 nearby peaks:\n"); print(summary(r))
}
cat("\n---- LinkPeaks verbose on GPNMB ----\n")
o <- LinkPeaks(obj, peak.assay = "ATAC", expression.assay = "RNA", genes.use = "GPNMB", verbose = TRUE)
cat("links:", length(Links(o[["ATAC"]])), "\n")
