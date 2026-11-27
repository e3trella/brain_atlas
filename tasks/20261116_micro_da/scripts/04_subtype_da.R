# 04_subtype_da.R: differential accessibility between subtypes, each level of cfg$subtype_col against all other cells,
# after removing the cells of cfg$subtype_exclude. All datasets and diseases pooled. Same cell-level chi-square test
# on the binary peak matrix as 02_da.R, no covariates. Loads the full object.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(data.table); library(Matrix)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = cfg$threads); setDTthreads(cfg$threads)

obj <- readRDS(cfg$obj)
md <- as.data.table(readRDS(cfg$meta))
stopifnot(identical(md$cell, colnames(obj)))
A <- LayerData(obj, assay = "ATAC", layer = "counts")
stopifnot(all(A@x == 1))   # binary peak matrix
annot <- fread(file.path(td, "results", "peak_annot.csv"))

sub <- as.character(md[[cfg$subtype_col]])
keep <- which(!sub %in% cfg$subtype_exclude)
f <- factor(sub[keep])
cat("cells kept:", length(keep), "of", nrow(md), "| subtypes:", nlevels(f), "\n")

# Peaks x subtypes: number of cells with the peak open
G <- sparseMatrix(i = keep, j = as.integer(f), x = 1, dims = c(ncol(A), nlevels(f)), dimnames = list(NULL, levels(f)))
open <- as.matrix(A %*% G)
n <- as.numeric(table(f)); names(n) <- levels(f)   # numeric: products of cell numbers overflow integers
saveRDS(list(open = open, n_cells = n), file.path(td, "results", "subtype_open_counts.rds"))

tot <- rowSums(open); N <- sum(n)
da <- rbindlist(lapply(levels(f), function(k) {
  n1 <- n[[k]]; n2 <- N - n1
  a <- open[, k]; b <- tot - a
  keep <- pmax(a / n1, b / n2) >= cfg$min_pct
  a <- a[keep]; b <- b[keep]
  chi2 <- N * (a * (n2 - b) - b * (n1 - a))^2 / (n1 * n2 * (a + b) * (N - a - b))
  chi2[!is.finite(chi2)] <- 0
  pval <- pchisq(chi2, df = 1, lower.tail = FALSE)
  data.table(subtype = k, peak = rownames(open)[keep], pct_in = a / n1, pct_out = b / n2, diff = a / n1 - b / n2,
             log2fc = log2((a / n1 + cfg$pseudo) / (b / n2 + cfg$pseudo)), chi2 = chi2, pval = pval,
             padj = p.adjust(pval, "BH"))
}))
da[, sig := padj < cfg$padj & abs(log2fc) >= cfg$log2fc]
da <- merge(da, annot, by = "peak", all.x = TRUE, sort = FALSE)
fwrite(da, file.path(out, "subtype_da.csv.gz"))
fwrite(da[sig == TRUE][order(subtype, -log2fc)], file.path(out, "subtype_da_significant.csv"))

sm <- da[, .(n_tested = .N, n_up = sum(sig & log2fc > 0), n_down = sum(sig & log2fc < 0), median_log2fc = median(log2fc)),
         by = subtype]
qc <- md[keep, .(n_cells = .N, n_samples = uniqueN(get(cfg$sample_col)), n_datasets = uniqueN(get(cfg$dataset_col)),
                 med_nCount_ATAC = median(nCount_ATAC)), by = .(subtype = as.character(get(cfg$subtype_col)))]
sm <- merge(qc, sm, by = "subtype")
fwrite(sm, file.path(out, "subtype_da_summary.csv"))
options(width = 200); print(sm)
