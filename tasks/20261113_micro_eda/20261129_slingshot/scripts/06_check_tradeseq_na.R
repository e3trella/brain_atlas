# 06_check_tradeseq_na.R: why some associationTest p-values are NA. Prints NA coefficients, knots and the number of
# cells assigned to each lineage per knot interval.
source("src/io.R")
suppressPackageStartupMessages({ library(tradeSeq); library(SingleCellExperiment); library(data.table) })
td <- task_dir()
sce <- readRDS(file.path(td, "results", "tradeseq_sce_wnn_umap.rds"))
rd <- rowData(sce)$tradeSeq; cd <- colData(sce)$tradeSeq
cat("rowData:", names(rd), "| colData:", names(cd), "\n")
b <- as.matrix(rd$beta[[1]])
cat("beta:", dim(b), "\nNA per coefficient:\n"); print(colSums(is.na(b)))
cat("genes with any NA coefficient:", sum(rowSums(is.na(b)) > 0), "\n")
k <- S4Vectors::metadata(sce)$tradeSeq$knots; cat("knots:", round(k, 2), "\n")
dm <- as.data.frame(cd$dm); cat("dm columns:", names(dm), "\n")
for (l in 1:2) {
  cat("lineage", l, "- cells assigned per knot interval (last interval open):\n")
  print(table(cut(dm[[paste0("t", l)]][dm[[paste0("l", l)]] == 1], c(k, Inf), include.lowest = TRUE)))
}
a <- associationTest(sce, lineages = TRUE)   # default inverse = "Chol"
na1 <- rownames(a)[is.na(a$pvalue_1)]
cat("NA pvalue_1 genes with NA beta:", sum(rowSums(is.na(b[na1, , drop = FALSE])) > 0), "of", length(na1), "\n")
print(b[c("GPNMB", "SPP1"), ])
# Covariance matrix of a gene with NA test
S <- rd$Sigma[[match("GPNMB", rownames(sce))]]
cat("Sigma GPNMB: dim", dim(S), "| any NA", anyNA(S), "| rank", qr(S)$rank, "\n")
rk <- sapply(rd$Sigma, function(S) qr(S)$rank)
cat("rank of Sigma over genes:\n"); print(table(rk))
cat("rank 13 among genes with NA pvalue_1:", sum(rk[match(na1, rownames(sce))] == 13), "\n")
# Which coefficient is degenerate: smallest diagonal element and null-space direction of Sigma
d <- t(sapply(rd$Sigma, diag)); colnames(d) <- colnames(b)
cat("coefficient with the smallest variance, per gene:\n"); print(table(colnames(d)[apply(d, 1, which.min)]))
ev <- eigen(S, symmetric = TRUE)
cat("GPNMB eigenvalues:", signif(ev$values, 3), "\nnull-space vector:\n"); print(round(setNames(ev$vectors[, 13], colnames(b)), 3))
for (f in c("associationTest", "startVsEndTest", "diffEndTest", "patternTest"))
  cat(f, "arguments:", names(formals(getMethod(f, "SingleCellExperiment")@.Data)), "\n")

# All tests with each matrix inverse (default inverse = "Chol"): NA count, and Spearman correlation of the Wald
# statistic with Chol on the genes where Chol gives a value
tests <- list(
  association = function(inv) associationTest(sce, lineages = TRUE, inverse = inv))   # the only test with `inverse` in tradeSeq 1.20
for (n in c("start_vs_end", "diff_end", "pattern")) {
  x <- fread(file.path(td, "results", "tables", paste0("tradeseq_wnn_umap_", n, ".csv")))
  cat(n, "- NA p-values per column:", paste(names(x)[grepl("^pvalue", names(x))],
      sapply(x[, grepl("^pvalue", names(x)), with = FALSE], function(v) sum(is.na(v))), collapse = ", "), "\n")
}
cmp <- rbindlist(lapply(names(tests), function(tn) {
  r <- lapply(setNames(nm = c("Chol", "eigen", "generalized")), function(inv) tests[[tn]](inv))
  rbindlist(lapply(grep("^waldStat", names(r$Chol), value = TRUE), function(col) {
    ch <- r$Chol[[col]]
    rbindlist(lapply(names(r), function(inv) {
      x <- r[[inv]][[col]]; ok <- !is.na(ch) & !is.na(x)
      data.table(test = tn, stat = col, inverse = inv, n_na = sum(is.na(x)),
                 spearman_vs_chol = cor(ch[ok], x[ok], method = "spearman"),
                 median_ratio_vs_chol = median(x[ok] / ch[ok]))
    }))
  }))
}))
print(cmp, nrows = 100)
fwrite(cmp, file.path(td, "results", "tables", "tradeseq_inverse_check.csv"))
