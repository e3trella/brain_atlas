# 02e_check_suspect_genes.R: how many genes show ~63% detection, and are their count rows identical
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
det <- Matrix::rowMeans(cnt > 0)
cat("genes:", nrow(cnt), "\ndetection histogram (bins of 0.05):\n"); print(table(cut(det, seq(0, 1, 0.05), include.lowest = TRUE)))
sus <- names(det)[det > 0.62 & det < 0.65]
cat("\ngenes with detection in (0.62, 0.65):", length(sus), "\n"); print(head(sus, 60))
m <- cnt[sus, ]
cat("\nrow sums (summary):\n"); print(summary(Matrix::rowSums(m)))
cat("pairwise: KRT25 vs others identical rows:", sum(vapply(sus, function(g) identical(m["KRT25", ], m[g, ]), logical(1))), "\n")
cor_s <- cor(as.matrix(t(m[head(sus, 10), sample(ncol(m), 5000)])))
cat("correlation among first 10 suspect genes (5000 random cells), range:", range(cor_s[upper.tri(cor_s)]), "\n")
idx <- match(sus, rownames(cnt)); cat("row indices of suspect genes (range, contiguous?):", range(idx), "| n distinct:", length(idx), "\n")
