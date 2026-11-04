# 00c_inspect_modality.R: summarise RNA and ATAC values by DATA_MODALITY (no matrices printed)
suppressPackageStartupMessages({ library(Seurat); library(Signac) })
obj_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
set.seed(20261102)

obj <- readRDS(obj_path)
md <- obj@meta.data
atac <- obj[["ATAC"]]
cat("ATAC genome:", unique(as.character(GenomeInfoDb::genome(Signac::granges(atac)))), "\n")
cat("Annotation present:", !is.null(Annotation(atac)), "\n")
cat("First peaks:", head(rownames(atac), 3), "\n")
cat("Fragments objects:", length(Fragments(atac)), "\n")

ac <- GetAssayData(obj, assay = "ATAC", layer = "counts")
rc <- GetAssayData(obj, assay = "RNA", layer = "counts")
cat("ATAC counts class:", class(ac)[1], "| RNA counts class:", class(rc)[1], "\n")

for (m in sort(unique(md$DATA_MODALITY))) {
  cells <- rownames(md)[md$DATA_MODALITY == m]
  sub <- sample(cells, min(2000, length(cells)))
  a <- ac[, sub, drop = FALSE]; r <- rc[, sub, drop = FALSE]
  av <- a@x; rv <- r@x
  cat("\n==", m, "(", length(cells), "cells; 2000 sampled ) ==\n")
  cat("ATAC nonzero per cell:"); print(summary(Matrix::colSums(a != 0)))
  cat("ATAC nonzero values: n =", length(av), "| all integer:", all(av == round(av)),
      "| range:", range(av), "| share == 1:", mean(av == 1), "\n")
  cat("RNA nonzero per cell:"); print(summary(Matrix::colSums(r != 0)))
  cat("RNA nonzero values: n =", length(rv), "| all integer:", all(rv == round(rv)),
      "| range:", if (length(rv)) range(rv) else NA, "\n")
  cat("meta nCount_ATAC:"); print(summary(md[cells, "nCount_ATAC"]))
  cat("meta nFeature_RNA:"); print(summary(md[cells, "nFeature_RNA"]))
}

cat("\nCells with NA Gender by DATASET:\n")
print(table(md$DATASET[is.na(md$Gender)]))
cat("\nCells with NA AGE:", sum(is.na(md$AGE)), "\n")
samp <- unique(md[md$DATASET == "ALS_Multi_PNAS_1", c("batch", "DISEASE")])
cat("\nALS_Multi_PNAS_1 batch x DISEASE:\n"); print(samp[order(samp$batch), ], row.names = FALSE)
