# 02d_check_pct.R: diagnose genes with ~63% detection in both groups in the C2 FindMarkers table
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- obj@meta.data
genes <- c("KRT25", "MIR325", "SNORD4A", "CD1C", "GPNMB", "P2RY12")
cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")[genes, ]
dat <- GetAssayData(obj, assay = "RNA", layer = "data")[genes, ]
cat("pct > 0 in counts:\n"); print(round(Matrix::rowMeans(cnt > 0), 3))
cat("pct > 0 in data:\n"); print(round(Matrix::rowMeans(dat > 0), 3))
cat("counts values for KRT25 (nonzero, table):\n"); print(head(sort(table(round(cnt["KRT25", cnt["KRT25", ] != 0], 3)), decreasing = TRUE), 10))
cat("\nKRT25 detected by DATA_MODALITY:\n")
md <- as.data.table(md); md$KRT25 <- cnt["KRT25", ] > 0; print(md[, .(n = .N, pct_KRT25 = mean(KRT25), med_nFeature = median(nFeature_RNA)), by = DATA_MODALITY][], nrow = 50)
