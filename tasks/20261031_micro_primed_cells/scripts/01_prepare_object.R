# 01_prepare_object.R: plan section 2.2, prepare the Seurat object for all later steps
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(EnsDb.Hsapiens.v86); library(BSgenome.Hsapiens.UCSC.hg38)
})
task_dir <- "tasks/micro_primed_cells"
obj_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
dir.create(file.path(task_dir, "input"), showWarnings = FALSE)
set.seed(20261102); cat("seed: 20261102\n")

obj <- readRDS(obj_path)
cat("loaded:", ncol(obj), "cells\n")

# Researcher decision: exclude T/NK cells (C5_T_NK_CD8); the other 12 states are kept
obj <- subset(obj, cells = colnames(obj)[obj$mg_level3 != "C5_T_NK_CD8"])
cat("after removing C5_T_NK_CD8:", ncol(obj), "cells\n")

# 1-2. RNA: join layers, log-normalise; scale.data is not used downstream and is dropped to save space
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
obj[["RNA"]]$scale.data <- NULL
obj <- NormalizeData(obj, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
cat("RNA layers:", Layers(obj[["RNA"]]), "\n")

# 3. ATAC is a ChromatinAssay but has no genome set; rebuild it on the same matrix and peak ranges
#    with genome hg38 and a UCSC-style EnsDb.v86 annotation
annot <- GetGRangesFromEnsDb(EnsDb.Hsapiens.v86)
GenomeInfoDb::seqlevelsStyle(annot) <- "UCSC"
GenomeInfoDb::genome(annot) <- "hg38"
old <- obj[["ATAC"]]
counts_atac <- GetAssayData(obj, assay = "ATAC", layer = "counts")
obj[["ATAC"]] <- CreateChromatinAssay(counts = counts_atac, ranges = granges(old), genome = "hg38",
                                      annotation = annot, min.cells = -1, min.features = -1)
rm(old); invisible(gc())
cat("ATAC rebuilt:", nrow(obj[["ATAC"]]), "peaks | genome:",
    unique(as.character(GenomeInfoDb::genome(granges(obj[["ATAC"]])))), "\n")

# 4. GC content and other region statistics for background matching
obj <- RegionStats(obj, assay = "ATAC", genome = BSgenome.Hsapiens.UCSC.hg38)
cat("RegionStats columns:", colnames(obj[["ATAC"]][[]]), "\n")
cat("GC content NA:", sum(is.na(obj[["ATAC"]][[]]$GC.percent)), "\n")

# 5. Depth: recompute from the matrices (ATAC is binary, so nCount_ATAC = open peaks)
n_atac <- Matrix::colSums(counts_atac)
cat("nCount_ATAC metadata vs matrix: mismatched cells =", sum(obj$nCount_ATAC != n_atac),
    "| max abs diff =", max(abs(obj$nCount_ATAC - n_atac)), "\n")
rc <- GetAssayData(obj, assay = "RNA", layer = "counts")
obj$nCount_ATAC <- n_atac
obj$nCount_RNA <- Matrix::colSums(rc)
obj$nFeature_RNA <- Matrix::colSums(rc > 0)
print(summary(obj@meta.data[, c("nCount_RNA", "nFeature_RNA", "nCount_ATAC")]))

# 6. Save
saveRDS(obj, file.path(task_dir, "input", "mg_prepared.rds"))
cat("saved", file.path(task_dir, "input", "mg_prepared.rds"), "\n")
