# 01_prepare_object.R: plan section 2.2, prepare the Seurat object for all later steps (all cells, no downsampling)
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(EnsDb.Hsapiens.v86); library(BSgenome.Hsapiens.UCSC.hg38)
})
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
dir.create(file.path(task_dir, "input"), showWarnings = FALSE)
set.seed(SEED); cat("seed:", SEED, "\n")

if (!file.exists(MICROGLIA_OBJ)) stop("STOP: MICROGLIA_OBJ not found: ", MICROGLIA_OBJ)
obj <- readRDS(MICROGLIA_OBJ)
cat("loaded:", ncol(obj), "cells\n")

# 0. Check state labels (plan section 1), then drop T/NK cells (plan section 0, item 4)
print(table(obj$mg_level3))
missing <- setdiff(c(C2, HOMEO, DROP_STATES), unique(obj$mg_level3))
if (length(missing)) stop("STOP: labels not found in mg_level3: ", paste(missing, collapse = ", "))
obj <- subset(obj, cells = colnames(obj)[!obj$mg_level3 %in% DROP_STATES])
cat("after removing", DROP_STATES, ":", ncol(obj), "cells in", length(unique(obj$mg_level3)), "states\n")

# 1-2. RNA: join layers and log-normalise; scale.data is not used downstream and is dropped to save space
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
if ("scale.data" %in% Layers(obj[["RNA"]])) obj[["RNA"]]$scale.data <- NULL
obj <- NormalizeData(obj, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
cat("RNA layers:", Layers(obj[["RNA"]]), "\n")

# 3. ATAC: rebuild as a ChromatinAssay with genome hg38 and UCSC-style EnsDb.v86 annotation if either is missing
atac <- obj[["ATAC"]]
is_ca <- inherits(atac, "ChromatinAssay")
has_genome <- is_ca && !anyNA(GenomeInfoDb::genome(granges(atac)))
has_annot <- is_ca && !is.null(Annotation(atac))
cat("ATAC: ChromatinAssay", is_ca, "| genome set", has_genome, "| annotation", has_annot, "\n")
counts_atac <- GetAssayData(obj, assay = "ATAC", layer = "counts")
if (!(is_ca && has_genome && has_annot)) {
  annot <- GetGRangesFromEnsDb(EnsDb.Hsapiens.v86)
  GenomeInfoDb::seqlevelsStyle(annot) <- "UCSC"
  GenomeInfoDb::genome(annot) <- "hg38"
  ranges <- if (is_ca) granges(atac) else StringToGRanges(rownames(counts_atac))
  obj[["ATAC"]] <- CreateChromatinAssay(counts = counts_atac, ranges = ranges, genome = "hg38",
                                        annotation = annot, min.cells = -1, min.features = -1)
  cat("ATAC rebuilt:", nrow(obj[["ATAC"]]), "peaks\n")
}
rm(atac); invisible(gc())
cat("ATAC matrix values:", paste(sort(unique(counts_atac@x)), collapse = ","), "\n")

# 4. GC content for background matching
obj <- RegionStats(obj, assay = "ATAC", genome = BSgenome.Hsapiens.UCSC.hg38)
cat("GC content NA:", sum(is.na(obj[["ATAC"]][[]]$GC.percent)), "\n")

# 5. Depth, recomputed from the matrices (ATAC is binary, so nCount_ATAC = number of open peaks)
rc <- GetAssayData(obj, assay = "RNA", layer = "counts")
obj$nCount_RNA <- Matrix::colSums(rc)
obj$nFeature_RNA <- Matrix::colSums(rc > 0)
obj$nCount_ATAC <- Matrix::colSums(counts_atac)
print(summary(obj@meta.data[, c("nCount_RNA", "nFeature_RNA", "nCount_ATAC")]))

# 6. Save
saveRDS(obj, file.path(task_dir, "input", "mg_prepared.rds"))
cat("saved", file.path(task_dir, "input", "mg_prepared.rds"), "\n")
