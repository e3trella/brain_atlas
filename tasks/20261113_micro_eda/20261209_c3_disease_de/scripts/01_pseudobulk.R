# 01_pseudobulk.R: replace obj@meta.data with the corrected metadata, remove excluded cells, and sum the RNA counts
# of C3 cells per sample (pseudobulk). Also counts, per sample and gene, the cells with count > 0.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(Matrix) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results")
dir.create(res, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(cfg$obj)
md <- as.data.table(readRDS(cfg$meta))
stopifnot(identical(md$cell, colnames(obj)))
obj@meta.data <- data.frame(md, row.names = md$cell, check.names = FALSE)

md[, DISEASE := as.character(DISEASE)]
keep <- md[!get(cfg$group_col) %in% cfg$exclude_diseases & !get(cfg$subtype_col) %in% cfg$exclude_subtypes &
             !DATA_MODALITY %in% cfg$exclude_modalities & get(cfg$subtype_col) == cfg$subtype]
cat("C3 cells kept:", nrow(keep), "\n")

counts <- LayerData(obj, assay = "RNA", layer = "counts")[, keep$cell]
rm(obj); invisible(gc())
counts <- drop0(counts)
stopifnot(all(counts@x == round(counts@x)))
cat("genes:", nrow(counts), "\n")

# One row per sample; a sample must belong to one dataset and one group
samples <- keep[, .(n_cells = .N, median_nCount_RNA = median(nCount_RNA)),
                by = .(sample = get(cfg$sample_col), DATASET = get(cfg$dataset_col), group = get(cfg$group_col),
                       Gender, AGE, REGION_L3, DATA_MODALITY)]
stopifnot(!anyDuplicated(samples$sample))

f <- factor(keep[[cfg$sample_col]], levels = samples$sample)
M <- sparse.model.matrix(~ 0 + f); colnames(M) <- levels(f)
bin <- counts; bin@x[] <- 1
pb <- list(counts = as.matrix(counts %*% M), detected = as.matrix(bin %*% M), samples = samples)
saveRDS(pb, file.path(res, "pseudobulk.rds"))
cat("saved pseudobulk:", nrow(pb$counts), "genes x", ncol(pb$counts), "samples\n")
writeLines(capture.output(sessionInfo()), file.path(res, "session_info_01.txt"))
