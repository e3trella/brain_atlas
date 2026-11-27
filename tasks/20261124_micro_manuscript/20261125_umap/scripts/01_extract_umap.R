# UMAP coordinates of the cells shown in the figure.
# obj@meta.data is replaced by the corrected metadata (same cells, same order), cells are filtered on the metadata and
# the wnn.umap coordinates of the kept cells are written with their labels.
#   results/tables/umap_cells.csv.gz   one row per kept cell: cell, batch, DISEASE, mg_level2, mg_level3, UMAP_1, UMAP_2
#
# Run (loads the 4.6 GB object): ./remote.sh bg -T tasks/20261124_micro_manuscript/20261125_umap extract \
#   'Rscript tasks/20261124_micro_manuscript/20261125_umap/scripts/01_extract_umap.R'

suppressPackageStartupMessages({
  library(data.table)
  library(Seurat)
})
source("src/io.R")

cfg <- read_config()
tab_dir <- file.path(task_dir(), "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(cfg$obj)
meta <- readRDS(cfg$meta)
stopifnot(identical(meta$cell, colnames(obj)))
obj@meta.data <- data.frame(meta, row.names = meta$cell, check.names = FALSE)

md <- as.data.table(obj@meta.data)[, .(cell, batch, DISEASE = as.character(DISEASE),
                                       mg_level2 = as.character(mg_level2), mg_level3 = as.character(mg_level3))]
keep <- !md$DISEASE %in% cfg$exclude_diseases & !md$mg_level3 %in% cfg$exclude_subtypes
emb <- Embeddings(obj, cfg$reduction)
stopifnot(identical(rownames(emb), md$cell), ncol(emb) == 2)

out <- md[keep][, `:=`(UMAP_1 = emb[keep, 1], UMAP_2 = emb[keep, 2])]
stopifnot(setequal(unique(out$mg_level3), names(cfg$subtypes)))
fwrite(out, file.path(tab_dir, "umap_cells.csv.gz"))

cat("Cells:", nrow(md), "-> kept", nrow(out), "\n")
print(out[, .N, by = mg_level3][order(-N)])
print(out[, .N, by = DISEASE][order(-N)])
writeLines(capture.output(sessionInfo()), file.path(task_dir(), "results", "session_info.txt"))
