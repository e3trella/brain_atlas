# Summarise the structure of the microglia / immune WNN Seurat object and of the external metadata (no matrices printed)
source("src/io.R")
suppressPackageStartupMessages(library(Seurat))
cfg <- read_config(); td <- task_dir()
obj <- readRDS(cfg$obj)
md <- as.data.frame(readRDS(cfg$meta))

sink(file.path(td, "results", "00_object_summary.txt"), split = TRUE)
cat("== Object ==\n"); print(obj)
cat("\n== Assays and layers ==\n")
for (a in Assays(obj)) cat(a, ":", class(obj[[a]])[1], "| layers:", paste(Layers(obj[[a]]), collapse = ", "),
                           "| dim:", paste(dim(obj[[a]]), collapse = " x "), "\n")
cat("DefaultAssay:", DefaultAssay(obj), "\n")
cat("\n== Reductions ==\n")
for (r in Reductions(obj)) cat(r, ":", paste(dim(Embeddings(obj, r)), collapse = " x "), "| assay:", DefaultAssay(obj[[r]]), "\n")
cat("\n== Graphs ==\n"); print(Graphs(obj))

cat("\n== External metadata:", cfg$meta, "==\n")
cat("rows:", nrow(md), "| cells in object:", ncol(obj), "| same cell set:", setequal(md$cell, colnames(obj)),
    "| same order:", identical(md$cell, colnames(obj)), "\n")
cat("cluster column identical to the object's:",
    identical(as.character(md[[cfg$cluster_col]][match(colnames(obj), md$cell)]), as.character(obj@meta.data[[cfg$cluster_col]])), "\n")
cat("\n== Metadata columns (external metadata) ==\n")
for (cn in colnames(md)) {
  x <- md[[cn]]; nu <- length(unique(x))
  cat(sprintf("%-20s %-10s n_unique=%d", cn, class(x)[1], nu))
  if (is.numeric(x)) cat(" | range:", paste(signif(range(x, na.rm = TRUE), 4), collapse = " - "), "| NA:", sum(is.na(x)))
  else if (nu <= 40) cat(" | ", paste(sort(unique(as.character(x))), collapse = "; "), "| NA:", sum(is.na(x)))
  cat("\n")
}
cl <- md[[cfg$cluster_col]]
for (cn in c("mg_level3", "DISEASE", "DATASET", "DATA_MODALITY", cfg$region_col, "Gender", "AGE_GROUP")) {
  cat("\n== cluster x", cn, "==\n"); print(table(cl, md[[cn]], useNA = "ifany"))
}
cat("\n== RNA data layer values ==\n")
d <- LayerData(obj, assay = "RNA", layer = "data"); print(summary(d@x[seq_len(min(1e6, length(d@x)))]))
cat("Gene name examples:", head(rownames(obj[["RNA"]]), 10), "\n")
a <- obj[["ATAC"]]
cat("ATAC peak examples:", head(rownames(a), 3), "\n")
cat("genome:", unique(GenomeInfoDb::genome(Signac::granges(a))), "| annotation:", !is.null(Signac::Annotation(a)),
    "| fragments:", length(Signac::Fragments(a)), "\n")
x <- LayerData(obj, assay = "ATAC", layer = "counts")@x
cat("ATAC count values (first 1e6):", head(sort(unique(x[seq_len(min(1e6, length(x)))])), 10), "\n")
sink()
