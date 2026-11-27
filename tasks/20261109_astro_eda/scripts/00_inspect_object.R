# Summarise the structure of the astrocyte WNN Seurat object (no matrices printed)
source("src/io.R")
suppressPackageStartupMessages(library(Seurat))
cfg <- read_config(); td <- task_dir()
obj <- readRDS(cfg$obj)
md <- obj@meta.data

sink(file.path(td, "results", "00_object_summary.txt"), split = TRUE)
cat("== Object ==\n"); print(obj)
cat("\n== Assays and layers ==\n")
for (a in Assays(obj)) cat(a, ":", class(obj[[a]])[1], "| layers:", paste(Layers(obj[[a]]), collapse = ", "),
                           "| dim:", paste(dim(obj[[a]]), collapse = " x "), "\n")
cat("DefaultAssay:", DefaultAssay(obj), "\n")
cat("\n== Reductions ==\n")
for (r in Reductions(obj)) cat(r, ":", paste(dim(Embeddings(obj, r)), collapse = " x "), "| assay:", DefaultAssay(obj[[r]]), "\n")
cat("\n== Graphs ==\n"); print(Graphs(obj))
cat("\n== Metadata columns ==\n")
for (cn in colnames(md)) {
  x <- md[[cn]]; nu <- length(unique(x))
  cat(sprintf("%-35s %-10s n_unique=%d", cn, class(x)[1], nu))
  if (is.numeric(x)) cat(" | range:", paste(signif(range(x, na.rm = TRUE), 4), collapse = " - "), "| NA:", sum(is.na(x)))
  else if (nu <= 40) cat(" | ", paste(sort(unique(as.character(x))), collapse = "; "))
  cat("\n")
}
cat("\nActive ident:\n"); print(table(Idents(obj)))
for (cn in intersect(c("DISEASE", "DATASET", "DATA_MODALITY", "RL_3", "Gender"), colnames(md))) {
  cat("\n== Idents x", cn, "==\n"); print(table(Idents(obj), md[[cn]], useNA = "ifany"))
}
cat("\n== RNA data layer values ==\n")
dl <- grep("^data", Layers(obj[["RNA"]]), value = TRUE)
cat("data layers:", dl, "\n")
if (length(dl)) { d <- LayerData(obj, assay = "RNA", layer = dl[1]); print(summary(d@x[seq_len(min(1e6, length(d@x)))])) }
cat("Gene name examples:", head(rownames(obj[["RNA"]]), 10), "\n")
if ("ATAC" %in% Assays(obj)) {
  a <- obj[["ATAC"]]
  cat("ATAC peak examples:", head(rownames(a), 3), "\n")
  if (inherits(a, "ChromatinAssay")) {
    cat("genome:", unique(GenomeInfoDb::genome(Signac::granges(a))), "| annotation:", !is.null(Signac::Annotation(a)),
        "| fragments:", length(Signac::Fragments(a)), "\n")
  }
  x <- LayerData(obj, assay = "ATAC", layer = "counts")@x
  cat("ATAC count values (first 1e6):", head(sort(unique(x[seq_len(min(1e6, length(x)))])), 10), "\n")
}
sink()
