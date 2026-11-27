# Summarise the structure of the pure immune WNN Seurat object (no matrices printed)
task_dir <- "tasks/20261104_TandMicro_cellchat"
obj_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
out_txt  <- file.path(task_dir, "results", "object_summary.txt")

suppressPackageStartupMessages(library(Seurat))
obj <- readRDS(obj_path)
md  <- obj@meta.data

sink(out_txt, split = TRUE)
cat("== Object ==\n"); print(obj)
cat("\n== Assays and layers ==\n")
for (a in Assays(obj)) cat(a, ":", class(obj[[a]])[1], "| layers:", paste(Layers(obj[[a]]), collapse = ", "),
                           "| dim:", paste(dim(obj[[a]]), collapse = " x "), "\n")
cat("DefaultAssay:", DefaultAssay(obj), "\n")
cat("\n== Reductions ==\n"); print(Reductions(obj))
cat("\n== Metadata columns ==\n")
for (cn in colnames(md)) {
  x <- md[[cn]]
  nu <- length(unique(x))
  cat(sprintf("%-35s %-10s n_unique=%d", cn, class(x)[1], nu))
  if (nu <= 40) cat(" | ", paste(head(sort(unique(as.character(x))), 40), collapse = "; "))
  cat("\n")
}
cat("\n== mg_level3 counts ==\n"); print(table(md$mg_level3, useNA = "ifany"))
for (cn in intersect(c("sample", "orig.ident", "donor", "group", "condition", "disease", "diagnosis", "region", "age", "sex", "batch"), colnames(md))) {
  cat("\n== mg_level3 x", cn, "==\n"); print(table(md$mg_level3, md[[cn]], useNA = "ifany"))
}
cat("\n== RNA data layer looks log-normalised? ==\n")
d <- GetAssayData(obj, assay = "RNA", layer = grep("^data", Layers(obj[["RNA"]]), value = TRUE)[1])
print(summary(d@x[seq_len(min(1e6, length(d@x)))]))
cat("Gene name examples:", head(rownames(obj[["RNA"]]), 10), "\n")
sink()
