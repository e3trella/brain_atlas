# 00b_inspect_object.R: print a structural summary of the input object (no matrices)
suppressPackageStartupMessages({ library(Seurat); library(Signac) })
obj_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"

obj <- readRDS(obj_path)
print(obj)
cat("\nAssays and classes:\n")
for (a in Assays(obj)) {
  cat(a, ":", class(obj[[a]])[1], "| dims", dim(obj[[a]]), "| layers:", paste(Layers(obj[[a]]), collapse = ", "), "\n")
}
cat("\nReductions:", paste(Reductions(obj), collapse = ", "), "\n")
for (r in Reductions(obj)) cat(r, ": assay.used =", obj[[r]]@assay.used, "| dims", ncol(Embeddings(obj[[r]])), "\n")

md <- obj@meta.data
cat("\nMetadata columns:\n"); print(colnames(md))
need <- c("batch", "DATASET", "DISEASE", "AGE", "Gender", "RL_3", "SUB_REGION_PRECISE", "DATA_MODALITY",
          "mg_level3", "nCount_RNA", "nFeature_RNA", "nCount_ATAC")
cat("\nMissing required columns:", setdiff(need, colnames(md)), "\n")

cat("\nmg_level3:\n"); print(table(md$mg_level3, useNA = "ifany"))
cat("\nDISEASE:\n"); print(table(md$DISEASE, useNA = "ifany"))
cat("\nDATA_MODALITY:\n"); print(table(md$DATA_MODALITY, useNA = "ifany"))
cat("\nGender:\n"); print(table(md$Gender, useNA = "ifany"))
cat("\nRL_3:\n"); print(table(md$RL_3, useNA = "ifany"))
cat("\nAGE summary (class", class(md$AGE), "):\n"); print(summary(md$AGE))
cat("\nNumber of batches:", length(unique(md$batch)), "\n")

samp <- unique(md[, c("batch", "DATASET", "DISEASE")])
cat("\nSamples per DATASET x DISEASE:\n")
print(as.data.frame.matrix(table(samp$DATASET, samp$DISEASE)))
cat("\nBatches with >1 DISEASE value:", sum(table(samp$batch) > 1), "\n")
cat("\nDATASET x DATA_MODALITY (cells):\n")
print(as.data.frame.matrix(table(md$DATASET, md$DATA_MODALITY)))
cat("\nALS_Multi_PNAS_1 batch names:\n")
print(unique(md$batch[md$DATASET == "ALS_Multi_PNAS_1"]))
if ("ATAC" %in% Assays(obj) && inherits(obj[["ATAC"]], "ChromatinAssay")) {
  cat("\nATAC genome:", as.character(unique(GenomeInfoDb::genome(obj[["ATAC"]]))), "\n")
  cat("Annotation present:", !is.null(Annotation(obj[["ATAC"]])), "\n")
  cat("First peaks:", head(rownames(obj[["ATAC"]]), 3), "\n")
}
cat("\nnCount_ATAC summary:\n"); print(summary(md$nCount_ATAC))
cat("Cells with nCount_ATAC == 0 or NA:", sum(is.na(md$nCount_ATAC) | md$nCount_ATAC == 0), "\n")
