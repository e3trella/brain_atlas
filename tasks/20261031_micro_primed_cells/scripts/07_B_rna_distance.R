# 07_B_rna_distance.R: plan section 4.4, C2 fraction among 30 RNA-PCA neighbours; also exports cell metadata
# Runs before 06, which reads input/mg_meta.rds.
suppressPackageStartupMessages({ library(Seurat); library(RANN) })
source("tasks/micro_primed_cells/scripts/utils.R")
set.seed(20261102); cat("seed: 20261102\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
cat("ATAC assay genome:", unique(GenomeInfoDb::genome(obj[["ATAC"]])), "\n")
# The object's "pca" reduction is computed on the RNA assay only (not WNN), so it is used directly
cat("reduction: pca | assay.used:", obj[["pca"]]@assay.used, "| dims available:", ncol(Embeddings(obj, "pca")), "\n")
emb <- Embeddings(obj, "pca")[, 1:30]
md <- obj@meta.data[, c("batch", "DATASET", "DISEASE", "AGE", "Gender", "RL_3", "SUB_REGION_PRECISE",
                        "DATA_MODALITY", "mg_level3", "nCount_RNA", "nFeature_RNA", "nCount_ATAC")]
rm(obj); invisible(gc())

nn <- nn2(emb, k = 31)$nn.idx[, -1]   # first neighbour is the cell itself
is_c2 <- md$mg_level3 == C2
md$c2_nb_frac <- rowMeans(matrix(is_c2[nn], nrow = nrow(nn)))
md$rna_stratum <- ifelse(md$c2_nb_frac == 0, "far", "near")
print(table(md$mg_level3, md$rna_stratum))
saveRDS(md, file.path(task_dir, "input", "mg_meta.rds"))
