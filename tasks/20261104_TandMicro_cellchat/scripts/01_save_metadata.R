# Save the object's metadata for fast lookups, and tabulate mg_level3 against key covariates
task_dir <- "tasks/20261104_TandMicro_cellchat"
obj_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
dir.create(file.path(task_dir, "data"), showWarnings = FALSE)

suppressPackageStartupMessages(library(Seurat))
md <- readRDS(obj_path)@meta.data
md$cell <- rownames(md)
saveRDS(md, file.path(task_dir, "data", "metadata.rds"))

sink(file.path(task_dir, "results", "metadata_tables.txt"), split = TRUE)
for (cn in c("DISEASE", "DATA_MODALITY", "RL_3", "mg_confidence")) {
  cat("\n== mg_level3 x", cn, "==\n"); print(table(md$mg_level3, md[[cn]], useNA = "ifany"))
}
cat("\n== cells with nCount_RNA == 0 by mg_level3 ==\n"); print(table(md$mg_level3[md$nCount_RNA == 0]))
cat("\n== donors (batch) with >=10 T cells ==\n"); print(sum(table(md$batch[md$mg_level3 == "C5_T_NK_CD8"]) >= 10))
sink()
