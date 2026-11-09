# utils.R: paths and state labels shared by the analysis scripts (plan section 1)
task_dir <- "tasks/20261031_micro_primed_cells"
MICROGLIA_OBJ <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
C2 <- "C2_Lipid_GPNMB"
HOMEO <- c("C1_Homeo_CX3CR1", "C0_Homeo_LowFeature")
DROP_STATES <- "C5_T_NK_CD8"
SEED <- 20261102

res_path <- function(...) file.path(task_dir, "results", ...)
