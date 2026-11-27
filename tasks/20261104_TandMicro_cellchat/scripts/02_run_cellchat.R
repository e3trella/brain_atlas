# CellChat on all mg_level3 groups (RNA-measured cells only), downsampled to <= 3000 cells per group,
# repeated over 3 seeds. Saves one CellChat object and the full significant L-R table per seed.
task_dir <- "tasks/20261104_TandMicro_cellchat"
obj_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
out_dir  <- file.path(task_dir, "data", "cellchat")
tab_dir  <- file.path(task_dir, "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

max_cells <- 3000
seeds     <- c(1, 2, 3)
n_workers <- 12

Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
suppressPackageStartupMessages({ library(Seurat); library(CellChat); library(future) })
options(future.globals.maxSize = 20 * 1024^3)
plan("multisession", workers = n_workers)
cat("CellChat", as.character(packageVersion("CellChat")), "\n")

obj  <- readRDS(obj_path)
md   <- obj@meta.data
keep <- rownames(md)[md$DATA_MODALITY != "snATAC"]   # snATAC-only cells have no measured RNA
expr <- GetAssayData(obj, assay = "RNA", layer = "data")[, keep]
md   <- md[keep, c("mg_level3", "DISEASE", "batch")]
md$mg_level3 <- droplevels(md$mg_level3)
rm(obj); gc()
cat("RNA cells per group:\n"); print(table(md$mg_level3))

CellChatDB <- CellChatDB.human   # full database, including Non-protein Signaling

for (s in seeds) {
  cat("\n===== seed", s, "=====\n")
  set.seed(s)
  cells <- unlist(lapply(split(rownames(md), md$mg_level3),
                         function(x) if (length(x) > max_cells) sample(x, max_cells) else x))
  meta <- md[cells, ]
  print(table(meta$mg_level3))

  cc <- createCellChat(object = expr[, cells], meta = meta, group.by = "mg_level3")
  cc@DB <- CellChatDB
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", seed.use = s)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")

  saveRDS(cc, file.path(out_dir, sprintf("cellchat_seed%d.rds", s)))
  write.csv(subsetCommunication(cc), file.path(tab_dir, sprintf("all_LR_seed%d.csv", s)), row.names = FALSE)
  cat("significant L-R rows:", nrow(subsetCommunication(cc)), "\n")
}
cat("done\n")
