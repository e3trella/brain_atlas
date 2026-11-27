# Disease vs Healthy CellChat within one dataset.
# Usage: Rscript 04_run_cellchat_disease.R <DATASET> <DISEASE> <n_workers>
# Keeps mg_level3 groups with >= min_cells RNA cells in both arms, downsamples each group to the same
# size in both arms (min of the two, capped at max_cells), then runs CellChat separately per arm.
task_dir <- "tasks/20261104_TandMicro_cellchat"
obj_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
args      <- commandArgs(trailingOnly = TRUE)
dataset   <- args[1]; disease <- args[2]; n_workers <- as.integer(args[3])
max_cells <- 3000
min_cells <- 20
seed      <- 1
out_dir   <- file.path(task_dir, "data", "cellchat_disease")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
suppressPackageStartupMessages({ library(Seurat); library(CellChat); library(future) })
options(future.globals.maxSize = 20 * 1024^3)
plan("multisession", workers = n_workers)

md <- readRDS(file.path(task_dir, "data", "metadata.rds"))
md <- md[md$DATA_MODALITY != "snATAC" & md$DATASET == dataset & md$DISEASE %in% c(disease, "Healthy"), ]
md$arm <- ifelse(md$DISEASE == "Healthy", "Healthy", disease)
tab <- table(as.character(md$mg_level3), md$arm)
cat("Cells per group and arm:\n"); print(tab)
groups <- rownames(tab)[apply(tab, 1, min) >= min_cells]
stopifnot("C5_T_NK_CD8" %in% groups)
cat("Groups kept:", groups, "\n")

set.seed(seed)
n_use <- pmin(apply(tab[groups, ], 1, min), max_cells)
cells <- unlist(lapply(groups, function(g) unlist(lapply(c("Healthy", disease), function(a) {
  x <- md$cell[md$mg_level3 == g & md$arm == a]; sample(x, n_use[[g]])
}))))
md <- md[match(cells, md$cell), ]
md$mg_level3 <- factor(as.character(md$mg_level3), levels = groups)
write.csv(as.data.frame.matrix(table(md$mg_level3, md$arm)),
          file.path(out_dir, sprintf("%s_%s_cells_used.csv", dataset, disease)))

obj  <- readRDS(obj_path)
expr <- GetAssayData(obj, assay = "RNA", layer = "data")[, cells]
rm(obj); gc()

for (a in c("Healthy", disease)) {
  cat("\n===== arm", a, "=====\n")
  m  <- md[md$arm == a, c("mg_level3", "arm", "batch")]
  rownames(m) <- md$cell[md$arm == a]
  cc <- createCellChat(object = expr[, rownames(m)], meta = m, group.by = "mg_level3")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", seed.use = seed)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  saveRDS(cc, file.path(out_dir, sprintf("%s_%s_arm-%s.rds", dataset, disease, a)))
  cat("significant L-R rows:", nrow(subsetCommunication(cc)), "\n")
}
cat("done\n")
