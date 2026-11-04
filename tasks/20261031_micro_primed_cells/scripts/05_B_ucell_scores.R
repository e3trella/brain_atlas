# 05_B_ucell_scores.R: plan section 4.2, UCell score of G on RNA counts (maxRank 1500)
# Usage: Rscript 05_B_ucell_scores.R [full|healthy_only]
suppressPackageStartupMessages({ library(Seurat); library(UCell); library(data.table) })
source("tasks/micro_primed_cells/scripts/utils.R")
mode <- commandArgs(TRUE)[1]; if (is.na(mode)) mode <- "full"
g_dir <- if (mode == "healthy_only") res_path("sensitivity", "healthy_program") else res_path("A_program")
out_dir <- if (mode == "healthy_only") g_dir else res_path("B_scores")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261102); cat("mode:", mode, "| seed: 20261102\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
rm(obj); invisible(gc())
G <- fread(file.path(g_dir, "G_genes.csv"))$gene
cat("G genes:", length(G), "| in matrix:", sum(G %in% rownames(counts)), "\n")

sc <- ScoreSignatures_UCell(counts, features = list(G = G), maxRank = 1500, ncores = 16)
out <- data.table(cell = rownames(sc), R = sc[, "G_UCell"])
fwrite(out, file.path(out_dir, "ucell_R.csv"))
print(summary(out$R))
