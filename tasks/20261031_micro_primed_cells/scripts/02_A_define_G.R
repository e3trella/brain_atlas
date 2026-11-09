# 02_A_define_G.R: plan section 3.1, C2 gene set G (up-regulated), single-cell wilcox, C2 vs all other states
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
options(future.globals.maxSize = Inf)
future::plan("multicore", workers = 16)
out_dir <- res_path("A_program")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED); cat("seed:", SEED, "| presto:", requireNamespace("presto", quietly = TRUE), "\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
DefaultAssay(obj) <- "RNA"
others <- sort(setdiff(unique(obj$mg_level3), C2))
cat("cells:", ncol(obj), "| C2:", sum(obj$mg_level3 == C2), "| ident.2 (", length(others), "states):",
    paste(others, collapse = ", "), "\n")

# Default logfc.threshold (0.1) and min.pct (0.01) only prefilter; the selection thresholds below are stricter
fm <- FindMarkers(obj, group.by = "mg_level3", ident.1 = C2, ident.2 = others,
                  assay = "RNA", slot = "data", test.use = "wilcox")
res <- data.table(gene = rownames(fm), fm)
cat("genes tested:", nrow(res), "\n")
fwrite(res[order(-avg_log2FC)], file.path(out_dir, "G_findmarkers_all.csv"))

# Researcher decision (2026-11-04): up-regulated genes only; stop if fewer than 10
G <- res[p_val_adj < 0.05 & !grepl("^MT-|^RP[LS]", gene) & avg_log2FC > 1 & pct.1 >= 0.25 & pct.1 - pct.2 >= 0.1]
G <- head(G[order(-avg_log2FC), .(gene, avg_log2FC, p_val_adj, pct.1, pct.2)], 100)
fwrite(G, file.path(out_dir, "G_genes.csv"))
cat(sprintf("G: %d genes | log2FC %.2f to %.2f\n  %s\n", nrow(G), min(G$avg_log2FC), max(G$avg_log2FC),
            paste(G$gene, collapse = " ")))
if (nrow(G) < 10) cat("STOP: G has fewer than 10 genes\n")
