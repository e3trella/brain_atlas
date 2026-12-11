# diag/res1_markers.R [cluster ...] (printed only): markers of res 1.0 clusters against all other cells. Without arguments:
# clusters 11 and 17 (both from res 0.5 cluster 6), and cluster 17 split into snRNA / multiome cells and snATAC-only cells.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr) })
cfg <- yaml::read_yaml(file.path(dirname(task_dir()), "config.yaml"))   # task_dir() is scripts/ for scripts in diag/
obj <- readRDS(cfg$wnn_object)
DefaultAssay(obj) <- "RNA"
Idents(obj) <- "wsnn_res.1"
top <- function(m, n = 25) m |> filter(p_val_adj < 0.05, avg_log2FC > 0) |> slice_max(avg_log2FC, n = n) |>
  mutate(across(where(is.numeric), \(x) signif(x, 3)))
args <- commandArgs(TRUE)
for (cl in if (length(args)) args else c("11", "17")) {
  cat("\n== res 1.0 cluster", cl, "vs rest\n")
  print(top(FindMarkers(obj, ident.1 = cl, logfc.threshold = 0.25, min.pct = 0.2, max.cells.per.ident = 1000,
                        random.seed = cfg$seed, verbose = FALSE)))
}
if (length(args)) quit(save = "no")
cat("\n== cluster 17, snRNA / multiome cells only vs rest\n")
obj$grp <- ifelse(obj$wsnn_res.1 == "17", ifelse(obj$DATA_MODALITY == "snATAC", "c17_atac", "c17_rna"), "rest")
Idents(obj) <- "grp"
print(top(FindMarkers(obj, ident.1 = "c17_rna", ident.2 = "rest", logfc.threshold = 0.25, min.pct = 0.2,
                      max.cells.per.ident = 1000, random.seed = cfg$seed, verbose = FALSE)))
cat("\n== cluster 17, snATAC-only cells vs rest\n")
print(top(FindMarkers(obj, ident.1 = "c17_atac", ident.2 = "rest", logfc.threshold = 0.25, min.pct = 0.2,
                      max.cells.per.ident = 1000, random.seed = cfg$seed, verbose = FALSE)))
