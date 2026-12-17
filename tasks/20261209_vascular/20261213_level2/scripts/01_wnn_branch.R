# 01_wnn_branch.R <EC|Mural> (bg): subset one branch of the vascular WNN object by vasc_level1, recompute RNA PCA, ATAC LSI,
# WNN, UMAP and clustering on the branch. Steps as in ../../20261210_wnn/scripts/01_wnn.R.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(dplyr); library(readr); library(ggplot2)
})
options(future.globals.maxSize = 50 * 1024^3)
cfg <- read_config(); td <- task_dir(); w <- cfg$wnn
br <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(br %in% names(cfg$branches))
out <- file.path(td, "results", br); dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(cfg$seed)
rna_dims <- w$rna_dims[1]:w$rna_dims[2]; lsi_dims <- w$lsi_dims[1]:w$lsi_dims[2]
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

obj <- readRDS(cfg$parent_object)
lab <- readRDS(cfg$level1_labels)
stopifnot(identical(lab$cell, colnames(obj)))
obj$vasc_level1 <- as.character(lab$vasc_level1)
obj$parent_res1 <- as.character(lab$wsnn_res.1)
obj <- subset(obj, cells = lab$cell[lab$vasc_level1 %in% cfg$branches[[br]]])
obj@meta.data <- select(obj@meta.data, -starts_with("wsnn_res"), -any_of("seurat_clusters"))
obj@graphs <- list(); obj@neighbors <- list()
obj@reductions <- obj@reductions[c("midas", "global.umap")]
log_msg(br, ": ", ncol(obj), " cells, ", n_distinct(obj$batch), " samples, ", n_distinct(obj$DATASET), " datasets")
print(table(obj$vasc_level1))

# RNA ----
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = w$nfeatures, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, npcs = w$n_pcs, reduction.name = "pca", verbose = FALSE)
ggsave(file.path(out, "rna_elbow.pdf"), ElbowPlot(obj, ndims = w$n_pcs, reduction = "pca"), width = 5, height = 4)

# ATAC ----
DefaultAssay(obj) <- "ATAC"
obj <- RunTFIDF(obj, verbose = FALSE)
obj <- FindTopFeatures(obj, min.cutoff = w$top_feature_min_cutoff, verbose = FALSE)
obj <- RunSVD(obj, n = w$n_pcs, reduction.name = "lsi", verbose = FALSE)
dc <- DepthCor(obj, reduction = "lsi", n = w$n_pcs)
ggsave(file.path(out, "lsi_depthcor.pdf"), dc, width = 6, height = 4)
log_msg("LSI depth correlation, components 1-6: ", paste(round(dc$data$counts[1:6], 3), collapse = " "))

# UMAPs, WNN, clustering ----
DefaultAssay(obj) <- "RNA"
obj <- RunUMAP(obj, reduction = "pca", dims = rna_dims, reduction.name = "umap.rna", reduction.key = "rnaUMAP_", verbose = FALSE)
obj <- FindMultiModalNeighbors(obj, reduction.list = list("pca", "lsi"), dims.list = list(rna_dims, lsi_dims),
                               prune.SNN = w$prune_snn, k.nn = w$k_nn, modality.weight.name = c("RNA.weight", "ATAC.weight"),
                               verbose = FALSE)
obj <- RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_", verbose = FALSE)
for (r in w$resolutions) {
  obj <- FindClusters(obj, graph.name = "wsnn", algorithm = w$cluster_algorithm, n.start = w$cluster_n_start,
                      resolution = r, random.seed = cfg$seed, verbose = FALSE)
  log_msg("resolution ", r, ": ", nlevels(obj$seurat_clusters), " clusters")
}
obj$seurat_clusters <- NULL

# Outputs ----
red <- c("wnn.umap", "umap.rna", "global.umap")
cm <- bind_cols(c(list(tibble::as_tibble(obj@meta.data, rownames = "cell")),
                  purrr::map(red, \(r) { e <- Embeddings(obj, r); colnames(e) <- paste0(r, "_", 1:2); tibble::as_tibble(e) })))
saveRDS(cm, file.path(out, "cell_meta.rds"))
cm |>
  select(starts_with("wsnn_res")) |>
  purrr::map(\(x) as.data.frame(table(cluster = x))) |>
  bind_rows(.id = "resolution") |>
  write_csv(file.path(out, "clusters_by_resolution.csv"))
saveRDS(obj, file.path(out, paste0(br, "_wnn.rds")))
log_msg("saved; RNA.weight median ", round(median(obj$RNA.weight), 3))
