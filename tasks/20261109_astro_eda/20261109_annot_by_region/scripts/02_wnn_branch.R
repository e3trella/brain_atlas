# 02_wnn_branch.R <Tel|Mid>: redo WNN and clustering within one region branch,
# with the parameters of code/notebooks/02_wnn_seurat.r
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(ggplot2) })
options(future.globals.maxSize = 50 * 1024^3)
cfg <- read_config(); td <- task_dir(); w <- cfg$wnn
b <- commandArgs(trailingOnly = TRUE)[1]
if (!b %in% names(cfg$branches)) stop("branch must be one of: ", paste(names(cfg$branches), collapse = ", "))
out <- file.path(td, "results", b); dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(cfg$seed); Sys.setenv(OMP_NUM_THREADS = cfg$threads_wnn); setDTthreads(cfg$threads_wnn)
rna_dims <- w$rna_dims[1]:w$rna_dims[2]; lsi_dims <- w$lsi_dims[1]:w$lsi_dims[2]

# Subset; keep global labels for reference, drop global reductions/graphs except MIDAS embeddings and the global WNN UMAP
obj <- readRDS(cfg$obj)
obj <- subset(obj, cells = colnames(obj)[obj@meta.data[[cfg$region_col]] == cfg$branches[[b]]])
cat(b, ":", ncol(obj), "cells\n")
gl <- as.character(obj@meta.data[[cfg$global_cluster_col]])
obj$global_cluster <- gl
for (k in names(cfg$global_merge)) gl[gl == k] <- cfg$global_merge[[k]]
obj$global_cluster_merged <- gl
obj$astro_region <- b
obj[["global.wnn.umap"]] <- CreateDimReducObject(Embeddings(obj, "wnn.umap"), key = "globalwnnUMAP_", assay = "RNA")
for (r in c("pca", "lsi", "umap.rna", "umap.atac", "wnn.umap")) obj[[r]] <- NULL
for (g in Graphs(obj)) obj[[g]] <- NULL
if (!is.null(obj@neighbors$weighted.nn)) obj@neighbors$weighted.nn <- NULL
obj@meta.data[, grep("^wsnn_res|^seurat_clusters$|weight$", colnames(obj@meta.data))] <- NULL

# RNA: the data layer (per-cell LogNormalize) is reused; HVGs, scaling and PCA are recomputed in the branch
DefaultAssay(obj) <- "RNA"
obj[["RNA"]]$scale.data <- NULL
obj <- FindVariableFeatures(obj, nfeatures = w$nfeatures)
obj <- ScaleData(obj, features = VariableFeatures(obj))
obj <- RunPCA(obj, npcs = w$n_pcs, reduction.name = "pca", verbose = FALSE)
ggsave(file.path(out, "rna_elbow.pdf"), ElbowPlot(obj, ndims = w$n_pcs, reduction = "pca"), width = 5, height = 4)

# ATAC: TF-IDF (IDF depends on the cell set), top features, SVD
DefaultAssay(obj) <- "ATAC"
obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = w$top_feature_min_cutoff)
obj <- RunSVD(obj, n = w$n_pcs, reduction.name = "lsi")
dc <- DepthCor(obj, reduction = "lsi", n = w$n_pcs)
ggsave(file.path(out, "lsi_depthcor.pdf"), dc, width = 6, height = 4)
cat("LSI depth correlation, components 1-6:", round(dc$data$counts[1:6], 3), "\n")

# Single-modality UMAPs, WNN, clustering at all candidate resolutions
DefaultAssay(obj) <- "RNA"
obj <- RunUMAP(obj, reduction = "pca", dims = rna_dims, reduction.name = "umap.rna", reduction.key = "rnaUMAP_")
obj <- RunUMAP(obj, reduction = "lsi", dims = lsi_dims, reduction.name = "umap.atac", reduction.key = "atacUMAP_")
obj <- FindMultiModalNeighbors(obj, reduction.list = list("pca", "lsi"), dims.list = list(rna_dims, lsi_dims),
                               prune.SNN = w$prune_snn, k.nn = w$k_nn, modality.weight.name = c("RNA.weight", "ATAC.weight"))
obj <- RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
for (r in w$resolutions) {
  obj <- FindClusters(obj, graph.name = "wsnn", algorithm = w$cluster_algorithm, n.start = w$cluster_n_start,
                      resolution = r, verbose = FALSE)
  cat("resolution", r, ":", nlevels(obj$seurat_clusters), "clusters\n")
}

# Small files for plotting
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
emb <- do.call(cbind, lapply(c("wnn.umap", "umap.rna", "umap.atac", "global.wnn.umap"), function(r) {
  e <- Embeddings(obj, r); colnames(e) <- paste0(r, "_", 1:2); e }))
saveRDS(cbind(md, emb[md$cell, ]), file.path(out, "cell_meta.rds"))
saveRDS(obj, file.path(out, paste0("astro_", b, "_wnn.rds")))
cat("done\n")
