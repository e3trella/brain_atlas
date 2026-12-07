# 01_wnn_branch.R <Tel|Mid>: replace meta.data with the corrected cell metadata, drop excluded datasets,
# then redo WNN and clustering within one region branch (as ../20261109_annot_by_region/scripts/02_wnn_branch.R)
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(ggplot2) })
options(future.globals.maxSize = 50 * 1024^3)
cfg <- read_config(); td <- task_dir(); w <- cfg$wnn
b <- commandArgs(trailingOnly = TRUE)[1]
if (!b %in% names(cfg$branches)) stop("branch must be one of: ", paste(names(cfg$branches), collapse = ", "))
out <- file.path(td, "results", b); dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(cfg$seed); Sys.setenv(OMP_NUM_THREADS = cfg$threads_wnn); setDTthreads(cfg$threads_wnn)
rna_dims <- w$rna_dims[1]:w$rna_dims[2]; lsi_dims <- w$lsi_dims[1]:w$lsi_dims[2]

# Corrected metadata replaces the whole meta.data (the object's own meta.data has errors)
obj <- readRDS(cfg$obj)
cm <- readRDS(cfg$cell_meta)
stopifnot(!anyDuplicated(cm$cell), setequal(cm$cell, colnames(obj)))
obj@meta.data <- as.data.frame(cm[, -1], row.names = cm$cell)[colnames(obj), ]
rm(cm); invisible(gc())

# Exclusion of whole datasets, then the branch subset
keep <- !obj$DATASET %in% cfg$exclude_dataset & obj@meta.data[[cfg$region_col]] %in% cfg$branches[[b]]
cat("excluded cells (all branches):", sum(obj$DATASET %in% cfg$exclude_dataset), "\n")
print(table(obj@meta.data[obj$DATASET %in% cfg$exclude_dataset, cfg$region_col]))
obj <- subset(obj, cells = colnames(obj)[keep])
cat(b, ":", ncol(obj), "cells,", length(unique(obj$batch)), "samples\n")
print(table(obj$DISEASE))

# Global clusters and previous labels as reference columns
gl <- as.character(obj@meta.data[[cfg$global_cluster_col]])
obj$global_cluster <- gl
for (k in names(cfg$global_merge)) gl[gl == k] <- cfg$global_merge[[k]]
obj$global_cluster_merged <- gl
obj$astro_region <- b
lab <- readRDS(cfg$prev_labels)
i <- match(colnames(obj), lab$cell); stopifnot(!anyNA(i))
obj$prev_level1 <- as.character(lab$level1[i]); obj$prev_level2 <- as.character(lab$level2[i])
obj$prev_region_cluster <- as.character(lab$region_cluster[i])

# Drop global reductions/graphs except the global WNN UMAP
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
