# 01_rewnn.R: select the cells, take the full-object wnn.umap, and recompute WNN (PCA + LSI -> WNN -> UMAP) on the
# kept cells only. The only script that loads the Seurat object.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(Matrix) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(out, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = cfg$threads); setDTthreads(cfg$threads); set.seed(cfg$seed)

obj <- readRDS(cfg$obj)
md <- as.data.table(readRDS(cfg$meta))
stopifnot(identical(md$cell, colnames(obj)))
obj@meta.data <- data.frame(md, row.names = md$cell, check.names = FALSE)   # corrected metadata replaces meta.data

st <- as.character(md[[cfg$cluster_col]])
keep <- which(st %in% cfg$clusters & !st %in% cfg$exclude_subtypes & !md$DISEASE %in% cfg$exclude_diseases)
cells <- data.table(cell = md$cell[keep], cluster = factor(st[keep], levels = cfg$clusters))
cells[, (cfg$meta_cols) := lapply(md[keep, cfg$meta_cols, with = FALSE], as.character)]
cat("cells kept:", nrow(cells), "of", nrow(md), "\n"); print(table(cells$cluster))
print(table(cells$DATA_MODALITY))

umap_full <- Embeddings(obj, "wnn.umap")[keep, ]
rna <- LayerData(obj, assay = "RNA", layer = "counts")[, keep]
atac <- LayerData(obj, assay = "ATAC", layer = "counts")[, keep]
cat("RNA counts integer:", all(rna@x == round(rna@x)), "| ATAC binary:", all(atac@x == 1), "\n")
rm(obj); invisible(gc())

# WNN on the kept cells. ATAC as a plain Assay: TF-IDF / SVD do not need peak ranges.
sub <- CreateSeuratObject(counts = rna, assay = "RNA")
sub[["ATAC"]] <- CreateAssayObject(counts = atac)
rm(rna, atac); invisible(gc())

sub <- NormalizeData(sub, verbose = FALSE)
sub <- FindVariableFeatures(sub, nfeatures = cfg$nfeatures, verbose = FALSE)
sub <- ScaleData(sub, features = VariableFeatures(sub), verbose = FALSE)
sub <- RunPCA(sub, npcs = cfg$n_pcs, verbose = FALSE)

DefaultAssay(sub) <- "ATAC"
sub <- RunTFIDF(sub, verbose = FALSE)
sub <- FindTopFeatures(sub, min.cutoff = cfg$top_feature_min_cutoff, verbose = FALSE)
sub <- RunSVD(sub, n = cfg$n_pcs, reduction.name = "lsi", verbose = FALSE)
depthcor <- cor(Embeddings(sub, "lsi")[, seq_len(cfg$lsi_max_dim)], sub$nCount_ATAC)[, 1]
lsi_dims <- setdiff(seq_len(cfg$lsi_max_dim), which(abs(depthcor) > cfg$depthcor_max))
cat("LSI correlation with nCount_ATAC (first 5):", round(depthcor[1:5], 2), "\n")
cat("LSI dims used:", lsi_dims, "\n")

sub <- FindMultiModalNeighbors(sub, reduction.list = list("pca", "lsi"),
                               dims.list = list(seq_len(cfg$rna_dims), lsi_dims),
                               k.nn = cfg$k_nn, prune.SNN = cfg$prune_snn,
                               modality.weight.name = c("RNA.weight", "ATAC.weight"), verbose = FALSE)
sub <- RunUMAP(sub, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "rewnnUMAP_",
               seed.use = cfg$seed, verbose = FALSE)
stopifnot(identical(colnames(sub), cells$cell))
cells[, `:=`(RNA.weight = sub$RNA.weight, ATAC.weight = sub$ATAC.weight)]
print(cells[, .(median_RNA_weight = median(RNA.weight)), by = .(cluster, DATA_MODALITY)][order(cluster, DATA_MODALITY)])

saveRDS(list(cells = cells, wnn_umap = umap_full, rewnn_umap = Embeddings(sub, "wnn.umap"),
             pca = Embeddings(sub, "pca"), lsi = Embeddings(sub, "lsi"), lsi_dims = lsi_dims,
             depthcor = depthcor, hvg = VariableFeatures(sub[["RNA"]])),
        file.path(out, "embeddings.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "session_info_01.txt"))
cat("done\n")
