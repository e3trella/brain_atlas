# 01_wnn.R (bg): Vascular WNN object (RNA + ATAC, MIDAS x_bc) and clustering at the candidate resolutions.
# Rows of the MIDAS h5ad files are read with rhdf5 (as tasks/20261127_atlas_grope/20261204_vascular_pb_de/scripts/01_pseudobulk.R);
# object building and WNN follow code/notebooks/02_wnn_seurat.r and tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/scripts/01_wnn_branch.R.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(Matrix); library(rhdf5); library(GenomicRanges)
  library(dplyr); library(readr); library(ggplot2)
})
options(future.globals.maxSize = 50 * 1024^3)
cfg <- read_config(); td <- task_dir(); w <- cfg$wnn
out <- file.path(td, "results"); dir.create(out, showWarnings = FALSE)
set.seed(cfg$seed); Sys.setenv(OMP_NUM_THREADS = cfg$threads); data.table::setDTthreads(cfg$threads)
rna_dims <- w$rna_dims[1]:w$rna_dims[2]; lsi_dims <- w$lsi_dims[1]:w$lsi_dims[2]
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

# Cells: Vascular, without the excluded datasets ----
ann <- data.table::fread(cfg$annotation, select = c("V1", cfg$annotation_cols)) |>
  tibble::as_tibble() |>
  rename(cell = V1) |>
  mutate(cell = gsub('""', '"', cell, fixed = TRUE),   # fread keeps the CSV-escaped quotes of some MDD cell names
         row = row_number())
ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |>
  filter(Enrollment == "Y") |>
  select(batch, all_of(cfg$sample_cols))
stopifnot(!anyDuplicated(ss$batch), all(ann$batch %in% ss$batch), !anyDuplicated(ann$cell))

cells <- ann |>
  filter(.data[[cfg$label_col]] == cfg$cell_type) |>
  left_join(ss, by = "batch")
log_msg(cfg$cell_type, " cells: ", nrow(cells), ", samples: ", n_distinct(cells$batch))
print(count(filter(cells, DATASET %in% cfg$exclude_dataset), DATASET, DISEASE))
cells <- filter(cells, !DATASET %in% cfg$exclude_dataset)
log_msg("after exclusion: ", nrow(cells), " cells, ", n_distinct(cells$batch), " samples, ",
        n_distinct(cells$DATASET), " datasets")

# CSR rows of an h5ad -> features x cells dgCMatrix; runs of consecutive rows are read in one call
read_rows <- function(path, rows) {
  stopifnot(identical(as.character(h5read(path, "obs/_index")), ann$cell))
  feat <- as.character(h5read(path, "var/_index"))
  indptr <- h5read(path, "X/indptr", bit64conversion = "double")   # nnz > 2^31
  run <- cumsum(c(1, diff(rows) != 1))
  fid <- H5Fopen(path, flags = "H5F_ACC_RDONLY"); on.exit(H5Fclose(fid))
  i_l <- list(); j_l <- list(); x_l <- list()
  for (k in unique(run)) {
    rr <- rows[run == k]
    a <- indptr[rr[1]]; b <- indptr[rr[length(rr)] + 1]          # 0-based [a, b)
    if (b == a) next
    j_l[[k]] <- h5read(fid, "X/indices", start = a + 1, count = b - a) + 1
    x_l[[k]] <- h5read(fid, "X/data", start = a + 1, count = b - a)
    i_l[[k]] <- rep(match(rr, rows), diff(indptr[c(rr, rr[length(rr)] + 1)]))
  }
  sparseMatrix(i = unlist(j_l), j = unlist(i_l), x = as.numeric(unlist(x_l)),
               dims = c(length(feat), length(rows)), dimnames = list(feat, ann$cell[rows]))
}
stopifnot(!is.unsorted(cells$row))
rna <- read_rows(cfg$rna, cells$row)
log_msg("RNA: ", nrow(rna), " genes; integer ", all(rna@x == round(rna@x)), "; range ", paste(range(rna@x), collapse = "-"))
atac <- read_rows(cfg$atac, cells$row)
log_msg("ATAC: ", nrow(atac), " peaks; binary ", all(atac@x == 1))

# MIDAS embeddings of the same cells, kept for comparison
emb <- lapply(c(midas = "obsm/X_midas", global_umap = "obsm/X_umap"), function(k) {
  e <- t(h5read(cfg$rna, k))[cells$row, , drop = FALSE]; rownames(e) <- cells$cell; e
})

# Object ----
md <- as.data.frame(select(cells, -cell, -row)); rownames(md) <- cells$cell
obj <- CreateSeuratObject(counts = rna, assay = "RNA", meta.data = md)

peak_gr <- StringToGRanges(rownames(atac), sep = c(":", "-"))
keep <- as.character(seqnames(peak_gr)) %in% cfg$keep_chr
log_msg("peaks kept on ", length(cfg$keep_chr), " chromosomes: ", sum(keep), " / ", length(keep))
obj[["ATAC"]] <- CreateChromatinAssay(counts = atac[keep, ], ranges = peak_gr[keep], genome = "hg38",
                                      annotation = readRDS(cfg$gene_annotation), min.cells = 0, min.features = 0)
colnames(emb$midas) <- paste0("MIDAS_", seq_len(ncol(emb$midas)))
colnames(emb$global_umap) <- paste0("globalUMAP_", 1:2)
obj[["midas"]] <- CreateDimReducObject(emb$midas, key = "MIDAS_", assay = "RNA")
obj[["global.umap"]] <- CreateDimReducObject(emb$global_umap, key = "globalUMAP_", assay = "RNA")
rm(rna, atac, emb); invisible(gc())

# RNA ----
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, nfeatures = w$nfeatures)
obj <- ScaleData(obj, features = VariableFeatures(obj))
obj <- RunPCA(obj, npcs = w$n_pcs, reduction.name = "pca", verbose = FALSE)
ggsave(file.path(out, "rna_elbow.pdf"), ElbowPlot(obj, ndims = w$n_pcs, reduction = "pca"), width = 5, height = 4)

# ATAC ----
DefaultAssay(obj) <- "ATAC"
obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = w$top_feature_min_cutoff)
obj <- RunSVD(obj, n = w$n_pcs, reduction.name = "lsi")
dc <- DepthCor(obj, reduction = "lsi", n = w$n_pcs)
ggsave(file.path(out, "lsi_depthcor.pdf"), dc, width = 6, height = 4)
log_msg("LSI depth correlation, components 1-6: ", paste(round(dc$data$counts[1:6], 3), collapse = " "))

# UMAPs, WNN, clustering ----
DefaultAssay(obj) <- "RNA"
obj <- RunUMAP(obj, reduction = "pca", dims = rna_dims, reduction.name = "umap.rna", reduction.key = "rnaUMAP_", verbose = FALSE)
obj <- RunUMAP(obj, reduction = "lsi", dims = lsi_dims, reduction.name = "umap.atac", reduction.key = "atacUMAP_", verbose = FALSE)
obj <- RunUMAP(obj, reduction = "midas", dims = seq_len(ncol(obj[["midas"]])), reduction.name = "umap.midas",
               reduction.key = "midasUMAP_", verbose = FALSE)
obj <- FindMultiModalNeighbors(obj, reduction.list = list("pca", "lsi"), dims.list = list(rna_dims, lsi_dims),
                               prune.SNN = w$prune_snn, k.nn = w$k_nn, modality.weight.name = c("RNA.weight", "ATAC.weight"))
obj <- RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_", verbose = FALSE)
for (r in w$resolutions) {
  obj <- FindClusters(obj, graph.name = "wsnn", algorithm = w$cluster_algorithm, n.start = w$cluster_n_start,
                      resolution = r, random.seed = cfg$seed, verbose = FALSE)
  log_msg("resolution ", r, ": ", nlevels(obj$seurat_clusters), " clusters")
}
obj$seurat_clusters <- NULL

# Outputs ----
red <- c("wnn.umap", "umap.rna", "umap.atac", "umap.midas", "global.umap")
cm <- bind_cols(c(list(tibble::as_tibble(obj@meta.data, rownames = "cell")),
                  purrr::map(red, \(r) { e <- Embeddings(obj, r); colnames(e) <- paste0(r, "_", 1:2); tibble::as_tibble(e) })))
saveRDS(cm, file.path(out, "cell_meta.rds"))
cm |>
  select(starts_with("wsnn_res")) |>
  purrr::map(\(x) as.data.frame(table(cluster = x))) |>
  bind_rows(.id = "resolution") |>
  write_csv(file.path(out, "clusters_by_resolution.csv"))
saveRDS(obj, file.path(out, "vascular_wnn.rds"))
log_msg("saved ", ncol(obj), " cells; RNA.weight median ", round(median(obj$RNA.weight), 3))
