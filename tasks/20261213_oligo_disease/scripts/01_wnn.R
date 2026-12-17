# 01_wnn.R (bg): subsample the oligodendrocyte lineage (OPC, COP, Oligodendrocyte), build a WNN object (RNA + ATAC,
# MIDAS x_bc) and cluster it at the candidate resolutions.
# Follows tasks/20261209_vascular/20261210_wnn/scripts/01_wnn.R; rows are read per sample block (cells of a sample are
# contiguous in the h5ad files) because a random subsample has too many non-consecutive rows to read one run at a time.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(Matrix); library(rhdf5); library(GenomicRanges)
  library(dplyr); library(readr)
})
options(future.globals.maxSize = 200 * 1024^3)
cfg <- read_config(); td <- task_dir(); w <- cfg$wnn
out <- file.path(td, "results"); dir.create(out, showWarnings = FALSE)
set.seed(cfg$seed); data.table::setDTthreads(cfg$threads)
rna_dims <- w$rna_dims[1]:w$rna_dims[2]; lsi_dims <- w$lsi_dims[1]:w$lsi_dims[2]
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

# Cells ----
ann <- data.table::fread(cfg$annotation, select = c("V1", cfg$annotation_cols)) |>
  tibble::as_tibble() |>
  rename(cell = V1) |>
  mutate(cell = gsub('""', '"', cell, fixed = TRUE), row = row_number())
ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |>
  filter(Enrollment == "Y") |>
  select(batch, all_of(cfg$sample_cols))
stopifnot(!anyDuplicated(ss$batch), all(ann$batch %in% ss$batch), !anyDuplicated(ann$cell))

lin <- ann |>
  filter(.data[[cfg$label_col]] %in% cfg$lineage) |>
  mutate(lineage = unname(unlist(cfg$lineage_short)[.data[[cfg$label_col]]])) |>
  left_join(ss, by = "batch") |>
  filter(!DATASET %in% cfg$exclude_dataset)
log_msg("lineage cells after exclusion: ", nrow(lin), ", samples ", n_distinct(lin$batch))

cells <- lin |>
  group_by(batch) |>
  slice_sample(n = cfg$cap_per_sample) |>      # all cells when the sample has fewer
  ungroup() |>
  arrange(row)
log_msg("subsample: ", nrow(cells), " cells; ", paste(names(table(cells$lineage)), table(cells$lineage), collapse = ", "))
write_csv(select(cells, cell, row, batch, lineage), file.path(out, "subsample_cells.csv.gz"))

# CSR rows of an h5ad -> features x cells dgCMatrix, read one sample block at a time ----
read_rows_by_sample <- function(path, rows, sample) {
  stopifnot(identical(as.character(h5read(path, "obs/_index")), ann$cell))
  feat <- as.character(h5read(path, "var/_index"))
  indptr <- h5read(path, "X/indptr", bit64conversion = "double")
  fid <- H5Fopen(path, flags = "H5F_ACC_RDONLY"); on.exit(H5Fclose(fid))
  ord <- match(rows, rows)   # column index of each row
  res <- lapply(split(seq_along(rows), sample), function(k) {
    rr <- rows[k]; lo <- min(rr); hi <- max(rr)
    a <- indptr[lo]; b <- indptr[hi + 1]
    if (b == a) return(NULL)
    j <- h5read(fid, "X/indices", start = a + 1, count = b - a) + 1
    x <- h5read(fid, "X/data", start = a + 1, count = b - a)
    nn <- diff(indptr[lo:(hi + 1)])                 # entries of each row lo..hi
    rid <- rep(lo:hi, nn)
    keep <- rid %in% rr
    list(i = j[keep], col = ord[k][match(rid[keep], rr)], x = as.numeric(x[keep]))
  })
  res <- res[!vapply(res, is.null, logical(1))]
  sparseMatrix(i = unlist(lapply(res, `[[`, "i")), j = unlist(lapply(res, `[[`, "col")),
               x = unlist(lapply(res, `[[`, "x")),
               dims = c(length(feat), length(rows)), dimnames = list(feat, ann$cell[rows]))
}
rna <- read_rows_by_sample(cfg$rna, cells$row, cells$batch)
log_msg("RNA: ", nrow(rna), " genes; integer ", all(rna@x == round(rna@x)), "; nnz ", length(rna@x))
atac <- read_rows_by_sample(cfg$atac, cells$row, cells$batch)
log_msg("ATAC: ", nrow(atac), " peaks; binary ", all(atac@x == 1), "; nnz ", length(atac@x))

emb <- lapply(c(midas = "obsm/X_midas", global_umap = "obsm/X_umap"), function(k) {
  e <- t(h5read(cfg$rna, k))[cells$row, , drop = FALSE]; rownames(e) <- cells$cell; e
})

# Object ----
md <- as.data.frame(select(cells, -cell, -row)); rownames(md) <- cells$cell
obj <- CreateSeuratObject(counts = rna, assay = "RNA", meta.data = md)
peak_gr <- StringToGRanges(rownames(atac), sep = c(":", "-"))
keep <- as.character(seqnames(peak_gr)) %in% cfg$keep_chr
obj[["ATAC"]] <- CreateChromatinAssay(counts = atac[keep, ], ranges = peak_gr[keep], genome = "hg38",
                                      annotation = readRDS(cfg$gene_annotation), min.cells = 0, min.features = 0)
colnames(emb$midas) <- paste0("MIDAS_", seq_len(ncol(emb$midas)))
colnames(emb$global_umap) <- paste0("globalUMAP_", 1:2)
obj[["midas"]] <- CreateDimReducObject(emb$midas, key = "MIDAS_", assay = "RNA")
obj[["global.umap"]] <- CreateDimReducObject(emb$global_umap, key = "globalUMAP_", assay = "RNA")
rm(rna, atac, emb); invisible(gc())
log_msg("object built")

# RNA ----
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, nfeatures = w$nfeatures)
obj <- ScaleData(obj, features = VariableFeatures(obj))
obj <- RunPCA(obj, npcs = w$n_pcs, reduction.name = "pca", verbose = FALSE)
ggplot2::ggsave(file.path(out, "rna_elbow.pdf"), ElbowPlot(obj, ndims = w$n_pcs, reduction = "pca"), width = 5, height = 4)
log_msg("RNA PCA done")

# ATAC ----
DefaultAssay(obj) <- "ATAC"
obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = w$top_feature_min_cutoff)
obj <- RunSVD(obj, n = w$n_pcs, reduction.name = "lsi")
dc <- DepthCor(obj, reduction = "lsi", n = w$n_pcs)
ggplot2::ggsave(file.path(out, "lsi_depthcor.pdf"), dc, width = 6, height = 4)
log_msg("LSI depth correlation, components 1-6: ", paste(round(dc$data$counts[1:6], 3), collapse = " "))

# UMAPs, WNN, clustering ----
DefaultAssay(obj) <- "RNA"
obj <- RunUMAP(obj, reduction = "pca", dims = rna_dims, reduction.name = "umap.rna", reduction.key = "rnaUMAP_", verbose = FALSE)
obj <- RunUMAP(obj, reduction = "lsi", dims = lsi_dims, reduction.name = "umap.atac", reduction.key = "atacUMAP_", verbose = FALSE)
obj <- FindMultiModalNeighbors(obj, reduction.list = list("pca", "lsi"), dims.list = list(rna_dims, lsi_dims),
                               prune.SNN = w$prune_snn, k.nn = w$k_nn, modality.weight.name = c("RNA.weight", "ATAC.weight"))
obj <- RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_", verbose = FALSE)
log_msg("WNN and UMAPs done")
for (r in w$resolutions) {
  obj <- FindClusters(obj, graph.name = "wsnn", algorithm = w$cluster_algorithm, n.start = w$cluster_n_start,
                      resolution = r, random.seed = cfg$seed, verbose = FALSE)
  log_msg("resolution ", r, ": ", nlevels(obj$seurat_clusters), " clusters")
}
obj$seurat_clusters <- NULL

# Outputs ----
red <- c("wnn.umap", "umap.rna", "umap.atac", "global.umap")
cm <- bind_cols(c(list(tibble::as_tibble(obj@meta.data, rownames = "cell")),
                  purrr::map(red, \(r) { e <- Embeddings(obj, r); colnames(e) <- paste0(r, "_", 1:2); tibble::as_tibble(e) })))
saveRDS(cm, file.path(out, "cell_meta.rds"))
cm |>
  select(starts_with("wsnn_res")) |>
  purrr::map(\(x) as.data.frame(table(cluster = x))) |>
  bind_rows(.id = "resolution") |>
  write_csv(file.path(out, "clusters_by_resolution.csv"))
qs2::qs_save(obj, file.path(out, "oligo_wnn.qs2"), nthreads = cfg$threads)
log_msg("saved ", ncol(obj), " cells; RNA.weight median ", round(median(obj$RNA.weight), 3))
