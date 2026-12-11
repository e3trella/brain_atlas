# 01_pseudobulk.R (bg): per-sample sums of the RNA counts of cfg$cell_type (Microglia) cells, from the MIDAS batch-corrected RNA
# (x_bc, `rna`) and from the measured RNA (merged_rna.h5ad, `rna_measured`; own cell order, cells matched by name).
# The cells of a sample are contiguous in both h5ad files (../20261206_oligo_pb_de/scripts/diag/h5_layout.py): for each sample, the
# rows from its first to its last Microglia cell are read in one call and only the Microglia rows are summed.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(readxl); library(rhdf5) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(out, showWarnings = FALSE)
setDTthreads(cfg$threads)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

ann <- fread(cfg$annotation, select = c("V1", "batch", cfg$label_col))
setnames(ann, c("cell", "batch", "label"))
ann[, cell := gsub('""', '"', cell, fixed = TRUE)]   # fread keeps the CSV-escaped quotes of some MDD cell names
xl <- as.data.table(read_excel(cfg$sample_sheet, sheet = 1))[Enrollment == "Y"]
stopifnot(!anyDuplicated(xl$batch), all(ann$batch %in% xl$batch), !anyDuplicated(ann$cell))
cells <- ann[label == cfg$cell_type, .(cell, batch)]
log_msg(cfg$cell_type, " cells: ", nrow(cells), " samples: ", uniqueN(cells$batch))

# cl: cell, batch, row (1-based row in the h5ad). Returns genes x samples sums and per-cell genes / counts.
pb_h5 <- function(path, cl) {
  feat <- as.character(h5read(path, "var/_index"))
  indptr <- h5read(path, "X/indptr", bit64conversion = "double")
  fid <- H5Fopen(path, flags = "H5F_ACC_RDONLY"); on.exit(H5Fclose(fid))
  smp <- unique(cl$batch)
  pb <- matrix(0, length(feat), length(smp), dimnames = list(feat, smp))
  cs <- vector("list", length(smp)); is_int <- TRUE
  for (k in seq_along(smp)) {
    ck <- cl[batch == smp[k]][order(row)]
    lo <- ck$row[1]; hi <- ck$row[nrow(ck)]
    a <- indptr[lo]; b <- indptr[hi + 1]                       # 0-based [a, b)
    j <- h5read(fid, "X/indices", start = a + 1, count = b - a)
    x <- h5read(fid, "X/data", start = a + 1, count = b - a)
    pos <- integer(hi - lo + 1); pos[ck$row - lo + 1] <- seq_len(nrow(ck))   # 0 = other cell types
    i <- rep(pos, diff(indptr[lo:(hi + 1)]))
    keep <- i > 0
    M <- sparseMatrix(i = i[keep], j = as.integer(j[keep]) + 1L, x = as.numeric(x[keep]), dims = c(nrow(ck), length(feat)))
    pb[, k] <- colSums(M)
    is_int <- is_int && all(M@x == round(M@x))
    cs[[k]] <- data.table(cell = ck$cell, batch = smp[k], n_genes = tabulate(M@i[M@x > 0] + 1, nrow(M)), n_counts = rowSums(M))
    if (k %% 50 == 0) log_msg(basename(path), ": sample ", k, " / ", length(smp))
  }
  log_msg(basename(path), ": all values integer ", is_int)
  list(pb = pb, cells = rbindlist(cs))
}

res <- list(); per_sample <- list(); feats <- list()
for (m in c("rna", "rna_measured")) {
  path <- cfg[[m]]
  h5c <- as.character(h5read(path, "obs/_index"))
  if (m == "rna") stopifnot(identical(h5c, ann$cell))
  cl <- cells[, .(cell, batch, row = match(cell, h5c))]
  log_msg(m, ": cells found ", cl[!is.na(row), .N], " / ", nrow(cl), " in ", basename(path))
  if (cl[is.na(row), .N]) print(cl[is.na(row), .N, by = batch][order(-N)], nrows = 50)
  r <- pb_h5(path, cl[!is.na(row)])
  res[[m]] <- r$pb; feats[[m]] <- rownames(r$pb)
  log_msg(m, ": median genes / cell ", median(r$cells$n_genes), ", median counts / cell ", median(r$cells$n_counts))
  per_sample[[m]] <- r$cells[, setNames(list(.N, as.numeric(median(n_genes)), as.numeric(median(n_counts))),
                                        paste0(c("n_cells_", "median_genes_", "median_counts_"), m)), by = batch]
  rm(r); invisible(gc())
}
stopifnot(identical(feats$rna, feats$rna_measured))

gm <- merge(cells[, .(n_cells = .N), by = batch], xl[, c("batch", cfg$sample_cols), with = FALSE], by = "batch")
for (m in names(per_sample)) gm <- merge(gm, per_sample[[m]], by = "batch", all.x = TRUE)
gm <- gm[match(colnames(res$rna), batch)]
gm[, lib_rna := colSums(res$rna)]
gm[, lib_rna_measured := colSums(res$rna_measured)[match(batch, colnames(res$rna_measured))]]
stopifnot(all(gm$n_cells == gm$n_cells_rna))
saveRDS(list(rna = res$rna, rna_measured = res$rna_measured, groups = gm), file.path(out, "pb_counts.rds"))
log_msg("saved: samples x_bc ", ncol(res$rna), ", measured ", ncol(res$rna_measured), "; genes ", nrow(res$rna))
cat("samples whose measured cell number differs from x_bc:\n")
print(gm[is.na(n_cells_rna_measured) | n_cells_rna_measured != n_cells, .(batch, DATASET, DISEASE, n_cells, n_cells_rna_measured)],
      nrows = 100)
print(gm[, .(n_samples = .N, ge_min = sum(n_cells >= cfg$min_cells)), by = .(DATASET, DISEASE)][order(DATASET, DISEASE)], nrows = 100)
