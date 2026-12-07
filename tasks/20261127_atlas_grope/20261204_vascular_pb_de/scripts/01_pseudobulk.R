# 01_pseudobulk.R (bg): per-sample sums of the MIDAS batch-corrected RNA counts and ATAC (binary) of Vascular cells.
# ATAC pseudobulk = number of Vascular cells of the sample in which the peak is open.
# Rows are read from the h5ad CSR datasets with rhdf5; runs of consecutive rows are read in one call.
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
ann[, row := .I]
xl <- as.data.table(read_excel(cfg$sample_sheet, sheet = 1))[Enrollment == "Y"]
stopifnot(!anyDuplicated(xl$batch), all(ann$batch %in% xl$batch))
cells <- ann[label == cfg$cell_type]
log_msg("Vascular cells: ", nrow(cells), " samples: ", uniqueN(cells$batch))

# CSR rows -> cells x features dgCMatrix
read_rows <- function(path, rows) {
  stopifnot(identical(as.character(h5read(path, "obs/_index")), ann$cell))
  feat <- as.character(h5read(path, "var/_index"))
  indptr <- h5read(path, "X/indptr", bit64conversion = "double")   # nnz > 2^31
  r <- sort(rows)
  run <- cumsum(c(1, diff(r) != 1))
  fid <- H5Fopen(path, flags = "H5F_ACC_RDONLY"); on.exit(H5Fclose(fid))
  i_l <- list(); j_l <- list(); x_l <- list()
  for (k in unique(run)) {
    rr <- r[run == k]
    a <- indptr[rr[1]]; b <- indptr[rr[length(rr)] + 1]          # 0-based [a, b)
    if (b == a) next
    j <- h5read(fid, "X/indices", start = a + 1, count = b - a)
    x <- h5read(fid, "X/data", start = a + 1, count = b - a)
    n_per <- diff(indptr[c(rr, rr[length(rr)] + 1)])
    i_l[[k]] <- rep(match(rr, rows), n_per); j_l[[k]] <- j + 1; x_l[[k]] <- x
    if (k %% 2000 == 0) log_msg(basename(path), ": run ", k, " / ", max(run))
  }
  sparseMatrix(i = unlist(i_l), j = unlist(j_l), x = as.numeric(unlist(x_l)),
               dims = c(length(rows), length(feat)), dimnames = list(ann$cell[rows], feat))
}

g <- factor(cells$batch)
G <- sparseMatrix(i = seq_len(nrow(cells)), j = as.integer(g), x = 1, dimnames = list(NULL, levels(g)))
res <- list()
for (m in c("rna", "atac")) {
  M <- read_rows(cfg[[m]], cells$row)
  log_msg(m, ": ", nrow(M), " x ", ncol(M), " nnz ", length(M@x), " integer ", all(M@x == round(M@x)),
          " range ", paste(range(M@x), collapse = "-"), " median nnz/cell ", median(tabulate(M@i + 1, nrow(M))))
  cells[, paste0("n_", m) := rowSums(M)]
  res[[m]] <- t(M) %*% G
  rm(M); invisible(gc())
}

gm <- merge(cells[, .(n_cells = .N, median_n_rna = median(n_rna), median_n_atac = median(n_atac)), by = batch],
            xl[, c("batch", cfg$sample_cols), with = FALSE], by = "batch")
gm <- gm[match(levels(g), batch)]
gm[, `:=`(lib_rna = colSums(res$rna), lib_atac = colSums(res$atac))]
saveRDS(list(rna = res$rna, atac = res$atac, groups = gm), file.path(out, "pb_counts.rds"))
log_msg("saved: samples ", nrow(gm), "; genes ", nrow(res$rna), "; peaks ", nrow(res$atac))
print(gm[, .(n_samples = .N, ge20 = sum(n_cells >= cfg$min_cells)), by = .(DATASET, DISEASE)][order(DATASET, DISEASE)], nrows = 100)
