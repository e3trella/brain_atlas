# 01b_pseudobulk_measured.R (bg): per-sample sums of the measured RNA counts (merged_rna.h5ad) of the same Vascular cells,
# for comparison with the MIDAS x_bc pseudobulk of 01_pseudobulk.R. merged_rna.h5ad has its own cell order; cells are matched by name.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(rhdf5) })
cfg <- read_config(); td <- task_dir()
setDTthreads(cfg$threads)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

ann <- fread(cfg$annotation, select = c("V1", "batch", cfg$label_col))
setnames(ann, c("cell", "batch", "label"))
ann[, cell := gsub('""', '"', cell, fixed = TRUE)]   # fread keeps the CSV-escaped quotes of some MDD cell names
cells <- ann[label == cfg$cell_type]

path <- cfg$rna_measured
h5_cells <- as.character(h5read(path, "obs/_index"))
cells[, row := match(cell, h5_cells)]
log_msg("Vascular cells: ", nrow(cells), " found in measured RNA: ", cells[!is.na(row), .N])
print(cells[is.na(row), .N, by = batch][order(-N)], nrows = 50)
cells <- cells[!is.na(row)][order(row)]

feat <- as.character(h5read(path, "var/_index"))
stopifnot(identical(feat, rownames(readRDS(file.path(td, "results", "pb_counts.rds"))$rna)))
indptr <- h5read(path, "X/indptr", bit64conversion = "double")
r <- cells$row
run <- cumsum(c(1, diff(r) != 1))
fid <- H5Fopen(path, flags = "H5F_ACC_RDONLY")
i_l <- list(); j_l <- list(); x_l <- list()
for (k in unique(run)) {
  rr <- r[run == k]
  a <- indptr[rr[1]]; b <- indptr[rr[length(rr)] + 1]          # 0-based [a, b)
  if (b == a) next
  j_l[[k]] <- h5read(fid, "X/indices", start = a + 1, count = b - a) + 1
  x_l[[k]] <- h5read(fid, "X/data", start = a + 1, count = b - a)
  i_l[[k]] <- rep(match(rr, r), diff(indptr[c(rr, rr[length(rr)] + 1)]))
  if (k %% 2000 == 0) log_msg("run ", k, " / ", max(run))
}
H5Fclose(fid)
M <- sparseMatrix(i = unlist(i_l), j = as.numeric(unlist(j_l)), x = as.numeric(unlist(x_l)),
                  dims = c(nrow(cells), length(feat)), dimnames = list(cells$cell, feat))
log_msg("measured: ", nrow(M), " x ", ncol(M), " nnz ", length(M@x), " integer ", all(M@x == round(M@x)),
        " range ", paste(range(M@x), collapse = "-"), " median nnz/cell ", median(tabulate(M@i + 1, nrow(M))),
        " median counts/cell ", median(rowSums(M)))

g <- factor(cells$batch)
G <- sparseMatrix(i = seq_len(nrow(cells)), j = as.integer(g), x = 1, dimnames = list(NULL, levels(g)))
counts <- t(M) %*% G
gm <- cells[, .(n_cells_measured = .N), by = batch][match(levels(g), batch)][, lib_measured := colSums(counts)]
saveRDS(list(counts = counts, groups = gm), file.path(td, "results", "pb_counts_measured.rds"))
log_msg("saved: samples ", ncol(counts))
