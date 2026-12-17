# 05_pb_state.R (bg): pseudobulk counts per sample x state of the subsampled lineage cells (results/labels/cell_labels.csv.gz),
# from the MIDAS x_bc RNA (`rna`) and from the measured RNA (`rna_measured`, own cell order, cells matched by name).
# Cells of a sample are contiguous in both h5ad files: each sample's block is read once and only labelled rows are summed.
# Output: results/measured/pb_state.rds = list(rna, rna_measured: genes x groups; groups: batch, ol_level1, ol_level2, n_cells)
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(readr); library(Matrix); library(rhdf5) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "measured"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

lab <- read_csv(file.path(td, "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE) |>
  mutate(group = paste(batch, ol_level2, sep = "|"))

pb_h5 <- function(path, cl) {
  feat <- as.character(h5read(path, "var/_index"))
  indptr <- h5read(path, "X/indptr", bit64conversion = "double")
  fid <- H5Fopen(path, flags = "H5F_ACC_RDONLY"); on.exit(H5Fclose(fid))
  smp <- unique(cl$batch); res <- vector("list", length(smp))
  for (k in seq_along(smp)) {
    ck <- cl |> filter(batch == smp[k]) |> arrange(row)
    lo <- ck$row[1]; hi <- ck$row[nrow(ck)]
    a <- indptr[lo]; b <- indptr[hi + 1]
    j <- h5read(fid, "X/indices", start = a + 1, count = b - a)
    x <- h5read(fid, "X/data", start = a + 1, count = b - a)
    pos <- integer(hi - lo + 1); pos[ck$row - lo + 1] <- seq_len(nrow(ck))
    i <- rep(pos, diff(indptr[lo:(hi + 1)])); keep <- i > 0
    M <- sparseMatrix(i = i[keep], j = as.integer(j[keep]) + 1L, x = as.numeric(x[keep]), dims = c(nrow(ck), length(feat)))
    G <- fac2sparse(factor(ck$group))                         # groups x cells
    res[[k]] <- t(as.matrix(G %*% M))                         # genes x groups
    if (k %% 50 == 0) log_msg(basename(path), ": sample ", k, " / ", length(smp))
  }
  pb <- do.call(cbind, res); rownames(pb) <- feat; pb
}

pbs <- list()
for (m in c("rna", "rna_measured")) {
  h5c <- as.character(h5read(cfg[[m]], "obs/_index"))
  cl <- lab |> mutate(row = match(cell, h5c)) |> filter(!is.na(row))
  log_msg(m, ": cells found ", nrow(cl), " / ", nrow(lab), "; samples ", n_distinct(cl$batch))
  pbs[[m]] <- pb_h5(cfg[[m]], cl)
}
stopifnot(identical(rownames(pbs$rna), rownames(pbs$rna_measured)))
groups <- lab |> count(group, batch, ol_level1, ol_level2, name = "n_cells")
saveRDS(list(rna = pbs$rna, rna_measured = pbs$rna_measured, groups = groups), file.path(out, "pb_state.rds"))
log_msg("saved: groups x_bc ", ncol(pbs$rna), ", measured ", ncol(pbs$rna_measured))
