# 01_pseudobulk.R (bg): per-sample sums of COP and of Oligodendrocyte cells, one pseudobulk per sample x cell type.
# RNA: cells present in the measured RNA (merged_rna.h5ad); summed from MIDAS x_bc (`rna`) and from measured counts (`rna_measured`).
# ATAC: cells present in the measured ATAC (merged_atac.h5ad); summed from MIDAS x_bc (`atac`, binary, so the sum is the number of
# cells with the peak open) and from measured counts (`atac_measured`).
# x_bc and measured pseudobulks of one assay come from the same cells.
source("src/io.R")
suppressPackageStartupMessages({ library(tidyverse); library(data.table); library(Matrix); library(readxl); library(rhdf5) })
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
ann[, row_xbc := .I]
cells <- ann[label %in% c(cfg$cop, cfg$oligo)]
cells[, ct := ifelse(label == cfg$cop, "COP", "Oligo")]
log_msg("cells: ", paste(names(table(cells$ct)), table(cells$ct), collapse = ", "))

# cl: cell, batch, ct, row (1-based row in the h5ad). Returns features x (batch|ct) sums and per-cell number of nonzero features / sum.
pb_h5 <- function(path, cl) {
  feat <- as.character(h5read(path, "var/_index"))
  indptr <- h5read(path, "X/indptr", bit64conversion = "double")
  fid <- H5Fopen(path, flags = "H5F_ACC_RDONLY"); on.exit(H5Fclose(fid))
  cl <- cl[order(batch, row)]
  cl[, grp := paste(batch, ct, sep = "|")]
  grps <- sort(unique(cl$grp))   # fixed column order, independent of the row order of the file
  pb <- matrix(0, length(feat), length(grps), dimnames = list(feat, grps))
  smp <- unique(cl$batch); cs <- vector("list", length(smp)); is_int <- TRUE; span <- 0
  for (k in seq_along(smp)) {
    ck <- cl[batch == smp[k]]
    lo <- ck$row[1]; hi <- ck$row[nrow(ck)]; span <- span + (hi - lo + 1)
    a <- indptr[lo]; b <- indptr[hi + 1]                       # 0-based [a, b)
    j <- h5read(fid, "X/indices", start = a + 1, count = b - a)
    x <- h5read(fid, "X/data", start = a + 1, count = b - a)
    pos <- integer(hi - lo + 1); pos[ck$row - lo + 1] <- seq_len(nrow(ck))   # 0 = other cells
    i <- rep(pos, diff(indptr[lo:(hi + 1)]))
    keep <- i > 0
    M <- sparseMatrix(i = i[keep], j = as.integer(j[keep]) + 1L, x = as.numeric(x[keep]), dims = c(nrow(ck), length(feat)))
    is_int <- is_int && all(M@x == round(M@x))
    g <- factor(ck$grp, levels = unique(ck$grp))
    G <- sparseMatrix(i = as.integer(g), j = seq_len(nrow(ck)), x = 1, dims = c(nlevels(g), nrow(ck)))
    pb[, levels(g)] <- t(as.matrix(G %*% M))
    cs[[k]] <- data.table(grp = ck$grp, n_feat = tabulate(M@i[M@x > 0] + 1, nrow(M)), total = rowSums(M))
    if (k %% 50 == 0) log_msg(basename(path), ": sample ", k, " / ", length(smp))
  }
  log_msg(basename(path), ": all values integer ", is_int, "; rows read / cells used ", round(span / nrow(cl), 1))
  list(pb = pb, cells = rbindlist(cs))
}

res <- list(); groups <- list()
for (assay in c("rna", "atac")) {
  meas <- paste0(assay, "_measured")
  stopifnot(identical(as.character(h5read(cfg[[assay]], "obs/_index")), ann$cell))
  mc <- as.character(h5read(cfg[[meas]], "obs/_index"))
  cl <- cells[, .(cell, batch, ct, row_xbc, row_meas = match(cell, mc))][!is.na(row_meas)]
  log_msg(assay, ": cells with measured data ", nrow(cl), " / ", nrow(cells), " in ", uniqueN(cl$batch), " samples")
  stats <- list()
  for (m in c(assay, meas)) {
    r <- pb_h5(cfg[[m]], cl[, .(cell, batch, ct, row = if (m == assay) row_xbc else row_meas)])
    res[[m]] <- r$pb
    stats[[m]] <- r$cells[, setNames(list(.N, as.numeric(median(n_feat)), as.numeric(median(total))),
                                     paste0(c("n_cells_", "median_feat_", "median_total_"), m)), by = grp]
    log_msg(m, ": median nonzero features / cell ", median(r$cells$n_feat), ", median sum / cell ", median(r$cells$total))
    rm(r); invisible(gc())
  }
  stopifnot(identical(dimnames(res[[assay]]), dimnames(res[[meas]])))
  gm <- cl[, .(n_cells = .N), by = .(batch, ct)][, grp := paste(batch, ct, sep = "|")]
  gm <- merge(gm, stats[[assay]], by = "grp") |> merge(stats[[meas]], by = "grp")
  gm <- merge(gm, xl[, c("batch", cfg$sample_cols), with = FALSE], by = "batch")
  gm <- gm[match(colnames(res[[assay]]), grp)]
  stopifnot(all(gm$n_cells == gm[[paste0("n_cells_", assay)]]), all(gm$n_cells == gm[[paste0("n_cells_", meas)]]))
  gm[, `:=`(lib = colSums(res[[assay]]), lib_measured = colSums(res[[meas]]))]
  groups[[assay]] <- gm
}
saveRDS(c(res, list(groups = groups)), file.path(out, "pb_counts.rds"))
for (a in names(groups)) {
  w <- dcast(groups[[a]], batch ~ ct, value.var = "n_cells", fill = 0)
  log_msg(a, ": pseudobulks ", nrow(groups[[a]]), "; samples with >= 20 COP and >= 20 Oligo ", sum(w$COP >= 20 & w$Oligo >= 20))
}
log_msg("saved ", file.path(out, "pb_counts.rds"))
