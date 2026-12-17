# 07_chromvar.R (bg): TF motif accessibility of Oligo states in cells with MEASURED ATAC (snATAC and multiome samples).
# Measured peak counts (`atac_measured`, same 93,724 peaks as the MIDAS ATAC) of the subsampled Oligo cells whose sample
# has measured ATAC; chromVAR deviations of JASPAR2022 CORE vertebrate motifs. For each `chromvar$focus` state, within
# each sample: mean deviation z of the focus cells minus that of the other Oligo cells (samples with >= min_cells in both);
# then across samples: median difference, number of samples up, Wilcoxon signed-rank p, BH FDR per focus state.
source("src/io.R")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(Matrix); library(rhdf5)
  library(chromVAR); library(motifmatchr); library(TFBSTools); library(JASPAR2022); library(SummarizedExperiment)
  library(BSgenome.Hsapiens.UCSC.hg38); library(BiocParallel)
})
cfg <- read_config(); td <- task_dir(); cv <- cfg$chromvar
out <- file.path(td, "results", "chromvar"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
register(MulticoreParam(cfg$threads)); set.seed(cfg$seed)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

md <- readRDS(file.path(td, "results", "cell_meta.rds")) |> select(cell, batch, DATASET, DATA_MODALITY)
lab <- read_csv(file.path(td, "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE) |>
  left_join(md, by = c("cell", "batch")) |>
  filter(ol_level1 == "Oligo", DATA_MODALITY %in% c("snATAC", "snRNA_snATAC"))
h5c <- as.character(h5read(cfg$atac_measured, "obs/_index"))
lab <- lab |> mutate(row = match(cell, h5c))
log_msg("Oligo cells with measured ATAC: ", nrow(lab), "; found in ", basename(cfg$atac_measured), ": ", sum(!is.na(lab$row)))
lab <- filter(lab, !is.na(lab$row))

# cells x peaks, read per sample block
peaks <- as.character(h5read(cfg$atac_measured, "var/_index"))
indptr <- h5read(cfg$atac_measured, "X/indptr", bit64conversion = "double")
fid <- H5Fopen(cfg$atac_measured, flags = "H5F_ACC_RDONLY")
blocks <- list()
for (s in unique(lab$batch)) {
  ck <- lab |> filter(batch == s) |> arrange(row)
  lo <- ck$row[1]; hi <- ck$row[nrow(ck)]; a <- indptr[lo]; b <- indptr[hi + 1]
  j <- h5read(fid, "X/indices", start = a + 1, count = b - a); x <- h5read(fid, "X/data", start = a + 1, count = b - a)
  pos <- integer(hi - lo + 1); pos[ck$row - lo + 1] <- seq_len(nrow(ck))
  i <- rep(pos, diff(indptr[lo:(hi + 1)])); keep <- i > 0
  blocks[[s]] <- sparseMatrix(i = i[keep], j = as.integer(j[keep]) + 1L, x = as.numeric(x[keep]),
                              dims = c(nrow(ck), length(peaks)), dimnames = list(ck$cell, NULL))
}
H5Fclose(fid)
X <- t(do.call(rbind, blocks)); rownames(X) <- peaks
lab <- lab[match(colnames(X), lab$cell), ]
log_msg("matrix: ", nrow(X), " peaks x ", ncol(X), " cells; samples ", n_distinct(lab$batch))

gr <- GenomicRanges::GRanges(sub(":.*", "", peaks),
                             IRanges::IRanges(as.integer(sub(".*:(\\d+)-.*", "\\1", peaks)), as.integer(sub(".*-", "", peaks))))
keep_pk <- as.character(GenomicRanges::seqnames(gr)) %in% cfg$keep_chr & Matrix::rowSums(X) > 0
se <- SummarizedExperiment(assays = list(counts = X[keep_pk, ]), rowRanges = gr[keep_pk])
se <- addGCBias(se, genome = BSgenome.Hsapiens.UCSC.hg38)
se <- se[, Matrix::colSums(assay(se)) > 0]
lab <- lab[match(colnames(se), lab$cell), ]
bg <- getBackgroundPeaks(se, niterations = 50)
motifs <- getMatrixSet(JASPAR2022, list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE))
names(motifs) <- paste(names(motifs), TFBSTools::name(motifs), sep = "_")
mm <- matchMotifs(motifs, se, genome = BSgenome.Hsapiens.UCSC.hg38)
log_msg("motifs: ", length(motifs), "; peaks used ", nrow(se))
dev <- computeDeviations(se, annotations = mm, background_peaks = bg)
z <- deviationScores(dev)                                   # motifs x cells
saveRDS(list(z = z, cells = lab |> select(cell, batch, DATASET, DATA_MODALITY, ol_level2)), file.path(out, "chromvar_z.rds"))
log_msg("deviations done")

res <- list()
for (f in cv$focus) {
  n <- lab |> group_by(batch) |> summarise(nf = sum(ol_level2 == f), nr = sum(ol_level2 != f))
  smp <- n$batch[n$nf >= cv$min_cells & n$nr >= cv$min_cells]
  if (length(smp) < 3) { log_msg(f, ": ", length(smp), " samples, skipped"); next }
  d <- sapply(smp, \(s) {
    k <- lab$batch == s
    Matrix::rowMeans(z[, k & lab$ol_level2 == f, drop = FALSE], na.rm = TRUE) -
      Matrix::rowMeans(z[, k & lab$ol_level2 != f, drop = FALSE], na.rm = TRUE)
  })                                                         # motifs x samples
  res[[f]] <- tibble(focus = f, motif = rownames(d), n_samples = ncol(d),
                     n_datasets = n_distinct(lab$DATASET[lab$batch %in% smp]),
                     median_diff = apply(d, 1, median, na.rm = TRUE), n_up = rowSums(d > 0, na.rm = TRUE),
                     p = apply(d, 1, \(v) suppressWarnings(wilcox.test(v)$p.value))) |>
    mutate(fdr = p.adjust(p, "BH")) |> arrange(p)
  log_msg(f, ": ", ncol(d), " samples")
}
res <- bind_rows(res)
write_csv(res, file.path(out, "motif_state_diff.csv"))
res |> group_by(focus) |> slice_min(p, n = 15) |> print(n = Inf, width = Inf)
res |> filter(grepl("NR3C|_AR$|PGR|NFE2L|MAF|SOX10|OLIG|NFI|ATF4|CEBP|JUN|FOS", motif)) |> arrange(focus, p) |>
  print(n = 80, width = Inf)
