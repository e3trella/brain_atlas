# 02_de.R: paired pseudobulk DE, Oligodendrocyte vs COP, for genes (rna, rna_measured) and peaks (atac, atac_measured).
# Samples with >= min_cells of both cell types; design ~ batch + cell_type (sample as block), so each sample is compared with itself.
# edgeR QL: filterByExpr (with the design) -> TMM -> glmQLFit(robust) -> glmQLFTest on the cell type coefficient.
source("src/io.R")
suppressPackageStartupMessages({ library(tidyverse); library(data.table); library(edgeR) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
setDTthreads(cfg$threads)

pb <- readRDS(file.path(td, "results", "pb_counts.rds"))
pann <- fread(cfg$peak_annot)

ct_sum <- list(); used <- list()
for (m in c("rna", "rna_measured", "atac", "atac_measured")) {
  assay <- sub("_measured", "", m)
  gm <- pb$groups[[assay]]
  ok <- gm[n_cells >= cfg$min_cells, .N, by = batch][N == 2, batch]
  s <- gm[batch %in% ok][order(batch, ct)]
  s[, `:=`(sample = factor(batch), cell_type = factor(ct, levels = c("COP", "Oligo")))]
  design <- model.matrix(~ sample + cell_type, s)
  y <- DGEList(pb[[m]][, s$grp])
  keep <- filterByExpr(y, design = design)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  fit <- glmQLFit(y, design, robust = TRUE)
  tt <- as.data.table(topTags(glmQLFTest(fit, coef = "cell_typeOligo"), n = Inf)$table, keep.rownames = "feature")
  tt[, sig := FDR < cfg$fdr & abs(logFC) >= cfg$lfc]
  tt[, direction := fcase(sig & logFC > 0, "Oligo", sig & logFC < 0, "COP", default = "ns")]
  if (assay == "atac") {
    tt[, peak := gsub(":", "-", feature)]
    tt <- merge(tt, pann, by = "peak", all.x = TRUE, sort = FALSE)[order(PValue)]
    stopifnot(!anyNA(tt$closest_gene))
  }
  saveRDS(tt, file.path(out, sprintf("de_%s.rds", m)))
  fwrite(tt, file.path(out, sprintf("de_%s.csv.gz", m)))
  r <- data.table(count_type = m, n_samples = length(ok), median_cop = as.numeric(median(s[ct == "COP", n_cells])),
                  median_oligo = as.numeric(median(s[ct == "Oligo", n_cells])), n_tested = nrow(tt),
                  n_fdr05 = tt[FDR < cfg$fdr, .N], up_oligo = tt[direction == "Oligo", .N], up_cop = tt[direction == "COP", .N],
                  prior_df = median(fit$df.prior))
  ct_sum[[m]] <- r
  used[[m]] <- s[, .(count_type = m, batch, ct, n_cells, DATASET, DISEASE, DATA_MODALITY)]
  print(r)
}
fwrite(rbindlist(ct_sum), file.path(out, "de_summary.csv"))
fwrite(rbindlist(used), file.path(out, "samples_used.csv"))
u <- rbindlist(used)[ct == "COP"]
cat("\nsamples used by DISEASE:\n"); print(dcast(u, DISEASE ~ count_type, fun.aggregate = length))
cat("\nsamples used by DATASET:\n"); print(dcast(u, DATASET ~ count_type, fun.aggregate = length))
