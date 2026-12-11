# 09_check_de_masks.R: check only. For the DE genes of the measured-RNA run, counts the kept samples of each group whose
# h5ad gene mask (uns/mask_<batch>) is 0, i.e. the gene was absent from that sample's original object and filled with 0.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(rhdf5) })
cfg <- read_config(); td <- task_dir()
r1 <- file.path(td, "results", cfg$measured_dir)
genes <- as.character(h5read(cfg$h5ad, "var/_index"))
S <- fread(file.path(r1, "tables", "samples.csv"))[kept == TRUE]
de <- fread(file.path(r1, "tables", "de_all.csv.gz"))[FDR < cfg$fdr & abs(logFC) >= cfg$logfc]
out <- de[, {
  s <- S[DATASET == .BY$DATASET & group %in% c(.BY$disease, cfg$control)]
  mk <- sapply(s$sample, function(b) as.numeric(h5read(cfg$h5ad, paste0("uns/mask_", b))))
  rownames(mk) <- genes
  m0 <- mk[gene, , drop = FALSE] == 0
  .(gene, logFC, FDR,
    mask0_disease = rowSums(m0[, s$group == .BY$disease, drop = FALSE]),
    mask0_healthy = rowSums(m0[, s$group == cfg$control, drop = FALSE]))
}, by = .(DATASET, disease)]
fwrite(out, file.path(r1, "tables", "de_genes_mask0.csv"))
print(out[, .(de_genes = .N, with_mask0 = sum(mask0_disease + mask0_healthy > 0)), by = .(DATASET, disease)])
print(out[mask0_disease + mask0_healthy > 0])
