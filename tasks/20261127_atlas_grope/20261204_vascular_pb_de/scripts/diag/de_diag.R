# Per contrast: p value distribution, FDR counts without the log2FC cut, logFC spread, common BCV; top features of Drug_RNA_NC_1.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(Matrix) })
td <- "tasks/20261127_atlas_grope/20261204_vascular_pb_de"
cfg <- yaml::read_yaml(file.path(td, "config.yaml"))
tab <- file.path(td, "results", "tables")
pb <- readRDS(file.path(td, "results", "pb_counts.rds")); gm <- pb$groups

for (m in c("rna", "atac")) {
  x <- readRDS(file.path(tab, sprintf("de_results_%s.rds", m)))
  cat("\n==", m, "\n")
  print(x[, .(n = .N, p05 = round(mean(PValue < 0.05), 3), p01 = round(mean(PValue < 0.01), 3), fdr05 = sum(FDR < 0.05),
              fdr10 = sum(FDR < 0.1), min_fdr = signif(min(FDR), 2), sd_lfc = round(sd(logFC), 2),
              q99_abs_lfc = round(quantile(abs(logFC), 0.99), 2)), by = .(DATASET, DISEASE)])
}

# common BCV per tested contrast (RNA), same filter as 02_de.R without region covariate
ct <- fread(file.path(tab, "contrasts.csv"))[modality == "rna" & status == "tested"]
cat("\n== RNA common BCV (~ disease only)\n")
for (i in seq_len(nrow(ct))) {
  s <- gm[DATASET == ct$DATASET[i] & DISEASE %in% c(ct$DISEASE[i], cfg$reference) & n_cells >= cfg$min_cells]
  y <- DGEList(as.matrix(pb$rna[, s$batch])); des <- model.matrix(~ DISEASE, s)
  y <- normLibSizes(y[filterByExpr(y, design = des), , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, des)
  cat(sprintf("%-16s %-6s BCV %.3f  median lib %.0f\n", ct$DATASET[i], ct$DISEASE[i], sqrt(y$common.dispersion), median(s$lib_rna)))
}

x <- readRDS(file.path(tab, "de_results_rna.rds"))[DATASET == "Drug_RNA_NC_1" & sig == TRUE]
cat("\n== Drug_RNA_NC_1 top up\n"); print(x[logFC > 0][order(PValue)][1:40, .(gene, logFC = round(logFC, 2), FDR = signif(FDR, 2))])
cat("\n== Drug_RNA_NC_1 top down\n"); print(x[logFC < 0][order(PValue)][1:25, .(gene, logFC = round(logFC, 2), FDR = signif(FDR, 2))])
a <- readRDS(file.path(tab, "de_results_atac.rds"))[sig == TRUE]
cat("\n== significant ATAC peaks\n"); print(a[, .(DATASET, DISEASE, peak, closest_gene, distance, logFC = round(logFC, 2), FDR = signif(FDR, 2))])
