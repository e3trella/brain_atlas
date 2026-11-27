# 02_de.R: pseudobulk differential expression between the two regions (edgeR quasi-likelihood, samples as replicates),
# and a dataset-level check of every gene, because region and dataset are completely confounded.
source("src/io.R")
suppressPackageStartupMessages({
  library(edgeR); library(data.table)
})
cfg <- read_config(); td <- task_dir()
# Usage: Rscript 02_de.R [raw|midas]   raw: raw counts (01b, default); midas: MIDAS batch-corrected counts of the object (01)
src <- commandArgs(TRUE)[1]; if (is.na(src)) src <- "raw"
out <- file.path(td, "results", src); tab <- file.path(out, "tables"); dir.create(tab, recursive = TRUE, showWarnings = FALSE)
setDTthreads(cfg$threads)
r1 <- cfg$regions[1]; r2 <- cfg$regions[2]

pb <- readRDS(file.path(td, "results", c(raw = "pseudobulk_raw.rds", midas = "pseudobulk.rds")[[src]]))
s <- pb$samples[n_cells >= cfg$min_cells & !dataset %in% cfg$dataset_exclude]
s[, region := factor(region, levels = c(r2, r1))]   # logFC = r1 - r2
counts <- if (src == "raw") pb$counts_all[, s$sample] else pb$counts[, s$sample]
counts <- counts[!rowSums(is.na(counts)) & !rownames(counts) %in% cfg$exclude_genes, ]   # genes present in every used sample
cat("genes present in every used sample:", nrow(counts), "\n")
cat("samples used:\n"); print(s[, .(samples = .N, cells = sum(n_cells), med_lib_size = median(lib_size)), by = region])

design <- model.matrix(~ region, s)
y <- DGEList(counts)
y <- y[filterByExpr(y, design), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design, robust = TRUE)
tt <- as.data.table(topTags(glmQLFTest(fit, coef = 2), n = Inf, sort.by = "none")$table, keep.rownames = "gene")
cat("genes tested:", nrow(tt), "of", nrow(counts), "| common BCV:", round(sqrt(y$common.dispersion), 3), "\n")

# Dataset-level means of the sample logCPM; every dataset has the same weight
lcpm <- cpm(y, log = TRUE, prior.count = 2)
ds <- s[, .(n = .N), by = .(dataset, region)][n >= cfg$min_ds_samples][order(region, dataset)]
dm <- sapply(ds$dataset, function(d) rowMeans(lcpm[, s[dataset == d, sample], drop = FALSE]))
m1 <- dm[, ds[region == r1, dataset], drop = FALSE]; m2 <- dm[, ds[region == r2, dataset], drop = FALSE]
tt[, ds_logFC := rowMeans(m1) - rowMeans(m2)]
# Number of datasets of each region on the expected side of all datasets of the other region
tt[, ds_separated := fifelse(logFC > 0, apply(m1, 1, min) > apply(m2, 1, max), apply(m1, 1, max) < apply(m2, 1, min))]
tt[, sig := FDR < cfg$fdr & abs(logFC) >= cfg$logfc]
tt[, direction := fifelse(logFC > 0, paste0(r1, "_up"), paste0(r2, "_up"))]
setorder(tt, PValue)

fwrite(tt, file.path(tab, "de_all.csv"))
fwrite(tt[sig == TRUE], file.path(tab, "de_significant.csv"))
fwrite(data.table(gene = rownames(dm), round(dm, 3)), file.path(tab, "dataset_logcpm.csv"))
fwrite(ds, file.path(tab, "datasets_used.csv"))
saveRDS(list(lcpm = lcpm, samples = s, dataset_means = dm, datasets = ds), file.path(out, "logcpm.rds"))

cat("\ndatasets used for the dataset-level check:\n"); print(ds)
cat("\nsignificant (FDR <", cfg$fdr, "and |logFC| >=", cfg$logfc, "):\n")
print(tt[sig == TRUE, .(genes = .N, ds_separated = sum(ds_separated)), by = direction])
cat("\ncorrelation of logFC and ds_logFC:", round(cor(tt$logFC, tt$ds_logFC), 3), "\n")
for (d in unique(tt$direction)) {
  cat("\ntop", d, "(significant, separated at dataset level, by ds_logFC):\n")
  print(head(tt[sig == TRUE & ds_separated == TRUE & direction == d][order(-abs(ds_logFC)), .(gene, logFC = round(logFC, 2), ds_logFC = round(ds_logFC, 2), logCPM = round(logCPM, 2), FDR = signif(FDR, 2))], 30))
}
