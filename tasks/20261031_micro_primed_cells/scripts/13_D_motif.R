# 13_D_motif.R: plan section 6.3, chromVAR motif deviations in primed vs non-primed homeostatic cells
# Motifs: JASPAR2022 CORE vertebrates, latest version of each matrix (all_versions = FALSE)
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(chromVAR); library(motifmatchr); library(TFBSTools); library(JASPAR2022)
  library(SummarizedExperiment); library(BSgenome.Hsapiens.UCSC.hg38); library(BiocParallel)
  library(data.table); library(ggplot2)
})
source("tasks/micro_primed_cells/scripts/utils.R")
out_dir <- res_path("D_tests"); fig_dir <- file.path(task_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
register(MulticoreParam(16))
set.seed(20261102); cat("seed: 20261102\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")
ranges <- granges(obj[["ATAC"]])
rm(obj); invisible(gc())

pfm <- getMatrixSet(JASPAR2022, opts = list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE))
cat("JASPAR2022 CORE vertebrates motifs:", length(pfm), "\n")
se <- SummarizedExperiment(assays = list(counts = counts), rowRanges = ranges)
mm <- matchMotifs(pfm, se, genome = BSgenome.Hsapiens.UCSC.hg38)
bg <- readRDS(res_path("B_scores", "background_peaks.rds"))
z <- deviationScores(computeDeviations(object = se, annotations = mm, background_peaks = bg))
saveRDS(z, res_path("D_tests", "motif_deviation_z.rds"))

# Per-sample means in the homeostatic layer, samples with >= 5 primed and >= 5 non-primed cells
cp <- fread(res_path("B_scores", "cell_primed.csv"))[mg_level3 %in% HOMEO]
cp[, group := ifelse(DISEASE == "Healthy", "Healthy", "Disease")]
ok <- cp[, .(n_p = sum(primed), n_np = sum(!primed)), by = .(batch, group)][n_p >= 5 & n_np >= 5]
print(ok[, .N, by = group])
cp <- cp[batch %in% ok$batch]

tf_name <- setNames(vapply(pfm, name, character(1)), names(pfm))
res <- rbindlist(lapply(c("Healthy", "Disease"), function(gname) {
  d <- cp[group == gname]
  s <- split(d$cell, paste(d$batch, d$primed))
  b <- unique(d$batch)
  mp <- sapply(b, function(x) Matrix::rowMeans(z[, s[[paste(x, TRUE)]], drop = FALSE], na.rm = TRUE))
  mn <- sapply(b, function(x) Matrix::rowMeans(z[, s[[paste(x, FALSE)]], drop = FALSE], na.rm = TRUE))
  diff <- mp - mn
  p <- apply(diff, 1, function(v) wilcox.test(v, exact = FALSE)$p.value)
  data.table(motif = rownames(z), TF = tf_name[rownames(z)], mean_diff = rowMeans(diff), P = p,
             FDR = p.adjust(p, "BH"), sample_group = gname, n_samples = length(b))
}))
res[, rank := frank(P, ties.method = "min"), by = sample_group]
fwrite(res[order(sample_group, P)], file.path(out_dir, "motif_primed.csv"))
top <- res[, .SD[order(P)][1:30], by = sample_group]
cat("Overlap of top-30 motifs between Healthy and Disease:",
    length(intersect(top[sample_group == "Healthy", motif], top[sample_group == "Disease", motif])), "\n")
cat("Spearman of mean_diff between groups:",
    cor(res[sample_group == "Healthy"][order(motif), mean_diff], res[sample_group == "Disease"][order(motif), mean_diff],
        method = "spearman"), "\n")

top[, TF := factor(TF, levels = unique(top[order(mean_diff), TF]))]
g <- ggplot(top, aes(mean_diff, TF, size = -log10(P), colour = FDR < 0.05)) + geom_point() +
  facet_wrap(~ sample_group, scales = "free_y") + labs(x = "mean z difference (primed - non-primed)", y = NULL) +
  theme_bw()
ggsave(file.path(fig_dir, "D_motif_top30.pdf"), g, width = 10, height = 8)
