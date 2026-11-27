# Subtype means and z-scores of the UCell scores from 01_score.R, QC tables, and the signature heatmaps
# (A: fixed column order, B: clustered columns). Appends to results/run_log.txt.
#
# Run: Rscript tasks/20261125_micro_UCell/scripts/02_heatmap.R

suppressPackageStartupMessages({
  library(data.table)
  library(ComplexHeatmap)
  library(circlize)
})
source("src/io.R")

cfg <- read_config()
out_dir <- file.path(task_dir(), "results")
log_file <- file.path(out_dir, "run_log.txt")
logm <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}
log_tab <- function(x) logm(paste(capture.output(print(x)), collapse = "\n"))

logm("\n== 02_heatmap.R ", format(Sys.time()), " ==")

cells <- readRDS(file.path(out_dir, "ucell_cell_scores.rds"))
coverage <- fread(file.path(out_dir, "gene_set_coverage.tsv"))
subtypes <- unlist(cfg$subtypes)
z_sub <- setdiff(subtypes, unlist(cfg$zscore_exclude))

# Gene sets ordered by category, then by GMT order within a category
cat_of <- function(s) sub("__.*", "", s)
sets <- coverage$gene_set
sets <- sets[order(match(cat_of(sets), unlist(cfg$category_order)))]
stopifnot(all(cat_of(sets) %in% unlist(cfg$category_order)))


# ---- 1. Subtype summaries ----
mean_mat <- t(as.matrix(cells[, lapply(.SD, mean), by = mg_level3, .SDcols = sets], rownames = "mg_level3"))
mean_mat <- mean_mat[sets, subtypes]
mu <- rowMeans(mean_mat[, z_sub])
sdv <- apply(mean_mat[, z_sub], 1, sd)
z_mat <- (mean_mat - mu) / sdv

write_mat <- function(m, f) fwrite(data.table(gene_set = rownames(m), m), file.path(out_dir, f), sep = "\t")
write_mat(mean_mat, "cluster_mean_scores.tsv")
write_mat(z_mat, "cluster_zscore.tsv")
n_cells <- cells[, .(n_cells = .N, median_nFeature_RNA = median(nFeature_RNA)), by = mg_level3][match(subtypes, mg_level3)]
fwrite(n_cells, file.path(out_dir, "cluster_cell_counts.tsv"), sep = "\t")
logm("z-score: mean and SD over ", length(z_sub), " subtypes; not used for them: ",
     paste(unlist(cfg$zscore_exclude), collapse = ", "))
logm("z range: ", paste(round(range(z_mat), 2), collapse = " .. "), " | cells beyond +-", cfg$z_limit, ": ",
     sum(abs(z_mat) > cfg$z_limit), " of ", length(z_mat))


# ---- 2. QC ----
rho <- cor(as.matrix(cells[, ..sets]), cells$nFeature_RNA, method = "spearman")[, 1]
qc <- data.table(gene_set = sets, spearman_rho_nFeature = round(rho, 3))
fwrite(qc, file.path(out_dir, "qc_score_vs_nfeature.tsv"), sep = "\t")
logm("Gene sets with |Spearman rho| vs nFeature_RNA > ", cfg$qc_cor_flag, ":")
log_tab(qc[abs(spearman_rho_nFeature) > cfg$qc_cor_flag][order(-abs(spearman_rho_nFeature))])

near0 <- sets[apply(mean_mat, 1, max) < cfg$near_zero_mean]
logm("Gene sets with all subtype means < ", cfg$near_zero_mean, ": ", if (length(near0)) paste(near0, collapse = ", ") else "none")

by_mod <- cells[, c(list(n_cells = .N), lapply(.SD, mean)), by = .(mg_level3, DATA_MODALITY), .SDcols = sets]
by_mod <- by_mod[order(match(mg_level3, subtypes), DATA_MODALITY)]
fwrite(by_mod, file.path(out_dir, "qc_mean_by_modality.tsv"), sep = "\t")


# ---- 3. Heatmaps of all gene sets (drawing code in plot_heatmap.R) ----
source(file.path(task_dir(), "scripts", "plot_heatmap.R"))
plot_signature_heatmap(stem = file.path(out_dir, "heatmap_signature"))
lowcov <- coverage[match(sets, gene_set), as.logical(low_coverage)]
logm("Heatmaps written. * = fewer than ", cfg$low_coverage, " kept genes: ",
     if (any(lowcov)) paste(sets[lowcov], collapse = ", ") else "none")
logm(R.version.string, " | ComplexHeatmap ", as.character(packageVersion("ComplexHeatmap")),
     " | circlize ", as.character(packageVersion("circlize")))
