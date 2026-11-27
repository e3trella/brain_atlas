# Per-subtype expression statistics of all genes and subtype-vs-rest markers, for choosing and drawing the DotPlot genes.
# obj@meta.data is replaced by the corrected metadata (same cells, same order); cells are filtered on the metadata.
#   tables/subtype_gene_stats.csv.gz  gene x subtype: n_cells, avg_exp (mean of expm1(data), Seurat DotPlot convention),
#                                     pct_exp (% cells with data > 0)
#   tables/markers.csv.gz             presto Wilcoxon, subtype vs all other kept cells, genes with logFC > 0
#                                     (noise genes removed), plus consistency across datasets:
#                                     n_datasets, frac_datasets_up (share of datasets where mean log-expression is
#                                     higher in the subtype than in the rest of that dataset)
#   tables/cell_counts.csv            cells per subtype
#
# Run (loads the 4.6 GB object): ./remote.sh bg -T tasks/20261124_micro_manuscript/20261125_dotplot compute \
#   'OMP_NUM_THREADS=4 Rscript tasks/20261124_micro_manuscript/20261125_dotplot/scripts/01_compute.R'

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
})
source("src/io.R")

cfg <- read_config()
tab_dir <- file.path(task_dir(), "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(cfg$obj)
meta <- readRDS(cfg$meta)
stopifnot(identical(meta$cell, colnames(obj)))
obj@meta.data <- data.frame(meta, row.names = meta$cell, check.names = FALSE)

md <- as.data.table(obj@meta.data)[, .(cell, DATASET, DISEASE = as.character(DISEASE),
                                       mg_level3 = as.character(mg_level3))]
keep <- !md$DISEASE %in% cfg$exclude_diseases & !md$mg_level3 %in% cfg$exclude_subtypes
md <- md[keep]
subtypes <- names(cfg$subtypes)
stopifnot(setequal(unique(md$mg_level3), subtypes))
cl <- factor(md$mg_level3, levels = subtypes)
cat("Cells:", length(keep), "-> kept", nrow(md), "\n")

X <- LayerData(obj, assay = cfg$assay, layer = "data")[, md$cell]
rm(obj); invisible(gc())
cat("Required genes missing from the RNA assay:", setdiff(cfg$required_genes, rownames(X)), "\n")

# ---- Per-subtype average expression and percent expressing (all genes) ----
M <- sparse.model.matrix(~ 0 + cl); colnames(M) <- subtypes
n <- colSums(M)
Xe <- X; Xe@x <- expm1(Xe@x)
avg <- as.matrix(Xe %*% M) %*% diag(1 / n)
Xb <- X; Xb@x <- rep(1, length(Xb@x))
pct <- as.matrix(Xb %*% M) %*% diag(100 / n)
colnames(avg) <- colnames(pct) <- subtypes
rm(Xe, Xb); invisible(gc())
stats <- merge(
  melt(as.data.table(avg, keep.rownames = "gene"), id.vars = "gene", variable.name = "subtype", value.name = "avg_exp"),
  melt(as.data.table(pct, keep.rownames = "gene"), id.vars = "gene", variable.name = "subtype", value.name = "pct_exp"),
  by = c("gene", "subtype"))
stats[, n_cells := n[as.character(subtype)]]
fwrite(stats[, .(gene, subtype, n_cells, avg_exp, pct_exp)], file.path(tab_dir, "subtype_gene_stats.csv.gz"))
fwrite(data.table(subtype = subtypes, n_cells = n), file.path(tab_dir, "cell_counts.csv"))

# ---- Markers: subtype vs rest (presto Wilcoxon on log-normalised data) ----
Xm <- X[setdiff(rownames(X), cfg$noise_genes), ]
mk <- as.data.table(presto::wilcoxauc(Xm, as.character(cl)))
setnames(mk, c("feature", "group"), c("gene", "subtype"))
mk <- mk[logFC > 0]

# ---- Consistency across datasets: mean log-expression in subtype vs rest, within each dataset ----
cons <- rbindlist(lapply(unique(md$DATASET), function(d) {
  idx <- which(md$DATASET == d)
  cd <- droplevels(cl[idx]); nk <- table(cd)
  ok <- names(nk)[nk >= cfg$min_cells_dataset & (length(idx) - nk) >= cfg$min_cells_dataset]
  if (!length(ok)) return(NULL)
  Md <- sparse.model.matrix(~ 0 + cd); colnames(Md) <- levels(cd)
  sums <- as.matrix(Xm[, idx] %*% Md); tot <- rowSums(sums)
  rbindlist(lapply(ok, function(k) data.table(
    gene = rownames(sums), subtype = k, DATASET = d,
    up = sums[, k] / nk[[k]] > (tot - sums[, k]) / (length(idx) - nk[[k]]))))
}))
cons <- cons[, .(n_datasets = .N, frac_datasets_up = mean(up)), by = .(gene, subtype)]
mk <- cons[mk, on = .(gene, subtype)]
setcolorder(mk, c("subtype", "gene", "avgExpr", "logFC", "auc", "pct_in", "pct_out", "pval", "padj"))
mk[, subtype := factor(subtype, subtypes)]
fwrite(mk[order(subtype, -auc)], file.path(tab_dir, "markers.csv.gz"))

print(data.table(subtype = subtypes, n_cells = n))
cat("\nMarkers with padj < 0.05, logFC > 0.25, pct_in > 10 per subtype:\n")
print(mk[padj < 0.05 & logFC > 0.25 & pct_in > 10, .N, by = subtype])
writeLines(capture.output(sessionInfo()), file.path(task_dir(), "results", "session_info.txt"))
cat("done\n")
