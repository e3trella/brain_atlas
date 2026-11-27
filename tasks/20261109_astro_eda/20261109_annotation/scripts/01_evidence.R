# 01_evidence.R: cluster similarity, pairwise DE between similar clusters, gene set scores and contamination estimate
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(Matrix) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
fw <- function(x, f) fwrite(x, file.path(out, f))
set.seed(cfg$seed); Sys.setenv(OMP_NUM_THREADS = cfg$threads); setDTthreads(cfg$threads)

obj <- readRDS(cfg$obj)
cl <- obj@meta.data[[cfg$cluster_col]]
cl <- factor(as.character(cl), levels = as.character(sort(as.integer(levels(cl)))))
X <- LayerData(obj, assay = "RNA", layer = "data")
M <- sparse.model.matrix(~ 0 + cl); colnames(M) <- levels(cl)

# 1. Cluster similarity on the variable features
hv <- VariableFeatures(obj); cat("variable features:", length(hv), "\n")
pb <- as.matrix(X[hv, ] %*% M) %*% diag(1 / colSums(M)); colnames(pb) <- levels(cl)
cc <- cor(pb)
fw(as.data.table(cc, keep.rownames = "cluster"), "cluster_correlation.csv")
saveRDS(hclust(as.dist(1 - cc), method = "average"), file.path(td, "results", "cluster_hclust.rds"))

# 2. Pairwise DE of each cluster against its most correlated clusters (each unordered pair once)
pairs <- unique(rbindlist(lapply(levels(cl), function(k) {
  nb <- names(sort(cc[k, setdiff(colnames(cc), k)], decreasing = TRUE))[seq_len(cfg$n_neighbours)]
  data.table(a = pmin(k, nb), b = pmax(k, nb))   # string order only to deduplicate
})))
fw(pairs[, r := cc[cbind(a, b)]], "pairs.csv")
pde <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  a <- pairs$a[i]; b <- pairs$b[i]; idx <- which(cl %in% c(a, b))
  r <- as.data.table(presto::wilcoxauc(X[, idx], as.character(cl[idx])))[group == a]
  r <- r[padj < cfg$pair_padj & abs(logFC) > cfg$pair_logfc]
  up <- r[logFC > 0][order(-auc)][seq_len(min(.N, cfg$pair_n_top))]
  dn <- r[logFC < 0][order(auc)][seq_len(min(.N, cfg$pair_n_top))]
  rbind(up[, higher_in := a], dn[, higher_in := b])[, `:=`(pair = paste0(a, "_vs_", b))]
}))
setnames(pde, "feature", "gene")
fw(pde[, .(pair, higher_in, gene, logFC_a_vs_b = logFC, auc_a = auc, pct_in, pct_out, padj)], "pairwise_de.csv")
rm(X); invisible(gc())

# 3. Gene set scores
gs <- lapply(cfg$gene_sets, function(g) intersect(g, rownames(obj[["RNA"]])))
miss <- lapply(names(cfg$gene_sets), function(s) setdiff(cfg$gene_sets[[s]], gs[[s]]))
cat("genes missing per set:\n"); print(setNames(miss, names(cfg$gene_sets)))
gs <- gs[lengths(gs) > 0]
obj <- AddModuleScore(obj, features = gs, name = "gs_", assay = "RNA", seed = cfg$seed)
sc <- as.data.table(obj@meta.data[, paste0("gs_", seq_along(gs))]); setnames(sc, names(gs))
sc[, `:=`(cell = colnames(obj), cluster = cl)]
fw(sc, "gene_set_scores_cells.csv.gz")
fw(sc[, lapply(.SD, mean), by = cluster, .SDcols = names(gs)][order(as.integer(as.character(cluster)))], "gene_set_mean_by_cluster.csv")

# 4. Contamination: fraction of cells per cluster above the global quantile of each non-astrocyte score
ct <- intersect(c("Neuron", "Oligo", "OPC", "Microglia", "Vascular"), names(gs))
thr <- sapply(ct, function(s) unname(quantile(sc[[s]], cfg$contam_quantile)))
con <- sc[, lapply(setNames(ct, ct), function(s) mean(.SD[[s]] > thr[[s]])), by = cluster, .SDcols = ct]
fw(con[order(as.integer(as.character(cluster)))], "contamination_frac_by_cluster.csv")
print(con)
cat("done\n")
