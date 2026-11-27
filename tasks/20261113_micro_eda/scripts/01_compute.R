# 01_compute.R: compute all tables for the exploratory analysis of the microglia / immune WNN object.
# Metadata come from cfg$meta, not from obj@meta.data. Writes small files to results/ so that 02_plots.R
# never has to load the full object.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(data.table); library(Matrix)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(cfg$seed)
Sys.setenv(OMP_NUM_THREADS = cfg$threads); setDTthreads(cfg$threads)
fw <- function(x, f) fwrite(x, file.path(out, f))

obj <- readRDS(cfg$obj)
md <- as.data.table(readRDS(cfg$meta))
stopifnot(!anyDuplicated(md$cell), setequal(md$cell, colnames(obj)))
md <- md[match(colnames(obj), cell)]
md[, cluster := factor(get(cfg$cluster_col), levels = sort(as.integer(unique(as.character(get(cfg$cluster_col))))))]
md[, sample := get(cfg$sample_col)]
cl <- md$cluster; rg <- cfg$region_col
cat("cells:", nrow(md), "| clusters:", nlevels(cl), "\n")

# 1. Metadata + all 2-D embeddings for plotting
emb <- do.call(cbind, lapply(Reductions(obj), function(r) {
  e <- Embeddings(obj, r); if (ncol(e) != 2) return(NULL)
  colnames(e) <- paste0(r, "_", 1:2); e
}))
cm <- cbind(md, emb[md$cell, ])
saveRDS(cm, file.path(td, "results", "cell_meta.rds"))

# 2. QC per cluster
qc <- md[, .(n_cells = .N, n_samples = uniqueN(sample), n_datasets = uniqueN(DATASET),
             med_nCount_RNA = median(nCount_RNA), med_nFeature_RNA = median(as.numeric(nFeature_RNA)),
             med_nCount_ATAC = median(nCount_ATAC), mean_RNA_weight = mean(RNA.weight)),
         by = cluster][order(cluster)]
# Dataset concentration: largest dataset share and normalised Shannon entropy over datasets
dd <- md[, .N, by = .(cluster, DATASET)][, p := N / sum(N), by = cluster]
ent <- dd[, .(top_dataset = DATASET[which.max(p)], top_dataset_frac = max(p),
              dataset_entropy = -sum(p * log(p)) / log(uniqueN(md$DATASET))), by = cluster]
qc <- merge(qc, ent, by = "cluster")
qc <- merge(qc, unique(md[, .(cluster, mg_level3)]), by = "cluster")
fw(qc, "qc_by_cluster.csv"); print(qc)

# 3. Composition: counts and within-cluster fractions for each grouping column
comp <- rbindlist(lapply(cfg$group_cols, function(g) {
  x <- md[, .N, by = .(cluster, level = as.character(get(g)))]
  x[, `:=`(frac_in_cluster = N / sum(N)), by = cluster][, frac_of_level := N / sum(N), by = level][, column := g][]
}))
fw(comp, "composition_long.csv")

# Per-sample cluster proportions (samples with their covariates)
ps <- md[, .N, by = .(sample, cluster)]
ps <- ps[CJ(sample = unique(md$sample), cluster = levels(cl)), on = .(sample, cluster)][is.na(N), N := 0]
ps[, `:=`(n_sample = sum(N), prop = N / sum(N)), by = sample]
cov <- unique(md[, c("sample", "DATASET", "DISEASE", "DATA_MODALITY", rg, "Gender", "AGE", "AGE_GROUP"), with = FALSE])
stopifnot(!anyDuplicated(cov$sample))   # one value of each covariate per sample
ps <- merge(ps, cov, by = "sample")
fw(ps, "sample_cluster_prop.csv")

# 4. RNA markers (presto wilcoxon, cluster vs rest, log-normalised data)
X <- LayerData(obj, assay = "RNA", layer = "data")[, md$cell]
mk <- as.data.table(presto::wilcoxauc(X, cl))
setnames(mk, c("feature", "group"), c("gene", "cluster"))
mk <- mk[padj < cfg$marker_padj & logFC > cfg$marker_logfc & pct_in / 100 > cfg$marker_min_pct][order(as.integer(cluster), -auc)]
fw(mk, "rna_markers.csv")
top <- mk[, head(.SD, cfg$n_top_markers), by = cluster]
cat("markers per cluster:\n"); print(mk[, .N, by = cluster])

# 4b. Consistency of top markers within datasets: for each dataset with enough cells in and outside the cluster,
#     difference of mean log-expression (cluster - rest); report fraction of datasets with a positive difference
genes <- unique(top$gene); Xg <- X[genes, , drop = FALSE]
cons <- rbindlist(lapply(unique(md$DATASET), function(d) {
  idx <- which(md$DATASET == d); cd <- droplevels(cl[idx])
  nk <- table(cd); ok <- names(nk)[nk >= cfg$min_cells_dataset_cluster & (length(idx) - nk) >= cfg$min_cells_dataset_cluster]
  if (!length(ok)) return(NULL)
  M <- sparse.model.matrix(~ 0 + cd); colnames(M) <- levels(cd)
  sums <- as.matrix(Xg[, idx] %*% M); tot <- rowSums(sums)
  rbindlist(lapply(ok, function(k) {
    g <- top[cluster == k, gene]
    data.table(DATASET = d, cluster = k, gene = g,
               diff = sums[g, k] / nk[[k]] - (tot[g] - sums[g, k]) / (length(idx) - nk[[k]]))
  }))
}))
cons_s <- cons[, .(n_datasets = .N, frac_pos = mean(diff > 0), median_diff = median(diff)), by = .(cluster, gene)]
top_c <- merge(top, cons_s, by = c("cluster", "gene"), all.x = TRUE)[order(as.integer(cluster), -auc)]
fw(top_c, "rna_top_markers_dataset_consistency.csv")
fw(cons, "rna_top_markers_by_dataset.csv")

# 5. Canonical genes + top 5 markers: mean expression (Seurat DotPlot convention) and percent expressing per cluster
can <- rbindlist(lapply(names(cfg$canonical_genes), function(s) data.table(set = s, gene = cfg$canonical_genes[[s]])))
cat("canonical genes missing from RNA assay:", setdiff(can$gene, rownames(X)), "\n")
can <- can[gene %in% rownames(X)]
dot_genes <- unique(c(can$gene, top_c[, head(gene, 5), by = cluster]$V1))
M <- sparse.model.matrix(~ 0 + cl); colnames(M) <- levels(cl); n <- colSums(M)
Xd <- X[dot_genes, ]
avg <- as.matrix(expm1(Xd) %*% M) %*% diag(1 / n); pct <- as.matrix((Xd > 0) %*% M) %*% diag(1 / n)
colnames(avg) <- colnames(pct) <- levels(cl)
dot <- merge(melt(as.data.table(avg, keep.rownames = "gene"), id.vars = "gene", variable.name = "cluster", value.name = "avg_exp"),
             melt(as.data.table(pct, keep.rownames = "gene"), id.vars = "gene", variable.name = "cluster", value.name = "pct_exp"),
             by = c("gene", "cluster"))
fw(dot, "dot_expression.csv"); fw(can, "canonical_genes.csv")
rm(X, Xg, Xd); invisible(gc())

# 6. ATAC: fraction of cells with each peak open, per cluster; rank peaks per cluster by pct_in - pct_out
A <- LayerData(obj, assay = "ATAC", layer = "counts")[, md$cell]
cat("ATAC values:", paste(head(sort(unique(A@x)), 5), collapse = ","), "\n")
A@x[] <- 1
op <- as.matrix(A %*% M); tot <- rowSums(op); N <- ncol(A)
annot <- Annotation(obj[["ATAC"]]); cat("annotation seqlevels:", head(GenomeInfoDb::seqlevels(annot), 3), "\n")
if (!any(grepl("^chr", GenomeInfoDb::seqlevels(annot)))) GenomeInfoDb::seqlevelsStyle(annot) <- "UCSC"
da <- rbindlist(lapply(levels(cl), function(k) {
  pin <- op[, k] / n[[k]]; pout <- (tot - op[, k]) / (N - n[[k]])
  data.table(cluster = k, peak = rownames(op), pct_in = pin, pct_out = pout, diff = pin - pout,
             log2fc = log2((pin + 1e-3) / (pout + 1e-3)))[pct_in > cfg$da_min_pct][order(-diff)][1:min(.N, cfg$n_top_peaks)]
}))
up <- unique(da$peak)
cf <- as.data.table(ClosestFeature(obj[["ATAC"]], regions = up, annotation = annot))
da <- merge(da, cf[, .(peak = query_region, closest_gene = gene_name, gene_biotype, distance)], by = "peak", all.x = TRUE)
fw(da[order(as.integer(cluster), -diff)], "atac_top_peaks.csv")
fw(data.table(cluster = levels(cl), n_cells = n), "cluster_sizes.csv")

# 7. Peaks open in cluster near each cluster's top RNA markers (RNA-ATAC agreement): count of top peaks whose closest
#    gene is among the cluster's top RNA markers
agree <- merge(da[, .(cluster, closest_gene)], top_c[, .(closest_gene = gene, rank = seq_len(.N)), by = cluster],
               by = c("cluster", "closest_gene"))
fw(agree[, .(n_peaks = .N, best_rank = min(rank)), by = .(cluster, closest_gene)][order(as.integer(cluster), best_rank)], "atac_peaks_near_rna_markers.csv")

writeLines(capture.output(sessionInfo()), file.path(td, "results", "session_info.txt"))
cat("done\n")
