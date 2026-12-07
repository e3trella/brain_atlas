# 03_evidence_branch.R <Tel|Mid> <resolution> [merged]: evidence for annotating the branch clusters at one resolution;
# with "merged", clusters are merged by branch_merge in config.yaml and outputs go to evidence_res<res>_merged
# (as ../20261109_annot_by_region/scripts/04_evidence_branch.R; markers carry a noise_gene flag)
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(Matrix) })
cfg <- read_config(); td <- task_dir()
a <- commandArgs(trailingOnly = TRUE); b <- a[1]; res <- a[2]; merged <- identical(a[3], "merged")
ci <- function(x) as.integer(sub("_.*", "", as.character(x)))  # merged ids such as 0_1_4_6 sort by their first number
ccol <- paste0("wsnn_res.", res)
out <- file.path(td, "results", b, paste0("evidence_res", res, if (merged) "_merged")); dir.create(out, recursive = TRUE, showWarnings = FALSE)
fw <- function(x, f) fwrite(x, file.path(out, f))
set.seed(cfg$seed); Sys.setenv(OMP_NUM_THREADS = cfg$threads_wnn); setDTthreads(cfg$threads_wnn)

obj <- readRDS(file.path(td, "results", b, paste0("astro_", b, "_wnn.rds")))
if (!ccol %in% colnames(obj@meta.data)) stop("no column ", ccol)
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
md[, cl0 := as.character(get(ccol))]
mg <- unlist(cfg$branch_merge[[b]])
if (merged && length(mg)) md[cl0 %in% names(mg), cl0 := mg[cl0]]
lv <- unique(md$cl0); lv <- lv[order(ci(lv))]
md[, cluster := factor(cl0, levels = lv)][, sample := batch]
cl <- md$cluster
M <- sparse.model.matrix(~ 0 + cl); colnames(M) <- lv; n <- colSums(M)
cat(b, "res", res, ":", ncol(obj), "cells,", length(lv), "clusters\n")

# 1. QC, dataset concentration and previous labels per cluster
dd <- md[, .N, by = .(cluster, DATASET)][, p := N / sum(N), by = cluster]
pl <- md[, .N, by = .(cluster, prev_level2)][, p := N / sum(N), by = cluster][order(cluster, -p)]
qc <- Reduce(function(x, y) merge(x, y, by = "cluster"), list(
  md[, .(n_cells = .N, n_samples = uniqueN(sample), n_datasets = uniqueN(DATASET),
         med_nCount_RNA = median(as.numeric(nCount_RNA)), med_nFeature_RNA = median(as.numeric(nFeature_RNA)),
         med_nCount_ATAC = median(as.numeric(nCount_ATAC)), mean_RNA_weight = mean(RNA.weight)), by = cluster],
  dd[, .(top_dataset = DATASET[which.max(p)], top_dataset_frac = max(p)), by = cluster],
  pl[, .(prev_level2_1 = prev_level2[1], prev_frac_1 = p[1], prev_level2_2 = prev_level2[2], prev_frac_2 = p[2]), by = cluster]))
qc[, single_dataset := top_dataset_frac > cfg$single_dataset_frac]
fw(qc[order(cluster)], "qc_by_cluster.csv"); print(qc[order(cluster)])

# 2. Composition and per-sample proportions
comp <- rbindlist(lapply(cfg$group_cols, function(g) {
  md[, .N, by = .(cluster, level = as.character(get(g)))][, frac_in_cluster := N / sum(N), by = cluster][, column := g][]
}))
fw(comp, "composition_long.csv")
ps <- md[, .N, by = .(sample, cluster)]
ps <- ps[CJ(sample = unique(md$sample), cluster = lv), on = .(sample, cluster)][is.na(N), N := 0]
ps[, `:=`(n_sample = sum(N), prop = N / sum(N)), by = sample]
ps <- merge(ps, unique(md[, .(sample, DATASET, DISEASE)]), by = "sample")
fw(ps, "sample_cluster_prop.csv")
# share of each sample's astrocytes in its largest cluster, and the largest sample's share of each cluster
fw(ps[N > 0][order(cluster, -N)][, .(top_sample = sample[1], top_sample_frac_of_cluster = N[1] / sum(N),
                                     frac_of_sample_astro = prop[1]), by = cluster], "top_sample_by_cluster.csv")

# 3. Disease vs Healthy within dataset (per-sample proportions, Wilcoxon, uncorrected, exploratory)
pp <- ps[n_sample >= cfg$min_cells_sample]
grp <- unique(pp[, .(sample, DATASET, DISEASE)])[, .N, by = .(DATASET, DISEASE)]
ok <- merge(grp[DISEASE != "Healthy" & N >= cfg$min_samples_group],
            grp[DISEASE == "Healthy" & N >= cfg$min_samples_group, .(DATASET, n_healthy = N)], by = "DATASET")
dw <- rbindlist(lapply(seq_len(nrow(ok)), function(i) {
  d <- ok$DATASET[i]; dis <- ok$DISEASE[i]
  pp[DATASET == d & DISEASE %in% c(dis, "Healthy"),
     .(DATASET = d, DISEASE = dis, n_disease = ok$N[i], n_healthy = ok$n_healthy[i],
       mean_prop_disease = mean(prop[DISEASE == dis]), mean_prop_healthy = mean(prop[DISEASE == "Healthy"]),
       n_samples_with_cluster_disease = sum(N[DISEASE == dis] > 0), n_samples_with_cluster_healthy = sum(N[DISEASE == "Healthy"] > 0),
       p_wilcox = suppressWarnings(wilcox.test(prop[DISEASE == dis], prop[DISEASE == "Healthy"])$p.value)), by = cluster]
}))
dw[, log2_ratio := log2((mean_prop_disease + 1e-3) / (mean_prop_healthy + 1e-3))]
fw(dw[order(DATASET, DISEASE, ci(cluster))], "disease_vs_healthy_within_dataset.csv")

# 4. RNA markers (cluster vs rest) and their consistency within datasets
X <- LayerData(obj, assay = "RNA", layer = "data")[, md$cell]
mk <- as.data.table(presto::wilcoxauc(X, cl)); setnames(mk, c("feature", "group"), c("gene", "cluster"))
mk <- mk[padj < cfg$marker_padj & logFC > cfg$marker_logfc & pct_in / 100 > cfg$marker_min_pct][order(ci(cluster), -auc)]
mk[, noise_gene := gene %in% cfg$noise_genes]
fw(mk, "rna_markers.csv")
top <- mk[noise_gene == FALSE, head(.SD, cfg$n_top_markers), by = cluster]
Xg <- X[unique(top$gene), , drop = FALSE]
cons <- rbindlist(lapply(unique(md$DATASET), function(d) {
  idx <- which(md$DATASET == d); cd <- droplevels(cl[idx]); nk <- table(cd)
  okk <- names(nk)[nk >= cfg$min_cells_dataset_cluster & (length(idx) - nk) >= cfg$min_cells_dataset_cluster]
  if (!length(okk)) return(NULL)
  Md <- sparse.model.matrix(~ 0 + cd); colnames(Md) <- levels(cd)
  s <- as.matrix(Xg[, idx] %*% Md); tot <- rowSums(s)
  rbindlist(lapply(okk, function(k) { g <- top[cluster == k, gene]
    data.table(DATASET = d, cluster = k, gene = g, diff = s[g, k] / nk[[k]] - (tot[g] - s[g, k]) / (length(idx) - nk[[k]])) }))
}))
cs <- cons[, .(n_datasets = .N, frac_pos = mean(diff > 0)), by = .(cluster, gene)]
fw(merge(top, cs, by = c("cluster", "gene"), all.x = TRUE)[order(ci(cluster), -auc)], "rna_top_markers_dataset_consistency.csv")

# 5. Similar clusters (variable features) and pairwise DE against the most similar clusters
hv <- VariableFeatures(obj)
pb <- as.matrix(X[hv, ] %*% M) %*% diag(1 / n); colnames(pb) <- lv
cc <- cor(pb)
fw(as.data.table(cc, keep.rownames = "cluster"), "cluster_correlation.csv")
saveRDS(hclust(as.dist(1 - cc), method = "average"), file.path(out, "cluster_hclust.rds"))
pairs <- unique(rbindlist(lapply(lv, function(k) {
  nb <- names(sort(cc[k, setdiff(lv, k)], decreasing = TRUE))[seq_len(min(cfg$n_neighbours, length(lv) - 1))]
  data.table(a = pmin(k, nb), b = pmax(k, nb)) })))
pairs[, r := cc[cbind(a, b)]]
pde <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  x <- pairs$a[i]; y <- pairs$b[i]; idx <- which(cl %in% c(x, y))
  r <- as.data.table(presto::wilcoxauc(X[, idx], as.character(cl[idx])))[group == x & padj < cfg$marker_padj & abs(logFC) > cfg$marker_logfc]
  rbind(r[logFC > 0][order(-auc)][seq_len(min(.N, cfg$pair_n_top))][, higher_in := x],
        r[logFC < 0][order(auc)][seq_len(min(.N, cfg$pair_n_top))][, higher_in := y])[, `:=`(pair = paste0(x, "_vs_", y), r = pairs$r[i])]
}))
fw(pde[, .(pair, r, higher_in, gene = feature, logFC_a_vs_b = logFC, auc_a = auc, pct_in, pct_out, padj)], "pairwise_de.csv")

# 6. Mean expression and percent expressing per cluster: gene set genes and top 5 markers
dot_genes <- unique(c(intersect(unlist(cfg$gene_sets), rownames(X)), top[, .(gene = head(gene, 5)), by = cluster]$gene))
Xd <- X[dot_genes, ]
avg <- as.matrix(expm1(Xd) %*% M) %*% diag(1 / n); pct <- as.matrix((Xd > 0) %*% M) %*% diag(1 / n)
colnames(avg) <- colnames(pct) <- lv
fw(merge(melt(as.data.table(avg, keep.rownames = "gene"), id.vars = "gene", variable.name = "cluster", value.name = "avg_exp"),
         melt(as.data.table(pct, keep.rownames = "gene"), id.vars = "gene", variable.name = "cluster", value.name = "pct_exp"),
         by = c("gene", "cluster")), "dot_expression.csv")
rm(X, Xg, Xd); invisible(gc())

# 7. Gene set scores and contamination (fraction of cells above the branch-wide quantile)
gs <- lapply(cfg$gene_sets, function(g) intersect(g, rownames(obj[["RNA"]]))); gs <- gs[lengths(gs) > 0]
obj <- AddModuleScore(obj, features = gs, name = "gs_", assay = "RNA", seed = cfg$seed)
sc <- as.data.table(obj@meta.data[md$cell, paste0("gs_", seq_along(gs))]); setnames(sc, names(gs))
sc[, `:=`(cell = md$cell, cluster = cl)]
fw(sc, "gene_set_scores_cells.csv.gz")
fw(sc[, lapply(.SD, mean), by = cluster, .SDcols = names(gs)][order(ci(cluster))], "gene_set_mean_by_cluster.csv")
ct <- intersect(c("Neuron", "Oligo", "OPC", "Microglia", "Vascular"), names(gs))
thr <- sapply(ct, function(s) unname(quantile(sc[[s]], cfg$contam_quantile)))
con <- sc[, lapply(setNames(ct, ct), function(s) mean(.SD[[s]] > thr[[s]])), by = cluster, .SDcols = ct]
fw(con[order(ci(cluster))], "contamination_frac_by_cluster.csv")
cat("done\n")
