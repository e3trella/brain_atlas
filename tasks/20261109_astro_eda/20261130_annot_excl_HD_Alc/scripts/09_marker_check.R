# 09_marker_check.R <resolution>: checks of the current labels from the pseudobulk of 08_pseudobulk.R
#  1. Tel vs Mid genes. No dataset contains both regions, so a gene counts as a region marker only if it separates the regions
#     across datasets: its mean in every dataset of one region is above its mean in every dataset of the other.
#  2. Mean expression / percent expressing of every gene in every branch cluster (input for later dot plots).
#  3. Literature marker set scores per cluster.
#  4. Merge check for similar clusters: depth and paired DE within the samples that contain both clusters.
# snATAC-only cells (RNA predicted by MIDAS) are left out of 1 and 4; 2 and 3 use all cells, as the clusters do.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(edgeR); library(limma); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
res <- commandArgs(trailingOnly = TRUE)[1]
out <- file.path(td, "results", "joint", "marker_check"); dir.create(file.path(out, "plots"), recursive = TRUE, showWarnings = FALSE)
fw <- function(x, f) fwrite(x, file.path(out, f))
prev_td <- "tasks/20261109_astro_eda/20261109_annot_by_region"

pb <- readRDS(file.path(td, "results", "joint", sprintf("pb_sample_cluster_res%s.rds", res)))
gm <- copy(pb$groups)[, rc := paste0(astro_region, "_", cluster)]
genes <- setdiff(rownames(pb$counts), cfg$noise_genes)
agg <- function(m, key) { f <- factor(key); m %*% sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dimnames = list(NULL, levels(f))) }

# Current labels: Tel draft of this task, Mid final labels of the previous task
rdl <- function(f, b) fread(f, colClasses = list(character = "cluster"))[, .(astro_region = b, cluster, level1 = final_level1, level2 = final_level2)]
lab <- rbind(rdl(file.path(td, "results", "Tel", sprintf("evidence_res%s", res), sprintf("annotation_Tel_res%s.csv", res)), "Tel"),
             rdl(file.path(prev_td, "results", "Mid", sprintf("evidence_res%s", res), sprintf("annotation_Mid_res%s.csv", res)), "Mid"))
lab[, rc := paste0(astro_region, "_", cluster)][, label := paste0(rc, " ", level2)]
stopifnot(setequal(lab$rc, unique(gm$rc)))

## 1. Tel vs Mid
rna <- gm$DATA_MODALITY != "snATAC"
sc <- agg(pb$counts[genes, rna], gm$sample[rna]); sm <- gm[rna, .(n = sum(n_cells)), by = .(sample, astro_region, DATASET)][match(colnames(sc), sample)]
keep <- sm$n >= cfg$min_cells_sample; sc <- sc[, keep]; sm <- sm[keep]
y <- calcNormFactors(DGEList(as.matrix(sc))); lcpm <- cpm(y, log = TRUE, prior.count = 1)
dsm <- sapply(split(seq_len(nrow(sm)), sm$DATASET), function(i) rowMeans(lcpm[, i, drop = FALSE]))
dreg <- unique(sm[, .(DATASET, astro_region)])[match(colnames(dsm), DATASET), astro_region]
pe <- agg(pb$n_expr[genes, rna], gm$astro_region[rna]); nc <- gm[rna, .(n = sum(n_cells)), by = astro_region]
pct <- sweep(as.matrix(pe), 2, nc[match(colnames(pe), astro_region), n], "/")
tm <- data.table(gene = genes, mean_Tel = rowMeans(dsm[, dreg == "Tel"]), mean_Mid = rowMeans(dsm[, dreg == "Mid"]),
                 min_Tel_ds = apply(dsm[, dreg == "Tel"], 1, min), max_Tel_ds = apply(dsm[, dreg == "Tel"], 1, max),
                 min_Mid_ds = apply(dsm[, dreg == "Mid"], 1, min), max_Mid_ds = apply(dsm[, dreg == "Mid"], 1, max),
                 pct_Tel = pct[, "Tel"], pct_Mid = pct[, "Mid"])
tm[, `:=`(log2FC_Mid_vs_Tel = mean_Mid - mean_Tel, gap_Mid_up = min_Mid_ds - max_Tel_ds, gap_Tel_up = min_Tel_ds - max_Mid_ds)]
tm[, region_marker := fifelse(gap_Mid_up > 0 & log2FC_Mid_vs_Tel >= 1 & pct_Mid >= 0.3, "Mid",
                      fifelse(gap_Tel_up > 0 & log2FC_Mid_vs_Tel <= -1 & pct_Tel >= 0.3, "Tel", ""))]
fw(tm[order(-abs(log2FC_Mid_vs_Tel))], "tel_vs_mid_genes.csv")
cat("datasets: Tel", sum(dreg == "Tel"), "Mid", sum(dreg == "Mid"), "; samples", ncol(lcpm), "\n")
cat("region markers (separate all datasets, |log2FC| >= 1, >= 30% of cells):\n"); print(tm[region_marker != "", .N, by = region_marker])
for (r in c("Mid", "Tel")) print(tm[region_marker == r][order(-abs(log2FC_Mid_vs_Tel))][1:40,
  .(gene, log2FC_Mid_vs_Tel = round(log2FC_Mid_vs_Tel, 2), gap = round(pmax(gap_Mid_up, gap_Tel_up), 2), pct_Tel = round(pct_Tel, 2), pct_Mid = round(pct_Mid, 2))])

## 2. Mean expression and percent expressing per branch cluster (all genes, all cells)
ce <- agg(pb$expm1_sum, gm$rc); cx <- agg(pb$n_expr, gm$rc); n <- gm[, .(n = sum(n_cells)), by = rc][match(colnames(ce), rc), n]
avg <- log1p(sweep(as.matrix(ce), 2, n, "/")); pcx <- sweep(as.matrix(cx), 2, n, "/")
saveRDS(list(avg_log1p = avg, pct = pcx, n_cells = setNames(n, colnames(ce)), labels = lab), file.path(out, "cluster_avg_pct.rds"))

## 3. Literature set scores: per gene z of avg across the clusters of one branch, averaged over the set's genes
ord <- lab[order(match(astro_region, names(cfg$branches)), match(level1, cfg$level1_order), as.integer(sub("_.*", "", cluster)))]
sets <- lapply(cfg$lit_sets, function(g) intersect(g, rownames(avg)))
miss <- setdiff(unlist(cfg$lit_sets), rownames(avg)); if (length(miss)) cat("literature genes not in the data:", miss, "\n")
ss <- rbindlist(lapply(names(cfg$branches), function(b) {
  cl <- lab[astro_region == b, rc]; z <- t(scale(t(avg[, cl, drop = FALSE]))); z[is.na(z)] <- 0
  rbindlist(lapply(names(sets), function(s) data.table(set = s, rc = cl, score = colMeans(z[sets[[s]], , drop = FALSE]))))
}))
ss <- merge(ss, lab[, .(rc, label, astro_region)], by = "rc")
fw(dcast(ss, set ~ label, value.var = "score"), "literature_set_scores.csv")
ss[, `:=`(label = factor(label, levels = ord$label), set = factor(set, levels = rev(names(sets))))]
p <- ggplot(ss, aes(label, set, fill = pmax(pmin(score, 2), -2))) + geom_tile(colour = "white") +
  scale_fill_gradient2(low = "#2166ac", mid = "grey95", high = "#b2182b", name = "mean z\n(within branch)") +
  facet_grid(~astro_region, scales = "free_x", space = "free_x") + labs(x = NULL, y = NULL,
  title = "Literature marker sets: mean z-scored expression per cluster", subtitle = "z across the clusters of one branch; clusters ordered by level1") +
  theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 60, hjust = 1), strip.background = element_blank())
ggsave(file.path(out, "plots", "literature_set_scores.png"), p, width = 16, height = 8, dpi = 150)

## 4. Merge check: pairs with r >= 0.93 (evidence correlation) or the same level2, within the branch
cor_f <- c(Tel = file.path(td, "results", "Tel", sprintf("evidence_res%s", res), "cluster_correlation.csv"),
           Mid = file.path(prev_td, "results", "Mid", sprintf("evidence_res%s", res), "cluster_correlation.csv"))
pairs <- rbindlist(lapply(names(cor_f), function(br) {
  cc <- melt(fread(cor_f[[br]], colClasses = list(character = "cluster")), id.vars = "cluster", variable.name = "b", value.name = "r")
  cc[, .(astro_region = br, a = cluster, b = as.character(b), r)][as.integer(a) < as.integer(b)]
}))
pairs <- merge(pairs, lab[, .(astro_region, a = cluster, l2a = level2)], by = c("astro_region", "a"))
pairs <- merge(pairs, lab[, .(astro_region, b = cluster, l2b = level2)], by = c("astro_region", "b"))
pairs <- pairs[r >= 0.93 | l2a == l2b]
mc <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  p <- pairs[i]; ga <- gm[rna & astro_region == p$astro_region & cluster == p$a & n_cells >= 20]
  gb <- gm[rna & astro_region == p$astro_region & cluster == p$b & n_cells >= 20]; s <- intersect(ga$sample, gb$sample)
  r <- data.table(p, samples_both = length(s), datasets_both = uniqueN(ga[sample %in% s, DATASET]))
  if (length(s) < 3) return(r)
  ga <- ga[match(s, sample)]; gb <- gb[match(s, sample)]
  r[, `:=`(depth_ratio_b_over_a = median((gb$sum_nCount_RNA / gb$n_cells) / (ga$sum_nCount_RNA / ga$n_cells)),
           frac_samples_b_deeper = mean(gb$sum_nCount_RNA / gb$n_cells > ga$sum_nCount_RNA / ga$n_cells))]
  m <- as.matrix(pb$counts[genes, c(ga$group, gb$group)]); cl <- factor(rep(c("a", "b"), each = length(s))); sp <- factor(rep(s, 2))
  y <- DGEList(m); y <- calcNormFactors(y[filterByExpr(y, group = cl), , keep.lib.sizes = FALSE])
  d <- model.matrix(~ sp + cl); fit <- eBayes(lmFit(voom(y, d), d)); tt <- as.data.table(topTable(fit, coef = "clb", n = Inf), keep.rownames = "gene")
  sig <- tt[adj.P.Val < 0.05 & abs(logFC) >= 1]
  r[, `:=`(n_de_genes = nrow(sig), n_up_in_b = sig[logFC > 0, .N], n_up_in_a = sig[logFC < 0, .N],
           top_up_in_a = paste(head(sig[logFC < 0][order(logFC), gene], 12), collapse = " "),
           top_up_in_b = paste(head(sig[logFC > 0][order(-logFC), gene], 12), collapse = " "))]
}), fill = TRUE)
fw(mc[order(astro_region, -r)], "merge_check_pairs.csv")
print(mc[order(astro_region, -r), .(astro_region, a, b, r = round(r, 3), l2a, l2b, samples_both, datasets_both,
         depth = round(depth_ratio_b_over_a, 2), n_de_genes)])
cat("done\n")
