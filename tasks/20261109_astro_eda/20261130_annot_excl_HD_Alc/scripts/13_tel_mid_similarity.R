# 13_tel_mid_similarity.R: which Tel and Mid level2 labels resemble each other.
# No sample contains both regions, and region identity genes dominate raw profiles, so each label is described by its
# within-sample log2 change against its own region's main homeostatic label (cfg$sim_ref): paired per sample, averaged
# within dataset, then across datasets. Labels are compared by the Pearson correlation of these profiles over the genes
# with |log2FC| >= sim_min_logfc in either label, and by the overlap of their top up-regulated genes.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(edgeR); library(ComplexHeatmap); library(circlize) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "final", "tel_mid_similarity"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
pb <- readRDS(file.path(td, "results", "joint", sprintf("pb_sample_cluster_res%s.rds", cfg$final_resolution)))
gl <- readRDS(file.path(td, "results", "final", "group_labels.rds"))
stopifnot(identical(gl$group, pb$groups$group))

drop <- c(cfg$noise_genes, cfg$dataset_feature_genes, grep("^MT-|^RP[SL][0-9]", rownames(pb$counts), value = TRUE))
genes <- setdiff(rownames(pb$counts), drop)

# sample x label pseudobulk counts
gl[, key := paste(sample, level2, sep = "|")]
f <- factor(gl$key)
C <- as.matrix(pb$counts[genes, ] %*% sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dimnames = list(NULL, levels(f))))
sl <- gl[, .(n_cells = sum(n_cells)), by = .(key, sample, astro_region, level1, level2, DATASET)][match(colnames(C), key)]
keep <- sl$n_cells >= cfg$sim_min_cells
C <- C[, keep]; sl <- sl[keep]
ok <- filterByExpr(C, group = sl$level2)
lc <- cpm(C[ok, ], lib.size = colSums(C), log = TRUE, prior.count = 2)
cat(sprintf("%d sample x label groups with >= %d cells; %d genes pass filterByExpr\n", ncol(C), cfg$sim_min_cells, sum(ok)))

# within-sample log2FC vs the region's reference label: mean over samples within dataset, then over datasets
D <- list(); info <- list()
for (b in names(cfg$sim_ref)) { r <- cfg$sim_ref[[b]]
  for (l in setdiff(unique(sl[astro_region == b, level2]), r)) {
    s <- intersect(sl[level2 == l, sample], sl[level2 == r, sample])
    if (!length(s)) { cat("no paired sample for", l, "\n"); next }
    d <- lc[, paste(s, l, sep = "|"), drop = FALSE] - lc[, paste(s, r, sep = "|"), drop = FALSE]
    ds <- sl[match(paste(s, l, sep = "|"), key), DATASET]
    dm <- sapply(split(seq_along(s), ds), function(j) rowMeans(d[, j, drop = FALSE]))
    D[[l]] <- rowMeans(matrix(dm, nrow = nrow(d)))
    info[[l]] <- data.table(astro_region = b, level2 = l, level1 = sl[level2 == l, level1][1],
                            n_samples = length(s), n_datasets = length(unique(ds)))
  }
}
D <- do.call(cbind, D); rownames(D) <- rownames(lc); info <- rbindlist(info)
saveRDS(list(log2fc = D, info = info), file.path(out, "label_log2fc_vs_ref.rds"))

# pairwise similarity
labs <- colnames(D); thr <- cfg$sim_min_logfc
tops <- lapply(setNames(labs, labs), function(l) { x <- sort(D[, l], decreasing = TRUE); head(names(x)[x >= 0.5], cfg$sim_top_n) })
pr <- CJ(a = labs, b = labs)[a != b]
pr[, c("r", "n_genes", "n_shared_top", "shared_top") := {
  g <- abs(D[, a]) >= thr | abs(D[, b]) >= thr
  sh <- intersect(tops[[a]], tops[[b]]); sh <- sh[order(-(D[sh, a] + D[sh, b]))]
  list(cor(D[g, a], D[g, b]), sum(g), length(sh), paste(head(sh, 12), collapse = ","))
}, by = .(a, b)]
pr <- merge(pr, info[, .(a = level2, region_a = astro_region, n_ds_a = n_datasets)], by = "a")
pr <- merge(pr, info[, .(b = level2, region_b = astro_region, n_ds_b = n_datasets)], by = "b")
fwrite(pr[order(a, -r)], file.path(out, "label_pair_similarity.csv"))

options(width = 250)
cat("\nLabels (paired samples / datasets vs reference):\n"); print(info)
x <- pr[region_a != region_b][order(a, -r)][, head(.SD, 3), by = a]
cat("\nBest cross-region matches per label (r, n genes, shared top genes):\n")
for (l in unique(x$a)) { t <- x[a == l]; w <- pr[a == l & region_b == region_a][order(-r)][1]
  cat(sprintf("\n%s  [best same-region: %s r=%.2f]\n", l, w$b, w$r))
  cat(t[, sprintf("   %-34s r=%5.2f  genes=%4d  shared %2d/%d: %s", b, r, n_genes, n_shared_top, cfg$sim_top_n, shared_top)], sep = "\n") }

# region shift: change of Tel-vs-Mid identity genes (09_marker_check.R) against the own-region reference.
# shift = mean log2FC of Tel genes - mean log2FC of Mid genes; > 0 moves toward Tel. frac_gap divides it by the same
# quantity for the Tel-Mid difference itself (mean gap of Tel genes + mean gap of Mid genes; 1 = full switch).
rg <- fread(file.path(td, "results", "joint", "marker_check", "tel_vs_mid_genes.csv"))[region_marker %in% c("Tel", "Mid") & gene %in% rownames(D)]
gap <- rg[, sum(tapply(abs(log2FC_Mid_vs_Tel), region_marker, mean))]
# Mid identity genes most raised in each Tel label and Tel identity genes most raised in each Mid label
for (l in info$level2) { o <- if (info[level2 == l, astro_region] == "Tel") "Mid" else "Tel"; x <- sort(D[rg[region_marker == o, gene], l], decreasing = TRUE)
  cat(sprintf("%s: %s identity genes up: %s\n", l, o, paste(sprintf("%s %.1f", names(x), x)[x >= 1][1:min(12, sum(x >= 1))], collapse = ", "))) }
shift <- info[, .(astro_region, level2, n_datasets,
  tel_genes = colMeans(D[rg[region_marker == "Tel", gene], level2, drop = FALSE]),
  mid_genes = colMeans(D[rg[region_marker == "Mid", gene], level2, drop = FALSE]))][, shift := tel_genes - mid_genes][, frac_gap := shift / gap]
fwrite(shift, file.path(out, "region_shift.csv"))
cat(sprintf("\nRegion shift (%d Tel / %d Mid identity genes; mean Tel-Mid gap %.2f log2):\n", rg[region_marker == "Tel", .N], rg[region_marker == "Mid", .N], gap))
print(shift[order(astro_region, -shift)], digits = 2)

# heatmap of the Tel x Mid block
ord <- function(b) { v <- sapply(cfg$final_labels[[b]], `[`, 2); unique(v[v %in% info[astro_region == b, level2]]) }
M <- dcast(pr[region_a == "Tel" & region_b == "Mid"], a ~ b, value.var = "r")
M <- as.matrix(M[, -1], rownames = M$a)[ord("Tel"), ord("Mid")]
lv1 <- setNames(info$level1, info$level2)
pal <- setNames(c("#4C72B0", "#DD8452", "#C44E52", "#8172B3", "#55A868", "#937860"), cfg$level1_order)
ht <- Heatmap(M, name = "r", col = colorRamp2(c(-0.6, 0, 0.6), c("#2166AC", "white", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = FALSE, row_names_side = "left", column_names_rot = 45,
  left_annotation = rowAnnotation(level1 = lv1[rownames(M)], col = list(level1 = pal), show_annotation_name = FALSE),
  top_annotation = HeatmapAnnotation(level1 = lv1[colnames(M)], col = list(level1 = pal), show_legend = FALSE, show_annotation_name = FALSE),
  cell_fun = function(j, i, x, y, w, h, fill) grid.text(sprintf("%.2f", M[i, j]), x, y, gp = gpar(fontsize = 8)),
  column_title = "log2FC vs own-region homeostatic label: Pearson r between Tel (rows) and Mid (columns) labels")
png(file.path(out, "tel_mid_similarity_heatmap.png"), width = 11, height = 7, units = "in", res = 200); draw(ht); invisible(dev.off())
pdf(file.path(out, "tel_mid_similarity_heatmap.pdf"), width = 11, height = 7); draw(ht); invisible(dev.off())
