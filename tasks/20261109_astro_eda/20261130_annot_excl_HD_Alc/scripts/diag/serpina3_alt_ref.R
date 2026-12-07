# diag/serpina3_alt_ref.R: Tel_Reactive_NonTelLike_SERPINA3 has no sample with >= sim_min_cells of both it and Tel_Homeo_GRM3
# (94% of it is sample NIH03, which has 1 Tel_Homeo_GRM3 cell), so 13_tel_mid_similarity.R cannot place it. Here every label is
# compared against its region's main GFAP-high label instead (Tel_GFAPhigh_CD44 / Mid_GFAPhigh_CPAMD8, r 0.76 between them in
# 13_tel_mid_similarity.R), which NIH03 has (163 cells). Same paired log2FC and correlation as 13_tel_mid_similarity.R.
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(edgeR) })
td <- "tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc"; cfg <- yaml::read_yaml(file.path(td, "config.yaml"))
pb <- readRDS(file.path(td, "results", "joint", sprintf("pb_sample_cluster_res%s.rds", cfg$final_resolution)))
gl <- readRDS(file.path(td, "results", "final", "group_labels.rds")); stopifnot(identical(gl$group, pb$groups$group))
drop <- c(cfg$noise_genes, cfg$dataset_feature_genes, grep("^MT-|^RP[SL][0-9]", rownames(pb$counts), value = TRUE))
genes <- setdiff(rownames(pb$counts), drop)
gl[, key := paste(sample, level2, sep = "|")]; f <- factor(gl$key)
C <- as.matrix(pb$counts[genes, ] %*% sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dimnames = list(NULL, levels(f))))
sl <- gl[, .(n_cells = sum(n_cells)), by = .(key, sample, astro_region, level2, DATASET)][match(colnames(C), key)]
keep <- sl$n_cells >= cfg$sim_min_cells; C <- C[, keep]; sl <- sl[keep]
lc <- cpm(C[filterByExpr(C, group = sl$level2), ], lib.size = colSums(C), log = TRUE, prior.count = 2)

ref <- list(Tel = "Tel_GFAPhigh_CD44", Mid = "Mid_GFAPhigh_CPAMD8")
D <- list(); info <- list()
for (b in names(ref)) for (l in setdiff(unique(sl[astro_region == b, level2]), ref[[b]])) {
  s <- intersect(sl[level2 == l, sample], sl[level2 == ref[[b]], sample]); if (!length(s)) next
  d <- lc[, paste(s, l, sep = "|"), drop = FALSE] - lc[, paste(s, ref[[b]], sep = "|"), drop = FALSE]
  ds <- sl[match(paste(s, l, sep = "|"), key), DATASET]
  D[[l]] <- rowMeans(matrix(sapply(split(seq_along(s), ds), function(j) rowMeans(d[, j, drop = FALSE])), nrow = nrow(d)))
  info[[l]] <- data.table(level2 = l, samples = paste(s, collapse = ","), n_datasets = length(unique(ds)))
}
D <- do.call(cbind, D); rownames(D) <- rownames(lc); info <- rbindlist(info)
q <- "Tel_Reactive_NonTelLike_SERPINA3"; cat("paired samples for", q, ":", info[level2 == q, samples], "\n")
top <- function(l) { x <- sort(D[, l], decreasing = TRUE); head(names(x)[x >= 0.5], cfg$sim_top_n) }
r <- rbindlist(lapply(setdiff(colnames(D), q), function(l) { g <- abs(D[, q]) >= cfg$sim_min_logfc | abs(D[, l]) >= cfg$sim_min_logfc
  sh <- intersect(top(q), top(l)); sh <- sh[order(-(D[sh, q] + D[sh, l]))]
  data.table(label = l, r = cor(D[g, q], D[g, l]), n_genes = sum(g), n_shared = length(sh), shared = paste(head(sh, 12), collapse = ",")) }))
options(width = 250); cat("\nSimilarity of", q, "(log2FC vs GFAP-high reference):\n"); print(r[order(-r)], digits = 2)
pc <- function(a, b) { g <- abs(D[, a]) >= cfg$sim_min_logfc | abs(D[, b]) >= cfg$sim_min_logfc; cor(D[g, a], D[g, b]) }
cat(sprintf("\nWith this reference: Tel_Reactive_HGF vs Mid_Reactive_SERPINA3 r = %.2f; Tel_Reactive_HGF vs Mid_Reactive_CRYAB r = %.2f\n",
            pc("Tel_Reactive_HGF", "Mid_Reactive_SERPINA3"), pc("Tel_Reactive_HGF", "Mid_Reactive_CRYAB")))
cat("\nTop up genes of", q, "vs Tel_GFAPhigh_CD44 in NIH03:\n"); x <- sort(D[, q], decreasing = TRUE)[1:30]; cat(sprintf("%s %.1f", names(x), x), sep = ", ")

# reactive genes shared by Tel_Reactive_HGF and Mid_Reactive_SERPINA3 (13_tel_mid_similarity.R): log2FC vs GFAP-high reference,
# and percent of cells in the label (label_avg_pct_<branch>.rds)
rx <- intersect(c("SERPINA3", "CHI3L1", "CCL2", "GBP2", "SOCS3", "C3", "OSMR", "CD44", "GFAP", "VIM", "TNC", "CRYAB", "HSPB1", "MT1G"), rownames(D))
pct <- do.call(cbind, lapply(names(cfg$branches), function(b) readRDS(file.path(td, "results", "final", sprintf("label_avg_pct_%s.rds", b)))$pct))
lab <- c(q, "Tel_Reactive_HGF", "Mid_Reactive_SERPINA3")
cat("\n\nReactive genes, log2FC vs GFAP-high reference:\n"); print(round(D[rx, lab], 1))
cat("\nReactive genes, % of cells in label:\n"); print(round(100 * pct[rx, c(lab, "Tel_GFAPhigh_CD44", "Mid_GFAPhigh_CPAMD8")]))

# region identity of NIH03 groups: logCPM of positional genes, next to the median of all other Tel and Mid sample x label groups
pos <- intersect(c("FOXG1", "LHX2", "EMX2", "WIF1", "RERG", "ITPRID1", "LGR6", "TSHZ2", "LUZP2", "SLC6A11", "KCNJ16"), rownames(lc))
cat("\n\nPositional genes, logCPM:\n")
print(round(cbind(lc[pos, sl$sample == "NIH03", drop = FALSE],
  Tel_median = apply(lc[pos, sl$astro_region == "Tel" & sl$sample != "NIH03"], 1, median),
  Mid_median = apply(lc[pos, sl$astro_region == "Mid"], 1, median)), 1))
