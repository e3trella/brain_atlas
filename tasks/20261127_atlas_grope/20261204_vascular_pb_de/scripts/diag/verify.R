# Independent checks of the pseudobulk and of the DE numbers reported for x_bc vs measured counts (printed only).
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(rhdf5); library(edgeR) })
td <- "tasks/20261127_atlas_grope/20261204_vascular_pb_de"
cfg <- yaml::read_yaml(file.path(td, "config.yaml"))
tab <- file.path(td, "results", "tables")
options(width = 250)

# ---- 1. DE counts: contrasts.csv vs recount from the DE tables ----
ct <- fread(file.path(tab, "contrasts.csv"))[status == "tested" & modality != "atac"]
x <- readRDS(file.path(tab, "de_results_rna.rds")); m <- readRDS(file.path(tab, "de_results_rna_measured.rds"))
re <- rbind(x[, .(modality = "rna", up = sum(sig & logFC > 0), down = sum(sig & logFC < 0), n_tested = .N), by = .(DATASET, DISEASE)],
            m[, .(modality = "rna_measured", up = sum(sig & logFC > 0), down = sum(sig & logFC < 0), n_tested = .N), by = .(DATASET, DISEASE)])
chk <- merge(ct[, .(modality, DATASET, DISEASE, n_disease, n_healthy, n_features, n_up, n_down)], re, by = c("modality", "DATASET", "DISEASE"))
cat("contrasts.csv matches recount:", chk[, all(n_up == up & n_down == down & n_features == n_tested)], "\n")
w <- dcast(chk, DATASET + DISEASE + n_disease + n_healthy ~ modality, value.var = c("n_up", "n_down", "n_features"))
sx <- x[sig == TRUE, .(DATASET, DISEASE, gene, dx = sign(logFC))]; sm <- m[sig == TRUE, .(DATASET, DISEASE, gene, dm = sign(logFC))]
sh <- merge(sx, sm, by = c("DATASET", "DISEASE", "gene"))
w <- merge(w, sh[, .(shared = .N, shared_same_dir = sum(dx == dm)), by = .(DATASET, DISEASE)], all.x = TRUE)
# DE genes of one count type that were not tested (filterByExpr) with the other
nt_x <- sm[!x, on = .(DATASET, DISEASE, gene), .(m_de_not_tested_in_x = .N), by = .(DATASET, DISEASE)]
nt_m <- sx[!m, on = .(DATASET, DISEASE, gene), .(x_de_not_tested_in_m = .N), by = .(DATASET, DISEASE)]
w <- merge(merge(w, nt_x, all.x = TRUE), nt_m, all.x = TRUE)
print(w[order(-(n_up_rna_measured + n_down_rna_measured))])

# ---- 2. claims on effect size and p values ----
j <- merge(x[, .(DATASET, DISEASE, gene, lx = logFC, px = PValue, sig_x = sig)], m[, .(DATASET, DISEASE, gene, lm = logFC, pm = PValue, sig_m = sig)],
           by = c("DATASET", "DISEASE", "gene"))
cat("\n== per contrast (genes tested in both): sd ratio, slope x on m, slope m on x (inverse), p < 0.05 fractions\n")
print(j[, .(n = .N, sd_ratio = round(sd(lx) / sd(lm), 2), slope_x_on_m = round(coef(lm(lx ~ lm))[2], 2),
            inv_slope_m_on_x = round(1 / coef(lm(lm ~ lx))[2], 2), r = round(cor(lx, lm), 2),
            p05_x = round(mean(px < 0.05), 4), p05_m = round(mean(pm < 0.05), 4)), by = .(DATASET, DISEASE)])
cat("\n== log2FC ratio x_bc / measured for genes DE with measured counts\n")
print(j[sig_m == TRUE, .(n = .N, median_ratio = round(median(lx / lm), 2), q25 = round(quantile(lx / lm, 0.25), 2),
                         q75 = round(quantile(lx / lm, 0.75), 2)), by = .(DATASET, DISEASE)])

# ---- 3. cell matching and pseudobulk re-read without run merging ----
ann <- fread(cfg$annotation, select = c("V1", "batch", cfg$label_col)); setnames(ann, c("cell", "batch", "label"))
ann[, cell := gsub('""', '"', cell, fixed = TRUE)]
h_m <- as.character(h5read(cfg$rna_measured, "obs/_index"))
cat("\nduplicated cell names: annotation", anyDuplicated(ann$cell), " merged_rna", anyDuplicated(h_m), "\n")
pb <- readRDS(file.path(td, "results", "pb_counts.rds")); pbm <- readRDS(file.path(td, "results", "pb_counts_measured.rds"))
tested <- unique(pb$groups[n_cells >= cfg$min_cells & DATASET %in% ct$DATASET, batch])
cat("tested-contrast samples with n_cells x_bc != measured:",
    sum(pb$groups[match(tested, batch), n_cells] != pbm$groups[match(tested, batch), n_cells_measured], na.rm = TRUE),
    " missing in measured:", sum(!tested %in% pbm$groups$batch), "\n")

reread <- function(path, rows, n_feat) {
  ip <- h5read(path, "X/indptr", bit64conversion = "double"); v <- numeric(n_feat)
  for (r in rows) { a <- ip[r]; b <- ip[r + 1]; if (b > a) {
    j <- h5read(path, "X/indices", start = a + 1, count = b - a) + 1
    v[j] <- v[j] + h5read(path, "X/data", start = a + 1, count = b - a) } }
  v
}
set.seed(1)
for (b in c(sample(pb$groups[DATASET == "Drug_RNA_NC_1" & n_cells >= 20, batch], 1),
            sample(pb$groups[DATASET == "MDD_RNA_NC" & n_cells >= 20, batch], 1))) {
  rows_all <- which(ann$label == cfg$cell_type & ann$batch == b)
  e1 <- reread(cfg$rna, rows_all, nrow(pb$rna)); e2 <- reread(cfg$atac, rows_all, nrow(pb$atac))
  e3 <- reread(cfg$rna_measured, sort(match(ann$cell[rows_all], h_m)), nrow(pbm$counts))
  cat(sprintf("%s (%d cells): x_bc rna identical %s, atac identical %s, measured identical %s\n", b, length(rows_all),
              all(e1 == pb$rna[, b]), all(e2 == pb$atac[, b]), all(e3 == pbm$counts[, b])))
}

# ---- 4. x_bc vs measured pseudobulk of the same sample: log CPM correlation (same sample vs other samples) ----
s <- intersect(tested, colnames(pbm$counts))
lx <- cpm(as.matrix(pb$rna[, s]), log = TRUE, prior.count = 2); lm_ <- cpm(as.matrix(pbm$counts[, s]), log = TRUE, prior.count = 2)
cc <- cor(lx, lm_)
cat("\nlog CPM r, same sample: median", round(median(diag(cc)), 3), " min", round(min(diag(cc)), 3),
    "; best match is the same sample for", sum(apply(cc, 1, which.max) == seq_along(s)), "of", length(s), "samples\n")

# ---- 5. is the weak same-sample match a depth effect? ----
g <- pb$groups[match(s, batch)]
keep <- rowMeans(lm_) > 5                                  # genes with log CPM > 5 in measured on average
cat("genes kept for 5:", sum(keep), "\n")
best <- apply(cc, 1, which.max)
cat("x_bc samples matched best by measured sample:", paste(head(sort(table(s[best]), decreasing = TRUE), 3), collapse = ", "),
    "(", paste(names(head(sort(table(s[best]), decreasing = TRUE), 3)), collapse = ", "), ")\n")
# within each dataset, genes centred per count type: does the sample-specific profile of x_bc match its own measured profile?
res <- rbindlist(lapply(split(seq_along(s), g$DATASET), function(ix) {
  if (length(ix) < 4) return(NULL)
  a <- lx[keep, ix] - rowMeans(lx[keep, ix]); b <- lm_[keep, ix] - rowMeans(lm_[keep, ix])
  c2 <- cor(a, b)
  data.table(DATASET = g$DATASET[ix[1]], n = length(ix), r_same = median(diag(c2)), r_other = median(c2[row(c2) != col(c2)]),
             same_is_best = sum(apply(c2, 1, which.max) == seq_along(ix)))
}))
cat("\n== within dataset, genes centred: median r same sample vs other samples; samples whose best match is themselves\n")
print(res[, .(DATASET, n, r_same = round(r_same, 2), r_other = round(r_other, 2), same_is_best)])
cat("\nsame-sample r (uncentred) vs log n_cells: Spearman", round(cor(diag(cc), log(g$n_cells), method = "spearman"), 2), "\n")
