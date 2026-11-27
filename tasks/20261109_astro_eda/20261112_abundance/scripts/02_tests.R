# 02_tests.R: differential abundance of astrocyte labels between diseases and between regions.
# Method: per-sample proportions, logit transform, limma linear model with empirical Bayes (the propeller approach).
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(limma) })
cfg <- read_config(); td <- task_dir(); setDTthreads(cfg$threads)
tb <- file.path(td, "results", "tables")
sm <- readRDS(file.path(tb, "sample_meta.rds")); cnt <- readRDS(file.path(tb, "sample_label_counts.rds"))
ok <- sm[n_cells >= cfg$min_cells_sample]

# s: sample table with logical column grp (TRUE = group of interest). block: column whose levels are compared within;
# blocks without both groups are dropped. Returns one row per tested label, or NULL if the contrast cannot be tested.
fit_contrast <- function(s, lc, block = NULL, covars = NULL) {
  s <- copy(s)
  if (!is.null(block)) {
    s[, blk := get(block)]
    s <- s[blk %in% s[, .(a = sum(grp), b = sum(!grp)), by = blk][a > 0 & b > 0, blk]]
  }
  if (sum(s$grp) < cfg$min_samples_group || sum(!s$grp) < cfg$min_samples_group) return(NULL)
  terms <- c("grp", if (!is.null(block) && uniqueN(s$blk) > 1) "blk", covars[vapply(covars, function(v) uniqueN(s[[v]]) > 1, TRUE)])
  X <- model.matrix(reformulate(terms), s)
  if (qr(X)$rank < ncol(X)) return(NULL)
  Y <- as.matrix(dcast(cnt[label_col == lc & sample %in% s$sample], label ~ sample, value.var = "N", fill = 0), rownames = "label")
  Y <- Y[rowSums(Y) > 0, s$sample, drop = FALSE]
  keep <- rowSums(Y >= cfg$min_cells_label) >= cfg$min_samples_label
  if (sum(keep) < 2) return(NULL)
  P <- t(t(Y + 0.5) / colSums(Y + 0.5))                       # proportions over all labels, 0.5 added to avoid logit(0)
  tt <- topTable(eBayes(lmFit(qlogis(P[keep, , drop = FALSE]), X)), coef = "grpTRUE", number = Inf, sort.by = "none")
  pr <- t(t(Y) / colSums(Y))[keep, , drop = FALSE]
  data.table(label = rownames(tt), n_group = sum(s$grp), n_other = sum(!s$grp), n_blocks = if (is.null(block)) NA_integer_ else uniqueN(s$blk),
             mean_prop_group = rowMeans(pr[, s$grp, drop = FALSE]), mean_prop_other = rowMeans(pr[, !s$grp, drop = FALSE]),
             log2_OR = tt$logFC / log(2), t = tt$t, p = tt$P.Value, fdr = tt$adj.P.Val)
}

# 1. Disease vs Healthy within region branch, compared within stratum (DATASET x REGION_L3).
#    main: ~ disease + stratum; adj: + AGE + Gender
models <- list(main = NULL, adj = unlist(cfg$covariates))
dis <- rbindlist(lapply(c("Tel", "Mid"), function(b) rbindlist(lapply(setdiff(unique(ok[astro_region == b, DISEASE]), "Healthy"), function(d) {
  s <- ok[astro_region == b & DISEASE %in% c(d, "Healthy")][, grp := DISEASE == d]
  rbindlist(lapply(cfg$label_cols, function(lc) rbindlist(lapply(names(models), function(m) {
    r <- fit_contrast(s, lc, "stratum", models[[m]])
    if (is.null(r)) { cat("not tested:", b, d, lc, m, "\n"); return(NULL) }
    cbind(data.table(astro_region = b, DISEASE = d, label_col = lc, model = m), r)
  }))))
}))))
fwrite(dis, file.path(tb, "disease_vs_healthy.csv"))

# Per-stratum means behind the disease contrasts
st <- merge(cnt, ok[, .(sample, astro_region, stratum, DISEASE)], by = "sample")[
  , .(n_samples = .N, mean_prop = mean(prop), median_prop = median(prop)), by = .(astro_region, label_col, label, stratum, DISEASE)]
fwrite(st[order(astro_region, label_col, label, stratum, DISEASE)], file.path(tb, "prop_by_stratum_disease.csv"))

# 2. Regions, Healthy samples only: each region against all other regions of the same level.
#    unadjusted: ~ region (confounded with dataset); within_dataset: ~ region + DATASET (datasets with both groups only)
h <- ok[DISEASE == "Healthy"]
reg_one <- function(s, scope, rc, lcs, mods) rbindlist(lapply(s[, .N, by = c(rc)][N >= cfg$min_samples_group][[rc]], function(R) {
  s2 <- copy(s)[, grp := get(rc) == R]
  rbindlist(lapply(lcs, function(lc) rbindlist(lapply(mods, function(m) {
    r <- fit_contrast(s2, lc, if (m == "within_dataset") "DATASET")
    if (is.null(r)) { cat("not tested:", scope, rc, R, lc, m, "\n"); return(NULL) }
    cbind(data.table(scope = scope, region_col = rc, region = R, label_col = lc, model = m), r)
  }))))
}))
reg <- rbind(
  rbindlist(lapply(cfg$region_cols, function(rc) reg_one(h[astro_region == "Tel"], "Tel", rc, cfg$label_cols, c("unadjusted", "within_dataset")))),
  reg_one(h, "all", "REGION_L1", "level1", "unadjusted"))   # across branches only level1 is shared
fwrite(reg, file.path(tb, "region_one_vs_rest_healthy.csv"))

rg <- merge(cnt, h[, c("sample", "astro_region", "DATASET", unlist(cfg$region_cols)), with = FALSE], by = "sample")
fwrite(rg[, .(n_samples = .N, n_datasets = uniqueN(DATASET), mean_prop = mean(prop), median_prop = median(prop)),
          by = c("astro_region", "label_col", "label", unlist(cfg$region_cols))][order(label_col, astro_region, REGION_L1, REGION_L2, REGION_L3, label)],
       file.path(tb, "prop_by_region_healthy.csv"))
fwrite(rg[, .(n_samples = .N, mean_prop = mean(prop)), by = .(astro_region, label_col, label, DATASET, REGION_L3)][order(label_col, astro_region, REGION_L3, DATASET, label)],
       file.path(tb, "prop_by_dataset_region_healthy.csv"))

# 3. Disease vs Healthy within each dataset, level1 (Mike, 2026-11-13): ~ disease, plus REGION_L3 if the dataset has
#    several regions; regions of the dataset without both groups are dropped.
#    Cells of by_dataset_exclude_level1 are removed first, so proportions and the 50-cell filter refer to the remaining
#    astrocytes; datasets in by_dataset_exclude_datasets are left out.
stopifnot(ok[, uniqueN(astro_region), by = DATASET]$V1 == 1)
cf <- cnt[label_col == "level1" & !label %in% unlist(cfg$by_dataset_exclude_level1)]
cf <- cf[, `:=`(n_sample = sum(N), prop = N / sum(N)), by = sample][n_sample >= cfg$min_cells_sample][, label_col := "level1_kept"]
saveRDS(cf, file.path(tb, "sample_label_counts_by_dataset_level1.rds"))
cnt <- rbind(cnt, cf)
okd <- sm[sample %in% cf$sample & !DATASET %in% unlist(cfg$by_dataset_exclude_datasets)]
dsd <- rbindlist(lapply(sort(unique(okd$DATASET)), function(ds) rbindlist(lapply(setdiff(unique(okd[DATASET == ds, DISEASE]), "Healthy"), function(d) {
  s <- okd[DATASET == ds & DISEASE %in% c(d, "Healthy")][, grp := DISEASE == d]
  r <- fit_contrast(s, "level1_kept", "REGION_L3")
  if (is.null(r)) { cat("not tested:", ds, d, "\n"); return(NULL) }
  cbind(data.table(astro_region = as.character(s$astro_region[1]), DATASET = ds, DISEASE = d), r)
}))))
setnames(dsd, "n_blocks", "n_regions")
fwrite(dsd, file.path(tb, "disease_vs_healthy_by_dataset_level1.csv"))
cat("\nBy dataset, level1, p < 0.05:\n"); print(dsd[p < 0.05][order(astro_region, DISEASE, DATASET)], nrows = 200)

cat("\nDisease contrasts tested (main model, level2):\n"); print(unique(dis[model == "main" & label_col == "level2", .(astro_region, DISEASE, n_group, n_other, n_blocks)]))
cat("\nDisease hits, FDR <", cfg$fdr, ":\n"); print(dis[fdr < cfg$fdr][order(label_col, astro_region, DISEASE, model)], nrows = 200)
cat("\nRegion hits, FDR <", cfg$fdr, ":\n"); print(reg[fdr < cfg$fdr][order(label_col, scope, region_col, region, model)], nrows = 300)
writeLines(capture.output(sessionInfo()), file.path(td, "results", "session_info.txt"))
