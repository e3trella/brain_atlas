# 09_sample_pct_disease.R: sample-level (batch = sample) accessibility of peaks per state, disease vs paired Healthy.
# For each state and each sample with >= 10 cells of that state: fraction of cells with the peak open (ATAC binary).
# For each disease (AD, PD, FTLD, Huntington): disease samples vs Healthy samples from the same datasets (paired
# Healthy); per peak, linear model  pct ~ group + DATASET + log(mean open peaks per cell of the sample), fitted for all
# peaks at once; t test of the group coefficient (two-sided P; up = coefficient > 0). Needs >= 3 samples per group.
# Peaks tested: mean pct >= 0.01 across the samples of the comparison. BH FDR genome-wide, and within the 48 G
# TSS +/- 2 kb peaks (from 08_state_disease_DA.R). Versions: all modalities, and multiome datasets only.
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
# Optional argument "nodepth": model without the depth term (pct ~ group + DATASET), output in *_nodepth.
use_depth <- !identical(commandArgs(TRUE)[1], "nodepth")
out_dir <- res_path("A_program", if (use_depth) "sample_pct_disease" else "sample_pct_disease_nodepth")
cat("depth covariate:", use_depth, "\n")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
cnt <- GetAssayData(obj, assay = "ATAC", layer = "counts")
gwin <- fread(res_path("A_program", "state_disease_DA", "G_tss2kb_peaks.csv"))
cat("G TSS +/- 2 kb peaks:", nrow(gwin), "\n")
diseases <- c("AD", "PD", "FTLD", "Huntington")
min_cells <- 10; min_samples <- 3

# 1. Sample x state pct open for all peaks
md[, unit := paste(batch, mg_level3, sep = "|")]
units <- md[, .(n_cells = .N, depth = mean(nCount_ATAC), DATASET = DATASET[1], DISEASE = DISEASE[1],
                modality = DATA_MODALITY[1], state = mg_level3[1], sample = batch[1]), by = unit][n_cells >= min_cells]
cells <- md[unit %in% units$unit]
M <- Matrix::sparse.model.matrix(~ 0 + factor(unit, levels = units$unit), data = cells)
P <- as.matrix(cnt[, cells$cell] %*% M) %*% diag(1 / units$n_cells)
colnames(P) <- units$unit
cat("sample x state units with >=", min_cells, "cells:", ncol(P), "\n")
fwrite(units, file.path(out_dir, "units.csv"))

fit_all <- function(Y, d) {
  f <- if (uniqueN(d$DATASET) > 1) ~ grp + DATASET else ~ grp
  if (use_depth) f <- update(f, ~ . + log(depth))
  X <- model.matrix(f, data = d)
  f <- lm.fit(X, t(Y)); df <- nrow(X) - f$rank
  s2 <- colSums(f$residuals^2) / df
  se <- sqrt(s2 * solve(crossprod(X))["grpDisease", "grpDisease"])
  b <- f$coefficients["grpDisease", ]; tt <- b / se
  data.table(peak = rownames(Y), coef = b, t = tt, p = 2 * pt(-abs(tt), df), df = df)
}

summ <- list(); g_all <- list()
for (ver in c("all", "multiome")) for (s in sort(unique(units$state))) for (dz in diseases) {
  u <- units[state == s]
  if (ver == "multiome") u <- u[modality == "snRNA_snATAC"]
  ds <- unique(u[DISEASE == dz]$DATASET)
  u <- u[DATASET %in% ds & DISEASE %in% c(dz, "Healthy")]
  u[, grp := factor(ifelse(DISEASE == "Healthy", "Healthy", "Disease"), levels = c("Healthy", "Disease"))]
  nd <- sum(u$grp == "Disease"); nh <- sum(u$grp == "Healthy")
  if (nd < min_samples || nh < min_samples) next
  Y <- P[, u$unit, drop = FALSE]
  Y <- Y[rowMeans(Y) >= 0.01, , drop = FALSE]
  r <- fit_all(Y, u)
  r[, fdr_genome := p.adjust(p, "BH")]
  r[, `:=`(pct_disease = rowMeans(Y[, u$grp == "Disease", drop = FALSE]),
           pct_healthy = rowMeans(Y[, u$grp == "Healthy", drop = FALSE]))]
  g <- merge(r, gwin, by = "peak")
  g[, fdr_G := p.adjust(p, "BH")]
  g[, `:=`(version = ver, state = s, disease = dz, n_dis = nd, n_hea = nh, datasets = paste(sort(ds), collapse = ";"))]
  g_all[[length(g_all) + 1]] <- g
  fwrite(r[order(p)], file.path(out_dir, sprintf("peaks_%s_%s_%s.csv", ver, s, dz)))
  summ[[length(summ) + 1]] <- data.table(version = ver, state = s, disease = dz, n_dis = nd, n_hea = nh,
    n_datasets = length(ds), peaks_tested = nrow(r), genome_up_fdr05 = sum(r$fdr_genome < 0.05 & r$coef > 0),
    genome_down_fdr05 = sum(r$fdr_genome < 0.05 & r$coef < 0), G_tested = nrow(g),
    G_up_p05 = sum(g$p < 0.05 & g$coef > 0), G_down_p05 = sum(g$p < 0.05 & g$coef < 0),
    G_up_fdrG05 = sum(g$fdr_G < 0.05 & g$coef > 0), G_down_fdrG05 = sum(g$fdr_G < 0.05 & g$coef < 0))
}
summ <- rbindlist(summ); g_all <- rbindlist(g_all)
fwrite(summ, file.path(out_dir, "summary.csv"))
fwrite(g_all[order(version, state, disease, p)], file.path(out_dir, "G_peaks_all_tests.csv"))
options(width = 250)
cat("\n==== summary\n"); print(summ, nrow = 200)
cat("\n==== G peaks with P < 0.05 (all tests)\n")
print(g_all[p < 0.05][order(version, state, disease, p), .(version, state, disease, n_dis, n_hea, gene, peak,
      pct_dis = round(pct_disease, 3), pct_hea = round(pct_healthy, 3), coef = round(coef, 3), p = signif(p, 2),
      fdr_G = signif(fdr_G, 2), fdr_genome = signif(fdr_genome, 2))], nrow = 500)
