# 06_B_primed_index.R: plan sections 3.3 and 4.3, positive control and per-cell primed index
# Also computes the score variants needed by sensitivity analysis 7.1 to 7.3.
suppressPackageStartupMessages({ library(data.table); library(splines) })
source("tasks/micro_primed_cells/scripts/utils.R")
set.seed(20261102); cat("seed: 20261102\n")

md <- as.data.table(readRDS(file.path(task_dir, "input", "mg_meta.rds")), keep.rownames = "cell")
z <- readRDS(res_path("B_scores", "chromvar_deviation_z.rds"))
R <- fread(res_path("B_scores", "ucell_R.csv"))
md <- merge(md, R, by = "cell")
md[, A := z["P_all", cell]]
hz_file <- res_path("sensitivity", "healthy_program", "chromvar_deviation_z.rds")
hr_file <- res_path("sensitivity", "healthy_program", "ucell_R.csv")
has_healthy <- file.exists(hz_file) && file.exists(hr_file)

# 3.3 positive control: C2 vs C1 on A and R over all cells
pc <- rbindlist(lapply(c("A", "R"), function(v) {
  x <- md[mg_level3 == C2, get(v)]; y <- md[mg_level3 == C1, get(v)]
  w <- wilcox.test(x, y)
  data.table(score = v, median_C2 = median(x), median_C1 = median(y),
             rank_biserial = 2 * w$statistic / (length(x) * length(y)) - 1, p = w$p.value)
}))
print(pc)
fwrite(pc, res_path("B_scores", "positive_control.csv"))
if (any(pc$median_C2 <= pc$median_C1 | pc$p >= 0.05)) {
  cat("STOP: positive control failed\n"); quit(status = 1)
}

# 4.3 primed index: reference = Healthy homeostatic cells
md[, is_ref := DISEASE == "Healthy" & mg_level3 %in% HOMEO]
cat("reference cells:", sum(md$is_ref), "| non-C2 cells:", sum(md$mg_level3 != C2), "\n")
R_med <- md[is_ref == TRUE, median(R)]
R_q95 <- md[is_ref == TRUE, quantile(R, 0.95)]
md[, c2_like := mg_level3 != C2 & R > R_q95]

# Fits the reference model for one chromatin score, returns primed index (NA for C2 cells)
primed_index <- function(a, r) {
  d <- data.table(A = a, R = r, lna = log(md$nCount_ATAC), lnr = log(md$nFeature_RNA))
  fit <- lm(A ~ ns(R, df = 3) + lna + lnr, data = d[md$is_ref])
  e <- d$A - predict(fit, newdata = d)
  idx <- e / mad(e[md$is_ref])
  idx[md$mg_level3 == C2] <- NA
  idx
}
call_primed <- function(idx, r, q, r_med) {
  thr <- quantile(idx[md$is_ref], q, na.rm = TRUE)
  !is.na(idx) & idx > thr & r < r_med
}

md[, primed_index := primed_index(A, R)]
md[, primed := call_primed(primed_index, R, 0.95, R_med)]
md[, primed_q90 := call_primed(primed_index, R, 0.90, R_med)]
md[, primed_q975 := call_primed(primed_index, R, 0.975, R_med)]
md[, primed_index_distal := primed_index(z["P_distal", cell], R)]
md[, primed_distal := call_primed(primed_index_distal, R, 0.95, R_med)]
if (has_healthy) {
  hz <- readRDS(hz_file); hr <- fread(hr_file)
  r_h <- hr$R[match(md$cell, hr$cell)]
  idx_h <- primed_index(hz["P_all", md$cell], r_h)
  md[, primed_healthy_prog := call_primed(idx_h, r_h, 0.95, median(r_h[md$is_ref]))]
}
cat("primed (q95) among non-C2:", md[mg_level3 != C2, mean(primed)], "| among reference:", md[is_ref == TRUE, mean(primed)], "\n")

# Null peak sets: same steps 2-4
null_sets <- grep("^null_", rownames(z), value = TRUE)
null_primed <- sapply(null_sets, function(s) {
  call_primed(primed_index(z[s, md$cell], md$R), md$R, 0.95, R_med)
})
rownames(null_primed) <- md$cell
saveRDS(null_primed, res_path("B_scores", "null_primed.rds"))

# Check 10.5 / 11.3: residual medians of Healthy homeostatic cells by study, depth correlations
chk <- md[is_ref == TRUE, .(n_cells = .N, median_index = median(primed_index)), by = DATASET][order(DATASET)]
print(chk)
fwrite(chk, res_path("B_scores", "reference_residual_by_study.csv"))
cor_chk <- md[is_ref == TRUE, .(rho_nCount_ATAC = cor(primed_index, nCount_ATAC, method = "spearman"),
                                rho_nFeature_RNA = cor(primed_index, nFeature_RNA, method = "spearman"))]
print(cor_chk)
fwrite(cor_chk, res_path("B_scores", "reference_depth_correlation.csv"))

out_cols <- intersect(c("cell", "batch", "DATASET", "DISEASE", "mg_level3", "A", "R", "primed_index", "primed",
                        "c2_like", "c2_nb_frac", "rna_stratum", "primed_q90", "primed_q975", "primed_index_distal", "primed_distal",
                        "primed_healthy_prog"), names(md))
fwrite(md[, ..out_cols], res_path("B_scores", "cell_primed.csv"))
if (any(abs(chk$median_index) > 0.5)) {
  cat("STOP: reference residual median deviates from 0 by more than 0.5 MAD in:",
      chk[abs(median_index) > 0.5, DATASET], "\n")
}
