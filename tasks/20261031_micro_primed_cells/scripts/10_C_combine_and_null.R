# 10_C_combine_and_null.R: plan sections 5.3 and 5.4, Stouffer combination, null peak-set calibration,
# and the ALSFTLD_RNA_CNS label permutation check (11.5)
suppressPackageStartupMessages(library(data.table))
source("tasks/micro_primed_cells/scripts/utils.R")
source("tasks/micro_primed_cells/scripts/models.R")
set.seed(20261102); cat("seed: 20261102\n")
out_dir <- res_path("C_disease")
layer_names <- c("homeo", "homeo_far", "nonC2")

eff <- fread(file.path(out_dir, "per_study_effects.csv"))
comb <- combine_stouffer(eff)

# 5.4 null peak sets: M1 and combination for each set
sp <- fread(res_path("B_scores", "sample_primed_all.csv"))
null_vars <- grep("^null_", unique(sp$variant), value = TRUE)
null_comb <- rbindlist(lapply(null_vars, function(v) {
  e <- rbindlist(lapply(layer_names, function(l) {
    cbind(layer = l, run_disease_models(sp[variant == v & layer == l], models = "M1", mw = FALSE))
  }), fill = TRUE)
  cbind(variant = v, combine_stouffer(e))
}))
fwrite(null_comb, file.path(out_dir, "null_combined.csv"))

pct <- null_comb[, .(null_Z = list(combined_Z)), by = .(level, layer, model)]
comb <- merge(comb, pct, by = c("level", "layer", "model"), all.x = TRUE)
comb[, null_percentile := mapply(function(z, n) if (is.null(n)) NA_real_ else mean(n <= z), combined_Z, null_Z)]
comb[, null_Z := NULL]
fwrite(comb, file.path(out_dir, "combined.csv"))
print(comb[order(layer, model, level)])

# 11.5 permutation: shuffle disease labels within each ALSFTLD_RNA_CNS comparison, M1, homeostatic layer
st <- prep_vars(copy(sp[variant == "main" & layer == "homeo" & n_cells >= 30 & DATASET == "ALSFTLD_RNA_CNS"]))
perm <- rbindlist(lapply(c("ALS", "FTLD"), function(dis) {
  d <- st[DISEASE %in% c("Healthy", dis)]
  f <- build_formula(d, "ALSFTLD_RNA_CNS")$formula
  p <- replicate(200, {
    d[, group := factor(sample(ifelse(DISEASE == dis, "case", "Healthy")), levels = c("Healthy", "case"))]
    fit_glm(d, f, "groupcase")$P
  })
  data.table(comparison = dis, n_perm = 200, n_valid = sum(!is.na(p)), frac_P_below_0.05 = mean(p < 0.05, na.rm = TRUE))
}))
print(perm)
fwrite(perm, file.path(out_dir, "permutation_check.csv"))
