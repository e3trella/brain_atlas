# 14_sensitivity.R: plan section 7, repeat M1 + Stouffer (5.2, 5.3) and the pTDP test (6.1) under each variant
# A conclusion counts as changed when the sign or the P < 0.05 status differs from the main analysis.
suppressPackageStartupMessages(library(data.table))
source("tasks/micro_primed_cells/scripts/utils.R")
source("tasks/micro_primed_cells/scripts/models.R")
out_dir <- res_path("sensitivity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
layer_names <- c("homeo", "homeo_far", "nonC2")

sp <- fread(res_path("B_scores", "sample_primed_all.csv"))
multiome <- unique(sp[DATA_MODALITY == "snRNA_snATAC", DATASET])
cat("Multiome studies:", multiome, "\n")
variants <- list(
  main = list(variant = "main", min_cells = 30, studies = NULL),
  distal_P = list(variant = "distal", min_cells = 30, studies = NULL),
  healthy_program = list(variant = "healthy_prog", min_cells = 30, studies = NULL),
  q90 = list(variant = "q90", min_cells = 30, studies = NULL),
  q975 = list(variant = "q975", min_cells = 30, studies = NULL),
  min_cells_50 = list(variant = "main", min_cells = 50, studies = NULL),
  multiome_only = list(variant = "main", min_cells = 30, studies = multiome))
skip_file <- res_path("sensitivity", "healthy_program", "SKIPPED.txt")
if (!"healthy_prog" %in% sp$variant) {
  cat("healthy_program skipped:", if (file.exists(skip_file)) readLines(skip_file) else "variant not computed", "\n")
  variants$healthy_program <- NULL
}

run_variant <- function(v) {
  d <- sp[variant == v$variant]
  if (!is.null(v$studies)) d <- d[DATASET %in% v$studies]
  eff <- rbindlist(lapply(layer_names, function(l) {
    cbind(layer = l, run_disease_models(d[layer == l], min_cells = v$min_cells, models = "M1", mw = FALSE))
  }), fill = TRUE)
  tdp <- rbindlist(lapply(c("homeo", "homeo_far"), function(l) {
    cbind(layer = l, run_tdp_test(d[layer == l], min_cells = v$min_cells))
  }))
  list(eff = eff, comb = combine_stouffer(eff), tdp = tdp)
}
out <- lapply(variants, run_variant)

main <- out$main
summ <- rbindlist(lapply(setdiff(names(out), "main"), function(nm) {
  o <- out[[nm]]
  cm <- merge(main$comb[model == "M1", .(level, layer, Z_main = combined_Z, P_main = P)],
              o$comb[model == "M1", .(level, layer, Z_var = combined_Z, P_var = P)], by = c("level", "layer"), all = TRUE)
  cm[, `:=`(analysis = "combined_M1", test = level)]
  tm <- merge(main$tdp[, .(layer, Z_main = signed_z(logOR, P), P_main = P)],
              o$tdp[, .(layer, Z_var = signed_z(logOR, P), P_var = P)], by = "layer")
  tm[, `:=`(analysis = "tdp_med_vs_neg", test = "TDPmed vs TDPneg")]
  em <- merge(main$eff[is.na(skipped) | skipped == "", .(layer, study, comparison, lo_main = logOR, p_main = P)],
              o$eff[is.na(skipped) | skipped == "", .(layer, study, comparison, lo_var = logOR, p_var = P)],
              by = c("layer", "study", "comparison"), all = TRUE)
  em[, changed := is.na(lo_main) | is.na(lo_var) | sign(lo_main) != sign(lo_var) | ((p_main < 0.05) != (p_var < 0.05))]
  changed_cmp <- em[changed %in% TRUE, .(changed_comparisons = paste(unique(paste(study, comparison)), collapse = "; ")),
                    by = layer]
  s <- rbind(cm[, .(analysis, test, layer, Z_main, P_main, Z_var, P_var)], tm[, .(analysis, test, layer, Z_main, P_main, Z_var, P_var)])
  s[, conclusion_changed := is.na(Z_var) | is.na(Z_main) | sign(Z_main) != sign(Z_var) | ((P_main < 0.05) != (P_var < 0.05))]
  s <- merge(s, changed_cmp, by = "layer", all.x = TRUE)
  fwrite(o$eff, file.path(out_dir, paste0(nm, "_per_study_M1.csv")))
  cbind(sensitivity = nm, s)
}))
fwrite(summ, file.path(out_dir, "summary.csv"))
print(summ[, .(sensitivity, analysis, test, layer, Z_main = round(Z_main, 2), Z_var = round(Z_var, 2), conclusion_changed)])
