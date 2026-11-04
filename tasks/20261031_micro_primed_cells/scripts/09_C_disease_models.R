# 09_C_disease_models.R: plan section 5.2, within-study disease models for each cell layer, plus plots
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("tasks/micro_primed_cells/scripts/utils.R")
source("tasks/micro_primed_cells/scripts/models.R")
out_dir <- res_path("C_disease"); fig_dir <- file.path(task_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); dir.create(fig_dir, showWarnings = FALSE)

sp <- fread(res_path("B_scores", "sample_primed_all.csv"))
eff <- rbindlist(lapply(c("homeo", "homeo_far", "nonC2"), function(l) {
  cbind(layer = l, run_disease_models(sp[variant == "main" & layer == l], min_cells = 30))
}), fill = TRUE)
fwrite(eff, file.path(out_dir, "per_study_effects.csv"))
print(eff[, .(layer, study, comparison, model, n_case, n_ctrl, logOR = round(logOR, 3), P = signif(P, 3),
              MW_P = signif(MW_P, 3), skipped)])

# Forest plot
fp <- eff[is.na(skipped) & !is.na(logOR)]
fp[, label := paste(study, comparison, sep = " | ")]
g <- ggplot(fp, aes(logOR, label, colour = model)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = logOR - 1.96 * SE, xmax = logOR + 1.96 * SE),
                  position = position_dodge(width = 0.6), size = 0.3) +
  facet_wrap(~ layer, nrow = 1) + labs(x = "log OR (disease vs Healthy)", y = NULL) + theme_bw()
ggsave(file.path(fig_dir, "C_forest.pdf"), g, width = 13, height = 8)

# Per-study sample plots: C2 proportion vs primed proportion (main layer)
d <- sp[variant == "main" & layer == "homeo" & n_cells >= 30 & DATASET %in% names(COMPARISONS)]
g2 <- ggplot(d, aes(C2_prop, primed_prop, colour = DISEASE)) + geom_point(size = 1.8) +
  facet_wrap(~ DATASET, scales = "free") + labs(x = "C2 proportion", y = "primed proportion (homeostatic cells)") +
  theme_bw()
ggsave(file.path(fig_dir, "C_sample_scatter.pdf"), g2, width = 14, height = 10)
