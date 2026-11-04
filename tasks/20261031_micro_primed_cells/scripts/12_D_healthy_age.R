# 12_D_healthy_age.R: plan section 6.2, primed proportion vs age in adult Healthy samples
# logit uses a 0.5-cell pseudocount, (n_primed + 0.5) / (n_cells + 1), so samples with 0 primed cells are kept.
suppressPackageStartupMessages({ library(data.table); library(lme4); library(ggplot2) })
source("tasks/micro_primed_cells/scripts/utils.R")
out_dir <- res_path("D_tests"); fig_dir <- file.path(task_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sp <- fread(res_path("B_scores", "sample_primed_all.csv"))[variant == "main" & DISEASE == "Healthy" & AGE >= 18]
sp[, `:=`(age10 = AGE / 10, depth_atac = log(median_nCount_ATAC), depth_rna = log(median_nFeature_RNA),
          logit_primed = log((n_primed + 0.5) / (n_cells - n_primed + 0.5)))]
c2_median <- median(unique(sp[, .(batch, C2_prop)])$C2_prop)
cat("Healthy adult samples:", uniqueN(sp$batch), "| median C2 proportion:", c2_median, "\n")
regions <- list(all = unique(sp$RL_3), cortex = "Cerebral cortex", midbrain = "Midbrain")

res <- rbindlist(lapply(c("homeo", "homeo_far"), function(l) rbindlist(lapply(names(regions), function(rg) {
  rbindlist(lapply(c("all_samples", "low_C2"), function(s) {
    d <- sp[layer == l & n_cells >= 30 & RL_3 %in% regions[[rg]]]
    if (s == "low_C2") d <- d[C2_prop < c2_median]
    base <- data.table(layer = l, region = rg, subset = s, n_samples = nrow(d), n_datasets = uniqueN(d$DATASET))
    fit <- tryCatch(lmer(logit_primed ~ age10 + depth_atac + depth_rna + (1 | DATASET), data = d, weights = n_cells),
                    error = function(e) NULL)
    if (is.null(fit)) return(cbind(base, note = "fit failed"))
    co <- coef(summary(fit))["age10", ]
    # Wald P from the normal approximation (lme4 does not report P values)
    cbind(base, beta_age10 = co[["Estimate"]], SE = co[["Std. Error"]], t = co[["t value"]],
          P = 2 * pnorm(-abs(co[["t value"]])), singular = isSingular(fit),
          spearman_rho_age = cor(d$primed_prop, d$AGE, method = "spearman"),
          spearman_rho_age_C2 = cor(d$C2_prop, d$AGE, method = "spearman"), note = NA_character_)
  }))
}))), fill = TRUE)
print(res)
fwrite(res, file.path(out_dir, "healthy_age.csv"))

d <- sp[layer == "homeo" & n_cells >= 30 & RL_3 %in% c("Cerebral cortex", "Midbrain")]
long <- melt(d, id.vars = c("batch", "AGE", "RL_3", "DATASET"), measure.vars = c("primed_prop", "C2_prop"),
             variable.name = "measure", value.name = "proportion")
g <- ggplot(long, aes(AGE, proportion)) + geom_point(aes(colour = DATASET), size = 1.5) +
  geom_smooth(method = "loess", se = FALSE, colour = "black", linewidth = 0.6) +
  facet_grid(measure ~ RL_3, scales = "free_y") + labs(x = "age", y = "proportion") + theme_bw()
ggsave(file.path(fig_dir, "D_healthy_age.pdf"), g, width = 10, height = 6)
