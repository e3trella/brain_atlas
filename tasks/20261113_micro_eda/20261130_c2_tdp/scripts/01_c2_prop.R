# 01_c2_prop.R: per-sample proportion of C2_Lipid_GPNMB in ALS_Multi_PNAS_1, grouped by TDP level
# (Control, TDPneg, TDPmed, TDPhigh = prefix of `batch`), with tests for a difference and a trend across the groups.
# Reads only the corrected metadata (it replaces obj@meta.data; the object is not needed for proportions).
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results")
for (d in c("tables", "plots")) dir.create(file.path(res, d), recursive = TRUE, showWarnings = FALSE)

m <- as.data.table(readRDS(cfg$meta))
setnames(m, c(cfg$subtype_col, cfg$sample_col), c("subtype", "sample"))
n_all <- nrow(m)
m <- m[!DISEASE %in% cfg$exclude_diseases & !subtype %in% cfg$exclude_subtypes & !sample %in% cfg$exclude_samples]
cat("cells after exclusions:", nrow(m), "of", n_all, "\n")
d <- m[DATASET == cfg$dataset]
d[, group := factor(sub("-[0-9]+$", "", sample), levels = cfg$tdp_levels)]
stopifnot(!anyNA(d$group))
cat(cfg$dataset, "cells:", nrow(d), "| samples:", uniqueN(d$sample), "\n")

# Per-sample table. prop: target / all kept immune cells; prop_mg: target / microglia (T/NK and BAM removed).
# frac_C0 and median nCount_RNA are technical covariates (C0 is the low-depth subtype).
tab <- d[, .(DISEASE = as.character(DISEASE[1]), AGE = AGE[1], Gender = Gender[1],
             n_cells = .N, n_target = sum(subtype == cfg$target),
             n_mg = sum(!subtype %in% cfg$non_microglia),
             frac_C0 = mean(subtype == "C0_Homeo_LowFeature"),
             median_nCount_RNA = median(as.numeric(nCount_RNA)), median_nFeature_RNA = median(as.numeric(nFeature_RNA))),
         by = .(sample, group)]
tab[, `:=`(prop = n_target / n_cells, prop_mg = n_target / n_mg, score = as.integer(group) - 1L)]
setorder(tab, group, sample)
fwrite(tab, file.path(res, "tables", "c2_prop_per_sample.csv"))
print(tab[, .(sample, DISEASE, n_cells, n_target, prop = round(prop, 3), frac_C0 = round(frac_C0, 2),
              median_nCount_RNA)])

# Per-group summary
grp <- tab[, .(n_samples = .N, n_cells = sum(n_cells), n_target = sum(n_target),
               pooled_prop = sum(n_target) / sum(n_cells), median_prop = median(prop),
               samples_with_0 = sum(n_target == 0)), by = group]
fwrite(grp, file.path(res, "tables", "c2_prop_per_group.csv"))
print(grp)

# Tests (unit = sample):
# - Kruskal-Wallis: any difference among the 4 groups
# - Spearman: monotonic trend of the proportion with the ordinal TDP score (Control 0 ... TDPhigh 3)
# - quasibinomial GLM: same trend, on cell counts, so samples with more cells weigh more; quasi- allows
#   between-sample variation larger than binomial
# Each trend test on all 4 groups and on the 3 TDP groups only (Control removed).
tests <- rbindlist(lapply(c(prop = "prop", prop_mg = "prop_mg"), function(y) {
  den <- if (y == "prop") "n_cells" else "n_mg"
  rbindlist(lapply(list(all4 = tab, tdp_only = tab[group != "Control"]), function(x) {
    sp <- suppressWarnings(cor.test(x[[y]], x$score, method = "spearman"))
    fit <- glm(cbind(x$n_target, x[[den]] - x$n_target) ~ x$score, family = quasibinomial)
    data.table(test = c("kruskal_wallis", "spearman_trend", "quasibinomial_trend"),
               estimate = c(NA, sp$estimate, exp(coef(fit)[2])),   # rho; odds ratio per TDP step
               p = c(kruskal.test(x[[y]], droplevels(x$group))$p.value, sp$p.value,
                     summary(fit)$coefficients[2, 4]))
  }), idcol = "groups")
}), idcol = "measure")
# Technical check: does the proportion follow sample depth / the share of low-depth C0 cells?
tech <- rbindlist(lapply(c("median_nCount_RNA", "frac_C0"), function(v) {
  sp <- suppressWarnings(cor.test(tab$prop, tab[[v]], method = "spearman"))
  data.table(measure = "prop", groups = "all4", test = paste0("spearman_vs_", v), estimate = sp$estimate,
             p = sp$p.value)
}))
# Trend adjusted for depth: quasibinomial GLM with log10(median nCount_RNA) as a second covariate
adj <- rbindlist(lapply(list(all4 = tab, tdp_only = tab[group != "Control"]), function(x) {
  fit <- glm(cbind(n_target, n_cells - n_target) ~ score + log10(median_nCount_RNA), family = quasibinomial, data = x)
  cf <- summary(fit)$coefficients
  data.table(measure = "prop", test = c("quasibinomial_trend_depth_adj", "quasibinomial_depth_in_adj"),
             estimate = exp(cf[2:3, 1]), p = cf[2:3, 4])   # OR per TDP step; OR per 10-fold depth
}), idcol = "groups")
tests <- rbind(tests, tech, adj, use.names = TRUE)
fwrite(tests, file.path(res, "tables", "c2_prop_tests.csv"))
print(tests)

# Plot 01: proportion per sample by group (point size = cells in the sample)
fmt <- function(p) formatC(p, format = "g", digits = 2)
t0 <- tests[measure == "prop"]
sub <- sprintf("Kruskal-Wallis p = %s | Spearman trend rho = %.2f, p = %s | quasibinomial trend OR/step = %.2f, p = %s\nTDP groups only: Spearman p = %s, quasibinomial p = %s",
               fmt(t0[groups == "all4" & test == "kruskal_wallis", p]),
               t0[groups == "all4" & test == "spearman_trend", estimate], fmt(t0[groups == "all4" & test == "spearman_trend", p]),
               t0[groups == "all4" & test == "quasibinomial_trend", estimate], fmt(t0[groups == "all4" & test == "quasibinomial_trend", p]),
               fmt(t0[groups == "tdp_only" & test == "spearman_trend", p]), fmt(t0[groups == "tdp_only" & test == "quasibinomial_trend", p]))
p1 <- ggplot(tab, aes(group, prop)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey40") +
  geom_point(aes(size = n_cells, colour = DISEASE), position = position_jitter(width = 0.15, height = 0, seed = 1), alpha = 0.8) +
  scale_size_area(max_size = 6) +
  labs(x = NULL, y = paste("Proportion of", cfg$target, "in sample"), size = "Cells in sample",
       title = paste(cfg$target, "in", cfg$dataset, "by TDP group"), subtitle = sub) +
  theme_bw(base_size = 11) + theme(plot.subtitle = element_text(size = 8))
ggsave(file.path(res, "plots", "01_c2_prop_by_tdp.png"), p1, width = 8, height = 5.5, dpi = 200)

# Plot 02: composition of every sample by subtype
comp <- d[, .N, by = .(sample, group, subtype)][, frac := N / sum(N), by = sample]
p2 <- ggplot(comp, aes(sample, frac, fill = subtype)) +
  geom_col(width = 0.9) +
  geom_text(data = tab, aes(sample, 1.02, label = n_cells), inherit.aes = FALSE, size = 2.5, vjust = 0) +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Fraction of cells", fill = cfg$subtype_col, title = paste(cfg$dataset, "composition per sample (number = cells)")) +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave(file.path(res, "plots", "02_composition_per_sample.png"), p2, width = 11, height = 5.5, dpi = 200)

# Plot 03: proportion vs technical covariates
tl <- melt(tab, id.vars = c("sample", "group", "prop", "n_cells"), measure.vars = c("median_nCount_RNA", "frac_C0"))
p3 <- ggplot(tl, aes(value, prop, colour = group)) +
  geom_point(aes(size = n_cells), alpha = 0.8) + scale_size_area(max_size = 5) +
  facet_wrap(~ variable, scales = "free_x") +
  labs(x = NULL, y = paste("Proportion of", cfg$target), size = "Cells in sample") +
  theme_bw(base_size = 11)
ggsave(file.path(res, "plots", "03_c2_prop_vs_technical.png"), p3, width = 9, height = 4.5, dpi = 200)
