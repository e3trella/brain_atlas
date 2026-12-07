# 02_all_subtypes.R: per-sample proportion of every mg_level3 subtype in ALS_Multi_PNAS_1 by TDP group, with the same
# tests as 01_c2_prop.R for C2, and BH correction across subtypes. Reads only the corrected metadata.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results")
for (d in c("tables", "plots")) dir.create(file.path(res, d), recursive = TRUE, showWarnings = FALSE)

m <- as.data.table(readRDS(cfg$meta))
setnames(m, c(cfg$subtype_col, cfg$sample_col), c("subtype", "sample"))
m <- m[!DISEASE %in% cfg$exclude_diseases & !subtype %in% cfg$exclude_subtypes & !sample %in% cfg$exclude_samples]
d <- m[DATASET == cfg$dataset]
d[, group := factor(sub("-[0-9]+$", "", sample), levels = cfg$tdp_levels)]
stopifnot(!anyNA(d$group))
# Subtypes in cluster-number order (C0, C1, ..., C12)
subtypes <- as.character(unique(d$subtype))
subtypes <- subtypes[order(as.integer(sub("^C([0-9]+)_.*", "\\1", subtypes)))]
cat(cfg$dataset, "cells:", nrow(d), "| samples:", uniqueN(d$sample), "\n")

# Per sample x subtype counts, including zeros
smp <- d[, .(DISEASE = as.character(DISEASE[1]), n_cells = .N, median_nCount_RNA = median(as.numeric(nCount_RNA))),
         by = .(sample, group)]
cnt <- CJ(sample = smp$sample, subtype = subtypes)
cnt <- merge(cnt, d[, .(n = .N), by = .(sample, subtype)], by = c("sample", "subtype"), all.x = TRUE)
cnt[is.na(n), n := 0L]
cnt <- merge(cnt, smp, by = "sample")
cnt[, `:=`(prop = n / n_cells, score = as.integer(group) - 1L, subtype = factor(subtype, levels = subtypes))]
setorder(cnt, subtype, group, sample)
fwrite(cnt, file.path(res, "tables", "subtype_prop_per_sample.csv"))

# Per group x subtype: pooled and median proportion
grp <- cnt[, .(n_samples = .N, n_cells = sum(n_cells), n = sum(n), pooled_prop = sum(n) / sum(n_cells),
               median_prop = median(prop)), by = .(subtype, group)]
fwrite(grp, file.path(res, "tables", "subtype_prop_per_group.csv"))

# Tests per subtype (unit = sample), as in 01_c2_prop.R: Kruskal-Wallis, Spearman trend with the ordinal TDP score,
# quasibinomial trend on counts, quasibinomial trend adjusted for log10(median nCount_RNA); on all 4 groups and on the
# 3 TDP groups only. BH across subtypes within each test.
test_one <- function(x) {
  sp <- suppressWarnings(cor.test(x$prop, x$score, method = "spearman"))
  qb <- function(f) summary(glm(f, family = quasibinomial, data = x))$coefficients[2, c(1, 4)]
  q1 <- qb(cbind(n, n_cells - n) ~ score)
  q2 <- qb(cbind(n, n_cells - n) ~ score + log10(median_nCount_RNA))
  data.table(test = c("kruskal_wallis", "spearman_trend", "quasibinomial_trend", "quasibinomial_trend_depth_adj"),
             estimate = c(NA, sp$estimate, exp(q1[1]), exp(q2[1])),   # rho; odds ratio per TDP step
             p = c(kruskal.test(x$prop, droplevels(x$group))$p.value, sp$p.value, q1[2], q2[2]))
}
tested <- grp[, sum(n), by = subtype][V1 >= cfg$min_subtype_cells, as.character(subtype)]
cat("not tested (<", cfg$min_subtype_cells, "cells):", setdiff(subtypes, tested), "\n")
tests <- rbindlist(lapply(setNames(tested, tested), function(s) {
  x <- cnt[subtype == s]
  rbindlist(list(all4 = test_one(x), tdp_only = test_one(x[group != "Control"])), idcol = "groups")
}), idcol = "subtype")
tests[, padj := p.adjust(p, "BH"), by = .(groups, test)]
fwrite(tests, file.path(res, "tables", "subtype_prop_tests.csv"))
print(dcast(tests[test != "kruskal_wallis" | groups == "all4"],
            subtype ~ paste(groups, test), value.var = "padj")[order(match(subtype, subtypes))], digits = 2)
print(tests[groups == "tdp_only" & test %in% c("spearman_trend", "quasibinomial_trend_depth_adj"),
            .(subtype, test, estimate = round(estimate, 2), padj = signif(padj, 2))])

# Plot 04: proportion per sample by group, one panel per subtype; label = BH-adjusted p of the trend in TDP groups only
lab <- dcast(tests[groups == "tdp_only" & test %in% c("spearman_trend", "quasibinomial_trend_depth_adj")],
             subtype ~ test, value.var = "padj")
lab[, label := sprintf("TDP groups: Spearman q = %.2g\ndepth-adj. quasibinomial q = %.2g",
                       spearman_trend, quasibinomial_trend_depth_adj)]
lab[, subtype := factor(subtype, levels = subtypes)]
p4 <- ggplot(cnt, aes(group, prop)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey40") +
  geom_point(aes(size = n_cells, colour = DISEASE), position = position_jitter(width = 0.15, height = 0, seed = 1), alpha = 0.8) +
  geom_text(data = lab, aes(x = 0.5, y = Inf, label = label), hjust = 0, vjust = 1.2, size = 2.4, inherit.aes = FALSE) +
  facet_wrap(~ subtype, scales = "free_y", ncol = 4) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  scale_size_area(max_size = 4) +
  labs(x = NULL, y = "Proportion of subtype in sample", size = "Cells in sample",
       title = paste(cfg$dataset, "subtype proportions by TDP group"),
       subtitle = "q = BH-adjusted p across subtypes, trend over TDPneg < TDPmed < TDPhigh (Control not included)") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(res, "plots", "04_subtype_prop_by_tdp.png"), p4, width = 13, height = 10, dpi = 200)

# Plot 05: pooled proportion per group (cells of the subtype / all cells of the group)
grp[, subtype := factor(subtype, levels = rev(subtypes))]
p5 <- ggplot(grp, aes(group, subtype, fill = pooled_prop)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.1f", 100 * pooled_prop)), size = 3) +
  scale_fill_gradient(low = "white", high = "firebrick", labels = scales::percent) +
  labs(x = NULL, y = NULL, fill = "Pooled\nproportion", title = cfg$dataset, subtitle = "Pooled subtype proportion (%)") +
  theme_minimal(base_size = 11)
ggsave(file.path(res, "plots", "05_subtype_pooled_prop_heatmap.png"), p5, width = 6, height = 5, dpi = 200)
