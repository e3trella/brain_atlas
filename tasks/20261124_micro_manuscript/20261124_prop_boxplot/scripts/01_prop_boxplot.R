# Per-sample proportions of immune cell subtypes (mg_level3) by disease, Healthy split by age group.
#   tables/sample_proportions.csv  one row per sample x subtype
#   tables/kruskal_wallis.csv      one Kruskal-Wallis test per subtype across all x-axis groups, BH over subtypes
#   plots/prop_<subtype>.pdf/png   one subtype per figure
#   plots/prop_all.pdf/png         all subtypes
# The plots are drawn by plot_prop.R, which can also be used on its own for custom figures (see its header).
#
# Run: Rscript tasks/20261124_micro_manuscript/20261124_prop_boxplot/scripts/01_prop_boxplot.R

suppressPackageStartupMessages(library(data.table))
source("src/io.R")

cfg <- read_config()
tab_dir <- file.path(task_dir(), "results", "tables")
plot_dir <- file.path(task_dir(), "results", "plots")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)


# ---- Cells and x-axis groups ----
m <- as.data.table(readRDS(cfg$meta))[, .(batch, DISEASE = as.character(DISEASE),
                                          AGE_GROUP = as.character(AGE_GROUP), mg_level3 = as.character(mg_level3))]
m <- m[!DISEASE %in% cfg$exclude_diseases & !mg_level3 %in% cfg$exclude_subtypes]
subtypes <- names(cfg$subtypes)
stopifnot(setequal(unique(m$mg_level3), subtypes))

age_map <- unlist(cfg$healthy_age_groups)
m[, group := ifelse(DISEASE == cfg$control, age_map[AGE_GROUP], DISEASE)]
stopifnot(!anyNA(m$group), setequal(unique(m$group), cfg$group_order))
samples <- unique(m[, .(batch, DISEASE, AGE_GROUP, group)])
stopifnot(!anyDuplicated(samples$batch))


# ---- Proportions ----
# Proportion of each subtype among the cells of `d` per sample; samples with < min_cells_per_sample cells dropped
calc_prop <- function(d, sts, population) {
  tot <- d[, .(n_total = .N), by = batch][n_total >= cfg$min_cells_per_sample]
  cnt <- d[batch %in% tot$batch, .(n = .N), by = .(batch, mg_level3)]
  cnt <- cnt[CJ(batch = tot$batch, mg_level3 = sts), on = .(batch, mg_level3)]
  cnt[is.na(n), n := 0L]
  cnt <- tot[cnt, on = "batch"]
  cnt[, `:=`(prop = n / n_total, population = population)]
}
prop <- rbind(
  calc_prop(m, cfg$t_subtype, "immune cells"),
  calc_prop(m[mg_level3 != cfg$t_subtype], setdiff(subtypes, cfg$t_subtype), "microglia and BAM")
)
prop <- samples[prop, on = "batch"]
setcolorder(prop, c("mg_level3", "population", "batch", "DISEASE", "AGE_GROUP", "group", "n", "n_total", "prop"))
fwrite(prop[order(match(mg_level3, subtypes), group, batch)], file.path(tab_dir, "sample_proportions.csv"))


# ---- Kruskal-Wallis across all x-axis groups, BH over subtypes ----
stats <- prop[, {
  kw <- kruskal.test(prop, factor(group))
  .(n_samples = .N, n_groups = uniqueN(group), statistic = unname(kw$statistic), df = unname(kw$parameter),
    p = kw$p.value, ref_median = median(prop[group == cfg$healthy_ref]))
}, by = .(mg_level3, population)]
stats[, padj := p.adjust(p, "BH")]
stats <- stats[match(subtypes, mg_level3)]
fwrite(stats, file.path(tab_dir, "kruskal_wallis.csv"))
print(stats)
cat("\nSamples per group:\n")
print(dcast(prop[, .(n = uniqueN(batch)), by = .(population, group)], group ~ population, value.var = "n"))


# ---- Plots: standard figures, drawn with the functions of plot_prop.R from the tables just written ----
source(file.path(task_dir(), "scripts", "plot_prop.R"))
single <- unlist(cfg$single_size_mm)
for (st in subtypes) save_prop(plot_prop(st), file.path(plot_dir, paste0("prop_", st)), single[1], single[2])
combined <- unlist(cfg$combined_size_mm)
save_prop(plot_prop(subtypes, ncol = cfg$combined_ncol), file.path(plot_dir, "prop_all"), combined[1], combined[2])

writeLines(capture.output(sessionInfo()), file.path(task_dir(), "results", "session_info.txt"))
