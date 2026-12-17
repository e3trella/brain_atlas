# 01_composition.R (bg): vascular composition, disease vs Healthy within strata (DATASET x REGION_L3), across datasets.
# A. sccomp on the vasc_level2 groups: ~ status + (1 | DATASET).
# B. Ratios (EC_Unassigned among EC; pericyte coverage) with a binomial GLMM: cbind(k, n - k) ~ stratum + status + (1 | batch),
#    plus leave-one-dataset-out refits.
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(ggplot2); library(sccomp); library(lme4) })
cfg <- read_config(); td <- task_dir()
source(file.path(td, "scripts/common.R"))
out <- file.path(td, "results/composition"); dir.create(file.path(out, "plots"), recursive = TRUE, showWarnings = FALSE)
draws_dir <- tempdir()
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

ss <- read_samples(cfg)
lab <- readRDS(cfg$labels) |>
  filter(vasc_level2 %in% cfg$comp_groups) |>
  mutate(cell_group = as.character(vasc_level2)) |>
  left_join(ss, by = "batch")
stopifnot(!anyNA(lab$DATASET))
counts <- lab |>
  count(batch, DATASET, DISEASE, REGION_L3, cell_group, name = "abundance") |>
  complete(nesting(batch, DATASET, DISEASE, REGION_L3), cell_group = cfg$comp_groups, fill = list(abundance = 0)) |>
  filter(sum(abundance) >= cfg$min_cells_comp, .by = batch)
smp <- distinct(counts, batch, DATASET, DISEASE, REGION_L3)
log_msg("samples with >= ", cfg$min_cells_comp, " cells: ", nrow(smp))
cs <- contrast_sets(smp, cfg)
write_csv(contrast_table(cs), file.path(out, "contrasts.csv")); print(as.data.frame(contrast_table(cs)))

# A. sccomp ----
fit_sccomp <- function(dd) {
  f <- if (n_distinct(dd$DATASET) > 1) ~ status + (1 | DATASET) else ~ status
  dd |>
    sccomp_estimate(formula_composition = f, sample = "batch", cell_group = "cell_group", abundance = "abundance",
                    inference_method = cfg$inference_method, cores = cfg$threads, mcmc_seed = cfg$seed,
                    output_directory = draws_dir, verbose = FALSE) |>
    sccomp_remove_outliers(cores = cfg$threads, mcmc_seed = cfg$seed, output_directory = draws_dir, verbose = FALSE) |>
    sccomp_test(test_composition_above_logit_fold_change = cfg$logit_fold_change)
}
sc_res <- purrr::map_dfr(Filter(\(c) c$ok, cs), \(c) {
  log_msg("sccomp ", c$name)
  dd <- counts |> inner_join(select(c$data, batch, status), by = "batch")
  fit_sccomp(dd) |>
    filter(factor == "status") |>
    select(cell_group, c_lower, c_effect, c_upper, c_pH0, c_FDR, c_rhat) |>
    mutate(contrast = c$name, .before = 1)
})
write_csv(sc_res, file.path(out, "sccomp_results.csv"))
print(filter(sc_res, c_FDR < cfg$fdr) |> as.data.frame())

# B. Ratios ----
wide <- counts |> pivot_wider(names_from = cell_group, values_from = abundance)
fit_glmm <- function(x) {
  m <- glmer(strat_formula("cbind(k, n - k)", x, "(1 | batch)"), data = x, family = binomial,
             control = glmerControl(optimizer = "bobyqa"))
  co <- summary(m)$coefficients["statusDisease", ]
  tibble(est = co[["Estimate"]], se = co[["Std. Error"]], p = co[["Pr(>|z|)"]])
}
ratio_samples <- list()
ratio_res <- purrr::imap_dfr(cfg$ratios, \(r, rn) {
  rs <- wide |>
    mutate(k = rowSums(across(all_of(r$num))), n = rowSums(across(all_of(r$den))), ratio = rn) |>
    filter(n >= cfg$min_den_ratio)
  ratio_samples[[rn]] <<- select(rs, ratio, batch, DATASET, DISEASE, REGION_L3, k, n)
  purrr::map_dfr(cs, \(c) {
    x <- inner_join(rs, select(c$data, batch, status, stratum), by = "batch") |>
      filter(n_distinct(status) == 2, .by = stratum)
    nn <- table(x$status)
    if (min(nn) < cfg$min_samples_per_arm) return(NULL)
    fit_lodo(x, fit_glmm) |>
      mutate(ratio = rn, contrast = c$name, n_healthy = nn[["Healthy"]], n_disease = nn[["Disease"]], .before = 1)
  })
})
ratio_res <- ratio_res |>
  mutate(fdr = p.adjust(p, "BH"), .by = ratio) |>
  mutate(odds_ratio = round(exp(est), 2), across(c(est, se), \(x) round(x, 3)), across(c(p, fdr, lodo_max_p), \(x) signif(x, 3)))
write_csv(ratio_res, file.path(out, "ratio_results.csv")); print(as.data.frame(ratio_res))
rsamp <- bind_rows(ratio_samples) |> mutate(frac = k / n)
write_csv(rsamp, file.path(out, "ratio_by_sample.csv"))

# Per-dataset view of the ratios (disease vs Healthy of the same dataset)
pd <- rsamp |>
  filter(DATASET %in% unique(unlist(purrr::map(cs, "datasets")))) |>
  filter(any(DISEASE == cfg$control) & any(DISEASE != cfg$control), .by = c(ratio, DATASET)) |>
  mutate(group = ifelse(DISEASE == cfg$control, "Healthy", DISEASE))
p <- ggplot(pd, aes(group, frac, colour = group == "Healthy")) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
  geom_point(aes(size = n), position = position_jitter(width = 0.15, seed = 1), alpha = 0.6) +
  scale_colour_manual(values = c(`TRUE` = "grey40", `FALSE` = "firebrick"), guide = "none") +
  scale_size_area(max_size = 2.5) +
  facet_grid(ratio ~ DATASET, scales = "free", space = "free_x") +
  labs(x = NULL, y = "fraction per sample", size = "denominator cells") +
  theme_bw(base_size = 7) + theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text.x = element_text(angle = 90))
ggsave(file.path(out, "plots/ratio_by_dataset.png"), p, width = 15, height = 6, dpi = 150)

# sccomp heatmap
if (nrow(sc_res)) {
  p2 <- ggplot(sc_res, aes(factor(cell_group, cfg$comp_groups), contrast, fill = c_effect)) +
    geom_tile() + geom_text(aes(label = ifelse(c_FDR < cfg$fdr, "*", "")), size = 3) +
    scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick") +
    labs(x = NULL, y = NULL, fill = "logit effect", caption = paste0("* sccomp FDR < ", cfg$fdr)) +
    theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(out, "plots/sccomp_heatmap.png"), p2, width = 6, height = 4, dpi = 150)
}
log_msg("done")
