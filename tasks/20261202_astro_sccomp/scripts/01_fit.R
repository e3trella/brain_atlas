# Composition of astrocyte level1 states in each disease vs Healthy, estimated with sccomp,
# separately for telencephalic (Tel) and midbrain (Mid) astrocytes.
#
# One model per region and disease; cell groups = level1 (Homeostatic, GFAP-high, Reactive).
# Each disease is compared only with the Healthy samples of the same DATASET.
#
# Run: Rscript tasks/20261202_astro_sccomp/scripts/01_fit.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(sccomp)
})
source("src/io.R")

cfg <- read_config()
out_dir <- file.path(task_dir(), "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
draws_dir <- tempdir()  # sccomp draws files are not kept


# ---- 1. Cells, with sample-level columns from the sample sheet ----
samples <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |>
  filter(Enrollment == "Y") |>
  select(batch, DATASET, DISEASE)

cells <- qs2::qs_read(cfg$meta) |>
  as_tibble() |>
  transmute(batch, region = as.character(astro_region), cell_group = as.character(.data[[cfg$cell_group]])) |>
  left_join(samples, by = "batch")
stopifnot(!anyNA(cells$DATASET), all(cells$cell_group %in% cfg$cell_group_order))


# ---- 2. Sample x cell group counts of each region ----
# Samples with fewer than min_cells_per_sample astrocytes are dropped.
counts <- cells |>
  count(region, batch, DATASET, DISEASE, cell_group, name = "abundance") |>
  complete(nesting(region, batch, DATASET, DISEASE), cell_group, fill = list(abundance = 0)) |>
  group_by(batch) |>
  filter(sum(abundance) >= cfg$min_cells_per_sample) |>
  ungroup()


# ---- 3. Fit one disease vs Healthy of the same DATASET ----
# Only DATASETs that contain both the disease and Healthy samples are used.
paired_samples <- function(counts, disease) {
  dd <- filter(counts, DISEASE %in% c(cfg$control, disease))
  paired <- dd |> distinct(DATASET, DISEASE) |> count(DATASET) |> filter(n == 2) |> pull(DATASET)
  dd |>
    filter(DATASET %in% paired) |>
    mutate(DISEASE = factor(DISEASE, levels = c(cfg$control, disease)))
}

# DATASET is a random intercept when there is more than one DATASET.
fit_sccomp <- function(dd) {
  formula <- if (n_distinct(dd$DATASET) > 1) ~ DISEASE + (1 | DATASET) else ~ DISEASE
  dd |>
    sccomp_estimate(
      formula_composition = formula,
      sample = "batch", cell_group = "cell_group", abundance = "abundance",
      inference_method = cfg$inference_method, cores = cfg$threads, mcmc_seed = cfg$seed,
      output_directory = draws_dir, verbose = FALSE
    ) |>
    sccomp_remove_outliers(
      cores = cfg$threads, mcmc_seed = cfg$seed, output_directory = draws_dir, verbose = FALSE
    ) |>
    sccomp_test(test_composition_above_logit_fold_change = cfg$logit_fold_change)
}


# ---- 4. Run all regions x diseases ----
comparisons <- list()
data_used <- list()
results <- list()

for (reg in cfg$regions) {
  counts_reg <- filter(counts, region == reg)
  # Every disease of the region; those without enough paired samples are recorded as not fitted.
  diseases <- setdiff(sort(unique(filter(cells, region == reg)$DISEASE)), cfg$control)

  for (disease in diseases) {
    id <- paste(reg, disease)
    dd <- paired_samples(counts_reg, disease)
    n_samples <- dd |> distinct(batch, DISEASE) |> count(DISEASE, .drop = FALSE)
    n_healthy <- n_samples$n[n_samples$DISEASE == cfg$control]
    n_disease <- n_samples$n[n_samples$DISEASE == disease]
    fitted <- min(n_healthy, n_disease) >= cfg$min_samples_per_arm

    comparisons[[id]] <- tibble(
      region = reg, disease, n_datasets = n_distinct(dd$DATASET),
      datasets = paste(sort(unique(dd$DATASET)), collapse = ";"),
      n_healthy, n_disease, fitted
    )
    if (!fitted) next

    message("Fitting ", id)
    fit <- fit_sccomp(dd)
    data_used[[id]] <- mutate(dd, disease, DISEASE = as.character(DISEASE), .after = region)
    results[[id]] <- fit |>
      filter(factor == "DISEASE") |>
      select(cell_group, parameter, c_lower, c_effect, c_upper, c_pH0, c_FDR, c_rhat, c_ess_bulk) |>
      mutate(region = reg, disease, .before = 1)
  }
}


# ---- 5. Save ----
comparisons <- bind_rows(comparisons)
results <- bind_rows(results)

write.csv(comparisons, file.path(out_dir, "comparisons.csv"), row.names = FALSE)
write.csv(bind_rows(data_used), file.path(out_dir, "counts_used.csv"), row.names = FALSE)
write.csv(results, file.path(out_dir, "sccomp_results.csv"), row.names = FALSE)

print(comparisons, n = Inf, width = Inf)
results |>
  filter(c_FDR < cfg$fdr) |>
  arrange(region, disease, c_FDR) |>
  select(region, disease, cell_group, c_effect, c_lower, c_upper, c_FDR) |>
  print(n = Inf)
