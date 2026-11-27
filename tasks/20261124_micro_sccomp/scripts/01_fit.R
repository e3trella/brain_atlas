# Composition of brain immune cells in each disease vs Healthy, estimated with sccomp.
#
# Two models are fitted separately for every disease:
#   T_cells        T cells (t_subtype) vs all other immune cells: the share of T cells among immune cells.
#   Microglia_BAM  the mg_level3 subtypes of microglia and BAM, with T cells removed.
# Each disease is compared only with the Healthy samples of the same DATASET.
#
# Run: Rscript tasks/20261124_micro_sccomp/scripts/01_fit.R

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


# ---- 1. Cells ----
cells <- readRDS(cfg$meta) |>
  as_tibble() |>
  transmute(batch, DATASET, DISEASE = as.character(DISEASE), mg_level3 = as.character(mg_level3)) |>
  filter(!mg_level3 %in% cfg$exclude_subtypes, !DISEASE %in% cfg$exclude_diseases)

diseases <- setdiff(unique(cells$DISEASE), c(cfg$control, cfg$untested_diseases))


# ---- 2. Sample x cell group counts of each model ----
# Samples with fewer than min_cells_per_sample cells in the model's cell population are dropped.
count_cells <- function(cells) {
  cells |>
    count(batch, DATASET, DISEASE, cell_group, name = "abundance") |>
    complete(nesting(batch, DATASET, DISEASE), cell_group, fill = list(abundance = 0)) |>
    group_by(batch) |>
    filter(sum(abundance) >= cfg$min_cells_per_sample) |>
    ungroup()
}

counts <- list(
  T_cells = cells |>
    mutate(cell_group = if_else(mg_level3 == cfg$t_subtype, cfg$t_subtype, "Other_immune")) |>
    count_cells(),
  Microglia_BAM = cells |>
    filter(mg_level3 != cfg$t_subtype) |>
    mutate(cell_group = mg_level3) |>
    count_cells()
)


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


# ---- 4. Run all models x diseases ----
comparisons <- list()
data_used <- list()
results <- list()

for (model in names(counts)) {
  for (disease in diseases) {
    id <- paste(model, disease)
    dd <- paired_samples(counts[[model]], disease)
    n_samples <- dd |> distinct(batch, DISEASE) |> count(DISEASE, .drop = FALSE)
    n_healthy <- n_samples$n[n_samples$DISEASE == cfg$control]
    n_disease <- n_samples$n[n_samples$DISEASE == disease]
    fitted <- min(n_healthy, n_disease) >= cfg$min_samples_per_arm

    comparisons[[id]] <- tibble(
      model, disease, n_datasets = n_distinct(dd$DATASET),
      n_healthy, n_disease, fitted
    )
    if (!fitted) next

    message("Fitting ", id)
    fit <- fit_sccomp(dd)
    data_used[[id]] <- mutate(dd, model, disease, DISEASE = as.character(DISEASE), .before = 1)
    results[[id]] <- fit |>
      filter(factor == "DISEASE") |>
      select(cell_group, parameter, c_lower, c_effect, c_upper, c_pH0, c_FDR, c_rhat, c_ess_bulk) |>
      mutate(model, disease, .before = 1)
  }
}


# ---- 5. Save ----
# In the T_cells model, Other_immune is the complement of T cells; its effect mirrors that of T cells
# and is not reported.
results <- bind_rows(results) |> filter(cell_group != "Other_immune")

write.csv(bind_rows(comparisons), file.path(out_dir, "comparisons.csv"), row.names = FALSE)
write.csv(bind_rows(data_used), file.path(out_dir, "counts_used.csv"), row.names = FALSE)
write.csv(results, file.path(out_dir, "sccomp_results.csv"), row.names = FALSE)

print(bind_rows(comparisons), n = Inf)
results |>
  filter(c_FDR < cfg$fdr) |>
  arrange(model, disease, c_FDR) |>
  select(model, disease, cell_group, c_effect, c_lower, c_upper, c_FDR) |>
  print(n = Inf)
