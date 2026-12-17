# 04_sccomp.R (bg): composition of oligodendrocyte-lineage states, disease vs Healthy of the same DATASETs (sccomp).
# Within each class in `sccomp$classes` the proportions of its `ol_level2` states are modelled ("Lineage": OPC / COP /
# Oligo); Doublet cells are left out before counting. Output to `sccomp$out_dir` (results/sccomp: first annotation,
# 2026-12-13; results/sccomp_merged: merged labels, 2026-12-16). One model per class x contrast; contrasts are each disease
# and "AnyDisease" (all diseases pooled against Healthy). `~ DISEASE + (1 | DATASET)`, or `~ DISEASE` with one DATASET.
# Leave-one-dataset-out (LODO) refits for every state with c_FDR < fdr, only in comparisons with >= `lodo_min_datasets`
# datasets (with 2 datasets a LODO refit rests on a single dataset).
# Speed (2026-12-16): one sccomp fit uses only 1-2 cores (pathfinder and generated quantities are not parallel), so the
# independent fits run in parallel: `workers` forked processes with `cores_per_fit` cores each, own draws directory per
# fit. Every fit keeps the same seed and settings, so results do not depend on the parallelisation.
# Run: Rscript tasks/20261213_oligo_disease/scripts/04_sccomp.R
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(sccomp); library(parallel) })
cfg <- read_config(); sc <- cfg$sccomp
out <- file.path(task_dir(), sc$out_dir); dir.create(out, recursive = TRUE, showWarnings = FALSE)

ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, DATASET, DISEASE)
lab <- read_csv(file.path(task_dir(), "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE) |>
  filter(ol_level1 %in% c("OPC", "COP", "Oligo")) |>   # Doublet cells (and LowInfo in the first annotation) are not counted
  left_join(ss, by = "batch")
stopifnot(!anyNA(lab$DATASET))
# "Lineage": OPC / COP / Oligo as the cell groups of one model
lab <- bind_rows(lab, mutate(lab, ol_level2 = ol_level1, ol_level1 = "Lineage")) |> filter(ol_level1 %in% sc$classes)

counts <- lab |>
  count(ol_level1, batch, DATASET, DISEASE, cell_group = ol_level2, name = "abundance") |>
  group_by(ol_level1) |>
  complete(nesting(batch, DATASET, DISEASE), cell_group, fill = list(abundance = 0)) |>
  group_by(ol_level1, batch) |>
  filter(sum(abundance) >= sc$min_cells_per_sample[[first(ol_level1)]]) |>
  ungroup() |>
  filter(!DISEASE %in% sc$untested_diseases)

paired <- function(dd, disease) {
  dd <- if (disease == "AnyDisease") mutate(dd, DISEASE = ifelse(DISEASE == "Healthy", "Healthy", "AnyDisease")) else
    filter(dd, DISEASE %in% c("Healthy", disease))
  ok <- dd |> distinct(DATASET, DISEASE) |> count(DATASET) |> filter(n == 2) |> pull(DATASET)
  filter(dd, DATASET %in% ok) |> mutate(DISEASE = factor(DISEASE, levels = c("Healthy", disease)))
}
fit <- function(dd) {
  draws_dir <- tempfile("draws_"); dir.create(draws_dir)
  on.exit(unlink(draws_dir, recursive = TRUE))
  f <- if (n_distinct(dd$DATASET) > 1) ~ DISEASE + (1 | DATASET) else ~ DISEASE
  sccomp_estimate(dd, formula_composition = f, sample = "batch", cell_group = "cell_group", abundance = "abundance",
                  inference_method = sc$inference_method, cores = sc$cores_per_fit, mcmc_seed = cfg$seed,
                  output_directory = draws_dir, verbose = FALSE) |>
    sccomp_remove_outliers(cores = sc$cores_per_fit, mcmc_seed = cfg$seed, output_directory = draws_dir, verbose = FALSE) |>
    sccomp_test(test_composition_above_logit_fold_change = sc$logit_fold_change) |>
    filter(factor == "DISEASE") |>
    select(cell_group, c_lower, c_effect, c_upper, c_pH0, c_FDR, c_rhat)
}
run_jobs <- function(jobs) {   # jobs: list of list(id, dd); fits in parallel, stops if any fit failed
  res <- mclapply(jobs, \(j) {
    t0 <- Sys.time(); r <- fit(j$dd)
    message(sprintf("done %s (%.1f min)", j$id, as.numeric(difftime(Sys.time(), t0, units = "mins")))); r
  }, mc.cores = sc$workers, mc.preschedule = FALSE)
  bad <- vapply(res, \(r) inherits(r, "try-error") || is.null(r), logical(1))
  if (any(bad)) stop("failed fits: ", paste(vapply(jobs[bad], `[[`, "", "id"), collapse = ", "), "\n",
                     paste(unique(unlist(lapply(res[bad], as.character))), collapse = "\n"))
  setNames(res, vapply(jobs, `[[`, "", "id"))
}

# Main fits ----
contrasts <- c("AnyDisease", setdiff(sort(unique(counts$DISEASE)), "Healthy"))
comparisons <- list(); main <- list()
for (cls in sc$classes) for (d in contrasts) {
  id <- paste(cls, d); dd <- paired(filter(counts, ol_level1 == cls), d)
  n <- dd |> distinct(batch, DISEASE) |> count(DISEASE, .drop = FALSE)
  ok <- nrow(n) == 2 && min(n$n) >= sc$min_samples_per_arm
  comparisons[[id]] <- tibble(class = cls, contrast = d, n_datasets = n_distinct(dd$DATASET),
                              datasets = paste(sort(unique(dd$DATASET)), collapse = ";"),
                              n_healthy = sum(n$n[n$DISEASE == "Healthy"]), n_disease = sum(n$n[n$DISEASE != "Healthy"]),
                              fitted = ok)
  if (ok) main[[id]] <- list(id = id, cls = cls, d = d, dd = dd)
}
message(length(main), " main fits, ", sc$workers, " workers x ", sc$cores_per_fit, " cores")
res_main <- run_jobs(main)
results <- lapply(main, \(j) mutate(res_main[[j$id]], class = j$cls, contrast = j$d, .before = 1))
used <- lapply(main, \(j) mutate(j$dd, class = j$cls, contrast = j$d, DISEASE = as.character(DISEASE)))

# LODO refits ----
lodo_jobs <- list(); hits <- list()
for (j in main) {
  h <- res_main[[j$id]]$cell_group[res_main[[j$id]]$c_FDR < sc$fdr]
  if (length(h) == 0 || n_distinct(j$dd$DATASET) < sc$lodo_min_datasets) next
  hits[[j$id]] <- h
  for (ds in unique(j$dd$DATASET)) {
    d2 <- filter(j$dd, DATASET != ds)
    n2 <- d2 |> distinct(batch, DISEASE) |> count(DISEASE)
    if (nrow(n2) < 2 || min(n2$n) < sc$min_samples_per_arm) next
    lodo_jobs[[paste(j$id, ds)]] <- list(id = paste(j$id, "without", ds), main_id = j$id, cls = j$cls, d = j$d, ds = ds, dd = d2)
  }
}
message(length(lodo_jobs), " LODO fits")
res_lodo <- run_jobs(lodo_jobs)
lodo <- lapply(lodo_jobs, \(j) res_lodo[[j$id]] |> filter(cell_group %in% hits[[j$main_id]]) |>
                 mutate(class = j$cls, contrast = j$d, left_out = j$ds, .before = 1))

write_csv(bind_rows(comparisons), file.path(out, "comparisons.csv"))
write_csv(bind_rows(results), file.path(out, "sccomp_results.csv"))
write_csv(bind_rows(lodo), file.path(out, "sccomp_lodo.csv"))
write_csv(bind_rows(used), file.path(out, "counts_used.csv"))
print(bind_rows(comparisons), n = Inf, width = Inf)
bind_rows(results) |> filter(c_FDR < sc$fdr) |> arrange(class, contrast, c_FDR) |> print(n = Inf, width = Inf)
