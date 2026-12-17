# 04b_sccomp_age.R (bg): sensitivity of the sccomp state composition to age. Same counts and pairing as 04_sccomp.R
# (results/sccomp/counts_used.csv), samples with known AGE only; `~ DISEASE + age10 + (1 | DATASET)` with age10 = AGE / 10
# centred. Fitted for the class x contrast models of 04_sccomp.R that had at least one state with c_FDR < fdr.
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(readr); library(sccomp) })
cfg <- read_config(); sc <- cfg$sccomp
out <- file.path(task_dir(), "results", "sccomp")
ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> transmute(batch, AGE = as.numeric(AGE))
used <- read_csv(file.path(out, "counts_used.csv"), show_col_types = FALSE) |> left_join(ss, by = "batch") |>
  mutate(abundance = as.integer(abundance))
res0 <- read_csv(file.path(out, "sccomp_results.csv"), show_col_types = FALSE)
todo <- res0 |> filter(c_FDR < sc$fdr) |> distinct(class, contrast)

res <- list()
for (k in seq_len(nrow(todo))) {
  cls <- todo$class[k]; d <- todo$contrast[k]
  dd <- used |> filter(class == cls, contrast == d, !is.na(AGE)) |>
    mutate(DISEASE = factor(DISEASE, levels = c("Healthy", d)), age10 = (AGE - mean(AGE)) / 10)
  n <- dd |> distinct(batch, DISEASE) |> count(DISEASE)
  if (nrow(n) < 2 || min(n$n) < sc$min_samples_per_arm) next
  message("fitting ", cls, " ", d, " with age")
  f <- if (n_distinct(dd$DATASET) > 1) ~ DISEASE + age10 + (1 | DATASET) else ~ DISEASE + age10
  r <- sccomp_estimate(dd, formula_composition = f, sample = "batch", cell_group = "cell_group", abundance = "abundance",
                       inference_method = sc$inference_method, cores = cfg$threads, mcmc_seed = cfg$seed,
                       output_directory = tempdir(), verbose = FALSE) |>
    sccomp_remove_outliers(cores = cfg$threads, mcmc_seed = cfg$seed, output_directory = tempdir(), verbose = FALSE) |>
    sccomp_test(test_composition_above_logit_fold_change = sc$logit_fold_change) |>
    filter(factor %in% c("DISEASE", "age10")) |>
    select(cell_group, factor, parameter, c_lower, c_effect, c_upper, c_FDR)
  res[[k]] <- mutate(r, class = cls, contrast = d, n_samples = n_distinct(dd$batch), .before = 1)
}
res <- bind_rows(res)
write_csv(res, file.path(out, "sccomp_age_adjusted.csv"))
print(res |> filter(c_FDR < sc$fdr), n = Inf, width = Inf)
