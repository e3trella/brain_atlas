# Print-only summary of results/sccomp_merged (final labels) and the first-round results/sccomp.
suppressPackageStartupMessages(library(tidyverse))
source("src/io.R")
td <- task_dir()
options(width = 200, pillar.sigfig = 3)

res <- read_csv(file.path(td, "results/sccomp_merged/sccomp_results.csv"), show_col_types = FALSE)
lodo <- read_csv(file.path(td, "results/sccomp_merged/sccomp_lodo.csv"), show_col_types = FALSE)

lodo_sum <- lodo |>
  left_join(select(res, class, contrast, cell_group, full_effect = c_effect), by = c("class", "contrast", "cell_group")) |>
  group_by(class, contrast, cell_group) |>
  summarise(n_lodo = n(), lodo_same_sign = sum(sign(c_effect) == sign(full_effect)),
            lodo_sig = sum(c_FDR < 0.05 & sign(c_effect) == sign(full_effect)),
            lodo_min = min(c_effect), lodo_max = max(c_effect), .groups = "drop")

tab <- res |>
  left_join(lodo_sum, by = c("class", "contrast", "cell_group")) |>
  mutate(sig = c_FDR < 0.05) |>
  select(class, contrast, cell_group, c_lower, c_effect, c_upper, c_FDR, c_rhat, n_lodo, lodo_sig, lodo_min, lodo_max)

cat("max rhat:", max(res$c_rhat), " max lodo rhat:", max(lodo$c_rhat), "\n\n")
for (cl in unique(tab$class)) {
  cat("=====", cl, "=====\n")
  tab |> filter(class == cl) |> select(-class) |> arrange(cell_group, contrast) |> print(n = Inf)
}

cat("\n===== significant (FDR < 0.05) count per cell_group x direction =====\n")
tab |> filter(c_FDR < 0.05, contrast != "AnyDisease") |>
  mutate(dir = if_else(c_effect > 0, "up", "down")) |>
  group_by(class, cell_group) |>
  summarise(up = paste(contrast[dir == "up"], collapse = ","), down = paste(contrast[dir == "down"], collapse = ","), .groups = "drop") |>
  print(n = Inf)

old <- read_csv(file.path(td, "results/sccomp/sccomp_results.csv"), show_col_types = FALSE)
cat("\n===== first round, AnyDisease, Oligo/OPC =====\n")
old |> filter(contrast == "AnyDisease", class %in% c("Oligo", "OPC")) |>
  select(class, cell_group, c_lower, c_effect, c_upper, c_FDR) |> arrange(class, desc(c_effect)) |> print(n = Inf)
