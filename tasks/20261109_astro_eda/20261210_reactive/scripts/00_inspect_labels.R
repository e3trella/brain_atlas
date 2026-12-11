# Summary of the current level1 / level2 / level3 labels (does not load the object)
suppressPackageStartupMessages(library(tidyverse))
source("src/io.R")
cfg <- read_config()

cm <- qs2::qs_read(cfg$cell_meta) |> as_tibble(rownames = "cell")
cat("cells:", nrow(cm), " samples:", n_distinct(cm$batch), "\n")
cat("columns:", names(cm), "\n\n")
glimpse(cm)

xl <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, all_of(cfg$sample_cols))
cm <- left_join(cm, xl, by = "batch")
cat("\ncells without sample info:", sum(is.na(cm$DATASET)), "\n")

pr <- function(x) print(x, n = Inf, width = Inf)

cat("\n== level1 x level3 x level2 by astro_region\n")
cm |> count(astro_region, level1, level3, level2) |> arrange(astro_region, level1, level3, desc(n)) |> pr()

cat("\n== level1 totals\n")
cm |> count(level1) |> mutate(pct = round(100 * n / sum(n), 1)) |> pr()

cat("\n== level1 % within DATASET (cells, samples)\n")
cm |> count(DATASET, level1) |> group_by(DATASET) |> mutate(N = sum(n), pct = round(100 * n / N, 1)) |> ungroup() |>
  select(DATASET, N, level1, pct) |> pivot_wider(names_from = level1, values_from = pct, values_fill = 0) |> arrange(desc(Reactive)) |> pr()

cat("\n== share of each level1 label coming from each DATASET (% of the label's cells)\n")
cm |> count(level1, DATASET) |> group_by(level1) |> mutate(pct = round(100 * n / sum(n), 1)) |> ungroup() |>
  select(-n) |> pivot_wider(names_from = level1, values_from = pct, values_fill = 0) |> arrange(desc(Reactive)) |> pr()

cat("\n== Reactive % per sample, by DATASET x DISEASE (median over samples with >= 20 astrocytes)\n")
cm |> group_by(DATASET, DISEASE, batch) |> summarise(n = n(), react = mean(level1 == "Reactive"), .groups = "drop") |>
  filter(n >= 20) |> group_by(DATASET, DISEASE) |>
  summarise(samples = n(), median_pct = round(100 * median(react), 1), q75_pct = round(100 * quantile(react, .75), 1),
            max_pct = round(100 * max(react), 1), .groups = "drop") |> pr()

cat("\n== Reactive cells by DATA_MODALITY\n")
cm |> count(DATA_MODALITY, level1) |> group_by(DATA_MODALITY) |> mutate(pct = round(100 * n / sum(n), 1)) |> ungroup() |> pr()

cat("\n== Reactive: top samples by cell count\n")
cm |> filter(level1 == "Reactive") |> count(batch, DATASET, DISEASE, level2, sort = TRUE) |> head(30) |> pr()
