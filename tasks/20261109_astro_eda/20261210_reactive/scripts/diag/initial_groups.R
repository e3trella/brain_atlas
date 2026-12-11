# Initial groups per region from the current labels and how many samples allow a within-sample comparison (printed only)
suppressPackageStartupMessages(library(tidyverse))
source("src/io.R")
cfg <- yaml::read_yaml(file.path(dirname(task_dir()), "config.yaml"))

stress <- c("Tel_Stress_HSP", "Tel_Stress_Striatal_MT", "Mid_Stress_HSP_IEG")
xl <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, DATASET)
cm <- qs2::qs_read(cfg$cell_meta) |> as_tibble() |> left_join(xl, by = "batch") |>
  filter(DATASET != "Health_ATAC_CNS") |>
  mutate(group = case_when(level2 %in% stress ~ "Stress", .default = as.character(level1)))
pr <- function(x) print(as.data.frame(x), row.names = FALSE)

cat("== cells per region x initial group (Health_ATAC_CNS excluded)\n")
cm |> count(astro_region, group) |> pivot_wider(names_from = group, values_from = n) |> pr()

cat("\n== Reactive (non-stress): top sample share per region\n")
cm |> filter(group == "Reactive") |> count(astro_region, batch, DATASET) |> group_by(astro_region) |>
  mutate(pct = round(100 * n / sum(n), 1)) |> slice_max(n, n = 3) |> pr()

for (m in c(10, 20, 50)) {
  cat("\n== samples with >=", m, "Reactive and >=", m, "Homeostatic cells (and with >=", m, "of Homeostatic + GFAP-high)\n")
  cm |> count(astro_region, DATASET, batch, group) |> pivot_wider(names_from = group, values_from = n, values_fill = 0) |>
    group_by(astro_region) |>
    summarise(samples = n(),
              vs_homeo = sum(Reactive >= m & Homeostatic >= m),
              vs_homeo_datasets = n_distinct(DATASET[Reactive >= m & Homeostatic >= m]),
              vs_nonreact = sum(Reactive >= m & (Homeostatic + `GFAP-high`) >= m),
              vs_nonreact_datasets = n_distinct(DATASET[Reactive >= m & (Homeostatic + `GFAP-high`) >= m]),
              reactive_cells_in_these = sum(Reactive[Reactive >= m & Homeostatic >= m])) |> pr()
}

cat("\n== Reactive (non-stress) level2 composition per region\n")
cm |> filter(group == "Reactive") |> count(astro_region, level2) |> group_by(astro_region) |>
  mutate(pct = round(100 * n / sum(n), 1)) |> pr()
