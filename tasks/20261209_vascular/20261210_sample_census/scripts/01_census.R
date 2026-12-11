# Vascular and Fibroblast cells per sample, with sample covariates and microglia counts
source("src/io.R")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(forcats)
})
cfg <- read_config()
out <- task_dir()
dir.create(file.path(out, "results/tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "results/plots"), recursive = TRUE, showWarnings = FALSE)

ann <- tibble::as_tibble(data.table::fread(cfg$annotation, select = c(cfg$sample_col, cfg$label_col)))
names(ann) <- c("batch", "label")

ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |>
  filter(Enrollment == "Y") |>
  select(batch, DATASET, DISEASE, DATA_MODALITY, CELL_SORTING, WG_TYPE, REGION_L2, REGION_L3, AGE, Gender)
stopifnot(!anyDuplicated(ss$batch))
cat("annotation batches not in sample sheet:", setdiff(unique(ann$batch), ss$batch), "\n")
cat("sample sheet batches without cells:", length(setdiff(ss$batch, ann$batch)), "\n")

mg <- readRDS(cfg$mg_meta) |>
  as_tibble() |>
  filter(!mg_level3 %in% cfg$mg_exclude) |>
  count(batch, name = "n_microglia")

census <- ann |>
  summarise(n_total = n(),
            n_vascular = sum(label == "Vascular"),
            n_fibroblast = sum(label == "Fibroblast"),
            .by = batch) |>
  mutate(n_vasc_fib = n_vascular + n_fibroblast,
         pct_vascular = 100 * n_vascular / n_total,
         pct_fibroblast = 100 * n_fibroblast / n_total) |>
  right_join(ss, by = "batch") |>
  left_join(mg, by = "batch") |>
  mutate(across(starts_with("n_"), \(x) replace_na(x, 0L))) |>
  arrange(DATASET, desc(n_vascular))
write_csv(census, file.path(out, "results/tables/sample_census.csv"))

# Samples passing a minimum cell number, per grouping variable
th <- cfg$thresholds
summarise_by <- function(d, var) {
  d |>
    summarise(n_samples = n(),
              cells_vascular = sum(n_vascular),
              cells_fibroblast = sum(n_fibroblast),
              median_vascular = median(n_vascular),
              median_fibroblast = median(n_fibroblast),
              median_pct_vascular = round(median(pct_vascular, na.rm = TRUE), 2),
              median_pct_fibroblast = round(median(pct_fibroblast, na.rm = TRUE), 2),
              across(c(n_vascular, n_fibroblast, n_vasc_fib),
                     list(ge20 = \(x) sum(x >= 20), ge50 = \(x) sum(x >= 50))),
              .by = all_of(var)) |>
    arrange(desc(cells_vascular))
}
for (v in c("DATASET", "DISEASE", "DATA_MODALITY", "CELL_SORTING", "REGION_L2")) {
  write_csv(summarise_by(census, v), file.path(out, "results/tables", paste0("by_", v, ".csv")))
}
# Dataset x disease: the unit of a within-dataset disease comparison
write_csv(summarise_by(census, c("DATASET", "DISEASE")), file.path(out, "results/tables/by_DATASET_DISEASE.csv"))

# Overall: samples with >= k cells
thr_tab <- expand_grid(min_cells = th, type = c("n_vascular", "n_fibroblast", "n_vasc_fib")) |>
  rowwise() |>
  mutate(n_samples = sum(census[[type]] >= min_cells),
         n_datasets = n_distinct(census$DATASET[census[[type]] >= min_cells])) |>
  ungroup()
write_csv(thr_tab, file.path(out, "results/tables/samples_by_threshold.csv"))
print(thr_tab, n = Inf)
print(summary(census[c("n_total", "n_vascular", "n_fibroblast", "n_microglia", "pct_vascular", "pct_fibroblast")]))

# Plots
long <- census |>
  select(batch, DATASET, DISEASE, n_vascular, n_fibroblast) |>
  pivot_longer(c(n_vascular, n_fibroblast), names_to = "type", values_to = "n_cells") |>
  mutate(type = recode(type, n_vascular = "Vascular", n_fibroblast = "Fibroblast"),
         DATASET = fct_reorder(DATASET, n_cells, median))

p1 <- ggplot(long, aes(n_cells + 1, DATASET, colour = DISEASE)) +
  geom_vline(xintercept = c(20, 50) + 1, linetype = 2, colour = "grey60") +
  geom_point(position = position_jitter(height = 0.2, seed = 1), size = 0.8) +
  scale_x_log10() +
  facet_wrap(~type) +
  labs(x = "Cells per sample + 1 (dashed: 20, 50)", y = NULL) +
  theme_bw(base_size = 9)
ggsave(file.path(out, "results/plots/01_cells_per_sample_by_dataset.png"), p1, width = 10, height = 8, dpi = 150)

p2 <- ggplot(census, aes(n_vascular + 1, n_fibroblast + 1, colour = DATA_MODALITY)) +
  geom_point(size = 0.9) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Vascular cells + 1", y = "Fibroblast cells + 1") +
  theme_bw(base_size = 9)
ggsave(file.path(out, "results/plots/02_vascular_vs_fibroblast.png"), p2, width = 6, height = 4.5, dpi = 150)

p3 <- ggplot(census, aes(n_vascular + 1, n_microglia + 1, colour = DATA_MODALITY)) +
  geom_point(size = 0.9) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Vascular cells + 1", y = "Microglia cells + 1") +
  theme_bw(base_size = 9)
ggsave(file.path(out, "results/plots/03_vascular_vs_microglia.png"), p3, width = 6, height = 4.5, dpi = 150)
