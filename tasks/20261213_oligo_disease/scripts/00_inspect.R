# 00_inspect.R: lineage cells per sample, dataset and disease (printed only).
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
cfg <- read_config()

ann <- data.table::fread(cfg$annotation, select = c("batch", cfg$label_col)) |> tibble::as_tibble()
ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, all_of(cfg$sample_cols))

lin <- ann |>
  filter(.data[[cfg$label_col]] %in% cfg$lineage) |>
  mutate(cls = unlist(cfg$lineage_short)[.data[[cfg$label_col]]]) |>
  left_join(ss, by = "batch")
cat("lineage cells:", nrow(lin), " samples:", n_distinct(lin$batch), "\n")
print(count(lin, cls))

per_sample <- lin |>
  count(batch, DATASET, DISEASE, DATA_MODALITY, cls) |>
  pivot_wider(names_from = cls, values_from = n, values_fill = 0) |>
  mutate(total = OPC + COP + Oligo)
cat("\nlineage cells per sample: \n"); print(summary(per_sample$total))
cat("samples with total >= cap", cfg$cap_per_sample, ":", sum(per_sample$total >= cfg$cap_per_sample), "\n")
cat("expected subsample size:", sum(pmin(per_sample$total, cfg$cap_per_sample)), "\n")
cat("expected subsample size without excluded datasets:",
    sum(pmin(per_sample$total[!per_sample$DATASET %in% cfg$exclude_dataset], cfg$cap_per_sample)), "\n\n")

per_sample |>
  group_by(DATASET, DISEASE) |>
  summarise(samples = n(), med_total = median(total), med_OPC = median(OPC), med_COP = median(COP),
            med_Oligo = median(Oligo), n_ge100 = sum(total >= 100), modality = first(DATA_MODALITY),
            .groups = "drop") |>
  print(n = Inf, width = Inf)
