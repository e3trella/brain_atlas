# Build the region hierarchy (REGION_L1-L4) for the enrolled samples from SUB_REGION_PRECISE.
# Run: Rscript tasks/20261112_region_hierarchy/scripts/01_region_map.R
suppressMessages(library(dplyr))
source("src/io.R")

cfg <- read_config()
out_dir <- file.path(task_dir(), "results")
dir.create(out_dir, showWarnings = FALSE)

meta <- readxl::read_excel(cfg$metadata, sheet = cfg$sheet, guess_max = 10000)
meta <- meta[!is.na(meta[[cfg$enroll_col]]) & meta[[cfg$enroll_col]] == cfg$enroll_value, ]

map <- bind_rows(cfg$regions) |>
  transmute(
    SUB_REGION_PRECISE = source,
    REGION_L1 = unlist(cfg$l2_to_l1[unlist(cfg$l3_to_l2[L3])]),
    REGION_L2 = unlist(cfg$l3_to_l2[L3]),
    REGION_L3 = L3,
    REGION_L4 = L4
  )

# Every location in the metadata must be mapped, and every mapping must be used and complete
src <- meta[[cfg$source_col]]
stopifnot(
  !anyNA(src),
  setequal(unique(src), map$SUB_REGION_PRECISE),
  !anyDuplicated(map$SUB_REGION_PRECISE),
  !anyNA(map)
)

samples <- left_join(meta, map, by = setNames("SUB_REGION_PRECISE", cfg$source_col))

summarise_level <- function(df, ...) {
  df |>
    group_by(...) |>
    summarise(
      n_samples = n(),
      n_healthy = sum(DISEASE == "Healthy"),
      n_datasets = n_distinct(DATASET),
      diseases = paste(sort(unique(DISEASE)), collapse = ";"),
      .groups = "drop"
    )
}

levels_l3 <- unique(map$REGION_L3)
region_map <- summarise_level(samples, REGION_L1, REGION_L2, REGION_L3, REGION_L4, SUB_REGION_PRECISE) |>
  arrange(match(SUB_REGION_PRECISE, map$SUB_REGION_PRECISE))
level_counts <- bind_rows(
  summarise_level(samples, REGION_L1) |> mutate(level = "REGION_L1", value = REGION_L1),
  summarise_level(samples, REGION_L1, REGION_L2) |> mutate(level = "REGION_L2", value = REGION_L2),
  summarise_level(samples, REGION_L1, REGION_L2, REGION_L3) |> mutate(level = "REGION_L3", value = REGION_L3)
) |>
  arrange(level, match(REGION_L3, levels_l3)) |>
  select(level, value, n_samples, n_healthy, n_datasets, diseases)

readr::write_tsv(region_map, file.path(out_dir, "region_map.tsv"))
readr::write_tsv(level_counts, file.path(out_dir, "region_level_counts.tsv"))

cat("samples:", nrow(samples), " locations:", nrow(region_map), "\n")
print(as.data.frame(level_counts), right = FALSE)
