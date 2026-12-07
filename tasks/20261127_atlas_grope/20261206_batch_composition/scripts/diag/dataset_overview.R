# Per DATASET x DISEASE (printed only): batches, CELL_SORTING and REGION_L3 values from the sample sheet, and the median
# over batches of the per-batch proportion of each broad class (from results/tables/counts_long.csv).
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(readxl) })
td <- dirname(task_dir())  # this script is in scripts/diag/, so task_dir() gives scripts/
cfg <- yaml::read_yaml(file.path(td, "config.yaml"))
long <- fread(file.path(td, "results", "tables", "counts_long.csv"))
xl <- as.data.table(read_excel(cfg$sample_sheet, sheet = 1))[Enrollment == "Y", .(batch, CELL_SORTING)]

pb <- long[, .(frac = sum(frac)), by = .(batch, DATASET, DISEASE, REGION_L3, broad_class)]
med <- dcast(pb[, .(m = round(median(frac), 3)), by = .(DATASET, DISEASE, broad_class)], DATASET + DISEASE ~ broad_class, value.var = "m")
meta <- merge(unique(long[, .(batch, DATASET, DISEASE, REGION_L3)]), xl, by = "batch")[
  , .(n_batches = .N, sorting = paste(sort(unique(CELL_SORTING)), collapse = "|"), region = paste(sort(unique(REGION_L3)), collapse = "|")),
  by = .(DATASET, DISEASE)]
options(width = 250)
print(merge(meta, med, by = c("DATASET", "DISEASE"))[order(DATASET, DISEASE)], nrows = 100)
