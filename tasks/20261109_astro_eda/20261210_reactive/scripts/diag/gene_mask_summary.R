# Summary of the measured-RNA gene masks (results/diag/gene_mask.csv.gz from gene_mask.py) per region (printed only)
suppressPackageStartupMessages(library(tidyverse))
source("src/io.R")
td <- dirname(task_dir())
cfg <- yaml::read_yaml(file.path(td, "config.yaml"))

m <- read_csv(file.path(td, "results/diag/gene_mask.csv.gz"), show_col_types = FALSE) |> column_to_rownames("...1") |> as.matrix()
xl <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, DATASET)
smp <- qs2::qs_read(cfg$cell_meta) |> as_tibble() |> distinct(batch, astro_region) |> left_join(xl, by = "batch") |>
  filter(DATASET != "Health_ATAC_CNS")
cat("astro samples:", nrow(smp), " without mask:", setdiff(smp$batch, colnames(m)), "\n")

cat("\n== measured genes per sample, by dataset\n")
tibble(batch = colnames(m), n = colSums(m)) |> inner_join(smp, by = "batch") |>
  group_by(astro_region, DATASET) |> summarise(samples = n(), min = min(n), median = median(n), max = max(n), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

cat("\n== genes measured in all / >= 95% / >= 90% of the region's samples\n")
for (r in c("Tel", "Mid")) {
  f <- rowMeans(m[, smp$batch[smp$astro_region == r]])
  cat(r, ":", sum(f == 1), "/", sum(f >= .95), "/", sum(f >= .9), "of", nrow(m), "\n")
}

g <- c("CHI3L1", "SERPINA3", "C3", "CD44", "OSMR", "SOCS3", "STAT3", "CP", "CCL2", "GBP1", "GBP2", "IFITM3", "HGF", "ANXA1",
       "GRM3", "SLC1A2", "WIF1", "GPC5", "GFAP", "AQP4")
cat("\n== fraction of region samples where the gene is measured\n")
sapply(c("Tel", "Mid"), \(r) round(rowMeans(m[g, smp$batch[smp$astro_region == r]]), 2)) |> print()
