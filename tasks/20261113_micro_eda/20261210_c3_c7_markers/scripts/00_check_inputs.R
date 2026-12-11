# Checks only: installed packages, and cell numbers per subtype and modality after the exclusions.
suppressPackageStartupMessages(library(tidyverse))
source("src/io.R")
cfg <- read_config()

pk <- c("Seurat", "presto", "clusterProfiler", "msigdbr", "msigdbdf", "fgsea", "org.Hs.eg.db",
        "ReactomePA", "enrichplot", "ggrepel", "patchwork")
print(sapply(pk, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA))

meta <- readRDS(cfg$meta) |> as_tibble()
cat("metadata:", nrow(meta), "cells\n")
meta <- meta |> filter(!DISEASE %in% cfg$exclude_diseases, !mg_level3 %in% cfg$exclude_subtypes)
cat("after disease / subtype exclusion:", nrow(meta), "cells\n")

meta |> count(mg_level2, mg_level3, DATA_MODALITY) |>
  pivot_wider(names_from = DATA_MODALITY, values_from = n, values_fill = 0) |> print(n = Inf)

# Dataset and region concentration of the two target subtypes
for (s in cfg$targets) {
  cat("\n", s, "\n")
  meta |> filter(mg_level3 == s) |> count(DATASET, sort = TRUE) |> mutate(pct = round(100 * n / sum(n), 1)) |> print(n = 10)
  meta |> filter(mg_level3 == s) |> count(REGION_L2, sort = TRUE) |> mutate(pct = round(100 * n / sum(n), 1)) |> print()
}

if (requireNamespace("msigdbr", quietly = TRUE)) {
  print(msigdbr::msigdbr_collections(), n = Inf)
}
