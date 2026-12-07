# Summary of the astrocyte cell metadata and its match with the sample sheet (prints only; writes nothing).
#
# Run: Rscript tasks/20261202_astro_sccomp/scripts/00_inspect_meta.R

suppressPackageStartupMessages({
  library(dplyr)
})

meta_file <- "data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.cell_meta_20261201.qs2"
m <- qs2::qs_read(meta_file)
cat("class:", class(m), " dim:", dim(m), "\n")
cat("rownames head:", head(rownames(m), 3), "\n\n")
str(m, list.len = 100, vec.len = 2)

show <- function(x) print(table(x, useNA = "ifany"))
for (col in intersect(c("astro_region", "level1", "level2", "REGION_L1", "DISEASE", "DATASET", "DATA_MODALITY"), colnames(m))) {
  cat("\n----", col, "\n"); show(m[[col]])
}

cat("\n---- level3\n"); show(m$level3)
cat("\n---- astro_region x level1\n"); print(table(m$astro_region, m$level1, useNA = "ifany"))
cat("\n---- level2 x level1\n"); print(table(droplevels(m$level2), m$level1, useNA = "ifany"))
cat("\n---- level2 x level3\n"); print(table(droplevels(m$level2), m$level3, useNA = "ifany"))

# Sample sheet (key column is `batch`)
xl <- readxl::read_excel("data/metadata/2026-11-11_brain_atlas.xlsx", sheet = 1) |> filter(Enrollment == "Y")
cat("\n---- sample sheet: enrolled rows", nrow(xl), " unique batch", n_distinct(xl$batch), "\n")
b <- unique(as.character(m$batch))
cat("batches in meta:", length(b), " not in sheet:", sum(!b %in% xl$batch), "\n")
print(head(setdiff(b, xl$batch)))

samp <- m |>
  count(batch, astro_region, name = "n_cells") |>
  left_join(xl |> select(batch, DATASET, DISEASE, REGION_L1, REGION_L3, DATA_MODALITY), by = "batch")
cat("\nsamples with >1 astro_region:", sum(duplicated(samp$batch)), "\n")
cat("\n---- region x REGION_L1 (samples)\n"); print(table(samp$astro_region, samp$REGION_L1))
cat("\n---- cells per sample\n"); print(summary(samp$n_cells))
cat("samples < 50 cells:", sum(samp$n_cells < 50), "\n")

for (r in levels(m$astro_region)) {
  s <- filter(samp, astro_region == r)
  cat("\n==== ", r, ": samples (>= 50 cells) per DATASET x DISEASE\n")
  print(as.data.frame.matrix(table(s$DATASET[s$n_cells >= 50], s$DISEASE[s$n_cells >= 50])))
  cat("\n---- all samples (any cell number) per DISEASE\n"); print(table(s$DISEASE))
  cat("\n---- samples (>= 50 cells) per DATASET x REGION_L3 x DISEASE, datasets with > 1 region\n")
  multi <- s |> filter(n_cells >= 50) |> distinct(DATASET, REGION_L3) |> count(DATASET) |> filter(n > 1) |> pull(DATASET)
  s |> filter(n_cells >= 50, DATASET %in% multi) |> count(DATASET, REGION_L3, DISEASE) |> as.data.frame() |> print()
}
