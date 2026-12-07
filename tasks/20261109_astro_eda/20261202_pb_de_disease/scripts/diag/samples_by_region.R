# Samples per DATASET x REGION_L3 x DISEASE and astrocytes per sample (printed only)
suppressPackageStartupMessages({ library(data.table); library(readxl) })
cm <- as.data.table(qs2::qs_read("data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.cell_meta_20261201.qs2"))
xl <- as.data.table(read_excel("data/metadata/2026-11-11_brain_atlas.xlsx", sheet = 1))[Enrollment == "Y"]
dt <- merge(cm, xl[, .(batch, DATASET, DISEASE, REGION_L3, AGE, Gender, DATA_MODALITY)], by = "batch")
s <- dt[, .(n = .N), by = .(DATASET, DISEASE, REGION_L3, batch)]
print(s[, .(samples = .N, ge20 = sum(n >= 20), ge50 = sum(n >= 50), ge100 = sum(n >= 100), median_cells = as.numeric(median(n))),
        by = .(DATASET, REGION_L3, DISEASE)][order(DATASET, REGION_L3, DISEASE)], nrows = 200)
cat("\nGender values:\n"); print(xl[, .N, by = Gender])
cat("\nAGE NA:", sum(is.na(xl$AGE)), "\n")
