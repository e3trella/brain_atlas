# Summary of the cell metadata and the sample sheet (does not load the object)
suppressPackageStartupMessages({ library(data.table); library(readxl) })

cm <- qs2::qs_read("data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.cell_meta_20261201.qs2")
dt <- as.data.table(cm, keep.rownames = "cell")
cat("cells:", nrow(dt), " samples:", uniqueN(dt$batch), " rownames == _index:", all(dt$cell == dt[["_index"]]), "\n")

cat("\n== level1 x level2 x level3\n")
print(dt[, .N, by = .(astro_region, level1, level3, level2)][order(astro_region, level1, level3, -N)], nrows = 100)

xl <- as.data.table(read_excel("data/metadata/2026-11-11_brain_atlas.xlsx", sheet = 1))
cat("\n== xlsx columns:", names(xl), "\n")
xl <- xl[Enrollment == "Y"]
cat("enrolled rows:", nrow(xl), " unique DONOR_ID:", uniqueN(xl$batch), "\n")
cat("batches in meta not in xlsx:", setdiff(unique(dt$batch), xl$batch), "\n")
cat("enrolled samples without cells here:", length(setdiff(xl$batch, dt$batch)), "\n")
print(xl[!batch %in% dt$batch, .N, by = .(DATASET, DISEASE)][order(DATASET)])

dt <- merge(dt, xl[, .(batch, DATASET, DISEASE, DATA_MODALITY, REGION_L1, REGION_L3, AGE, Gender)], by = "batch")

cat("\n== cells / samples per DATASET x DISEASE\n")
print(dcast(dt[, .(txt = sprintf("%d/%d", .N, uniqueN(batch))), by = .(DATASET, DISEASE)],
            DATASET ~ DISEASE, value.var = "txt", fill = ""), nrows = 100, width = 250)

cat("\n== DATA_MODALITY and region per DATASET\n")
print(dt[, .(n_cells = .N, n_samples = uniqueN(batch)), by = .(DATASET, DATA_MODALITY, astro_region)][order(DATASET)], nrows = 100)

cat("\n== REGION_L3 per DATASET x DISEASE (samples)\n")
print(dcast(dt[, .(n = uniqueN(batch)), by = .(DATASET, REGION_L3, DISEASE)], DATASET + REGION_L3 ~ DISEASE, value.var = "n", fill = 0),
      nrows = 200, width = 250)

cat("\n== astrocytes per sample, quantiles\n")
print(quantile(dt[, .N, by = batch]$N, c(0, .05, .1, .25, .5, .75, 1)))
