# Summary of Vascular cells per DATASET x DISEASE from the annotation and the sample sheet (does not read the h5ad).
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(readxl) })
cfg <- read_config()
setDTthreads(cfg$threads)

ann <- fread(cfg$annotation, select = c("V1", "batch", cfg$label_col))
setnames(ann, c("cell", "batch", "label"))
cat("annotation cells:", nrow(ann), " batches:", uniqueN(ann$batch), "\n")

xl <- as.data.table(read_excel(cfg$sample_sheet, sheet = 1))
cat("xlsx columns:", names(xl), "\n")
xl <- xl[Enrollment == "Y"]
stopifnot(!anyDuplicated(xl$batch))
cat("enrolled:", nrow(xl), " annotation batches not in enrolled xlsx:", length(setdiff(unique(ann$batch), xl$batch)), "\n")
print(setdiff(unique(ann$batch), xl$batch))

v <- merge(ann[label == cfg$cell_type], xl[, c("batch", cfg$sample_cols), with = FALSE], by = "batch", all.x = TRUE)
cat("\n", cfg$cell_type, "cells:", nrow(v), " samples:", uniqueN(v$batch), " without sample sheet row:", v[is.na(DATASET), .N], "\n")

cat("\n== DATA_MODALITY per DATASET (Vascular cells / samples)\n")
print(v[, .(n_cells = .N, n_samples = uniqueN(batch)), by = .(DATASET, DATA_MODALITY)][order(DATASET)], nrows = 200)

cat("\n== cells / samples per DATASET x DISEASE\n")
print(dcast(v[, .(txt = sprintf("%d/%d", .N, uniqueN(batch))), by = .(DATASET, DISEASE)],
            DATASET ~ DISEASE, value.var = "txt", fill = ""), nrows = 100, width = 250)

cat("\n== samples with >= 10 / 20 / 50 Vascular cells per DATASET x DISEASE\n")
ps <- v[, .N, by = .(batch, DATASET, DISEASE)]
print(ps[, .(n_samples = .N, ge10 = sum(N >= 10), ge20 = sum(N >= 20), ge50 = sum(N >= 50), median = as.numeric(median(N))),
         by = .(DATASET, DISEASE)][order(DATASET, DISEASE)], nrows = 200)

cat("\n== REGION_L3 per DATASET x DISEASE (samples), datasets with > 1 region\n")
multi <- v[, uniqueN(REGION_L3), by = DATASET][V1 > 1, DATASET]
print(v[DATASET %in% multi, .(n_samples = uniqueN(batch)), by = .(DATASET, REGION_L3, DISEASE)][order(DATASET, REGION_L3, DISEASE)],
      nrows = 200)

cat("\n== Vascular cells per sample, quantiles\n")
print(quantile(ps$N, c(0, .05, .1, .25, .5, .75, 1)))

cat("\n== enrolled samples with no Vascular cells, per DATASET x DISEASE\n")
print(xl[!batch %in% v$batch, .N, by = .(DATASET, DISEASE, DATA_MODALITY)][order(DATASET)], nrows = 200)
