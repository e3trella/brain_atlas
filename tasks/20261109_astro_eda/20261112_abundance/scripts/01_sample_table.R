# 01_sample_table.R: sample metadata from the updated sample sheet and cell counts per sample and label
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
cfg <- read_config(); td <- task_dir(); setDTthreads(cfg$threads)
tb <- file.path(td, "results", "tables"); dir.create(tb, recursive = TRUE, showWarnings = FALSE)

xs <- as.data.table(readxl::read_excel(cfg$sample_sheet, sheet = 1, guess_max = 5000))[Enrollment == "Y"]
stopifnot(!anyDuplicated(xs$DONOR_ID))
cm <- readRDS(cfg$cell_meta)
lab <- readRDS(cfg$cell_labels)
cells <- merge(cm[, .(cell, sample = batch)], lab[, c("cell", "astro_region", cfg$label_cols), with = FALSE], by = "cell")
stopifnot(nrow(cells) == nrow(cm), all(cells$sample %in% xs$DONOR_ID))

# Samples whose AGE / Gender / DISEASE in the object differ from the sample sheet
old <- unique(cm[, .(sample = batch, AGE = as.numeric(as.character(AGE)), Gender = as.character(Gender), DISEASE = as.character(DISEASE))])
stopifnot(!anyDuplicated(old$sample))
new <- xs[, .(sample = DONOR_ID, DATASET, AGE = as.numeric(AGE), Gender, DISEASE)]
ch <- merge(old, new, by = "sample", suffixes = c("_rds", "_xlsx"))
neq <- function(a, b) is.na(a) != is.na(b) | (!is.na(a) & !is.na(b) & a != b)
ch <- ch[neq(AGE_rds, AGE_xlsx) | neq(Gender_rds, Gender_xlsx) | neq(DISEASE_rds, DISEASE_xlsx)]
fwrite(ch, file.path(tb, "metadata_changes.csv"))
cat(nrow(ch), "samples differ between the object and the sample sheet\n")

# Sample table: all sample-level variables come from the sample sheet
sm <- merge(cells[, .(n_cells = .N), by = .(sample, astro_region)],
            xs[, c(.(sample = DONOR_ID, DATASET = DATASET, DISEASE = DISEASE, AGE = as.numeric(AGE), Gender = Gender,
                     DATA_MODALITY = DATA_MODALITY, WG_TYPE = WG_TYPE), mget(unlist(cfg$region_cols)))], by = "sample")
stopifnot(!anyDuplicated(sm$sample), !anyNA(sm[, .(DISEASE, AGE, Gender, REGION_L3)]))
sm[, stratum := paste(DATASET, REGION_L3, sep = " | ")]
saveRDS(sm, file.path(tb, "sample_meta.rds")); fwrite(sm, file.path(tb, "sample_meta.csv"))

# Cells per sample and label; level2 labels are filled with 0 only within their own region branch
cnt <- rbindlist(lapply(cfg$label_cols, function(lc) {
  x <- cells[, .N, by = .(sample, astro_region, label = as.character(get(lc)))]
  g <- unique(x[, .(astro_region, label)])[unique(x[, .(astro_region, sample)]), on = "astro_region", allow.cartesian = TRUE]
  x <- x[g, on = .(sample, astro_region, label)][is.na(N), N := 0L]
  x[, `:=`(n_sample = sum(N), prop = N / sum(N)), by = sample][, label_col := lc][]
}))[, astro_region := NULL]
saveRDS(cnt, file.path(tb, "sample_label_counts.rds")); fwrite(cnt, file.path(tb, "sample_label_counts.csv"))

ok <- sm[n_cells >= cfg$min_cells_sample]
cat(nrow(sm), "samples,", nrow(ok), "with >=", cfg$min_cells_sample, "astrocytes\n")
fwrite(dcast(ok[, .N, by = .(astro_region, stratum, DISEASE)], astro_region + stratum ~ DISEASE, value.var = "N", fill = 0),
       file.path(tb, "samples_per_stratum_disease.csv"))
fwrite(sm[, .(samples = .N, samples_tested = sum(n_cells >= cfg$min_cells_sample), cells = sum(n_cells)),
          by = c("astro_region", unlist(cfg$region_cols), "DISEASE")][order(astro_region, REGION_L1, REGION_L2, REGION_L3, DISEASE)],
       file.path(tb, "samples_per_region_disease.csv"))
