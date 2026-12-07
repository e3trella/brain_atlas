# 06_measured_rds.R: measured-RNA pseudobulk (05_pseudobulk_measured.py) -> results/measured/pb_counts.rds,
# same structure as results/pb_counts.rds so that 02_de.R and 03_summary_plots.R can run on it (argument `measured`).
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(readxl) })
cfg <- read_config(); out <- file.path(task_dir(), "results", "measured")

counts <- as(readMM(file.path(out, "pb_counts.mtx")), "CsparseMatrix")
gm <- fread(file.path(out, "pb_groups.csv"))
dimnames(counts) <- list(fread(file.path(out, "pb_genes.csv"))$gene, gm$group)
xl <- as.data.table(read_excel(cfg$sample_sheet, sheet = 1))[Enrollment == "Y"]
gm <- merge(gm, xl[, c("batch", cfg$sample_cols), with = FALSE], by = "batch", sort = FALSE)[match(colnames(counts), group)]
gm[, lib_size := colSums(counts)]
saveRDS(list(counts = counts, groups = gm), file.path(out, "pb_counts.rds"))
cat("genes", nrow(counts), " columns", ncol(counts), " samples", uniqueN(gm$batch), "\n")
