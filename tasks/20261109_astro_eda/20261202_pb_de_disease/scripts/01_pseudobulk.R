# 01_pseudobulk.R (bg, loads the object): RNA count sums per sample (all astrocytes) and per sample x level1.
# The object's meta.data is not used; cells and labels come from the cell_meta table, sample variables from the xlsx.
source("src/io.R")
suppressPackageStartupMessages({ library(SeuratObject); library(data.table); library(Matrix); library(readxl) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(out, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = cfg$threads); setDTthreads(cfg$threads)

cm <- as.data.table(qs2::qs_read(cfg$cell_meta), keep.rownames = "cell")
xl <- as.data.table(read_excel(cfg$sample_sheet, sheet = 1))[Enrollment == "Y"]
stopifnot(!anyDuplicated(xl$batch), all(cm$batch %in% xl$batch))
cm <- merge(cm[, .(cell, batch, pop = as.character(get(cfg$pop_col)), nCount_RNA)],
            xl[, c("batch", cfg$sample_cols), with = FALSE], by = "batch", sort = FALSE)

obj <- qs2::qs_read(cfg$obj, nthreads = cfg$threads)
cat("object cells:", ncol(obj), " cell_meta cells:", nrow(cm), " in object:", sum(cm$cell %in% colnames(obj)), "\n")
stopifnot(all(cm$cell %in% colnames(obj)))
C <- LayerData(obj, assay = "RNA", layer = "counts")[, cm$cell]
rm(obj); invisible(gc())
cat("counts: genes", nrow(C), "; integer-valued =", all(C@x == round(C@x)), "; range", range(C@x), "\n")

# One column per sample x population; "all" = every astrocyte of the sample
cm2 <- rbind(cm[, .(cell, batch, pop = "all")], cm[, .(cell, batch, pop)])
cm2[, group := paste(batch, pop, sep = "|")]
g <- factor(cm2$group)
G <- sparseMatrix(i = match(cm2$cell, cm$cell), j = as.integer(g), x = 1,
                  dims = c(nrow(cm), nlevels(g)), dimnames = list(NULL, levels(g)))
counts <- C %*% G

gm <- merge(cm2[, .(n_cells = .N), by = .(group, batch, pop)],
            unique(cm[, c("batch", cfg$sample_cols), with = FALSE]), by = "batch")
gm <- gm[match(colnames(counts), group)]
gm[, lib_size := colSums(counts)]
saveRDS(list(counts = counts, groups = gm), file.path(out, "pb_counts.rds"))
cat("pseudobulk columns:", ncol(counts), "; per population:\n"); print(gm[, .N, by = pop])
