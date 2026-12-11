# 01_measured_counts.R (bg): measured RNA counts (merged_rna.h5ad, X = cells x genes CSR) of the astrocytes of each region,
# Health_ATAC_CNS excluded -> results/counts_<region>.rds = list(counts = dgCMatrix genes x cells, cells = cell table)
suppressPackageStartupMessages({ library(tidyverse); library(Matrix); library(rhdf5) })
source("src/io.R")
cfg <- read_config()
out <- file.path(task_dir(), "results")
dir.create(out, showWarnings = FALSE)

xl <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, all_of(cfg$sample_cols))
cells <- qs2::qs_read(cfg$cell_meta) |> as_tibble(rownames = "cell") |>
  select(cell, batch, astro_region, level1, level2) |> left_join(xl, by = "batch") |>
  filter(!DATASET %in% cfg$exclude_dataset)

h5 <- H5Fopen(cfg$measured_h5ad, flags = "H5F_ACC_RDONLY")
obs <- h5read(h5, "obs/_index")
genes <- h5read(h5, "var/_index")
indptr <- as.numeric(h5read(h5, "X/indptr", bit64conversion = "double"))  # int64; 4.4e9 non-zeros
cells$row <- match(cells$cell, obs)  # 1-based row in X
cat("cells:", nrow(cells), " without measured RNA:", sum(is.na(cells$row)), "\n")
stopifnot(!anyNA(cells$row))

# One contiguous block of X per sample (cells of a sample are adjacent in the h5ad), then keep the astrocyte rows
read_block <- function(rows) {
  lo <- indptr[min(rows)]; hi <- indptr[max(rows) + 1]
  ip <- indptr[min(rows):(max(rows) + 1)] - lo
  # hyperslab read (start / count) is much faster than index = list(...)
  x <- as.numeric(h5read(h5, "X/data", start = lo + 1, count = hi - lo))
  j <- as.integer(h5read(h5, "X/indices", start = lo + 1, count = hi - lo))
  # CSR of the block = CSC of its transpose (genes x cells)
  m <- new("dgCMatrix", i = j, p = as.integer(ip), x = x, Dim = c(length(genes), length(ip) - 1L))
  m[, rows - min(rows) + 1L, drop = FALSE]
}

for (r in c("Tel", "Mid")) {
  cr <- filter(cells, astro_region == r)
  blocks <- cr |> group_by(batch) |> group_split()
  mats <- map(blocks, \(b) read_block(b$row), .progress = r)
  counts <- do.call(cbind, mats)
  cr <- bind_rows(blocks)
  dimnames(counts) <- list(genes, cr$cell)
  stopifnot(all(counts@x == round(counts@x)))
  cat(r, ": genes", nrow(counts), " cells", ncol(counts), " nnz", length(counts@x), "\n")
  saveRDS(list(counts = counts, cells = select(cr, -row)), file.path(out, paste0("counts_", r, ".rds")))
}
