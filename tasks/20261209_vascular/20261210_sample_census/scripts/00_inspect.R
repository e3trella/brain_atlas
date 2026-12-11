# Structure of the inputs (printed only)
source("src/io.R")
suppressPackageStartupMessages(library(dplyr))
cfg <- read_config()

ann <- tibble::as_tibble(data.table::fread(cfg$annotation))
cat("annotation:", nrow(ann), "cells\n")
print(count(ann, .data[[cfg$label_col]], sort = TRUE), n = Inf)

ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1)
cat("\nsample sheet:", dim(ss), "\n")
print(names(ss))
print(count(ss, Enrollment))

mg <- readRDS(cfg$mg_meta)
cat("\nmicroglia meta:", dim(mg), "\n")
print(names(mg))
cat("microglia cell names in annotation:", mean(mg$cell %in% ann[[1]]), "\n")
