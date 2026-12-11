# Structure of the inputs (printed only)
source("src/io.R")
suppressPackageStartupMessages({ library(rhdf5); library(data.table) })
cfg <- read_config()

for (p in c(cfg$rna, cfg$atac)) {
  l <- h5ls(p, recursive = 2)
  cat("\n", p, "\n")
  print(l[l$group %in% c("/", "/obs", "/obsm", "/layers", "/uns", "/X"), c("group", "name", "otype", "dim")], row.names = FALSE)
}

ann <- fread(cfg$annotation, nrows = 5)
cat("\nannotation columns:\n"); print(names(ann)); print(ann[1:3])

ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1)
cat("\nsample sheet columns:\n"); print(names(ss))
cat("\nannotation file exists:", file.exists(cfg$gene_annotation), "\n")
