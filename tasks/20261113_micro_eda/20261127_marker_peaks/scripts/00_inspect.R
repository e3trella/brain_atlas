# 00_inspect.R: how many peaks map to each marker gene (closest gene), and the metadata columns used for filtering.
# Reads only small files (peak annotation, metadata); does not load the Seurat object.
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
cfg <- read_config()

genes <- unlist(yaml::read_yaml(cfg$dotplot_config)$gene_blocks, use.names = FALSE)
a <- fread(cfg$peak_annot)
cat("peaks:", nrow(a), "| no closest gene:", sum(is.na(a$closest_gene) | a$closest_gene == ""), "\n")
print(summary(a$distance))
x <- a[closest_gene %in% genes]
s <- x[, .(n = .N, n_d0 = sum(distance == 0), n_le10k = sum(distance <= 1e4), max_dist = max(distance)), by = closest_gene]
s <- s[match(genes, closest_gene)][, gene := genes]
print(s[, .(gene, n, n_d0, n_le10k, max_dist)], nrows = 100)
cat("marker genes:", length(genes), "| with >= 1 peak:", sum(!is.na(s$n)), "| peaks:", nrow(x), "\n")

md <- readRDS(cfg$meta)
cat("\nmeta:", class(md), dim(md), "\n")
print(table(md$DATA_MODALITY))
print(table(md$DISEASE))
print(table(md$mg_level3))
print(summary(md$nCount_ATAC))
