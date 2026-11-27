# Summary checks before UCell scoring: modality and depth per subtype, counts type, gene coverage of the GMT.
# Prints summaries only.
#
# Run: Rscript tasks/20261125_micro_UCell/scripts/00_inspect.R

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

obj_path  <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
meta_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.cell_meta_20261113.rds"
gmt_path  <- "tasks/20261125_micro_UCell/microglia_signatures.gmt"

md <- as.data.table(readRDS(meta_path))
cat("== DISEASE ==\n"); print(md[, .N, by = DISEASE][order(-N)])
cat("== mg_level3 x DATA_MODALITY ==\n"); print(dcast(md[, .N, by = .(mg_level3, DATA_MODALITY)], mg_level3 ~ DATA_MODALITY, fill = 0))
cat("== median nFeature_RNA by mg_level3 x DATA_MODALITY ==\n")
print(dcast(md[, .(med = median(nFeature_RNA)), by = .(mg_level3, DATA_MODALITY)], mg_level3 ~ DATA_MODALITY))

obj <- readRDS(obj_path)
stopifnot(identical(colnames(obj), md$cell))
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
rm(obj); invisible(gc())
cat("== counts ==\nclass:", class(counts), "| dim:", dim(counts), "\n")
x <- counts@x
cat("non-integer fraction of non-zero values:", mean(x != round(x)), "\n")
cat("quantiles of non-zero values:\n"); print(quantile(x, c(0, 0.01, 0.1, 0.5, 0.9, 0.99, 1)))

# nFeature_RNA in metadata vs non-zero genes in counts
nz <- diff(counts@p)
cat("nFeature_RNA == non-zero genes per cell:", mean(nz == md$nFeature_RNA), "\n")
cat("median non-zero genes by modality:\n"); print(tapply(nz, md$DATA_MODALITY, median))

# Gene coverage
lines <- strsplit(readLines(gmt_path), "\t")
sets <- setNames(lapply(lines, `[`, -(1:2)), sapply(lines, `[`, 1))
genes <- rownames(counts)
keep <- !md$mg_level3 %in% "C11_IRF4_striatum" & md$DISEASE != "Huntington"
det <- Matrix::rowMeans(counts[, keep] > 0)
cat("== GMT genes absent from the object or detected in < 1% of kept cells ==\n")
for (s in names(sets)) {
  g <- sets[[s]]
  miss <- setdiff(g, genes)
  low <- g[g %in% genes][det[g[g %in% genes]] < 0.01]
  cat(sprintf("%-50s n=%2d present=%2d  missing: %s | det<1%%: %s\n", s, length(g), length(g) - length(miss),
              paste(miss, collapse = ","), paste(sprintf("%s(%.3f)", low, det[low]), collapse = ",")))
}
old <- c("ATP5A1", "ATP5B", "ATP5G3", "CCL3L1", "CCL4L1", "NDUFA4")
cat("old names present:", paste(old[old %in% genes], collapse = ","), "\n")
ribo <- grep("^RP[LS][0-9]", genes, value = TRUE)
cat("== ^RP[LS][0-9] genes (", length(ribo), ") ==\n", paste(ribo, collapse = " "), "\n")
cat("MT genes:", paste(grep("^MT-", genes, value = TRUE), collapse = " "), "\n")
noise <- c("CD1C","OLIG3","RMP24P1","RLN3","MT1B","MT1IP","CLDN25","FGFBP1","GLYCAM1","SNORD4A","KCNA6","SNORA74A",
           "MIR325","HES3","KRT25","HOXC9","HOXB9","CCL11","PTPRCAP")
cat("noise genes in object:", sum(noise %in% genes), "| median detection:", median(det[noise[noise %in% genes]]), "\n")
