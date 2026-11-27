# UCell scores of the microglia functional gene sets in every kept cell.
# Writes gene_set_coverage.tsv, ucell_cell_scores.rds and starts results/run_log.txt.
#
# Run: Rscript tasks/20261125_micro_UCell/scripts/01_score.R

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(UCell)
  library(BiocParallel)
})
source("src/io.R")

cfg <- read_config()
out_dir <- file.path(task_dir(), "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(out_dir, "run_log.txt")
cat("", file = log_file)
logm <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}
log_tab <- function(x) logm(paste(capture.output(print(x)), collapse = "\n"))

logm("== 01_score.R ", format(Sys.time()), " ==")


# ---- 1. Cells ----
md <- as.data.table(readRDS(cfg$meta))
md[, `:=`(mg_level3 = as.character(mg_level3), DISEASE = as.character(DISEASE))]
logm("Cells in metadata: ", nrow(md))

keep <- rep(TRUE, nrow(md))
for (f in list(c("mg_level3", "exclude_subtypes"), c("DISEASE", "exclude_diseases"),
               c("DATA_MODALITY", "exclude_modalities"))) {
  vals <- unlist(cfg[[f[2]]])
  if (length(vals) == 0) next
  stopifnot(all(vals %in% md[[f[1]]]))
  drop <- keep & md[[f[1]]] %in% vals
  logm(sprintf("Remove %s in [%s]: %d cells removed, %d -> %d", f[1], paste(vals, collapse = ", "),
               sum(drop), sum(keep), sum(keep & !drop)))
  keep <- keep & !drop
}
md <- md[keep]

subtypes <- unlist(cfg$subtypes)
if (!setequal(unique(md$mg_level3), subtypes)) {
  stop("Subtypes after filtering differ from config: ",
       paste(setdiff(union(unique(md$mg_level3), subtypes), intersect(unique(md$mg_level3), subtypes)), collapse = ", "))
}
logm("Cells kept: ", nrow(md), " | subtypes: ", length(subtypes))
log_tab(md[, .N, by = .(mg_level3, DATA_MODALITY)][, dcast(.SD, mg_level3 ~ DATA_MODALITY, value.var = "N", fill = 0)])

logm("Median nFeature_RNA, all kept cells: ", median(md$nFeature_RNA))
log_tab(md[, .(n_cells = .N, median_nFeature_RNA = median(nFeature_RNA)), by = mg_level3][match(subtypes, mg_level3)])
logm("maxRank: ", cfg$max_rank, " (median nFeature_RNA of C0_Homeo_LowFeature: ",
     median(md[mg_level3 == "C0_Homeo_LowFeature", nFeature_RNA]), " < 1500)")


# ---- 2. Counts ----
obj <- readRDS(cfg$obj)
all_cells <- colnames(obj)
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
rm(obj); invisible(gc())
stopifnot(all(md$cell %in% all_cells))
noise <- unlist(cfg$noise_genes)
logm("Noise genes removed: ", sum(rownames(counts) %in% noise), " of ", length(noise), " listed")
counts <- counts[!rownames(counts) %in% noise, md$cell]
logm("Matrix: ", nrow(counts), " genes x ", ncol(counts), " cells")


# ---- 3. Gene sets ----
lines <- strsplit(readLines(cfg$gmt), "\t")
sets <- setNames(lapply(lines, function(x) unique(x[-(1:2)])), sapply(lines, `[`, 1))
logm("Gene sets in GMT: ", length(sets))

genes <- rownames(counts)
old <- unlist(cfg$old_names)
# Present genes, with old names substituted where the current symbol is absent
mapped <- lapply(sets, function(g) {
  sub <- ifelse(!g %in% genes & g %in% names(old) & old[g] %in% genes, old[g], g)
  unname(sub[sub %in% genes])
})
for (g in names(old)) {
  if (g %in% unlist(sets)) logm("Old name ", g, " -> ", old[g], ": ", ifelse(old[g] %in% genes, "found", "not found"))
}

# Detection: fraction of non-zero cells per subtype
gmt_genes <- unique(unlist(mapped))
nz <- counts[gmt_genes, ] > 0
det <- sapply(subtypes, function(s) Matrix::rowMeans(nz[, md$mg_level3 == s, drop = FALSE]))
max_det <- apply(det, 1, max)
rm(nz)

kept <- lapply(mapped, function(g) g[max_det[g] >= cfg$min_detect])

coverage <- rbindlist(lapply(names(sets), function(s) {
  absent  <- sets[[s]][!sets[[s]] %in% genes & !(sets[[s]] %in% names(old) & old[sets[[s]]] %in% genes)]
  low     <- setdiff(mapped[[s]], kept[[s]])
  removed <- c(if (length(absent)) paste0(absent, "(absent)"),
               if (length(low)) sprintf("%s(max_det=%.4f)", low, max_det[low]))
  data.table(gene_set = s, n_gmt = length(sets[[s]]), n_present = length(mapped[[s]]), n_kept = length(kept[[s]]),
             removed = paste(removed, collapse = ","), low_coverage = length(kept[[s]]) < cfg$low_coverage)
}))
fwrite(coverage, file.path(out_dir, "gene_set_coverage.tsv"), sep = "\t")
log_tab(coverage[, .(gene_set, n_gmt, n_present, n_kept, low_coverage)])
if (any(coverage$n_kept == 0)) stop("Gene sets with 0 kept genes: ", paste(coverage[n_kept == 0, gene_set], collapse = ", "))


# ---- 4. UCell ----
scores <- ScoreSignatures_UCell(counts, features = kept, maxRank = cfg$max_rank, chunk.size = cfg$chunk_size,
                                BPPARAM = MulticoreParam(cfg$ncores), name = "")
stopifnot(identical(rownames(scores), md$cell), setequal(colnames(scores), names(kept)))

out <- cbind(md[, .(cell, mg_level3, DISEASE, DATASET, DATA_MODALITY, nFeature_RNA)],
             as.data.table(scores[, names(kept)]))
saveRDS(out, file.path(out_dir, "ucell_cell_scores.rds"))
logm("Saved ucell_cell_scores.rds: ", nrow(out), " cells x ", length(kept), " gene sets")
logm(R.version.string, " | Seurat ", as.character(packageVersion("Seurat")),
     " | UCell ", as.character(packageVersion("UCell")))
