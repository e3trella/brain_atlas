# 01b_pseudobulk_raw.R: sum the raw RNA counts of the selected Homeostatic cells per sample.
# The counts of the WNN object are MIDAS batch-corrected counts (see TASK.md), so the raw counts are read from the
# per-sample Seurat objects given in the metadata column PATH. Genes: those present in every sample.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(Matrix); library(parallel)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = 1); setDTthreads(1)

md <- as.data.table(readRDS(cfg$meta))
cells <- md[get(cfg$subtype_col) == cfg$subtype &
            get(cfg$disease_col) %in% cfg$disease_keep &
            !get(cfg$wg_col) %in% cfg$wg_exclude &
            !get(cfg$modality_col) %in% cfg$modality_exclude &
            get(cfg$region_col) %in% cfg$regions]
cells[, barcode := substring(cell, nchar(get(cfg$sample_col)) + 2)]   # cell = <sample>_<barcode>
samples <- cells[, .(n_cells = .N, med_nCount_RNA = median(nCount_RNA)),
                 by = c(sample = cfg$sample_col, dataset = cfg$dataset_col, region = cfg$region_col,
                        modality = cfg$modality_col, wg_type = cfg$wg_col, sex = "Gender", age = "AGE", path = "PATH")]
stopifnot(!anyDuplicated(samples$sample))
cat("selected cells:", nrow(cells), "| samples:", nrow(samples), "\n")

sums <- mclapply(seq_len(nrow(samples)), function(k) {
  bc <- cells[get(cfg$sample_col) == samples$sample[k], barcode]
  R <- GetAssayData(readRDS(samples$path[k]), layer = "counts")   # default assay; it is named "RNA" or "rna"
  stopifnot(all(bc %in% colnames(R)))
  rowSums(R[, bc, drop = FALSE])
}, mc.cores = cfg$threads / 2)
err <- sapply(sums, inherits, "try-error")
if (any(err)) { print(samples[err, .(sample, path)]); print(sums[err][[1]]); stop("samples failed") }

genes <- Reduce(intersect, lapply(sums, names))
cat("genes per sample:", paste(range(lengths(sums)), collapse = " - "), "| in every sample:", length(genes), "\n")
pb <- sapply(sums, function(x) x[genes])
colnames(pb) <- samples$sample
stopifnot(all(pb == round(pb)))
# All genes of any sample; NA where the gene is absent from the sample's raw object
all_genes <- unique(unlist(lapply(sums, names)))
pb_all <- sapply(sums, function(x) unname(x[all_genes]))
dimnames(pb_all) <- list(all_genes, samples$sample)
samples[, n_genes := lengths(sums)]
samples[, lib_size := colSums(pb)]
samples[, lib_size_all_genes := sapply(sums, sum)]
saveRDS(list(counts = pb, counts_all = pb_all, samples = samples), file.path(out, "pseudobulk_raw.rds"))
print(samples[, .(samples = .N, samples_used = sum(n_cells >= cfg$min_cells), cells = sum(n_cells),
                  frac_counts_in_shared_genes = round(sum(lib_size) / sum(lib_size_all_genes), 3)), by = .(region, dataset)])
