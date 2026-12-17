# 03_merge_check.R: are Mural res 0.8 clusters 0 and 4 one pericyte type split by dataset?
# Within-sample comparison (MIDAS x_bc, cell comparison rule): pseudobulk per sample x cluster, samples with >= merge_min_cells
# in both clusters, edgeR QL ~ batch + cluster. Reference pairs (transport vs ECM pericytes, two SMC clusters) calibrate the count.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(dplyr); library(readr); library(edgeR) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results/merge_check"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
r <- paste0("wsnn_res.", cfg$merge_res)

obj <- readRDS(cfg$mural_object)
cm <- readRDS(cfg$mural_meta)
stopifnot(identical(cm$cell, colnames(obj)))
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
cl <- as.character(cm[[r]])
noise <- yaml::read_yaml(cfg$noise_genes_config)$noise_genes

res <- purrr::map_dfr(cfg$merge_pairs, \(pp) {
  a <- as.character(pp[1]); b <- as.character(pp[2])
  sel <- cl %in% c(a, b)
  d <- tibble(batch = cm$batch[sel], cluster = cl[sel]) |> mutate(id = paste(batch, cluster, sep = "|"))
  keep_s <- d |> count(batch, cluster) |> filter(n >= cfg$merge_min_cells) |> filter(n() == 2, .by = batch) |> pull(batch) |> unique()
  if (length(keep_s) < 3) return(tibble(pair = paste(a, b, sep = "_vs_"), n_samples = length(keep_s)))
  d <- mutate(d, keep = batch %in% keep_s)
  g <- factor(d$id[d$keep])
  G <- sparseMatrix(i = seq_along(g), j = as.integer(g), x = 1, dimnames = list(NULL, levels(g)))
  pb <- as.matrix(counts[, which(sel)[d$keep]] %*% G)
  info <- tibble(id = colnames(pb)) |> tidyr::separate(id, c("batch", "cluster"), sep = "\\|", remove = FALSE) |>
    mutate(cluster = factor(cluster, c(a, b)))
  design <- model.matrix(~ batch + cluster, data = info)
  y <- DGEList(pb); keep <- filterByExpr(y, design = design)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  tt <- topTags(glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = ncol(design)), n = Inf)$table |>
    tibble::as_tibble(rownames = "gene") |> filter(!gene %in% noise)
  sig <- filter(tt, FDR < cfg$fdr, abs(logFC) >= cfg$merge_lfc)
  write_csv(mutate(tt, pair = paste(a, b, sep = "_vs_"), .before = 1), file.path(out, paste0("de_", a, "_vs_", b, ".csv.gz")))
  tibble(pair = paste(a, b, sep = "_vs_"), n_samples = length(keep_s),
         n_datasets = n_distinct(cm$DATASET[cm$batch %in% keep_s]),
         n_tested = nrow(tt), n_de = nrow(sig),
         higher_in_first = paste(head(sig$gene[sig$logFC < 0], 15), collapse = ", "),
         higher_in_second = paste(head(sig$gene[sig$logFC > 0], 15), collapse = ", "))
})
write_csv(res, file.path(out, "merge_check_summary.csv"))
print(as.data.frame(res))
