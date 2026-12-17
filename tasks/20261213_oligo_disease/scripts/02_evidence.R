# 02_evidence.R (bg): evidence per WNN cluster for annotation (MIDAS x_bc RNA, between-cell comparisons).
# Per resolution in `evidence_resolutions`: composition (lineage class, dataset / sample concentration, modality,
# disease), module scores of `gene_sets`, Wilcoxon markers (presto), mean expression / % expressing of the set genes.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(readr); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "evidence"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

obj <- qs2::qs_read(file.path(td, "results", "oligo_wnn.qs2"), nthreads = cfg$threads)
DefaultAssay(obj) <- "RNA"
log_msg("object: ", ncol(obj), " cells")

# Module scores ----
sets <- lapply(cfg$gene_sets, \(g) intersect(g, rownames(obj)))
miss <- setdiff(unlist(cfg$gene_sets), rownames(obj))
if (length(miss)) log_msg("set genes not in the object: ", paste(unique(miss), collapse = " "))
obj <- AddModuleScore(obj, features = sets, name = "ms_", seed = cfg$seed)
sc_cols <- paste0("ms_", seq_along(sets))
scores <- obj@meta.data[, sc_cols]; colnames(scores) <- names(sets)
saveRDS(tibble::as_tibble(scores, rownames = "cell"), file.path(td, "results", "cell_scores.rds"))
log_msg("module scores done")

md <- tibble::as_tibble(obj@meta.data, rownames = "cell") |> select(-all_of(sc_cols)) |> bind_cols(tibble::as_tibble(scores))
set_genes <- unique(c(unlist(sets), cfg$check_genes))
set_genes <- intersect(set_genes, rownames(obj))
dat <- GetAssayData(obj, assay = "RNA", layer = "data")

for (r in cfg$evidence_resolutions) {
  col <- paste0("wsnn_res.", r)
  cl <- md[[col]]
  log_msg("resolution ", r, ": ", nlevels(cl), " clusters")

  comp <- md |>
    group_by(cluster = .data[[col]]) |>
    summarise(
      cells = n(), samples = n_distinct(batch), datasets = n_distinct(DATASET),
      top_dataset = names(which.max(table(DATASET))), top_dataset_frac = max(table(DATASET)) / n(),
      top_sample = names(which.max(table(batch))), top_sample_frac = max(table(batch)) / n(),
      frac_OPC = mean(lineage == "OPC"), frac_COP = mean(lineage == "COP"), frac_Oligo = mean(lineage == "Oligo"),
      frac_snATAC = mean(DATA_MODALITY == "snATAC"), frac_multiome = mean(DATA_MODALITY == "snRNA_snATAC"),
      frac_healthy = mean(DISEASE == "Healthy"), frac_WM = mean(REGION_L3 == "Cerebral white matter"),
      med_nCount_RNA = median(nCount_RNA), med_nFeature_RNA = median(nFeature_RNA), med_nCount_ATAC = median(nCount_ATAC),
      RNA_weight = median(RNA.weight),
      across(all_of(names(sets)), mean, .names = "score_{.col}"),
      .groups = "drop")
  write_csv(comp, file.path(out, sprintf("composition_res%s.csv", r)))

  # cells per cluster x dataset, and per cluster x disease (cell fractions; descriptive only)
  md |> count(cluster = .data[[col]], DATASET) |> group_by(cluster) |> mutate(frac = n / sum(n)) |> ungroup() |>
    write_csv(file.path(out, sprintf("cluster_dataset_res%s.csv", r)))

  # markers: each cluster vs the rest
  mk <- presto::wilcoxauc(dat, cl) |>
    as_tibble() |>
    filter(logFC > 0, padj < 0.05) |>
    group_by(group) |>
    arrange(desc(auc), .by_group = TRUE) |>
    slice_head(n = 50) |>
    ungroup() |>
    rename(cluster = group)
  write_csv(mk, file.path(out, sprintf("markers_res%s.csv", r)))

  # mean expression and % expressing of the set genes
  dp <- lapply(split(seq_len(ncol(dat)), cl), \(k) {
    m <- dat[set_genes, k, drop = FALSE]
    tibble(gene = set_genes, avg = Matrix::rowMeans(m), pct = Matrix::rowMeans(m > 0))
  }) |> bind_rows(.id = "cluster")
  write_csv(dp, file.path(out, sprintf("set_genes_res%s.csv", r)))
  log_msg("resolution ", r, " written")
}

# UMAPs ----
emb <- as_tibble(Embeddings(obj, "wnn.umap"), rownames = "cell") |> setNames(c("cell", "u1", "u2")) |> left_join(md, by = "cell")
emb <- emb[sample(nrow(emb)), ]
p_cat <- function(v) ggplot(emb, aes(u1, u2, colour = .data[[v]])) + geom_point(size = .05, alpha = .4) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) + coord_fixed() + theme_void() + ggtitle(v)
lab_df <- function(col) emb |> group_by(cl = .data[[col]]) |> summarise(u1 = median(u1), u2 = median(u2))
for (r in cfg$evidence_resolutions) {
  col <- paste0("wsnn_res.", r)
  p <- p_cat(col) + geom_text(data = lab_df(col), aes(u1, u2, label = cl), inherit.aes = FALSE, size = 4) +
    theme(legend.position = "none")
  ggsave(file.path(out, sprintf("umap_res%s.png", r)), p, width = 9, height = 9, dpi = 120)
}
cov <- patchwork::wrap_plots(lapply(c("lineage", "DATA_MODALITY", "REGION_L2", "DISEASE"), p_cat), ncol = 2)
ggsave(file.path(out, "umap_covariates.png"), cov, width = 16, height = 14, dpi = 110)
ggsave(file.path(out, "umap_dataset.png"), p_cat("DATASET"), width = 12, height = 9, dpi = 110)
sc_long <- emb |> select(u1, u2, all_of(names(sets))) |> pivot_longer(-c(u1, u2), names_to = "set") |>
  group_by(set) |> mutate(value = pmin(pmax(value, quantile(value, .01)), quantile(value, .99))) |> ungroup()
p <- ggplot(sc_long, aes(u1, u2, colour = value)) + geom_point(size = .03) + scale_colour_viridis_c() +
  facet_wrap(~ set, ncol = 5) + coord_fixed() + theme_void()
ggsave(file.path(out, "umap_scores.png"), p, width = 20, height = 13, dpi = 100)
log_msg("done")
