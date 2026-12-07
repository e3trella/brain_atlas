# 02_de.R: pseudobulk DE (RNA genes) and DA (ATAC peaks) of Vascular cells, each disease vs Healthy within each DATASET.
# edgeR quasi-likelihood: filterByExpr -> TMM -> glmQLFit(robust) -> glmQLFTest on the disease coefficient.
# Same contrasts, sample filter and design for both modalities.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(Matrix) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
setDTthreads(cfg$threads)

pb <- readRDS(file.path(td, "results", "pb_counts.rds"))
gm <- pb$groups; ref <- cfg$reference
# measured RNA counts of the same cells (01b_pseudobulk_measured.R); samples and contrasts are those of the x_bc pseudobulk
pb$rna_measured <- readRDS(file.path(td, "results", "pb_counts_measured.rds"))$counts
mods <- c("rna", "atac", "rna_measured")
pa <-fread(cfg$peak_annot)[, feature := sub("-", ":", peak)]   # chr1-9925-10490 -> chr1:9925-10490
stopifnot(all(rownames(pb$atac) %in% pa$feature))

grid <- unique(gm[DISEASE != ref & DATASET %in% gm[DISEASE == ref, unique(DATASET)], .(DATASET, DISEASE)])[order(DATASET, DISEASE)]
cat("dataset x disease pairs with Healthy in the dataset:", nrow(grid), "\n")
cat("datasets without Healthy (not tested):", setdiff(unique(gm$DATASET), gm[DISEASE == ref, unique(DATASET)]), "\n")

de <- list(); ct <- list()
for (i in seq_len(nrow(grid))) {
  d <- grid$DATASET[i]; dis <- grid$DISEASE[i]
  s <- gm[DATASET == d & DISEASE %in% c(dis, ref) & n_cells >= cfg$min_cells]
  # keep regions that have both groups
  both <- s[, .(k = uniqueN(DISEASE) == 2), by = c(cfg$region_col)][k == TRUE][[cfg$region_col]]
  s <- s[get(cfg$region_col) %in% both]
  n_dis <- sum(s$DISEASE == dis); n_ref <- sum(s$DISEASE == ref)
  rec <- data.table(DATASET = d, DISEASE = dis, n_disease = n_dis, n_healthy = n_ref,
                    regions = paste(sort(unique(s[[cfg$region_col]])), collapse = "; "),
                    median_cells = as.numeric(median(s$n_cells)))
  if (n_dis < cfg$min_samples || n_ref < cfg$min_samples) {
    for (m in mods) ct[[length(ct) + 1]] <- cbind(modality = m, rec,
      status = sprintf("not tested: < %d samples with >= %d cells in a group", cfg$min_samples, cfg$min_cells))
    next
  }
  s[, disease := factor(DISEASE, levels = c(ref, dis))]
  s[, region := factor(get(cfg$region_col))]
  design <- if (nlevels(s$region) > 1) model.matrix(~ region + disease, s) else model.matrix(~ disease, s)
  for (m in mods) {
    stopifnot(all(s$batch %in% colnames(pb[[m]])))
    y <- DGEList(as.matrix(pb[[m]][, s$batch]))
    keep <- filterByExpr(y, design = design)
    y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
    fit <- glmQLFit(y, design, robust = TRUE)
    tt <- as.data.table(topTags(glmQLFTest(fit, coef = ncol(design)), n = Inf)$table, keep.rownames = "feature")
    tt[, sig := FDR < cfg$fdr & abs(logFC) >= cfg$lfc]
    de[[length(de) + 1]] <- cbind(modality = m, rec[, .(DATASET, DISEASE)], tt)
    ct[[length(ct) + 1]] <- cbind(modality = m, rec,
      design = if (nlevels(s$region) > 1) "~ region + disease" else "~ disease",
      n_features = nrow(tt), n_up = tt[sig & logFC > 0, .N], n_down = tt[sig & logFC < 0, .N],
      n_fdr05 = tt[FDR < cfg$fdr, .N], status = "tested")
    cat(sprintf("%-12s %-18s %-9s %2d vs %2d  features %6d  up %5d  down %5d\n", m, d, dis, n_dis, n_ref, nrow(tt),
                ct[[length(ct)]]$n_up, ct[[length(ct)]]$n_down))
  }
}
de <- rbindlist(de); ct <- rbindlist(ct, fill = TRUE)
# closest gene of each peak
de <- merge(de, pa[, .(feature, closest_gene, gene_biotype, distance)], by = "feature", all.x = TRUE, sort = FALSE)
setcolorder(de, c("modality", "DATASET", "DISEASE", "feature"))
for (m in mods) {
  x <- de[modality == m]
  if (m != "atac") x[, c("closest_gene", "gene_biotype", "distance") := NULL]
  setnames(x, "feature", if (m != "atac") "gene" else "peak")
  saveRDS(x, file.path(out, sprintf("de_results_%s.rds", m)))
  fwrite(x, file.path(out, sprintf("de_results_%s.csv.gz", m)))
}
fwrite(ct, file.path(out, "contrasts.csv"))
cat("\ncontrasts tested:", ct[modality == "rna" & status == "tested", .N],
    " not tested:", ct[modality == "rna" & status != "tested", .N], "\n")
print(ct[modality == "rna" & status != "tested", .(DATASET, DISEASE, n_disease, n_healthy)], nrows = 200)
