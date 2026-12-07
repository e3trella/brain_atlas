# 02_de.R: pseudobulk DE, each disease vs Healthy within each DATASET, for all astrocytes and for each level1 label.
# edgeR quasi-likelihood: filterByExpr -> TMM -> glmQLFit(robust) -> glmQLFTest on the disease coefficient.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(Matrix) })
# Optional argument `measured`: use the measured-RNA pseudobulk (results/measured/), otherwise the object's counts layer (results/)
cfg <- read_config(); td <- task_dir()
base <- if (identical(commandArgs(trailingOnly = TRUE)[1], "measured")) file.path(td, "results", "measured") else file.path(td, "results")
out <- file.path(base, "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
setDTthreads(cfg$threads)

pb <- readRDS(file.path(base, "pb_counts.rds"))
gm <- pb$groups; ref <- cfg$reference
pops <- c("all", sort(setdiff(unique(gm$pop), "all")))

grid <- unique(gm[DISEASE != ref & DATASET %in% gm[DISEASE == ref, unique(DATASET)], .(DATASET, DISEASE)])[order(DATASET, DISEASE)]
cat("dataset x disease pairs with Healthy in the dataset:", nrow(grid), "\n")
cat("datasets without Healthy (not tested):", setdiff(unique(gm$DATASET), gm[DISEASE == ref, unique(DATASET)]), "\n")

de <- list(); ct <- list()
for (p in pops) for (i in seq_len(nrow(grid))) {
  d <- grid$DATASET[i]; dis <- grid$DISEASE[i]
  s <- gm[pop == p & DATASET == d & DISEASE %in% c(dis, ref) & n_cells >= cfg$min_cells]
  # keep regions that have both groups
  both <- s[, .(k = uniqueN(DISEASE) == 2), by = c(cfg$region_col)][k == TRUE][[cfg$region_col]]
  s <- s[get(cfg$region_col) %in% both]
  n_dis <- sum(s$DISEASE == dis); n_ref <- sum(s$DISEASE == ref)
  rec <- data.table(population = p, DATASET = d, DISEASE = dis, n_disease = n_dis, n_healthy = n_ref,
                    regions = paste(sort(unique(s[[cfg$region_col]])), collapse = "; "),
                    median_cells = as.numeric(median(s$n_cells)))
  if (n_dis < cfg$min_samples || n_ref < cfg$min_samples) {
    ct[[length(ct) + 1]] <- rec[, status := sprintf("not tested: < %d samples with >= %d cells in a group", cfg$min_samples, cfg$min_cells)]
    next
  }
  s[, disease := factor(DISEASE, levels = c(ref, dis))]
  s[, region := factor(get(cfg$region_col))]
  design <- if (nlevels(s$region) > 1) model.matrix(~ region + disease, s) else model.matrix(~ disease, s)
  y <- DGEList(pb$counts[, s$group])
  keep <- filterByExpr(y, design = design)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  fit <- glmQLFit(y, design, robust = TRUE)
  tt <- as.data.table(topTags(glmQLFTest(fit, coef = ncol(design)), n = Inf)$table, keep.rownames = "gene")
  tt[, sig := FDR < cfg$fdr & abs(logFC) >= cfg$lfc]
  de[[length(de) + 1]] <- cbind(rec[, .(population, DATASET, DISEASE)], tt)
  ct[[length(ct) + 1]] <- rec[, `:=`(design = if (nlevels(s$region) > 1) "~ region + disease" else "~ disease",
                                     n_genes = nrow(tt), n_up = tt[sig & logFC > 0, .N], n_down = tt[sig & logFC < 0, .N],
                                     n_fdr05 = tt[FDR < cfg$fdr, .N], status = "tested")]
  cat(sprintf("%-12s %-18s %-9s %2d vs %2d  genes %5d  up %4d  down %4d\n", p, d, dis, n_dis, n_ref, nrow(tt),
              ct[[length(ct)]]$n_up, ct[[length(ct)]]$n_down))
}
de <- rbindlist(de); ct <- rbindlist(ct, fill = TRUE)
saveRDS(de, file.path(out, "de_results.rds"))
fwrite(de, file.path(out, "de_results.csv.gz"))
fwrite(ct, file.path(out, "contrasts.csv"))
cat("\ncontrasts tested:", ct[status == "tested", .N], " not tested:", ct[status != "tested", .N], "\n")
print(ct[status != "tested", .(population, DATASET, DISEASE, n_disease, n_healthy)], nrows = 200)
