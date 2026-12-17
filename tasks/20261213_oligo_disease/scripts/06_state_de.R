# 06_state_de.R (bg): pseudobulk edgeR QL on results/measured/pb_state.rds. Run with BLAS / OpenMP threads set to 16.
# A. State markers within samples: each `de$focus` state against the other Oligo states of the same samples,
#    `~ batch + state` within each DATASET, in x_bc and in measured counts (same samples; samples with measured RNA and
#    >= de$min_cells cells in both groups). Concordance: correlation of logFC, and how many of the top x_bc markers
#    replicate; per gene, the number of datasets where it is up / down in measured counts.
# B. Disease vs Healthy by cell set: moved to 06b_disease_by_set.R.
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(edgeR) })
cfg <- read_config(); td <- task_dir(); de <- cfg$de
out <- file.path(td, "results", "measured")
pb <- readRDS(file.path(out, "pb_state.rds"))
ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, DATASET, DISEASE, REGION_L3)
grp <- pb$groups |> left_join(ss, by = "batch")
has_meas <- unique(grp$batch[grp$group %in% colnames(pb$rna_measured)[colSums(pb$rna_measured) > 0]])   # samples

# sum the columns of `states` per sample; returns genes x samples and cells per sample
sum_set <- function(m, states, samples) {
  g <- grp |> filter(ol_level2 %in% states, batch %in% samples, group %in% colnames(m))
  G <- Matrix::fac2sparse(factor(g$batch, levels = samples))
  list(x = m[, g$group, drop = FALSE] %*% Matrix::t(G) |> as.matrix(),
       n = tapply(g$n_cells, factor(g$batch, levels = samples), sum) |> replace_na(0))
}
qlf <- function(y, design, coef) {
  keep <- filterByExpr(y, design)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  fit <- glmQLFit(estimateDisp(y, design), design)
  topTags(glmQLFTest(fit, coef = coef), n = Inf, sort.by = "none")$table |> as_tibble(rownames = "gene")
}

# A ----
# One model per focus state x DATASET (a single model over all ~400 samples has a ~400-column design and did not
# finish in 20 h); replication is then counted across datasets.
oligo_states <- unique(grp$ol_level2[grp$ol_level1 == "Oligo"])
markers <- read_csv(file.path(td, "results", "evidence", "markers_res1.csv"), show_col_types = FALSE)
cl_of <- setNames(names(cfg$labels), sapply(cfg$labels, `[`, 2))
resA <- list()
for (f in de$focus) {
  smp_all <- intersect(unique(grp$batch), has_meas)
  Fm <- sum_set(pb$rna_measured, f, smp_all); Rm <- sum_set(pb$rna_measured, setdiff(oligo_states, f), smp_all)
  ok <- tibble(batch = smp_all, nF = as.numeric(Fm$n), nR = as.numeric(Rm$n)) |>
    filter(nF >= de$min_cells, nR >= de$min_cells) |> left_join(ss, by = "batch")
  for (ds in unique(ok$DATASET)) {
    smp <- ok$batch[ok$DATASET == ds]
    if (length(smp) < 3) next
    for (m in c("rna", "rna_measured")) {
      Fx <- sum_set(pb[[m]], f, smp)$x; Rx <- sum_set(pb[[m]], setdiff(oligo_states, f), smp)$x
      d <- tibble(batch = factor(rep(smp, 2)), state = factor(rep(c("focus", "rest"), each = length(smp)), levels = c("rest", "focus")))   # columns: cbind(Fx, Rx)
      resA[[paste(f, ds, m)]] <- qlf(DGEList(cbind(Fx, Rx)), model.matrix(~ batch + state, d), "statefocus") |>
        mutate(focus = f, DATASET = ds, assay = m, n_samples = length(smp), .before = 1)
    }
    message("A: ", f, " ", ds, " (", length(smp), " samples)")
  }
}
resA <- bind_rows(resA)
write_csv(resA, file.path(out, "stateDE_within_sample.csv.gz"))

# per focus x dataset: x_bc vs measured logFC correlation, and replication of the top 50 x_bc markers in measured counts
wide <- resA |> select(focus, DATASET, assay, n_samples, gene, logFC, FDR) |>
  pivot_wider(names_from = assay, values_from = c(logFC, FDR)) |> filter(!is.na(logFC_rna), !is.na(logFC_rna_measured))
top <- lapply(setNames(de$focus, de$focus), \(f) markers |> filter(cluster == cl_of[[f]]) |> slice_head(n = 50) |> pull(feature))
concA <- wide |> group_by(focus, DATASET, n_samples) |>
  summarise(n_genes = n(), r_logFC = cor(logFC_rna, logFC_rna_measured),
            top50_tested = sum(gene %in% top[[first(focus)]]),
            top50_up_fdr05_meas = sum(gene %in% top[[first(focus)]] & logFC_rna_measured > 0 & FDR_rna_measured < 0.05),
            .groups = "drop")
write_csv(concA, file.path(out, "stateDE_concordance.csv"))
print(concA, n = Inf, width = Inf)
# per focus x gene, measured counts: datasets tested, up with FDR < 0.05, down with FDR < 0.05, median logFC
meta <- resA |> filter(assay == "rna_measured") |> group_by(focus, gene) |>
  summarise(n_ds = n(), n_up = sum(logFC > 0 & FDR < 0.05), n_down = sum(logFC < 0 & FDR < 0.05),
            med_logFC = median(logFC), .groups = "drop")
write_csv(meta, file.path(out, "stateDE_measured_meta.csv.gz"))

