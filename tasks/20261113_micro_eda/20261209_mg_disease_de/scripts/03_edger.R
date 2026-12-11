# 03_edger.R: within each dataset, pseudobulk DE of all microglia between each disease group and Healthy
# (edgeR quasi-likelihood F-test, sample = unit). Reads results/pseudobulk.rds from 01_pseudobulk.R, or, with a
# results subfolder as argument (e.g. measured_rna), results/<subfolder>/pseudobulk.rds from 02_pseudobulk_measured.R.
# Also writes the subtype composition of each dataset x group, since a pseudobulk of all microglia changes when
# the subtype proportions change.
source("src/io.R")
suppressPackageStartupMessages({ library(edgeR); library(data.table) })
cfg <- read_config(); td <- task_dir()
sub <- commandArgs(trailingOnly = TRUE)
res <- if (length(sub)) file.path(td, "results", sub[1]) else file.path(td, "results")
tab <- file.path(res, "tables")
dir.create(file.path(tab, "de"), recursive = TRUE, showWarnings = FALSE)
ctrl <- cfg$control; fdr <- cfg$fdr; lfc <- cfg$logfc; nmin <- cfg$min_samples_per_group

pb <- readRDS(file.path(res, "pseudobulk.rds"))
S <- as.data.table(pb$samples)
S[, kept := n_cells >= cfg$min_cells_per_sample]
genes <- setdiff(rownames(pb$counts), cfg$exclude_genes)
cat("genes:", length(genes), "(", nrow(pb$counts) - length(genes), "excluded )\n")
fwrite(S, file.path(tab, "samples.csv"))

# Samples per dataset and group, and whether the group is compared with Healthy
design <- S[, .(samples = .N, samples_kept = sum(kept), cells = sum(n_cells), cells_kept = sum(n_cells[kept]),
                female = sum(kept & Gender %in% "F"), male = sum(kept & Gender %in% "M"),
                age_median = median(AGE[kept], na.rm = TRUE),
                age_range = if (any(kept & !is.na(AGE))) paste(range(AGE[kept], na.rm = TRUE), collapse = "-") else NA_character_,
                regions = paste(sort(unique(REGION_L3[kept])), collapse = "; ")),
            by = .(DATASET, group)]
design[, ctrl_ok := any(group == ctrl & samples_kept >= nmin), by = DATASET]
design[, status := fcase(group == ctrl, "reference",
                         samples_kept < nmin, sprintf("not tested: %s < %d samples", group, nmin),
                         !ctrl_ok, sprintf("not tested: %s < %d samples", ctrl, nmin),
                         default = "tested")]
design[, any_test := any(status == "tested"), by = DATASET]
design[group == ctrl & !any_test, status := "not tested"]
design[, c("ctrl_ok", "any_test") := NULL]
setorder(design, DATASET, group)
fwrite(design, file.path(tab, "design.csv"))
print(design[, .(DATASET, group, samples, samples_kept, cells_kept, status)])

# Subtype composition of the kept samples: pooled % of cells and mean % across samples
st <- as.data.table(as.table(pb$subtypes))
setnames(st, c("sample", "subtype", "cells"))
st <- merge(st, S[kept == TRUE, .(sample, DATASET, group, n_cells)], by = "sample")
comp <- st[, .(samples = .N, cells = sum(cells), pct_pooled = round(100 * sum(cells) / sum(n_cells), 1),
               pct_mean_samples = round(100 * mean(cells / n_cells), 1)), by = .(DATASET, group, subtype)]
comp <- merge(comp, design[, .(DATASET, group, status)], by = c("DATASET", "group"))
setorder(comp, DATASET, group, subtype)
fwrite(comp, file.path(tab, "subtype_composition.csv"))

all_de <- list(); summ <- list()
for (d in design[status == "tested", unique(DATASET)]) {
  grps <- c(ctrl, design[DATASET == d & status == "tested", group])
  s <- S[DATASET == d & kept & group %in% grps]
  grp <- factor(s$group, levels = grps)
  y <- DGEList(pb$counts[genes, s$sample, drop = FALSE], group = grp)
  y <- y[filterByExpr(y, group = grp), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  fit <- glmQLFit(y, model.matrix(~ grp), robust = TRUE)   # intercept = Healthy, coefficient k = group k vs Healthy
  for (k in 2:length(grps)) {
    dis <- grps[k]
    tt <- as.data.table(topTags(glmQLFTest(fit, coef = k), n = Inf, sort.by = "PValue")$table, keep.rownames = "gene")
    smp_d <- s$sample[s$group == dis]; smp_c <- s$sample[s$group == ctrl]
    nd <- sum(s[group == dis, n_cells]); nc <- sum(s[group == ctrl, n_cells])
    tt[, pct_disease := round(100 * rowSums(pb$detected[gene, smp_d, drop = FALSE]) / nd, 1)]
    tt[, pct_healthy := round(100 * rowSums(pb$detected[gene, smp_c, drop = FALSE]) / nc, 1)]
    tt <- cbind(DATASET = d, disease = dis, tt)
    fwrite(tt, file.path(tab, "de", sprintf("%s__%s_vs_%s.csv", d, dis, ctrl)))
    all_de[[length(all_de) + 1]] <- tt
    up <- tt[FDR < fdr & logFC >= lfc, gene]; down <- tt[FDR < fdr & logFC <= -lfc, gene]
    summ[[length(summ) + 1]] <- data.table(
      DATASET = d, disease = dis, n_healthy = length(smp_c), n_disease = length(smp_d), cells_healthy = nc, cells_disease = nd,
      genes_tested = nrow(tt), n_fdr = sum(tt$FDR < fdr), n_up = length(up), n_down = length(down),
      top_up = paste(head(up, 10), collapse = ", "), top_down = paste(head(down, 10), collapse = ", "))
    cat(sprintf("%s %s vs %s: %d vs %d samples, %d genes, FDR < %s: %d (up %d, down %d with |log2FC| >= %s)\n",
                d, dis, ctrl, length(smp_d), length(smp_c), nrow(tt), fdr, sum(tt$FDR < fdr), length(up), length(down), lfc))
  }
}
fwrite(rbindlist(all_de), file.path(tab, "de_all.csv.gz"))
fwrite(rbindlist(summ), file.path(tab, "de_summary.csv"))
writeLines(capture.output(sessionInfo()), file.path(res, "session_info_03.txt"))
