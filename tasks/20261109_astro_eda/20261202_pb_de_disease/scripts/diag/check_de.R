# Checks of the DE steps (printed only), for the object counts (midas) and the measured counts:
# pseudobulk tables, sample selection, design and tested coefficient, refit vs stored results, sign of logFC,
# BH within each contrast, and the QL fit without estimateDisp vs the classic estimateDisp pipeline.
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(Matrix) })
td <- "tasks/20261109_astro_eda/20261202_pb_de_disease"
cfg <- yaml::read_yaml(file.path(td, "config.yaml")); rc <- cfg$region_col; ref <- cfg$reference
setDTthreads(cfg$threads)
cat("edgeR", as.character(packageVersion("edgeR")), "; glmQLFit.DGEList default legacy =",
    deparse(formals(edgeR:::glmQLFit.DGEList)$legacy), "\n")
ncount <- fread(file.path(td, "results", "astro_cells.csv.gz"))[, .(nCount = sum(nCount_RNA)), by = batch]

# same selection, design and filtering as 02_de.R
prep <- function(gm, X, p, d, dis) {
  s <- gm[pop == p & DATASET == d & DISEASE %in% c(dis, ref) & n_cells >= cfg$min_cells]
  both <- s[, .(k = uniqueN(DISEASE) == 2), by = c(rc)][k == TRUE][[rc]]
  s <- s[get(rc) %in% both]
  s[, disease := factor(DISEASE, levels = c(ref, dis))]; s[, region := factor(get(rc))]
  design <- if (nlevels(s$region) > 1) model.matrix(~ region + disease, s) else model.matrix(~ disease, s)
  y <- DGEList(X[, s$group]); keep <- filterByExpr(y, design = design)
  list(s = s, design = design, y = normLibSizes(y[keep, , keep.lib.sizes = FALSE]))
}

for (src in c("midas", "measured")) {
  base <- if (src == "measured") file.path(td, "results", "measured") else file.path(td, "results")
  pb <- readRDS(file.path(base, "pb_counts.rds")); gm <- pb$groups; X <- pb$counts
  cat("\n=====", src, ": genes", nrow(X), " columns", ncol(X), "\n")
  cat("colnames == group:", identical(colnames(X), gm$group), "; duplicated groups:", anyDuplicated(gm$group),
      "; NA DATASET/DISEASE:", gm[is.na(DATASET) | is.na(DISEASE), .N], "; NA", rc, ":", gm[is.na(get(rc)), .N],
      "; lib_size vs colSums:", paste(all.equal(gm$lib_size, colSums(X)), collapse = " | "),
      "; max |diff| ignoring names:", max(abs(unname(gm$lib_size) - unname(colSums(X)))), "\n")
  al <- gm[pop == "all"]; lv <- gm[pop != "all"]
  S <- sparseMatrix(i = seq_len(nrow(lv)), j = match(lv$batch, al$batch), x = 1, dims = c(nrow(lv), nrow(al)))
  cat("max |all - sum of level1 columns|:", max(abs(X[, lv$group] %*% S - X[, al$group])),
      "; n_cells all == sum of level1:", all(al$n_cells == lv[, sum(n_cells), by = batch][match(al$batch, batch), V1]), "\n")
  r <- merge(al[, .(batch, lib_size)], ncount, by = "batch")
  cat("lib_size(all) vs sum(nCount_RNA): equal in", r[abs(lib_size - nCount) < 0.5, .N], "of", nrow(r),
      "samples; ratio range", sprintf("%.3f", range(r$lib_size / r$nCount)), "\n")
  if (src == "measured") for (b in c("MDD_F1", "GSM7698206_M1_Opioid", "NIH01", "AD_3329")) {
    fn <- file.path(td, "results", sprintf("tmp_measured_%s.csv", b)); if (!file.exists(fn)) next
    tmp <- fread(fn, header = TRUE); setnames(tmp, c("gene", "n"))
    cat(b, ": max |pseudobulk - per-row sum from diag/h5ad_match.py| =", max(abs(X[tmp$gene, paste0(b, "|all")] - tmp$n)), "\n")
  }

  de <- readRDS(file.path(base, "tables", "de_results.rds")); ct <- fread(file.path(base, "tables", "contrasts.csv"))
  cat("max |FDR - BH(PValue) within contrast|:", de[, .(m = max(abs(FDR - p.adjust(PValue, "BH")))), by = .(population, DATASET, DISEASE)][, max(m)],
      "; sig == (FDR < fdr & |logFC| >= lfc):", all(de$sig == (de$FDR < cfg$fdr & abs(de$logFC) >= cfg$lfc)), "\n")
  res <- list()
  for (i in which(ct$status == "tested")) {
    p <- ct$population[i]; d <- ct$DATASET[i]; dis <- ct$DISEASE[i]
    o <- prep(gm, X, p, d, dis); s <- o$s
    tt <- de[population == p & DATASET == d & DISEASE == dis]
    t2 <- topTags(glmQLFTest(glmQLFit(o$y, o$design, robust = TRUE), coef = ncol(o$design)), n = Inf)$table[tt$gene, ]
    lc <- cpm(o$y, log = TRUE, prior.count = 2)[tt$gene, ]
    dif <- rowMeans(lc[, s$disease == dis, drop = FALSE]) - rowMeans(lc[, s$disease == ref, drop = FALSE])
    for (g in tt[sig & sign(logFC) != sign(dif), gene]) {
      cp <- cpm(o$y)[g, ]
      cat(sprintf("sign mismatch %s %s %s %s: logFC %.2f, FDR %.2g, diff of mean logCPM %.2f, log2 ratio of mean CPM %.2f\n  CPM %s: %s\n  CPM %s: %s\n",
                  p, d, dis, g, tt[gene == g, logFC], tt[gene == g, FDR], dif[g],
                  log2(mean(cp[s$disease == dis]) / mean(cp[s$disease == ref])),
                  dis, paste(round(sort(cp[s$disease == dis]), 1), collapse = " "), ref, paste(round(sort(cp[s$disease == ref]), 1), collapse = " ")))
    }
    res[[length(res) + 1]] <- data.table(
      population = p, DATASET = d, DISEASE = dis, n = nrow(s), na_region = sum(is.na(s[[rc]])), design_rows = nrow(o$design),
      full_rank = qr(o$design)$rank == ncol(o$design), coef_ok = colnames(o$design)[ncol(o$design)] == paste0("disease", dis),
      n_ok = sum(s$disease == dis) == ct$n_disease[i] && sum(s$disease == ref) == ct$n_healthy[i],
      genes_same = setequal(rownames(o$y), tt$gene),
      refit_dlfc = max(abs(t2$logFC - tt$logFC)), refit_dp = max(abs(t2$PValue - tt$PValue)),
      r_lfc_meandiff = cor(tt$logFC, dif), sig_sign_mismatch = sum(tt$sig & sign(tt$logFC) != sign(dif)))
  }
  res <- rbindlist(res)
  cat("tested contrasts:", nrow(res), "\n")
  print(res[, .N, by = .(na_region = na_region > 0, rows_ok = design_rows == n, full_rank, coef_ok, n_ok, genes_same)])
  cat("refit vs stored: max |dlogFC|", max(res$refit_dlfc), " max |dPValue|", max(res$refit_dp), "\n")
  cat("cor(logFC, difference of group mean logCPM): range", sprintf("%.3f", range(res$r_lfc_meandiff)),
      "; DE genes whose sign differs from the mean difference:", sum(res$sig_sign_mismatch), "\n")
  print(res[r_lfc_meandiff < 0.9 | sig_sign_mismatch > 0, .(population, DATASET, DISEASE, n, r_lfc_meandiff, sig_sign_mismatch)])
  cat("contrasts with ~ region + disease:\n"); print(ct[status == "tested" & design != "~ disease", .(population, DATASET, DISEASE, regions)])

  if (src == "measured") {
    j <- ct[status == "tested"][order(-(n_up + n_down))][1]
    o <- prep(gm, X, j$population, j$DATASET, j$DISEASE)
    f1 <- glmQLFit(o$y, o$design, robust = TRUE)
    t1 <- topTags(glmQLFTest(f1, coef = ncol(o$design)), n = Inf)$table
    y2 <- estimateDisp(o$y, o$design, robust = TRUE)
    t2 <- topTags(glmQLFTest(glmQLFit(y2, o$design, robust = TRUE, legacy = TRUE), coef = ncol(o$design)), n = Inf)$table[rownames(t1), ]
    s1 <- t1$FDR < cfg$fdr & abs(t1$logFC) >= cfg$lfc; s2 <- t2$FDR < cfg$fdr & abs(t2$logFC) >= cfg$lfc
    cat(sprintf("\n%s %s %s: default QL fit, NB dispersion %s, median df.prior %.1f\n", j$population, j$DATASET, j$DISEASE,
                paste(signif(range(f1$dispersion), 3), collapse = "-"), median(f1$df.prior)))
    cat(sprintf("vs estimateDisp + glmQLFit(legacy = TRUE): cor logFC %.4f, Spearman -log10 P %.3f, DE %d vs %d, both %d\n",
                cor(t1$logFC, t2$logFC), cor(-log10(t1$PValue), -log10(t2$PValue), method = "spearman"), sum(s1), sum(s2), sum(s1 & s2)))
  }
}
