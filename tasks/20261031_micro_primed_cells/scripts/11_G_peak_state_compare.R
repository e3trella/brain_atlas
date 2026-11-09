# 11_G_peak_state_compare.R: are the sample-level open fractions of the 48 G TSS +/- 2 kb peaks the same across states?
# Unit: sample (batch) x state with >= 10 cells; pct = fraction of cells with the peak open (ATAC binary). All samples
# (disease and Healthy); no depth covariate (researcher decision). States kept if present in >= 5 samples; samples kept
# if they have >= 2 kept states (within-sample comparison).
# Per peak: lm(pct ~ state + sample), sample as block. F test of state (all states equal), BH over peaks.
# Contrasts: each state vs the mean of the other states; C2 vs C1; C2 vs C0 (t tests from the same model), BH over
# all peaks x contrasts. Versions: all modalities, multiome datasets only.
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(ggplot2) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
out_dir <- res_path("A_program", "G_peak_state_compare")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
gwin <- fread(res_path("A_program", "state_disease_DA", "G_tss2kb_peaks.csv"))[order(gene, peak)]
gwin[, label := paste0(gene, "\n", peak)]
cnt <- GetAssayData(obj, assay = "ATAC", layer = "counts")[gwin$peak, ]
state_lv <- unique(md$mg_level3)
state_lv <- state_lv[order(as.integer(sub("^C(\\d+)_.*", "\\1", state_lv)))]
C1 <- "C1_Homeo_CX3CR1"; C0 <- "C0_Homeo_LowFeature"

md[, unit := paste(batch, mg_level3, sep = "|")]
units <- md[, .(n_cells = .N, depth = mean(nCount_ATAC), DATASET = DATASET[1], DISEASE = DISEASE[1],
                modality = DATA_MODALITY[1], state = mg_level3[1], sample = batch[1]), by = unit][n_cells >= 10]
cells <- md[unit %in% units$unit]
M <- Matrix::sparse.model.matrix(~ 0 + factor(unit, levels = units$unit), data = cells)
P <- as.matrix(cnt[, cells$cell] %*% M) %*% diag(1 / units$n_cells)
dimnames(P) <- list(gwin$peak, units$unit)

res_F <- list(); res_C <- list(); long_all <- list()
for (ver in c("all", "multiome")) {
  u <- if (ver == "multiome") units[modality == "snRNA_snATAC"] else copy(units)
  keep_st <- u[, .N, by = state][N >= 5]$state
  u <- u[state %in% keep_st]
  u <- u[sample %in% u[, .N, by = sample][N >= 2]$sample]
  keep_st <- intersect(state_lv, unique(u$state))
  u[, state := factor(state, levels = c(C1, setdiff(keep_st, C1)))]
  u[, sample := factor(sample)]
  cat(sprintf("\n==== %s: samples %d | states %d | units %d\n", ver, nlevels(u$sample), length(keep_st), nrow(u)))
  print(u[, .(samples = .N, median_cells = as.numeric(median(n_cells)), median_depth = round(median(depth))), by = state][order(state)])
  fwrite(u, file.path(out_dir, sprintf("units_%s.csv", ver)))
  K <- nlevels(u$state); st <- levels(u$state)
  # contrast vectors over state means (sum to zero)
  cons <- lapply(st, function(s) { v <- rep(-1 / (K - 1), K); v[st == s] <- 1; v })
  names(cons) <- paste0(st, "_vs_others")
  cons[[paste0(C2, "_vs_", C1)]] <- (st == C2) - (st == C1)
  cons[[paste0(C2, "_vs_", C0)]] <- (st == C2) - (st == C0)
  for (pk in gwin$peak) {
    d <- data.table(u[, .(unit, state, sample)], pct = P[pk, u$unit])
    long_all[[length(long_all) + 1]] <- d[, .(version = ver, peak = pk, unit, state, sample, pct)]
    if (var(d$pct) == 0) next
    f1 <- lm(pct ~ sample + state, data = d); f0 <- lm(pct ~ sample, data = d)
    a <- anova(f0, f1)
    res_F[[length(res_F) + 1]] <- data.table(version = ver, peak = pk, F = a$F[2], df1 = a$Df[2], df2 = a$Res.Df[2],
                                             p = a$`Pr(>F)`[2], mean_pct = mean(d$pct))
    b <- coef(f1); V <- vcov(f1)
    idx <- paste0("state", st[-1])
    ok <- !is.na(b[idx])
    bs <- c(0, b[idx]); bs[is.na(bs)] <- 0
    Vs <- matrix(0, K, K); Vs[c(FALSE, ok), c(FALSE, ok)] <- V[idx[ok], idx[ok]]
    res_C[[length(res_C) + 1]] <- rbindlist(lapply(names(cons), function(cn) {
      cv <- cons[[cn]]; est <- sum(cv * bs); se <- sqrt(as.numeric(t(cv) %*% Vs %*% cv))
      data.table(version = ver, peak = pk, contrast = cn, diff = est, se = se, t = est / se,
                 p = 2 * pt(-abs(est / se), f1$df.residual))
    }))
  }
}
res_F <- rbindlist(res_F)[, fdr := p.adjust(p, "BH"), by = version]
res_C <- rbindlist(res_C)[, fdr := p.adjust(p, "BH"), by = version]
res_F <- merge(res_F, gwin[, .(peak, gene)], by = "peak"); res_C <- merge(res_C, gwin[, .(peak, gene)], by = "peak")
fwrite(res_F[order(version, p)], file.path(out_dir, "F_test_state.csv"))
fwrite(res_C[order(version, contrast, p)], file.path(out_dir, "contrasts_state.csv"))
long_all <- rbindlist(long_all)
fwrite(long_all, file.path(out_dir, "G_peak_sample_state_pct.csv"))

options(width = 250)
for (ver in c("all", "multiome")) {
  cat(sprintf("\n==== %s | F test (all states equal): peaks tested %d | FDR < 0.05: %d\n", ver,
              nrow(res_F[version == ver]), sum(res_F[version == ver]$fdr < 0.05)))
  print(res_F[version == ver][order(p), .(gene, peak, mean_pct = round(mean_pct, 3), F = round(F, 1), df1, df2,
                                          p = signif(p, 2), fdr = signif(fdr, 2))], nrow = 60)
  rc <- res_C[version == ver & fdr < 0.05]
  cat(sprintf("\n%s | contrasts with FDR < 0.05: %d (up %d, down %d)\n", ver, nrow(rc), sum(rc$diff > 0), sum(rc$diff < 0)))
  print(rc[, .(up = sum(diff > 0), down = sum(diff < 0)), by = contrast][order(contrast)])
  cat(sprintf("\n%s | C2 contrasts, FDR < 0.05:\n", ver))
  print(rc[grepl(paste0("^", C2), contrast)][order(contrast, p), .(contrast, gene, peak, diff = round(diff, 3),
        p = signif(p, 2), fdr = signif(fdr, 2))], nrow = 200)
}

# Plots
for (ver in c("all", "multiome")) {
  d <- long_all[version == ver]
  d[, cpct := pct - mean(pct), by = .(peak, sample)]
  h <- d[, .(cpct = mean(cpct)), by = .(peak, state)]
  h <- merge(h, gwin[, .(peak, label)], by = "peak")
  fl <- res_F[version == ver, .(peak, fdr)]
  h <- merge(h, fl, by = "peak", all.x = TRUE)
  h[, row := paste0(sub("\n", " ", label), ifelse(!is.na(fdr) & fdr < 0.05, " *", ""))]
  h[, row := factor(row, levels = rev(unique(row[order(label)])))]
  h[, state := factor(state, levels = state_lv)]
  lim <- max(abs(h$cpct))
  g <- ggplot(h, aes(state, row, fill = cpct)) + geom_tile(colour = "white") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim),
                         name = "pct - sample mean") +
    labs(x = NULL, y = NULL, title = sprintf("G TSS +/- 2 kb peaks across states (%s; within-sample centred)", ver),
         subtitle = "* F test FDR < 0.05 (pct ~ state + sample)") +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(out_dir, sprintf("heatmap_%s.pdf", ver)), g, width = 8, height = 11)

  d <- merge(d, gwin[, .(peak, label)], by = "peak")
  d[, label := factor(label, levels = gwin$label)]
  d[, state := factor(state, levels = state_lv)]
  lab <- merge(gwin[, .(peak, label)], res_F[version == ver, .(peak, p, fdr)], by = "peak", all.x = TRUE)
  lab[, txt := fifelse(is.na(p), "constant", sprintf("F test P = %.2g, FDR = %.2g", p, fdr))]
  lab[, label := factor(label, levels = gwin$label)]
  g <- ggplot(d, aes(state, pct)) +
    geom_line(aes(group = sample), colour = "grey50", alpha = 0.12, linewidth = 0.3) +
    geom_boxplot(aes(fill = state), outlier.shape = NA, width = 0.6, alpha = 0.6) +
    geom_point(size = 0.4, alpha = 0.4, position = position_jitter(width = 0.12, height = 0)) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.05, vjust = 1.3, size = 2.5) +
    facet_wrap(~ label, ncol = 6, scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
    labs(x = NULL, y = "fraction of cells with peak open (per sample)",
         title = sprintf("G TSS +/- 2 kb peaks across states (%s); lines join states of the same sample", ver)) +
    theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 6),
                                    strip.text = element_text(size = 7), legend.position = "none")
  ggsave(file.path(out_dir, sprintf("boxplots_%s.pdf", ver)), g, width = 24, height = 30)
}
cat("\nplots written\n")
