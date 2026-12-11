# 04_compare_measured.R: RNA DE from MIDAS x_bc counts vs measured counts, same samples, contrasts and design (02_de.R).
# Per contrast: DE counts and overlap, Pearson r and slope of log2FC (genes tested in both), fraction p < 0.05, common BCV.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
tab <- file.path(td, "results", "tables"); pdir <- file.path(td, "results", "plots")
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "#efefef")))

x <- readRDS(file.path(tab, "de_results_rna.rds"))
m <- readRDS(file.path(tab, "de_results_rna_measured.rds"))
j <- merge(x[, .(DATASET, DISEASE, gene, lfc_x = logFC, p_x = PValue, sig_x = sig)],
           m[, .(DATASET, DISEASE, gene, lfc_m = logFC, p_m = PValue, sig_m = sig)], by = c("DATASET", "DISEASE", "gene"))
j[, contrast := paste0(DATASET, ": ", DISEASE)]

# common BCV with the design of 02_de.R
pb <- readRDS(file.path(td, "results", "pb_counts.rds")); gm <- pb$groups
ct <- fread(file.path(tab, "contrasts.csv"))[modality == "rna" & status == "tested"]
bcv <- rbindlist(lapply(seq_len(nrow(ct)), function(i) {
  regs <- strsplit(ct$regions[i], "; ")[[1]]
  s <- gm[DATASET == ct$DATASET[i] & DISEASE %in% c(ct$DISEASE[i], cfg$reference) & n_cells >= cfg$min_cells &
          get(cfg$region_col) %in% regs]
  s[, disease := factor(DISEASE, levels = c(cfg$reference, ct$DISEASE[i]))]
  s[, region := factor(get(cfg$region_col))]
  des <- if (nlevels(s$region) > 1) model.matrix(~ region + disease, s) else model.matrix(~ disease, s)
  b <- sapply(list(x_bc = pb$rna, measured = pb$rna_measured), function(C) {
    y <- DGEList(C[, s$batch])
    y <- normLibSizes(y[filterByExpr(y, design = des), , keep.lib.sizes = FALSE])
    sqrt(estimateDisp(y, des)$common.dispersion)
  })
  data.table(DATASET = ct$DATASET[i], DISEASE = ct$DISEASE[i], bcv_x = b[["x_bc"]], bcv_m = b[["measured"]],
             median_lib_x = median(colSums(pb$rna[, s$batch])), median_lib_m = median(colSums(pb$rna_measured[, s$batch])))
}))

# de_x_total / de_m_total: all DE genes of each count type; de_x / de_m / de_both: among genes tested with both
cmp <- j[, .(n_both_tested = .N, de_x = sum(sig_x), de_m = sum(sig_m), de_both = sum(sig_x & sig_m),
             de_both_same_dir = sum(sig_x & sig_m & sign(lfc_x) == sign(lfc_m)),
             r_lfc = cor(lfc_x, lfc_m), slope_x_on_m = coef(lm(lfc_x ~ lfc_m))[2],
             sd_lfc_x = sd(lfc_x), sd_lfc_m = sd(lfc_m),
             p05_x = mean(p_x < 0.05), p05_m = mean(p_m < 0.05)), by = .(DATASET, DISEASE)]
cmp <- merge(cmp, bcv, by = c("DATASET", "DISEASE"))
tot <- dcast(fread(file.path(tab, "contrasts.csv"))[status == "tested"],
             DATASET + DISEASE ~ modality, value.var = c("n_features", "n_up", "n_down"))
setnames(tot, sub("_rna_measured$", "_m", sub("_rna$", "_x", names(tot))))
tot[, `:=`(de_x_total = n_up_x + n_down_x, de_m_total = n_up_m + n_down_m)]
cmp <- merge(tot, cmp, by = c("DATASET", "DISEASE"))
fwrite(cmp, file.path(tab, "compare_measured_vs_xbc.csv"))
print(cmp[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)], width = 250)

# log2FC scatter per contrast
nc <- 5; nr <- ceiling(nrow(cmp) / nc)
j[, de := factor(fifelse(sig_x & sig_m, "both", fifelse(sig_x, "x_bc only", fifelse(sig_m, "measured only", "neither"))),
                 levels = c("neither", "x_bc only", "measured only", "both"))]
lab <- cmp[, .(contrast = paste0(DATASET, ": ", DISEASE), txt = sprintf("r = %.2f\nDE x_bc %d, measured %d, both %d",
                                                                        r_lfc, de_x_total, de_m_total, de_both))]
p <- ggplot(j[order(de)], aes(lfc_m, lfc_x)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, colour = "#999999") +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "#999999") + geom_vline(xintercept = 0, linewidth = 0.2, colour = "#999999") +
  geom_point(aes(colour = de), size = 0.4) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.05, vjust = 1.2, size = 2.3, inherit.aes = FALSE) +
  scale_colour_manual(values = c(neither = "#c2c2c2", `x_bc only` = "#257de0", `measured only` = "#ec4647", both = "#222222"), name = "DE") +
  facet_wrap(~ contrast, ncol = nc, scales = "free") +
  labs(x = "log2FC, measured counts", y = "log2FC, MIDAS x_bc counts",
       title = sprintf("%s RNA DE: MIDAS x_bc vs measured counts (points: genes tested in both; grey line y = x)", cfg$cell_type),
       subtitle = "DE counts: all DE genes of each count type; both: DE with both")
ggsave(file.path(pdir, "05_lfc_xbc_vs_measured.png"), p, width = 3.2 * nc + 1.2, height = 2.9 * nr + 0.8, dpi = 150)

# p value histograms
h <- rbind(j[, .(contrast, counts = "x_bc", p = p_x)], j[, .(contrast, counts = "measured", p = p_m)])
p <- ggplot(h, aes(p, fill = counts)) +
  geom_histogram(breaks = seq(0, 1, 0.05), position = "identity", alpha = 0.5) +
  scale_fill_manual(values = c(x_bc = "#257de0", measured = "#ec4647"), name = NULL) +
  facet_wrap(~ contrast, ncol = nc, scales = "free_y") +
  labs(x = "p value", y = "genes", title = sprintf("%s RNA DE: p value distribution, MIDAS x_bc vs measured counts (genes tested in both)",
                                                   cfg$cell_type))
ggsave(file.path(pdir, "06_pvalue_hist_xbc_vs_measured.png"), p, width = 3 * nc + 1, height = 2.4 * nr + 0.8, dpi = 150)
