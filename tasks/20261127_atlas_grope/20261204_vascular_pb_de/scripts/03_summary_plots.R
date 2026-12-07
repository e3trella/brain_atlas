# 03_summary_plots.R: DE gene / DA peak counts per contrast, volcano plots, and consistency across datasets of the same disease.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
cfg <- read_config(); td <- task_dir()
tab <- file.path(td, "results", "tables"); pdir <- file.path(td, "results", "plots")
dir.create(pdir, recursive = TRUE, showWarnings = FALSE)

mods <- c(rna = "RNA x_bc (genes)", atac = "ATAC x_bc (peaks)", rna_measured = "RNA measured (genes)")
de <- rbindlist(lapply(names(mods), function(m) {
  x <- readRDS(file.path(tab, sprintf("de_results_%s.rds", m)))
  if (m != "atac") x[, `:=`(feature = gene, label = gene)] else x[, `:=`(feature = peak, label = closest_gene)]
  x[, .(modality, DATASET, DISEASE, feature, label, logFC, logCPM, PValue, FDR, sig)]
}))
ct <- fread(file.path(tab, "contrasts.csv"))
col_up <- "#ec4647"; col_down <- "#257de0"; col_ns <- "#c2c2c2"
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "#efefef")))

# ---- 1. DE / DA counts heatmap (fill = up + down, label = up / down; NT = not tested) ----
ct[, contrast := paste0(DATASET, ": ", DISEASE)]
ct[, modality := factor(mods[modality], levels = rev(mods))]
ct[, contrast := factor(contrast, levels = unique(ct[order(DISEASE, DATASET), contrast]))]
ct[, label := ifelse(status == "tested", sprintf("%d / %d\n(%d v %d)", n_up, n_down, n_disease, n_healthy),
                     sprintf("NT\n(%d v %d)", n_disease, n_healthy))]
p <- ggplot(ct, aes(contrast, modality)) +
  geom_tile(aes(fill = ifelse(status == "tested", n_up + n_down, NA)), colour = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 2.4, lineheight = 0.9) +
  scale_fill_gradient(low = "#cce3fd", high = "#1757ac", trans = "log1p", na.value = "#f4f4f4",
                      name = sprintf("DE features\nFDR < %s, |log2FC| >= %s", cfg$fdr, cfg$lfc)) +
  labs(x = NULL, y = NULL, title = "Vascular, disease vs Healthy: DE genes / DA peaks, up / down (n disease v n Healthy samples)",
       subtitle = sprintf("x_bc: MIDAS batch-corrected; measured: merged_rna.h5ad counts. NT: not tested (< %d samples with >= %d cells in a group)",
                          cfg$min_samples, cfg$min_cells)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(pdir, "01_de_counts.png"), p, width = 13, height = 3.8, dpi = 150)

# ---- 2. Volcano plots, one file per modality, one panel per contrast (ATAC labelled by closest gene) ----
for (m in names(mods)) {
  d <- de[modality == m]
  if (!nrow(d)) next
  d[, contrast := paste0(DATASET, ": ", DISEASE)]
  d[, dir := fifelse(!sig, "ns", fifelse(logFC > 0, "up", "down"))]
  lab <- d[sig == TRUE][order(PValue), head(.SD, cfg$n_label), by = contrast]
  n_panel <- uniqueN(d$contrast); nc <- min(5, n_panel)
  p <- ggplot(d, aes(logFC, -log10(PValue))) +
    geom_point(data = d[dir == "ns"], colour = col_ns, size = 0.4) +
    geom_point(data = d[dir != "ns"], aes(colour = dir), size = 0.7) +
    geom_text_repel(data = lab, aes(label = label), size = 2.2, max.overlaps = 30, segment.size = 0.2, min.segment.length = 0) +
    geom_vline(xintercept = c(-1, 1) * cfg$lfc, linetype = "dashed", linewidth = 0.3, colour = "#999999") +
    scale_colour_manual(values = c(up = col_up, down = col_down), name = NULL) +
    facet_wrap(~ contrast, ncol = nc, scales = "free") +
    labs(title = sprintf("Disease vs Healthy, Vascular: %s", mods[m]),
         subtitle = sprintf("coloured: FDR < %s and |log2FC| >= %s; labelled: top %d by p value%s", cfg$fdr, cfg$lfc, cfg$n_label,
                            if (m == "atac") " (closest gene)" else ""),
         x = "log2FC (disease / Healthy)", y = "-log10 p")
  ggsave(file.path(pdir, sprintf("02_volcano_%s.png", m)), p,
         width = 3.2 * nc, height = 3 * ceiling(n_panel / nc) + 0.8, dpi = 150, limitsize = FALSE)
}

# ---- 3. Consistency across datasets of the same disease ----
multi <- de[, .(n_ds = uniqueN(DATASET)), by = .(modality, DISEASE)][n_ds >= 2]
cons <- merge(de, multi, by = c("modality", "DISEASE"))

# 3a. features significant in >= 2 datasets in the same direction
g <- cons[, .(label = label[1], n_tested = .N, n_up = sum(sig & logFC > 0), n_down = sum(sig & logFC < 0), mean_logFC = mean(logFC),
              datasets_sig = paste(DATASET[sig], collapse = "; ")), by = .(modality, DISEASE, n_ds, feature)]
g <- g[pmax(n_up, n_down) >= 2][order(modality, DISEASE, -pmax(n_up, n_down), -abs(mean_logFC))]
fwrite(g, file.path(tab, "consistent_features.csv"))

# 3b. Pearson r of log2FC between datasets of the same disease, over features tested in both
w <- dcast(cons, modality + DISEASE + feature ~ DATASET, value.var = "logFC")
cr <- rbindlist(lapply(split(multi, by = c("modality", "DISEASE")), function(mm) {
  ds <- cons[modality == mm$modality & DISEASE == mm$DISEASE, unique(DATASET)]
  x <- w[modality == mm$modality & DISEASE == mm$DISEASE]
  pr <- CJ(a = ds, b = ds)[a < b]
  pr[, `:=`(r = mapply(function(i, j) cor(x[[i]], x[[j]], use = "complete.obs"), a, b),
            n_features = mapply(function(i, j) sum(!is.na(x[[i]]) & !is.na(x[[j]])), a, b))]
  pr[, .(modality = mm$modality, DISEASE = mm$DISEASE, dataset_1 = a, dataset_2 = b, r, n_features)]
}))
fwrite(cr, file.path(tab, "lfc_correlation_between_datasets.csv"))

if (nrow(cr)) {
  cr2 <- rbind(cr, cr[, .(modality, DISEASE, dataset_1 = dataset_2, dataset_2 = dataset_1, r, n_features)])
  cr2[, modality := factor(mods[modality], levels = mods)]
  p <- ggplot(cr2, aes(dataset_1, dataset_2, fill = r)) +
    geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", r)), size = 2.6) +
    scale_fill_gradient2(low = col_down, mid = "#efefef", high = col_up, midpoint = 0, limits = c(-1, 1)) +
    facet_grid(modality ~ DISEASE, scales = "free", space = "free") +
    labs(x = NULL, y = NULL, title = "Pearson r of log2FC (disease vs Healthy) between datasets of the same disease, Vascular",
         subtitle = "features tested in both datasets") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  ggsave(file.path(pdir, "03_lfc_correlation_between_datasets.png"), p, width = 10, height = 6, dpi = 150)
}

# 3c. log2FC per dataset for the consistent genes (RNA, top 25 per disease)
top <- g[modality == "rna"][, head(.SD, 25), by = DISEASE]
if (nrow(top)) {
  d <- merge(cons[modality == "rna"], top[, .(DISEASE, feature)], by = c("DISEASE", "feature"))
  d[, feature := factor(feature, levels = unique(top[order(mean_logFC), feature]))]
  p <- ggplot(d, aes(DATASET, feature)) +
    geom_point(aes(colour = logFC, size = -log10(FDR))) +
    geom_point(data = d[sig == TRUE], shape = 1, colour = "black", aes(size = -log10(FDR)), stroke = 0.3) +
    scale_colour_gradient2(low = col_down, mid = "#efefef", high = col_up, midpoint = 0, name = "log2FC") +
    scale_size_continuous(range = c(0.8, 4), name = "-log10 FDR") +
    facet_wrap(~ DISEASE, scales = "free", nrow = 1) +
    labs(x = NULL, y = NULL, title = "Genes DE in >= 2 datasets of the same disease (Vascular RNA; black ring = DE)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(pdir, "04_consistent_genes_rna.png"), p, width = 3 + 2.2 * uniqueN(d$DISEASE),
         height = 2 + 0.16 * max(top[, .N, by = DISEASE]$N), dpi = 150, limitsize = FALSE)
}
cat("consistent features (>= 2 datasets, same direction):\n"); print(g[, .N, by = .(modality, DISEASE)])
cat("\nlog2FC correlation between datasets:\n"); print(cr, nrows = 100)
