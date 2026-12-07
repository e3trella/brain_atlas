# 03_summary_plots.R: DE gene counts per contrast, volcano plots, and consistency across datasets of the same disease.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
cfg <- read_config(); td <- task_dir()
tab <- file.path(td, "results", "tables"); pdir <- file.path(td, "results", "plots")
dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
ctype <- cfg$cell_type

mods <- c(rna = "RNA x_bc", rna_measured = "RNA measured")
de <- rbindlist(lapply(names(mods), function(m)
  readRDS(file.path(tab, sprintf("de_results_%s.rds", m)))[, .(modality, DATASET, DISEASE, gene, logFC, logCPM, PValue, FDR, sig)]))
ct <- fread(file.path(tab, "contrasts.csv"))
col_up <- "#ec4647"; col_down <- "#257de0"; col_ns <- "#c2c2c2"
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "#efefef")))

# ---- 1. DE counts heatmap (fill = up + down, label = up / down; NT = not tested) ----
ct[, contrast := paste0(DATASET, ": ", DISEASE)]
ct[, modality := factor(mods[modality], levels = rev(mods))]
ct[, contrast := factor(contrast, levels = unique(ct[order(DISEASE, DATASET), contrast]))]
ct[, label := ifelse(status == "tested", sprintf("%d / %d\n(%d v %d)", n_up, n_down, n_disease, n_healthy),
                     sprintf("NT\n(%d v %d)", n_disease, n_healthy))]
p <- ggplot(ct, aes(contrast, modality)) +
  geom_tile(aes(fill = ifelse(status == "tested", n_up + n_down, NA)), colour = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 2.4, lineheight = 0.9) +
  scale_fill_gradient(low = "#cce3fd", high = "#1757ac", trans = "log1p", na.value = "#f4f4f4",
                      name = sprintf("DE genes\nFDR < %s, |log2FC| >= %s", cfg$fdr, cfg$lfc)) +
  labs(x = NULL, y = NULL, title = sprintf("%s, disease vs Healthy: DE genes, up / down (n disease v n Healthy samples)", ctype),
       subtitle = sprintf("x_bc: MIDAS batch-corrected; measured: merged_rna.h5ad counts. NT: not tested (< %d samples with >= %d cells in a group)",
                          cfg$min_samples, cfg$min_cells)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(pdir, "01_de_counts.png"), p, width = 15, height = 3.4, dpi = 150)

# ---- 2. Volcano plots, one file per count type, one panel per tested contrast ----
for (m in names(mods)) {
  d <- de[modality == m]
  d[, contrast := paste0(DATASET, ": ", DISEASE)]
  d[, dir := fifelse(!sig, "ns", fifelse(logFC > 0, "up", "down"))]
  lab <- d[sig == TRUE][order(PValue), head(.SD, cfg$n_label), by = contrast]
  n_panel <- uniqueN(d$contrast); nc <- min(5, n_panel)
  p <- ggplot(d, aes(logFC, -log10(PValue))) +
    geom_point(data = d[dir == "ns"], colour = col_ns, size = 0.4) +
    geom_point(data = d[dir != "ns"], aes(colour = dir), size = 0.7) +
    geom_text_repel(data = lab, aes(label = gene), size = 2.2, max.overlaps = 30, segment.size = 0.2, min.segment.length = 0) +
    geom_vline(xintercept = c(-1, 1) * cfg$lfc, linetype = "dashed", linewidth = 0.3, colour = "#999999") +
    scale_colour_manual(values = c(up = col_up, down = col_down), name = NULL) +
    facet_wrap(~ contrast, ncol = nc, scales = "free") +
    labs(title = sprintf("Disease vs Healthy, %s: %s", ctype, mods[m]),
         subtitle = sprintf("coloured: FDR < %s and |log2FC| >= %s; labelled: top %d by p value", cfg$fdr, cfg$lfc, cfg$n_label),
         x = "log2FC (disease / Healthy)", y = "-log10 p")
  ggsave(file.path(pdir, sprintf("02_volcano_%s.png", m)), p,
         width = 3.2 * nc, height = 3 * ceiling(n_panel / nc) + 0.8, dpi = 150, limitsize = FALSE)
}

# ---- 3. Consistency across datasets of the same disease ----
multi <- de[, .(n_ds = uniqueN(DATASET)), by = .(modality, DISEASE)][n_ds >= 2]
cons <- merge(de, multi, by = c("modality", "DISEASE"))

# 3a. genes DE in >= 2 datasets in the same direction
g <- cons[, .(n_tested = .N, n_up = sum(sig & logFC > 0), n_down = sum(sig & logFC < 0), mean_logFC = mean(logFC),
              datasets_sig = paste(DATASET[sig], collapse = "; ")), by = .(modality, DISEASE, n_ds, gene)]
g <- g[pmax(n_up, n_down) >= 2][order(modality, DISEASE, -pmax(n_up, n_down), -abs(mean_logFC))]
fwrite(g, file.path(tab, "consistent_genes.csv"))

# 3b. Pearson r of log2FC between datasets of the same disease, over genes tested in both
w <- dcast(cons, modality + DISEASE + gene ~ DATASET, value.var = "logFC")
cr <- rbindlist(lapply(split(multi, by = c("modality", "DISEASE")), function(mm) {
  ds <- cons[modality == mm$modality & DISEASE == mm$DISEASE, unique(DATASET)]
  x <- w[modality == mm$modality & DISEASE == mm$DISEASE]
  pr <- CJ(a = ds, b = ds)[a < b]
  pr[, `:=`(r = mapply(function(i, j) cor(x[[i]], x[[j]], use = "complete.obs"), a, b),
            n_genes = mapply(function(i, j) sum(!is.na(x[[i]]) & !is.na(x[[j]])), a, b))]
  pr[, .(modality = mm$modality, DISEASE = mm$DISEASE, dataset_1 = a, dataset_2 = b, r, n_genes)]
}))
fwrite(cr, file.path(tab, "lfc_correlation_between_datasets.csv"))

if (nrow(cr)) {
  cr2 <- rbind(cr, cr[, .(modality, DISEASE, dataset_1 = dataset_2, dataset_2 = dataset_1, r, n_genes)])
  cr2[, modality := factor(mods[modality], levels = mods)]
  p <- ggplot(cr2, aes(dataset_1, dataset_2, fill = r)) +
    geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", r)), size = 2.6) +
    scale_fill_gradient2(low = col_down, mid = "#efefef", high = col_up, midpoint = 0, limits = c(-1, 1)) +
    facet_grid(modality ~ DISEASE, scales = "free", space = "free") +
    labs(x = NULL, y = NULL, title = sprintf("Pearson r of log2FC (disease vs Healthy) between datasets of the same disease, %s", ctype),
         subtitle = "genes tested in both datasets") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  ggsave(file.path(pdir, "03_lfc_correlation_between_datasets.png"), p, width = 12, height = 6, dpi = 150)
}

# 3c. log2FC per dataset for the consistent genes (top 25 per disease), one file per count type
for (m in names(mods)) {
  top <- g[modality == m][, head(.SD, 25), by = DISEASE]
  if (!nrow(top)) next
  d <- merge(cons[modality == m], top[, .(DISEASE, gene)], by = c("DISEASE", "gene"))
  d[, gene := factor(gene, levels = unique(top[order(mean_logFC), gene]))]
  p <- ggplot(d, aes(DATASET, gene)) +
    geom_point(aes(colour = logFC, size = -log10(FDR))) +
    geom_point(data = d[sig == TRUE], shape = 1, colour = "black", aes(size = -log10(FDR)), stroke = 0.3) +
    scale_colour_gradient2(low = col_down, mid = "#efefef", high = col_up, midpoint = 0, name = "log2FC") +
    scale_size_continuous(range = c(0.8, 4), name = "-log10 FDR") +
    facet_wrap(~ DISEASE, scales = "free", nrow = 1) +
    labs(x = NULL, y = NULL, title = sprintf("Genes DE in >= 2 datasets of the same disease (%s, %s; black ring = DE)", ctype, mods[m])) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(pdir, sprintf("04_consistent_genes_%s.png", m)), p, width = 3 + 2.2 * uniqueN(d$DISEASE),
         height = 2 + 0.16 * max(top[, .N, by = DISEASE]$N), dpi = 150, limitsize = FALSE)
}
cat("consistent genes (>= 2 datasets, same direction):\n"); print(g[, .N, by = .(modality, DISEASE)])
cat("\nlog2FC correlation between datasets:\n"); print(cr, nrows = 100)
