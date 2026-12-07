# 03_summary_plots.R: DE gene counts per contrast, volcano plots, and consistency across datasets of the same disease.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
# Optional argument `measured`: results of the measured-RNA pseudobulk (results/measured/), otherwise results/
cfg <- read_config(); td <- task_dir()
base <- if (identical(commandArgs(trailingOnly = TRUE)[1], "measured")) file.path(td, "results", "measured") else file.path(td, "results")
tab <- file.path(base, "tables"); pdir <- file.path(base, "plots")
dir.create(pdir, recursive = TRUE, showWarnings = FALSE)

de <- readRDS(file.path(tab, "de_results.rds"))
ct <- fread(file.path(tab, "contrasts.csv"))
pops <- c("all", sort(setdiff(unique(ct$population), "all")))
col_up <- "#ec4647"; col_down <- "#257de0"; col_ns <- "#c2c2c2"
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "#efefef")))

# ---- 1. DE gene counts heatmap (fill = up + down, label = up / down; NT = not tested) ----
ct[, contrast := paste0(DATASET, ": ", DISEASE)]
ct[, population := factor(population, levels = rev(pops))]
ct[, contrast := factor(contrast, levels = unique(ct[order(DISEASE, DATASET), contrast]))]
ct[, label := ifelse(status == "tested", sprintf("%d / %d\n(%d v %d)", n_up, n_down, n_disease, n_healthy),
                     sprintf("NT\n(%d v %d)", n_disease, n_healthy))]
p <- ggplot(ct, aes(contrast, population)) +
  geom_tile(aes(fill = ifelse(status == "tested", n_up + n_down, NA)), colour = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 2.4, lineheight = 0.9) +
  scale_fill_gradient(low = "#cce3fd", high = "#1757ac", trans = "log1p", na.value = "#f4f4f4",
                      name = sprintf("DE genes\nFDR < %s, |log2FC| >= %s", cfg$fdr, cfg$lfc)) +
  labs(x = NULL, y = NULL, title = "DE genes per contrast: up / down (n disease v n Healthy samples)",
       subtitle = sprintf("NT: not tested (< %d samples with >= %d cells in a group)", cfg$min_samples, cfg$min_cells)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(pdir, "01_de_counts.png"), p, width = 13, height = 4, dpi = 150)

# ---- 2. Volcano plots, one file per population, one panel per contrast ----
for (pp in pops) {
  d <- de[population == pp]
  if (!nrow(d)) next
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
    labs(title = sprintf("Disease vs Healthy, astrocytes: %s", pp),
         subtitle = sprintf("coloured: FDR < %s and |log2FC| >= %s; labelled: top %d by p value", cfg$fdr, cfg$lfc, cfg$n_label),
         x = "log2FC (disease / Healthy)", y = "-log10 p")
  ggsave(file.path(pdir, sprintf("02_volcano_%s.png", gsub("[^A-Za-z0-9]+", "_", pp))), p,
         width = 3.2 * nc, height = 3 * ceiling(n_panel / nc) + 0.8, dpi = 150, limitsize = FALSE)
}

# ---- 3. Consistency across datasets of the same disease ----
multi <- de[, .(n_ds = uniqueN(DATASET)), by = .(population, DISEASE)][n_ds >= 2]
cons <- merge(de, multi, by = c("population", "DISEASE"))

# 3a. genes significant in >= 2 datasets in the same direction
g <- cons[, .(n_tested = .N, n_up = sum(sig & logFC > 0), n_down = sum(sig & logFC < 0), mean_logFC = mean(logFC),
              datasets_sig = paste(DATASET[sig], collapse = "; ")), by = .(population, DISEASE, n_ds, gene)]
g <- g[pmax(n_up, n_down) >= 2][order(population, DISEASE, -pmax(n_up, n_down), -abs(mean_logFC))]
fwrite(g, file.path(tab, "consistent_genes.csv"))

# 3b. Pearson r of log2FC between datasets of the same disease, over genes tested in both
w <- dcast(cons, population + DISEASE + gene ~ DATASET, value.var = "logFC")
cr <- rbindlist(lapply(split(multi, by = c("population", "DISEASE")), function(m) {
  ds <- cons[population == m$population & DISEASE == m$DISEASE, unique(DATASET)]
  x <- w[population == m$population & DISEASE == m$DISEASE]
  pr <- CJ(a = ds, b = ds)[a < b]
  pr[, `:=`(r = mapply(function(i, j) cor(x[[i]], x[[j]], use = "complete.obs"), a, b),
            n_genes = mapply(function(i, j) sum(!is.na(x[[i]]) & !is.na(x[[j]])), a, b))]
  pr[, .(population = m$population, DISEASE = m$DISEASE, dataset_1 = a, dataset_2 = b, r, n_genes)]
}))
fwrite(cr, file.path(tab, "lfc_correlation_between_datasets.csv"))

cr2 <- rbind(cr, cr[, .(population, DISEASE, dataset_1 = dataset_2, dataset_2 = dataset_1, r, n_genes)])
cr2[, population := factor(population, levels = pops)]
p <- ggplot(cr2, aes(dataset_1, dataset_2, fill = r)) +
  geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", r)), size = 2.6) +
  scale_fill_gradient2(low = col_down, mid = "#efefef", high = col_up, midpoint = 0, limits = c(-1, 1)) +
  facet_grid(population ~ DISEASE, scales = "free", space = "free") +
  labs(x = NULL, y = NULL, title = "Pearson r of log2FC (disease vs Healthy) between datasets of the same disease",
       subtitle = "genes tested in both datasets") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(pdir, "03_lfc_correlation_between_datasets.png"), p, width = 12, height = 11, dpi = 150)

# 3c. log2FC per dataset for the consistent genes (top 25 per disease, all astrocytes)
top <- g[population == "all"][, head(.SD, 25), by = DISEASE]
if (nrow(top)) {
  d <- merge(cons[population == "all"], top[, .(DISEASE, gene)], by = c("DISEASE", "gene"))
  d[, gene := factor(gene, levels = unique(top[order(mean_logFC), gene]))]
  p <- ggplot(d, aes(DATASET, gene)) +
    geom_point(aes(colour = logFC, size = -log10(FDR))) +
    geom_point(data = d[sig == TRUE], shape = 1, colour = "black", aes(size = -log10(FDR)), stroke = 0.3) +
    scale_colour_gradient2(low = col_down, mid = "#efefef", high = col_up, midpoint = 0, name = "log2FC") +
    scale_size_continuous(range = c(0.8, 4), name = "-log10 FDR") +
    facet_wrap(~ DISEASE, scales = "free", nrow = 1) +
    labs(x = NULL, y = NULL, title = "Genes DE in >= 2 datasets of the same disease (all astrocytes; black ring = DE)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(pdir, "04_consistent_genes_all.png"), p, width = 3 + 2.2 * uniqueN(d$DISEASE),
         height = 2 + 0.16 * max(top[, .N, by = DISEASE]$N), dpi = 150, limitsize = FALSE)
}
cat("consistent genes (>= 2 datasets, same direction):\n"); print(g[, .N, by = .(population, DISEASE)])
cat("\nlog2FC correlation between datasets:\n"); print(cr[population == "all"])
