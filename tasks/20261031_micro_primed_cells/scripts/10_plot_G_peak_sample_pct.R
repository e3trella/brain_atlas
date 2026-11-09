# 10_plot_G_peak_sample_pct.R: boxplots of the sample-level open fraction of the 48 G TSS +/- 2 kb peaks,
# disease vs paired Healthy, per state. Same samples as 09_sample_pct_disease.R (sample x state units with >= 10 cells;
# Healthy from the datasets of that disease; >= 3 samples per group). P values from the model without depth
# (results/A_program/sample_pct_disease_nodepth/G_peaks_all_tests.csv; "n.t." = peak not tested, mean pct < 0.01).
# One PDF per version x disease, one page per state, one panel per peak; points coloured by dataset.
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(ggplot2) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
out_dir <- res_path("A_program", "sample_pct_disease_nodepth", "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
gwin <- fread(res_path("A_program", "state_disease_DA", "G_tss2kb_peaks.csv"))
gwin <- gwin[order(gene, peak)]
gwin[, label := paste0(gene, "\n", peak)]
cnt <- GetAssayData(obj, assay = "ATAC", layer = "counts")[gwin$peak, ]
tests <- fread(res_path("A_program", "sample_pct_disease_nodepth", "G_peaks_all_tests.csv"))
diseases <- c("AD", "PD", "FTLD", "Huntington")

md[, unit := paste(batch, mg_level3, sep = "|")]
units <- md[, .(n_cells = .N, DATASET = DATASET[1], DISEASE = DISEASE[1], modality = DATA_MODALITY[1],
                state = mg_level3[1], sample = batch[1]), by = unit][n_cells >= 10]
cells <- md[unit %in% units$unit]
M <- Matrix::sparse.model.matrix(~ 0 + factor(unit, levels = units$unit), data = cells)
P <- as.matrix(cnt[, cells$cell] %*% M) %*% diag(1 / units$n_cells)
colnames(P) <- units$unit
long <- melt(as.data.table(P, keep.rownames = "peak"), id.vars = "peak", variable.name = "unit", value.name = "pct")
long <- merge(long, units, by = "unit")
long <- merge(long, gwin[, .(peak, label)], by = "peak")

all_pts <- list()
for (ver in c("all", "multiome")) for (dz in diseases) {
  pdf_file <- file.path(out_dir, sprintf("G_peak_pct_%s_%s.pdf", ver, dz)); pages <- 0
  pdf(pdf_file, width = 22, height = 17)
  for (s in sort(unique(units$state))) {
    u <- units[state == s]
    if (ver == "multiome") u <- u[modality == "snRNA_snATAC"]
    ds <- unique(u[DISEASE == dz]$DATASET)
    u <- u[DATASET %in% ds & DISEASE %in% c(dz, "Healthy")]
    nd <- sum(u$DISEASE == dz); nh <- sum(u$DISEASE == "Healthy")
    if (nd < 3 || nh < 3) next
    d <- long[unit %in% u$unit]
    d[, group := factor(ifelse(DISEASE == "Healthy", "Healthy", dz), levels = c("Healthy", dz))]
    d[, label := factor(label, levels = gwin$label)]
    tt <- tests[version == ver & state == s & disease == dz, .(peak, p, fdr_G)]
    lab <- merge(gwin[, .(peak, label)], tt, by = "peak", all.x = TRUE)
    lab[, txt := fifelse(is.na(p), "n.t.", sprintf("P = %.2g\nFDR = %.2g", p, fdr_G))]
    lab[, label := factor(label, levels = gwin$label)]
    ymax <- d[, .(y = max(pct)), by = label]; lab <- merge(lab, ymax, by = "label")
    g <- ggplot(d, aes(group, pct)) +
      geom_boxplot(aes(fill = group), outlier.shape = NA, width = 0.6, alpha = 0.5) +
      geom_jitter(aes(colour = DATASET), width = 0.15, height = 0, size = 1.2) +
      geom_text(data = lab, aes(x = 1.5, y = y * 1.18 + 1e-3, label = txt), size = 2.6, vjust = 1, lineheight = 0.9) +
      facet_wrap(~ label, ncol = 8, scales = "free_y") +
      scale_fill_manual(values = setNames(c("grey70", "#D55E00"), c("Healthy", dz)), guide = "none") +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.2))) +
      labs(x = NULL, y = "fraction of cells with peak open (per sample)", colour = "dataset",
           title = sprintf("%s | %s vs paired Healthy | %s: %d %s vs %d Healthy samples (>= 10 cells each)",
                           s, dz, ver, nd, dz, nh),
           subtitle = "G TSS +/- 2 kb peaks; P from pct ~ group + DATASET (no depth term); FDR within the 48 G peaks; n.t. = not tested") +
      theme_bw(base_size = 9) + theme(strip.text = element_text(size = 7), legend.position = "bottom")
    print(g); pages <- pages + 1
    all_pts[[length(all_pts) + 1]] <- d[, .(version = ver, disease = dz, state = s, sample, DATASET, group, peak,
                                            label = sub("\n", " ", label), n_cells, pct)]
  }
  dev.off()
  cat(sprintf("%s | %s: %d pages -> %s\n", ver, dz, pages, pdf_file))
  if (pages == 0) file.remove(pdf_file)
}
fwrite(rbindlist(all_pts), file.path(out_dir, "G_peak_sample_pct.csv"))
