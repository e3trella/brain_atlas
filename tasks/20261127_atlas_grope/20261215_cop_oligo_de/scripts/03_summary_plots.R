# 03_summary_plots.R: volcano plots, x_bc vs measured log2FC, peak-to-gene concordance, lineage marker genes, top tables.
# log2FC = Oligo vs COP (> 0: higher in Oligo).
source("src/io.R")
suppressPackageStartupMessages({ library(tidyverse); library(data.table); library(ggrepel) })
cfg <- read_config(); td <- task_dir()
tdir <- file.path(td, "results", "tables"); pdir <- file.path(td, "results", "plots")
dir.create(pdir, showWarnings = FALSE)
mods <- c("rna", "rna_measured", "atac", "atac_measured")
de <- map(set_names(mods), \(m) readRDS(file.path(tdir, sprintf("de_%s.rds", m))))
for (m in c("atac", "atac_measured")) de[[m]][, label := closest_gene]
for (m in c("rna", "rna_measured")) de[[m]][, label := feature]
cols <- c(COP = "#D55E00", Oligo = "#0072B2", ns = "grey75")

# 1. volcano plots
vd <- imap(de, \(x, m) x[, .(count_type = m, feature, label, logFC, PValue, FDR, direction)]) |> rbindlist()
vd[, count_type := factor(count_type, levels = mods)]
vd[, nlp := pmin(-log10(PValue), 300)]
lab <- vd[direction != "ns"][order(PValue)][, head(.SD, cfg$n_label), by = .(count_type, direction)]
p <- ggplot(vd, aes(logFC, nlp, colour = direction)) +
  geom_point(data = vd[direction == "ns"], size = 0.3) +
  geom_point(data = vd[direction != "ns"], size = 0.4) +
  geom_text_repel(data = lab, aes(label = label), size = 2.3, colour = "black", max.overlaps = Inf, min.segment.length = 0,
                  segment.size = 0.2) +
  geom_vline(xintercept = c(-1, 1) * cfg$lfc, linetype = 2, linewidth = 0.3) +
  scale_colour_manual(values = cols, name = "higher in") +
  facet_wrap(~count_type, scales = "free", nrow = 2) +
  labs(x = "log2FC (Oligo vs COP)", y = "-log10 p (capped at 300)") + theme_bw(base_size = 10)
ggsave(file.path(pdir, "01_volcano.png"), p, width = 12, height = 10, dpi = 150)

# 2. x_bc vs measured log2FC
cmp <- map(c("rna", "atac"), \(a) {
  merge(de[[a]][, .(feature, label, logFC, direction)], de[[paste0(a, "_measured")]][, .(feature, logFC, direction)],
        by = "feature", suffixes = c("_xbc", "_measured"))[, assay := a]
}) |> rbindlist()
cmp_stat <- cmp[, .(n = .N, r = cor(logFC_xbc, logFC_measured), sd_ratio = sd(logFC_xbc) / sd(logFC_measured),
                    sig_both = sum(direction_xbc != "ns" & direction_measured != "ns"),
                    sig_both_opposite = sum(direction_xbc != "ns" & direction_measured != "ns" & direction_xbc != direction_measured),
                    sig_xbc_only = sum(direction_xbc != "ns" & direction_measured == "ns"),
                    sig_measured_only = sum(direction_xbc == "ns" & direction_measured != "ns")), by = assay]
print(cmp_stat)
fwrite(cmp_stat, file.path(tdir, "compare_xbc_vs_measured.csv"))
p <- ggplot(cmp, aes(logFC_measured, logFC_xbc)) + geom_bin2d(bins = 120) + scale_fill_viridis_c(trans = "log10") +
  geom_abline(linetype = 2) + geom_hline(yintercept = 0, linewidth = 0.2) + geom_vline(xintercept = 0, linewidth = 0.2) +
  geom_text(data = cmp_stat, aes(x = -Inf, y = Inf, label = sprintf("r = %.2f, n = %d", r, n)), hjust = -0.1, vjust = 1.5,
            inherit.aes = FALSE) +
  facet_wrap(~assay, scales = "free") + labs(x = "log2FC, measured", y = "log2FC, x_bc") + theme_bw(base_size = 10)
ggsave(file.path(pdir, "02_lfc_xbc_vs_measured.png"), p, width = 10, height = 4.6, dpi = 150)

# 3. peaks linked to the closest gene (<= max_distance): peak log2FC vs gene log2FC, measured counts
link <- map(c("", "_measured"), \(s) {
  pk <- de[[paste0("atac", s)]][abs(distance) <= cfg$max_distance]
  merge(pk[, .(peak = feature, gene = closest_gene, distance, logFC_peak = logFC, dir_peak = direction)],
        de[[paste0("rna", s)]][, .(gene = feature, logFC_gene = logFC, dir_gene = direction)], by = "gene")[
    , counts := if (s == "") "x_bc" else "measured"]
}) |> rbindlist()
link_stat <- link[, .(n_pairs = .N, r_all = cor(logFC_peak, logFC_gene),
                      n_da_peak = sum(dir_peak != "ns"), r_da_peak = cor(logFC_peak[dir_peak != "ns"], logFC_gene[dir_peak != "ns"]),
                      da_peak_same_sign_gene = mean(sign(logFC_peak[dir_peak != "ns"]) == sign(logFC_gene[dir_peak != "ns"])),
                      both_sig = sum(dir_peak != "ns" & dir_gene != "ns"),
                      both_sig_same_dir = sum(dir_peak != "ns" & dir_gene != "ns" & dir_peak == dir_gene)), by = counts]
print(link_stat)
fwrite(link_stat, file.path(tdir, "peak_gene_link_summary.csv"))
# per DE gene: number of linked DA peaks in each direction
gl <- link[dir_gene != "ns", .(n_peaks = .N, da_same = sum(dir_peak == dir_gene), da_opposite = sum(dir_peak != "ns" & dir_peak != dir_gene),
                               max_abs_lfc_peak = max(abs(logFC_peak))), by = .(counts, gene, dir_gene, logFC_gene)]
fwrite(gl[order(counts, dir_gene, -da_same)], file.path(tdir, "de_genes_with_linked_peaks.csv"))
cat("\nDE genes with >= 1 linked DA peak in the same direction:\n")
print(gl[, .(n_de_genes = .N, with_linked_peak = sum(n_peaks > 0), with_same_dir_da_peak = sum(da_same > 0)), by = .(counts, dir_gene)])
p <- ggplot(link, aes(logFC_gene, logFC_peak)) + geom_bin2d(bins = 100) + scale_fill_viridis_c(trans = "log10") +
  geom_hline(yintercept = 0, linewidth = 0.2) + geom_vline(xintercept = 0, linewidth = 0.2) +
  geom_text(data = link_stat, aes(x = -Inf, y = Inf, label = sprintf("r = %.2f, %d pairs", r_all, n_pairs)),
            hjust = -0.1, vjust = 1.5, inherit.aes = FALSE) +
  facet_wrap(~counts, scales = "free") +
  labs(x = "gene log2FC (Oligo vs COP)", y = "peak log2FC", title = sprintf("Peaks linked to closest gene within %d kb", cfg$max_distance / 1000)) +
  theme_bw(base_size = 10)
ggsave(file.path(pdir, "03_peak_vs_gene_lfc.png"), p, width = 10, height = 4.6, dpi = 150)

# 4. known lineage markers (COP / newly formed OL vs myelinating OL)
mk <- c("PDGFRA", "CSPG4", "GPR17", "BCAS1", "ENPP6", "TNS3", "SOX6", "FYN", "ITPR2", "BMP4", "TCF7L2", "NKX2-2", "SOX4", "MYRF",
        "PLP1", "MBP", "MOG", "MAG", "MOBP", "OPALIN", "S1PR5", "KLK6", "CNP", "ST18", "PLLP", "APOD", "SLC5A11")
mt <- rbindlist(map(c("rna", "rna_measured"), \(m) de[[m]][feature %in% mk, .(count_type = m, gene = feature, logFC, FDR, direction)]))
cat("\nmarkers not tested:", setdiff(mk, mt$gene), "\n")
mt[, gene := factor(gene, levels = rev(mk))]
p <- ggplot(mt, aes(logFC, gene, fill = direction)) + geom_col() + geom_vline(xintercept = c(-1, 1) * cfg$lfc, linetype = 2, linewidth = 0.3) +
  scale_fill_manual(values = cols, name = "higher in") + facet_wrap(~count_type) +
  labs(x = "log2FC (Oligo vs COP)", y = NULL) + theme_bw(base_size = 10)
ggsave(file.path(pdir, "04_lineage_markers.png"), p, width = 8, height = 6, dpi = 150)
print(dcast(mt, gene ~ count_type, value.var = "logFC")[order(-rna_measured)], digits = 2)

# 5. top tables: genes DE in the same direction with both count types; peaks from measured ATAC
top_g <- merge(de$rna[, .(gene = feature, logFC_xbc = logFC, FDR_xbc = FDR, dir_xbc = direction)],
               de$rna_measured[, .(gene = feature, logFC_measured = logFC, FDR_measured = FDR, dir_measured = direction)], by = "gene")
top_g <- top_g[dir_xbc != "ns" & dir_xbc == dir_measured][order(-abs(logFC_measured))]
fwrite(top_g, file.path(tdir, "de_genes_both_count_types.csv"))
cat("\ngenes DE in the same direction with x_bc and measured:", nrow(top_g), "\n")
for (d in c("Oligo", "COP")) { cat("\ntop 40 higher in", d, "(by |log2FC| measured):\n"); print(head(top_g[dir_xbc == d], 40), digits = 3) }
for (d in c("Oligo", "COP")) {
  cat("\ntop 30 peaks higher in", d, "(atac_measured, by p):\n")
  print(head(de$atac_measured[direction == d, .(feature, closest_gene, distance, logFC, logCPM, FDR)], 30), digits = 3)
}
