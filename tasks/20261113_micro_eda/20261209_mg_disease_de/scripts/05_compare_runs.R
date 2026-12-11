# 05_compare_runs.R: compares the Seurat-count run (results/) with the measured-RNA run (results/<measured_dir>/):
# per-sample and per-gene total counts, and per comparison the logFC correlation and the overlap of DE genes.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
r0 <- file.path(td, "results"); r1 <- file.path(r0, cfg$measured_dir)
fdr <- cfg$fdr; lfc <- cfg$logfc

# Total counts of the same microglia in both sources
p0 <- readRDS(file.path(r0, "pseudobulk.rds")); p1 <- readRDS(file.path(r1, "pseudobulk.rds"))
s <- intersect(colnames(p0$counts), colnames(p1$counts)); g <- intersect(rownames(p0$counts), rownames(p1$counts))
cat("samples:", ncol(p0$counts), "Seurat,", ncol(p1$counts), "measured,", length(s), "in both\n")
cat("genes:", nrow(p0$counts), "Seurat,", nrow(p1$counts), "measured,", length(g), "in both\n")
tot <- data.table(sample = s, seurat = colSums(p0$counts[, s]), measured = colSums(p1$counts[, s]))
cat("per-sample total counts, measured / Seurat: median", round(median(tot$measured / tot$seurat), 3),
    ", range", paste(round(range(tot$measured / tot$seurat), 3), collapse = "-"), "\n")
gt <- data.table(gene = g, seurat = rowSums(p0$counts[g, s]), measured = rowSums(p1$counts[g, s]))
gt[, log2_ratio := log2((measured + 1) / (seurat + 1))]
cat("per-gene totals: Spearman", round(cor(gt$seurat, gt$measured, method = "spearman"), 3),
    "; genes with 0 measured counts:", sum(gt$measured == 0), "\n")
setorder(gt, log2_ratio)
fwrite(gt, file.path(r1, "tables", "compare_gene_totals.csv"))

# DE results of both runs
de0 <- fread(file.path(r0, "tables", "de_all.csv.gz")); de1 <- fread(file.path(r1, "tables", "de_all.csv.gz"))
m <- merge(de0[, .(DATASET, disease, gene, logFC_seurat = logFC, FDR_seurat = FDR)],
           de1[, .(DATASET, disease, gene, logFC_measured = logFC, FDR_measured = FDR)],
           by = c("DATASET", "disease", "gene"), all = TRUE)
is_de <- function(f, l) !is.na(f) & f < fdr & abs(l) >= lfc
m[, de := fcase(is_de(FDR_seurat, logFC_seurat) & is_de(FDR_measured, logFC_measured), "both",
                is_de(FDR_seurat, logFC_seurat), "Seurat only",
                is_de(FDR_measured, logFC_measured), "measured only", default = "neither")]
cmp <- m[, .(genes_seurat = sum(!is.na(logFC_seurat)), genes_measured = sum(!is.na(logFC_measured)),
             genes_both = sum(!is.na(logFC_seurat) & !is.na(logFC_measured)),
             logFC_pearson = round(cor(logFC_seurat, logFC_measured, use = "complete.obs"), 3),
             de_seurat = sum(de %in% c("both", "Seurat only")), de_measured = sum(de %in% c("both", "measured only")),
             de_both = sum(de == "both"),
             de_both_same_sign = sum(de == "both" & sign(logFC_seurat) == sign(logFC_measured))),
         by = .(DATASET, disease)]
print(cmp)
fwrite(cmp, file.path(r1, "tables", "compare_with_seurat_counts.csv"))

pd <- m[!is.na(logFC_seurat) & !is.na(logFC_measured)]
pd[, de := factor(de, levels = c("neither", "Seurat only", "measured only", "both"))]
setorder(pd, de)
nc <- min(4, nrow(cmp)); nr <- ceiling(nrow(cmp) / nc)
p <- ggplot(pd, aes(logFC_seurat, logFC_measured, colour = de)) +
  geom_abline(linetype = 2, colour = "grey50") + geom_point(size = 0.4) +
  scale_colour_manual(values = c(neither = "grey75", `Seurat only` = "#e67e22", `measured only` = "#2471a3",
                                 both = "#c0392b")) +
  facet_wrap(~ paste(DATASET, disease, sep = "\n"), ncol = nc, scales = "free") +
  labs(x = "log2FC, Seurat counts", y = "log2FC, measured RNA",
       colour = sprintf("DE (FDR < %s,\n|log2FC| >= %s)", fdr, lfc)) +
  theme_bw(base_size = 9)
ggsave(file.path(r1, "plots", "06_logfc_seurat_vs_measured.png"), p, width = 3.6 * nc + 1.5, height = 3.3 * nr, dpi = 150)
