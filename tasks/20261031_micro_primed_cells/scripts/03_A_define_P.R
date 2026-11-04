# 03_A_define_P.R: plan section 3.2, C2 regulatory peak set P = linked peaks of G ∩ C2-vs-C1 DA peaks
# Usage: Rscript 03_A_define_P.R [full|test|healthy_only]
#   test: one dataset only, to check the pipeline; healthy_only: sensitivity analysis 7.2
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(data.table); library(GenomicRanges); library(future)
})
source("tasks/micro_primed_cells/scripts/utils.R")
mode <- commandArgs(TRUE)[1]; if (is.na(mode)) mode <- "full"
out_dir <- switch(mode, full = res_path("A_program"), test = res_path("A_program", "test"),
                  healthy_only = res_path("sensitivity", "healthy_program"))
g_dir <- if (mode == "healthy_only") out_dir else res_path("A_program")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cat("mode:", mode, "| seed: 20261102\n")
options(future.globals.maxSize = 50 * 1024^3)

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- obj@meta.data
if (mode == "healthy_only") md <- md[md$DISEASE == "Healthy", ]
if (mode == "test") md <- md[md$DATASET == "AD_Multi_SA", ]
cells <- downsample_cells(md)
sub <- subset(obj, cells = cells)
rm(obj); invisible(gc())
cat("downsampled cells:", ncol(sub), "\n"); print(table(sub$mg_level3))
fwrite(as.data.table(table(sub$mg_level3)), file.path(out_dir, "downsample_counts.csv"))

G <- fread(file.path(g_dir, "G_genes.csv"))$gene
cat("G genes:", length(G), "\n")

# 1. Peak-gene links (defaults: 500 kb, score 0.05, P 0.05); keep positive links
#    Run sequentially: LinkPeaks draws background peaks at random inside future_lapply without a parallel seed
plan(sequential); set.seed(20261102)
DefaultAssay(sub) <- "ATAC"
sub <- LinkPeaks(sub, peak.assay = "ATAC", expression.assay = "RNA", genes.use = G)
links <- as.data.table(as.data.frame(Links(sub)))
links <- links[score > 0]
cat("positive links:", nrow(links), "| peaks:", uniqueN(links$peak), "| genes:", uniqueN(links$gene), "\n")
fwrite(links, file.path(out_dir, "links_G.csv"))

# 2. Differential accessibility C2 vs C1 (LR, nCount_ATAC as latent variable)
plan(multicore, workers = 16)
Idents(sub) <- "mg_level3"
da <- FindMarkers(sub, assay = "ATAC", ident.1 = C2, ident.2 = C1, test.use = "LR",
                  latent.vars = "nCount_ATAC", min.pct = 0.02, logfc.threshold = 0)
da <- data.table(peak = rownames(da), da)
cat("DA peaks tested:", nrow(da), "| up in C2 padj<0.05:", da[avg_log2FC > 0 & p_val_adj < 0.05, .N],
    "| padj<0.1:", da[avg_log2FC > 0 & p_val_adj < 0.1, .N], "\n")
fwrite(da, file.path(out_dir, "DA_C2_vs_C1.csv"))

# 3. P = intersection; relax DA to padj < 0.1 if fewer than 50 peaks
make_P <- function(padj_cut) {
  up <- da[avg_log2FC > 0 & p_val_adj < padj_cut]
  lk <- links[peak %in% up$peak, .(linked_gene = paste(gene, collapse = ";"), link_score = max(score)), by = peak]
  merge(lk, up[, .(peak, DA_log2FC = avg_log2FC, DA_padj = p_val_adj)], by = "peak")
}
P <- make_P(0.05); padj_used <- 0.05
cat("P at padj<0.05:", nrow(P), "\n")
if (nrow(P) < 50) { P <- make_P(0.1); padj_used <- 0.1; cat("P at padj<0.1:", nrow(P), "\n") }

# 4. Promoter (nearest TSS within 2 kb) vs distal
tss <- GetTSSPositions(Annotation(sub[["ATAC"]]))
gr <- StringToGRanges(P$peak)
P[, dist_TSS := mcols(distanceToNearest(gr, tss, ignore.strand = TRUE))$distance]
P[, class := ifelse(dist_TSS <= 2000, "promoter", "distal")]
P[, DA_padj_cut := padj_used]
fwrite(P, file.path(out_dir, "P_peaks.csv"))
cat("P size:", nrow(P), "| promoter:", sum(P$class == "promoter"), "| distal:", sum(P$class == "distal"), "\n")
if (nrow(P) < 50) cat("STOP: P has fewer than 50 peaks after relaxing the DA threshold\n")
