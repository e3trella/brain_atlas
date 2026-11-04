# 03c_diag_pseudobulk_da.R: diagnostic paired pseudobulk DA (C2 vs C1 within sample), same samples as 3.1
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(edgeR); library(limma); library(data.table); library(GenomicRanges)
})
source("tasks/micro_primed_cells/scripts/utils.R")
out_dir <- res_path("A_program", "diag"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- obj@meta.data
n_state <- table(md$batch, md$mg_level3)
keep <- rownames(n_state)[n_state[, C2] >= 10 & n_state[, C1] >= 10]
cells <- rownames(md)[md$batch %in% keep & md$mg_level3 %in% c(C2, C1)]
cat("samples:", length(keep), "| cells:", length(cells), "\n")

counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")[, cells]
tss <- GetTSSPositions(Annotation(obj[["ATAC"]]))
rm(obj); invisible(gc())
grp <- paste(md[cells, "batch"], md[cells, "mg_level3"], sep = "|")
pb <- as.matrix(counts %*% Matrix::sparse.model.matrix(~ 0 + factor(grp)))
colnames(pb) <- sub("^factor\\(grp\\)", "", colnames(pb))
sample <- factor(sub("\\|.*", "", colnames(pb)))
state <- factor(ifelse(grepl(C2, colnames(pb)), "C2", "C1"), levels = c("C1", "C2"))

y <- DGEList(pb)
k <- filterByExpr(y, group = state)
y <- calcNormFactors(y[k, , keep.lib.sizes = FALSE], method = "TMM")
cat("peaks after filterByExpr:", nrow(y), "of", nrow(pb), "\n")
design <- model.matrix(~ sample + state)
fit <- eBayes(lmFit(voom(y, design), design))
tt <- as.data.table(topTable(fit, coef = "stateC2", number = Inf), keep.rownames = "peak")
fwrite(tt, file.path(out_dir, "pseudobulk_DA_C2_vs_C1.csv"))

# Overlaps with G neighbourhood, linked peaks and single-cell DA
G <- fread(res_path("A_program", "G_genes.csv"))$gene
tss_G <- tss[tss$gene_name %in% G]
gr <- StringToGRanges(tt$peak)
tt[, near_G_500kb := overlapsAny(gr, resize(tss_G, 1e6, fix = "center"))]
tt[, near_G_100kb := overlapsAny(gr, resize(tss_G, 2e5, fix = "center"))]
links <- fread(res_path("A_program", "diag", "links_nocutoff.csv"))[subset == "all"]
tt[, linked_p05 := peak %in% links[score > 0 & pvalue < 0.05, peak]]
tt[, linked_strict := peak %in% links[score > 0.05 & pvalue < 0.05, peak]]
sc <- fread(res_path("A_program", "DA_C2_vs_C1.csv"))
tt[, sc_DA_up := peak %in% sc[avg_log2FC > 0 & p_val_adj < 0.05, peak]]

summ <- rbindlist(lapply(c(0, 0.5, 1), function(lfc) rbindlist(lapply(c(0.05, 0.1), function(fdr) {
  u <- tt[logFC > lfc & adj.P.Val < fdr]
  data.table(logFC_gt = lfc, FDR_lt = fdr, n_up = nrow(u), n_down = tt[logFC < -lfc & adj.P.Val < fdr, .N],
             near_G_500kb = sum(u$near_G_500kb), near_G_100kb = sum(u$near_G_100kb),
             linked_score_gt0_p05 = sum(u$linked_p05), linked_strict = sum(u$linked_strict),
             also_sc_DA_up = sum(u$sc_DA_up))
}))))
print(summ)
fwrite(summ, file.path(out_dir, "pseudobulk_DA_summary.csv"))
