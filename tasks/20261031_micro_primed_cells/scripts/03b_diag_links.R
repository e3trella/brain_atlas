# 03b_diag_links.R: diagnose the near-empty LinkPeaks result; score distributions without cutoffs
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(GenomicRanges) })
source("tasks/micro_primed_cells/scripts/utils.R")
out_dir <- res_path("A_program", "diag"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- obj@meta.data
G <- fread(res_path("A_program", "G_genes.csv"))$gene
da <- fread(res_path("A_program", "DA_C2_vs_C1.csv"))

subsets <- list(all = rownames(md),
                multiome = rownames(md)[md$DATA_MODALITY == "snRNA_snATAC"],
                snRNA_only = rownames(md)[md$DATA_MODALITY == "snRNA"])
res <- rbindlist(lapply(names(subsets), function(s) {
  set.seed(20261102)
  sub <- subset(obj, cells = downsample_cells(md[subsets[[s]], ]))
  DefaultAssay(sub) <- "ATAC"
  sub <- LinkPeaks(sub, peak.assay = "ATAC", expression.assay = "RNA", genes.use = G,
                   score_cutoff = 0, pvalue_cutoff = 1, verbose = FALSE)
  l <- as.data.table(as.data.frame(Links(sub)))
  cat("\n==", s, "| cells:", ncol(sub), "| links tested:", nrow(l), "\n")
  print(quantile(l$score, c(0, 0.5, 0.9, 0.99, 1)))
  cat("score>0.05 & p<0.05:", l[score > 0.05 & pvalue < 0.05, .N], "| score>0 & p<0.05:", l[score > 0 & pvalue < 0.05, .N],
      "| score<0 & p<0.05:", l[score < 0 & pvalue < 0.05, .N], "\n")
  cat("of which DA-up (padj<0.05):", l[score > 0.05 & pvalue < 0.05 & peak %in% da[avg_log2FC > 0 & p_val_adj < 0.05, peak], .N], "\n")
  cbind(subset = s, l)
}))
fwrite(res, file.path(out_dir, "links_nocutoff.csv"))

# DA-up peaks near G genes (within 500 kb of the TSS)
tss <- GetTSSPositions(Annotation(obj[["ATAC"]]))
tss <- tss[tss$gene_name %in% G]
up <- da[avg_log2FC > 0 & p_val_adj < 0.05, peak]
near <- overlapsAny(StringToGRanges(up), resize(tss, 1e6, fix = "center"))
cat("\nDA-up peaks:", length(up), "| within 500 kb of a G gene TSS:", sum(near), "\n")
