# 02_A_define_G.R: plan section 3.1, C2 gene set G from paired pseudobulk (C2 vs C1 within sample)
# Usage: Rscript 02_A_define_G.R [healthy_only]   (healthy_only is used by sensitivity analysis 7.2)
suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(limma); library(data.table) })
task_dir <- "tasks/micro_primed_cells"
healthy_only <- identical(commandArgs(TRUE)[1], "healthy_only")
out_dir <- file.path(task_dir, "results", if (healthy_only) "sensitivity/healthy_program" else "A_program")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261102); cat("seed: 20261102 | healthy_only:", healthy_only, "\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- obj@meta.data
if (healthy_only) md <- md[md$DISEASE == "Healthy", ]

# Samples with at least 10 C2 cells; a paired pseudobulk also needs C1 cells, required at the same minimum
n_state <- table(md$batch, md$mg_level3)
keep <- rownames(n_state)[n_state[, "C2_Lipid_GPNMB"] >= 10 & n_state[, "C1_Homeo_CX3CR1"] >= 10]
cat("samples with >=10 C2:", sum(n_state[, "C2_Lipid_GPNMB"] >= 10),
    "| of these with <10 C1:", sum(n_state[, "C2_Lipid_GPNMB"] >= 10 & n_state[, "C1_Homeo_CX3CR1"] < 10),
    "| used:", length(keep), "\n")
if (healthy_only && sum(n_state[, "C2_Lipid_GPNMB"] >= 10) < 8) {
  writeLines(sprintf("fewer than 8 Healthy samples with >= 10 C2 cells (%d)", sum(n_state[, "C2_Lipid_GPNMB"] >= 10)),
             file.path(out_dir, "SKIPPED.txt"))
  cat("SKIP: sensitivity 7.2\n"); quit(status = 0)
}

cells <- rownames(md)[md$batch %in% keep & md$mg_level3 %in% c("C2_Lipid_GPNMB", "C1_Homeo_CX3CR1")]
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")[, cells]
grp <- paste(md[cells, "batch"], md[cells, "mg_level3"], sep = "|")
pb <- counts %*% Matrix::sparse.model.matrix(~ 0 + factor(grp))
colnames(pb) <- sub("^factor\\(grp\\)", "", colnames(pb))
pb <- as.matrix(pb)
sample <- factor(sub("\\|.*", "", colnames(pb)))
state <- factor(ifelse(grepl("C2_Lipid_GPNMB", colnames(pb)), "C2", "C1"), levels = c("C1", "C2"))
cat("pseudobulk:", ncol(pb), "columns over", nlevels(sample), "samples\n")

y <- DGEList(pb)
k <- filterByExpr(y, group = state)
y <- calcNormFactors(y[k, , keep.lib.sizes = FALSE], method = "TMM")
cat("genes after filterByExpr:", nrow(y), "\n")
design <- model.matrix(~ sample + state)
fit <- eBayes(lmFit(voom(y, design), design))
tt <- topTable(fit, coef = "stateC2", number = Inf, sort.by = "none")

# Detection proportions over all C2 / C1 cells of the samples used
is_c2 <- md[cells, "mg_level3"] == "C2_Lipid_GPNMB"
nz <- counts[rownames(tt), ] > 0
res <- data.table(gene = rownames(tt), logFC = tt$logFC, FDR = tt$adj.P.Val,
                  pct_C2 = Matrix::rowMeans(nz[, is_c2]), pct_C1 = Matrix::rowMeans(nz[, !is_c2]))
# Researcher decision: exclude mitochondrial (MT-) and ribosomal protein (RPL/RPS) genes, logFC threshold 0.8
pass <- res[logFC > 0.8 & FDR < 0.05 & pct_C2 >= 0.10 & !grepl("^MT-|^RP[LS]", gene)][order(-logFC)]
cat("genes passing logFC>0.8, FDR<0.05, pct_C2>=0.1, no MT-/RPL/RPS:", nrow(pass), "\n")
G <- head(pass, 100)
cat("G logFC range:", range(G$logFC), "\n")
fwrite(G, file.path(out_dir, "G_genes.csv"))
fwrite(res[order(-logFC)], file.path(out_dir, "G_all_genes_limma.csv"))
cat("G size:", nrow(G), "\nTop genes:", head(G$gene, 30), "\n")
if (nrow(G) < 50) cat("STOP: G has fewer than 50 genes\n")
