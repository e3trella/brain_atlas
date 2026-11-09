# 03e_pseudobulk_link_check.R: are G genes and nearby peaks correlated once cells are aggregated (sample x state)?
# Distinguishes sparse single-cell ATAC (correlation recovers after aggregation) from broken RNA-ATAC pairing (it does not).
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(GenomicRanges) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- obj@meta.data
G <- fread(res_path("A_program", "G_genes.csv"))$gene
genes <- Signac:::CollapseToLongestTranscript(Annotation(obj[["ATAC"]]))
genes <- genes[genes$gene_name %in% G]
pr <- granges(obj[["ATAC"]]); names(pr) <- rownames(obj[["ATAC"]])
ex_all <- GetAssayData(obj, assay = "RNA", layer = "data")[G[G %in% genes$gene_name], ]
ac_all <- GetAssayData(obj, assay = "ATAC", layer = "counts")

check <- function(cells, label) {
  grp <- paste(md[cells, "batch"], md[cells, "mg_level3"], sep = "|")
  keep_g <- names(which(table(grp) >= 20)); sel <- grp %in% keep_g
  cells <- cells[sel]; grp <- factor(grp[sel])
  M <- Matrix::sparse.model.matrix(~ 0 + grp); M <- M %*% Matrix::Diagonal(x = 1 / Matrix::colSums(M))
  ex <- as.matrix(ex_all[, cells] %*% M)                          # mean log-normalised expression per group
  ac <- ac_all[, cells] %*% M                                     # fraction of cells with the peak open per group
  depth <- Matrix::colSums(ac); ac <- ac %*% Matrix::Diagonal(x = mean(depth) / depth)  # depth-normalise groups
  is_c2 <- grepl(C2, levels(grp))
  cat(sprintf("\n[%s] cells %d | groups (>=20 cells) %d, of which C2 %d\n", label, length(cells), ncol(ex), sum(is_c2)))
  out <- rbindlist(lapply(rownames(ex), function(g) {
    gr <- genes[genes$gene_name == g]
    pk <- names(pr)[!is.na(distance(pr, gr)) & distance(pr, gr) <= 5e5]
    if (!length(pk)) return(NULL)
    pk <- pk[Matrix::rowSums(ac_all[pk, cells] > 0) >= 10]
    r_pb <- apply(as.matrix(ac[pk, , drop = FALSE]), 1, function(v) cor(v, ex[g, ]))
    r_sc <- vapply(pk, function(p) suppressWarnings(cor(as.numeric(ac_all[p, cells]), as.numeric(ex_all[g, cells]))), 1)
    data.table(gene = g, n_peaks = length(pk), pb_max = max(r_pb, na.rm = TRUE), pb_min = min(r_pb, na.rm = TRUE),
               pb_n_gt0.5 = sum(r_pb > 0.5, na.rm = TRUE), pb_n_lt_neg0.5 = sum(r_pb < -0.5, na.rm = TRUE),
               sc_max = max(r_sc, na.rm = TRUE), sc_min = min(r_sc, na.rm = TRUE))
  }))
  print(out[order(-pb_max)], digits = 2)
  # Null: shuffle group labels of expression (breaks pairing between modalities at the group level)
  set.seed(SEED); perm <- sample(ncol(ex))
  nullr <- unlist(lapply(rownames(ex), function(g) {
    gr <- genes[genes$gene_name == g]; pk <- names(pr)[!is.na(distance(pr, gr)) & distance(pr, gr) <= 5e5]
    apply(as.matrix(ac[pk, , drop = FALSE]), 1, function(v) cor(v, ex[g, perm]))
  }))
  cat("null (shuffled groups) pseudobulk r: 99th pct", round(quantile(nullr, .99, na.rm = TRUE), 2),
      "| max", round(max(nullr, na.rm = TRUE), 2), "\n")
}
check(colnames(obj)[md$DATA_MODALITY == "snRNA_snATAC"], "multiome")
check(colnames(obj), "all")
