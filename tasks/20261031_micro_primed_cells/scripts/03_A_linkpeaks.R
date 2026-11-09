# 03_A_linkpeaks.R: plan section 3.2 step 1, LinkPeaks for G on all cells; positive and negative links are kept.
# Also runs the same call on true multiome cells (DATA_MODALITY == "snRNA_snATAC") as a diagnostic comparison.
# Usage: Rscript 03_A_linkpeaks.R [spearman|pearson]; default spearman (researcher decision: ATAC is binary).
# Signac's spearman ranks both matrices and computes Pearson on the ranks; for binary peaks this changes only
# the expression side (rank-transformed).
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(GenomicRanges) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
options(future.globals.maxSize = Inf)
future::plan("multicore", workers = 16)
out_dir <- res_path("A_program")
method <- if (is.na(commandArgs(TRUE)[1])) "spearman" else commandArgs(TRUE)[1]
set.seed(SEED); cat("seed:", SEED, "| method:", method, "\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
G <- fread(file.path(out_dir, "G_genes.csv"))$gene
annot <- Annotation(obj[["ATAC"]])
cat("G:", length(G), "genes | missing from ATAC annotation:", paste(setdiff(G, annot$gene_name), collapse = ", "), "\n")

# TSS of every transcript, for the promoter (within 2 kb of nearest TSS) vs distal split
tx <- split(annot, annot$tx_id)
tss <- unlist(range(tx)); tss <- resize(tss, width = 1, fix = "start")

run_links <- function(o, label) {
  t0 <- Sys.time()
  o <- LinkPeaks(o, peak.assay = "ATAC", expression.assay = "RNA", genes.use = G, method = method, verbose = FALSE)
  lk <- Links(o[["ATAC"]])
  cat(sprintf("\n[%s] cells: %d | links: %d | %.1f min\n", label, ncol(o), length(lk),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (!length(lk)) return(NULL)
  pk <- StringToGRanges(lk$peak)
  d <- mcols(distanceToNearest(pk, tss, ignore.strand = TRUE))$distance
  dt <- data.table(peak = lk$peak, gene = lk$gene, score = lk$score, zscore = lk$zscore, pvalue = lk$pvalue,
                   sign = ifelse(lk$score > 0, "pos", "neg"), dist_tss = d,
                   type = ifelse(d <= 2000, "promoter", "distal"))
  fwrite(dt[order(gene, -score)], file.path(out_dir, sprintf("links_G_%s_%s.csv", method, label)))
  cat("links by sign x type:\n"); print(dcast(dt[, .N, by = .(sign, type)], sign ~ type, value.var = "N", fill = 0))
  cat("unique peaks:", uniqueN(dt$peak), "| positive:", uniqueN(dt[sign == "pos"]$peak),
      "| negative:", uniqueN(dt[sign == "neg"]$peak), "\n")
  cat("score quantiles (pos):", round(quantile(dt[sign == "pos"]$score, c(0, .25, .5, .75, 1)), 3), "\n")
  cat("score quantiles (neg):", round(quantile(dt[sign == "neg"]$score, c(0, .25, .5, .75, 1)), 3), "\n")
  cat("links per gene:\n")
  per <- dcast(dt[, .N, by = .(gene, sign)], gene ~ sign, value.var = "N", fill = 0)
  per <- merge(data.table(gene = G), per, all.x = TRUE); per[is.na(per)] <- 0
  print(per[order(-pos)], nrow = 200)
  dt
}

all_lk <- run_links(obj, "all")
mo <- subset(obj, cells = colnames(obj)[obj$DATA_MODALITY == "snRNA_snATAC"])
mo_lk <- run_links(mo, "multiome")

if (!is.null(all_lk) && !is.null(mo_lk)) {
  k_all <- paste(all_lk$gene, all_lk$peak, all_lk$sign); k_mo <- paste(mo_lk$gene, mo_lk$peak, mo_lk$sign)
  cat("\noverlap (same gene, peak, sign): all", length(k_all), "| multiome", length(k_mo),
      "| shared", length(intersect(k_all, k_mo)), "\n")
  m <- merge(all_lk[, .(gene, peak, score_all = score)], mo_lk[, .(gene, peak, score_mo = score)], by = c("gene", "peak"))
  cat("shared gene-peak pairs:", nrow(m), "| score correlation:", round(cor(m$score_all, m$score_mo), 3), "\n")
}
