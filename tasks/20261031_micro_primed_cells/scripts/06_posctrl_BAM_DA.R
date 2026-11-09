# 06_posctrl_BAM_DA.R: positive control for the ATAC data. Can it detect differential accessibility between
# C8_BAM_LYVE1 (a different cell type) and homeostatic microglia (C0 + C1)? Same pipeline run for C2 vs homeostatic
# for a like-for-like comparison. ATAC is binary (1 = open).
# For each contrast: (1) genome-wide DA peaks (LR, latent log depth); (2) RNA markers of the same contrast
# (wilcox, same thresholds as G); (3) concordance: do RNA-up / RNA-down genes have DA-up / DA-down promoter peaks
# (peak overlaps TSS -1000/+100 of any transcript) more often than non-marker genes?
# Cell sets: all cells, and true multiome cells (snRNA_snATAC).
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(GenomicRanges) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
options(future.globals.maxSize = Inf)
future::plan("multicore", workers = 16)
out_dir <- res_path("A_program", "posctrl")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED); cat("seed:", SEED, "\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
obj$log_depth <- log(obj$nCount_ATAC)
md <- obj@meta.data
cnt <- GetAssayData(obj, assay = "ATAC", layer = "counts")
pr <- granges(obj[["ATAC"]]); names(pr) <- rownames(obj[["ATAC"]])
annot <- Annotation(obj[["ATAC"]])
tx <- unlist(range(split(annot, annot$tx_id)))
tx$gene_name <- annot$gene_name[match(names(tx), annot$tx_id)]
prom <- promoters(resize(tx, width = 1, fix = "start"), upstream = 1000, downstream = 101)
h <- findOverlaps(pr, prom, ignore.strand = TRUE)
peak2gene <- unique(data.table(peak = names(pr)[queryHits(h)], gene = prom$gene_name[subjectHits(h)]))

contrast <- function(cells1, cells2, label) {
  d <- md[c(cells1, cells2), "nCount_ATAC"]; is1 <- c(cells1, cells2) %in% cells1
  depth_ratio <- mean(d[is1]) / mean(d[!is1])
  cat(sprintf("\n==== [%s] group1 %d | group2 %d | median open peaks %.0f vs %.0f | mean depth ratio %.3f\n", label,
              length(cells1), length(cells2), median(d[is1]), median(d[!is1]), depth_ratio))
  # (1) DA
  DefaultAssay(obj) <- "ATAC"
  fm <- FindMarkers(obj, ident.1 = cells1, ident.2 = cells2, assay = "ATAC", slot = "counts", test.use = "LR",
                    latent.vars = "log_depth", min.pct = 0.02, logfc.threshold = 0)
  da <- data.table(peak = rownames(fm), p_val_adj = fm$p_val_adj)
  da[, `:=`(pct1 = Matrix::rowMeans(cnt[peak, cells1]), pct2 = Matrix::rowMeans(cnt[peak, cells2]))]
  da[, log2FC_adj := log2((pct1 + 1e-4) / (pct2 + 1e-4)) - log2(depth_ratio)]
  da[, direction := fifelse(p_val_adj < 0.05, fifelse(log2FC_adj > 0, "up", "down"), "ns")]
  fwrite(da[order(p_val_adj)], file.path(out_dir, sprintf("DA_%s.csv", label)))
  cat(sprintf("DA peaks: tested %d | up %d (|log2FC_adj|>0.5: %d, >1: %d) | down %d (<-0.5: %d, <-1: %d)\n", nrow(da),
              sum(da$direction == "up"), sum(da$direction == "up" & da$log2FC_adj > 0.5), sum(da$direction == "up" & da$log2FC_adj > 1),
              sum(da$direction == "down"), sum(da$direction == "down" & da$log2FC_adj < -0.5), sum(da$direction == "down" & da$log2FC_adj < -1)))
  # (2) RNA markers
  DefaultAssay(obj) <- "RNA"
  rm <- FindMarkers(obj, ident.1 = cells1, ident.2 = cells2, assay = "RNA", slot = "data", test.use = "wilcox")
  rm <- data.table(gene = rownames(rm), rm)
  ok <- rm$p_val_adj < 0.05 & !grepl("^MT-|^RP[LS]", rm$gene)
  up <- rm[ok & avg_log2FC > 1 & pct.1 >= 0.25 & pct.1 - pct.2 >= 0.1]$gene
  dn <- rm[ok & avg_log2FC < -1 & pct.2 >= 0.25 & pct.2 - pct.1 >= 0.1]$gene
  cat("RNA markers: up", length(up), "| down", length(dn), "\n  top up:", head(rm[gene %in% up][order(-avg_log2FC)]$gene, 15),
      "\n  top down:", head(rm[gene %in% dn][order(avg_log2FC)]$gene, 15), "\n")
  fwrite(rm[order(-avg_log2FC)], file.path(out_dir, sprintf("RNA_markers_%s.csv", label)))
  # (3) Concordance at promoters: per gene, any DA-up / DA-down promoter peak among tested promoter peaks
  pg <- merge(peak2gene, da, by = "peak")
  pg[, class := fifelse(gene %in% up, "RNA_up", fifelse(gene %in% dn, "RNA_down", "other"))]
  per_gene <- pg[, .(any_up = any(direction == "up"), any_down = any(direction == "down"),
                     max_lfc = max(log2FC_adj), min_lfc = min(log2FC_adj)), by = .(gene, class)]
  cat("genes with a tested promoter peak, fraction with DA-up / DA-down promoter peak:\n")
  print(per_gene[, .(n_genes = .N, frac_DA_up = round(mean(any_up), 3), frac_DA_down = round(mean(any_down), 3),
                     median_best_lfc = round(median(if (.BY$class == "RNA_down") min_lfc else max_lfc), 2)), by = class])
  for (cl in c("RNA_up", "RNA_down")) {
    col <- if (cl == "RNA_up") "any_up" else "any_down"
    x <- per_gene[class %in% c(cl, "other")]
    if (!any(x$class == cl)) { cat("  ", cl, ": no genes\n"); next }
    ft <- fisher.test(table(x$class == cl, x[[col]]))
    cat(sprintf("  %s vs other genes: OR %.2f, P %.2g\n", cl, ft$estimate, ft$p.value))
  }
  fwrite(per_gene, file.path(out_dir, sprintf("promoter_concordance_%s.csv", label)))
  # Example marker promoters
  ex <- c("LYVE1", "MRC1", "CD163", "F13A1", "SIGLEC1", "P2RY12", "TMEM119", "CX3CR1", "SALL1", "GPNMB", "MAFB", "MITF")
  cat("example promoter peaks:\n")
  print(pg[gene %in% ex][order(gene, -abs(log2FC_adj))][, .SD[1], by = gene][,
        .(gene, class, peak, pct1 = round(pct1, 3), pct2 = round(pct2, 3), log2FC_adj = round(log2FC_adj, 2),
          p_val_adj = signif(p_val_adj, 2))])
}

homeo <- rownames(md)[md$mg_level3 %in% HOMEO]
bam <- rownames(md)[md$mg_level3 == "C8_BAM_LYVE1"]
c2 <- rownames(md)[md$mg_level3 == C2]
mo <- rownames(md)[md$DATA_MODALITY == "snRNA_snATAC"]
contrast(bam, homeo, "BAM_vs_homeo_all")
contrast(intersect(bam, mo), intersect(homeo, mo), "BAM_vs_homeo_multiome")
contrast(c2, homeo, "C2_vs_homeo_all")
contrast(intersect(c2, mo), intersect(homeo, mo), "C2_vs_homeo_multiome")
