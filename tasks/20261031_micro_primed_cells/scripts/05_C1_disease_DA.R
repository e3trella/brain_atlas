# 05_C1_disease_DA.R: within C1_Homeo_CX3CR1, differential accessibility disease vs Healthy (ATAC is binary: 1 = open),
# then check which DA peaks overlap the promoter of the 20 G genes (all annotated transcript TSSs).
# Promoter windows (peak overlaps the window):
#   core      TSS -50/+50      core promoter (~80-100 bp around the TSS; in practice: the peak covers the TSS)
#   prom1kb   TSS -1000/+100   Cell Ranger ARC promoter-peak definition
#   prom2kb   TSS -2000/+100   ArchR default promoterRegion
# Models (Seurat LR test, logistic model of group membership):
#   depth     latent = log open peaks per cell
#   dataset   latent = log depth + DATASET, restricted to datasets with both Healthy and disease C1 cells (main)
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(GenomicRanges) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
options(future.globals.maxSize = Inf)
future::plan("multicore", workers = 16)
out_dir <- res_path("A_program", "C1_disease_DA")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED); cat("seed:", SEED, "\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
DefaultAssay(obj) <- "ATAC"
obj$log_depth <- log(obj$nCount_ATAC)
md <- obj@meta.data
C1 <- "C1_Homeo_CX3CR1"
G <- fread(res_path("A_program", "G_genes.csv"))$gene

# Promoter windows from all transcript TSSs of G genes
annot <- Annotation(obj[["ATAC"]])
tx <- unlist(range(split(annot, annot$tx_id)))
tx$gene_name <- annot$gene_name[match(names(tx), annot$tx_id)]
tss <- resize(tx[tx$gene_name %in% G], width = 1, fix = "start")
cat("G genes with TSS:", length(unique(tss$gene_name)), "/", length(G), "| TSSs:", length(tss), "\n")
win <- list(core = promoters(tss, upstream = 50, downstream = 51),
            prom1kb = promoters(tss, upstream = 1000, downstream = 101),
            prom2kb = promoters(tss, upstream = 2000, downstream = 101))
# Genome-wide promoter peaks (any gene, -1000/+100) as the background for enrichment
all_tss <- resize(tx, width = 1, fix = "start")
pr <- granges(obj[["ATAC"]]); names(pr) <- rownames(obj[["ATAC"]])
is_prom_all <- overlapsAny(pr, promoters(all_tss, upstream = 1000, downstream = 101), ignore.strand = TRUE)
names(is_prom_all) <- names(pr)
cnt <- GetAssayData(obj, assay = "ATAC", layer = "counts")

# C1 cells and groups. Optional argument: comma-separated diseases (e.g. AD,PD,FTLD); then only those disease cells
# and Healthy cells from the same datasets (paired Healthy) are used, and output names get that prefix.
c1 <- md[md$mg_level3 == C1, ]
dis_arg <- commandArgs(TRUE)[1]
tag <- ""
if (!is.na(dis_arg)) {
  dis_set <- strsplit(dis_arg, ",")[[1]]
  ds <- unique(c1$DATASET[c1$DISEASE %in% dis_set])
  c1 <- c1[c1$DISEASE %in% dis_set | (c1$DISEASE == "Healthy" & c1$DATASET %in% ds), ]
  tag <- paste0(gsub(",", "_", dis_arg), "_")
  cat("disease set:", dis_set, "| datasets with these diseases:", sort(ds), "\n")
}
c1$grp <- ifelse(c1$DISEASE == "Healthy", "Healthy", "Disease")
cat("\nC1 cells:", nrow(c1), "\nDISEASE in C1:\n"); print(sort(table(c1$DISEASE), decreasing = TRUE))
tab <- table(c1$DATASET, c1$grp); print(tab)
both <- rownames(tab)[tab[, "Healthy"] >= 20 & tab[, "Disease"] >= 20]
cat("datasets with >= 20 Healthy and >= 20 disease C1 cells:", length(both), "\n")

run <- function(cells, latent, label) {
  dis <- cells[c1[cells, "grp"] == "Disease"]; hea <- cells[c1[cells, "grp"] == "Healthy"]
  d <- md[cells, "nCount_ATAC"]; isd <- c1[cells, "grp"] == "Disease"
  depth_ratio <- mean(d[isd]) / mean(d[!isd])
  cat(sprintf("\n==== [%s] disease %d | Healthy %d | latent: %s | depth ratio %.3f\n", label, length(dis), length(hea),
              paste(latent, collapse = " + "), depth_ratio))
  fm <- FindMarkers(obj, ident.1 = dis, ident.2 = hea, assay = "ATAC", slot = "counts", test.use = "LR",
                    latent.vars = latent, min.pct = 0.02, logfc.threshold = 0)
  res <- data.table(peak = rownames(fm), p_val = fm$p_val, p_val_adj = fm$p_val_adj)
  res[, `:=`(pct_disease = Matrix::rowMeans(cnt[peak, dis]), pct_healthy = Matrix::rowMeans(cnt[peak, hea]))]
  res[, log2FC_adj := log2((pct_disease + 1e-4) / (pct_healthy + 1e-4)) - log2(depth_ratio)]
  res[, direction := fifelse(p_val_adj < 0.05, fifelse(log2FC_adj > 0, "up", "down"), "ns")]
  res[, promoter_any := is_prom_all[peak]]
  cat("peaks tested:", nrow(res), "| DA up", sum(res$direction == "up"), "| DA down", sum(res$direction == "down"),
      "| |log2FC_adj| > 0.5:", sum(res$direction != "ns" & abs(res$log2FC_adj) > 0.5), "\n")
  fwrite(res[order(p_val_adj)], file.path(out_dir, sprintf("DA_C1_%sdisease_vs_healthy_%s.csv", tag, label)))

  hits <- rbindlist(lapply(names(win), function(w) {
    h <- findOverlaps(pr[res$peak], win[[w]], ignore.strand = TRUE)
    unique(data.table(window = w, peak = res$peak[queryHits(h)], gene = win[[w]]$gene_name[subjectHits(h)]))
  }))
  hits <- merge(hits, res, by = "peak")
  fwrite(hits[order(window, gene)], file.path(out_dir, sprintf("DA_C1_%sat_G_promoters_%s.csv", tag, label)))
  for (w in names(win)) {
    h <- unique(hits[window == w], by = "peak")
    cat(sprintf("%-8s G promoter peaks tested: %d (genes %d) | DA up %d | down %d\n", w, nrow(h),
                uniqueN(hits[window == w]$gene), sum(h$direction == "up"), sum(h$direction == "down")))
  }
  # Enrichment: G promoter peaks (prom1kb) vs all other promoter peaks genome-wide
  gp <- unique(hits[window == "prom1kb"]$peak); bg <- res[promoter_any == TRUE]
  for (dir in c("up", "down")) {
    a <- sum(bg$peak %in% gp & bg$direction == dir); b <- sum(bg$peak %in% gp)
    c <- sum(!bg$peak %in% gp & bg$direction == dir); n <- sum(!bg$peak %in% gp)
    ft <- fisher.test(matrix(c(a, b - a, c, n - c), 2))
    cat(sprintf("  enrichment %-4s: G promoters %d/%d vs other promoters %d/%d (%.3f) | OR %.2f, P %.2g\n",
                dir, a, b, c, n, c / n, ft$estimate, ft$p.value))
  }
  cat("  G promoter peaks (prom2kb window), all tested:\n")
  print(unique(hits[window == "prom2kb"], by = "peak")[order(p_val_adj),
        .(gene, peak, pct_disease = round(pct_disease, 3), pct_healthy = round(pct_healthy, 3),
          log2FC_adj = round(log2FC_adj, 2), p_val_adj = signif(p_val_adj, 2), direction,
          core = peak %in% hits[window == "core"]$peak)], nrow = 100)
}

c1_both <- rownames(c1)[c1$DATASET %in% both]
run(rownames(c1), "log_depth", "all_depth")
run(c1_both, c("log_depth", "DATASET"), "all_dataset")
mo <- rownames(c1)[c1$DATA_MODALITY == "snRNA_snATAC" & c1$DATASET %in% both]
if (length(unique(c1[mo, "grp"])) == 2) run(mo, c("log_depth", "DATASET"), "multiome_dataset")
