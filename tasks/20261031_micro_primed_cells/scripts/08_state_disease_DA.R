# 08_state_disease_DA.R: for every microglia state except C2, differential accessibility disease (all non-Healthy)
# vs Healthy (ATAC is binary: 1 = open), then check which DA peaks overlap TSS +/- 2 kb of the 20 G genes.
# Window: every annotated transcript TSS of a G gene, -2000/+2000 bp; a peak counts if it overlaps the window by >= 1 bp.
# Models (Seurat LR test): depth (latent = log open peaks per cell); dataset (latent = log depth + DATASET, datasets
# with >= 20 Healthy and >= 20 disease cells of that state). A state is skipped if either group has < 20 cells.
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(GenomicRanges) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
options(future.globals.maxSize = Inf)
future::plan("multicore", workers = 16)
out_dir <- res_path("A_program", "state_disease_DA")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED); cat("seed:", SEED, "\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
DefaultAssay(obj) <- "ATAC"
obj$log_depth <- log(obj$nCount_ATAC)
md <- obj@meta.data
md$grp <- ifelse(md$DISEASE == "Healthy", "Healthy", "Disease")
G <- fread(res_path("A_program", "G_genes.csv"))$gene

annot <- Annotation(obj[["ATAC"]])
tx <- unlist(range(split(annot, annot$tx_id)))
tx$gene_name <- annot$gene_name[match(names(tx), annot$tx_id)]
tss <- resize(tx[tx$gene_name %in% G], width = 1, fix = "start")
win <- trim(resize(tss, width = 4001, fix = "center"))
pr <- granges(obj[["ATAC"]]); names(pr) <- rownames(obj[["ATAC"]])
h <- findOverlaps(pr, win, ignore.strand = TRUE)
gwin <- unique(data.table(peak = names(pr)[queryHits(h)], gene = win$gene_name[subjectHits(h)]))
gwin <- gwin[, .(gene = paste(sort(unique(gene)), collapse = ";")), by = peak]
cat("G genes with TSS:", uniqueN(tss$gene_name), "/", length(G), "| TSSs:", length(tss),
    "| peaks in TSS +/- 2 kb:", nrow(gwin), "(genes", uniqueN(unlist(strsplit(gwin$gene, ";"))), ")\n")
fwrite(gwin, file.path(out_dir, "G_tss2kb_peaks.csv"))
cnt <- GetAssayData(obj, assay = "ATAC", layer = "counts")

run <- function(cells, latent, state, label) {
  isd <- md[cells, "grp"] == "Disease"; dis <- cells[isd]; hea <- cells[!isd]
  d <- md[cells, "nCount_ATAC"]; depth_ratio <- mean(d[isd]) / mean(d[!isd])
  fm <- FindMarkers(obj, ident.1 = dis, ident.2 = hea, assay = "ATAC", slot = "counts", test.use = "LR",
                    latent.vars = latent, min.pct = 0.02, logfc.threshold = 0)
  res <- data.table(peak = rownames(fm), p_val = fm$p_val, p_val_adj = fm$p_val_adj)
  res[, `:=`(pct_disease = Matrix::rowMeans(cnt[peak, dis, drop = FALSE]),
             pct_healthy = Matrix::rowMeans(cnt[peak, hea, drop = FALSE]))]
  res[, log2FC_adj := log2((pct_disease + 1e-4) / (pct_healthy + 1e-4)) - log2(depth_ratio)]
  res[, direction := fifelse(p_val_adj < 0.05, fifelse(log2FC_adj > 0, "up", "down"), "ns")]
  res <- merge(res, gwin, by = "peak", all.x = TRUE)
  fwrite(res[order(p_val_adj)], file.path(out_dir, sprintf("DA_%s_disease_vs_healthy_%s.csv", state, label)))
  gh <- res[!is.na(gene)]
  cat(sprintf("[%s] disease %d | Healthy %d | depth ratio %.3f | peaks tested %d | DA up %d down %d | G TSS+/-2kb peaks tested %d/%d: DA up %d down %d\n",
              label, length(dis), length(hea), depth_ratio, nrow(res), sum(res$direction == "up"),
              sum(res$direction == "down"), nrow(gh), nrow(gwin), sum(gh$direction == "up"), sum(gh$direction == "down")))
  if (any(gh$direction != "ns"))
    print(gh[direction != "ns", .(gene, peak, pct_disease = round(pct_disease, 3), pct_healthy = round(pct_healthy, 3),
                                  log2FC_adj = round(log2FC_adj, 2), p_val_adj = signif(p_val_adj, 2), direction)])
  data.table(state = state, model = label, n_disease = length(dis), n_healthy = length(hea), peaks_tested = nrow(res),
             DA_up = sum(res$direction == "up"), DA_down = sum(res$direction == "down"), G_peaks_tested = nrow(gh),
             G_DA_up = sum(gh$direction == "up"), G_DA_down = sum(gh$direction == "down"),
             G_DA_genes = paste(unique(gh[direction != "ns"]$gene), collapse = ";"))
}

states <- setdiff(sort(unique(md$mg_level3)), C2)
summ <- list()
for (s in states) {
  st <- md[md$mg_level3 == s, ]
  tab <- table(st$DATASET, st$grp)
  cat(sprintf("\n==== %s: cells %d | Healthy %d | disease %d\n", s, nrow(st), sum(st$grp == "Healthy"),
              sum(st$grp == "Disease")))
  if (min(sum(st$grp == "Healthy"), sum(st$grp == "Disease")) < 20) { cat("skipped: < 20 cells in a group\n"); next }
  summ[[length(summ) + 1]] <- run(rownames(st), "log_depth", s, "depth")
  both <- rownames(tab)[tab[, "Healthy"] >= 20 & tab[, "Disease"] >= 20]
  cat("datasets with >= 20 Healthy and >= 20 disease cells:", length(both), "\n")
  if (length(both) >= 2) summ[[length(summ) + 1]] <- run(rownames(st)[st$DATASET %in% both],
                                                        c("log_depth", "DATASET"), s, "dataset")
}
summ <- rbindlist(summ)
fwrite(summ, file.path(out_dir, "summary.csv"))
cat("\n==== summary\n"); print(summ, nrow = 100)
