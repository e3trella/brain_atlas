# 04_A_DA_C2_vs_others.R: differential accessibility C2 vs all other states, then which DA peaks lie within
# 500 kb of the TSS of the 20 G genes. ATAC is binary (1 = open), so effect sizes are on fractions of cells open.
# Main run on all cells; the same on true multiome cells (snRNA_snATAC) as a secondary comparison.
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(GenomicRanges) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
options(future.globals.maxSize = Inf)
future::plan("multicore", workers = 16)
out_dir <- res_path("A_program", "DA")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED); cat("seed:", SEED, "\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
DefaultAssay(obj) <- "ATAC"
G <- fread(res_path("A_program", "G_genes.csv"))$gene
genes <- Signac:::CollapseToLongestTranscript(Annotation(obj[["ATAC"]]))
genes <- genes[genes$gene_name %in% G]
tss <- resize(genes, width = 1, fix = "start")
cat("G genes with coordinates:", length(tss), "/", length(G), "| missing:", setdiff(G, tss$gene_name), "\n")
pr <- granges(obj[["ATAC"]]); names(pr) <- rownames(obj[["ATAC"]])
cnt <- GetAssayData(obj, assay = "ATAC", layer = "counts")
cat("ATAC values:", paste(sort(unique(cnt@x)), collapse = ","), "\n")
obj$log_depth <- log(obj$nCount_ATAC)

run_da <- function(cells, label) {
  is_c2 <- obj$mg_level3[cells] == C2
  d <- obj$nCount_ATAC[cells]
  cat(sprintf("\n[%s] cells %d | C2 %d | others %d\n", label, length(cells), sum(is_c2), sum(!is_c2)))
  cat(sprintf("open peaks per cell (median): C2 %.0f | others %.0f\n", median(d[is_c2]), median(d[!is_c2])))
  c2_cells <- cells[is_c2]; ot_cells <- cells[!is_c2]

  # Fractions open per peak; depth-adjusted log2 ratio removes the overall difference in open peaks per cell
  p1 <- Matrix::rowMeans(cnt[, c2_cells]); p2 <- Matrix::rowMeans(cnt[, ot_cells])
  depth_ratio <- mean(d[is_c2]) / mean(d[!is_c2])
  cat("mean depth ratio C2/others:", round(depth_ratio, 3), "\n")

  # LR test (Signac standard): logistic model of group membership, peak + log depth vs log depth only
  fm <- FindMarkers(obj, ident.1 = c2_cells, ident.2 = ot_cells, assay = "ATAC", slot = "counts",
                    test.use = "LR", latent.vars = "log_depth", min.pct = 0.02, logfc.threshold = 0)
  res <- data.table(peak = rownames(fm), p_val = fm$p_val, p_val_adj = fm$p_val_adj)
  res[, `:=`(pct_C2 = p1[peak], pct_others = p2[peak])]
  res[, log2FC := log2((pct_C2 + 1e-4) / (pct_others + 1e-4))]
  res[, log2FC_adj := log2FC - log2(depth_ratio)]
  res[, direction := fifelse(p_val_adj < 0.05, fifelse(log2FC_adj > 0, "up", "down"), "ns")]
  cat("peaks tested:", nrow(res), "| DA (padj < 0.05): up", sum(res$direction == "up"),
      "| down", sum(res$direction == "down"), "\n")
  cat("DA up with log2FC_adj > 0.5:", sum(res$direction == "up" & res$log2FC_adj > 0.5),
      "| > 1:", sum(res$direction == "up" & res$log2FC_adj > 1), "\n")
  cat("DA down with log2FC_adj < -0.5:", sum(res$direction == "down" & res$log2FC_adj < -0.5),
      "| < -1:", sum(res$direction == "down" & res$log2FC_adj < -1), "\n")

  # Peaks within 500 kb of a G gene TSS
  hits <- findOverlaps(pr[res$peak], tss, maxgap = 5e5, ignore.strand = TRUE)
  near <- data.table(peak = res$peak[queryHits(hits)], gene = tss$gene_name[subjectHits(hits)],
                     dist_tss = distance(pr[res$peak[queryHits(hits)]], tss[subjectHits(hits)]))
  near <- merge(near, res, by = "peak")
  fwrite(res[order(p_val_adj)], file.path(out_dir, sprintf("DA_C2_vs_others_%s.csv", label)))
  fwrite(near[order(gene, p_val_adj)], file.path(out_dir, sprintf("DA_near_G_%s.csv", label)))

  # Are DA peaks enriched near G genes compared with all tested peaks?
  in_win <- res$peak %in% near$peak
  for (dir in c("up", "down")) {
    tab <- table(near = in_win, da = res$direction == dir)
    ft <- fisher.test(tab)
    cat(sprintf("%s: DA fraction near G %.3f (%d/%d) vs elsewhere %.3f | OR %.2f, P %.2g\n", dir,
                mean(res$direction[in_win] == dir), sum(res$direction[in_win] == dir), sum(in_win),
                mean(res$direction[!in_win] == dir), ft$estimate, ft$p.value))
  }
  cat("per gene (tested peaks within 500 kb; DA up / down; strongest up peak):\n")
  per <- near[, .(n_peaks = .N, up = sum(direction == "up"), down = sum(direction == "down"),
                  max_log2FC_adj_up = if (any(direction == "up")) round(max(log2FC_adj[direction == "up"]), 2) else NA_real_,
                  up_within_2kb = sum(direction == "up" & dist_tss <= 2000)), by = gene]
  print(per[order(-up)], nrow = 50)
  cat("top 20 DA-up peaks near G (by padj):\n")
  print(near[direction == "up"][order(p_val_adj)][1:min(20, sum(near$direction == "up")),
             .(gene, peak, dist_tss, pct_C2 = round(pct_C2, 3), pct_others = round(pct_others, 3),
               log2FC_adj = round(log2FC_adj, 2), p_val_adj = signif(p_val_adj, 2))])
}

run_da(colnames(obj), "all")
run_da(colnames(obj)[obj$DATA_MODALITY == "snRNA_snATAC"], "multiome")
