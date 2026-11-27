# diag/cluster_review_obj.R: per-cluster checks that need the branch objects
#   (odd marker genes by modality, mito / ribo fractions, single-sample clusters)
suppressPackageStartupMessages({ library(data.table); library(Seurat) })
options(width = 250)
td <- "tasks/20261109_astro_eda/20261109_annot_by_region"
od <- file.path(td, "results", "diag"); dir.create(od, showWarnings = FALSE)
genes <- c("KRT25", "HOXC9", "HOXB9", "HES3", "OLIG3", "RLN3", "CD1C", "CCL11", "GLYCAM1", "CLDN25", "SNORD4A", "SNORA74A",
           "PHOX2B", "CD1A", "OMP", "NPIPB3", "NBPF14", "TTN",
           "FOXG1", "LHX2", "EMX2", "EN1", "EN2", "OTX2", "IRX2", "IRX3", "TRPM3", "GRID2", "SLC6A11",
           "GFAP", "SLC1A2", "TH", "SLC6A3")
for (b in c("Mid", "Tel")) {
  obj <- readRDS(file.path(td, "results", b, paste0("astro_", b, "_wnn.rds")))
  md <- as.data.table(obj@meta.data, keep.rownames = "cell")[, cluster := as.character(wsnn_res.0.5)]
  C <- LayerData(obj, assay = "RNA", layer = "counts")[, md$cell]
  cat("\n==========", b, "\ncounts integer-valued (first 2e6 non-zeros):", all(head(C@x, 2e6) == round(head(C@x, 2e6))), "\n")
  print(md[, .(min_nCount = min(nCount_RNA), q10 = quantile(nCount_RNA, 0.1)), by = DATA_MODALITY])
  rs <- Matrix::colSums(C)
  mt <- Matrix::colSums(C[grep("^MT-", rownames(C)), , drop = FALSE]) / rs
  rb <- Matrix::colSums(C[grep("^RP[SL][0-9]", rownames(C)), , drop = FALSE]) / rs
  md[, `:=`(pct_mt = 100 * mt, pct_ribo = 100 * rb)]
  q <- md[, .(n = .N, med_nCount = median(nCount_RNA), med_pct_mt = round(median(pct_mt), 2), med_pct_ribo = round(median(pct_ribo), 2)),
          by = cluster][order(as.integer(cluster))]
  cat("-- mito / ribo by cluster\n"); print(q); fwrite(q, file.path(od, paste0(b, "_mt_ribo.csv")))
  g <- intersect(genes, rownames(C))
  B <- t(as.matrix(C[g, ] > 0))
  dt <- data.table(cluster = md$cluster, mod = md$DATA_MODALITY, B)
  pct <- dt[, c(.(n = .N), lapply(.SD, function(x) round(100 * mean(x), 1))), by = .(cluster, mod), .SDcols = g][n >= 30][order(as.integer(cluster), mod)]
  cat("-- % cells with counts > 0, by cluster and modality\n"); print(pct); fwrite(pct, file.path(od, paste0(b, "_gene_pct.csv")))
  dd <- data.table(DATASET = md$DATASET, B)[, c(.(n = .N), lapply(.SD, function(x) round(100 * mean(x), 1))), by = DATASET, .SDcols = g]
  cat("-- % cells with counts > 0, by dataset\n"); print(dd); fwrite(dd, file.path(od, paste0(b, "_gene_pct_dataset.csv")))
  # single-sample clusters: how much of the top sample sits in the cluster, and that sample's region
  ss <- md[, .N, by = .(cluster, batch)][, share := N / sum(N), by = cluster][share >= 0.3]
  ss <- merge(ss, md[, .(n_sample = .N, RL_3 = RL_3[1], SUB_REGION_PRECISE = SUB_REGION_PRECISE[1], DISEASE = DISEASE[1]), by = batch], by = "batch")
  ss[, frac_of_sample := round(N / n_sample, 3)][, share := round(share, 2)]
  cat("-- samples contributing >= 30% of a cluster\n"); print(ss[order(as.integer(cluster))])
  if (b == "Tel") {
    h <- md[RL_3 == "Hippocampal formation", .N, by = .(batch, DATASET, DISEASE, cluster)][, frac := round(N / sum(N), 2), by = batch]
    cat("-- hippocampal samples: clusters with >= 5% of the sample\n"); print(h[frac >= 0.05][order(batch, -frac)])
  }
  rm(obj, C); gc()
}
