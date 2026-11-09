# 07_A_metacell_links.R: peak-gene links for the G genes on metacells (ArchR addPeak2GeneLinks-style), true multiome
# cells only. Metacells: Louvain clusters of the WNN graph (wsnn) restricted to multiome cells (researcher decision:
# use the WNN neighbourhood). ATAC is binary; per metacell, peak counts and RNA counts are summed, scaled to 1e4 and
# log2(x + 1) transformed, then Pearson r across metacells for every peak within 500 kb of the gene TSS.
# Null: for each candidate peak, 200 background peaks on other chromosomes matched on GC and accessibility deciles;
# z = (r - mean_bg) / sd_bg, two-sided P, BH FDR across all gene-peak pairs of a gene set.
# Two versions: raw, and dataset-centred (values centred within the majority dataset of each metacell).
# Positive controls: BAM and microglia marker genes, and markers of other states.
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(data.table); library(GenomicRanges) })
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
out_dir <- res_path("A_program", "metacell_links")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED); cat("seed:", SEED, "\n")

obj <- readRDS(file.path(task_dir, "input", "mg_prepared.rds"))
md <- obj@meta.data
mo <- rownames(md)[md$DATA_MODALITY == "snRNA_snATAC"]
cat("multiome cells:", length(mo), "\n")

# 1. Metacells from the WNN graph restricted to multiome cells
g <- as.Graph(obj@graphs$wsnn[mo, mo])
target <- 75
best <- NULL
for (res in c(5, 10, 20, 30, 40, 60)) {
  cl <- FindClusters(g, resolution = res, algorithm = 1, random.seed = SEED, verbose = FALSE)[, 1]
  sz <- table(cl); n_ok <- sum(sz >= 20)
  cat(sprintf("resolution %g: clusters %d | >= 20 cells %d | median size %.0f\n", res, length(sz), n_ok, median(sz)))
  if (is.null(best) || abs(median(sz) - target) < abs(median(table(best)) - target)) best <- cl
}
mc <- setNames(as.character(best), mo)
keep_mc <- names(which(table(mc) >= 20))
mc <- mc[mc %in% keep_mc]
cat("metacells used:", length(keep_mc), "| cells:", length(mc), "| size median", median(table(mc)), "range",
    range(table(mc)), "\n")
mc_info <- data.table(cell = names(mc), mc = mc, state = md[names(mc), "mg_level3"], dataset = md[names(mc), "DATASET"])
mc_sum <- mc_info[, .(n = .N, top_state = names(which.max(table(state))), top_state_frac = max(table(state)) / .N,
                      frac_C2 = mean(state == C2), dataset = names(which.max(table(dataset))),
                      dataset_frac = max(table(dataset)) / .N), by = mc]
cat("metacell purity: median top-state fraction", round(median(mc_sum$top_state_frac), 2),
    "| median top-dataset fraction", round(median(mc_sum$dataset_frac), 2), "\n")
cat("metacells by top state:\n"); print(sort(table(mc_sum$top_state), decreasing = TRUE))
cat("metacells with C2 fraction > 0.5:", sum(mc_sum$frac_C2 > 0.5), "| C2 fraction range",
    round(range(mc_sum$frac_C2), 2), "\n")
fwrite(mc_sum, file.path(out_dir, "metacells.csv"))

# 2. Aggregate
M <- Matrix::sparse.model.matrix(~ 0 + factor(mc, levels = keep_mc))
colnames(M) <- keep_mc
agg <- function(X) {
  S <- X[, names(mc)] %*% M; S <- S %*% Matrix::Diagonal(x = 1e4 / Matrix::colSums(S))
  S <- log2(as.matrix(S) + 1); dimnames(S) <- list(rownames(X), keep_mc); S
}
cnt_atac <- GetAssayData(obj, assay = "ATAC", layer = "counts")
cnt_rna <- GetAssayData(obj, assay = "RNA", layer = "counts")
pk_ok <- Matrix::rowSums(cnt_atac[, names(mc)]) >= 10
A <- agg(cnt_atac[pk_ok, ])
R <- agg(cnt_rna)
cat("peaks used (>= 10 open cells):", nrow(A), "\n")
dataset_mc <- mc_sum$dataset[match(colnames(A), mc_sum$mc)]
center <- function(X) { for (d in unique(dataset_mc)) { j <- dataset_mc == d; X[, j] <- X[, j] - rowMeans(X[, j, drop = FALSE]) }; X }
cat("metacells per dataset:\n"); print(table(dataset_mc))
A_c <- center(A); R_c <- center(R)
cat("check centring: max |row mean within dataset| =", signif(max(abs(sapply(unique(dataset_mc), function(d)
  rowMeans(A_c[, dataset_mc == d, drop = FALSE])))), 2), "\n")

# 3. Peak features for background matching
pr <- granges(obj[["ATAC"]])[pk_ok]; names(pr) <- rownames(A)
mf <- obj[["ATAC"]][[]][rownames(A), ]
acc <- Matrix::rowMeans(cnt_atac[rownames(A), names(mc)])
bin <- paste(cut(mf$GC.percent, unique(quantile(mf$GC.percent, 0:10 / 10)), include.lowest = TRUE),
             cut(acc, unique(quantile(acc, 0:10 / 10)), include.lowest = TRUE))
names(bin) <- rownames(A)
chr <- as.character(seqnames(pr))
cat("background bins:", length(unique(bin)), "| peaks per bin (min):", min(table(bin)), "\n")
genes_gr <- Signac:::CollapseToLongestTranscript(Annotation(obj[["ATAC"]]))
tss <- resize(genes_gr, width = 1, fix = "start")

G <- fread(res_path("A_program", "G_genes.csv"))$gene
ctrl <- c("F13A1", "SIGLEC1", "LYVE1", "MRC1", "CD163", "P2RY12", "TMEM119", "CX3CR1", "SALL1",
          "HSPA1A", "IL1B", "MKI67", "HLA-DRA")
sets <- list(G = G, control = ctrl)

link_gene <- function(gene, Am, Rm) {
  t <- tss[tss$gene_name == gene]
  if (!length(t) || !gene %in% rownames(Rm)) return(NULL)
  cand <- names(pr)[overlapsAny(pr, t, maxgap = 5e5, ignore.strand = TRUE)]
  if (!length(cand)) return(NULL)
  r_all <- as.numeric(cor(t(Am), Rm[gene, ]))
  names(r_all) <- rownames(Am)
  gchr <- as.character(seqnames(t))
  rbindlist(lapply(cand, function(p) {
    pool <- names(pr)[bin == bin[p] & chr != gchr]
    bg <- r_all[sample(pool, min(200, length(pool)))]
    z <- (r_all[p] - mean(bg, na.rm = TRUE)) / sd(bg, na.rm = TRUE)
    data.table(gene = gene, peak = p, dist_tss = distance(pr[p], t), r = r_all[p], z = z, p = 2 * pnorm(-abs(z)))
  }))
}

for (ver in c("raw", "dataset_centred")) {
  Am <- if (ver == "raw") A else A_c; Rm <- if (ver == "raw") R else R_c
  for (s in names(sets)) {
    res <- rbindlist(lapply(sets[[s]], link_gene, Am = Am, Rm = Rm))
    cat("\npairs with undefined z, dropped:", sum(is.na(res$z)), "\n")
    res <- res[!is.na(z)]
    res[, fdr := p.adjust(p, "BH")]
    res[, type := fifelse(dist_tss <= 2000, "promoter", "distal")]
    fwrite(res[order(gene, -r)], file.path(out_dir, sprintf("links_%s_%s.csv", s, ver)))
    cat(sprintf("\n==== %s | %s: gene-peak pairs %d | FDR < 0.05: pos %d, neg %d | FDR < 0.05 & r > 0.45: %d\n",
                ver, s, nrow(res), sum(res$fdr < 0.05 & res$r > 0), sum(res$fdr < 0.05 & res$r < 0),
                sum(res$fdr < 0.05 & res$r > 0.45)))
    per <- res[, .(n_peaks = .N, pos_fdr05 = sum(fdr < 0.05 & r > 0), neg_fdr05 = sum(fdr < 0.05 & r < 0),
                   pos_promoter = sum(fdr < 0.05 & r > 0 & type == "promoter"),
                   max_r = round(max(r, na.rm = TRUE), 2), min_r = round(min(r, na.rm = TRUE), 2)), by = gene]
    print(per[order(-pos_fdr05)], nrow = 50)
  }
}
