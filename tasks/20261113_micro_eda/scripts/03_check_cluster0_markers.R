# 03_check_cluster0_markers.R: why are CCL11, MIR325, CLDN25, MT1B, HES3 the top RNA markers of cluster 0?
# Prints summaries only (log); writes results/tables/check_cluster0_markers.csv
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(Matrix) })
cfg <- read_config(); td <- task_dir(); setDTthreads(cfg$threads)
obj <- readRDS(cfg$obj)
md <- as.data.table(readRDS(cfg$meta)); md <- md[match(colnames(obj), cell)]
g <- c("CCL11", "MIR325", "CLDN25", "MT1B", "HES3"); ref <- c("P2RY12", "CX3CR1", "MALAT1")
D <- LayerData(obj, assay = "RNA", layer = "data"); C <- LayerData(obj, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(D), md$cell))

cat("== counts layer: value table per gene ==\n")
for (x in c(g, ref)) { cat(x, ": "); v <- C[x, ]; print(summary(v)); cat("   nonzero frac:", mean(v != 0), "| integer:", all(v == round(v)), "\n") }
cat("\n== data layer: summary per gene ==\n")
for (x in c(g, ref)) { cat(x, ": nonzero frac", mean(D[x, ] != 0), "\n"); print(summary(D[x, D[x, ] != 0])) }

d <- as.matrix(t(D[g, ])); cc <- as.matrix(t(C[g, ]))
cat("\n== are the 5 genes nonzero in the same cells? ==\n")
print(table(n_genes_nonzero_data = rowSums(d != 0)))
print(table(n_genes_nonzero_counts = rowSums(cc != 0)))
cat("correlation of data values between the 5 genes (all cells):\n"); print(round(cor(d), 3))

md[, `:=`(n_nz = rowSums(d != 0), mean5_data = rowMeans(d), mean5_counts = rowMeans(cc))]
cat("\n== fraction of cells with CCL11 != 0 in data, and mean of the 5 genes, by modality ==\n")
print(md[, .(n = .N, frac_nz = mean(d[.I, 1] != 0), mean5_data = mean(mean5_data), mean5_counts = mean(mean5_counts),
             med_nCount_RNA = median(nCount_RNA)), by = DATA_MODALITY])
cat("\n== same by dataset ==\n")
print(md[, .(n = .N, frac_nz = mean(d[.I, 1] != 0), mean5_data = mean(mean5_data), mean5_counts = mean(mean5_counts),
             med_nCount_RNA = median(nCount_RNA)), by = DATASET][order(-frac_nz)])
cat("\n== same by cluster ==\n")
res <- md[, .(n = .N, frac_nz = mean(d[.I, 1] != 0), mean5_data = mean(mean5_data), mean5_data_nz = mean(mean5_data[n_nz > 0]),
              mean5_counts = mean(mean5_counts), med_nCount_RNA = median(nCount_RNA)), by = .(cluster = seurat_clusters)][order(cluster)]
print(res); fwrite(res, file.path(td, "results", "tables", "check_cluster0_markers.csv"))

cat("\n== relation with depth: Spearman correlation of the mean of the 5 genes (data) with nCount_RNA, cells with nonzero value ==\n")
nz <- md$n_nz > 0
print(cor(md$mean5_data[nz], md$nCount_RNA[nz], method = "spearman"))
cat("colSums(counts) vs nCount_RNA identical:", isTRUE(all.equal(unname(colSums(C)), md$nCount_RNA)), "\n")
cat("data == log1p(counts / colSums * 1e4) for the 5 genes:", isTRUE(all.equal(unname(d), unname(log1p(t(t(cc) / colSums(C)) * 1e4)), tolerance = 1e-6)), "\n")

cat("\n== how many genes behave like this: genes whose nonzero fraction is within 0.60-0.67 in every cluster ==\n")
cl <- factor(md$seurat_clusters); M <- sparse.model.matrix(~ 0 + cl)
pct <- as.matrix((D != 0) %*% M) %*% diag(1 / colSums(M))
flat <- rowSums(pct > 0.60 & pct < 0.67) == ncol(pct)
cat("n genes:", sum(flat), "of", nrow(D), "\n"); cat("examples:", head(rownames(D)[flat], 40), "\n")
cat("of the 3000 variable features:", sum(rownames(D)[flat] %in% VariableFeatures(obj)), "\n")
cat("mean counts per cell of these genes vs the others:", mean(rowMeans(C[flat, ])), mean(rowMeans(C[!flat, ])), "\n")
cat("done\n")
