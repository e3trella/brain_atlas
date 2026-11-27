# 01_split_check.R: check the sample-level region split with telencephalic and midbrain identity genes per cell
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "split_check"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(cfg$seed); Sys.setenv(OMP_NUM_THREADS = cfg$threads_check); setDTthreads(cfg$threads_check)

obj <- readRDS(cfg$obj)
gl <- as.character(obj@meta.data[[cfg$global_cluster_col]])
for (k in names(cfg$global_merge)) gl[gl == k] <- cfg$global_merge[[k]]
br <- names(cfg$branches)[match(obj@meta.data[[cfg$region_col]], unlist(cfg$branches))]
cat("cells per branch:\n"); print(table(br, useNA = "ifany"))

# Module scores of the identity genes, and per-gene percent expressing
obj <- AddModuleScore(obj, features = cfg$region_genes, name = "reg_", assay = "RNA", seed = cfg$seed)
X <- LayerData(obj, assay = "RNA", layer = "data")[unlist(cfg$region_genes), ]
d <- data.table(cell = colnames(obj), branch = br, global_cluster = gl, DATASET = obj$DATASET,
                Tel_score = obj$reg_1, Mid_score = obj$reg_2)
d <- cbind(d, as.data.table(as.matrix(t(X > 0))))
d[, discordant := fifelse(branch == "Tel", Mid_score > Tel_score, Tel_score > Mid_score)]
fwrite(d[, .(cell, branch, global_cluster, DATASET, Tel_score, Mid_score, discordant)], file.path(out, "region_scores_cells.csv.gz"))

genes <- unlist(cfg$region_genes)
s <- d[, c(list(n_cells = .N, frac_discordant = mean(discordant), mean_Tel = mean(Tel_score), mean_Mid = mean(Mid_score)),
           lapply(.SD, mean)), by = .(branch, global_cluster), .SDcols = genes][order(branch, global_cluster)]
fwrite(s, file.path(out, "region_scores_by_cluster.csv"))
s2 <- d[, c(list(n_cells = .N, frac_discordant = mean(discordant)), lapply(.SD, mean)), by = .(branch, DATASET), .SDcols = genes]
fwrite(s2[order(branch, DATASET)], file.path(out, "region_scores_by_dataset.csv"))
print(d[, .(n = .N, frac_discordant = mean(discordant)), by = branch])
print(s2[order(branch, DATASET)])
cat("done\n")
