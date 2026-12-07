# diag/label_review_2.R: HOX genes by dataset (Tel_14 marker HOXC5), Mid annotation table, and markers that are
# specific within the branch (high in the cluster, low in the other clusters of the branch) for clusters whose name gene is not specific
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
options(width = 250)
td <- "tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc"; jd <- file.path(td, "results", "joint")
pb <- readRDS(file.path(jd, "pb_sample_cluster_res0.5.rds")); g <- pb$groups
f <- factor(g$DATASET); M <- sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1)
n <- g[, .(n = sum(n_cells)), by = DATASET][match(levels(f), DATASET), n]
hox <- grep("^HOX", rownames(pb$n_expr), value = TRUE)
p <- as.matrix(pb$n_expr[hox, ] %*% M) %*% diag(1 / n); colnames(p) <- levels(f)
cat("HOX genes, % of cells per dataset\n"); print(round(100 * t(p[rowSums(p > 0.1) > 0, , drop = FALSE])))
ad <- g[DATASET == "AD_RNA_NC_1"]; x <- pb$n_expr["HOXC5", ad$group]
cat("\nHOXC5 in AD_RNA_NC_1 by cluster (% of cells):\n"); print(ad[, .(pct = round(100 * sum(x[.I]) / sum(n_cells)), n = sum(n_cells)), by = .(astro_region, cluster)][order(-n)])

print(fread("tasks/20261109_astro_eda/20261109_annot_by_region/results/Mid/evidence_res0.5/annotation_Mid_res0.5.csv",
            colClasses = list(character = "cluster"))[, .(cluster, n_cells, final_level2, evidence = substr(evidence, 1, 110))])

# Specific genes: pct in cluster >= 40% and highest pct among the other clusters of the branch <= half of that; ranked by log-ratio of avg
ca <- readRDS(file.path(jd, "marker_check", "cluster_avg_pct.rds")); noise <- yaml::read_yaml(file.path(td, "config.yaml"))$noise_genes
spec <- function(rc) { b <- sub("_.*", "", rc); oth <- setdiff(grep(paste0("^", b, "_"), colnames(ca$pct), value = TRUE), rc)
  d <- data.table(gene = rownames(ca$pct), pct = ca$pct[, rc], max_other = apply(ca$pct[, oth], 1, max),
                  lfc = ca$avg_log1p[, rc] - apply(ca$avg_log1p[, oth], 1, max))[!gene %in% noise]
  d[pct >= 0.4 & max_other <= pct / 2][order(-lfc)][1:12, paste0(gene, "(", round(100 * pct), "/", round(100 * max_other), ")")] }
for (rc in c("Mid_6", "Mid_7", "Tel_9", "Tel_10", "Tel_14", "Tel_15", "Tel_4", "Tel_7", "Tel_13", "Mid_9", "Mid_11", "Mid_4"))
  cat(rc, ":", spec(rc), "\n")
