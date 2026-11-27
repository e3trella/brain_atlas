# diag/cluster_review.R: summaries from the res 0.5 evidence tables used to review each cluster's label
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
options(width = 250)
td <- "tasks/20261109_astro_eda/20261109_annot_by_region"  # task_dir() resolves to scripts/ from diag/
for (b in c("Tel", "Mid")) {
  e <- file.path(td, "results", b, "evidence_res0.5")
  cat("\n==========", b, "\n")
  d <- fread(file.path(e, "disease_vs_healthy_within_dataset.csv"))
  cat("-- disease vs healthy within dataset, p < 0.1\n")
  print(d[p_wilcox < 0.1][order(cluster, p_wilcox), .(cluster, DATASET, DISEASE, n_disease, n_healthy,
        prop_dis = round(mean_prop_disease, 3), prop_hc = round(mean_prop_healthy, 3), p = signif(p_wilcox, 2))])
  s <- fread(file.path(e, "sample_cluster_prop.csv"))
  # share of each dataset's cells that fall in each cluster (pooled over samples)
  ds <- s[, .(N = sum(N)), by = .(DATASET, cluster)][, frac_of_dataset := round(N / sum(N), 3), by = DATASET]
  cat("-- clusters holding >= 10% of a dataset's cells\n")
  print(dcast(ds[frac_of_dataset >= 0.1], DATASET ~ cluster, value.var = "frac_of_dataset"))
  # sample concentration per cluster
  sc <- s[order(cluster, -N)][, .(n_cells = sum(N), top_sample = sample[1], top_sample_share = round(N[1] / sum(N), 2),
          n_samples_80pct = which(cumsum(N) / sum(N) >= 0.8)[1], n_samples = .N), by = cluster]
  cat("-- sample concentration\n"); print(sc[order(cluster)])
}
cat("\n-- Mid 10 by sample\n")
s <- fread(file.path(td, "results/Mid/evidence_res0.5/sample_cluster_prop.csv"))
print(s[cluster == 10][order(-N)][1:10, .(sample, DATASET, DISEASE, N, n_sample, prop = round(prop, 3))])
