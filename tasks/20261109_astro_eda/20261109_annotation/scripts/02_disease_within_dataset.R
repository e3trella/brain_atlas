# 02_disease_within_dataset.R: per-sample cluster proportions, each disease vs Healthy within the same dataset
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

ps <- fread(file.path(cfg$parent_tables, "sample_cluster_prop.csv"))[n_sample >= cfg$min_cells_sample]
grp <- unique(ps[, .(sample, DATASET, DISEASE)])[, .N, by = .(DATASET, DISEASE)]
ok <- merge(grp[DISEASE != "Healthy" & N >= cfg$min_samples_group],
            grp[DISEASE == "Healthy" & N >= cfg$min_samples_group, .(DATASET, n_healthy = N)], by = "DATASET")
setnames(ok, "N", "n_disease"); print(ok)

res <- rbindlist(lapply(seq_len(nrow(ok)), function(i) {
  d <- ok$DATASET[i]; dis <- ok$DISEASE[i]
  x <- ps[DATASET == d & DISEASE %in% c(dis, "Healthy")]
  x[, .(DATASET = d, DISEASE = dis, n_disease = ok$n_disease[i], n_healthy = ok$n_healthy[i],
        mean_prop_disease = mean(prop[DISEASE == dis]), mean_prop_healthy = mean(prop[DISEASE == "Healthy"]),
        n_samples_with_cluster_disease = sum(N[DISEASE == dis] > 0), n_samples_with_cluster_healthy = sum(N[DISEASE == "Healthy"] > 0),
        p_wilcox = suppressWarnings(wilcox.test(prop[DISEASE == dis], prop[DISEASE == "Healthy"])$p.value)),
    by = cluster]
}))
res[, log2_ratio := log2((mean_prop_disease + 1e-3) / (mean_prop_healthy + 1e-3))]
fwrite(res[order(DATASET, DISEASE, cluster)], file.path(out, "disease_vs_healthy_within_dataset.csv"))
print(res[p_wilcox < 0.05][order(p_wilcox), .(DATASET, DISEASE, cluster, mean_prop_disease, mean_prop_healthy, p_wilcox)])
