# 05_draft_annotation.R <Tel|Mid> <resolution> [merged]: draft annotation table from the evidence of 03_evidence_branch.R.
# Draft level1 / level2 = the previous label (../20261109_annot_by_region) that holds most cells of the cluster;
# final_level1 / final_level2 start as the draft and are edited after Mike's review.
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
cfg <- read_config(); td <- task_dir()
a <- commandArgs(trailingOnly = TRUE); b <- a[1]; res <- a[2]; merged <- identical(a[3], "merged")
ev <- file.path(td, "results", b, paste0("evidence_res", res, if (merged) "_merged"))
f <- file.path(ev, sprintf("annotation_%s_res%s.csv", b, res))
if (file.exists(f) && !identical(a[length(a)], "overwrite")) stop(f, " exists; rerun with the last argument overwrite to replace it")
rd <- function(x) fread(file.path(ev, x), colClasses = list(character = "cluster"))

qc <- rd("qc_by_cluster.csv")
ts <- rd("top_sample_by_cluster.csv")
top <- rd("rna_top_markers_dataset_consistency.csv")[order(-auc)][, .(top_markers = paste(head(gene, 8), collapse = " ")), by = cluster]
cc <- as.matrix(rd("cluster_correlation.csv"), rownames = "cluster")
nb <- data.table(cluster = rownames(cc), nearest = sapply(rownames(cc), function(k) {
  r <- sort(cc[k, colnames(cc) != k], decreasing = TRUE)[1]; sprintf("%s (r = %.3f)", names(r), r) }))
lab <- unique(readRDS(cfg$prev_labels)[, .(prev_level2_1 = as.character(level2), prev_level1 = as.character(level1))])

ann <- Reduce(function(x, y) merge(x, y, by = "cluster", all.x = TRUE), list(qc, ts, top, nb))
ann <- merge(ann, lab, by = "prev_level2_1", all.x = TRUE)
ann[, `:=`(level1 = prev_level1, level2 = prev_level2_1,
           confidence = fifelse(prev_frac_1 >= 0.8, "prev_label_80", "mixed"),
           flags = trimws(paste(fifelse(single_dataset, sprintf("single dataset (%s %.0f%%);", top_dataset, 100 * top_dataset_frac), ""),
                                fifelse(top_sample_frac_of_cluster > 0.5, sprintf("single sample (%s %.0f%%; %.0f%% of its astrocytes);",
                                        top_sample, 100 * top_sample_frac_of_cluster, 100 * frac_of_sample_astro), ""),
                                fifelse(prev_frac_1 < 0.8, sprintf("previous labels mixed: %s %.0f%%, %s %.0f%%",
                                        prev_level2_1, 100 * prev_frac_1, prev_level2_2, 100 * prev_frac_2), ""))))]
ann[, `:=`(final_level1 = level1, final_level2 = level2)]
out <- ann[order(as.integer(sub("_.*", "", cluster))),
           .(cluster, n_cells, n_samples, top_dataset, top_dataset_frac = round(top_dataset_frac, 2), med_nCount_RNA,
             prev_level2_1, prev_frac_1 = round(prev_frac_1, 2), prev_level2_2, prev_frac_2 = round(prev_frac_2, 2),
             nearest, top_markers, level1, level2, confidence, flags, final_level1, final_level2)]
fwrite(out, f)
print(out[, .(cluster, n_cells, prev_level2_1, prev_frac_1, nearest, top_markers, flags)])
