# 08_B_sample_summary.R: plan section 4.5, per-sample primed summaries for three cell layers
# sample_primed.csv holds the main score; sample_primed_all.csv adds null sets and sensitivity variants.
suppressPackageStartupMessages(library(data.table))
source("tasks/micro_primed_cells/scripts/utils.R")

md <- as.data.table(readRDS(file.path(task_dir, "input", "mg_meta.rds")), keep.rownames = "cell")
cp <- fread(res_path("B_scores", "cell_primed.csv"))
md <- merge(md, cp[, !c("batch", "DATASET", "DISEASE", "mg_level3")], by = "cell")
null_primed <- readRDS(res_path("B_scores", "null_primed.rds"))
md <- cbind(md, as.data.table(null_primed[md$cell, ]))

samp <- md[, .(n_total = .N, n_C2 = sum(mg_level3 == C2)), by = .(batch, DATASET, DISEASE, AGE, Gender, RL_3,
                                                                    SUB_REGION_PRECISE, DATA_MODALITY)]
samp[, `:=`(C2_prop = n_C2 / n_total, logit_C2 = log((n_C2 + 0.5) / (n_total - n_C2 + 0.5)))]
stopifnot(!anyDuplicated(samp$batch))

layers <- list(homeo = quote(mg_level3 %in% HOMEO),
               homeo_far = quote(mg_level3 %in% HOMEO & rna_stratum == "far"),
               nonC2 = quote(mg_level3 != C2))
variants <- c(main = "primed", q90 = "primed_q90", q975 = "primed_q975", distal = "primed_distal",
              healthy_prog = "primed_healthy_prog", setNames(colnames(null_primed), colnames(null_primed)))
variants <- variants[variants %in% names(md)]

out <- rbindlist(lapply(names(layers), function(l) {
  d <- md[eval(layers[[l]])]
  rbindlist(lapply(names(variants), function(v) {
    d[, .(layer = l, variant = v, n_cells = .N, n_primed = sum(get(variants[[v]])),
          primed_prop = mean(get(variants[[v]])),
          mean_primed_index = if (v == "distal") mean(primed_index_distal) else mean(primed_index),
          c2_like_prop = mean(c2_like), median_nCount_ATAC = median(nCount_ATAC),
          median_nFeature_RNA = median(nFeature_RNA)), by = batch]
  }))
}))
out <- merge(samp, out, by = "batch")
out[, `:=`(min30 = n_cells >= 30, min50 = n_cells >= 50)]
fwrite(out, res_path("B_scores", "sample_primed_all.csv"))
fwrite(out[variant == "main", !"variant"], res_path("B_scores", "sample_primed.csv"))
print(out[variant == "main", .(samples = .N, with_30 = sum(min30), with_50 = sum(min50),
                               median_prop = median(primed_prop)), by = layer])
