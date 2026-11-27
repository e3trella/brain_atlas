# 06_final_labels.R: cell-level two-level labels for both branches, from the final columns of the annotation tables
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(scattermore) })
cfg <- read_config(); td <- task_dir()
pd <- file.path(td, "results", "final", "plots"); dir.create(pd, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10))

out <- rbindlist(lapply(names(cfg$branches), function(b) {
  res <- cfg$final_resolution[[b]]
  ann <- fread(file.path(td, "results", b, paste0("evidence_res", res), sprintf("annotation_%s_res%s.csv", b, res)),
               colClasses = list(character = "cluster"))
  stopifnot(!anyNA(ann$final_level1), all(ann$final_level1 != ""), all(ann$final_level2 != ""))
  cm <- readRDS(file.path(td, "results", b, "cell_meta.rds"))
  cm[, branch_cluster := as.character(get(paste0("wsnn_res.", res)))]
  stopifnot(setequal(unique(cm$branch_cluster), ann$cluster))
  mg <- unlist(cfg$branch_merge[[b]])
  cm[, branch_cluster_merged := branch_cluster]
  if (length(mg)) cm[branch_cluster %in% names(mg), branch_cluster_merged := mg[branch_cluster]]
  cm <- merge(cm, ann[, .(branch_cluster = cluster, level1 = final_level1, level2 = final_level2)], by = "branch_cluster")
  # merged clusters must share one label
  stopifnot(cm[, uniqueN(level2), by = branch_cluster_merged][, all(V1 == 1)])

  lab <- cm[, .(u1 = median(wnn.umap_1), u2 = median(wnn.umap_2)), by = level2]
  for (lv in c("level1", "level2")) {
    p <- ggplot(cm[sample(.N)], aes(wnn.umap_1, wnn.umap_2, colour = get(lv))) +
      geom_scattermore(pointsize = 1.2, pixels = c(1000, 1000)) + coord_equal() +
      labs(title = paste(b, lv, "(res", res, ")"), x = NULL, y = NULL, colour = lv) +
      theme(axis.text = element_blank(), axis.ticks = element_blank()) +
      guides(colour = guide_legend(override.aes = list(size = 3)))
    if (lv == "level2") p <- p + geom_label(data = lab, aes(u1, u2, label = level2), size = 2.3, linewidth = 0, alpha = 0.7, colour = "black")
    ggsave(file.path(pd, sprintf("umap_%s_%s.png", b, lv)), p, width = 10, height = 7, dpi = 150)
  }
  # region prefix makes cluster ids unique across Tel and Mid (Mike, 2026-11-10)
  cm[, .(cell, astro_region = b, global_cluster, global_cluster_merged,
         region_cluster = paste0(b, "_", branch_cluster_merged), region_cluster_unmerged = paste0(b, "_", branch_cluster),
         level1, level2, k = as.integer(sub("_.*", "", branch_cluster_merged)), k0 = as.integer(branch_cluster))]
}))

stopifnot(!anyDuplicated(out$cell), all(out$level1 %in% cfg$level1_order))
# factors: regions in config order, clusters by their (first) number, level1 in vocabulary order
rg <- names(cfg$branches)
out[, `:=`(ri = match(astro_region, rg), l1 = match(level1, cfg$level1_order))]
out[, `:=`(astro_region = factor(astro_region, levels = rg),
           region_cluster = factor(region_cluster, levels = unique(region_cluster[order(ri, k)])),
           region_cluster_unmerged = factor(region_cluster_unmerged, levels = unique(region_cluster_unmerged[order(ri, k0)])),
           level1 = factor(level1, levels = cfg$level1_order),
           level2 = factor(level2, levels = unique(level2[order(ri, l1, k)])))]
out[, c("ri", "l1", "k", "k0") := NULL]
# cell IDs of MDD_RNA_NC contain literal double quotes, which do not survive a CSV round trip with fread:
# cell_labels.rds is the reference copy; the CSV is for viewing only
saveRDS(out, file.path(td, "results", "final", "cell_labels.rds"))
fwrite(out, file.path(td, "results", "final", "cell_labels.csv.gz"))
cnt <- out[, .N, by = .(astro_region, level1, level2, region_cluster)][order(astro_region, level1, level2)]
fwrite(cnt, file.path(td, "results", "final", "label_counts.csv"))
print(cnt)
cat("cells:", nrow(out), "\n")
