# Signature heatmap of selected gene sets, drawn from the tables written by 02_heatmap.R
# (cluster_zscore.tsv, cluster_cell_counts.tsv, gene_set_coverage.tsv). Selecting rows does not change the z-scores:
# each gene set is z-scored across subtypes on its own.
#
# Command line (from the repository root):
#   Rscript tasks/20261125_micro_UCell/scripts/plot_heatmap.R --list
#       print the available gene sets
#   Rscript tasks/20261125_micro_UCell/scripts/plot_heatmap.R <name> <set> [<set> ...]
#       writes results/custom_heatmaps/<name>_A_fixed.pdf/png and <name>_B_clustered.pdf/png
#   A <set> is a full name (Function__Lysosome), a name without the category (Lysosome) or a whole category
#   (Metabolism). Rows keep the standard order (category, then GMT order), whatever the order given.
#   Example:
#   Rscript tasks/20261125_micro_UCell/scripts/plot_heatmap.R inflam Cytokine_chemokine NFkB_signaling Interferon_response Apoptosis
#
# In R (working directory = repository root):
#   source("tasks/20261125_micro_UCell/scripts/plot_heatmap.R")
#   plot_signature_heatmap(c("Homeostatic", "Lipid_associated", "Metabolism"), "my_sets")

suppressPackageStartupMessages({
  library(data.table)
  library(ComplexHeatmap)
  library(circlize)
})

heatmap_task_dir <- "tasks/20261125_micro_UCell"
heatmap_cfg <- yaml::read_yaml(file.path(heatmap_task_dir, "config.yaml"))

# Full gene set names for a vector of full names, short names or categories
resolve_sets <- function(query, all_sets) {
  short <- sub(".*__", "", all_sets)
  categ <- sub("__.*", "", all_sets)
  hits <- lapply(query, function(q) all_sets[all_sets == q | short == q | categ == q])
  bad <- query[lengths(hits) == 0]
  if (length(bad)) {
    stop("Unknown gene set or category: ", paste(bad, collapse = ", "),
         "\nAvailable: ", paste(all_sets, collapse = ", "), call. = FALSE)
  }
  all_sets[all_sets %in% unlist(hits)]
}

# sets: NULL for all gene sets. stem: output path without suffix; _A_fixed / _B_clustered and .pdf / .png are added.
# B (clustered columns) is drawn only with >= 3 gene sets.
plot_signature_heatmap <- function(sets = NULL, name = "custom",
                                   stem = file.path(heatmap_task_dir, "results", "custom_heatmaps", name)) {
  cfg <- heatmap_cfg
  res_dir <- file.path(heatmap_task_dir, "results")
  z_all <- fread(file.path(res_dir, "cluster_zscore.tsv"))
  n_cells <- fread(file.path(res_dir, "cluster_cell_counts.tsv"))
  coverage <- fread(file.path(res_dir, "gene_set_coverage.tsv"))

  sets <- if (is.null(sets)) z_all$gene_set else resolve_sets(sets, z_all$gene_set)
  z_mat <- as.matrix(z_all[match(sets, gene_set), -1])
  rownames(z_mat) <- sets
  stopifnot(identical(colnames(z_mat), n_cells$mg_level3))

  lowcov <- setNames(as.logical(coverage$low_coverage), coverage$gene_set)[sets]
  row_lab <- paste0(gsub("_", " ", sub(".*__", "", sets)), ifelse(lowcov, "*", ""))
  row_cat <- factor(sub("__.*", "", sets), levels = intersect(unlist(cfg$category_order), sub("__.*", "", sets)))
  cat_col <- unlist(cfg$category_colors)[levels(row_cat)]
  col_fun <- colorRamp2(c(-cfg$z_limit, 0, cfg$z_limit), c("#2166AC", "white", "#B2182B"))
  cell_mm <- 5

  make_heatmap <- function(cluster) {
    top <- HeatmapAnnotation(
      `median nFeature_RNA` = anno_barplot(n_cells$median_nFeature_RNA, height = unit(12, "mm"),
                                           gp = gpar(fill = "grey60", col = NA)),
      annotation_name_side = "left", annotation_name_rot = 0, annotation_name_gp = gpar(fontsize = 8))
    left <- rowAnnotation(Category = row_cat, col = list(Category = cat_col), show_legend = FALSE,
                          show_annotation_name = FALSE, simple_anno_size = unit(3, "mm"))
    Heatmap(z_mat, name = "Signature score", col = col_fun,
            rect_gp = gpar(col = "white", lwd = 0.8),
            width = unit(ncol(z_mat) * cell_mm, "mm"), height = unit(nrow(z_mat) * cell_mm, "mm"),
            row_split = row_cat, cluster_row_slices = FALSE, cluster_rows = FALSE,
            row_title_side = "right", row_title_rot = 0, row_title_gp = gpar(fontsize = 9),
            row_labels = row_lab, row_names_side = "left", row_names_gp = gpar(fontsize = 8),
            cluster_columns = cluster, clustering_distance_columns = "pearson", clustering_method_columns = "complete",
            column_names_side = "bottom", column_names_rot = 90, column_names_gp = gpar(fontsize = 8),
            top_annotation = top, left_annotation = left,
            heatmap_legend_param = list(at = c(-cfg$z_limit, 0, cfg$z_limit)))
  }

  save_heatmap <- function(ht, file_stem) {
    w <- (ncol(z_mat) * cell_mm + 140) / 25.4
    h <- (nrow(z_mat) * cell_mm + 80) / 25.4
    pdf(paste0(file_stem, ".pdf"), width = w, height = h)
    draw(ht, heatmap_legend_side = "right")
    invisible(dev.off())
    png(paste0(file_stem, ".png"), width = w, height = h, units = "in", res = cfg$png_dpi)
    draw(ht, heatmap_legend_side = "right")
    invisible(dev.off())
  }

  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  save_heatmap(make_heatmap(FALSE), paste0(stem, "_A_fixed"))
  if (length(sets) >= 3) save_heatmap(make_heatmap(TRUE), paste0(stem, "_B_clustered"))
  cat("Heatmap of", length(sets), "gene sets written to", paste0(stem, "_*"),
      if (length(sets) < 3) "(B skipped: fewer than 3 gene sets)", "\n")
  invisible(sets)
}

# Command line entry; skipped when the file is sourced
if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 0) stop("Usage: plot_heatmap.R --list | <name> <set> [<set> ...]", call. = FALSE)
  if (args[1] == "--list") {
    cat(fread(file.path(heatmap_task_dir, "results", "cluster_zscore.tsv"))$gene_set, sep = "\n")
  } else {
    if (length(args) < 2) stop("Give at least one gene set after the name", call. = FALSE)
    plot_signature_heatmap(args[-1], name = args[1])
  }
}
