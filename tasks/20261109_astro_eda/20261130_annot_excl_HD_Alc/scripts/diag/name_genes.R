# diag/name_genes.R: candidate naming genes per label. A candidate is expressed in >= 30% of the label's cells and in more of its
# cells than in (a) every other label of the same level1 in the branch and (b) the branch's largest homeostatic label;
# ranked by the smallest of these differences. Doublet labels are not used as comparisons.
suppressPackageStartupMessages(library(data.table))
options(width = 250)
td <- "tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc"; cfg <- yaml::read_yaml(file.path(td, "config.yaml"))
drop <- c(cfg$noise_genes, cfg$dataset_feature_genes)
for (b in names(cfg$final_labels)) {
  la <- readRDS(file.path(td, "results", "final", sprintf("label_avg_pct_%s.rds", b))); p <- la$pct[!rownames(la$pct) %in% drop & !grepl("^MT-|^RP[SL][0-9]", rownames(la$pct)), ]
  fl <- cfg$final_labels[[b]]; l1 <- setNames(sapply(fl, `[`, 1), sapply(fl, `[`, 2))
  homeo <- names(which.max(la$n_cells[names(l1)[l1 == "Homeostatic"]]))
  for (l in setdiff(names(l1), names(l1)[l1 == "Doublet"])) {
    comp <- setdiff(unique(c(names(l1)[l1 == l1[l] & names(l1) != l], if (l != homeo) homeo)), l)
    if (!length(comp)) comp <- setdiff(names(l1)[l1 != "Doublet"], l)
    d <- p[, l] - apply(p[, comp, drop = FALSE], 1, max)
    k <- names(sort(d[p[, l] >= 0.3 & d > 0], decreasing = TRUE))[1:8]; k <- k[!is.na(k)]
    cat(sprintf("%s vs [%s]: %s\n", l, paste(comp, collapse = ", "),
                paste(sprintf("%s %.0f/%.0f", k, 100 * p[k, l], 100 * apply(p[k, comp, drop = FALSE], 1, max)), collapse = " | ")))
  }
}
