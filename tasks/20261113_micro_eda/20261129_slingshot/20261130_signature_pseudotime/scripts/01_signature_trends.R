# 01_signature_trends.R: UCell gene-set scores along the slingshot lineages of one embedding. Each score is z-scored
# across the cells of the parent task, then fitted per gene set and lineage with a GAM weighted by the curve weight.
source("src/io.R")
suppressPackageStartupMessages({
  library(slingshot); library(data.table); library(mgcv); library(ggplot2); library(patchwork); library(pheatmap)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); pd <- file.path(out, "plots")
dir.create(pd, recursive = TRUE, showWarnings = FALSE); dir.create(file.path(out, "tables"), showWarnings = FALSE)
setDTthreads(cfg$threads); set.seed(cfg$seed)
theme_set(theme_classic(base_size = 10))

e <- readRDS(cfg$embeddings); s <- readRDS(cfg$slingshot)[[cfg$embedding]]
cells <- e$cells
u <- as.data.table(readRDS(cfg$ucell_scores))
stopifnot(all(cells$cell %in% u$cell))
sets <- grep("__", names(u), value = TRUE)
sets <- sets[order(match(sub("__.*", "", sets), cfg$category_order))]
stopifnot(!anyNA(match(sub("__.*", "", sets), cfg$category_order)))
z <- u[match(cells$cell, cell), lapply(.SD, function(x) (x - mean(x)) / sd(x)), .SDcols = sets]
set_name <- function(x) gsub("_", " ", sub(".*__", "", x))
cat("cells:", nrow(cells), "| gene sets:", length(sets), "\n")

pt <- slingPseudotime(s, na = TRUE); w <- slingCurveWeights(s)
stopifnot(identical(rownames(pt), cells$cell), identical(rownames(w), cells$cell))
lins <- colnames(pt)
lab <- setNames(paste0(lins, ": ", sapply(slingLineages(s)[lins], function(x) paste(sub("_.*", "", x), collapse = " > "))), lins)
lin_col <- setNames(unlist(cfg$lineage_colors)[seq_along(lins)], lins)

# GAM per gene set and lineage on the cells of the lineage (curve weight > 0), evaluated at the centres of n_grid
# equal-width pseudotime bins; weighted dominant cluster per bin for the heatmap annotation
fits <- list(); stats <- list(); bins <- list()
for (l in lins) {
  i <- which(!is.na(pt[, l]) & w[, l] > 0)
  t <- pt[i, l]; wt <- w[i, l]
  br <- seq(min(t), max(t), length.out = cfg$n_grid + 1)
  grid <- data.frame(t = (br[-1] + br[-length(br)]) / 2)
  b <- data.table(bin = cut(t, br, include.lowest = TRUE, labels = FALSE), cluster = cells$cluster[i], w = wt)
  dom <- b[, .(w = sum(w)), by = .(bin, cluster)][order(bin, -w)][, .SD[1], by = bin]
  bins[[l]] <- data.table(lineage = l, bin = seq_len(cfg$n_grid), pseudotime = grid$t)[
    dom, on = "bin", cluster := i.cluster][b[, .N, by = bin], on = "bin", n_cells := i.N]
  cat(lab[l], "|", length(i), "cells | empty bins:", sum(is.na(bins[[l]]$n_cells)), "\n")
  for (g in sets) {
    f <- gam(y ~ s(t, k = cfg$gam_k, bs = "cr"), data = data.frame(y = z[[g]][i], t = t), weights = wt, method = "REML")
    p <- predict(f, grid, se.fit = TRUE)
    fits[[paste(l, g)]] <- data.table(lineage = l, set = g, bin = seq_len(cfg$n_grid), pseudotime = grid$t, fit = p$fit,
                                      lower = p$fit - 1.96 * p$se.fit, upper = p$fit + 1.96 * p$se.fit)
    st <- summary(f)
    stats[[paste(l, g)]] <- data.table(set = g, lineage = l, n_cells = length(i), edf = st$edf, dev_expl = st$dev.expl,
                                       pvalue = st$s.table[1, "p-value"])
  }
}
fits <- rbindlist(fits); bins <- rbindlist(bins)
fwrite(fits, file.path(out, "tables", "gam_fits.csv"))
fwrite(bins, file.path(out, "tables", "pseudotime_bins.csv"))

# Per gene set and lineage: fitted value at start and end, maximum and minimum with their pseudotime
smry <- fits[, .(start = fit[1], end = fit[.N], end_minus_start = fit[.N] - fit[1],
                 max = max(fit), pseudotime_max = pseudotime[which.max(fit)],
                 min = min(fit), pseudotime_min = pseudotime[which.min(fit)]), by = .(set, lineage)]
smry <- merge(rbindlist(stats), smry, by = c("set", "lineage"))[order(match(set, sets), lineage)]
fwrite(smry, file.path(out, "tables", "gam_summary.csv"))
print(smry[, .(set = set_name(set), lineage, dev_expl = round(dev_expl, 3), start = round(start, 2), end = round(end, 2),
               max = round(max, 2), pt_max = round(pseudotime_max, 1))], nrows = 100)

# 01: embedding coloured by average pseudotime, with the principal curves
um <- setNames(as.data.table(e[[cfg$embedding]]), c("UMAP_1", "UMAP_2"))
df <- data.table(um, pseudotime = slingAvgPseudotime(s))[sample(.N)]
curves <- rbindlist(lapply(lins, function(l) {
  cv <- slingCurves(s)[[l]]; data.table(lineage = l, cv$s[cv$ord, , drop = FALSE])
}))
p <- ggplot(df, aes(UMAP_1, UMAP_2)) + geom_point(aes(color = pseudotime), size = 0.05) +
  scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(11, "RdBu")), name = "Pseudotime") +
  lapply(lins, function(l) geom_path(data = curves[lineage == l], color = lin_col[l], linewidth = 1.2,
                                     arrow = arrow(length = unit(0.12, "inches"), type = "closed"))) +
  geom_label(data = curves[, .SD[.N], by = lineage], aes(label = sub("Lineage", "L", lineage)),
             color = lin_col[curves[, .SD[.N], by = lineage]$lineage], size = 3, nudge_x = 0.4) +
  labs(title = cfg$embedding, subtitle = paste(lab, collapse = "\n"),
       caption = "Pseudotime: average over lineages weighted by curve weight (slingAvgPseudotime)") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
ggsave(file.path(pd, paste0("01_", cfg$embedding, "_pseudotime_umap.png")), p, width = 6.5, height = 6, dpi = 200)

# 02: fitted z-score along pseudotime, one panel per gene set, one block per category, common y axis
fits[, name := factor(set_name(set), levels = set_name(sets))][, category := sub("__.*", "", set)]
yl <- range(fits$lower, fits$upper)
n_col <- 5
cats <- intersect(cfg$category_order, fits$category)
ps <- lapply(cats, function(k) {
  ggplot(fits[category == k], aes(pseudotime, fit, color = lineage, fill = lineage)) +
    geom_hline(yintercept = 0, linewidth = 0.2, color = "grey70") +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.25, color = NA) + geom_line(linewidth = 0.8) +
    facet_wrap(~name, ncol = n_col) + coord_cartesian(ylim = yl) +
    scale_color_manual(values = lin_col, labels = lab, name = NULL) +
    scale_fill_manual(values = lin_col, labels = lab, name = NULL) +
    labs(title = gsub("_", " ", k), x = "Pseudotime", y = "Signature score (z)")
})
n_rows <- sapply(cats, function(k) ceiling(sum(sets %like% paste0("^", k, "__")) / n_col))
p <- wrap_plots(ps, ncol = 1, heights = n_rows) + plot_layout(guides = "collect") &
  theme(legend.position = "top", strip.background = element_blank())
ggsave(file.path(pd, paste0("02_", cfg$embedding, "_signature_trends.png")), p,
       width = 2.6 * n_col, height = 2.1 * sum(n_rows) + 1.2, dpi = 200)
ggsave(file.path(pd, paste0("02_", cfg$embedding, "_signature_trends.pdf")), p,
       width = 2.6 * n_col, height = 2.1 * sum(n_rows) + 1.2)

# 03: the same fits as a heatmap (columns: pseudotime bins of each lineage; colour: fitted z, not rescaled)
m <- as.matrix(dcast(fits, set ~ lineage + bin, value.var = "fit"), rownames = "set")
m <- m[sets, paste(rep(lins, each = cfg$n_grid), seq_len(cfg$n_grid), sep = "_")]
rownames(m) <- set_name(sets)
ann_col <- data.frame(lineage = rep(lab[lins], each = cfg$n_grid),
                      cluster = as.character(bins[match(colnames(m), paste(lineage, bin, sep = "_")), cluster]),
                      row.names = colnames(m))
ann_row <- data.frame(category = sub("__.*", "", sets), row.names = rownames(m))
lim <- max(abs(m))
pheatmap(m, cluster_rows = FALSE, cluster_cols = FALSE, show_colnames = FALSE, border_color = NA,
         gaps_col = cfg$n_grid * seq_len(length(lins) - 1), gaps_row = cumsum(table(factor(ann_row$category, cats)))[-length(cats)],
         annotation_col = ann_col, annotation_row = ann_row,
         annotation_colors = list(lineage = setNames(lin_col, lab[lins]), cluster = unlist(cfg$cluster_colors)),
         breaks = seq(-lim, lim, length.out = 101), color = colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100),
         main = sprintf("%s: GAM fit of the UCell score (z) along pseudotime\ncluster: dominant cluster per bin (weighted by curve weight)",
                        cfg$embedding),
         filename = file.path(pd, paste0("03_", cfg$embedding, "_signature_heatmap.png")), width = 10, height = 6.5)

writeLines(capture.output(sessionInfo()), file.path(out, "session_info_01.txt"))
cat("done\n")
