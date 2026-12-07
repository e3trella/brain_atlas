# 02_plot.R: violin plots of the genes in config `violins`, one plot per entry, from results/expr.rds.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results")
dir.create(file.path(res, "plots"), showWarnings = FALSE)

ex <- readRDS(file.path(res, "expr.rds"))
ex <- ex[!DATA_MODALITY %in% unlist(cfg$exclude_modalities)]

for (nm in names(cfg$violins)) {
  v <- cfg$violins[[nm]]
  d <- melt(ex[subtype %in% v$subtypes], id.vars = "subtype", measure.vars = v$genes,
            variable.name = "gene", value.name = "expr")
  d[, subtype := factor(subtype, levels = v$subtypes)]
  # Label above each violin: % of cells with expression > 0
  lab <- d[, .(pct = 100 * mean(expr > 0), ymax = max(expr)), by = .(gene, subtype)]
  n <- d[gene == v$genes[1], .N, by = subtype][order(subtype)]
  p <- ggplot(d, aes(subtype, expr, fill = subtype)) +
    geom_violin(scale = "width", colour = "grey30", linewidth = 0.3) +
    geom_text(data = lab, aes(subtype, ymax * 1.05, label = sprintf("%.1f%%", pct)), size = 3, vjust = 0) +
    facet_wrap(~ gene, nrow = 1, scales = "free_y") +
    scale_x_discrete(labels = setNames(sprintf("%s\n(n = %s)", n$subtype, formatC(n$N, big.mark = ",", format = "d")), n$subtype)) +
    labs(x = NULL, y = "Log-normalised expression (RNA data)",
         title = paste(v$subtypes, collapse = " vs "),
         subtitle = "Number above violin: % of cells with expression > 0") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none", plot.subtitle = element_text(size = 8))
  ggsave(file.path(res, "plots", paste0("vln_", nm, ".png")), p,
         width = 1.2 + 2.4 * length(v$genes), height = 4.5, dpi = 200)
}
