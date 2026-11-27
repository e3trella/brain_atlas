# Plots of the sccomp results of 01_fit.R, drawn with the functions in plot_functions.R.
#   prop_boxplot_<model>.pdf  per-sample proportions, one page per disease
#   forest_<model>.pdf        posterior effects with 95% credible intervals, one page per disease
#   heatmap.pdf               effects of all diseases and cell groups
#
# Run: Rscript tasks/20261124_micro_sccomp/scripts/02_plots.R

source("src/io.R")
source(file.path(task_dir(), "scripts", "plot_functions.R"))

sc <- load_sccomp(task_dir())
plot_dir <- file.path(task_dir(), "results", "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

for (m in names(model_titles)) {
  fitted <- intersect(sc$diseases, sc$results$disease[sc$results$model == m])

  pdf(file.path(plot_dir, paste0("prop_boxplot_", m, ".pdf")), width = if (m == "T_cells") 8 else 14, height = 9)
  for (ds in fitted) print(plot_proportions(sc, m, ds))
  dev.off()

  pdf(file.path(plot_dir, paste0("forest_", m, ".pdf")), width = 9, height = if (m == "T_cells") 4.5 else 8)
  for (ds in fitted) print(plot_forest(sc, m, ds))
  dev.off()
}

ggsave(file.path(plot_dir, "heatmap.pdf"), plot_heatmap(sc), width = 14, height = 8)
