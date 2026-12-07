# Plots of the sccomp results of 01_fit.R, drawn with the functions in plot_functions.R.
#   prop_boxplot_<region>.pdf  per-sample proportions, one page per disease
#   forest_<region>.pdf        posterior effects with 95% credible intervals, one page per disease
#   heatmap.pdf                effects of all regions, diseases and cell groups
#
# Run: Rscript tasks/20261202_astro_sccomp/scripts/02_plots.R

source("src/io.R")
source(file.path(task_dir(), "scripts", "plot_functions.R"))

sc <- load_sccomp(task_dir())
plot_dir <- file.path(task_dir(), "results", "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

for (rg in names(region_titles)) {
  fitted <- intersect(sc$diseases, sc$results$disease[sc$results$region == rg])

  pdf(file.path(plot_dir, paste0("prop_boxplot_", rg, ".pdf")), width = 11, height = 6.5)
  for (ds in fitted) print(plot_proportions(sc, rg, ds))
  dev.off()

  pdf(file.path(plot_dir, paste0("forest_", rg, ".pdf")), width = 9, height = 4.5)
  for (ds in fitted) print(plot_forest(sc, rg, ds))
  dev.off()
}

ggsave(file.path(plot_dir, "heatmap.pdf"), plot_heatmap(sc), width = 12, height = 5)
